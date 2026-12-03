//! Minimal WKB reader/writer for Polygon and MultiPolygon, enough to talk
//! to shapely, GEOS, GDAL or PostGIS. Reads ISO and EWKB (Z/M ordinates are
//! dropped, an SRID is skipped); writes 2D little-endian ISO WKB.

use crate::{Error, Polygon, Ring};

const POLYGON: u32 = 3;
const MULTIPOLYGON: u32 = 6;

/// A parsed geometry: its polygons and whether it was a MultiPolygon.
#[derive(Clone, Debug, PartialEq)]
pub struct Geometry {
    pub polygons: Vec<Polygon>,
    pub multi: bool,
}

struct Reader<'a> {
    buf: &'a [u8],
    pos: usize,
    little: bool,
}

impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N], Error> {
        let end = self.pos + N;
        let bytes = self.buf.get(self.pos..end).ok_or_else(|| Error::Wkb("unexpected end of data".into()))?;
        self.pos = end;
        Ok(bytes.try_into().unwrap())
    }
    fn u8(&mut self) -> Result<u8, Error> {
        Ok(self.take::<1>()?[0])
    }
    fn u32(&mut self) -> Result<u32, Error> {
        let b = self.take::<4>()?;
        Ok(if self.little { u32::from_le_bytes(b) } else { u32::from_be_bytes(b) })
    }
    fn f64(&mut self) -> Result<f64, Error> {
        let b = self.take::<8>()?;
        Ok(if self.little { f64::from_le_bytes(b) } else { f64::from_be_bytes(b) })
    }
    fn count(&mut self, item_size: usize) -> Result<usize, Error> {
        let n = self.u32()? as usize;
        // Que una cuenta corrupta no reserve memoria de más.
        if n.saturating_mul(item_size) > self.buf.len() - self.pos {
            return Err(Error::Wkb(format!("count {n} exceeds the data")));
        }
        Ok(n)
    }

    /// Byte order and type; returns (base type, ordinates per point).
    fn header(&mut self) -> Result<(u32, usize), Error> {
        self.little = match self.u8()? {
            0 => false,
            1 => true,
            b => return Err(Error::Wkb(format!("bad byte order {b}"))),
        };
        let raw = self.u32()?;
        let (mut z, mut m) = (raw & 0x8000_0000 != 0, raw & 0x4000_0000 != 0);
        if raw & 0x2000_0000 != 0 {
            self.u32()?; // SRID
        }
        let iso = raw & 0x0FFF_FFFF;
        match iso / 1000 {
            0 => {}
            1 => z = true,
            2 => m = true,
            3 => (z, m) = (true, true),
            _ => return Err(Error::Wkb(format!("unknown geometry type {raw}"))),
        }
        Ok((iso % 1000, 2 + z as usize + m as usize))
    }

    fn polygon(&mut self, dims: usize) -> Result<Option<Polygon>, Error> {
        let n_rings = self.count(4)?;
        let mut rings: Vec<Ring> = Vec::with_capacity(n_rings);
        for _ in 0..n_rings {
            let n = self.count(8 * dims)?;
            let mut ring = Vec::with_capacity(n);
            for _ in 0..n {
                let (x, y) = (self.f64()?, self.f64()?);
                for _ in 2..dims {
                    self.f64()?;
                }
                ring.push((x, y));
            }
            rings.push(ring);
        }
        let mut rings = rings.into_iter();
        Ok(rings.next().map(|outer| Polygon { outer, holes: rings.collect() }))
    }
}

/// Reads a Polygon or MultiPolygon.
pub fn read(buf: &[u8]) -> Result<Geometry, Error> {
    let mut r = Reader { buf, pos: 0, little: true };
    let (kind, dims) = r.header()?;
    match kind {
        POLYGON => Ok(Geometry { polygons: r.polygon(dims)?.into_iter().collect(), multi: false }),
        MULTIPOLYGON => {
            let n = r.count(9)?;
            let mut polygons = Vec::with_capacity(n);
            for _ in 0..n {
                let (k, d) = r.header()?;
                if k != POLYGON {
                    return Err(Error::Wkb(format!("MultiPolygon member of type {k}")));
                }
                polygons.extend(r.polygon(d)?);
            }
            Ok(Geometry { polygons, multi: true })
        }
        k => Err(Error::Wkb(format!("only Polygon and MultiPolygon are supported (got type {k})"))),
    }
}

fn write_polygon(out: &mut Vec<u8>, p: &Polygon) {
    out.push(1);
    out.extend(POLYGON.to_le_bytes());
    out.extend((1 + p.holes.len() as u32).to_le_bytes());
    for ring in std::iter::once(&p.outer).chain(&p.holes) {
        let ring = crate::geom::closed(ring);
        out.extend((ring.len() as u32).to_le_bytes());
        for (x, y) in ring {
            out.extend(x.to_le_bytes());
            out.extend(y.to_le_bytes());
        }
    }
}

/// Writes a Polygon, or a MultiPolygon when `multi` is set or there is not
/// exactly one polygon. Rings are written closed.
pub fn write(polygons: &[Polygon], multi: bool) -> Vec<u8> {
    let mut out = Vec::with_capacity(9 + polygons.iter().map(|p| 9 + 16 * p.vertex_count()).sum::<usize>());
    if polygons.len() == 1 && !multi {
        write_polygon(&mut out, &polygons[0]);
        return out;
    }
    out.push(1);
    out.extend(MULTIPOLYGON.to_le_bytes());
    out.extend((polygons.len() as u32).to_le_bytes());
    for p in polygons {
        write_polygon(&mut out, p);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> Polygon {
        Polygon {
            outer: vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
            holes: vec![vec![(0.2, 0.2), (0.4, 0.2), (0.4, 0.4), (0.2, 0.2)]],
        }
    }

    #[test]
    fn round_trips() {
        for multi in [false, true] {
            let g = read(&write(&[square()], multi)).unwrap();
            assert_eq!(g, Geometry { polygons: vec![square()], multi });
        }
        let g = read(&write(&[square(), square()], false)).unwrap();
        assert!(g.multi && g.polygons.len() == 2);
        let empty = read(&write(&[], false)).unwrap();
        assert!(empty.multi && empty.polygons.is_empty());
    }

    #[test]
    fn reads_big_endian_with_z_and_srid() {
        // EWKB big-endian Polygon Z with SRID 4326: one ring of 4 points.
        let mut b = vec![0u8];
        b.extend((POLYGON | 0x8000_0000 | 0x2000_0000).to_be_bytes());
        b.extend(4326u32.to_be_bytes());
        b.extend(1u32.to_be_bytes());
        b.extend(4u32.to_be_bytes());
        for (x, y) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)] {
            for v in [x, y, 9.0f64] {
                b.extend(v.to_be_bytes());
            }
        }
        let g = read(&b).unwrap();
        assert_eq!(g.polygons[0].outer, vec![(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)]);
    }

    #[test]
    fn rejects_garbage_and_other_types() {
        assert!(read(&[]).is_err());
        assert!(read(&[1, 1, 0, 0, 0, 0, 0, 0, 0]).is_err()); // Point
        let mut truncated = write(&[square()], false);
        truncated.truncate(20);
        assert!(read(&truncated).is_err());
    }
}
