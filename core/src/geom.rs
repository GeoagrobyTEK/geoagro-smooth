//! Geometría básica en WGS84 (lon/lat en grados): anillos, área sobre la
//! esfera, proyección local en metros, Douglas-Peucker y cruces de lados.

/// Anillo de vértices (lon, lat). Puede venir cerrado (primero == último)
/// o no.
pub type Ring = Vec<(f64, f64)>;

/// A polygon in WGS84 (lon, lat) degrees: an outer ring and its holes.
/// Rings may be open or closed and in any winding order.
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon {
    pub outer: Ring,
    pub holes: Vec<Ring>,
}

impl Polygon {
    pub fn vertex_count(&self) -> usize {
        self.outer.len() + self.holes.iter().map(Vec::len).sum::<usize>()
    }
}

/// El anillo cerrado (primer vértice == último).
pub(crate) fn closed(ring: &[(f64, f64)]) -> Ring {
    let mut r = ring.to_vec();
    if r.len() >= 2 && r.first() != r.last() {
        r.push(r[0]);
    }
    r
}

pub(crate) fn point_in_ring(p: (f64, f64), ring: &[(f64, f64)]) -> bool {
    let mut inside = false;
    let n = ring.len();
    if n < 3 {
        return false;
    }
    let mut j = n - 1;
    for i in 0..n {
        let (xi, yi) = ring[i];
        let (xj, yj) = ring[j];
        if (yi > p.1) != (yj > p.1) && p.0 < (xj - xi) * (p.1 - yi) / (yj - yi) + xi {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// ¿`ring` está adentro de `other`? Se prueba con un vértice de `ring` que no
/// esté sobre el borde de `other` (en un raster los anillos se tocan en
/// vértices); si no hay ninguno, con el medio de un lado.
fn ring_inside(ring: &[(f64, f64)], other: &[(f64, f64)]) -> bool {
    let on_border = |p: (f64, f64)| {
        let n = other.len();
        (0..n).any(|i| {
            let (a, b) = (other[i], other[(i + 1) % n]);
            p == a || (orientation(a, b, p).abs() <= 1e-18 && on_segment(a, b, p))
        })
    };
    let n = ring.len();
    let mids = (0..n).map(|i| ((ring[i].0 + ring[(i + 1) % n].0) / 2.0, (ring[i].1 + ring[(i + 1) % n].1) / 2.0));
    ring.iter().copied().chain(mids).find(|&p| !on_border(p)).is_some_and(|p| point_in_ring(p, other))
}

/// Rearma los polígonos de una zona cuando algún hueco no está adentro del
/// anillo exterior que le tocó (shpjs, por ejemplo, a veces le asigna el
/// hueco de una isla al polígono de afuera). Cada anillo pasa a ser hueco
/// del anillo más chico que lo contiene si ese es un exterior, o un
/// polígono nuevo si no. `None` si la zona ya está bien armada.
pub(crate) fn renest(polys: &[Polygon]) -> Option<Vec<Polygon>> {
    // Mal puesto: afuera de su exterior, o adentro de otro hueco del mismo
    // polígono (el hueco de una isla que está en ese otro hueco).
    let misplaced = polys.iter().any(|p| {
        p.holes.iter().enumerate().any(|(i, h)| {
            !ring_inside(h, &p.outer) || p.holes.iter().enumerate().any(|(j, o)| i != j && ring_inside(h, o))
        })
    });
    if !misplaced {
        return None;
    }
    let rings: Vec<&Ring> = polys.iter().flat_map(|p| std::iter::once(&p.outer).chain(&p.holes)).collect();
    let bbox = |r: &Ring| {
        r.iter().fold((f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY), |b, &(x, y)| {
            (b.0.min(x), b.1.min(y), b.2.max(x), b.3.max(y))
        })
    };
    let boxes: Vec<_> = rings.iter().map(|r| bbox(r)).collect();
    let areas: Vec<f64> = rings.iter().map(|r| ring_area_m2(r)).collect();
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by(|&a, &b| areas[b].total_cmp(&areas[a]));
    // Para cada anillo: el polígono nuevo que arma (si es exterior) o al que
    // va como hueco.
    let mut slot: Vec<Option<usize>> = vec![None; rings.len()];
    let mut is_outer = vec![false; rings.len()];
    let mut out: Vec<Polygon> = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        let b = boxes[i];
        // El contenedor más chico: el último de los más grandes que lo contiene.
        let parent = order[..k].iter().rev().copied().find(|&j| {
            let c = boxes[j];
            c.0 <= b.0 && c.1 <= b.1 && c.2 >= b.2 && c.3 >= b.3 && ring_inside(rings[i], rings[j])
        });
        match parent {
            Some(j) if is_outer[j] => {
                let pi = slot[j].expect("cada exterior arma un polígono");
                out[pi].holes.push(rings[i].clone());
                slot[i] = Some(pi);
            }
            _ => {
                is_outer[i] = true;
                slot[i] = Some(out.len());
                out.push(Polygon { outer: rings[i].clone(), holes: vec![] });
            }
        }
    }
    Some(out)
}

const EARTH_RADIUS: f64 = 6_378_137.0;

/// Área de un anillo en m² sobre la esfera (la fórmula que usan Turf y
/// Mapbox): para lotes agrícolas el error frente al elipsoide es de décimas
/// de punto porcentual.
pub(crate) fn ring_area_m2(ring: &[(f64, f64)]) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    let mut total = 0.0;
    for i in 0..n {
        let (lon1, lat1) = ring[i];
        let (lon2, lat2) = ring[(i + 1) % n];
        total += (lon2 - lon1).to_radians() * (2.0 + lat1.to_radians().sin() + lat2.to_radians().sin());
    }
    (total * EARTH_RADIUS * EARTH_RADIUS / 2.0).abs()
}

/// Area of a polygon in m² (spherical approximation, as Turf.js does).
pub fn polygon_area_m2(p: &Polygon) -> f64 {
    let holes: f64 = p.holes.iter().map(|h| ring_area_m2(h)).sum();
    (ring_area_m2(&p.outer) - holes).max(0.0)
}

#[cfg(test)]
pub(crate) fn polygon_area_ha(p: &Polygon) -> f64 {
    polygon_area_m2(p) / 10_000.0
}

// ---------------------------------------------------------------------
// Proyección local y simplificación
// ---------------------------------------------------------------------

/// Proyección local equirectangular en metros alrededor de `origin`.
pub(crate) fn to_local(origin: (f64, f64), p: (f64, f64)) -> (f64, f64) {
    let k = EARTH_RADIUS * std::f64::consts::PI / 180.0;
    ((p.0 - origin.0) * k * origin.1.to_radians().cos(), (p.1 - origin.1) * k)
}

/// Inversa de [`to_local`].
pub(crate) fn from_local(origin: (f64, f64), p: (f64, f64)) -> (f64, f64) {
    let k = EARTH_RADIUS * std::f64::consts::PI / 180.0;
    (origin.0 + p.0 / (k * origin.1.to_radians().cos()), origin.1 + p.1 / k)
}

fn perp_distance(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    if len2 == 0.0 {
        return ((p.0 - a.0).powi(2) + (p.1 - a.1).powi(2)).sqrt();
    }
    let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0);
    let (cx, cy) = (a.0 + t * dx, a.1 + t * dy);
    ((p.0 - cx).powi(2) + (p.1 - cy).powi(2)).sqrt()
}

/// Douglas-Peucker entre `lo` y `hi` (fijos): marca en `keep` los vértices
/// que se alejan más de `tol` de la recta.
pub(crate) fn dp(points: &[(f64, f64)], tol: f64, keep: &mut [bool], lo: usize, hi: usize) {
    if hi <= lo + 1 {
        return;
    }
    let (mut idx, mut max) = (lo, 0.0);
    for i in lo + 1..hi {
        let d = perp_distance(points[i], points[lo], points[hi]);
        if d > max {
            max = d;
            idx = i;
        }
    }
    if max > tol {
        keep[idx] = true;
        dp(points, tol, keep, lo, idx);
        dp(points, tol, keep, idx, hi);
    }
}

fn orientation(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

fn on_segment(a: (f64, f64), b: (f64, f64), p: (f64, f64)) -> bool {
    p.0 >= a.0.min(b.0) && p.0 <= a.0.max(b.0) && p.1 >= a.1.min(b.1) && p.1 <= a.1.max(b.1)
}

pub(crate) fn segments_intersect(a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)) -> bool {
    let (o1, o2, o3, o4) = (orientation(a, b, c), orientation(a, b, d), orientation(c, d, a), orientation(c, d, b));
    if ((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) && ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0)) {
        return true;
    }
    (o1 == 0.0 && on_segment(a, b, c))
        || (o2 == 0.0 && on_segment(a, b, d))
        || (o3 == 0.0 && on_segment(c, d, a))
        || (o4 == 0.0 && on_segment(c, d, b))
}

/// ¿Ningún lado del polígono cruza a otro (del mismo anillo o de otro)?
/// Los lados consecutivos comparten un vértice y no cuentan.
#[cfg(test)]
pub(crate) fn is_simple(p: &Polygon) -> bool {
    // (anillo, índice del lado, lados del anillo, extremo a, extremo b)
    type Side = (usize, usize, usize, (f64, f64), (f64, f64));
    let mut segs: Vec<Side> = Vec::new();
    for (ri, ring) in std::iter::once(&p.outer).chain(&p.holes).enumerate() {
        let r = closed(ring);
        let n = r.len().saturating_sub(1);
        for i in 0..n {
            segs.push((ri, i, n, r[i], r[i + 1]));
        }
    }
    for i in 0..segs.len() {
        let (ri, si, n, a, b) = segs[i];
        let (minx, maxx) = (a.0.min(b.0), a.0.max(b.0));
        let (miny, maxy) = (a.1.min(b.1), a.1.max(b.1));
        for &(rj, sj, _, c, d) in &segs[i + 1..] {
            if c.0.max(d.0) < minx || c.0.min(d.0) > maxx || c.1.max(d.1) < miny || c.1.min(d.1) > maxy {
                continue;
            }
            if ri == rj && (sj == si + 1 || (si == 0 && sj == n - 1)) {
                continue; // vecinos en el mismo anillo
            }
            if segments_intersect(a, b, c, d) {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(x0: f64, y0: f64, side: f64) -> Ring {
        vec![(x0, y0), (x0 + side, y0), (x0 + side, y0 + side), (x0, y0 + side), (x0, y0)]
    }

    #[test]
    fn area_of_a_one_hectare_square() {
        let lat: f64 = -38.37;
        let dlat = 100.0 / (EARTH_RADIUS * std::f64::consts::PI / 180.0);
        let dlon = dlat / lat.to_radians().cos();
        let ring = vec![(-58.0, lat), (-58.0 + dlon, lat), (-58.0 + dlon, lat + dlat), (-58.0, lat + dlat), (-58.0, lat)];
        let ha = ring_area_m2(&ring) / 10_000.0;
        assert!((ha - 1.0).abs() < 0.01, "{ha}");
    }

    #[test]
    fn local_projection_round_trips() {
        let o = (-61.1, -35.98);
        let p = (-61.0987654, -35.9812345);
        let q = from_local(o, to_local(o, p));
        assert!((q.0 - p.0).abs() < 1e-12 && (q.1 - p.1).abs() < 1e-12);
    }

    #[test]
    fn detects_self_intersections() {
        let ok = Polygon { outer: square(0.0, 0.0, 1.0), holes: vec![square(0.2, 0.2, 0.2)] };
        assert!(is_simple(&ok));
        let bowtie = Polygon { outer: vec![(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)], holes: vec![] };
        assert!(!is_simple(&bowtie));
        let hole_out = Polygon { outer: square(0.0, 0.0, 1.0), holes: vec![square(0.8, 0.2, 0.5)] };
        assert!(!is_simple(&hole_out));
    }
}
