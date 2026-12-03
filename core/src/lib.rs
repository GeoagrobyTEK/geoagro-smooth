//! Topology-preserving smoothing of polygon coverages, such as the
//! polygons you get from polygonizing a classified raster.
//!
//! Smoothing each polygon on its own leaves gaps and overlaps between
//! neighboring classes, because each side rebuilds their shared border in
//! its own way. Here the coverage is split into edges (stretches of border
//! between nodes, the vertices where three or more polygons meet), and each
//! edge shared by two polygons is smoothed once and used by both, so they
//! keep fitting together. Nodes do not move, and edges used by only one
//! polygon (the outline of the coverage, uncovered holes) are left as they
//! are. Edges whose smoothing would make rings cross, deform a ring or push
//! a hole out of its polygon are redone with half the scale, down to
//! leaving them untouched.
//!
//! Smoothing resamples each edge and runs Taubin's λ|μ filter, a low-pass
//! filter that does not shrink shapes, so the border runs through the
//! middle of the pixel stairs and the area that changes class stays small.
//!
//! Only WGS84 coordinates (EPSG:4326, longitude/latitude in degrees) are
//! supported; distances are in meters.
//!
//! ```
//! use geoagro_smooth::{smooth_coverage, Mode, Polygon};
//! let square = |x: f64| Polygon {
//!     outer: vec![(x, -38.0), (x + 0.001, -38.0), (x + 0.001, -37.999), (x, -37.999), (x, -38.0)],
//!     holes: vec![],
//! };
//! let zones = vec![vec![square(-58.0)], vec![square(-57.999)]];
//! let out = smooth_coverage(&zones, 5.0, Mode::Smooth).unwrap();
//! assert_eq!(out.zones.len(), 2);
//! ```

mod geom;
mod topo;
pub mod wkb;

pub use geom::{polygon_area_m2, Polygon, Ring};

/// How shared borders are reshaped.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Mode {
    /// Curved borders without the pixel stairs (resample + Taubin filter).
    /// `scale_m` is the smoothing scale: 3 to 5 times the pixel size works
    /// well.
    Smooth,
    /// Douglas-Peucker: fewer vertices, straight borders. `scale_m` is the
    /// tolerance.
    Simplify,
}

impl std::str::FromStr for Mode {
    type Err = Error;
    fn from_str(s: &str) -> Result<Mode, Error> {
        match s.to_ascii_lowercase().as_str() {
            "smooth" => Ok(Mode::Smooth),
            "simplify" => Ok(Mode::Simplify),
            _ => Err(Error::BadMode(s.to_string())),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    /// A coordinate outside longitude [-180, 180] / latitude [-90, 90]: the
    /// layer is probably in a projected CRS.
    NotWgs84 { x: f64, y: f64 },
    /// `scale_m` is negative or not a number.
    BadScale(f64),
    BadMode(String),
    /// Malformed or unsupported WKB.
    Wkb(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NotWgs84 { x, y } => write!(
                f,
                "coordinate ({x}, {y}) is not WGS84 longitude/latitude; reproject the layer to EPSG:4326 first"
            ),
            Error::BadScale(s) => write!(f, "scale must be a number >= 0 (meters), got {s}"),
            Error::BadMode(m) => write!(f, "unknown mode {m:?}: use \"smooth\" or \"simplify\""),
            Error::Wkb(m) => write!(f, "invalid WKB: {m}"),
        }
    }
}

impl std::error::Error for Error {}

/// Result of [`smooth_coverage`].
#[derive(Clone, Debug)]
pub struct Output {
    /// Polygons of each zone, in the same order as the input.
    pub zones: Vec<Vec<Polygon>>,
    /// Area that moved from one zone to another, in m² (the area between
    /// the original and the reshaped borders).
    pub swapped_area_m2: f64,
}

/// Smooths (or simplifies) the borders shared between zones.
///
/// `zones` holds the polygons of each zone (a feature, a class, or a single
/// polygon: what matters is that neighbors share their border vertices, as
/// they do when they come from the same raster). `scale_m` is in meters;
/// `0` returns the input unchanged.
pub fn smooth_coverage(zones: &[Vec<Polygon>], scale_m: f64, mode: Mode) -> Result<Output, Error> {
    if !(scale_m >= 0.0 && scale_m.is_finite()) {
        return Err(Error::BadScale(scale_m));
    }
    for p in zones.iter().flatten() {
        for &(x, y) in std::iter::once(&p.outer).chain(&p.holes).flatten() {
            if !(x.is_finite() && y.is_finite() && (-180.0..=180.0).contains(&x) && (-90.0..=90.0).contains(&y)) {
                return Err(Error::NotWgs84 { x, y });
            }
        }
    }
    let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
    let mode = match mode {
        Mode::Smooth => topo::Reshape::Smooth,
        Mode::Simplify => topo::Reshape::Simplify,
    };
    let done = topo::reshape_coverage(&slices, scale_m, mode);
    Ok(Output { zones: done.polygons, swapped_area_m2: done.swapped_m2 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projected_coordinates_are_rejected() {
        let p = Polygon { outer: vec![(500000.0, 6000000.0), (500010.0, 6000000.0), (500010.0, 6000010.0)], holes: vec![] };
        let err = smooth_coverage(&[vec![p]], 5.0, Mode::Smooth).unwrap_err();
        assert!(matches!(err, Error::NotWgs84 { .. }));
        assert!(err.to_string().contains("EPSG:4326"));
    }

    #[test]
    fn bad_scale_and_mode_are_rejected() {
        assert_eq!(smooth_coverage(&[], -1.0, Mode::Smooth).unwrap_err(), Error::BadScale(-1.0));
        assert!(smooth_coverage(&[], f64::NAN, Mode::Smooth).is_err());
        assert!("Simplify".parse::<Mode>().is_ok());
        assert!("blur".parse::<Mode>().is_err());
    }
}
