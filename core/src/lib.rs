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
//! are, unless [`Options::smooth_outline`] is on. Edges whose smoothing would make rings cross, deform a ring or push
//! a hole out of its polygon are redone with half the scale, down to
//! leaving them untouched.
//!
//! Smoothing resamples each edge and runs Taubin's λ|μ filter, a low-pass
//! filter that does not shrink shapes, so the border runs through the
//! middle of the pixel stairs and the area that changes class stays small.
//! By default every shared edge keeps at least as many vertices as it had,
//! spread along the curve; with [`Options::reduce_vertices`] on, it drops
//! the vertices the curve does not need.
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

/// Options for [`smooth_coverage_with`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Options {
    pub mode: Mode,
    /// In [`Mode::Smooth`], drop the vertices the smoothed curve does not
    /// need (default: `false`: every shared border keeps at least as many
    /// vertices as it had, spread along the curve). [`Mode::Simplify`]
    /// always reduces vertices and ignores it.
    pub reduce_vertices: bool,
    /// Also reshape the borders used by a single zone: the outline of the
    /// coverage and the holes no zone covers (default: `false`, they are
    /// left exactly as they are). The area gained or lost there counts in
    /// [`Output::swapped_area_m2`]. Where an outline touches another zone
    /// without sharing vertices (field boundaries drawn separately), only the
    /// stretch around the contact is left as it was.
    pub smooth_outline: bool,
    /// Keep fixed the vertices where polygons only touch, like two pixels
    /// joined by a corner or a hole touching the edge of its polygon
    /// (default: `false`). Fixed, each part is rounded hanging from that
    /// point; free, the borders run past it and the parts come apart a
    /// little. Vertices where different zones meet are always fixed.
    pub pin_corners: bool,
}

impl Default for Options {
    fn default() -> Options {
        Options { mode: Mode::Smooth, reduce_vertices: false, smooth_outline: false, pin_corners: false }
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
    /// the original and the reshaped borders). With
    /// [`Options::smooth_outline`], it also counts the area gained or lost
    /// at the outline.
    pub swapped_area_m2: f64,
}

/// Smooths (or simplifies) the borders shared between zones.
///
/// `zones` holds the polygons of each zone (a feature, a class, or a single
/// polygon: what matters is that neighbors share their border vertices, as
/// they do when they come from the same raster). `scale_m` is in meters;
/// `0` returns the input unchanged.
pub fn smooth_coverage(zones: &[Vec<Polygon>], scale_m: f64, mode: Mode) -> Result<Output, Error> {
    smooth_coverage_with(zones, scale_m, Options { mode, ..Options::default() })
}

/// Like [`smooth_coverage`], with every [`Options`].
///
/// ```
/// use geoagro_smooth::{smooth_coverage_with, Options};
/// # let zones: Vec<Vec<geoagro_smooth::Polygon>> = vec![];
/// // Smooth borders with only the vertices the curve needs.
/// let opts = Options { reduce_vertices: true, ..Options::default() };
/// let out = smooth_coverage_with(&zones, 8.0, opts).unwrap();
/// ```
pub fn smooth_coverage_with(zones: &[Vec<Polygon>], scale_m: f64, options: Options) -> Result<Output, Error> {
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
    // Huecos asignados al polígono equivocado (pasa con algunos lectores de
    // shapefiles): si quedaran así, el control de huecos fallaría en todas
    // las vueltas y sus bordes quedarían sin suavizar.
    let renested: Vec<Option<Vec<Polygon>>> = zones.iter().map(|z| geom::renest(z)).collect();
    let slices: Vec<&[Polygon]> = zones.iter().zip(&renested).map(|(z, r)| r.as_deref().unwrap_or(z)).collect();
    let mode = match options.mode {
        Mode::Smooth if options.reduce_vertices => topo::Reshape::Smooth,
        Mode::Smooth => topo::Reshape::SmoothDense,
        Mode::Simplify => topo::Reshape::Simplify,
    };
    let done = topo::reshape_coverage(&slices, scale_m, mode, options.smooth_outline, options.pin_corners);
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

    /// Un cuadrado de `w` metros con la esquina en (`x`, `y`) metros.
    fn sq(x: f64, y: f64, w: f64) -> Ring {
        let at = |x: f64, y: f64| (-61.0 + x * 0.000011, -36.0 + y * 0.000009);
        vec![at(x, y), at(x + w, y), at(x + w, y + w), at(x, y + w), at(x, y)]
    }

    #[test]
    fn holes_given_to_the_wrong_polygon_are_put_back() {
        // Zona A: un marco con un hueco, adentro una isla de A con su propio
        // hueco; B llena entre los dos y C el hueco de la isla.
        let poly = |outer, holes| Polygon { outer, holes };
        let right = vec![poly(sq(0.0, 0.0, 100.0), vec![sq(20.0, 20.0, 60.0)]), poly(sq(30.0, 30.0, 40.0), vec![sq(40.0, 40.0, 20.0)])];
        // Como lo arma shpjs a veces: el hueco de la isla, en el marco.
        let wrong = vec![poly(sq(0.0, 0.0, 100.0), vec![sq(20.0, 20.0, 60.0), sq(40.0, 40.0, 20.0)]), poly(sq(30.0, 30.0, 40.0), vec![])];
        let b = vec![poly(sq(20.0, 20.0, 60.0), vec![sq(30.0, 30.0, 40.0)])];
        let c = vec![poly(sq(40.0, 40.0, 20.0), vec![])];
        assert_eq!(geom::renest(&wrong), Some(right.clone()));
        assert_eq!(geom::renest(&right), None);
        // También el hueco de una isla que está afuera del polígono al que se lo dieron.
        let apart = vec![poly(sq(0.0, 0.0, 100.0), vec![sq(160.0, 10.0, 20.0)]), poly(sq(150.0, 0.0, 40.0), vec![])];
        let apart_right = vec![poly(sq(0.0, 0.0, 100.0), vec![]), poly(sq(150.0, 0.0, 40.0), vec![sq(160.0, 10.0, 20.0)])];
        assert_eq!(geom::renest(&apart), Some(apart_right));
        let options = Options { smooth_outline: true, ..Options::default() };
        let good = smooth_coverage_with(&[right, b.clone(), c.clone()], 8.0, options).unwrap();
        let fixed = smooth_coverage_with(&[wrong, b, c], 8.0, options).unwrap();
        assert_eq!(fixed.zones, good.zones);
        assert_eq!(fixed.swapped_area_m2, good.swapped_area_m2);
        // Y los bordes de la isla se suavizan (no quedan como estaban).
        assert_ne!(good.zones[0][1].outer, sq(30.0, 30.0, 40.0));
    }

    #[test]
    fn bad_scale_and_mode_are_rejected() {
        assert_eq!(smooth_coverage(&[], -1.0, Mode::Smooth).unwrap_err(), Error::BadScale(-1.0));
        assert!(smooth_coverage(&[], f64::NAN, Mode::Smooth).is_err());
        assert!("Simplify".parse::<Mode>().is_ok());
        assert!("blur".parse::<Mode>().is_err());
    }

    #[test]
    fn simplify_ignores_reduce_vertices() {
        let zones = vec![
            vec![Polygon { outer: sq(0.0, 0.0, 40.0), holes: vec![] }],
            vec![Polygon { outer: sq(40.0, 0.0, 40.0), holes: vec![] }],
        ];
        let run = |reduce_vertices| {
            let opts = Options { mode: Mode::Simplify, reduce_vertices, ..Options::default() };
            smooth_coverage_with(&zones, 5.0, opts).unwrap().zones
        };
        assert_eq!(run(false), run(true));
    }
}
