//! Python bindings: `geoagro_smooth._core`. The friendly API (shapely,
//! GeoPandas) lives in `python/geoagro_smooth/__init__.py`.

use geoagro_smooth::{smooth_coverage_with, wkb, Mode, Options};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyBytes;

/// smooth_wkb(geoms, scale_m, mode, reduce_vertices=False, smooth_outline=False, pin_corners=False, min_area_m2=0.0)
///     -> (list[bytes | None], swapped_area_m2)
///
/// `geoms`: one WKB Polygon/MultiPolygon (or None) per zone.
#[pyfunction]
#[pyo3(signature = (geoms, scale_m, mode, reduce_vertices = false, smooth_outline = false, pin_corners = false, min_area_m2 = 0.0))]
fn smooth_wkb(
    py: Python<'_>,
    geoms: Vec<Option<Bound<'_, PyBytes>>>,
    scale_m: f64,
    mode: &str,
    reduce_vertices: bool,
    smooth_outline: bool,
    pin_corners: bool,
    min_area_m2: f64,
) -> PyResult<(Vec<Option<Py<PyBytes>>>, f64)> {
    let err = |e: geoagro_smooth::Error| PyValueError::new_err(e.to_string());
    let mode: Mode = mode.parse().map_err(err)?;
    let options = Options { mode, reduce_vertices, smooth_outline, pin_corners, min_area_m2 };
    let parsed: Vec<Option<wkb::Geometry>> = geoms
        .iter()
        .map(|g| g.as_ref().map(|b| wkb::read(b.as_bytes())).transpose())
        .collect::<Result<_, _>>()
        .map_err(err)?;
    let zones: Vec<Vec<geoagro_smooth::Polygon>> =
        parsed.iter().map(|g| g.as_ref().map(|g| g.polygons.clone()).unwrap_or_default()).collect();
    let (out, swapped) = py
        .detach(|| {
            smooth_coverage_with(&zones, scale_m, options).map(|o| {
                let bytes: Vec<Option<Vec<u8>>> = o
                    .zones
                    .iter()
                    .zip(&parsed)
                    .map(|(polys, g)| g.as_ref().map(|g| wkb::write(polys, g.multi)))
                    .collect();
                (bytes, o.swapped_area_m2)
            })
        })
        .map_err(err)?;
    let out = out.into_iter().map(|b| b.map(|b| PyBytes::new(py, &b).unbind())).collect();
    Ok((out, swapped))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(smooth_wkb, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
