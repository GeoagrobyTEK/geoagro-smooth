//! WebAssembly bindings. The friendly API (FeatureCollections, options)
//! lives in `js/lib/`.

use geoagro_smooth::{smooth_coverage_with, Mode, Options, Polygon, Ring};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

type Position = Vec<f64>;

/// A GeoJSON geometry; only polygonal ones are accepted.
#[derive(Deserialize, Serialize)]
#[serde(tag = "type")]
enum Geometry {
    Polygon { coordinates: Vec<Vec<Position>> },
    MultiPolygon { coordinates: Vec<Vec<Vec<Position>>> },
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Output {
    geometries: Vec<Option<Geometry>>,
    swapped_area_m2: f64,
}

fn to_ring(r: &[Position]) -> Result<Ring, JsError> {
    r.iter()
        .map(|p| match p.as_slice() {
            [x, y, ..] => Ok((*x, *y)),
            _ => Err(JsError::new("a position needs at least two coordinates")),
        })
        .collect()
}

fn to_polygon(rings: &[Vec<Position>]) -> Result<Option<Polygon>, JsError> {
    let Some((outer, holes)) = rings.split_first() else { return Ok(None) };
    Ok(Some(Polygon { outer: to_ring(outer)?, holes: holes.iter().map(|h| to_ring(h)).collect::<Result<_, _>>()? }))
}

fn from_polygon(p: &Polygon) -> Vec<Vec<Position>> {
    std::iter::once(&p.outer)
        .chain(&p.holes)
        .map(|r| {
            let mut ring: Vec<Position> = r.iter().map(|&(x, y)| vec![x, y]).collect();
            if ring.len() >= 2 && ring.first() != ring.last() {
                ring.push(ring[0].clone());
            }
            ring
        })
        .collect()
}

/// `smoothGeometries(geometries, scaleM, mode, reduceVertices, smoothOutline, pinCorners, minAreaM2)`: one
/// GeoJSON Polygon / MultiPolygon (or null) per zone. Returns
/// `{ geometries, swappedAreaM2 }`.
#[wasm_bindgen(js_name = smoothGeometries)]
pub fn smooth_geometries(
    geometries: JsValue,
    scale_m: f64,
    mode: &str,
    reduce_vertices: bool,
    smooth_outline: bool,
    pin_corners: bool,
    min_area_m2: f64,
) -> Result<JsValue, JsError> {
    let mode: Mode = mode.parse()?;
    let options = Options { mode, reduce_vertices, smooth_outline, pin_corners, min_area_m2 };
    let input: Vec<Option<Geometry>> = serde_wasm_bindgen::from_value(geometries)
        .map_err(|e| JsError::new(&format!("expected an array of GeoJSON Polygon/MultiPolygon geometries: {e}")))?;
    let mut zones = Vec::with_capacity(input.len());
    for g in &input {
        zones.push(match g {
            None => Vec::new(),
            Some(Geometry::Polygon { coordinates }) => to_polygon(coordinates)?.into_iter().collect(),
            Some(Geometry::MultiPolygon { coordinates }) => {
                coordinates.iter().map(|p| to_polygon(p)).collect::<Result<Vec<_>, _>>()?.into_iter().flatten().collect()
            }
        });
    }
    let out = smooth_coverage_with(&zones, scale_m, options)?;
    let geometries = out
        .zones
        .iter()
        .zip(&input)
        .map(|(polys, g)| {
            g.as_ref().map(|g| match (g, polys.as_slice()) {
                (Geometry::Polygon { .. }, [p]) => Geometry::Polygon { coordinates: from_polygon(p) },
                (Geometry::Polygon { .. }, []) => Geometry::Polygon { coordinates: Vec::new() },
                _ => Geometry::MultiPolygon { coordinates: polys.iter().map(from_polygon).collect() },
            })
        })
        .collect();
    // `null` (no `undefined`) para las geometrías vacías, como en GeoJSON.
    let ser = serde_wasm_bindgen::Serializer::new().serialize_missing_as_null(true);
    Ok(Output { geometries, swapped_area_m2: out.swapped_area_m2 }.serialize(&ser)?)
}
