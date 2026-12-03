# geoagro-smooth

[![PyPI](https://img.shields.io/pypi/v/geoagro-smooth?color=2e9b4e)](https://pypi.org/project/geoagro-smooth/)
[![npm](https://img.shields.io/npm/v/geoagro-smooth?color=2e9b4e)](https://www.npmjs.com/package/geoagro-smooth)
[![CI](https://github.com/GeoagrobyTEK/geoagro-smooth/actions/workflows/ci.yml/badge.svg)](https://github.com/GeoagrobyTEK/geoagro-smooth/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

**Smooth the pixel stairs out of polygonized classified rasters (yield maps,
NDVI zones, prescriptions) without opening gaps or overlaps between classes.**
One Rust engine, with packages for Python and JavaScript.

![A 7-class yield map before and after smoothing](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/before_after.png)

```python
import geoagro_smooth
smoothed = geoagro_smooth.smooth(zones_gdf, scale=8)   # GeoDataFrame in, GeoDataFrame out
```

```js
import { ready, smooth } from "geoagro-smooth";
await ready;
const smoothed = smooth(featureCollection, { scale: 8 }); // GeoJSON in, GeoJSON out
```

## Why

Smoothing each polygon on its own works for a single class. In a map with
several classes, every border is shared by two polygons, and each one rebuilds
it in its own way. The result is thin gaps and overlaps all along the borders,
and an outline that no longer matches the field.

`geoagro-smooth` treats the map as a **coverage**. It splits it into the
borders between classes, smooths each shared border **once**, and gives the
same curve to both neighbors. The polygons still fit together exactly.

![Smoothing each polygon on its own vs. smoothing the coverage](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/per_polygon_vs_coverage.png)

<sub>The middle panel simplifies and rounds (Chaikin) each polygon independently.
White shows gaps and blue shows overlaps. The numbers are totals for the whole
layer.</sub>

## Features

- **Topology preserved.**
  - Shared borders stay shared.
  - Points where three or more classes meet do not move.
  - The field outline and uncovered holes are left exactly as they are.
- **Valid output.**
  - There are never gaps, overlaps or self-intersections.
  - A border whose smoothing would cause a problem is redone at a smaller
    scale, down to leaving it as it was.
- **Little area changes class.**
  - Borders are smoothed with Taubin's filter, which does not shrink shapes,
    so they run through the middle of the pixel stairs.
  - In the map above, 3.9% of the area changes class at an 8 m scale (4
    pixels).
- **Handles real-world inputs.**
  - Coordinates rounded to ~1 cm.
  - T-junctions, where one side of a border has a vertex the other lacks.
  - Dust-sized polygons left over by the polygonization.
- **Fast.** The 51 ha, 7-class map above (27,000 vertices) takes about 20 ms
  in Python and 40 ms in JavaScript.
- **Easy to use.** GeoDataFrame / GeoSeries / shapely in Python, GeoJSON in
  JavaScript (Node and browsers, through WebAssembly), and a plain Rust API.

## Install

```bash
pip install geoagro-smooth      # Python ≥ 3.9 (wheels for Windows, macOS, Linux)
npm install geoagro-smooth      # Node ≥ 18, browsers and bundlers
```

> **Coordinates:** only WGS84 (EPSG:4326, longitude/latitude) is supported for
> now. Reproject first with `gdf.to_crs(4326)`. Distances are in meters.

## Usage

### Python

```python
import geopandas as gpd
import geoagro_smooth

zones = gpd.read_file("yield_zones.shp").to_crs(4326)

smoothed = geoagro_smooth.smooth(zones, scale=8)                  # curved borders
simplified = geoagro_smooth.smooth(zones, scale=4, mode="simplify")  # straight borders

result = geoagro_smooth.smooth_with_stats(zones, scale=8)
print(f"{result.swapped_area_m2 / 10_000:.2f} ha changed class")
result.data.to_file("yield_zones_smooth.gpkg")
```

`smooth` accepts:
- a GeoDataFrame or GeoSeries;
- a list or array of shapely Polygon or MultiPolygon (`None` allowed);
- a single geometry.

It returns a copy of the same type, with every other column untouched.

### JavaScript

```js
import { ready, smooth, smoothWithStats } from "geoagro-smooth";

await ready; // loads the WebAssembly engine (immediate in Node)

const smoothed = smooth(featureCollection, { scale: 8 });
const { data, swappedAreaM2 } = smoothWithStats(featureCollection, { scale: 8, mode: "smooth" });
```

`smooth` accepts:
- a FeatureCollection, a Feature or an array of Features;
- GeoJSON Polygon or MultiPolygon geometries.

It returns a copy with the same shape and keeps the properties. TypeScript
types are included. In browsers it loads as an ES module and fetches its
`.wasm` file from next to it.

### Rust

```rust
use geoagro_smooth::{smooth_coverage, Mode};

let out = smooth_coverage(&zones, 8.0, Mode::Smooth)?; // zones: Vec<Vec<Polygon>>
println!("{} m² changed class", out.swapped_area_m2);
```

## Choosing the scale

![Smoothing scales and modes](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/scales.png)

<sub>The dashed lines are the original pixel borders.</sub>

- **`scale` is in meters.** A good starting point is **3 to 5 times the pixel
  size**: 6 to 10 m for 2 m pixels, 30 to 50 m for 10 m Sentinel-2 pixels.
  - Smaller values follow the pixels more closely.
  - Larger values give rounder shapes and fewer vertices, but more area
    changes class.
- **`mode="simplify"`** gives fewer vertices and straight borders
  (Douglas-Peucker with tolerance `scale`). It is useful when the output feeds
  machinery with vertex limits.
- **`smooth_with_stats` / `smoothWithStats`** report the area that changed
  class, so you can choose the scale with a number in hand.

## Parameters

| Parameter | Description |
|---|---|
| `scale` | Meters. In `"smooth"` mode it is the smoothing scale; in `"simplify"` mode it is the Douglas-Peucker tolerance. `0` returns the input unchanged. |
| `mode` | `"smooth"` (default): curved borders without stairs. `"simplify"`: fewer vertices, straight borders. |

Each input geometry is one **zone**: a class (MultiPolygon), a feature, or a
single polygon. Neighbors must share their border vertices, as they do when
they come from the same raster (for example `gdal_polygonize`,
`rasterio.features.shapes`, or the vectorizer of your platform). Missing
vertices at T-junctions are added automatically.

## How it works

1. **Topology.**
   - Rings are split into *edges* between *nodes*, the points where three or
     more zones meet.
   - An edge used by two different zones is *shared*. The others (the outline,
     uncovered holes) are left untouched.
   - Vertices within 5 cm of a neighbor's side are inserted into it.
   - Rings under 0.01 m² are dropped.
2. **Smoothing.** Each shared edge is processed in a local metric projection,
   with its two end nodes fixed:
   - it is resampled every `scale / 2`;
   - it is smoothed with Taubin's λ|μ filter (20 passes), a low-pass filter
     that, unlike Chaikin's or plain Laplacian smoothing, does not shrink
     shapes;
   - extra vertices are removed with Douglas-Peucker at `scale / 10`.
3. **Checks.** The result is checked for:
   - crossings between any edges;
   - rings changing area by more than 20%;
   - holes left outside their polygon.

   Edges with problems are redone at half the scale, and this repeats until
   nothing conflicts.
4. **Assembly.** Every zone is rebuilt from the same reshaped edges.

The *swapped area* is the area between the original and the new borders, which
is the area that changed zone.

## Development

```bash
cargo test -p geoagro-smooth                 # engine

cd python                                    # Python package
python -m venv .venv && .venv/Scripts/pip install maturin pytest geopandas
.venv/Scripts/maturin develop --release && .venv/Scripts/python -m pytest

cd js                                        # JS package (needs wasm-pack)
npm run build && npm test
```

- **Real-layer tests.** They are skipped unless you set `GEOAGRO_SMOOTH_FILE`
  (Python, any file GeoPandas reads) or `GEOAGRO_SMOOTH_GEOJSON` (JS).
- **Browser build.** To check it, serve `js/` and open `test/browser.html`.
- **README figures.** They come from `python docs/make_figures.py <layer>
  <class column>`. Run without arguments, it uses a synthetic map.
- **Releases.** Publishing a GitHub release publishes to PyPI and npm (see
  `.github/workflows/release.yml`). Bump the version in `Cargo.toml` and
  `js/package.json` first.

## License

MIT. The idea of smoothing raster-derived polygons comes from
[Smoothify](https://github.com/DPIRD-DMA/Smoothify) (MIT), which handles single
classes very well. This project extends it to multi-class coverages.
