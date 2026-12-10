# geoagro-smooth

[![Try it in your browser](https://img.shields.io/badge/try_it-in_your_browser-2e9b4e?logo=leaflet&logoColor=white)](https://geoagrobytek.github.io/geoagro-smooth/)
[![PyPI](https://img.shields.io/pypi/v/geoagro-smooth?logo=pypi&logoColor=white&label=PyPI&color=2e9b4e)](https://pypi.org/project/geoagro-smooth/)
[![npm](https://img.shields.io/npm/v/geoagro-smooth?logo=npm&label=npm&color=2e9b4e)](https://www.npmjs.com/package/geoagro-smooth)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-3776ab?logo=python&logoColor=white)](https://pypi.org/project/geoagro-smooth/)
[![Node 18+](https://img.shields.io/badge/node-18%2B-5fa04e?logo=nodedotjs&logoColor=white)](https://www.npmjs.com/package/geoagro-smooth)
[![Rust + WebAssembly](https://img.shields.io/badge/engine-Rust_%2B_WebAssembly-b7410e?logo=rust&logoColor=white)](https://github.com/GeoagrobyTEK/geoagro-smooth/tree/main/core)
[![CI](https://github.com/GeoagrobyTEK/geoagro-smooth/actions/workflows/ci.yml/badge.svg)](https://github.com/GeoagrobyTEK/geoagro-smooth/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](https://github.com/GeoagrobyTEK/geoagro-smooth/blob/main/LICENSE)

**Smooth the pixel stairs out of polygonized classified rasters (yield maps,
NDVI zones, prescriptions) without opening gaps or overlaps between classes.**
One Rust engine, with packages for Python and JavaScript.

![A 5-class yield map before and after smoothing](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/before_after.png)

```python
import geoagro_smooth
smoothed = geoagro_smooth.smooth(zones_gdf, scale=6)   # GeoDataFrame in, GeoDataFrame out
```

```js
import { ready, smooth } from "geoagro-smooth";
await ready;
const smoothed = smooth(featureCollection, { scale: 6 }); // GeoJSON in, GeoJSON out
```

**[Try it in your browser](https://geoagrobytek.github.io/geoagro-smooth/)** with your own layer (zipped
shapefile or GeoJSON) or a sample map. Nothing is uploaded: it runs on your
machine.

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
  - Pixels joined only by a corner come apart a little instead of hanging
    from that point. Where two classes meet in a checkerboard, the pair with
    more area stays joined through the corner and the other comes apart.
  - The field outline and uncovered holes are left exactly as they are
    (unless you ask to smooth them too).
- **Small patches removed (optional).** With `min_area`, single pixels and
  specks are merged into the neighbor they share the most border with before
  smoothing, like a raster sieve but on the polygons. In noisy maps (quantile
  zones on 10 m pixels) they pin the borders at every corner; without them
  the borders come out round.
- **Valid output.**
  - There are never gaps, overlaps or self-intersections.
  - A border whose smoothing would cause a problem is redone at a smaller
    scale, down to leaving it as it was. An outline that only crosses
    something in a few places is first cut there, so only those stretches
    get less smoothing.
- **Little area changes class.**
  - Borders are smoothed with Taubin's filter, which does not shrink shapes,
    so they run through the middle of the pixel stairs.
  - In the map above, 6.0% of the area changes class at a 6 m scale (3
    pixels).
- **Handles real-world inputs.**
  - Coordinates rounded to ~1 cm.
  - T-junctions, where one side of a border has a vertex the other lacks.
  - Dust-sized polygons left over by the polygonization.
  - Field boundaries digitized one by one, which touch or overlap a little
    without sharing vertices: with `smooth_outline`, each outline is smoothed
    except right where it meets its neighbor.
  - Holes given to the wrong polygon of a MultiPolygon, as some shapefile
    readers do.
- **Fast.** A 51 ha, 7-class field map (27,000 vertices) takes about 35 ms
  in Python and 60 ms in JavaScript (20 and 35 ms with `reduce_vertices`).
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

# 2 m pixels: scale = 3 pixels (see "Choosing the scale")
smoothed = geoagro_smooth.smooth(zones, scale=6)                  # curved borders
lighter = geoagro_smooth.smooth(zones, scale=6, reduce_vertices=True)  # curved, fewer vertices
rounded = geoagro_smooth.smooth(zones, scale=6, smooth_outline=True)  # the field outline too
cleaned = geoagro_smooth.smooth(zones, scale=6, min_area=16)  # first merge patches under 4 pixels
simplified = geoagro_smooth.smooth(zones, scale=6, mode="simplify")  # straight borders

result = geoagro_smooth.smooth_with_stats(zones, scale=6)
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

const smoothed = smooth(featureCollection, { scale: 6 });
const lighter = smooth(featureCollection, { scale: 6, reduceVertices: true });
const rounded = smooth(featureCollection, { scale: 6, smoothOutline: true });
const cleaned = smooth(featureCollection, { scale: 6, minArea: 16 }); // first merge patches under 4 pixels
const { data, swappedAreaM2 } = smoothWithStats(featureCollection, { scale: 6, mode: "smooth" });
```

`smooth` accepts:
- a FeatureCollection, a Feature or an array of Features;
- GeoJSON Polygon or MultiPolygon geometries.

It returns a copy with the same shape and keeps the properties. TypeScript
types are included. In browsers it loads as an ES module and fetches its
`.wasm` file from next to it.

### Rust

```rust
use geoagro_smooth::{smooth_coverage, smooth_coverage_with, Mode, Options};

let out = smooth_coverage(&zones, 6.0, Mode::Smooth)?; // zones: Vec<Vec<Polygon>>
println!("{} m² changed class", out.swapped_area_m2);

let reduce = Options { reduce_vertices: true, ..Options::default() };
let lighter = smooth_coverage_with(&zones, 6.0, reduce)?;

let sieve = Options { min_area_m2: 16.0, ..Options::default() };
let cleaned = smooth_coverage_with(&zones, 6.0, sieve)?;
```

## Choosing the scale

![Smoothing scales and modes](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/scales.png)

<sub>2 m pixels at 1, 3 and 5 pixels, and `"simplify"` at 3 pixels. The dashed
lines are the original pixel borders.</sub>

- **`scale` is in meters.** Start from the pixel size of the raster the
  zones come from:

  | Pixel size | Recommended `scale` | Example |
  |---|---|---|
  | 5 m or more | **1 pixel** | 10 m for Sentinel-2, 30 m for Landsat |
  | under 5 m | **3 pixels** | 6 m for 2 m pixels, 1.5 m for 0.5 m drone imagery |

  - At 1 pixel the borders stay closest to the raster. Only the one-pixel
    teeth go away: where a border crosses the grid at a gentle slope, its
    steps span several pixels and stay visible, rounded. With large pixels
    that is usually what you want; with small ones it still looks stepped,
    so use 3 pixels.
  - Larger values give rounder shapes, but more area changes class.
  - The [test bench](https://geoagrobytek.github.io/geoagro-smooth/) estimates the pixel size of a layer and starts
    from the recommended scale.
- **By default the borders keep their vertex density**: each shared border
  keeps at least as many vertices as it had, spread along the curve, so the
  curves look smooth up close. **`reduce_vertices=True`** (`reduceVertices:
  true` in JavaScript) smooths the same way and then drops the vertices the
  curve does not need: several times fewer vertices and smaller files, with
  borders that look polygonal when zoomed in.
- **`smooth_outline=True`** (`smoothOutline: true`) also smooths (or
  simplifies) the outline of the layer and the holes no class covers. By
  default they keep the exact field boundary. The area gained or lost there
  counts in the swapped area. It also works on a layer of field boundaries
  drawn separately: where two outlines touch or overlap without sharing
  vertices, the stretch around the contact (one `scale` to each side, out to
  the next original vertex) stays as it was, and the rest of each outline is
  smoothed.
- **`pin_corners=True`** (`pinCorners: true`) keeps fixed the vertices
  where polygons only touch: two pixels joined by a corner, or a hole that
  touches the edge of its polygon. By default they are free, so the borders
  run past them and the parts come apart a little. Fixed, a pixel joined by a
  corner gets rounded hanging from that point. A checkerboard of two classes
  (four parts around a vertex, each class's two in diagonal) is resolved by
  default too: the pair with more area stays joined through the corner, with
  a neck, and the other pair comes apart. With `pin_corners=True`, or in
  `"simplify"` mode, the four parts stay hanging from the vertex.

  ![pin_corners on and off, in the test bench](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/pin_corners.png)

  <sub>A field's zones with 20 m pixels, smoothed at 20 m. Dashed: the original
  pixel borders.</sub>
- **`mode="simplify"`** gives fewer vertices and straight borders
  (Douglas-Peucker with tolerance `scale`). It is useful when the output feeds
  machinery with vertex limits.
- **`smooth_with_stats` / `smoothWithStats`** report the area that changed
  class, so you can choose the scale with a number in hand.

## Removing small patches

Maps made from large pixels with many classes (quantile zones on 10 m
Sentinel-2 pixels, for example) are full of single pixels and specks. Every
corner where three or four classes meet is a node that does not move, so the
borders between those specks are single pixel sides that cannot curve, and
the map looks half smoothed whatever the scale.

![A noisy 5-class map with 10 m pixels, smoothed without and with a minimum area](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/min_area.png)

<sub>A synthetic map of 5 quantile classes on 10 m pixels, smoothed at 10 m.
Dashed: the original pixel borders. Without a minimum area, every speck is
rounded into a little blob; with `min_area=400` (4 pixels), they join their
neighbors and the borders between the large zones come out round. Script:
`docs/min_area_figure.py`.</sub>

**`min_area`** (square meters; `minArea` in JavaScript, `min_area_m2` in Rust)
merges every polygon smaller than that into the neighbor it shares the
longest border with, before smoothing:

- The smallest goes first. A patch that grows by taking in another is checked
  again, and merges in turn if it is still too small.
- Ties go to the larger neighbor.
- When a patch leaves, the neighbor that takes it in may end up touching
  another part of its own class along a border (the patch was keeping them
  apart): they are dissolved into one polygon.
- Parts that touch only by a corner count as separate patches (4-connected),
  as `gdal_polygonize` makes them.
- A patch that touches no other class (an island in the outline or in a hole
  without data) stays. Holes without data are not filled.
- The merged area counts in the swapped area.

Think of it in pixels: `min_area = N × pixel²`. 2 to 4 pixels remove the
noise; larger values also give up real detail, and the swapped area grows
fast. On a 27 ha field of 5 quantile classes with 10 m pixels (172 patches),
smoothed at 10 m:

| `min_area` | Patches left | Area that changes class |
|---|---|---|
| 0 | 159 (joined checkerboards only) | 1.0 ha |
| 400 m² (4 pixels) | 76 | 2.3 ha |
| 1000 m² (10 pixels) | 35 | 4.3 ha |

It plays the role of `gdal_sieve`, but on the polygons, so it needs no
raster. A removed patch goes whole to one neighbor, and connectivity is
always 4. If you have the raster, sieving it before polygonizing and then
smoothing here also works.

## Parameters

| Parameter | Description |
|---|---|
| `scale` | Meters. In `"smooth"` mode it is the smoothing scale; in `"simplify"` mode it is the Douglas-Peucker tolerance. `0` returns the input unchanged. Recommended: 1 pixel for pixels of 5 m or more, 3 pixels for smaller ones. |
| `mode` | `"smooth"` (default): curved borders without stairs. `"simplify"`: fewer vertices, straight borders. |
| `reduce_vertices` / `reduceVertices` | Only for `"smooth"`. `False` (default): every shared border keeps at least as many vertices as it had, spread along the curve. `True`: drop the vertices the curve does not need. `"simplify"` always reduces vertices, so it rejects `False`. |
| `min_area` / `minArea` | Square meters (`min_area_m2` in Rust). Before reshaping, merge every polygon smaller than this into the neighbor it shares the longest border with, smallest first, and dissolve the parts of a class left touching. `0` (default): off. See "Removing small patches". |
| `pin_corners` / `pinCorners` | `False` (default): where polygons only touch at a vertex (pixels joined by a corner, a hole touching its polygon's edge), the borders run past it and come apart a little; in a checkerboard of two classes, when smoothing, the pair with more area stays joined and the other comes apart. `True`: those vertices stay fixed. Other vertices where different polygons meet along borders are always fixed. |
| `smooth_outline` / `smoothOutline` | `False` (default): the outline of the layer and uncovered holes are left exactly as they are. `True`: they are reshaped like the shared borders, with the points where they meet a shared border fixed. Where an outline touches another polygon without sharing vertices, only the stretch around the contact is left as it was. |

Each input geometry is one **zone**: a class (MultiPolygon), a feature, or a
single polygon. Neighbors must share their border vertices, as they do when
they come from the same raster (for example `gdal_polygonize`,
`rasterio.features.shapes`, or the vectorizer of your platform). Missing
vertices at T-junctions are added automatically.

## Compared with Smoothify

[Smoothify](https://github.com/DPIRD-DMA/Smoothify) smooths each polygon on
its own (Chaikin's corner cutting), which works very well for a single class.

**Several classes.** Smoothify can run class by class (`merge_field`), but the
two sides of a shared border are rebuilt separately and do not match.

![Smoothify class by class vs. geoagro-smooth on a 5-class map](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/smoothify_coverage.png)

The same happens on a real field's management zones (20 m pixels), here
where pixels of a class touch only by a corner:

![Smoothify class by class vs. geoagro-smooth on a field's zones, where pixels touch by a corner](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/smoothify_field.png)

**One class.** On Smoothify's own example of water bodies (9 m pixels), the
difference is where pixels touch only by a corner. Smoothify merges those
polygons by default (`merge_collection=True`). geoagro-smooth keeps them apart
and lets each one round off on its own (or, with `pin_corners=True`, keeps
them joined at that point).

![Smoothify vs. geoagro-smooth on water bodies with pixels joined by a corner](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/smoothify_water.png)

| Layer | Tool | Gaps / overlaps | Border moved | Vertices | Time |
|---|---|---|---|---|---|
| 5 classes, 2 m pixels, 10.6 ha | Smoothify 0.3, 3 iterations, by class | 1.6% / 1.6% | | 90,002 | 0.4 s |
| | geoagro-smooth, 6 m (3 pixels) | 0 / 0 | | 12,926 | 8 ms |
| | same, `reduce_vertices=True` | 0 / 0 | | 5,398 | 7 ms |
| Field zones, 3 classes, 20 m pixels, 87 ha | Smoothify 0.3, 3 iterations, by class | 2.7% / 2.1% | | 6,678 | 40–70 ms |
| | geoagro-smooth, 20 m (1 pixel) | 0 / 0 | | 2,252 | 1–2 ms |
| | same, `reduce_vertices=True` | 0 / 0 | | 884 | 1 ms |
| Water bodies, 9 m pixels, 625 polygons | Smoothify 0.3, 3 iterations | – / 0 | 1.52% | 422,509 | 1.5–2.3 s |
| | geoagro-smooth, 9 m (1 pixel) | – / 0 | 0.43% | 227,891 | 0.9–1.3 s |
| | same, `reduce_vertices=True` | – / 0 | 0.48% | 72,543 | 0.3–0.5 s |
| Water bodies (NAIP), 1 m pixels, 114 polygons | Smoothify 0.3, 3 iterations | – / 0 | 0.52% | 572,619 | 2.8–3.3 s |
| | geoagro-smooth, 3 m (3 pixels) | – / 0 | 0.46% | 114,574 | 0.4–0.5 s |
| | same, `reduce_vertices=True` | – / 0 | 0.49% | 28,562 | 0.2–0.3 s |

<sub>Gaps only apply to several classes. Border moved: area between the original and the smoothed borders, as a share
of the layer. Times on one core of the same machine; they vary between runs.
The single-class runs smooth the outline too (`smooth_outline=True`). The water layers are from
Smoothify's repository (`examples/Water.gpkg` and
`tests/test_data/naip_owm_water_bodies.geojson`). Scripts:
`docs/compare_smoothify.py`, `docs/compare_smoothify_single.py` and
`docs/smoothify_figures.py`.</sub>

## Test bench

**[Open it in your browser](https://geoagrobytek.github.io/geoagro-smooth/)**: load a layer and try the options live
on a map, without installing anything.

![The test bench, on the sample map at 6 m with the original borders and the vertices shown](https://raw.githubusercontent.com/GeoagrobyTEK/geoagro-smooth/main/docs/images/test_bench.png)

- Loads a zipped shapefile, `.shp` + `.dbf` + `.prj`, or GeoJSON, in any CRS
  with a `.prj`, or a sample map.
- Estimates the pixel size and starts from the recommended scale. The
  minimum area slider moves one pixel at a time and says how many pixels it
  is.
- Counts the patches (polygon parts) before and after.
- Shows vertices, area that changed class, time and file sizes before and
  after, and downloads the result as GeoJSON.
- Writes the Python and JavaScript code for the options you chose.
- The side panel can be resized by dragging its edge (double-click resets it).
- Keeps the options in the address, so a link reopens the same settings.

To run it from a clone of this repository (needs Rust and
[wasm-pack](https://rustwasm.github.io/wasm-pack/)):

```bash
cd js && npm run demo     # builds the engine and opens http://127.0.0.1:8765/demo/
```

## How it works

0. **Clean-up** (optional, before anything else).
   - With `min_area`, the patches under it are merged into their neighbors,
     smallest first. Each merged group is rebuilt from the sides its parts do
     not share with each other; where it touches itself at a corner it is
     split there, into separate polygons or into an outer ring and a hole
     that touches it.
   - When smoothing, without `pin_corners`, each checkerboard of two zones is
     resolved: the two polygons of the pair with more area become one, whose
     ring passes twice through the vertex (if that pair is already joined
     elsewhere, the other pair is tried, since joining it again would wall
     in the other zone). That vertex is then not a node, so smoothing opens a
     neck there and the other pair comes apart. A ring that still passes
     twice through a vertex at the end is split there.
1. **Topology.**
   - Rings are split into *edges* between *nodes*, the points where three or
     more zones meet. A vertex where rings only touch (pixels joined by a
     corner) is not a node, unless `pin_corners` is on.
   - An edge used by two different zones is *shared*. The others (the outline,
     uncovered holes) are left untouched, unless `smooth_outline` is on.
   - Vertices within 5 cm of a neighbor's side are inserted into it.
   - Rings under 0.01 m² are dropped.
2. **Smoothing.** Each shared edge (with `smooth_outline`, every edge) is
   processed in a local metric projection, with its two end nodes fixed:
   - it is resampled every `scale / 2`;
   - it is smoothed with Taubin's λ|μ filter (20 passes), a low-pass filter
     that, unlike Chaikin's or plain Laplacian smoothing, does not shrink
     shapes;
   - if fewer points remain than the edge had, a Catmull-Rom spline is
     drawn through them and split into as many equal pieces as the edge had;
   - or, with `reduce_vertices` on, extra vertices are removed with
     Douglas-Peucker at `scale / 10`.
3. **Checks.** The result is checked for:
   - crossings between any edges;
   - rings changing area by more than 20%;
   - holes left outside their polygon.

   Edges with problems are redone at half the scale, and this repeats until
   nothing conflicts. An outline edge (with `smooth_outline`) that only
   crosses something is first cut at its original vertices, one `scale` to
   each side of every crossing; only the pieces with a crossing are redone at
   half the scale, and the rest keep theirs. Without this, a field boundary
   that grazes its neighbor's would be left entirely as it was.
4. **Assembly.** Every zone is rebuilt from the same reshaped edges.

The *swapped area* is the area between the original and the new borders, which
is the area that changed zone (with `smooth_outline`, plus the area that
entered or left the layer at its outline; with `min_area`, plus the area of
the merged patches).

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
- **Browser build.** To check it, run `npm run serve` in `js/` and open
  `/test/browser.html`.
- **Test bench.** `js/demo/`, published on GitHub Pages by
  `.github/workflows/pages.yml` on every push to `main` that touches the
  engine or the JS package. `npm run serve` serves it without rebuilding.
- **README figures.** They come from `python docs/make_figures.py <layer>
  <class column>` (run without arguments, it uses a synthetic map) and
  `python docs/smoothify_figures.py <Water.gpkg> <zones> <class column>
  <pixel m>`. The screenshots of the test bench are taken with a headless
  browser: the page takes `url`, `scale`, `mode`, `reduce`, `outline`, `pin`,
  `verts` and `view=lat,lng,zoom` in the address.
- **Releases.** Publishing a GitHub release publishes to PyPI and npm (see
  `.github/workflows/release.yml`). Bump the version in `Cargo.toml` and
  `js/package.json` first.

## Contributing

Contributions are welcome: bug reports, layers that smooth badly, fixes and
new features.

- **Issues.** Open an [issue](https://github.com/GeoagrobyTEK/geoagro-smooth/issues)
  for bugs and ideas. For a layer that gives a bad result, attach it (or a
  small cut of it) with the options you used, or a link from the
  [test bench](https://geoagrobytek.github.io/geoagro-smooth/), which keeps
  the options in the address.
- **Pull requests.** Fork the repository, make your change on a branch and
  open a pull request against `main`. For larger changes, open an issue first
  to agree on the approach.
  - Add or update tests, and run them as in [Development](#development):
    `cargo test`, `cargo clippy -- -D warnings`, `pytest` and `npm test`.
  - Keep the Python and JavaScript packages in step: an option added to one
    goes to the other, with the same default.
  - If the change affects the README figures or the numbers in it, update
    them too.
- **Review.** `main` is protected: every change goes through a pull request,
  CI has to pass, and it needs the approval of the maintainer (see
  [`.github/CODEOWNERS`](.github/CODEOWNERS)) before it is merged. CI runs on
  pull requests from first-time contributors once a maintainer approves it.
- **Releases** are made by the maintainer; contributors don't need to bump
  versions.

## License

MIT. The idea of smoothing raster-derived polygons comes from
[Smoothify](https://github.com/DPIRD-DMA/Smoothify) (MIT), which handles single
classes very well. This project extends it to multi-class coverages.

## Author

Developed by [Mariano Bonelli](https://www.linkedin.com/in/mariano-francisco-bonelli/).
