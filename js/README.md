# geoagro-smooth

Topology-preserving smoothing of polygon coverages, such as the polygons you
get from polygonizing a classified raster (yield maps, NDVI zones,
prescriptions). One Rust engine with packages for **Python** and
**JavaScript**.

Smoothing each polygon on its own, as tools like
[Smoothify](https://github.com/DPIRD-DMA/Smoothify) do, works well for a single
class. With several classes, though, two neighbors rebuild their shared border
in different ways, which leaves gaps and overlaps between them.
`geoagro-smooth` smooths every border shared by two polygons **once** and gives
the same result to both, so the coverage keeps fitting together.

- Borders between polygons lose the pixel stairs. The curve runs through the
  middle of the steps, so little area changes class.
- The outline of the coverage and uncovered holes are left as they are.
- Nodes, where three or more polygons meet, do not move.
- The output has no gaps, overlaps or self-intersections. When smoothing an
  edge would break that, the edge is redone with a smaller scale, down to
  leaving it as it was.
- Inputs with real-world defects are handled:
  - coordinates rounded to ~1 cm;
  - T-junctions, where one side has a vertex the neighbor lacks;
  - dust-sized polygons left by the polygonization.

> **Coordinates:** only WGS84 (EPSG:4326, longitude/latitude) is supported for
> now. Reproject first (`gdf.to_crs(4326)`). Distances are in meters.

## Python

```bash
pip install "git+https://github.com/GeoagrobyTEK/geoagro-smooth#subdirectory=python"
```

Installing from git compiles the engine, so it needs a Rust toolchain. The
PyPI wheels will not.

```python
import geopandas as gpd
import geoagro_smooth

zones = gpd.read_file("yield_zones.shp").to_crs(4326)

smoothed = geoagro_smooth.smooth(zones, scale=10)            # GeoDataFrame, same columns
simple = geoagro_smooth.smooth(zones, scale=2, mode="simplify")

result = geoagro_smooth.smooth_with_stats(zones, scale=10)
print(result.swapped_area_m2 / 10_000, "ha changed class")
```

`smooth` accepts a GeoDataFrame, a GeoSeries, a sequence of shapely Polygon or
MultiPolygon (`None` allowed), or a single geometry. It returns a copy of the
same type.

## JavaScript (Node and browsers)

```bash
npm install geoagro-smooth
```

```js
import { ready, smooth, smoothWithStats } from "geoagro-smooth";

await ready; // loads the WebAssembly engine (immediate in Node)
const smoothed = smooth(featureCollection, { scale: 10 });
const { data, swappedAreaM2 } = smoothWithStats(featureCollection, { scale: 10 });
```

`smooth` accepts a FeatureCollection, a Feature, an array of Features, or
GeoJSON Polygon or MultiPolygon geometries. It returns a copy with the same
shape, and properties are kept. TypeScript types are included.

## Rust

```rust
use geoagro_smooth::{smooth_coverage, Mode};

let out = smooth_coverage(&zones, 10.0, Mode::Smooth)?; // zones: Vec<Vec<Polygon>>
```

## Parameters

| | |
|---|---|
| `scale` | Meters. In `smooth` mode it is the smoothing scale, and 3 to 5 times the pixel size works well. In `simplify` mode it is the Douglas-Peucker tolerance. `0` returns the input unchanged. |
| `mode` | `"smooth"` (default) gives curved borders without stairs. `"simplify"` gives fewer vertices and straight borders. |

Each input geometry is one *zone*: a class, a feature, or a single polygon.
Neighbors must share their border vertices, as they do when they come from the
same raster. The engine also adds the vertex that is missing at a T-junction.

## How it works

1. **Topology.**
   - Rings are split into *edges* between nodes.
   - An edge used by two different zones is shared; the others (the outline,
     uncovered holes) are left untouched.
   - Vertices within 5 cm of a neighbor's side are inserted into it.
   - Rings under 0.01 m² are dropped.
2. **Smoothing.** Each shared edge is processed in a local metric projection,
   with its end nodes fixed:
   - it is resampled every `scale / 2`;
   - it is smoothed with Taubin's λ|μ filter (20 passes). This low-pass filter
     does not shrink shapes, unlike Chaikin's or plain Laplacian smoothing;
   - extra vertices are removed with Douglas-Peucker at `scale / 10`.
3. **Checks.** The result is checked for:
   - crossings between any edges;
   - rings changing area by more than 20%;
   - holes left outside their polygon.

   Edges with problems get half the scale, and this repeats until nothing
   conflicts.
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

The real-layer tests are skipped unless you set `GEOAGRO_SMOOTH_FILE` (Python,
any file GeoPandas reads) or `GEOAGRO_SMOOTH_GEOJSON` (JS). To check the
browser build, serve `js/` and open `test/browser.html`.

## License

MIT. The idea of smoothing raster-derived polygons comes from
[Smoothify](https://github.com/DPIRD-DMA/Smoothify) (MIT).
