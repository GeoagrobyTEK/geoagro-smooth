"""Compares geoagro-smooth with Smoothify on the same classified layer.

    pip install geoagro-smooth smoothify geopandas rasterio scipy
    python docs/compare_smoothify.py                         # synthetic 5-class map, 2 m pixels
    python docs/compare_smoothify.py zones.gpkg class 2      # a layer, its class column, pixel size (m)

For each tool it reports, in a metric CRS:
- gaps: area of the original layer that no class covers afterwards;
- overlaps: area covered by two or more classes afterwards;
- changed class: area whose class is different afterwards (gaps included);
- outline: area between the original and the new outline of the layer;
- vertices, time and how many polygons are invalid.
"""

import sys
import time
import warnings
from pathlib import Path

import geopandas as gpd
import shapely

import geoagro_smooth

warnings.filterwarnings("ignore")


def load():
    if len(sys.argv) > 1:
        gdf = gpd.read_file(sys.argv[1])
        col = sys.argv[2] if len(sys.argv) > 2 else gdf.columns[0]
        pixel = float(sys.argv[3]) if len(sys.argv) > 3 else None
        return gdf.to_crs(4326), col, pixel, Path(sys.argv[1]).name
    sys.path.insert(0, str(Path(__file__).parent))
    from make_figures import synthetic_field

    gdf, col = synthetic_field()
    return gdf, col, 2.0, "synthetic (2 m pixels)"


def by_class(gdf, col):
    return gdf.dissolve(col).geometry


def measure(name, before, after, seconds):
    """`before` and `after`: GeoSeries indexed by class, in a metric CRS."""
    after = after.reindex(before.index)
    union_before = shapely.union_all(before.values)
    union_after = shapely.union_all([g for g in after.values if g is not None])
    covered = sum(g.area for g in after.values if g is not None)
    overlaps = covered - union_after.area
    gaps = union_before.difference(union_after).area
    changed = sum(b.difference(a).area if a is not None else b.area for b, a in zip(before.values, after.values))
    outline = union_before.symmetric_difference(union_after).area
    verts = int(sum(shapely.get_num_coordinates(g) for g in after.values if g is not None))
    invalid = int(sum(not g.is_valid for g in after.values if g is not None))
    total = union_before.area
    pct = lambda v: f"{v / 1e4:8.3f} ha {v / total * 100:6.2f}%"
    print(f"{name:44} {pct(gaps)} {pct(overlaps)} {pct(changed)} {pct(outline)} {verts:>8} {seconds * 1000:>8.0f} {invalid:>4}")


def main():
    gdf, col, pixel, label = load()
    utm = gdf.estimate_utm_crs()
    before = by_class(gdf.to_crs(utm), col)
    n_before = int(shapely.get_num_coordinates(gdf.geometry.values).sum())
    print(f"\n{label}: {len(gdf)} polygons, {before.size} classes, {n_before:,} vertices, "
          f"{shapely.union_all(before.values).area / 1e4:.1f} ha, pixel {pixel or 'auto'} m\n")
    hdr = ["tool", "gaps", "overlaps", "changed class", "outline", "vertices", "ms", "inv."]
    print(f"{hdr[0]:44} {hdr[1]:>16} {hdr[2]:>16} {hdr[3]:>16} {hdr[4]:>16} {hdr[5]:>8} {hdr[6]:>8} {hdr[7]:>4}")

    scales = [pixel, 3 * pixel, 5 * pixel] if pixel else [4.0, 8.0, 20.0]
    for scale in scales:
        for kw, tag in [({}, ""), ({"reduce_vertices": True}, ", reduce vertices"), ({"smooth_outline": True}, ", outline")]:
            t = time.perf_counter()
            out = geoagro_smooth.smooth(gdf, scale=scale, **kw)
            dt = time.perf_counter() - t
            measure(f"geoagro-smooth {scale:g} m{tag}", before, by_class(out.to_crs(utm), col), dt)

    import smoothify

    for iterations in (3, 5):
        t = time.perf_counter()
        out = smoothify.smoothify(gdf.to_crs(utm), segment_length=pixel, smooth_iterations=iterations,
                                  merge_field=col, num_cores=1)
        dt = time.perf_counter() - t
        measure(f"Smoothify, {iterations} iterations, by class", before, by_class(out, col), dt)


if __name__ == "__main__":
    main()
