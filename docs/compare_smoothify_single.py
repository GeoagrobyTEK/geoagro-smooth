"""Compares geoagro-smooth (with smooth_outline) and Smoothify on a single-class layer.

    pip install geoagro-smooth smoothify geopandas
    python docs/compare_smoothify_single.py water.gpkg 1     # a layer and its pixel size (m)

Single-class layers (water bodies, a crop mask) have no borders shared between
classes, so geoagro-smooth only changes them with smooth_outline=True. For
each tool it reports, in the layer's metric CRS:
- net area: change of the total area;
- moved: area between the original and the new outlines (symmetric difference);
- mean shift: moved area / original perimeter, the average distance the outline moved;
- self-overlap: area covered by two output polygons (inputs that touch at a corner
  can be pushed into each other);
- polygons: how many polygons come out (Smoothify merges the ones that touch);
- corner touches: pairs of output polygons that touch only at points, like
  pixels joined by a corner;
- vertices, time and how many polygons are invalid.
"""

import sys
import time
import warnings

import geopandas as gpd
import shapely

import geoagro_smooth

warnings.filterwarnings("ignore")


def measure(name, before, after, seconds):
    geoms = [g for g in after.geometry.values if g is not None and not g.is_empty]
    union_before = shapely.union_all(before.geometry.values)
    union_after = shapely.union_all(geoms)
    total = union_before.area
    perimeter = sum(g.length for g in shapely.get_parts(union_before.boundary))
    moved = union_before.symmetric_difference(union_after).area
    overlap = sum(g.area for g in geoms) - union_after.area
    verts = int(sum(shapely.get_num_coordinates(g) for g in geoms))
    invalid = sum(not g.is_valid for g in geoms)
    parts = [p for g in geoms for p in shapely.get_parts(g)]
    tree = shapely.STRtree(parts)
    i, j = tree.query(parts, predicate="touches")
    corner = sum(
        1 for a, b in zip(i, j) if a < b and shapely.intersection(parts[a], parts[b]).geom_type in ("Point", "MultiPoint")
    )
    print(
        f"{name:40} {(union_after.area / total - 1) * 100:+8.2f}% {moved / 1e4:9.2f} ha {moved / total * 100:6.2f}% "
        f"{moved / perimeter:7.2f} m {overlap:10.1f} m² {len(parts):>6,} {corner:>6,} {verts:>10,} {seconds * 1000:>9,.0f} {invalid:>4}"
    )


def main():
    path, pixel = sys.argv[1], float(sys.argv[2])
    gdf = gpd.read_file(path)
    metric = gdf.crs if gdf.crs.is_projected else gdf.estimate_utm_crs()
    before = gdf.to_crs(metric)
    wgs = gdf.to_crs(4326)
    n = int(shapely.get_num_coordinates(gdf.geometry.values).sum())
    print(f"\n{path}: {len(gdf)} polygons, {n:,} vertices, {before.area.sum() / 1e4:,.1f} ha, pixel {pixel:g} m\n")
    print(f"{'tool':40} {'net area':>9} {'moved':>19} {'mean shift':>9} {'self-overlap':>13} {'polys':>6} {'corner':>6} {'vertices':>10} {'ms':>9} inv.")
    measure("(original)", before, before, 0)

    for k in (1, 2, 4, 8):
        for reduce in (False, True):
            t = time.perf_counter()
            out = geoagro_smooth.smooth(wgs, scale=k * pixel, smooth_outline=True, reduce_vertices=reduce)
            dt = time.perf_counter() - t
            tag = ", reduce vertices" if reduce else ""
            measure(f"geoagro-smooth {k * pixel:g} m{tag}", before, out.to_crs(metric), dt)
    # Con las uniones por un vértice fijas (como antes de soltarlas).
    t = time.perf_counter()
    out = geoagro_smooth.smooth(wgs, scale=4 * pixel, smooth_outline=True, pin_corners=True)
    measure(f"geoagro-smooth {4 * pixel:g} m, pin corners", before, out.to_crs(metric), time.perf_counter() - t)

    import smoothify

    for merge in (True, False):
        t = time.perf_counter()
        out = smoothify.smoothify(before, segment_length=pixel, smooth_iterations=3, merge_collection=merge, num_cores=1)
        dt = time.perf_counter() - t
        measure(f"Smoothify, 3 iterations{'' if merge else ', no merge'}", before, out, dt)


if __name__ == "__main__":
    main()
