"""Builds the README figures that compare geoagro-smooth with Smoothify.

    pip install geoagro-smooth smoothify geopandas rasterio scipy matplotlib
    python docs/smoothify_figures.py [Water.gpkg]

- smoothify_coverage.png: the synthetic 5-class map (2 m pixels), Smoothify
  run class by class (merge_field) vs. geoagro-smooth at the scale
  recommended for pixels under 5 m (3 pixels).
- smoothify_water.png: Water.gpkg from Smoothify's examples (9 m pixels,
  one class), where pixels touch by a corner, at the scale recommended for
  pixels of 5 m or more (1 pixel). Only drawn when its path is
  given: https://github.com/DPIRD-DMA/Smoothify/tree/main/examples
"""

import sys
import time
import warnings
from pathlib import Path

import geopandas as gpd
import matplotlib
import numpy as np
import shapely

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

import geoagro_smooth

sys.path.insert(0, str(Path(__file__).parent))
from make_figures import synthetic_field  # noqa: E402

warnings.filterwarnings("ignore")
OUT = Path(__file__).parent / "images"
SMOOTHIFY = dict(smooth_iterations=3, num_cores=1)


def frame(ax, win, title):
    ax.set_xlim(win[0], win[2])
    ax.set_ylim(win[1], win[3])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title(title, fontsize=11)


def vertices(gdf):
    return int(shapely.get_num_coordinates(gdf.geometry.values).sum())


def timed(f):
    t = time.perf_counter()
    out = f()
    return out, time.perf_counter() - t


def coverage():
    import smoothify

    pixel = 2.0
    gdf, col = synthetic_field()
    utm = gdf.estimate_utm_crs()
    orig = gdf.to_crs(utm)
    field = shapely.union_all(orig.geometry.values)
    sm, t_sm = timed(lambda: smoothify.smoothify(orig, segment_length=pixel, merge_field=col, **SMOOTHIFY))
    ga, t_ga = timed(lambda: geoagro_smooth.smooth(gdf, scale=3 * pixel))
    ga = ga.to_crs(utm)

    cmap = ListedColormap(["#d7191c", "#fdae61", "#ffffbf", "#a6d96a", "#1a9641"])
    x0, y0, x1, y1 = orig.total_bounds
    w, h = x1 - x0, y1 - y0
    win = (x0 + 0.42 * w, y0 + 0.35 * h, x0 + 0.62 * w, y0 + 0.55 * h)

    def draw(ax, layer, title):
        d = layer.dissolve(col).reset_index()
        d.plot(ax=ax, column=col, cmap=cmap, vmin=0, vmax=4, edgecolor="white", linewidth=0.4)
        g = list(d.geometry.values)
        gaps = field.difference(shapely.union_all(g))
        over = [p for i in range(len(g)) for j in range(i + 1, len(g))
                for p in shapely.get_parts(g[i].intersection(g[j])) if p.area > 0.01]
        gpd.GeoSeries([gaps], crs=utm).plot(ax=ax, color="black")
        if over:
            gpd.GeoSeries(over, crs=utm).plot(ax=ax, color="#2b6cff")
        orig.boundary.plot(ax=ax, color="#333", linewidth=0.4, linestyle=(0, (2, 2)))
        frame(ax, win, title)
        return gaps.area, sum(p.area for p in over)

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6))
    draw(axes[0], orig, f"Polygonized raster (2 m pixels)\n{vertices(orig):,} vertices")
    gaps, over = draw(axes[1], sm, "")
    frame(axes[1], win, f"Smoothify, class by class\n{vertices(sm):,} vertices · {t_sm:.1f} s")
    axes[1].legend(
        handles=[Patch(color="black", label=f"gaps: {gaps:,.0f} m² ({gaps / field.area:.1%})"),
                 Patch(color="#2b6cff", label=f"overlaps: {over:,.0f} m² ({over / field.area:.1%})")],
        loc="lower left", fontsize=9, framealpha=0.95,
    )
    gaps, over = draw(axes[2], ga, "")
    frame(axes[2], win, f"geoagro-smooth, scale 6 m (3 pixels)\n{vertices(ga):,} vertices · {t_ga * 1000:.0f} ms")
    axes[2].legend(handles=[Patch(color="white", label=f"gaps: {gaps:,.0f} m², overlaps: {over:,.0f} m²")],
                   loc="lower left", fontsize=9, framealpha=0.95)
    fig.text(0.5, 0.02, f"Whole layer: {field.area / 1e4:.1f} ha, {len(gdf)} polygons, 5 classes. "
             "Dashed: the original pixel borders.", ha="center", fontsize=10, color="#444")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(OUT / "smoothify_coverage.png", dpi=100, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def water(path):
    import smoothify

    pixel = 9.0
    gdf = gpd.read_file(path)
    metric = gdf.crs
    orig = gdf.to_crs(metric)
    sm, t_sm = timed(lambda: smoothify.smoothify(orig, segment_length=pixel, **SMOOTHIFY))
    ga, t_ga = timed(lambda: geoagro_smooth.smooth(gdf.to_crs(4326), scale=pixel, smooth_outline=True))
    pinned = geoagro_smooth.smooth(gdf.to_crs(4326), scale=pixel, smooth_outline=True, pin_corners=True)
    ga, pinned = ga.to_crs(metric), pinned.to_crs(metric)

    # A spot where two polygons touch only by a corner.
    i, j = orig.sindex.query(orig.geometry, predicate="touches")
    p = next(
        x.centroid for a, b in zip(i, j) if a < b
        for x in [orig.geometry.values[a].intersection(orig.geometry.values[b])]
        if x.geom_type in ("Point", "MultiPoint")
    )
    r = 7 * pixel
    win = (p.x - r, p.y - r, p.x + r, p.y + r)
    variants = [
        (orig, f"Polygonized raster (9 m pixels)\n{len(orig)} polygons · {vertices(orig):,} vertices"),
        (sm, f"Smoothify (merges what touches)\n{len(sm)} polygons · {vertices(sm):,} vertices · {t_sm:.1f} s"),
        (ga, f"geoagro-smooth, scale 9 m (1 pixel)\n{len(ga)} polygons · {vertices(ga):,} vertices · {t_ga:.1f} s"),
        (pinned, "geoagro-smooth, pin_corners=True\nhangs from the corner"),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(18, 5.2))
    for ax, (layer, title) in zip(axes, variants):
        sub = layer[layer.intersects(shapely.box(*win))].reset_index(drop=True)
        sub.plot(ax=ax, column=sub.index, cmap="tab10", alpha=0.75, edgecolor="#1f4e79", linewidth=0.8)
        orig.boundary.plot(ax=ax, color="#333", linewidth=0.5, linestyle=(0, (2, 2)))
        ax.plot([p.x], [p.y], "k+", markersize=12)
        frame(ax, win, title)
    fig.text(0.5, 0.02, "Water bodies from Smoothify's examples (Water.gpkg). One color per polygon · "
             "+: where two polygons touch by a corner · dashed: the original pixel borders. "
             "Counts and times are for the whole layer.", ha="center", fontsize=10, color="#444")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(OUT / "smoothify_water.png", dpi=100, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def corner_points(gdf):
    """Points where two polygons (or two parts of one) touch only at a vertex."""
    geoms = [p for g in gdf.geometry.values for p in shapely.get_parts(g)]
    tree = shapely.STRtree(geoms)
    pts = []
    for i, j in zip(*tree.query(geoms, predicate="touches")):
        if i < j:
            pts += [p for p in shapely.get_parts(geoms[i].intersection(geoms[j])) if p.geom_type == "Point"]
    return pts


def field(path, col, pixel):
    """A field's zones, Smoothify by class vs. geoagro-smooth, where pixels touch by a corner."""
    import smoothify

    gdf = gpd.read_file(path).to_crs(4326)
    utm = gdf.estimate_utm_crs()
    orig = gdf.to_crs(utm)
    area = shapely.union_all(orig.geometry.values).area
    sm, t_sm = timed(lambda: smoothify.smoothify(orig, segment_length=pixel, merge_field=col, **SMOOTHIFY))
    ga, t_ga = timed(lambda: geoagro_smooth.smooth(gdf, scale=pixel))
    pinned = geoagro_smooth.smooth(gdf, scale=pixel, pin_corners=True).to_crs(utm)
    ga = ga.to_crs(utm)

    def gaps_overlaps(layer):
        d = layer.dissolve(col)
        g = list(d.geometry.values)
        gaps = shapely.union_all(orig.geometry.values).difference(shapely.union_all(g))
        over = [p for i in range(len(g)) for j in range(i + 1, len(g))
                for p in shapely.get_parts(g[i].intersection(g[j])) if p.area > 0.01]
        return gaps, over

    # The two corners where pinning or not changes the most.
    def change(p):
        w = p.buffer(2 * pixel)
        return sum(a.symmetric_difference(b).intersection(w).area for a, b in zip(ga.geometry, pinned.geometry))

    spots = []
    for p in sorted(corner_points(orig), key=change, reverse=True):
        if all(p.distance(q) > 8 * pixel for q in spots):
            spots.append(p)
    spots = spots[:2]
    classes = sorted(orig[col].unique())
    cmap = ListedColormap(plt.get_cmap("RdYlGn")(np.linspace(0.1, 0.9, len(classes))))
    stats = {}
    for name, layer in [("sm", sm), ("ga", ga)]:
        gaps, over = gaps_overlaps(layer)
        stats[name] = (gaps, over, gaps.area / area, sum(p.area for p in over) / area)
    variants = [
        (orig, None, f"Polygonized raster ({pixel:g} m pixels)\n{vertices(orig):,} vertices"),
        (sm, "sm", f"Smoothify, class by class\n{vertices(sm):,} vertices · gaps {stats['sm'][2]:.1%} · overlaps {stats['sm'][3]:.1%}"),
        (ga, "ga", f"geoagro-smooth {pixel:g} m (1 pixel)\n{vertices(ga):,} vertices · no gaps or overlaps"),
        (pinned, None, f"geoagro-smooth {pixel:g} m, pin_corners=True\nhangs from the corner"),
    ]
    fig, axes = plt.subplots(len(spots), 4, figsize=(18, 4.6 * len(spots)), squeeze=False)
    r = 4.5 * pixel
    for row, p in enumerate(spots):
        win = (p.x - r, p.y - r, p.x + r, p.y + r)
        for ax, (layer, key, title) in zip(axes[row], variants):
            layer.assign(_c=[classes.index(v) for v in layer[col]]).plot(
                ax=ax, column="_c", cmap=cmap, vmin=0, vmax=len(classes) - 1, edgecolor="white", linewidth=0.6)
            if key:
                gaps, over = stats[key][:2]
                gpd.GeoSeries([gaps], crs=utm).plot(ax=ax, color="black")
                if over:
                    gpd.GeoSeries(over, crs=utm).plot(ax=ax, color="#2b6cff")
            orig.boundary.plot(ax=ax, color="#333", linewidth=0.5, linestyle=(0, (2, 2)))
            ax.plot([p.x], [p.y], "k+", markersize=12)
            frame(ax, win, title if row == 0 else "")
    fig.text(0.5, 0.01, f"A field's management zones: {area / 1e4:.0f} ha, {len(classes)} classes. "
             "+: where pixels touch by a corner · black: gaps · blue: overlaps · dashed: the original pixel borders. "
             "Counts are for the whole layer.", ha="center", fontsize=10, color="#444")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUT / "smoothify_field.png", dpi=100, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"field: Smoothify {vertices(sm):,} vertices, gaps {stats['sm'][2]:.2%}, overlaps {stats['sm'][3]:.2%}, "
          f"{t_sm:.2f} s; geoagro {vertices(ga):,} vertices, gaps {stats['ga'][2]:.2%}, overlaps {stats['ga'][3]:.2%}, "
          f"{t_ga * 1000:.0f} ms; original {vertices(orig):,}")


if __name__ == "__main__":
    # python docs/smoothify_figures.py [Water.gpkg] [zones.geojson class pixel_m]
    coverage()
    if len(sys.argv) > 1:
        water(sys.argv[1])
    if len(sys.argv) > 4:
        field(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    print("ok")
