"""Builds the README figures.

    pip install geoagro-smooth rasterio scipy matplotlib geopandas
    python docs/make_figures.py                      # synthetic classified raster
    python docs/make_figures.py zones.shp Class      # a real layer and its class column

The zoomed panels are placed with ZOOMS, as fractions of the layer extent
(x, y, width, height).
"""

import sys
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import shapely
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

import geoagro_smooth

OUT = Path(__file__).parent / "images"
ZOOMS = {
    "hero": (0.36, 0.30, 0.22, 0.18),
    "compare": (0.50, 0.38, 0.28, 0.24),
    "scales": (0.24, 0.62, 0.14, 0.12),
}
PIXEL_M = 2
SCALE_M = 3 * PIXEL_M  # the recommended scale for pixels under 5 m


def synthetic_field(h=140, w=220, seed=11, pixel_m=2.0):
    """A yield-like map: a smooth random surface cut into 5 classes, inside a field outline."""
    import rasterio.features
    from rasterio.transform import from_origin
    from scipy.ndimage import gaussian_filter

    lon0, lat0 = -61.0, -36.0
    dlat = pixel_m / 111_319.49
    dlon = dlat / np.cos(np.radians(lat0))
    rng = np.random.default_rng(seed)
    surface = gaussian_filter(rng.normal(size=(h, w)), 10) + 0.35 * gaussian_filter(rng.normal(size=(h, w)), 3)
    yy, xx = np.mgrid[0:h, 0:w]
    inside = (xx > 4) & (xx < w - 5) & (yy > 4) & (yy < h - 5) & (xx + yy > 40) & (xx - yy < w - 30)
    classes = np.digitize(surface, np.quantile(surface[inside], [0.15, 0.35, 0.65, 0.85])).astype(np.uint8)
    classes = rasterio.features.sieve(classes, 6, mask=inside)
    transform = from_origin(lon0, lat0 + h * dlat, dlon, dlat)
    rows = [
        (shapely.geometry.shape(g), int(v))
        for g, v in rasterio.features.shapes(classes, mask=inside, connectivity=4, transform=transform)
    ]
    return gpd.GeoDataFrame({"class": [v for _, v in rows]}, geometry=[g for g, _ in rows], crs=4326), "class"


def chaikin(coords, iterations=3):
    pts = np.asarray(coords)[:-1]
    for _ in range(iterations):
        nxt = np.roll(pts, -1, axis=0)
        pts = np.column_stack([0.75 * pts + 0.25 * nxt, 0.25 * pts + 0.75 * nxt]).reshape(-1, 2)
    return np.vstack([pts, pts[:1]])


def each_polygon_on_its_own(gdf, tolerance_m):
    """The usual approach: simplify and round every polygon independently."""
    tol = tolerance_m / 111_319.49

    def smooth(p):
        p = p.simplify(tol)
        if p.is_empty:
            return p
        return shapely.Polygon(chaikin(p.exterior.coords), [chaikin(r.coords) for r in p.interiors]).buffer(0)

    parts = gdf.explode(index_parts=False)
    return parts.assign(geometry=[smooth(p) for p in parts.geometry])


class Layer:
    def __init__(self, gdf, class_col):
        self.gdf = gdf
        values = sorted(gdf[class_col].unique())
        gdf["_rank"] = [values.index(v) for v in gdf[class_col]]
        self.n = len(values)
        self.cmap = ListedColormap(plt.get_cmap("RdYlGn")(np.linspace(0.04, 0.96, self.n)))
        self.utm = gdf.estimate_utm_crs()
        self.bounds = gdf.total_bounds

    def area_m2(self, geom):
        return gpd.GeoSeries([geom], crs=4326).to_crs(self.utm).area.iloc[0]

    def window(self, name):
        fx, fy, fw, fh = ZOOMS[name]
        x0, y0, x1, y1 = self.bounds
        return (x0 + fx * (x1 - x0), x0 + (fx + fw) * (x1 - x0), y0 + fy * (y1 - y0), y0 + (fy + fh) * (y1 - y0))

    def draw(self, ax, gdf, title, window=None, original=None):
        gdf.plot(ax=ax, column="_rank", cmap=self.cmap, vmin=0, vmax=self.n - 1, edgecolor="#222", linewidth=0.5)
        if original is not None:
            original.boundary.plot(ax=ax, color="#222", linewidth=0.5, linestyle=(0, (2, 2)), alpha=0.55)
        ax.set_title(title, fontsize=12)
        ax.set_axis_off()
        if window:
            ax.set_xlim(window[0], window[1])
            ax.set_ylim(window[2], window[3])

    def gaps_and_overlaps(self, result):
        field = shapely.union_all(self.gdf.geometry.values)
        geoms = [g for g in result.geometry.values if not g.is_empty]
        gaps = field.difference(shapely.union_all(geoms))
        tree = shapely.STRtree(geoms)
        pairs = zip(*tree.query(geoms, predicate="intersects"))
        overlaps = shapely.union_all([geoms[i].intersection(geoms[j]) for i, j in pairs if i < j])
        return shapely.union_all(shapely.get_parts(gaps)[shapely.area(shapely.get_parts(gaps)) > 0]), overlaps


def vertices(gdf):
    return int(shapely.get_num_coordinates(gdf.geometry.values).sum())


def main():
    if len(sys.argv) > 1:
        gdf = gpd.read_file(sys.argv[1]).to_crs(4326)
        layer = Layer(gdf, sys.argv[2] if len(sys.argv) > 2 else gdf.columns[0])
    else:
        layer = Layer(*synthetic_field())
    gdf = layer.gdf
    OUT.mkdir(exist_ok=True)
    total_ha = layer.area_m2(shapely.union_all(gdf.geometry.values)) / 1e4
    print(f"{len(gdf)} features, {layer.n} classes, {vertices(gdf)} vertices, {total_ha:.1f} ha")

    # 1. Before / after: the whole layer, and a zoomed-in window.
    smoothed, swapped = geoagro_smooth.smooth_with_stats(gdf, scale=SCALE_M)
    zoom = layer.window("hero")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), gridspec_kw={"width_ratios": [0.8, 1, 1]})
    layer.draw(axes[0], smoothed, f"{total_ha:.0f} ha, {layer.n} classes")
    axes[0].add_patch(plt.Rectangle((zoom[0], zoom[2]), zoom[1] - zoom[0], zoom[3] - zoom[2],
                                    fill=False, edgecolor="#1f3fff", linewidth=2))
    layer.draw(axes[1], gdf, f"Polygonized raster: {vertices(gdf):,} vertices", zoom)
    layer.draw(axes[2], smoothed, f"geoagro-smooth, scale {SCALE_M} m (3 pixels): {vertices(smoothed):,} vertices", zoom)
    for ax in axes[1:]:
        for side in ax.spines.values():
            side.set_visible(True)
            side.set_edgecolor("#1f3fff")
            side.set_linewidth(2)
        ax.set_axis_on()
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("")
        ax.set_ylabel("")
    fig.text(
        0.5, 0.025,
        f"{swapped / 1e4:.2f} ha changed class ({swapped / 1e4 / total_ha:.1%} of the layer) · no gaps, no overlaps",
        ha="center", fontsize=11, color="#444",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 0.97))
    fig.savefig(OUT / "before_after.png", dpi=110)
    plt.close(fig)

    # 2. Each polygon on its own vs. the whole coverage, zoomed in.
    zoom = layer.window("compare")
    naive = each_polygon_on_its_own(gdf, 2 * PIXEL_M)
    gaps, overlaps = layer.gaps_and_overlaps(naive)
    gaps_c, overlaps_c = layer.gaps_and_overlaps(smoothed)
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    layer.draw(axes[0], gdf, "Polygonized raster", zoom)
    layer.draw(axes[1], naive, "Each polygon smoothed on its own", zoom)
    gpd.GeoSeries([gaps], crs=4326).plot(ax=axes[1], color="white", edgecolor="black", linewidth=0.6)
    gpd.GeoSeries([overlaps], crs=4326).plot(ax=axes[1], color="#1f3fff", alpha=0.85)
    axes[1].legend(
        handles=[
            Patch(facecolor="white", edgecolor="black", label=f"gaps: {layer.area_m2(gaps):,.0f} m² in the layer"),
            Patch(facecolor="#1f3fff", label=f"overlaps: {layer.area_m2(overlaps):,.0f} m² in the layer"),
        ],
        loc="lower left", fontsize=9, framealpha=0.9,
    )
    layer.draw(axes[2], smoothed, "geoagro-smooth: shared borders smoothed once", zoom)
    axes[2].legend(
        handles=[Patch(facecolor="white", edgecolor="black",
                       label=f"gaps: {layer.area_m2(gaps_c):,.0f} m², overlaps: {layer.area_m2(overlaps_c):,.0f} m²")],
        loc="lower left", fontsize=9, framealpha=0.9,
    )
    fig.tight_layout()
    fig.savefig(OUT / "per_polygon_vs_coverage.png", dpi=110)
    plt.close(fig)

    # 3. Scales and modes, zoomed in, over the original borders (dashed).
    zoom = layer.window("scales")
    panels = [("smooth", PIXEL_M), ("smooth", 3 * PIXEL_M), ("smooth", 5 * PIXEL_M), ("simplify", 3 * PIXEL_M)]
    fig, axes = plt.subplots(1, 4, figsize=(18, 5.4))
    for ax, (mode, scale) in zip(axes, panels):
        out, sw = geoagro_smooth.smooth_with_stats(gdf, scale=scale, mode=mode)
        layer.draw(ax, out, f'mode="{mode}", scale={scale} m\n{vertices(out):,} vertices · {sw / 1e4:.2f} ha changed',
                   zoom, original=gdf)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(OUT / "scales.png", dpi=110)
    plt.close(fig)
    print("ok")


if __name__ == "__main__":
    main()
