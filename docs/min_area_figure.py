"""Builds the README figure for min_area (docs/images/min_area.png).

    pip install geoagro-smooth rasterio scipy matplotlib geopandas
    python docs/min_area_figure.py

A noisy synthetic map like quantile zones on 10 m Sentinel-2 pixels: a
random surface with fine-grained noise, cut into 5 classes by quantiles,
with no sieve. Smoothed at 10 m (1 pixel), without and with a minimum area.
"""

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import shapely

import geoagro_smooth
from make_figures import OUT, ZOOMS, Layer

PIXEL_M = 10
SCALE_M = PIXEL_M  # the recommended scale for pixels of 5 m or more
MIN_AREAS = [0, 4 * PIXEL_M**2]
ZOOMS["min_area"] = (0.30, 0.28, 0.42, 0.44)


def noisy_field(h=60, w=96, seed=3, pixel_m=PIXEL_M):
    """Quantile zones on large pixels: plenty of single pixels and specks."""
    import rasterio.features
    from rasterio.transform import from_origin
    from scipy.ndimage import gaussian_filter

    lon0, lat0 = -61.0, -36.0
    dlat = pixel_m / 111_319.49
    dlon = dlat / np.cos(np.radians(lat0))
    rng = np.random.default_rng(seed)
    surface = gaussian_filter(rng.normal(size=(h, w)), 6) + 0.03 * gaussian_filter(rng.normal(size=(h, w)), 0.7)
    yy, xx = np.mgrid[0:h, 0:w]
    inside = (xx > 1) & (xx < w - 2) & (yy > 1) & (yy < h - 2)
    classes = np.digitize(surface, np.quantile(surface[inside], [0.2, 0.4, 0.6, 0.8])).astype(np.uint8)
    transform = from_origin(lon0, lat0 + h * dlat, dlon, dlat)
    rows = [
        (shapely.geometry.shape(g), int(v))
        for g, v in rasterio.features.shapes(classes, mask=inside, connectivity=4, transform=transform)
    ]
    gdf = gpd.GeoDataFrame({"class": [v for _, v in rows]}, geometry=[g for g, _ in rows], crs=4326)
    # One feature per class, as a zoning layer usually comes.
    return gdf.dissolve("class").reset_index(), "class"


def patches(gdf):
    return int(sum(len(shapely.get_parts(g)) for g in gdf.geometry.values if g is not None and not g.is_empty))


def main():
    layer = Layer(*noisy_field())
    gdf = layer.gdf
    total_ha = layer.area_m2(shapely.union_all(gdf.geometry.values)) / 1e4
    print(f"{patches(gdf)} patches, {layer.n} classes, {total_ha:.1f} ha")
    zoom = layer.window("min_area")
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
    layer.draw(axes[0], gdf, f"Polygonized raster, 10 m pixels\n{patches(gdf)} patches", zoom)
    for ax, min_area in zip(axes[1:], MIN_AREAS):
        out, swapped = geoagro_smooth.smooth_with_stats(gdf, scale=SCALE_M, min_area=min_area)
        what = "no minimum area" if not min_area else f"min_area={min_area} m² ({min_area // PIXEL_M**2} pixels)"
        title = f"scale {SCALE_M} m, {what}\n{patches(out)} patches · {swapped / 1e4:.2f} ha changed class"
        layer.draw(ax, out, title, zoom, original=gdf)
        print(title.replace("\n", " · "))
    fig.tight_layout()
    fig.savefig(OUT / "min_area.png", dpi=110, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


if __name__ == "__main__":
    main()
