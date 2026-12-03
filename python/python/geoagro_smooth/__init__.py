"""Topology-preserving smoothing of polygon coverages from classified rasters.

Smoothing each polygon on its own leaves gaps and overlaps between
neighboring classes. ``geoagro_smooth`` smooths every border shared by two
polygons once and gives the same result to both, so the coverage keeps
fitting together. The outline of the coverage is left as it is.

Only WGS84 (EPSG:4326, longitude/latitude) is supported; distances are in
meters.

>>> import geopandas as gpd, geoagro_smooth
>>> zones = gpd.read_file("classified.gpkg").to_crs(4326)
>>> smoothed = geoagro_smooth.smooth(zones, scale=10)
"""

from __future__ import annotations

from typing import Any, NamedTuple

import numpy as np
import shapely

from ._core import __version__, smooth_wkb

__all__ = ["smooth", "smooth_with_stats", "SmoothResult", "__version__"]

_MODES = ("smooth", "simplify")


class SmoothResult(NamedTuple):
    """Result of :func:`smooth_with_stats`."""

    #: Same type as the input, with the geometries reshaped.
    data: Any
    #: Area that moved from one polygon to a neighbor, in m².
    swapped_area_m2: float


def _check_crs(data: Any) -> None:
    crs = getattr(data, "crs", None)
    if crs is None:
        return
    epsg = crs.to_epsg() if hasattr(crs, "to_epsg") else None
    if epsg != 4326:
        raise ValueError(
            f"geoagro_smooth only supports WGS84 (EPSG:4326), got {crs}; "
            "reproject first with .to_crs(4326)"
        )


def smooth_with_stats(data: Any, scale: float, *, mode: str = "smooth") -> SmoothResult:
    """Like :func:`smooth`, but also returns the area that changed polygon."""
    if mode not in _MODES:
        raise ValueError(f"mode must be one of {_MODES}, got {mode!r}")
    _check_crs(data)

    single = isinstance(data, shapely.Geometry)
    is_frame = hasattr(data, "geometry") and hasattr(data, "set_geometry")
    if single:
        geoms = np.array([data], dtype=object)
    elif is_frame:
        geoms = np.asarray(data.geometry.values, dtype=object)
    else:
        geoms = np.asarray(getattr(data, "values", data), dtype=object)
    if geoms.ndim != 1:
        raise TypeError("expected a geometry, a sequence of geometries, a GeoSeries or a GeoDataFrame")

    for g in geoms:
        if g is not None and not isinstance(g, (shapely.Polygon, shapely.MultiPolygon)):
            raise TypeError(f"only Polygon and MultiPolygon are supported, got {g.geom_type}")

    wkb = shapely.to_wkb(geoms, output_dimension=2)
    out_wkb, swapped = smooth_wkb(list(wkb), float(scale), mode)
    out = shapely.from_wkb(np.array(out_wkb, dtype=object))

    if single:
        result = out[0]
    elif is_frame:
        result = data.copy()
        result[data.geometry.name] = out
    elif hasattr(data, "crs") and hasattr(data, "index"):  # GeoSeries
        result = type(data)(out, index=data.index, crs=data.crs, name=data.name)
    elif isinstance(data, np.ndarray):
        result = out
    else:
        result = list(out)
    return SmoothResult(result, swapped)


def smooth(data: Any, scale: float, *, mode: str = "smooth") -> Any:
    """Smooth (or simplify) the borders shared between polygons.

    Parameters
    ----------
    data
        A GeoDataFrame, GeoSeries, a sequence of shapely Polygon /
        MultiPolygon (``None`` allowed) or a single geometry. Each geometry
        is one zone: a class, a feature or a single polygon. Neighbors must
        share their border vertices, as they do when polygonized from the
        same raster. Coordinates must be WGS84 longitude/latitude.
    scale
        In meters. For ``mode="smooth"`` it is the smoothing scale (3 to 5
        times the pixel size works well); for ``mode="simplify"`` it is the
        Douglas-Peucker tolerance. ``0`` returns the input unchanged.
    mode
        ``"smooth"`` for curved borders without the pixel stairs,
        ``"simplify"`` for fewer vertices and straight borders.

    Returns
    -------
    The same type as ``data`` (a copy), with the geometries reshaped and
    every other column untouched.
    """
    return smooth_with_stats(data, scale, mode=mode).data
