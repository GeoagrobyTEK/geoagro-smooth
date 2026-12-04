import os

import numpy as np
import pytest
import shapely
from shapely.geometry import box

import geoagro_smooth

# 2 m pixels near -36° latitude.
LAT0, LON0 = -36.0, -61.0
DLAT = 2.0 / 111_319.49
DLON = DLAT / np.cos(np.radians(LAT0))


def classified_coverage(n=40):
    """Polygons of a 3-class raster: two blobs on a background."""
    yy, xx = np.mgrid[0:n, 0:n]
    classes = np.zeros((n, n), dtype=int)
    classes[(xx - 12) ** 2 + (yy - 14) ** 2 < 70] = 1
    classes[(xx - 27) ** 2 + (yy - 25) ** 2 < 90] = 2
    zones = []
    for c in range(3):
        cells = [
            box(LON0 + j * DLON, LAT0 + i * DLAT, LON0 + (j + 1) * DLON, LAT0 + (i + 1) * DLAT)
            for i, j in zip(*np.nonzero(classes == c))
        ]
        zones.append(shapely.union_all(cells))
    return zones


def overlap_and_union(geoms):
    union = shapely.union_all(geoms)
    return sum(g.area for g in geoms) - union.area, union


def test_neighbors_still_fit_and_the_outline_stays():
    zones = classified_coverage()
    out, swapped = geoagro_smooth.smooth_with_stats(zones, 6.0, reduce_vertices=True)
    assert len(out) == 3
    assert all(g.is_valid for g in out)
    overlap, union = overlap_and_union(out)
    _, union_before = overlap_and_union(zones)
    assert overlap < union.area * 1e-9
    assert abs(union.area - union_before.area) < union.area * 1e-9
    # The stairs of the blobs are gone (the background keeps its outline),
    # and a bit of area moved.
    before, after = shapely.get_num_coordinates(zones), shapely.get_num_coordinates(out)
    assert (after[1:] < before[1:] / 2).all(), (before, after)
    assert swapped > 0


def test_by_default_smoothing_keeps_the_vertices():
    zones = classified_coverage()
    reduced = geoagro_smooth.smooth(zones, 6.0, reduce_vertices=True)
    out, swapped = geoagro_smooth.smooth_with_stats(zones, 6.0)
    explicit = geoagro_smooth.smooth(zones, 6.0, reduce_vertices=False)
    assert all(a.equals_exact(b, 0) for a, b in zip(out, explicit))
    assert all(g.is_valid for g in out)
    overlap, union = overlap_and_union(out)
    _, union_before = overlap_and_union(zones)
    assert overlap < union.area * 1e-9
    assert abs(union.area - union_before.area) < union.area * 1e-9
    before = shapely.get_num_coordinates(zones)
    after = shapely.get_num_coordinates(out)
    assert (after >= before).all(), (before, after)
    assert (after[1:] > shapely.get_num_coordinates(reduced)[1:]).all()
    assert swapped > 0
    # "simplify" always reduces: it takes True or nothing, not False.
    simplified = geoagro_smooth.smooth(zones, 4.0, mode="simplify")
    also = geoagro_smooth.smooth(zones, 4.0, mode="simplify", reduce_vertices=True)
    assert all(a.equals_exact(b, 0) for a, b in zip(simplified, also))
    with pytest.raises(ValueError, match="simplify"):
        geoagro_smooth.smooth(zones, 4.0, mode="simplify", reduce_vertices=False)


def test_the_outline_can_be_smoothed_too():
    zones = classified_coverage()
    kept, swapped_kept = geoagro_smooth.smooth_with_stats(zones, 6.0)
    for reduce in (True, False):
        out, swapped = geoagro_smooth.smooth_with_stats(
            zones, 6.0, smooth_outline=True, reduce_vertices=reduce
        )
        assert all(g.is_valid for g in out)
        overlap, union = overlap_and_union(out)
        assert overlap < union.area * 1e-9
        # The layer outline (a square) is no longer the same...
        _, union_before = overlap_and_union(zones)
        assert not union.equals(union_before)
        # ... but it barely moved, and that change counts as swapped area.
        assert abs(union.area - union_before.area) < union_before.area * 0.02
        assert swapped > swapped_kept
    # By default the outline stays exactly as it was.
    _, union_kept = overlap_and_union(kept)
    _, union_before = overlap_and_union(zones)
    assert union_kept.symmetric_difference(union_before).area < union_before.area * 1e-9


def test_pixels_joined_by_a_corner_do_not_hang_from_it():
    # Two pixel blocks of the same class that touch only at a corner.
    a = box(LON0, LAT0, LON0 + 10 * DLON, LAT0 + 10 * DLAT)
    b = box(LON0 + 10 * DLON, LAT0 + 10 * DLAT, LON0 + 20 * DLON, LAT0 + 20 * DLAT)
    corner = shapely.Point(LON0 + 10 * DLON, LAT0 + 10 * DLAT)
    pinned = geoagro_smooth.smooth([a, b], 8.0, smooth_outline=True, pin_corners=True)
    assert all(g.touches(corner) for g in pinned)
    free = geoagro_smooth.smooth([a, b], 8.0, smooth_outline=True)
    assert all(g.is_valid for g in free)
    assert not free[0].intersects(free[1])
    assert all(not g.intersects(corner) for g in free)


def test_simplify_mode_and_zero_scale():
    zones = classified_coverage()
    out = geoagro_smooth.smooth(zones, 4.0, mode="simplify")
    assert all(g.is_valid for g in out)
    same = geoagro_smooth.smooth(zones, 0)
    assert all(a.equals(b) for a, b in zip(same, zones))
    with pytest.raises(ValueError, match="mode"):
        geoagro_smooth.smooth(zones, 4.0, mode="blur")
    with pytest.raises(ValueError, match="scale"):
        geoagro_smooth.smooth(zones, -1)


def test_input_types_are_kept():
    zones = classified_coverage()
    assert isinstance(geoagro_smooth.smooth(zones[1], 6.0), shapely.Polygon)
    arr = geoagro_smooth.smooth(np.array(zones + [None], dtype=object), 6.0)
    assert isinstance(arr, np.ndarray) and arr[3] is None
    multi = shapely.MultiPolygon([zones[1]])
    assert isinstance(geoagro_smooth.smooth([multi, zones[2]], 6.0)[0], shapely.MultiPolygon)
    with pytest.raises(TypeError, match="Polygon"):
        geoagro_smooth.smooth([shapely.Point(0, 0)], 6.0)


def test_projected_coordinates_are_rejected():
    with pytest.raises(ValueError, match="EPSG:4326"):
        geoagro_smooth.smooth([box(500000, 6000000, 500010, 6000010)], 5.0)


gpd = pytest.importorskip("geopandas")


def test_geodataframe_keeps_columns_and_crs():
    zones = classified_coverage()
    gdf = gpd.GeoDataFrame({"clase": [0, 1, 2]}, geometry=zones, crs=4326)
    out = geoagro_smooth.smooth(gdf, 6.0)
    assert isinstance(out, gpd.GeoDataFrame)
    assert list(out["clase"]) == [0, 1, 2] and out.crs == gdf.crs
    assert not out.geometry.equals(gdf.geometry)
    assert gdf.geometry.iloc[0].equals(zones[0])  # the input is not modified
    series = geoagro_smooth.smooth(gdf.geometry, 6.0)
    assert isinstance(series, gpd.GeoSeries) and series.crs == gdf.crs
    with pytest.raises(ValueError, match="to_crs"):
        geoagro_smooth.smooth(gdf.to_crs(3857), 6.0)


@pytest.mark.skipif("GEOAGRO_SMOOTH_FILE" not in os.environ, reason="set GEOAGRO_SMOOTH_FILE to a real layer")
def test_real_layer():
    gdf = gpd.read_file(os.environ["GEOAGRO_SMOOTH_FILE"]).to_crs(4326)
    for scale in (2.0, 5.0, 10.0):
        out, swapped = geoagro_smooth.smooth_with_stats(gdf, scale)
        assert out.geometry.is_valid.all()
        overlap, union = overlap_and_union(list(out.geometry))
        _, union_before = overlap_and_union(list(gdf.geometry))
        before = shapely.get_num_coordinates(gdf.geometry.values).sum()
        after = shapely.get_num_coordinates(out.geometry.values).sum()
        print(
            f"\n{scale} m: {before} -> {after} vertices, swapped {swapped / 1e4:.3f} ha, "
            f"overlap {overlap * 1e10:.1f}, union change {(union.area - union_before.area) * 1e10:.1f} (deg²·1e-10)"
        )
        assert overlap < union.area * 1e-6
