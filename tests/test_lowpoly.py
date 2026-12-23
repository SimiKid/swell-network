"""
Tests of the triangles of the report maps: they must not move or blur a value.
"""
import numpy as np
import pytest
from matplotlib.path import Path

from src import figures as F
from src import lowpoly as L
from src.sources import COASTS

GRID = (61, 86, 119.0, 61.0, 2.0)       # rows, columns, west and north edge, step


def oklab(rgb):
    """Colours in OKLab, where distances follow how different two colours look."""
    rgb = np.asarray(rgb)
    linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    cones = linear @ np.array([[0.4122, 0.5363, 0.0514], [0.2119, 0.6807, 0.1074], [0.0883, 0.2817, 0.6300]]).T
    return np.cbrt(cones) @ np.array([[0.2105, 0.7936, -0.0041], [1.9780, -2.4286, 0.4506],
                                      [0.0259, 0.7828, -0.8087]]).T


def test_the_two_triangles_of_a_cell_cover_its_centre():
    corners, triangles, _ = L.sea_mesh(*GRID)
    flat = corners.reshape(-1, 2)
    lon, lat = np.meshgrid(120 + 2 * np.arange(86), 60 - 2 * np.arange(61))
    for cell in range(0, lon.size, 37):
        centre = (lon.ravel()[cell], lat.ravel()[cell])
        assert any(Path(flat[triangles[k]]).contains_point(centre, radius=r)
                   for k in (2 * cell, 2 * cell + 1) for r in (-1e-6, 1e-6))


def test_the_mesh_covers_the_grid_once_and_is_the_same_every_time():
    corners, triangles, grain = L.sea_mesh(*GRID)
    a, b, c = (corners.reshape(-1, 2)[triangles[:, k]] for k in range(3))
    area = np.abs((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]) / 2
    assert np.isclose(area.sum(), 122 * 172)
    L.sea_mesh.cache_clear()
    again = L.sea_mesh(*GRID)
    assert np.array_equal(corners, again[0]) and np.array_equal(grain, again[2])


@pytest.mark.parametrize("scale, steps", [(F.AMOUNT, 8), (F.TIME, 8), (F.DIFFERENCE, 9)])
def test_a_shaded_colour_is_closest_to_its_own_step(scale, steps):
    colours = scale(np.linspace(0, 1, steps))[:, :3]
    for shade in (-1, 1):
        shaded = np.clip(colours * (1 + shade * (L.GRAIN + L.RELIEF)), 0, 1)
        distance = np.linalg.norm(oklab(shaded)[:, None] - oklab(colours)[None], axis=2)
        assert np.array_equal(distance.argmin(axis=1), np.arange(steps))


def test_amounts_and_times_get_lighter_and_differences_lighter_on_both_sides():
    for scale in (F.AMOUNT, F.TIME):
        assert np.diff(oklab(scale(np.linspace(0, 1, 11))[:, :3])[:, 0]).min() > 0.03
    below, above = (oklab(F.DIFFERENCE(np.linspace(0.5, end, 6))[:, :3])[:, 0] for end in (0, 1))
    assert np.diff(below).min() > 0.03 and np.diff(above).min() > 0.03 and np.abs(below - above).max() < 0.04


def on_land(lat, lon):
    return any(Path(ring).contains_point((lon, lat)) for ring in L.land_outlines())


def test_the_coastlines_lie_where_they_should():
    for lat, lon in ((-25, 135), (36, 138), (40, 250), (19.6, 204.5), (-44, 170), (-40, 290)):
        assert on_land(lat, lon)                    # Australia, Japan, North America, Hawaii, New Zealand, South America
    for _, lat, lon in COASTS:
        assert not on_land(lat, lon)
    assert not on_land(0, 220)
