"""
Tests for the great-circle distance in `src/geo.py`.

The expected values come from the geometry of a sphere with the radius
`EARTH_RADIUS_KM`, so they do not depend on the code under test.
"""
import numpy as np
import pytest

from src.geo import EARTH_RADIUS_KM, destination, gc_km, great_circle

QUARTER = np.pi * EARTH_RADIUS_KM / 2  # equator to pole, about 10,008 km


def test_same_point_is_zero():
    assert gc_km(21.0, 202.0, 21.0, 202.0) == pytest.approx(0.0, abs=1e-9)


def test_one_degree_along_the_equator():
    # one degree of a great circle is 2 pi R / 360, about 111.19 km
    assert gc_km(0, 150, 0, 151) == pytest.approx(2 * np.pi * EARTH_RADIUS_KM / 360)


def test_equator_to_pole_is_a_quarter_circle():
    assert gc_km(0, 200, 90, 0) == pytest.approx(QUARTER)


def test_antipodes_are_half_a_circle():
    assert gc_km(0, 0, 0, 180) == pytest.approx(2 * QUARTER)


def test_both_longitude_conventions_give_the_same_distance():
    # 200 E is 160 W: ERA5 uses 0 to 360, the buoy table uses -180 to 180
    assert gc_km(20, 200, -10, 250) == pytest.approx(gc_km(20, -160, -10, -110))


def test_short_way_across_the_date_line():
    # 179 E to 179 W is 2 degrees, not 358
    assert gc_km(0, 179, 0, -179) == pytest.approx(2 * np.pi * EARTH_RADIUS_KM / 180)


def test_symmetric():
    assert gc_km(57, 182.5, -33, 288) == pytest.approx(gc_km(-33, 288, 57, 182.5))


def test_one_degree_of_longitude_shrinks_with_latitude():
    # along a parallel, a short step scales with cos(latitude)
    at_60 = gc_km(60, 200, 60, 200.01)
    at_0 = gc_km(0, 200, 0, 200.01)
    assert at_60 / at_0 == pytest.approx(np.cos(np.radians(60)), rel=1e-6)


def test_broadcasts_one_point_against_many():
    lat = np.array([0.0, 10.0, -10.0])
    lon = np.array([150.0, 150.0, 150.0])
    dist = gc_km(0.0, 150.0, lat, lon)
    assert dist.shape == (3,)
    assert dist[0] == pytest.approx(0.0, abs=1e-9)
    assert dist[1] == pytest.approx(dist[2])


def test_destination_lies_at_the_distance_in_every_direction():
    lat, lon = destination(-34, 286, np.arange(0, 360, 15), 4000)
    assert gc_km(-34, 286, lat, lon) == pytest.approx(4000)


def test_destination_to_the_east_along_the_equator():
    lat, lon = destination(0, 350, 90, EARTH_RADIUS_KM * np.pi / 6)
    assert (lat, lon) == pytest.approx((0, 380))


def test_the_way_along_a_great_circle_keeps_an_even_pace():
    lat, lon = great_circle(np.array([-45.0]), np.array([170.0]), np.array([36.0]), np.array([236.0]), [0, 0.25, 0.5, 1])
    assert (lat[0, 0], lon[0, 0]) == pytest.approx((-45, 170)) and (lat[0, -1], lon[0, -1]) == pytest.approx((36, 236))
    whole = gc_km(-45, 170, 36, 236)
    assert gc_km(-45, 170, lat[0], lon[0]) == pytest.approx(whole * np.array([0, 0.25, 0.5, 1]), abs=1e-6)
