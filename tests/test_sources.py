"""
Tests of the source-map functions on hand-made positions.
"""
import numpy as np
import pytest

from src import sources as S
from src.network import group_speed_km_day


# ---- coast node --------------------------------------------------------------------------------

def test_coast_node_is_the_nearest_tested_node():
    lat = np.array([20.0, 22.0, 24.0])
    lon = np.array([200.0, 202.0, 204.0])
    assert S.coast_node(lat, lon, np.array([True, True, True]), 22.2, 202.1) == 1
    assert S.coast_node(lat, lon, np.array([True, False, True]), 22.2, 202.1) == 2    # node 1 is not tested


# ---- compass sectors ---------------------------------------------------------------------------

def test_sector_of_the_eight_main_directions():
    assert S.sector_of([0, 45, 90, 135, 180, 225, 270, 315]).tolist() == list(range(8))


def test_sector_north_wraps_around_360_degrees():
    assert S.sector_of([350.0, 10.0, 337.5, 22.4]).tolist() == [0, 0, 0, 0]
    assert S.sector_of([22.5, 337.4]).tolist() == [1, 7]


def test_bearing_sectors_of_four_nodes_around_a_coast_on_the_equator():
    # one node each to the north, east, south and west of a coast at 0 N 200 E
    lat = np.array([10.0, 0.0, -10.0, 0.0])
    lon = np.array([200.0, 210.0, 200.0, 190.0])
    share = S.bearing_sectors(0.0, 200.0, lat, lon)
    assert share[[0, 2, 4, 6]] == pytest.approx([0.25, 0.25, 0.25, 0.25])
    assert share[[1, 3, 5, 7]].sum() == 0


def test_bearing_sectors_count_by_weight():
    lat, lon = np.array([10.0, -10.0]), np.array([200.0, 200.0])
    share = S.bearing_sectors(0.0, 200.0, lat, lon, weights=[3.0, 1.0])
    assert share[0] == 0.75 and share[4] == 0.25


# ---- fitted speed ------------------------------------------------------------------------------

def test_fitted_speed_recovers_a_planted_speed():
    lag = np.array([1.0, 2.0, 3.5, 5.0])
    speed, explained = S.fitted_speed(1000.0 * lag, lag)
    assert speed == pytest.approx(1000.0)
    assert explained == pytest.approx(1.0)


def test_fitted_speed_with_scatter_stays_near_the_planted_speed():
    rng = np.random.default_rng(1)
    lag = rng.uniform(1, 8, 300)
    speed, explained = S.fitted_speed(900.0 * lag + rng.normal(0, 200, 300), lag)
    assert speed == pytest.approx(900.0, rel=0.02)
    assert 0.9 < explained < 1.0


def test_fitted_speed_needs_three_sources():
    assert np.isnan(S.fitted_speed([1000.0, 2000.0], [1.0, 2.0])[0])


def test_period_of_speed_is_the_inverse_of_the_group_speed():
    assert S.period_of_speed(group_speed_km_day(14.0)) == pytest.approx(14.0)


# ---- footprint ---------------------------------------------------------------------------------

def test_footprint_per_sector():
    # two nodes to the north and two to the south of a coast at 0 N 200 E; only the northern ones are sources
    lat = np.array([5.0, 10.0, -5.0, -10.0])
    lon = np.full(4, 200.0)
    whole, per_sector = S.footprint(0.0, 200.0, lat, lon, np.array([True, True, False, False]), np.ones(4), 2000.0)
    assert whole == 0.5
    assert per_sector[0] == 1.0 and per_sector[4] == 0.0
    assert np.isnan(per_sector[2])                    # no ocean to the east


def test_footprint_counts_area_and_leaves_out_far_nodes():
    lat = np.array([5.0, 10.0, 60.0])
    lon = np.full(3, 200.0)
    area = np.array([1.0, 3.0, 100.0])
    whole, _ = S.footprint(0.0, 200.0, lat, lon, np.array([True, False, True]), area, 2000.0)
    assert whole == 0.25                              # the node at 60 N lies beyond 2,000 km
