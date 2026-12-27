"""
Tests of the network drawn from the map alone, on a small ocean with a known answer.
"""
import numpy as np
import pytest

from src import geography as G
from src.masks import LAND

GRID_LAT = np.arange(60.0, -62.0, -2.0)
GRID_LON = np.arange(120.0, 292.0, 2.0)
OCEAN = np.full((len(GRID_LAT), len(GRID_LON)), LAND + 1)       # any category that is not land


def with_wall(lon):
    """An ocean with a wall of land from north to south, three cells wide."""
    category = OCEAN.copy()
    column = int(np.flatnonzero(GRID_LON == lon)[0])
    category[:, column - 1:column + 2] = LAND
    return category


def pair_set(s, t):
    return set(zip(s.tolist(), t.tolist()))


def test_open_water_pairs_come_in_both_directions_and_respect_the_distance():
    lat, lon = np.array([40.0, 30.0, -40.0]), np.array([180.0, 190.0, 180.0])
    s, t, km = G.open_water_pairs(lat, lon, OCEAN, GRID_LAT, GRID_LON, 5000.0)
    assert pair_set(s, t) == {(0, 1), (1, 0)}           # the third node lies 8,900 km away
    assert km[0] == km[1] and 1400 < km[0] < 1500


def test_open_water_pairs_stop_at_land():
    lat, lon = np.array([0.0, 0.0, 0.0]), np.array([180.0, 190.0, 210.0])
    s, t, _ = G.open_water_pairs(lat, lon, with_wall(200.0), GRID_LAT, GRID_LON, 5000.0)
    assert pair_set(s, t) == {(0, 1), (1, 0)}


def test_each_rule_removes_what_it_should():
    # from node 0 at 40 S: node 1 north-east, node 2 north-west, node 3 further south, node 4 in the tropics
    lat, lon = np.array([-40.0, -20.0, -20.0, -50.0, -10.0]), np.array([200.0, 210.0, 190.0, 210.0, 200.0])
    s, t = np.array([0, 0, 0, 1, 1]), np.array([1, 2, 3, 0, 4])
    km = np.full(5, 3000.0)
    kept = [G.follow_rules(s, t, km, lat, lon, n_rules=k).tolist() for k in (1, 2, 3, 4)]
    assert kept[0] == [True] * 5
    assert kept[1] == [True, True, True, False, False]          # node 1 at 20 S is no storm belt
    assert kept[2] == [True, True, False, False, False]         # node 3 lies further from the equator
    assert kept[3] == [True, False, False, False, False]        # node 2 lies to the west


def test_the_rules_take_other_numbers():
    lat, lon = np.array([-34.0, -10.0]), np.array([200.0, 210.0])
    s, t, km = np.array([0]), np.array([1]), np.array([4500.0])
    assert G.follow_rules(s, t, km, lat, lon).all()
    assert not G.follow_rules(s, t, km, lat, lon, max_km=4000.0).any()
    assert not G.follow_rules(s, t, km, lat, lon, belt_deg=35.0).any()


def test_the_edge_of_the_belt_and_equal_latitudes_do_not_count():
    lat, lon = np.array([30.0, 0.0, 40.0, -40.0]), np.array([180.0, 190.0, 180.0, 190.0])
    s, t = np.array([0, 2]), np.array([1, 3])           # from exactly 30 N, and from 40 N to 40 S
    assert not G.follow_rules(s, t, np.array([3000.0, 3000.0]), lat, lon).any()


def test_score_counts_found_and_right():
    found, right = G.score(np.array([1, 2, 3, 4]), np.array([3, 4, 5]))
    assert found == pytest.approx(2 / 3) and right == 0.5


def test_score_of_an_empty_set_is_not_defined():
    found, right = G.score(np.array([], int), np.array([1, 2]))
    assert found == 0.0 and np.isnan(right)
