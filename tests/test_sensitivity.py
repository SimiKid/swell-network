"""Tests for `src/sensitivity.py`: small cases with a known answer."""
import numpy as np
import pandas as pd
import pytest

from src import links as L
from src import network as W
from src import sensitivity as V


@pytest.mark.parametrize("shift", [0, 137])
def test_largest_measure_is_the_q_of_the_link_scan(shift):
    rng = np.random.default_rng(0)
    E = rng.random((900, 12)) < 0.05
    other = np.roll(E, shift, axis=0)
    assert np.array_equal(V.largest_measure(E, other, max_lag=20), L.lag_scan(E, other, max_lag=20)[0])


def table(rows):
    return pd.DataFrame(rows, columns=["source", "target", "q", "lag_steps", "distance_km", "land_km", "barrier_km",
                                       "direction_diff_deg", "peak_period_s"])


def test_filters_remove_the_link_that_breaks_their_limit():
    good = float(W.group_speed_km_day(15.0)) * 2        # 15 s swell for 2 days (8 steps)
    values = table([(0, 1, .5, 8, good, 0, 0, 10, 15.0),
                    (0, 2, .5, 8, 9000, 0, 0, 10, 15.0),        # too fast
                    (0, 3, .5, 8, good, 900, 900, 10, 15.0),    # over land
                    (0, 4, .5, 8, good, 0, 0, 50, 15.0),        # swell from another side
                    (0, 5, .5, 8, good, 0, 0, np.nan, 15.0)])   # no direction
    assert V.select_edges(values).target.tolist() == [1]
    assert V.select_edges(values, direction_tol=60).target.tolist() == [1, 4]
    assert V.select_edges(values, land_tol=1000, barrier_tol=np.inf).target.tolist() == [1, 3]


def test_strict_marks_the_edge_that_fits_its_period():
    d = float(W.group_speed_km_day(16.0)) * 2
    edges = V.select_edges(table([(0, 1, .5, 8, d, 0, 0, 0, 16.0), (0, 2, .5, 8, d, 0, 0, 0, 11.0)]))
    assert edges.strict.tolist() == [True, False]


def test_flow_shares_count_directions_and_leave_out_ties():
    lat, lon = np.array([-40., -20., 40., -40.]), np.array([200., 210., 220., 230.])
    edges = pd.DataFrame({"source": [0, 1, 0], "target": [1, 0, 3], "q": [.9, .1, .1]})
    out = V.flow_shares(edges, lat, lon, np.arange(4))
    assert out["equatorward"] == pytest.approx(1 / 2)       # 0 -> 3 stays on its parallel
    assert out["eastward"] == pytest.approx(2 / 3)


def test_coast_answers_find_side_equator_and_speed():
    # a coast at the origin of the list with three sources to the north-west and one across the equator
    lat, lon = np.array([20., 30., 35., 40., -10.]), np.array([200., 190., 185., 180., 200.])
    lags = np.array([4, 8, 12, 12])
    speed = float(W.group_speed_km_day(15.0)) / L.STEPS_PER_DAY
    edges = pd.DataFrame({"source": [1, 2, 3, 4], "target": 0, "q": .3, "lag_steps": lags,
                          "distance_km": 1.1 * speed * lags, "peak_period_s": 15.0, "strict": True})
    out = V.coast_answers(edges, 0, lat, lon)
    assert (out["sources"], out["sector"], out["across_equator"]) == (4, "NW", 1)
    assert out["sector_share"] == pytest.approx(.75)
    assert out["speed_ratio"] == pytest.approx(1.1)
    assert V.coast_answers(edges, 3, lat, lon)["sources"] == 0


def test_winter_share():
    events = pd.DataFrame({"node_id": [0, 0, 0, 1], "time": pd.to_datetime(
        ["2010-01-05", "2010-07-05", "2010-12-05", "2010-07-01"])})
    assert V.winter_share(events, 0) == pytest.approx(2 / 3)
