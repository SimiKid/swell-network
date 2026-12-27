"""
Tests of the validation functions, and the verification of the method on simulated swell.

The last tests run the event rule and the link scan of the project on a
simulated swell field with a known speed and check that the travel times
come out.
"""
import numpy as np
import pandas as pd
import pytest

from src import validation as V
from src.events import build_events, event_matrix
from src.links import lag_scan


# ---- agreement ---------------------------------------------------------------------------------

def test_agreement_of_a_series_with_itself():
    x = np.array([1.0, 2.0, 4.0, 3.0])
    result = V.agreement(x, x)
    assert result["n"] == 4 and result["bias"] == 0 and result["rmse"] == 0
    assert result["r"] == pytest.approx(1.0)


def test_agreement_with_a_constant_offset():
    measured = np.array([1.0, 2.0, 3.0, 2.0])
    result = V.agreement(measured + 0.5, measured)
    assert result["bias"] == pytest.approx(0.5)
    assert result["rmse"] == pytest.approx(0.5)
    assert result["scatter"] == pytest.approx(0.25)         # 0.5 / mean of 2.0
    assert result["r"] == pytest.approx(1.0)


def test_agreement_uses_only_steps_with_both_values():
    model = np.array([1.0, np.nan, 3.0, 5.0])
    measured = np.array([1.0, 2.0, np.nan, 4.0])
    result = V.agreement(model, measured)
    assert result["n"] == 2
    assert result["bias"] == pytest.approx(0.5)


def test_agreement_without_common_steps_is_missing():
    assert np.isnan(V.agreement([1.0, np.nan], [np.nan, 2.0])["bias"])


# ---- rank within the month ---------------------------------------------------------------------

def test_monthly_rank_compares_with_the_same_month_only():
    values = np.array([1.0, 2.0, 3.0, 4.0, 10.0, 20.0, 30.0, 40.0])
    months = np.array([1, 1, 1, 1, 7, 7, 7, 7])
    assert V.monthly_rank(values, months).tolist() == [0, 25, 50, 75, 0, 25, 50, 75]


def test_monthly_rank_of_a_missing_value_is_missing():
    rank = V.monthly_rank(np.array([1.0, np.nan, 3.0]), np.array([1, 1, 1]))
    assert rank[0] == 0 and np.isnan(rank[1]) and rank[2] == 50


# ---- season ------------------------------------------------------------------------------------

def test_remove_season_subtracts_the_mean_of_the_month():
    values = np.array([1.0, 3.0, 10.0, 14.0, np.nan])
    months = np.array([1, 1, 7, 7, 7])
    out = V.remove_season(values, months)
    assert out[:4].tolist() == [-1.0, 1.0, -2.0, 2.0] and np.isnan(out[4])


# ---- lagged correlation ------------------------------------------------------------------------

def test_lagged_correlation_finds_the_delay_and_its_sign():
    rng = np.random.default_rng(1)
    first = rng.normal(size=500)
    second = np.roll(first, 7)                              # the second series follows 7 steps later
    lags, r = V.lagged_correlation(first, second, 20)
    assert V.best_lag(lags, r)[0] == 7
    lags, r = V.lagged_correlation(second, first, 20)
    assert V.best_lag(lags, r)[0] == -7


def test_lagged_correlation_skips_missing_values():
    rng = np.random.default_rng(2)
    first = rng.normal(size=600)
    second = np.roll(first, 3)
    second[100:200] = np.nan
    lags, r = V.lagged_correlation(first, second, 10)
    lag, value = V.best_lag(lags, r)
    assert lag == 3 and value > 0.95


def test_lagged_correlation_needs_enough_values():
    lags, r = V.lagged_correlation(np.arange(20.0), np.arange(20.0), 2)
    assert np.isnan(r).all()
    assert np.isnan(V.best_lag(lags, r)[0])


# ---- verification on simulated swell -----------------------------------------------------------

DISTANCES = np.array([0.0, 1000.0, 2500.0, 4000.0, 6000.0])


def scan_simulation(speed, seed=1):
    times, series = V.simulate_swell(DISTANCES, speed, np.random.default_rng(seed))
    events, _ = build_events(times, series)
    matrix = event_matrix(events, len(times), len(DISTANCES))
    q, lag = lag_scan(matrix, matrix)
    return events, q, lag


def test_simulation_gives_one_event_per_storm_and_node():
    events, _, _ = scan_simulation(1100.0)
    assert np.bincount(events.node_id, minlength=5).tolist() == [80] * 5


@pytest.mark.parametrize("speed", [800.0, 1100.0, 1400.0])
def test_travel_times_of_simulated_swell_are_recovered(speed):
    _, q, lag = scan_simulation(speed)
    for i in range(5):
        for j in range(i + 1, 5):
            expected = (DISTANCES[j] - DISTANCES[i]) / speed * 4          # in steps of 6 h
            assert abs(lag[i, j] - expected) <= 1, (i, j)
            assert q[i, j] > 0.9


def test_simulated_swell_gives_no_link_against_its_direction():
    _, q, _ = scan_simulation(1100.0)
    assert q[np.tril_indices(5, -1)].max() < 0.3


def test_pair_delays_finds_a_planted_delay_and_its_sign():
    base = np.random.default_rng(2).normal(size=400)
    series = {"a": base, "b": np.roll(base, 3)}         # b repeats a three steps later
    row = V.pair_delays(series, 10).iloc[0]
    assert (row["first"], row["second"], row["lag"]) == ("a", "b", 3.0)
    assert row["r"] > 0.99
    assert V.pair_delays({"b": series["b"], "a": series["a"]}, 10).lag[0] == -3.0


def test_edges_with_the_buoys_counts_the_edges_in_the_shown_direction():
    pairs = pd.DataFrame({"node_first": [0, 1, 2], "node_second": [1, 2, 3], "lag": [2.0, -1.0, 0.0]})
    # right: 0 -> 1 and 2 -> 1; wrong: 1 -> 0; not counted: 2 -> 3 (no delay) and 0 -> 4 (no buoy)
    s, t = np.array([0, 2, 1, 2, 0]), np.array([1, 1, 0, 3, 4])
    assert V.edges_with_the_buoys(s, t, pairs, 5) == (3, 2)
