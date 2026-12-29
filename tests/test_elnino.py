"""
Tests for `src/elnino.py`: in-strength per year, the map test and the prediction of the left-out year.

Simulated data whose answer is known: with a planted signal and with none. No downloaded data is needed.
"""
import numpy as np
import pandas as pd
import pytest

from src import elnino as E


def simulated(rng, slope, n_years=20, n_nodes=300, n_signal=100):
    """An index and in-strengths of pure noise. The first `n_signal` nodes follow the index with `slope`."""
    index = rng.normal(size=n_years)
    values = rng.normal(size=(n_years, n_nodes))
    values[:, :n_signal] += slope * index[:, None]
    return values, index


def test_in_strength_of_a_year_uses_the_events_of_that_year():
    matched = np.array([[4.0, 0.0], [2.0, 3.0], [1.0, 0.0]], np.float32)        # edges 0 -> 2, 1 -> 2, 0 -> 1
    year_events = np.array([[4.0, 0.0], [4.0, 9.0], [4.0, 4.0]], np.float32)
    source, target = np.array([0, 1, 0]), np.array([2, 2, 1])
    strength = E.year_strength(matched, year_events, source, target, 3)
    assert strength.shape == (3, 2)
    assert strength[2] == pytest.approx([4 / 4 + 2 / 4, 3 / 6])                 # node 0 has no event in year 2
    assert strength[1] == pytest.approx([1 / 4, 0]) and strength[0].tolist() == [0, 0]
    strict = E.year_strength(matched, year_events, source, target, 3, keep=np.array([False, True, True]))
    assert strict[2] == pytest.approx([2 / 4, 3 / 6])


def test_correlation_is_that_of_numpy_and_a_flat_node_gets_zero():
    rng = np.random.default_rng(1)
    values, index = simulated(rng, 0.5, n_nodes=6)
    values[:, 5] = 0.0
    r = E.correlations(values, E.shuffled_index(index, 3, rng))
    assert r.shape == (4, 6)
    assert r[0, :5] == pytest.approx([np.corrcoef(values[:, k], index)[0, 1] for k in range(5)])
    assert (r[:, 5] == 0).all() and np.isfinite(r).all()
    result = E.run_tests(values, index, n_shuffles=19, rng=rng)
    assert result["flat"] == 1 and result["p_node"][5] == 1


def test_shuffles_keep_the_values_of_the_index():
    versions = E.shuffled_index([3.0, 1.0, 2.0, 5.0], 20, np.random.default_rng(2))
    assert versions[0].tolist() == [3.0, 1.0, 2.0, 5.0]
    assert (np.sort(versions, axis=1) == [1.0, 2.0, 3.0, 5.0]).all()


def test_a_planted_signal_is_found_by_both_tests():
    rng = np.random.default_rng(3)
    values, index = simulated(rng, 1.0)
    result = E.run_tests(values, index, n_shuffles=199, rng=rng)
    assert result["share"] > 0.25 and result["p_map"] == 1 / 200
    assert (result["r"][:100] > 0).mean() > 0.95
    assert result["r_prediction"] > 0.8 and result["p_prediction"] == 1 / 200
    assert E.is_finding(result, result)


def test_without_a_signal_about_five_percent_of_the_runs_pass_each_test():
    rng = np.random.default_rng(4)
    p_map, p_prediction, score = [], [], []
    for _ in range(300):
        values, index = simulated(rng, 0.0, n_nodes=60)
        result = E.run_tests(values, index, n_shuffles=99, rng=rng)
        p_map.append(result["p_map"])
        p_prediction.append(result["p_prediction"])
        score.append(result["r_prediction"])
    assert 0.02 <= np.mean(np.array(p_map) <= 0.05) <= 0.10
    assert 0.02 <= np.mean(np.array(p_prediction) <= 0.05) <= 0.10
    assert np.mean(score) < 0                                                   # the known bias of leaving one out
    assert not E.is_finding({"p_map": 0.01, "p_prediction": 0.01}, {"p_map": 0.01, "p_prediction": 0.06})


def test_the_prediction_of_a_year_does_not_use_its_index():
    rng = np.random.default_rng(5)
    values, index = simulated(rng, 1.0, n_nodes=40)
    for detrend in (False, True):
        before, base = E.predict_left_out(values, index, detrend=detrend)
        changed = index.copy()
        changed[7] += 10
        after, base_after = E.predict_left_out(values, changed, detrend=detrend)
        assert after[0, 7] == pytest.approx(before[0, 7]) and base_after[0, 7] == pytest.approx(base[0, 7])
        assert not np.allclose(np.delete(after[0], 7), np.delete(before[0], 7))


def test_a_straight_line_over_the_years_does_not_change_the_detrended_tests():
    rng = np.random.default_rng(6)
    values, index = simulated(rng, 0.7, n_nodes=40)
    years = np.arange(2005, 2025)
    line = (years - 2014.5)[:, None] * rng.normal(size=40)[None, :]
    versions = E.shuffled_index(index, 5, rng)
    assert E.correlations(values + line, versions, years, detrend=True) == pytest.approx(
        E.correlations(values, versions, years, detrend=True))
    with_line = E.prediction_scores(values + line, index + 0.3 * (years - 2014.5), years, detrend=True)
    without = E.prediction_scores(values, index, years, detrend=True)
    assert with_line[0] == pytest.approx(without[0]) and with_line[1] == pytest.approx(without[1])
    assert with_line[2] == pytest.approx(without[2])


def test_a_common_trend_alone_passes_only_without_detrending():
    rng = np.random.default_rng(7)
    years = np.arange(20)
    index = 0.3 * (years - 9.5) + rng.normal(scale=0.3, size=20)
    values = 0.3 * (years - 9.5)[:, None] + rng.normal(size=(20, 200))
    plain = E.run_tests(values, index, years, n_shuffles=199, rng=rng)
    detrended = E.run_tests(values, index, years, detrend=True, n_shuffles=199, rng=rng)
    assert plain["p_map"] <= 0.01 and plain["p_prediction"] <= 0.01
    assert detrended["p_map"] > 0.05 and detrended["p_prediction"] > 0.05


def test_removing_pairs_of_years_shows_which_pair_carries_a_result():
    rng = np.random.default_rng(8)
    index = rng.normal(scale=0.1, size=10)
    index[[2, 6]] = 3.0, -3.0                                                   # two years carry the whole signal
    values = rng.normal(size=(10, 80))
    values[[2, 6], :40] += np.array([[3.0], [-3.0]])
    pairs = E.remove_pairs(values, index, n_shuffles=99)
    assert len(pairs["passed"]) == 45 and pairs["first"][0] == 0 and pairs["second"][-1] == 9
    carrying = (pairs["first"] == 2) & (pairs["second"] == 6)
    assert not pairs["passed"][carrying][0]
    assert pairs["r_prediction"][carrying][0] < np.median(pairs["r_prediction"])
    neither = ~np.isin(pairs["first"], (2, 6)) & ~np.isin(pairs["second"], (2, 6))
    assert pairs["passed"][neither].mean() > 0.75                               # most pairs without them pass
    again = E.remove_pairs(values, index, n_shuffles=99)
    assert (again["p_map"] == pairs["p_map"]).all()                             # fixed seed


def test_sectors_of_the_tropics():
    lat = np.array([0.0, 0.0, 0.0, 30.0, -30.0, 10.0])
    lon = np.array([150.0, 180.0, 240.0, 200.0, 250.0, 238.0])
    west, centre, far_east = E.tropical_sectors(lat, lon)
    assert west.tolist() == [True, False, False, False, False, False]
    assert centre.tolist() == [False, True, False, False, False, True]
    assert far_east.tolist() == [False, False, True, False, False, False]


def test_source_bands_add_up_to_the_in_strength_of_the_region():
    rng = np.random.default_rng(9)
    n_nodes, n_years, n_edges = 12, 6, 60
    source, target = rng.integers(0, n_nodes, n_edges), rng.integers(8, n_nodes, n_edges)
    year_events = rng.integers(3, 9, (n_nodes, n_years)).astype(np.float32)
    matched = rng.integers(0, 3, (n_edges, n_years)).astype(np.float32)
    band = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 1, 1, 1])
    region = np.array([9, 10, 11])
    series = E.band_series(matched, year_events, source, target, band, region, n_nodes)
    whole = E.year_strength(matched, year_events, source, target, n_nodes)[region].mean(0)
    assert series.shape == (n_years, 3) and series.sum(1) == pytest.approx(whole)
    only_north = E.year_strength(matched, year_events, source, target, n_nodes, keep=band[source] == 0)
    assert series[:, 0] == pytest.approx(only_north[region].mean(0))
    keep = rng.random(n_edges) < 0.5
    strict = E.band_series(matched, year_events, source, target, band, region, n_nodes, keep=keep)
    assert (strict <= series + 1e-9).all() and strict.sum() < series.sum()


def test_slopes_of_the_bands_add_up_and_give_the_shares():
    rng = np.random.default_rng(10)
    index = rng.normal(size=20)
    series = np.stack([2.0 * index, -0.5 * index, 0.0 * index], axis=1) + 7.0
    slope = E.slopes(series, index)
    assert slope == pytest.approx([2.0, -0.5, 0.0])
    assert E.slopes(series.sum(1, keepdims=True), index)[0] == pytest.approx(slope.sum())
    assert E.shares(slope) == pytest.approx([4 / 3, -1 / 3, 0.0])             # one band works against the other


def test_a_signal_in_one_source_band_is_found_there_only():
    rng = np.random.default_rng(11)
    index = rng.normal(size=20)
    series = rng.normal(size=(20, 6))
    series[:, 2] -= 3.0 * index
    result = E.series_tests(series, index, n_shuffles=999, rng=rng)
    assert result["r"][2] < -0.6 and result["adjusted"][2] <= 0.01 and result["slope"][2] < -1
    assert (np.delete(result["adjusted"], 2) > 0.05).all()
    expected = [(2, -1)]
    assert E.is_reproduced(result, result, expected)
    flipped = dict(result, r=-result["r"])
    assert not E.is_reproduced(result, flipped, expected)                       # other sign in the strict network
    assert not E.is_reproduced(result, result, [(2, -1), (0, 1)])


def test_without_a_signal_about_five_percent_of_the_series_pass():
    rng = np.random.default_rng(12)
    p, adjusted = [], []
    for _ in range(200):
        result = E.series_tests(rng.normal(size=(20, 6)), rng.normal(size=20), n_shuffles=199, rng=rng)
        p.extend(result["p"])
        adjusted.append(result["adjusted"].min() <= 0.05)
    assert 0.03 <= np.mean(np.array(p) <= 0.05) <= 0.07
    assert np.mean(adjusted) <= 0.10                                            # the adjustment holds the false alarms


def test_the_year_value_of_a_record_with_gaps_ignores_the_season():
    time = pd.date_range("2010-01-01", "2014-12-31 23:00", freq="h")
    season = np.cos(2 * np.pi * (time.month - 1) / 12)                  # a strong season, the same every year
    year = np.where(time.month >= 7, time.year, time.year - 1)          # the year from July to June
    offset = pd.Series(year).map({2010: 0.0, 2011: 1.0, 2012: -1.0, 2013: 0.0}).to_numpy()
    values = pd.Series(10 * season + np.nan_to_num(offset), index=time)
    full = E.year_anomaly(values, [2010, 2011, 2012, 2013])
    assert np.allclose(full - full[0], [0.0, 1.0, -1.0, 0.0])
    gaps = values.copy()
    gaps[(time >= "2011-11-01") & (time < "2012-02-01")] = np.nan       # three winter months of 2011/12 are missing
    with_gaps = E.year_anomaly(gaps, [2010, 2011, 2012, 2013])
    assert np.allclose(with_gaps - with_gaps[0], [0.0, 1.0, -1.0, 0.0], atol=0.1)
    plain = gaps.groupby(year).mean()                                   # the plain mean of the hours shifts by the season
    assert abs((plain[2011] - plain[2010]) - 1.0) > 1.0
    gaps[(time >= "2012-08-01") & (time < "2012-12-15")] = np.nan       # more than three months of 2012/13 are missing
    assert np.isnan(E.year_anomaly(gaps, [2010, 2011, 2012, 2013])[2])


def test_leaving_out_the_one_year_that_carries_a_correlation_removes_it():
    rng = np.random.default_rng(2)
    index = rng.normal(size=12)
    series = rng.normal(size=12)
    index[5], series[5] = 30.0, 30.0
    left_out = E.leave_one_out(series, index)
    assert np.corrcoef(series, index)[0, 1] > 0.95
    assert abs(left_out[5]) < 0.6 and (np.delete(left_out, 5) > 0.95).all()
