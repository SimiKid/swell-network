"""
Tests for the event rule in `src/events.py`.

Each test builds a short artificial swell series whose events are known by
construction, so the tests need no ERA5 data. Most series have one node; the
time axis is 6-hourly, as in ERA5.
"""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from src import era5
from src import events as E


def six_hourly(n, start="2016-01-01"):
    return pd.date_range(start, periods=n, freq="6h").values


def one_node(height, period=12.0, direction=270.0):
    """Series dictionary for a single node from a list of heights."""
    h = np.asarray(height, np.float32)[:, None]
    p = np.full_like(h, period) if np.isscalar(period) else np.asarray(period, np.float32)[:, None]
    d = np.full_like(h, direction)
    return {"shts": h, "mpts": p, "mdts": d}


# ---- thresholds -------------------------------------------------------------------------------

def test_threshold_is_the_percentile_per_month():
    months = np.array([1] * 100 + [7] * 100)
    height = np.concatenate([np.arange(100), 1000 + np.arange(100)]).astype(np.float32)[:, None]
    thr = E.monthly_thresholds(height, months, pct=95)
    assert thr[0, 0] == pytest.approx(np.percentile(np.arange(100), 95))
    assert thr[6, 0] == pytest.approx(1000 + np.percentile(np.arange(100), 95))
    assert np.isnan(thr[1, 0])                      # no data in February


def test_threshold_ignores_missing_values():
    months = np.ones(5, int)
    height = np.array([[1], [2], [np.nan], [3], [4]], np.float32)
    assert E.monthly_thresholds(height, months, pct=50)[0, 0] == pytest.approx(2.5)


def test_all_missing_node_gets_no_threshold_and_no_events():
    months = np.ones(4, int)
    height = np.full((4, 1), np.nan, np.float32)
    thr = E.monthly_thresholds(height, months)
    assert np.isnan(thr[0, 0])
    exceed = E.exceedances(height, np.full_like(height, 15), thr, months)
    assert not exceed.any()


def test_same_height_is_an_event_in_one_month_and_not_in_another():
    # 3 m is large in a calm July and ordinary in a stormy January
    months = np.array([1, 1, 1, 7, 7, 7])
    height = np.array([[5], [6], [3], [1], [1], [3]], np.float32)
    thr = np.full((12, 1), np.nan, np.float32)
    thr[0, 0], thr[6, 0] = 5.5, 2.0
    exceed = E.exceedances(height, np.full_like(height, 12), thr, months)
    assert exceed[:, 0].tolist() == [False, True, False, False, False, True]


def test_alternative_b_uses_long_period_heights_only():
    months = np.ones(4, int)
    height = np.array([[9], [1], [2], [3]], np.float32)
    period = np.array([[6], [12], [12], [12]], np.float32)     # the 9 m have a short period
    thr = E.thresholds_long_period_only(height, period, months, pct=50)
    assert thr[0, 0] == pytest.approx(2.0)


def test_alternative_c_gives_the_same_share_of_exceedances():
    # 100 steps, 5% = 5 exceedances wanted; long periods at 20 steps
    rng = np.random.default_rng(3)
    months = np.ones(100, int)
    height = rng.uniform(0, 5, (100, 1)).astype(np.float32)
    period = np.full((100, 1), 8.0, np.float32)
    period[rng.choice(100, 20, replace=False)] = 12.0
    thr = E.thresholds_equal_share(height, period, months, pct=95)
    assert E.exceedances(height, period, thr, months).sum() == 5


def test_alternative_c_takes_every_long_step_when_there_are_too_few():
    months = np.ones(100, int)
    height = np.ones((100, 1), np.float32)
    period = np.full((100, 1), 8.0, np.float32)
    period[[10, 20]] = 12.0                                     # only 2 long-period steps, 5 wanted
    thr = E.thresholds_equal_share(height, period, months, pct=95)
    assert np.isneginf(thr[0, 0])
    assert E.exceedances(height, period, thr, months).sum() == 2


# ---- exceedances and episodes -----------------------------------------------------------------

def test_short_period_is_not_an_exceedance():
    months = np.ones(3, int)
    height = np.array([[1], [9], [1]], np.float32)
    thr = np.full((12, 1), 5.0, np.float32)
    assert E.exceedances(height, np.full_like(height, 8.0), thr, months).sum() == 0
    assert E.exceedances(height, np.full_like(height, 10.0), thr, months).sum() == 1   # 10 s counts


def test_one_episode_gives_one_event_at_the_peak():
    height = np.array([1, 1, 6, 8, 7, 1, 1], np.float32)[:, None]
    exceed = height > 5
    node, first, last, peak = E.find_episodes(exceed, height, max_gap=0)
    assert node.tolist() == [0] and first.tolist() == [2] and last.tolist() == [4] and peak.tolist() == [3]


@pytest.mark.parametrize("gap_steps, expected_events", [
    (1, 1),     # 6 h below the limits: same swell train
    (2, 1),     # 12 h
    (4, 1),     # 24 h, the longest gap that is bridged
    (5, 2),     # 30 h: two episodes
    (8, 2),     # 48 h
])
def test_gaps_up_to_24_hours_are_bridged(gap_steps, expected_events):
    height = np.array([1, 8] + [1] * gap_steps + [9, 1], np.float32)[:, None]
    node, _, _, peak = E.find_episodes(height > 5, height, max_gap=E.MAX_GAP_STEPS)
    assert len(node) == expected_events
    if expected_events == 1:
        assert peak.tolist() == [2 + gap_steps]    # the higher of the two peaks


def test_peak_is_never_a_bridged_step():
    # step 3 is the highest, but it lies in a bridged gap (period too short): the event is at step 1 or 5
    height = np.array([[1], [7], [1], [9], [1], [8], [1]], np.float32)
    exceed = np.array([[0], [1], [0], [0], [0], [1], [0]], bool)
    _, _, _, peak = E.find_episodes(exceed, height, max_gap=4)
    assert peak.tolist() == [5]


def test_episodes_are_found_per_node():
    height = np.array([[8, 1], [1, 1], [1, 9], [1, 1]], np.float32)
    node, _, _, peak = E.find_episodes(height > 5, height, max_gap=0)
    assert node.tolist() == [0, 1] and peak.tolist() == [0, 2]


def test_events_of_a_node_are_at_least_36_hours_apart():
    # whatever the exceedances look like, the peaks of two episodes keep the spacing that the
    # link measure relies on (q <= 1, see `src/links.py`)
    rng = np.random.default_rng(5)
    exceed = rng.random((3000, 6)) < 0.3
    height = rng.gamma(2, 1, exceed.shape).astype(np.float32)
    node, _, _, peak = E.find_episodes(exceed, height)
    assert len(node) > 100
    same_node = np.diff(node) == 0
    assert np.diff(peak)[same_node].min() >= E.MIN_EVENT_SPACING_STEPS == 6


def test_no_exceedance_gives_empty_arrays():
    height = np.ones((5, 3), np.float32)
    node, first, last, peak = E.find_episodes(height > 5, height)
    assert len(node) == len(first) == len(last) == len(peak) == 0


# ---- the full rule -----------------------------------------------------------------------------

def test_build_events_on_a_known_series():
    # 200 calm steps in January with two swell trains; the period drops below 10 s in the second
    height = np.ones(200, np.float32)
    height[50:54] = [5, 7, 6, 5]
    height[120:123] = [6, 8, 6]
    period = np.full(200, 12.0, np.float32)
    period[120:123] = 8.0                           # short period: not swell from afar
    times = six_hourly(200)
    events, thr = E.build_events(times, one_node(height, period), pct=95)
    assert len(events) == 1
    row = events.iloc[0]
    assert row.step == 51 and row.height == 7 and row.period == 12 and row.direction == 270
    assert row.first_step == 50 and row.last_step == 53
    assert row.duration_h == 24 and row.n_exceeding == 4
    assert pd.Timestamp(row.time) == pd.Timestamp(times[51])


def test_event_carries_the_peak_period_of_its_peak_step():
    height = np.ones(200, np.float32)
    height[50:54] = [5, 7, 6, 5]
    series = one_node(height)
    events, _ = E.build_events(six_hourly(200), series)
    assert np.isnan(events.iloc[0].peak_period)             # no pp1d given: the column is empty
    series[era5.PEAK_PERIOD_VAR] = np.arange(200, dtype=np.float32)[:, None] / 10
    with_peak, _ = E.build_events(six_hourly(200), series)
    assert with_peak.iloc[0].peak_period == pytest.approx(5.1)   # the value at step 51, the peak
    # the peak period takes no part in the rule: all other columns are the same
    pd.testing.assert_frame_equal(events.drop(columns="peak_period"), with_peak.drop(columns="peak_period"))


def test_bridged_gap_counts_only_exceeding_steps():
    height = np.ones(100, np.float32)
    height[[40, 43]] = [8, 9]                       # two exceedances with 12 h between them
    events, _ = E.build_events(six_hourly(100), one_node(height))
    assert len(events) == 1
    assert events.iloc[0].n_exceeding == 2 and events.iloc[0].duration_h == 24


def test_result_is_identical_on_every_run():
    rng = np.random.default_rng(0)
    series = {"shts": rng.gamma(2, 1, (400, 5)).astype(np.float32),
              "mpts": rng.uniform(6, 16, (400, 5)).astype(np.float32),
              "mdts": rng.uniform(0, 360, (400, 5)).astype(np.float32)}
    first, _ = E.build_events(six_hourly(400), series)
    second, _ = E.build_events(six_hourly(400), series)
    pd.testing.assert_frame_equal(first, second)
    assert np.array_equal(E.count_events(six_hourly(400), series), np.bincount(first.node_id, minlength=5))


def test_uneven_time_steps_are_refused():
    times = six_hourly(10)
    times = np.delete(times, 4)                     # one missing time step
    with pytest.raises(ValueError):
        E.check_time_steps(times)


# ---- storage -----------------------------------------------------------------------------------

def test_write_load_and_event_matrix(tmp_path):
    height = np.ones(100, np.float32)
    height[[10, 60]] = 9
    times = six_hourly(100)
    events, thr = E.build_events(times, one_node(height))
    path = tmp_path / "events.nc"
    E.write_events(events, thr, times, path=path)
    loaded, loaded_thr, loaded_times = E.load_events(path)
    pd.testing.assert_frame_equal(events, loaded[events.columns], check_dtype=False)
    assert np.array_equal(thr, loaded_thr, equal_nan=True)
    matrix = E.event_matrix(loaded, len(loaded_times), 1)
    assert matrix.shape == (100, 1) and np.flatnonzero(matrix[:, 0]).tolist() == [10, 60]


def test_load_events_without_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        E.load_events(tmp_path / "events.nc")


def test_node_series_are_in_node_id_order(tmp_path, monkeypatch):
    # a 2 x 2 grid in which the node ids do not follow the storage order
    lat, lon = np.array([10.0, 8.0]), np.array([200.0, 202.0])
    masks = xr.Dataset({"node": (("latitude", "longitude"), [[1, 1], [0, 1]]),
                        "node_id": (("latitude", "longitude"), [[2, 0], [-1, 1]])},
                       coords={"latitude": lat, "longitude": lon})
    field = np.array([[[100, 101], [102, 103]]], np.float32)     # one time step, value = position
    ds = xr.Dataset({name: (("valid_time", "latitude", "longitude"), field) for name in era5.SWELL_VARS},
                    coords={"valid_time": six_hourly(1), "latitude": lat, "longitude": lon})
    ds.to_netcdf(tmp_path / "era5_swell_2016.nc")
    monkeypatch.setattr(era5, "ERA5_DIR", tmp_path)
    _, series = E.load_node_series(masks, years=(2016,))
    assert series["shts"][0].tolist() == [101, 103, 100]          # node 0, node 1, node 2
    # a variable that the file does not have comes back as NaN when it is optional
    _, series = E.load_node_series(masks, years=(2016,), optional=(era5.PEAK_PERIOD_VAR,))
    assert series["shts"][0].tolist() == [101, 103, 100]
    assert np.isnan(series[era5.PEAK_PERIOD_VAR]).all() and series[era5.PEAK_PERIOD_VAR].shape == (1, 3)
