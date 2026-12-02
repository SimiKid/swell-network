"""
Tests for the link scan and the significance test in `src/links.py`.

The tests use small event tables in which a link is planted by construction:
the events of one node are copied to another node a few steps later.
"""
import numpy as np
import pandas as pd
import pytest

from src import links as L


def events_with_link(T=400, delay=8, n_events=30, seed=0):
    """Node 0 has random events, node 1 repeats them `delay` steps later, node 2 is independent."""
    rng = np.random.default_rng(seed)
    E = np.zeros((T, 3), bool)
    E[rng.choice(T - 20, n_events, replace=False), 0] = True
    E[np.flatnonzero(E[:, 0]) + delay, 1] = True
    E[rng.choice(T, n_events, replace=False), 2] = True
    return E


# ---- lag scan ----------------------------------------------------------------------------------

def test_planted_link_is_found_at_its_delay():
    E = events_with_link(delay=8)
    q, lag = L.lag_scan(E, E, max_lag=20)
    assert lag[0, 1] == 8
    assert q[0, 1] >= 1.0                             # every event of node 0 is followed, n_0 = n_1
    assert q[0, 1] > 3 * q[0, 2]                      # far stronger than the independent node


def test_direction_of_the_link():
    E = events_with_link(T=3000, delay=8)
    q, _ = L.lag_scan(E, E, max_lag=20)
    assert q[0, 1] > 3 * q[1, 0]                      # node 1 does not lead node 0


def test_count_is_summed_over_neighbouring_delays():
    # events of node 1 come 7, 8 or 9 steps after those of node 0: one link at delay 8
    T = 300
    E = np.zeros((T, 2), bool)
    starts = np.arange(10, 250, 20)
    E[starts, 0] = True
    E[starts + 7 + (np.arange(len(starts)) % 3), 1] = True
    q, lag = L.lag_scan(E, E, max_lag=20)
    assert lag[0, 1] == 8 and q[0, 1] == pytest.approx(1.0)


def test_same_time_events_give_no_link():
    T = 200
    E = np.zeros((T, 2), bool)
    E[np.arange(5, 195, 15), :] = True               # both nodes always at the same step
    q, _ = L.lag_scan(E, E, max_lag=10)
    assert q[0, 1] == 0                               # delay 0 is left out, also from the window


def test_shortest_delay_is_found():
    E = events_with_link(delay=1)
    q, lag = L.lag_scan(E, E, max_lag=20)
    assert lag[0, 1] == 1 and q[0, 1] >= 1.0


def test_node_without_events_has_no_link():
    E = events_with_link()
    E[:, 2] = False
    q, _ = L.lag_scan(E, E, max_lag=20)
    assert np.all(q[:, 2] == 0) and np.all(q[2, :] == 0)


def test_diagonal_is_zero():
    E = events_with_link()
    q, lag = L.lag_scan(E, E, max_lag=20)
    assert np.all(np.diag(q) == 0) and np.all(np.diag(lag) == 0)


def spaced_events(T, N, spacing, rng):
    """Random events with at least `spacing` steps between two events of one node."""
    E = np.zeros((T, N), bool)
    for k in range(N):
        t = int(rng.integers(0, spacing))
        while t < T:
            E[t, k] = True
            t += spacing + int(rng.integers(0, 12))
    return E


def test_measure_stays_at_or_below_one_when_events_keep_their_spacing():
    # the event rule keeps two events of a node 6 steps apart, more than the window of 3 steps,
    # so every event is counted at most once per window, even for a node that copies another
    rng = np.random.default_rng(7)
    E = spaced_events(3000, 12, spacing=6, rng=rng)
    E[-5:, 0] = False                                 # so that no event wraps around the end
    E[:, 1] = np.roll(E[:, 0], 5)                     # planted link with every event followed
    q, lag = L.lag_scan(E, E, max_lag=20)
    assert lag[0, 1] == 5 and q[0, 1] == pytest.approx(1.0)
    assert q.max() <= 1 + 1e-6


def test_measure_can_pass_one_when_two_events_share_a_window():
    # not possible with real events; shown here so that the reason for the limit is on record
    E = np.zeros((300, 2), bool)
    E[np.arange(10, 250, 20), 0] = True
    E[np.arange(10, 250, 20) + 4, 1] = True
    E[np.arange(10, 250, 20) + 5, 1] = True           # two events of node 1, one step apart
    q, _ = L.lag_scan(E, E, max_lag=20)
    assert q[0, 1] > 1


# ---- chance values -----------------------------------------------------------------------------

def test_shift_by_whole_years_keeps_the_season_and_wraps():
    E = np.zeros((40, 1), bool)
    E[[3, 38], 0] = True
    shifted = L.shift_years(E, 1, steps_per_year=10)
    assert np.flatnonzero(shifted[:, 0]).tolist() == [8, 13]   # 3 -> 13, 38 wraps to 8
    assert {t % 10 for t in np.flatnonzero(shifted[:, 0])} == {3, 8}   # same place in the "year"


def test_shift_breaks_the_planted_link():
    E = events_with_link(T=400, delay=8)
    q, _ = L.lag_scan(E, L.shift_years(E, 1, steps_per_year=100), max_lag=20)
    assert q[0, 1] < 0.5


def test_pairs_are_grouped_by_event_number():
    groups, edges = L.pair_groups([10, 10, 1000, 1000], n_groups=2)
    assert groups[0, 1] == 0 and groups[2, 3] == 1    # quiet pair and busy pair
    assert np.all(np.diag(groups) == -1)
    assert edges.shape == (1, 3)


def test_pairs_are_grouped_by_latitude_band_and_event_number():
    lat = [40, 45, -40, -45, 0, 5]                      # two northern, two southern, two tropical nodes
    groups, edges = L.pair_groups([10, 20, 10, 20, 10, 20], latitude=lat, n_groups=1)
    assert groups[0, 1] == 0                            # north -> north: combination 0
    assert groups[0, 2] == 2                            # north -> south: combination 2
    assert groups[2, 0] == 6                            # south -> north: combination 6
    assert groups[4, 2] == 5                            # tropics -> south: combination 5
    assert edges.shape == (9, 2)
    assert L.latitude_band([25, 20, 0, -20, -25]).tolist() == [0, 1, 1, 1, 2]


def test_travel_time_never_exceeds_the_longest_delay():
    # node 1 follows node 0 after 10 steps (5 times) and after 11 steps (8 times); the scan stops at 10
    E = np.zeros((600, 2), bool)
    starts = np.arange(5, 560, 40)[:13]
    E[starts, 0] = True
    E[starts + np.array([10] * 5 + [11] * 8), 1] = True
    q, lag, window = L.lag_scan(E, E, max_lag=10, return_window=True)
    assert lag[0, 1] == 10 and window[0, 1] <= 10       # the count at 11 is outside the range
    assert q[0, 1] == pytest.approx(5 / 13)


def test_window_centre_can_differ_from_the_travel_time():
    # counts at delays 7, 8 and 9 of 2, 5 and 6: the window around 8 wins (13), its largest count is at 9
    E = np.zeros((2000, 2), bool)
    starts = np.arange(10, 1900, 30)[:13]
    E[starts, 0] = True
    delays = [7] * 2 + [8] * 5 + [9] * 6
    E[starts + np.array(delays), 1] = True
    q, lag, window = L.lag_scan(E, E, max_lag=20, return_window=True)
    assert window[0, 1] == 8 and lag[0, 1] == 9


def test_chance_tail_with_several_groups():
    rng = np.random.default_rng(4)
    N = 40
    groups = np.where(rng.random((N, N)) < 0.5, 0, 3).astype(np.int16)   # groups 1 and 2 are empty
    np.fill_diagonal(groups, -1)
    scans = [rng.random((N, N)).astype(np.float32) * (1 + (groups == 3)) for _ in range(4)]
    tail = L.ChanceTail(groups, n_scans=4, pct=99.0)
    for q in scans:
        tail.add(q)
    thr = tail.thresholds()
    assert np.isinf(thr[1]) and np.isinf(thr[2])
    for g in (0, 3):
        pool = np.concatenate([q[groups == g] for q in scans])
        assert np.mean(pool > thr[g]) <= 0.01 < np.mean(pool >= thr[g])


def test_chance_tail_gives_the_exact_threshold():
    rng = np.random.default_rng(1)
    N = 60
    groups = np.zeros((N, N), np.int8)
    np.fill_diagonal(groups, -1)
    scans = [rng.random((N, N)).astype(np.float32) for _ in range(5)]
    tail = L.ChanceTail(groups, n_scans=5, pct=99.0)
    for q in scans:
        tail.add(q)
    pool = np.concatenate([q[groups == 0] for q in scans])
    thr = tail.thresholds()[0]
    assert np.mean(pool > thr) <= 0.01                 # at most 1% of the chance values above it
    assert np.mean(pool >= thr) > 0.01                 # and it is the smallest such value


def test_significance_uses_the_threshold_of_the_group():
    q = np.array([[0, 0.5], [0.5, 0]], np.float32)
    groups = np.array([[-1, 0], [1, -1]], np.int8)
    sig = L.significance(q, groups, np.array([0.4, 0.6], np.float32))
    assert sig.tolist() == [[False, True], [False, False]]


# ---- full test on artificial data --------------------------------------------------------------

def test_planted_links_are_significant_and_random_pairs_rarely():
    rng = np.random.default_rng(2)
    steps_per_year, years = 50, 21
    T, N = steps_per_year * years, 40
    E = rng.random((T, N)) < 0.03                      # independent random events
    for src, tgt in ((0, 1), (2, 3), (4, 5)):          # three planted links with delay 5
        E[:, tgt] = np.roll(E[:, src], 5) | (rng.random(T) < 0.01)
    q, lag = L.lag_scan(E, E, max_lag=12)
    groups, edges = L.pair_groups(E.sum(0), n_groups=2)
    tail = L.ChanceTail(groups, n_scans=20, pct=99.0)
    for k in range(1, 21):
        tail.add(L.lag_scan(E, L.shift_years(E, k, steps_per_year), max_lag=12)[0])
    sig = L.significance(q, groups, tail.thresholds())
    for src, tgt in ((0, 1), (2, 3), (4, 5)):
        assert sig[src, tgt] and lag[src, tgt] == 5
    others = sig.copy()
    others[[0, 2, 4], [1, 3, 5]] = False
    assert others.sum() <= 0.03 * N * (N - 1)          # few chance links among the rest


# ---- storage -----------------------------------------------------------------------------------

def test_write_and_load_links(tmp_path):
    q = np.array([[0, 0.9], [0.1, 0]], np.float32)
    lag = np.array([[0, 7], [3, 0]], np.int16)
    groups = np.array([[-1, 0], [0, -1]], np.int8)
    thresholds = np.array([0.5], np.float32)
    sig = L.significance(q, groups, thresholds)
    links = L.links_table(q, lag, sig, np.array([10, 20]), groups, thresholds)
    path = tmp_path / "links.nc"
    L.write_links(links, np.array([10, 20]), thresholds, np.array([0.0, 1.0]), path=path)
    loaded, tested = L.load_links(path)
    pd.testing.assert_frame_equal(links, loaded[links.columns], check_dtype=False)
    assert loaded.iloc[0].source == 10 and loaded.iloc[0].target == 20 and loaded.iloc[0].lag_h == 42
    assert tested.tolist() == [10, 20]
