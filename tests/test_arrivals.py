"""
Tests for the extension in `src/arrivals.py`: arrival events on the wave period and their sources.

Small artificial series whose answer is known. No downloaded data is needed.
"""
import numpy as np

from src import arrivals as A
from src import links as L

STEPS_PER_MONTH = 120       # 30 days of 4 steps, an artificial calendar of 12 equal months


def calendar(n_years):
    """Calendar month (1 to 12) of every time step for `n_years` artificial years."""
    return np.tile(np.repeat(np.arange(1, 13), STEPS_PER_MONTH), n_years)


def flat_period(n_years, n_nodes=1):
    """A peak period of 10 s at every step. Its 95th percentile is 10 s, so only a longer period exceeds."""
    return np.full((12 * STEPS_PER_MONTH * n_years, n_nodes), 10.0, np.float32)


def test_one_arrival_per_episode_at_the_longest_period():
    period = flat_period(2)
    period[[50, 51, 52], 0] = (18.0, 21.0, 19.0)            # one arrival of three steps
    arrivals, thresholds = A.arrival_events(period, calendar(2))
    assert thresholds.shape == (12, 1) and np.all(thresholds == 10.0)
    assert np.flatnonzero(arrivals[:, 0]).tolist() == [51]


def test_exceedances_up_to_24_hours_apart_are_one_arrival():
    period = flat_period(2)
    period[[300, 305], 0] = (18.0, 20.0)                    # four steps below the threshold between them
    period[[600, 606], 0] = (18.0, 20.0)                    # five steps between them
    arrivals, _ = A.arrival_events(period, calendar(2))
    assert np.flatnonzero(arrivals[:, 0]).tolist() == [305, 600, 606]


def test_the_threshold_is_per_month_and_per_node():
    period = flat_period(2, n_nodes=2)
    months = calendar(2)
    period[months == 7, 0] = 14.0                           # node 0 has long periods all July
    period[[10, 750], 0] = 13.0                             # 13 s exceeds in January (step 10), not in July (step 750)
    period[[10], 1] = 13.0
    arrivals, thresholds = A.arrival_events(period, months)
    assert thresholds[6, 0] == 14.0 and thresholds[0, 0] == 10.0
    assert np.flatnonzero(arrivals[:, 0]).tolist() == [10]
    assert np.flatnonzero(arrivals[:, 1]).tolist() == [10]


def test_missing_periods_give_no_arrival():
    period = flat_period(2)
    period[100, 0] = 20.0
    period[12 * STEPS_PER_MONTH:, 0] = np.nan               # the second year has no peak period
    arrivals, _ = A.arrival_events(period, calendar(2))
    assert np.flatnonzero(arrivals[:, 0]).tolist() == [100]


def spaced_events(rng, n_steps, n_nodes, n_events):
    """Random events, at least six steps apart at every node, as the event rule gives them."""
    events = np.zeros((n_steps, n_nodes), bool)
    for k in range(n_nodes):
        slots = rng.choice(n_steps // 6, n_events, replace=False)
        events[slots * 6 + rng.integers(0, 3), k] = True
    return events


def test_scan_gives_the_link_measure_of_the_main_method():
    rng = np.random.default_rng(1)
    events = spaced_events(rng, 3000, 8, 60)
    events[40:, 5] |= events[:-40, 2]                       # node 5 follows node 2 after 40 steps
    q_all, lag_all = L.lag_scan(events, events)
    targets = [5, 0]
    q, lag = A.scan(events, events[:, targets])
    assert q.shape == (8, 2)
    for column, target in enumerate(targets):
        others = np.arange(8) != target                     # lag_scan sets a node with itself to 0
        assert np.array_equal(q[others, column], q_all[others, target])
        assert np.array_equal(lag[others, column], lag_all[others, target])
    assert lag[2, 0] == 40 and q[2, 0] > 0.6


def test_scan_finds_a_planted_arrival_at_its_delay():
    rng = np.random.default_rng(2)
    sources = spaced_events(rng, 4000, 5, 80)
    arrivals = np.zeros((4000, 1), bool)
    arrivals[32:, 0] = sources[:-32, 3]                     # the target sees source 3 again after 8 days
    q, lag = A.scan(sources, arrivals)
    assert lag[3, 0] == 32 and q[3, 0] > 0.95
    assert np.all(q[[0, 1, 2, 4], 0] < 0.3)


def test_source_groups_divide_by_target_band_and_event_number():
    latitude = np.array([40, 40, 40, 40, 0, 0, 0, 0, -40, -40, -40, -40], float)
    n_events = np.array([50, 60, 200, 300, 50, 60, 200, 300, 50, 60, 200, 300])
    groups = A.source_groups(n_events, latitude, n_targets=2, n_groups=2)
    assert groups.shape == (12, 2)
    # first target: two groups per band, the sources with few events first
    assert groups[:, 0].tolist() == [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
    # the second target has its own six groups
    assert groups[:, 1].tolist() == [g + 6 for g in groups[:, 0].tolist()]


def test_a_planted_far_source_is_significant_and_random_sources_are_not():
    rng = np.random.default_rng(3)
    steps_per_year, n_years, n_sources = 400, 20, 61
    n_steps = steps_per_year * n_years
    sources = spaced_events(rng, n_steps, n_sources, 120)
    arrivals = np.zeros((n_steps, 1), bool)
    arrivals[36:, 0] = sources[:-36, 7]                     # arrivals follow source 7 after 9 days
    latitude = np.where(np.arange(n_sources) % 2 == 0, -45.0, 45.0)
    groups = A.source_groups(sources.sum(0), latitude, n_targets=1, n_groups=2)
    q, lag = A.scan(sources, arrivals)
    tail = L.ChanceTail(groups, n_scans=n_years - 1)
    for years in range(1, n_years):
        tail.add(A.scan(sources, L.shift_years(arrivals, years, steps_per_year))[0])
    significant = L.significance(q, groups, tail.thresholds())
    assert significant[7, 0] and lag[7, 0] == 36
    assert significant.sum() <= 2                           # the planted source, and at most one by chance
