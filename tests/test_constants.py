"""
Tests that the steps agree on the numbers they share.

Each number of the method is defined once: the time step and the event rule
in `src/events.py`, the delays of the scan in `src/links.py`, the filters in
`src/network.py`. The other modules import them. These tests fail when a
module gets a copy of its own that drifts away, or when a constant is changed
without the constant that depends on it.
"""
import pytest

from src import events as E
from src import links as L
from src import network as W


def test_all_steps_use_the_same_time_step():
    assert L.STEPS_PER_DAY * E.STEP_HOURS == 24
    assert W.STEPS_PER_DAY == L.STEPS_PER_DAY
    assert L.STEPS_PER_YEAR == 365.25 * L.STEPS_PER_DAY      # a year shift keeps the date within a day


def test_filters_use_the_delays_and_the_tolerance_of_the_link_scan():
    assert W.MIN_LAG_STEPS == L.MIN_LAG_STEPS
    assert W.MAX_LAG_STEPS == L.max_lag_steps() == L.MAX_LAG_DAYS * L.STEPS_PER_DAY
    assert W.TOLERANCE_STEPS == L.TOLERANCE_STEPS


def test_speed_filter_starts_at_the_period_limit_of_the_events():
    assert W.MIN_PERIOD_S == E.MIN_PERIOD
    assert W.SPEED_RANGE[0] == pytest.approx(float(W.group_speed_km_day(E.MIN_PERIOD)))
    assert W.SPEED_RANGE[0] < W.SPEED_RANGE[1]


def test_two_events_of_a_node_never_fall_inside_one_window():
    # The link measure q stays at or below 1 only if a window of 2 tol + 1 steps can hold
    # at most one event of a node (see `lag_scan`).
    assert E.MIN_EVENT_SPACING_STEPS == E.MAX_GAP_STEPS + 2
    assert E.MIN_EVENT_SPACING_STEPS >= 2 * L.TOLERANCE_STEPS + 1
