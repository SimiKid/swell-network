"""Tests for `src/traveltimes.py`: planted delays with a known answer."""
import numpy as np
import pytest

from src import traveltimes as D
from src.network import group_speed_km_day


def planted(delays, T=6000):
    """Node 0 has an event every 100 steps, node 1 follows after the given delays in turn."""
    matrix = np.zeros((T, 2), bool)
    starts = np.arange(50, T - 100, 100)
    matrix[starts, 0] = True
    matrix[starts + np.resize(delays, len(starts)), 1] = True
    return matrix


def test_swell_hours():
    assert D.swell_hours(group_speed_km_day(14.0) * 2, 14.0) == pytest.approx(48)


def test_matches_are_counted_at_their_delay():
    matrix = planted([8])
    counts = D.matches_per_delay(matrix, np.array([0]), np.flatnonzero(matrix[:, 1]), max_lag=20)
    assert counts[0, 8] == matrix[:, 0].sum() and counts.sum() == counts[0, 8]


def test_matches_agree_with_the_link_scan():
    rng = np.random.default_rng(1)
    matrix = rng.random((800, 4)) < 0.1
    counts = D.matches_per_delay(matrix, np.array([0, 2]), np.flatnonzero(matrix[:, 3]), max_lag=12)
    E = matrix.astype(int)
    assert counts[1, 5] == E[:-5, 2] @ E[5:, 3] and counts[0, 12] == E[:-12, 0] @ E[12:, 3]


def test_chance_is_removed():
    # independent nodes: nothing is left beyond chance in the mean
    rng = np.random.default_rng(2)
    matrix = rng.random((20000, 2)) < 0.05
    excess = D.excess_matches(matrix, np.array([0]), np.flatnonzero(matrix[:, 1]), shifts=range(1, 11),
                              steps_per_year=1461, max_lag=40)
    assert abs(excess[0, 1:].mean()) < 0.05 * 20000 * 0.05 ** 2


def test_late_tail_makes_the_mean_longer_than_the_most_common_delay():
    matrix = planted([8, 8, 8, 10, 14])
    steps = np.flatnonzero(matrix[:, 1])
    counts = D.matches_per_delay(matrix, np.array([0]), steps, max_lag=20)
    window = np.ones(counts.shape, bool)
    share = np.resize([8, 8, 8, 10, 14], matrix[:, 0].sum()).mean()
    assert counts[0].argmax() == 8
    assert D.mean_delay(counts, window)[0] == pytest.approx(share)
    assert np.isnan(D.mean_delay(np.zeros((1, 21)), window)[0])


def test_window_holds_the_swell_speeds_of_the_filter():
    window = D.swell_window([group_speed_km_day(15.0) * 2])[0]
    assert window[8] and not window[0]                      # 15 s swell needs 8 steps
    assert not window[4 - 1 - 1] and not window[14]         # 25 s needs 4.8 steps, 10 s needs 12


def test_profile_and_quantiles():
    excess = np.zeros((1, 21))
    excess[0, [8, 10, 12]] = 1, 2, 1
    bins = np.array([0.7, 0.9, 1.1, 1.3])
    profile = D.pooled_profile(excess, np.ones(excess.shape, bool), [10], bins)
    assert profile.tolist() == [0.25, 0.5, 0.25]
    assert D.profile_quantiles(profile, bins, (0.5,))[0] == pytest.approx(1.0)


def test_symmetric_window_stays_symmetric_at_the_ends():
    window = D.symmetric_window([10, 3, 55], half_width=4, max_lag=56)
    assert [np.flatnonzero(w).tolist() for w in window] == [list(range(6, 15)), [1, 2, 3, 4, 5], [54, 55, 56]]


def test_symmetric_window_gives_no_late_mean_for_an_even_spread():
    excess = np.ones((1, 57))                               # the same number of matches at every delay
    assert D.mean_delay(excess, D.symmetric_window([10]))[0] == pytest.approx(10)
    assert D.mean_delay(excess, D.swell_window([3000]))[0] > 10
