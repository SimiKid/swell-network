"""
Tests of the null models: each must keep what it promises to keep and randomise the rest.
"""
import numpy as np
import pytest

from src import measures as M
from src import nullmodels as N


def random_edges(n, p, seed):
    rng = np.random.default_rng(seed)
    a = rng.random((n, n)) < p
    np.fill_diagonal(a, False)
    return np.nonzero(a)


def line_distance(n, step_km=100.0):
    """Distances between n nodes on a line, `step_km` apart."""
    x = np.arange(n) * step_km
    return np.abs(x[:, None] - x[None, :])


def no_double_edges(s, t, n):
    return len(np.unique(s * n + t)) == len(s)


# ---- random network ----------------------------------------------------------------------------

def test_random_network_has_the_edges_asked_for_and_no_loops():
    s, t = N.random_network(50, 600, np.random.default_rng(1))
    assert len(s) == 600
    assert (s != t).all()
    assert no_double_edges(s, t, 50)
    assert s.min() >= 0 and t.min() >= 0 and s.max() < 50 and t.max() < 50


def test_random_network_can_fill_every_pair():
    s, t = N.random_network(6, 30, np.random.default_rng(2))
    assert no_double_edges(s, t, 6) and (s != t).all()        # all 6 x 5 ordered pairs, each once


def test_random_network_is_the_same_for_the_same_seed():
    first = N.random_network(40, 300, np.random.default_rng(3))
    second = N.random_network(40, 300, np.random.default_rng(3))
    assert np.array_equal(first[0], second[0]) and np.array_equal(first[1], second[1])


def test_random_network_has_reciprocity_near_its_density():
    n = 400
    s, t = N.random_network(n, 16000, np.random.default_rng(4))
    assert M.reciprocity(s, t, n) == pytest.approx(M.density(16000, n), rel=0.15)


# ---- configuration model -----------------------------------------------------------------------

def test_swapping_keeps_every_degree():
    n = 60
    s, t = random_edges(n, 0.15, seed=5)
    s2, t2, _ = N.swap_edges(s, t, n, np.random.default_rng(6))
    assert np.array_equal(np.bincount(s2, minlength=n), np.bincount(s, minlength=n))
    assert np.array_equal(np.bincount(t2, minlength=n), np.bincount(t, minlength=n))


def test_swapping_gives_no_loops_and_no_double_edges():
    n = 60
    s, t = random_edges(n, 0.3, seed=7)              # dense, so many swaps must be skipped
    s2, t2, done = N.swap_edges(s, t, n, np.random.default_rng(8))
    assert (s2 != t2).all()
    assert no_double_edges(s2, t2, n)
    assert 0 < done < 1


def test_swapping_changes_the_network():
    n = 80
    s, t = random_edges(n, 0.1, seed=9)
    s2, t2, _ = N.swap_edges(s, t, n, np.random.default_rng(10))
    same = np.isin(s2 * n + t2, s * n + t).mean()
    assert same < 0.3                                 # about the density is left by chance


def test_swapping_removes_planted_two_way_pairs():
    # a network in which every edge has its reverse: after the swaps the reciprocity is near the density
    n = 80
    s, t = random_edges(n, 0.05, seed=11)
    s, t = np.concatenate([s, t]), np.concatenate([t, s])
    key = np.unique(s * n + t)
    s, t = key // n, key % n
    assert M.reciprocity(s, t, n) == 1.0
    s2, t2, _ = N.swap_edges(s, t, n, np.random.default_rng(12))
    assert M.reciprocity(s2, t2, n) < 0.25


def test_swapping_leaves_the_input_untouched():
    s, t = random_edges(30, 0.2, seed=13)
    before = t.copy()
    N.swap_edges(s, t, 30, np.random.default_rng(14))
    assert np.array_equal(t, before)


# ---- distance model ----------------------------------------------------------------------------

def test_edge_share_by_distance_on_a_line():
    # nodes 0, 1, 2 on a line, 100 km apart; edges 0 -> 1 and 1 -> 2 (both 100 km) and 0 -> 2 (200 km)
    distance = line_distance(3)
    share = N.edge_share_by_distance(np.array([0, 1, 0]), np.array([1, 2, 2]), distance, class_km=100.0)
    # class 0 (under 100 km) holds no pair; class 1 holds 4 ordered pairs, 2 of them edges; class 2 holds 2, 1 an edge
    assert share.tolist() == [0.0, 0.5, 0.5]


def test_distance_network_keeps_the_out_degree():
    n = 40
    distance = line_distance(n)
    out_degree = np.random.default_rng(15).integers(0, 10, n)
    share = np.full(int(distance.max() // 250) + 1, 0.2)
    s, t = N.distance_network(out_degree, distance, share, np.random.default_rng(16))
    assert np.array_equal(np.bincount(s, minlength=n), out_degree)
    assert (s != t).all()
    assert no_double_edges(s, t, n)


def test_distance_network_only_links_where_the_share_allows():
    # only pairs closer than 250 km have a chance, so every target lies within two steps of 100 km
    n = 30
    distance = line_distance(n)
    share = np.zeros(int(distance.max() // 250) + 1)
    share[0] = 1.0
    s, t = N.distance_network(np.full(n, 3), distance, share, np.random.default_rng(17))
    assert (np.abs(s - t) <= 2).all()
    assert np.bincount(s, minlength=n)[0] == 2        # the first node has only two nodes that near


def test_distance_network_follows_the_share_of_each_class():
    # near pairs are nine times as likely as far ones
    n = 200
    distance = np.where(np.arange(n)[:, None] % 2 == np.arange(n)[None, :] % 2, 100.0, 300.0)
    np.fill_diagonal(distance, 0.0)
    share = np.array([0.9, 0.1])
    s, t = N.distance_network(np.full(n, 20), distance, share, np.random.default_rng(18))
    near = (distance[s, t] == 100.0).mean()
    assert near == pytest.approx(0.9, abs=0.03)


def test_distance_network_reproduces_the_share_of_a_network():
    n = 150
    distance = line_distance(n, step_km=50.0)
    rng = np.random.default_rng(19)
    linked = rng.random((n, n)) < np.exp(-distance / 1000.0) * 0.5
    np.fill_diagonal(linked, False)
    s, t = np.nonzero(linked)
    share = N.edge_share_by_distance(s, t, distance)
    s2, t2 = N.distance_network(np.bincount(s, minlength=n), distance, share, np.random.default_rng(20))
    assert np.median(distance[s2, t2]) == pytest.approx(np.median(distance[s, t]), rel=0.15)


# ---- z-score -----------------------------------------------------------------------------------

def test_z_score_counts_standard_deviations():
    assert N.z_score(5.0, [1.0, 2.0, 3.0]) == pytest.approx(3.0)
    assert np.isnan(N.z_score(5.0, [2.0, 2.0, 2.0]))
