"""
Tests of the null models: each must keep what it promises to keep and randomise the rest.
"""
import numpy as np
import pytest

from src import measures as M
from src import nullmodels as N
from src.sources import SECTORS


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


# ---- richer models: distance, direction and latitude band --------------------------------------

def test_direction_labels_name_the_sector_of_the_target():
    # node 0 at the equator, node 1 due north, node 2 due east, node 3 due south
    lat, lon = np.array([0.0, 10.0, 0.0, -10.0]), np.array([200.0, 200.0, 210.0, 200.0])
    labels = N.direction_labels(lat, lon)
    assert [SECTORS[k] for k in labels[0, 1:]] == ["N", "E", "S"]
    assert SECTORS[labels[1, 0]] == "S"                 # seen from the other end the direction turns round


def test_split_classes_keeps_apart_what_differs_in_either_property():
    classes = np.array([[-1, 0, 1], [0, -1, 1], [1, 1, -1]])
    labels = np.array([[0, 1, 1], [0, 0, 1], [0, 1, 0]])
    split = N.split_classes(classes, labels, 2)
    assert (np.diag(split) == -1).all()
    assert split[0, 1] != split[1, 0]                   # same distance, another direction
    assert split[0, 1] != split[0, 2]                   # same direction, another distance
    assert split[0, 2] == split[1, 2] == split[2, 1]


def test_split_classes_takes_a_label_per_source():
    split = N.split_classes(np.array([[-1, 0], [0, -1]]), np.array([[0], [1]]), 2)
    assert split.tolist() == [[-1, 0], [1, -1]]


def test_class_network_keeps_the_out_degree_and_the_direction():
    # a line of nodes on the equator whose edges all run east
    n = 60
    lat, lon = np.zeros(n), 150.0 + np.arange(n) * 2.0
    a = np.arange(n)
    distance = np.abs(lon[:, None] - lon[None, :]) * 111.0
    s, t = np.nonzero((a[None, :] > a[:, None]) & (a[None, :] <= a[:, None] + 5))
    by_distance = N.distance_classes(distance)
    by_direction = N.split_classes(by_distance, N.direction_labels(lat, lon), len(SECTORS))
    out_degree = np.bincount(s, minlength=n)
    results = {}
    for name, classes in (("distance", by_distance), ("direction", by_direction)):
        share = N.edge_share_by_class(s, t, classes)
        s2, t2 = N.class_network(out_degree, classes, share, np.random.default_rng(21))
        assert np.array_equal(np.bincount(s2, minlength=n), out_degree)
        assert no_double_edges(s2, t2, n) and (s2 != t2).all()
        results[name] = (t2 > s2).mean()
    assert results["direction"] == 1.0                  # every edge still runs east
    assert results["distance"] < 0.8                    # without the direction about half of them do


def test_distance_network_is_the_class_network_of_the_distance_classes():
    n = 50
    distance = line_distance(n)
    share = np.linspace(0.5, 0.1, int(distance.max() // 250) + 1)
    one = N.distance_network(np.full(n, 5), distance, share, np.random.default_rng(22))
    two = N.class_network(np.full(n, 5), N.distance_classes(distance), share, np.random.default_rng(22))
    assert np.array_equal(one[0], two[0]) and np.array_equal(one[1], two[1])


def test_edges_found_counts_the_real_edges_in_the_same_direction():
    real = np.array([0, 1, 2, 3]), np.array([1, 2, 3, 0])
    other = np.array([0, 2, 3, 0]), np.array([1, 1, 0, 2])      # 0 -> 1 and 3 -> 0 are real, 2 -> 1 is turned round
    assert N.edges_found(*other, *real, 4) == 0.5
    assert N.edges_found(*real, *real, 4) == 1.0


def test_network_numbers_on_a_hand_made_network():
    # two edges from 40 N to the equator, one of them to the east, and one edge along the equator to the west
    lat, lon = np.array([40.0, 0.0, 0.0]), np.array([200.0, 210.0, 190.0])
    distance = np.array([[0.0, 1.0, 2.0], [1.0, 0.0, 3.0], [2.0, 3.0, 0.0]])
    got = N.network_numbers(np.array([0, 0, 1]), np.array([1, 2, 2]), 3, lat, lon, distance)
    assert got["equatorward"] == 1.0                    # the edge along the equator points neither way
    assert got["eastward"] == pytest.approx(1 / 3)
    assert got["median_km"] == 2.0
    assert got["reciprocity"] == 0.0
