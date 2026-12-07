"""
Tests of the community functions on networks with planted groups.
"""
import networkx as nx
import numpy as np
import pytest

from src import communities as K


def two_groups(n_each=12, p_in=0.8, p_out=0.02, seed=1):
    """Two groups of nodes with many edges inside and few between; returns sources, targets, weights, groups."""
    rng = np.random.default_rng(seed)
    n = 2 * n_each
    group = np.repeat([0, 1], n_each)
    p = np.where(group[:, None] == group[None, :], p_in, p_out)
    a = rng.random((n, n)) < p
    np.fill_diagonal(a, False)
    s, t = np.nonzero(a)
    return s, t, rng.uniform(0.1, 1.0, len(s)), group


# ---- relabel -----------------------------------------------------------------------------------

def test_relabel_numbers_the_largest_community_first():
    assert K.relabel_by_size([5, 5, 9, 9, 9, 2]).tolist() == [1, 1, 0, 0, 0, 2]


def test_relabel_orders_equal_sizes_by_the_first_node():
    assert K.relabel_by_size([7, 3, 7, 3]).tolist() == [0, 1, 0, 1]


def test_relabel_keeps_nodes_without_a_community():
    assert K.relabel_by_size([-1, 4, 4, -1]).tolist() == [-1, 0, 0, -1]


# ---- Louvain -----------------------------------------------------------------------------------

def test_louvain_finds_two_planted_groups():
    s, t, w, group = two_groups()
    labels = K.louvain(s, t, w, len(group), seed=0)
    assert K.adjusted_rand(labels, group) == 1.0


def test_louvain_gives_the_same_division_for_the_same_seed():
    s, t, w, group = two_groups(seed=2)
    assert np.array_equal(K.louvain(s, t, w, len(group), seed=3), K.louvain(s, t, w, len(group), seed=3))


def test_louvain_gives_a_node_without_edges_its_own_community():
    s, t, w, group = two_groups()
    labels = K.louvain(s, t, w, len(group) + 1, seed=0)
    assert (labels >= 0).all()
    assert (labels == labels[-1]).sum() == 1


# ---- modularity --------------------------------------------------------------------------------

def test_modularity_matches_networkx():
    s, t, w, group = two_groups(seed=4)
    graph = nx.DiGraph()
    graph.add_weighted_edges_from(zip(s.tolist(), t.tolist(), w.tolist()))
    parts = [set(np.flatnonzero(group == k).tolist()) for k in (0, 1)]
    assert K.modularity(s, t, w, group) == pytest.approx(nx.community.modularity(graph, parts, weight="weight"))
    assert K.modularity(s, t, w, group, resolution=1.7) == pytest.approx(
        nx.community.modularity(graph, parts, weight="weight", resolution=1.7))


def test_modularity_of_one_community_is_zero():
    s, t, w, group = two_groups(seed=5)
    assert K.modularity(s, t, w, np.zeros(len(group), int)) == pytest.approx(0.0)


def test_modularity_of_two_separate_rings_is_one_half():
    # two rings of four nodes without an edge between them: all weight inside, chance term 2 x (1/2)^2
    s = np.array([0, 1, 2, 3, 4, 5, 6, 7])
    t = np.array([1, 2, 3, 0, 5, 6, 7, 4])
    assert K.modularity(s, t, np.ones(8), np.repeat([0, 1], 4)) == pytest.approx(0.5)


def test_planted_groups_have_a_higher_modularity_than_a_random_division():
    s, t, w, group = two_groups(seed=6)
    shuffled = np.random.default_rng(7).permutation(group)
    assert K.modularity(s, t, w, group) > K.modularity(s, t, w, shuffled) + 0.3


# ---- adjusted Rand index -----------------------------------------------------------------------

def test_adjusted_rand_ignores_the_numbering():
    assert K.adjusted_rand([0, 0, 1, 1, 2], [5, 5, 3, 3, 9]) == 1.0


def test_adjusted_rand_of_unrelated_divisions_is_near_zero():
    rng = np.random.default_rng(8)
    a, b = rng.integers(0, 4, 3000), rng.integers(0, 4, 3000)
    assert abs(K.adjusted_rand(a, b)) < 0.01


def test_adjusted_rand_of_a_known_case():
    # 6 nodes in two divisions. Counted by hand: 2 pairs together in both,
    # 6 pairs together in the first, 3 in the second, 15 pairs in all.
    first, second = [0, 0, 0, 1, 1, 1], [0, 0, 1, 1, 2, 2]
    together, in_first, in_second, all_pairs = 2, 6, 3, 15
    expected = in_first * in_second / all_pairs
    assert K.adjusted_rand(first, second) == pytest.approx(
        (together - expected) / ((in_first + in_second) / 2 - expected))


# ---- flow between communities ------------------------------------------------------------------

def test_flow_between_sums_the_weights_by_community():
    s, t = np.array([0, 0, 1, 2]), np.array([1, 2, 2, 0])
    flow = K.flow_between(s, t, [1.0, 2.0, 4.0, 8.0], np.array([0, 0, 1]))
    assert flow.tolist() == [[1.0, 6.0], [8.0, 0.0]]
