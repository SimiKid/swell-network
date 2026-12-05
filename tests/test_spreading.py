"""
Tests of the spreading functions on small networks with known answers.
"""
import networkx as nx
import numpy as np
import pytest

from src import spreading as P


# ---- arrival along chains ----------------------------------------------------------------------

def test_fastest_arrival_adds_the_travel_times_along_a_chain():
    s, t = np.array([0, 1, 2]), np.array([1, 2, 3])
    arrival = P.fastest_arrival(s, t, [6.0, 12.0, 18.0], 4)
    assert arrival[0].tolist() == [0.0, 6.0, 18.0, 36.0]
    assert np.isinf(arrival[3, 0])


def test_chain_shortcut_finds_a_chain_that_beats_the_direct_edge():
    # 0 -> 2 directly takes 48 h, by way of node 1 it takes 12 + 12 h
    s, t = np.array([0, 0, 1]), np.array([2, 1, 2])
    lag = np.array([48.0, 12.0, 12.0])
    assert P.chain_shortcuts(s, t, lag, 3).tolist() == [24.0, 12.0, 12.0]


def test_chain_shortcut_is_the_edge_itself_when_no_chain_is_faster():
    s, t = np.array([0, 0, 1]), np.array([2, 1, 2])
    lag = np.array([20.0, 12.0, 12.0])
    assert P.chain_shortcuts(s, t, lag, 3).tolist() == [20.0, 12.0, 12.0]


# ---- epidemic threshold ------------------------------------------------------------------------

def test_threshold_of_a_ring_is_one():
    # every node has one incoming and one outgoing edge: an outbreak only survives if every edge passes it on
    s, t = np.arange(6), (np.arange(6) + 1) % 6
    assert P.epidemic_threshold(s, t, 6) == 1.0


def test_threshold_of_a_network_with_equal_degrees():
    # every node sends to the next three nodes: k_in = k_out = 3, threshold 3 / 9
    n = 12
    s = np.repeat(np.arange(n), 3)
    t = (s + np.tile([1, 2, 3], n)) % n
    assert P.epidemic_threshold(s, t, n) == pytest.approx(1 / 3)


# ---- outbreaks ---------------------------------------------------------------------------------

def test_outbreak_with_all_edges_open_reaches_everything_downstream():
    s, t = np.array([0, 1, 2]), np.array([1, 2, 3])
    sizes = P.outbreak_sizes(s, t, 4, 1.0, np.random.default_rng(1), runs=3)
    assert sizes.tolist() == [3.0, 2.0, 1.0, 0.0]


def test_outbreak_with_all_edges_closed_reaches_nothing():
    s, t = np.array([0, 1, 2]), np.array([1, 2, 3])
    assert P.outbreak_sizes(s, t, 4, 0.0, np.random.default_rng(1), runs=3).tolist() == [0, 0, 0, 0]


def test_outbreak_from_the_centre_of_a_star_follows_the_probability():
    # the centre sends to 50 nodes: with probability 0.3 per edge it reaches 15 in the mean
    s, t = np.zeros(50, int), np.arange(1, 51)
    sizes = P.outbreak_sizes(s, t, 51, 0.3, np.random.default_rng(2), runs=400)
    assert sizes[0] == pytest.approx(15.0, abs=1.0)
    assert sizes[1:].sum() == 0


def test_outbreak_is_the_same_for_the_same_seed():
    rng = np.random.default_rng(3)
    s, t = rng.integers(0, 30, 120), rng.integers(0, 30, 120)
    first = P.outbreak_sizes(s, t, 30, 0.2, np.random.default_rng(4), runs=10)
    second = P.outbreak_sizes(s, t, 30, 0.2, np.random.default_rng(4), runs=10)
    assert np.array_equal(first, second)


# ---- k-shell -----------------------------------------------------------------------------------

def test_k_shell_of_a_triangle_with_a_tail():
    # nodes 0, 1, 2 form a triangle (shell 2), node 3 hangs on node 2 (shell 1), node 4 has no edge (shell 0)
    s, t = np.array([0, 1, 2, 2]), np.array([1, 2, 0, 3])
    assert P.k_shell(s, t, 5).tolist() == [2, 2, 2, 1, 0]


def test_k_shell_counts_a_two_way_pair_once():
    s, t = np.array([0, 1]), np.array([1, 0])
    assert P.k_shell(s, t, 2).tolist() == [1, 1]


def test_k_shell_matches_networkx_on_a_random_network():
    rng = np.random.default_rng(5)
    s, t = rng.integers(0, 40, 200), rng.integers(0, 40, 200)
    keep = s != t
    s, t = s[keep], t[keep]
    graph = nx.Graph(list(zip(s.tolist(), t.tolist())))
    graph.add_nodes_from(range(40))
    expected = nx.core_number(graph)
    assert P.k_shell(s, t, 40).tolist() == [expected[k] for k in range(40)]


# ---- homophily ---------------------------------------------------------------------------------

def test_assortativity_is_one_when_no_edge_leaves_its_group():
    s, t = np.array([0, 1, 2, 3]), np.array([1, 0, 3, 2])
    r, same = P.assortativity(s, t, np.array([0, 0, 1, 1]))
    assert r == 1.0 and same == 1.0


def test_assortativity_is_negative_when_every_edge_crosses():
    s, t = np.array([0, 1, 2, 3]), np.array([2, 3, 0, 1])
    r, same = P.assortativity(s, t, np.array([0, 0, 1, 1]))
    assert r == -1.0 and same == 0.0


def test_assortativity_of_random_mixing_is_near_zero():
    rng = np.random.default_rng(6)
    s, t = rng.integers(0, 200, 20000), rng.integers(0, 200, 20000)
    r, _ = P.assortativity(s, t, rng.integers(0, 2, 200))
    assert abs(r) < 0.03


def test_assortativity_matches_networkx():
    rng = np.random.default_rng(7)
    s, t = rng.integers(0, 60, 600), rng.integers(0, 60, 600)
    key = np.unique(s[s != t] * 60 + t[s != t])
    s, t = key // 60, key % 60
    group = rng.integers(0, 3, 60)
    graph = nx.DiGraph(list(zip(s.tolist(), t.tolist())))
    nx.set_node_attributes(graph, {k: int(group[k]) for k in graph.nodes}, "group")
    assert P.assortativity(s, t, group)[0] == pytest.approx(nx.attribute_assortativity_coefficient(graph, "group"))
