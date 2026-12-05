"""
Tests of the centrality measures on small networks with known answers, and against networkx.
"""
import networkx as nx
import numpy as np
import pytest

from src import centrality as C


def random_network(n, p, seed):
    """Random directed network with weights between 0.05 and 1; returns sources, targets, weights."""
    rng = np.random.default_rng(seed)
    a = rng.random((n, n)) < p
    np.fill_diagonal(a, False)
    s, t = np.nonzero(a)
    return s, t, rng.uniform(0.05, 1.0, len(s))


def as_graph(s, t, w, n, name="weight"):
    graph = nx.DiGraph()
    graph.add_nodes_from(range(n))
    graph.add_weighted_edges_from(zip(s.tolist(), t.tolist(), w.tolist()), weight=name)
    return graph


# ---- PageRank ----------------------------------------------------------------------------------

def test_pagerank_adds_up_to_one():
    s, t, w = random_network(30, 0.2, seed=1)
    assert C.pagerank(s, t, w, 30).sum() == pytest.approx(1.0)


def test_pagerank_of_a_ring_is_equal_for_all_nodes():
    s, t = np.arange(5), (np.arange(5) + 1) % 5
    assert C.pagerank(s, t, np.ones(5), 5) == pytest.approx(np.full(5, 0.2))


def test_pagerank_ranks_the_node_that_all_point_to_first():
    # nodes 1 to 4 all send to node 0
    s, t = np.array([1, 2, 3, 4]), np.zeros(4, int)
    rank = C.pagerank(s, t, np.ones(4), 5)
    assert np.argmax(rank) == 0
    assert rank[1:] == pytest.approx(np.full(4, rank[1]))


def test_reversed_pagerank_ranks_the_node_that_sends_to_all_first():
    # node 0 sends to nodes 1 to 4: last in the network as it is, first when the edges are turned around
    s, t = np.zeros(4, int), np.array([1, 2, 3, 4])
    assert np.argmin(C.pagerank(s, t, np.ones(4), 5)) == 0
    assert np.argmax(C.pagerank(s, t, np.ones(4), 5, reverse=True)) == 0


def test_pagerank_follows_the_heavier_edge():
    # node 0 sends to node 1 with weight 9 and to node 2 with weight 1
    s, t = np.array([0, 0, 1, 2]), np.array([1, 2, 0, 0])
    rank = C.pagerank(s, t, np.array([9.0, 1.0, 1.0, 1.0]), 3)
    assert rank[1] > rank[2]


@pytest.mark.parametrize("seed", [2, 3, 4])
def test_pagerank_matches_networkx(seed):
    n = 40
    s, t, w = random_network(n, 0.1, seed)          # sparse enough to hold nodes without outgoing edges
    expected = nx.pagerank(as_graph(s, t, w, n), alpha=C.DAMPING, weight="weight", tol=1e-12, max_iter=1000)
    assert C.pagerank(s, t, w, n) == pytest.approx([expected[k] for k in range(n)], abs=1e-8)


def test_reversed_pagerank_matches_networkx_on_the_reversed_graph():
    n = 40
    s, t, w = random_network(n, 0.1, seed=5)
    graph = as_graph(s, t, w, n).reverse()
    expected = nx.pagerank(graph, alpha=C.DAMPING, weight="weight", tol=1e-12, max_iter=1000)
    assert C.pagerank(s, t, w, n, reverse=True) == pytest.approx([expected[k] for k in range(n)], abs=1e-8)


# ---- betweenness -------------------------------------------------------------------------------

def test_betweenness_of_a_chain():
    # 0 -> 1 -> 2 -> 3: node 1 lies on the paths 0-2 and 0-3, node 2 on 0-3 and 1-3
    s, t = np.array([0, 1, 2]), np.array([1, 2, 3])
    assert C.betweenness(s, t, np.ones(3), 4) == pytest.approx(np.array([0, 2, 2, 0]) / 6)


def test_betweenness_of_the_centre_of_a_star():
    # every path between two outer nodes passes the centre: 4 x 3 ordered pairs
    s = np.array([1, 2, 3, 4, 0, 0, 0, 0])
    t = np.array([0, 0, 0, 0, 1, 2, 3, 4])
    assert C.betweenness(s, t, np.ones(8), 5) == pytest.approx([1.0, 0, 0, 0, 0])


def test_betweenness_takes_the_cheaper_way_round():
    # 0 -> 3 directly costs 5, by way of 1 and 2 it costs 3, so the path passes nodes 1 and 2
    s, t = np.array([0, 0, 1, 2]), np.array([3, 1, 2, 3])
    cost = np.array([5.0, 1.0, 1.0, 1.0])
    result = C.betweenness(s, t, cost, 4) * 6
    assert result == pytest.approx([0, 2, 2, 0])


@pytest.mark.parametrize("seed", [6, 7, 8])
def test_betweenness_matches_networkx(seed):
    n = 45
    s, t, w = random_network(n, 0.12, seed)         # random real costs: no two paths of the same length
    expected = nx.betweenness_centrality(as_graph(s, t, w, n, name="cost"), weight="cost", normalized=True)
    assert C.betweenness(s, t, w, n, chunk=7) == pytest.approx([expected[k] for k in range(n)], abs=1e-12)


def test_betweenness_of_nodes_without_edges_is_zero():
    s, t = np.array([0, 1]), np.array([1, 2])
    assert C.betweenness(s, t, np.ones(2), 5).tolist() == [0, 1 / 12, 0, 0, 0]


# ---- top nodes ---------------------------------------------------------------------------------

def test_top_nodes_skips_missing_values():
    assert C.top_nodes([0.1, np.nan, 0.5, 0.3], 2).tolist() == [2, 3]
    assert C.top_nodes([np.nan, 0.5], 5).tolist() == [1]
