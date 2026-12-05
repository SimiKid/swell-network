"""
Tests of the robustness functions on small networks whose answer can be counted by hand.
"""
import numpy as np
import pytest

from src import robustness as R


def chain(n):
    """Chain 0 -> 1 -> ... -> n - 1."""
    return np.arange(n - 1), np.arange(1, n)


def star(n):
    """Node 0 sends to all other nodes."""
    return np.zeros(n - 1, int), np.arange(1, n)


# ---- backbone ----------------------------------------------------------------------------------

def test_backbone_keeps_the_strongest_outgoing_edges_of_every_node():
    s = np.array([0, 0, 0, 1, 1, 2])
    t = np.array([1, 2, 3, 0, 2, 0])
    w = np.array([0.1, 0.9, 0.5, 0.3, 0.2, 0.7])
    assert R.backbone(s, t, w, 4, k=2).tolist() == [1, 2, 3, 4, 5]     # node 0 loses its weakest edge
    assert R.backbone(s, t, w, 4, k=1).tolist() == [1, 3, 5]


def test_backbone_with_a_large_k_keeps_everything():
    s, t = chain(5)
    assert R.backbone(s, t, np.ones(4), 5, k=10).tolist() == [0, 1, 2, 3]


# ---- largest component -------------------------------------------------------------------------

def test_largest_component_ignores_the_direction_of_the_edges():
    s, t = chain(5)
    assert R.largest_component(s, t, 5, np.ones(5, bool)) == 5


def test_largest_component_after_cutting_a_chain():
    s, t = chain(5)
    alive = np.array([True, True, False, True, True])
    assert R.largest_component(s, t, 5, alive) == 2


def test_largest_component_of_single_nodes_is_one():
    s, t = star(5)
    alive = np.array([False, True, True, True, True])       # without the centre nothing is joined
    assert R.largest_component(s, t, 5, alive) == 1
    assert R.largest_component(s, t, 5, np.zeros(5, bool)) == 0


# ---- removal curve -----------------------------------------------------------------------------

def test_removal_curve_of_a_star_under_attack_on_the_centre():
    s, t = star(10)
    removed, size = R.removal_curve(s, t, 10, np.arange(10), steps=10)
    assert removed.tolist() == pytest.approx(np.arange(11) / 10)
    assert size[0] == 1.0
    assert size[1] == 0.1                               # the centre is gone: nine single nodes
    assert size[-1] == 0.0


def test_removal_curve_of_a_star_when_the_centre_goes_last():
    s, t = star(10)
    _, size = R.removal_curve(s, t, 10, np.arange(10)[::-1], steps=10)
    assert size.tolist() == pytest.approx([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0])


def test_breakdown_point_is_the_first_point_below_the_share():
    removed = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    assert R.breakdown_point(removed, [1.0, 0.6, 0.04, 0.02, 0.0]) == 0.5
    assert np.isnan(R.breakdown_point(removed, [1.0, 0.9, 0.8, 0.7, 0.6]))


def test_robustness_index_of_a_network_that_only_loses_the_removed_nodes():
    size = np.linspace(1, 0, 101)
    assert R.robustness_index(size) == pytest.approx(0.5)


# ---- Molloy-Reed -------------------------------------------------------------------------------

def test_molloy_reed_for_equal_degrees():
    # every node has degree 4: kappa = 4, f_c = 1 - 1 / 3
    assert R.molloy_reed_threshold(np.full(100, 4)) == pytest.approx(2 / 3)


def test_molloy_reed_without_a_large_component():
    # a ring has degree 2 everywhere: kappa = 2, at the edge of having no large component
    assert R.molloy_reed_threshold(np.full(50, 2)) == 0.0
    assert R.molloy_reed_threshold(np.zeros(5)) == 0.0


def test_molloy_reed_grows_with_unequal_degrees():
    equal = R.molloy_reed_threshold(np.full(100, 4))
    unequal = R.molloy_reed_threshold(np.array([40] * 5 + [2] * 100))
    assert unequal > equal


def test_molloy_reed_predicts_a_random_network():
    # random network with mean degree 4; the measured breakdown lies near the prediction
    rng = np.random.default_rng(1)
    n = 4000
    s, t = rng.integers(0, n, 2 * n), rng.integers(0, n, 2 * n)
    keep = s != t
    s, t = s[keep], t[keep]
    predicted = R.molloy_reed_threshold(R.undirected_degree(s, t, n))
    removed, size = R.removal_curve(s, t, n, rng.permutation(n), steps=200)
    # at the predicted point the largest component is small, well before it the network holds together
    assert size[np.searchsorted(removed, predicted)] < 0.05
    assert size[np.searchsorted(removed, predicted - 0.3)] > 0.25


# ---- undirected degree -------------------------------------------------------------------------

def test_undirected_degree_counts_a_two_way_pair_once():
    s, t = np.array([0, 1, 0]), np.array([1, 0, 2])
    assert R.undirected_degree(s, t, 4).tolist() == [2, 1, 1, 0]


# ---- supply of a coast -------------------------------------------------------------------------

def test_supply_left_falls_when_a_source_is_removed():
    sources, weights = np.array([3, 5]), np.array([0.6, 0.2])
    left = R.supply_left(sources, weights, order=np.array([5, 1, 3, 0]))
    assert left == pytest.approx([1.0, 0.75, 0.75, 0.0, 0.0])


def test_supply_left_keeps_sources_that_are_never_removed():
    left = R.supply_left(np.array([2, 7]), np.array([1.0, 1.0]), order=np.array([2, 0]))
    assert left == pytest.approx([1.0, 0.5, 0.5])
