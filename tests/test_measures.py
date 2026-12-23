"""
Tests of the statistical measures on small networks with known answers.

Each network is small enough to check by hand. Where networkx has the same
measure, a random network is compared with it as well.
"""
import networkx as nx
import numpy as np
import pytest

from src import measures as M
from src.geo import EARTH_RADIUS_KM


def edge_arrays(pairs):
    pairs = np.asarray(pairs)
    return pairs[:, 0], pairs[:, 1]


def random_edges(n, p, seed):
    rng = np.random.default_rng(seed)
    a = rng.random((n, n)) < p
    np.fill_diagonal(a, False)
    return np.nonzero(a)


# ---- cell area ---------------------------------------------------------------------------------

def test_cell_area_at_the_equator():
    # 2 degrees are 222.4 km at the equator, so a cell is close to 222.4 x 222.4 km
    assert M.cell_area_km2(0.0) == pytest.approx(222.39 ** 2, rel=1e-3)


def test_cell_area_halves_at_60_degrees():
    assert M.cell_area_km2(60.0) / M.cell_area_km2(0.0) == pytest.approx(0.5, abs=1e-3)


def test_cell_area_is_the_same_north_and_south():
    assert M.cell_area_km2(-34.0) == pytest.approx(M.cell_area_km2(34.0))


def test_cell_areas_of_all_latitudes_cover_the_sphere():
    lat = np.arange(-89.0, 90.0, 2.0)
    total = M.cell_area_km2(lat).sum() * 180          # 180 cells of 2 degrees around the globe
    assert total == pytest.approx(4 * np.pi * EARTH_RADIUS_KM ** 2, rel=1e-9)


# ---- degree, strength, area --------------------------------------------------------------------

def test_degrees_of_a_star_that_sends_out():
    s, t = edge_arrays([(0, 1), (0, 2), (0, 3)])
    out_deg, in_deg = M.degrees(s, t, 5)
    assert out_deg.tolist() == [3, 0, 0, 0, 0]
    assert in_deg.tolist() == [0, 1, 1, 1, 0]          # node 4 has no edge and still gets an entry


def test_strength_adds_the_weights():
    s, t = edge_arrays([(0, 1), (0, 2), (2, 1)])
    out_s, in_s = M.strengths(s, t, [0.5, 0.25, 0.1], 3)
    assert out_s == pytest.approx([0.75, 0.0, 0.1])
    assert in_s == pytest.approx([0.0, 0.6, 0.25])


def test_area_degree_counts_the_neighbours_by_their_area():
    s, t = edge_arrays([(0, 1), (0, 2), (2, 1)])
    area = np.array([10.0, 20.0, 5.0])
    out_a, in_a = M.area_degrees(s, t, area, 3)
    assert out_a.tolist() == [25.0, 0.0, 20.0]          # node 0 sends to nodes 1 and 2
    assert in_a.tolist() == [0.0, 15.0, 10.0]           # node 1 receives from nodes 0 and 2


def test_area_degree_with_equal_areas_is_the_degree():
    s, t = random_edges(30, 0.2, seed=1)
    out_deg, in_deg = M.degrees(s, t, 30)
    out_a, in_a = M.area_degrees(s, t, np.ones(30), 30)
    assert np.array_equal(out_a, out_deg) and np.array_equal(in_a, in_deg)


def test_mean_edge_length_per_node():
    s, t = edge_arrays([(0, 1), (0, 2), (2, 1)])
    out_len, in_len = M.mean_edge_length(s, t, [100.0, 300.0, 50.0], 3)
    assert out_len[0] == 200.0 and out_len[2] == 50.0 and np.isnan(out_len[1])
    assert in_len[1] == 75.0 and in_len[2] == 300.0 and np.isnan(in_len[0])


# ---- reciprocity and density -------------------------------------------------------------------

def test_reciprocity_counts_edges_with_a_reverse_edge():
    s, t = edge_arrays([(0, 1), (1, 0), (1, 2), (2, 3)])
    assert M.has_reverse(s, t, 4).tolist() == [True, True, False, False]
    assert M.reciprocity(s, t, 4) == 0.5


def test_reciprocity_of_a_one_way_chain_is_zero():
    s, t = edge_arrays([(0, 1), (1, 2), (2, 3)])
    assert M.reciprocity(s, t, 4) == 0.0


def test_reciprocity_matches_networkx():
    s, t = random_edges(40, 0.15, seed=2)
    graph = nx.DiGraph(list(zip(s.tolist(), t.tolist())))
    assert M.reciprocity(s, t, 40) == pytest.approx(nx.reciprocity(graph))


def test_reciprocity_without_edges_is_missing():
    assert np.isnan(M.reciprocity(np.zeros(0, int), np.zeros(0, int), 3))


def test_density_of_a_complete_network_is_one():
    assert M.density(12, 4) == 1.0
    assert M.density(3, 4) == 0.25


# ---- clustering --------------------------------------------------------------------------------

def test_clustering_of_a_triangle_in_one_direction():
    # 0 -> 1 -> 2 -> 0: each node has two neighbours, and they are linked by one of two possible edges
    s, t = edge_arrays([(0, 1), (1, 2), (2, 0)])
    assert M.clustering(s, t, 3) == pytest.approx([0.5, 0.5, 0.5])


def test_clustering_of_a_triangle_in_both_directions_is_one():
    s, t = edge_arrays([(0, 1), (1, 0), (1, 2), (2, 1), (0, 2), (2, 0)])
    assert M.clustering(s, t, 3) == pytest.approx([1.0, 1.0, 1.0])


def test_clustering_of_a_star_is_zero():
    s, t = edge_arrays([(0, 1), (0, 2), (0, 3)])
    assert M.clustering(s, t, 4).tolist() == [0.0, 0.0, 0.0, 0.0]


@pytest.mark.parametrize("seed", [3, 4, 5])
def test_clustering_matches_networkx(seed):
    n = 35
    s, t = random_edges(n, 0.2, seed)
    graph = nx.DiGraph()
    graph.add_nodes_from(range(n))
    graph.add_edges_from(zip(s.tolist(), t.tolist()))
    expected = nx.clustering(graph)
    assert M.clustering(s, t, n) == pytest.approx([expected[k] for k in range(n)], abs=1e-6)


def test_clustering_of_a_random_network_is_near_its_density():
    n = 300
    s, t = random_edges(n, 0.1, seed=6)
    assert M.clustering(s, t, n).mean() == pytest.approx(M.density(len(s), n), rel=0.05)


# ---- path length -------------------------------------------------------------------------------

def test_path_steps_along_a_chain():
    s, t = edge_arrays([(0, 1), (1, 2), (2, 3)])
    steps = M.path_steps(s, t, 4)
    assert steps[0].tolist() == [0, 1, 2, 3]
    assert np.isinf(steps[3, 0])                    # the chain runs one way only


def test_path_steps_take_the_shortcut():
    s, t = edge_arrays([(0, 1), (1, 2), (2, 3), (0, 3)])
    assert M.path_steps(s, t, 4)[0, 3] == 1


def test_path_steps_match_networkx():
    n = 30
    s, t = random_edges(n, 0.1, seed=8)
    graph = nx.DiGraph()
    graph.add_nodes_from(range(n))
    graph.add_edges_from(zip(s.tolist(), t.tolist()))
    steps = M.path_steps(s, t, n)
    for i, lengths in nx.all_pairs_shortest_path_length(graph):
        for j in range(n):
            assert steps[i, j] == lengths.get(j, np.inf)


# ---- relative weights --------------------------------------------------------------------------

def test_relative_weight_divides_by_the_mean_of_the_distance_class():
    distance = np.array([100.0, 200.0, 700.0, 800.0, 900.0])
    weight = np.array([0.4, 0.2, 0.1, 0.1, 0.4])
    relative, (lower, count, mean) = M.relative_weights(distance, weight, bin_km=500.0)
    assert lower.tolist() == [0.0, 500.0]
    assert count.tolist() == [2, 3]
    assert mean == pytest.approx([0.3, 0.2])
    assert relative == pytest.approx([4 / 3, 2 / 3, 0.5, 0.5, 2.0])


def test_relative_weights_have_mean_one_in_every_class():
    rng = np.random.default_rng(7)
    distance = rng.uniform(0, 5000, 2000)
    weight = rng.uniform(0.05, 0.5, 2000) / (1 + distance / 1000)      # weights that fall with distance
    relative, _ = M.relative_weights(distance, weight)
    cls = (distance // M.DISTANCE_BIN_KM).astype(int)
    for k in np.unique(cls):
        assert relative[cls == k].mean() == pytest.approx(1.0)


# ---- weighted averages -------------------------------------------------------------------------

def test_weighted_mean_ignores_missing_values():
    assert M.weighted_mean([1.0, 3.0, np.nan], [1.0, 3.0, 100.0]) == 2.5


def test_weighted_quantile_with_equal_weights_is_the_median():
    assert M.weighted_quantile([5.0, 1.0, 3.0], [1.0, 1.0, 1.0], 0.5) == 3.0


def test_weighted_quantile_follows_the_weights():
    # the value 10 carries 80% of the weight, so it is the median
    assert M.weighted_quantile([1.0, 2.0, 10.0], [1.0, 1.0, 8.0], 0.5) == 10.0
    assert M.weighted_quantile([1.0, 2.0, 10.0], [8.0, 1.0, 1.0], 0.5) == 1.0


# ---- survival function -------------------------------------------------------------------------

def test_survival_gives_the_share_at_or_above_each_value():
    x, share = M.survival([1, 1, 2, 5])
    assert x.tolist() == [1, 2, 5]
    assert share == pytest.approx([1.0, 0.5, 0.25])


def test_mean_direction_across_north_and_of_opposite_edges():
    east, north = M.mean_direction([350, 10, 90, 270], [1, 1, 2, 2], [0, 0, 1, 1], 3)
    assert abs(east[0]) < 1e-9 and north[0] == pytest.approx(np.cos(np.radians(10)))
    assert np.hypot(east[1], north[1]) < 1e-9 and np.isnan(east[2])
