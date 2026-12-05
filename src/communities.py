"""
Communities: groups of nodes that exchange swell among themselves more than with the rest.

This is the second half of Milestone 7, pipeline step `10_communities.py`.

A community is a set of nodes with many edges inside and few to the outside.
In the swell network a community is a swell basin: a part of the ocean whose
nodes see the same swell trains.

How good a division into communities is, is measured by the modularity Q. It
compares the weight of the edges inside the communities with the weight that
would lie inside them if every node kept its strength but the edges were
placed at random:

    Q = (1 / W) x sum over edges i -> j inside a community of
        ( w_ij - resolution x out-strength_i x in-strength_j / W ),

with W the summed weight of all edges. The second term is summed over all
ordered pairs of nodes in the same community, also those without an edge. Q
is 0 when the communities hold no more weight than chance gives, and it
approaches 1 for communities that are almost cut off from each other. This
is the modularity for directed networks: it uses the out-strength of the
source and the in-strength of the target.

The division with the largest Q is searched with the Louvain method. It
starts with every node as its own community, moves single nodes to the
neighbouring community that raises Q most until no move helps, then merges
each community into one node and starts again. The method depends on the
order in which the nodes are visited, which is random, so it is run from
several fixed seeds and the divisions are compared.

`resolution` sets the size of the communities. Above 1 the chance term
weighs more and the communities get smaller, below 1 they get larger.

Two cautions for this network:
- Near nodes are linked far more often than far ones, so communities are
  compact regions on the map whatever the swell does. Whether the division
  is more than geography is tested against the distance model of
  `src/nullmodels.py`.
- The borders between communities are not walls. Swell crosses them, and
  `flow_between` counts how much.
"""
import networkx as nx
import numpy as np

SEEDS = tuple(range(10))        # seeds of the Louvain runs
RESOLUTION = 1.0


def relabel_by_size(labels):
    """
    Number the communities by size: 0 for the largest, 1 for the next.

    Equal sizes are ordered by their smallest node id, so the numbering does
    not depend on the order in which a method returns its communities. Nodes
    with the label -1 belong to no community and keep it.
    """
    labels = np.asarray(labels)
    out = np.full(labels.shape, -1)
    found = [k for k in np.unique(labels) if k >= 0]
    order = sorted(found, key=lambda k: (-(labels == k).sum(), np.flatnonzero(labels == k)[0]))
    for new, old in enumerate(order):
        out[labels == old] = new
    return out


def louvain(sources, targets, weights, n_nodes, resolution=RESOLUTION, seed=0):
    """
    Communities of a directed, weighted network by the Louvain method.

    Returns one label per node, numbered by size (see `relabel_by_size`).
    Uses `networkx.community.louvain_communities`, which maximises the
    modularity for directed networks when it is given a directed graph.
    """
    graph = nx.DiGraph()
    graph.add_nodes_from(range(n_nodes))
    graph.add_weighted_edges_from(zip(np.asarray(sources).tolist(), np.asarray(targets).tolist(),
                                      np.asarray(weights, float).tolist()))
    labels = np.full(n_nodes, -1)
    for k, members in enumerate(nx.community.louvain_communities(graph, weight="weight", resolution=resolution,
                                                                 seed=seed)):
        labels[list(members)] = k
    return relabel_by_size(labels)


def modularity(sources, targets, weights, labels, resolution=RESOLUTION):
    """
    Modularity Q of a division of a directed, weighted network (formula in the module text).

    The weight inside the communities is summed over the edges, and the
    chance term per community is the product of its summed out-strength and
    its summed in-strength, which equals the sum over all its pairs of nodes.
    """
    labels = np.asarray(labels)
    w = np.asarray(weights, float)
    total = w.sum()
    n_comm = int(labels.max()) + 1
    inside = w[labels[sources] == labels[targets]].sum()
    out_strength = np.bincount(labels[sources], weights=w, minlength=n_comm)
    in_strength = np.bincount(labels[targets], weights=w, minlength=n_comm)
    return float(inside / total - resolution * (out_strength * in_strength).sum() / total ** 2)


def adjusted_rand(first, second):
    """
    Agreement of two divisions of the same nodes, from 0 (as chance) to 1 (identical).

    The Rand index counts the pairs of nodes that both divisions treat alike:
    together in both or apart in both. Two random divisions already agree on
    many pairs, so the adjusted index subtracts the agreement expected by
    chance and rescales, which gives 1 for identical divisions and about 0
    for unrelated ones. The numbering of the communities plays no part.
    """
    first, second = np.asarray(first), np.asarray(second)
    _, a = np.unique(first, return_inverse=True)
    _, b = np.unique(second, return_inverse=True)
    table = np.zeros((a.max() + 1, b.max() + 1), np.int64)
    np.add.at(table, (a, b), 1)

    def pairs(x):
        return (x * (x - 1) / 2).sum()

    together = pairs(table.astype(float))
    in_first, in_second = pairs(table.sum(1).astype(float)), pairs(table.sum(0).astype(float))
    all_pairs = len(first) * (len(first) - 1) / 2
    expected = in_first * in_second / all_pairs
    largest = (in_first + in_second) / 2
    return 1.0 if largest == expected else float((together - expected) / (largest - expected))


def flow_between(sources, targets, weights, labels):
    """
    Summed weight of the edges from every community to every community.

    Entry [a, b] is the weight of the edges that start in community a and end
    in community b. The diagonal holds the weight inside the communities. A
    row shows where the swell of a basin goes, a column where the swell of a
    basin comes from.
    """
    labels = np.asarray(labels)
    n_comm = int(labels.max()) + 1
    flow = np.zeros((n_comm, n_comm))
    np.add.at(flow, (labels[sources], labels[targets]), np.asarray(weights, float))
    return flow
