"""
Robustness: what is left of the network when cells are removed.

This is the first half of Milestone 9, pipeline step `12_robustness.py`.

Percolation asks how a network falls apart. Nodes are removed one after the
other, and after each removal the largest connected component is measured:
the largest group of nodes that are still joined to each other by edges, in
either direction. As long as it holds most of the nodes, the network is in
one piece. The share of removed nodes at which it collapses is the breakdown
point.

Two orders of removal are compared:
- random failure: the nodes are removed in a random order,
- attack: the nodes are removed in the order of a measure, the most
  important first. Here the measure is the out-strength, so the attack
  removes the strongest sources.
A network with a few dominant nodes survives random failure and breaks under
attack. A network of similar nodes shows little difference.

The full network is too dense for this: with hundreds of edges per node,
almost every node must be removed before it falls apart. The step therefore
works on a backbone, the network thinned to the `k` strongest outgoing edges
of every node (`backbone`). The result depends on k, and the step reports
several values.

For random failure the breakdown point can be predicted from the degrees
alone, if nothing else structures the network (Molloy-Reed criterion): a
large component exists as long as the mean of k^2 is more than twice the
mean of k over the remaining nodes. This gives the critical share of removed
nodes f_c = 1 - 1 / (kappa - 1) with kappa = <k^2> / <k>
(`molloy_reed_threshold`). The swell network lies on a map, where edges join
near nodes, so it is expected to break earlier than this prediction.

Read all of this as structure. Removing a node stands for a region that
sends and receives no swell events, which has no physical counterpart. The
question with a physical reading is the supply of a coast: how much of the
link measure of its direct edges is lost when sources are removed
(`supply_left`).
"""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

BACKBONE_K = 5              # strongest outgoing edges kept per node in the backbone
BREAKDOWN_SHARE = 0.05      # the network counts as broken when the largest component is below this share


def backbone(sources, targets, weights, n_nodes, k=BACKBONE_K):
    """
    Thin the network to the `k` strongest outgoing edges of every node.

    For every node the outgoing edges are ranked by their weight, and the k
    strongest are kept. Every node that has outgoing edges keeps some, so no
    node is cut off by the thinning, and the weak long-distance edges that
    make the network dense are dropped. Returns the positions of the kept
    edges in the edge arrays, sorted.
    """
    s, w = np.asarray(sources), np.asarray(weights, float)
    order = np.lexsort((-w, s))                         # by source, strongest first
    first = np.searchsorted(s[order], np.arange(n_nodes))
    rank = np.arange(len(s)) - first[s[order]]
    return np.sort(order[rank < k])


def largest_component(sources, targets, n_nodes, alive):
    """
    Size of the largest connected component among the nodes that are left.

    `alive` marks the nodes that are still there. Two nodes belong to the
    same component when a chain of edges joins them, whatever the direction
    of the edges (weak connection). Returns the number of nodes of the
    largest component, 0 when no node is left.
    """
    if not alive.any():
        return 0
    keep = alive[sources] & alive[targets]
    graph = sparse.csr_matrix((np.ones(int(keep.sum())), (sources[keep], targets[keep])), shape=(n_nodes, n_nodes))
    _, label = connected_components(graph, directed=True, connection="weak")
    return int(np.bincount(label[alive]).max())


def removal_curve(sources, targets, n_nodes, order, steps=100):
    """
    Largest component as the nodes are removed in a given order.

    `order` lists node ids, the first to be removed first. The curve is
    measured at `steps` + 1 points from no node removed to all nodes of
    `order` removed. Returns the removed share of the nodes and the size of
    the largest component as a share of all nodes.
    """
    sources, targets, order = np.asarray(sources), np.asarray(targets), np.asarray(order)
    counts = np.round(np.linspace(0, len(order), steps + 1)).astype(int)
    size = np.zeros(len(counts))
    alive = np.ones(n_nodes, bool)
    done = 0
    for i, count in enumerate(counts):
        alive[order[done:count]] = False
        done = count
        size[i] = largest_component(sources, targets, n_nodes, alive) / n_nodes
    return counts / n_nodes, size


def breakdown_point(removed, size, share=BREAKDOWN_SHARE):
    """
    Removed share of the nodes at which the largest component first falls below `share` of all nodes.

    Returns NaN when the largest component never falls that low on the curve.
    """
    below = np.flatnonzero(np.asarray(size) < share)
    return float(removed[below[0]]) if below.size else np.nan


def robustness_index(size):
    """
    Mean size of the largest component over the whole removal, between 0 and 0.5.

    One number for a removal curve: the mean of the share of the nodes in
    the largest component, over all points of the curve. A network that
    falls apart at once gives a value near 0. A network that only loses the
    removed nodes, and never breaks, gives 0.5.
    """
    return float(np.mean(size))


def molloy_reed_threshold(degree):
    """
    Predicted breakdown point under random failure, from the degrees alone.

    kappa = <k^2> / <k> measures how unequal the degrees are. A network
    whose edges are placed at random, given the degrees, keeps a large
    component as long as kappa > 2, and under random removal of a share f of
    its nodes it breaks at f_c = 1 - 1 / (kappa - 1). Returns f_c, or 0 when
    the network has no large component to begin with (kappa at or below 2).
    """
    k = np.asarray(degree, float)
    if k.sum() == 0:
        return 0.0
    kappa = (k ** 2).mean() / k.mean()
    return float(1 - 1 / (kappa - 1)) if kappa > 2 else 0.0


def undirected_degree(sources, targets, n_nodes):
    """
    Number of different neighbours of every node, with the direction of the edges ignored.

    A pair of nodes with edges in both directions counts once. This is the
    degree that the Molloy-Reed criterion uses.
    """
    s, t = np.asarray(sources, np.int64), np.asarray(targets, np.int64)
    pair = np.unique(np.minimum(s, t) * n_nodes + np.maximum(s, t))
    return np.bincount(np.concatenate([pair // n_nodes, pair % n_nodes]), minlength=n_nodes)


def supply_left(source_nodes, weights, order):
    """
    Share of the supply of a coast that is left as nodes are removed in a given order.

    `source_nodes` and `weights` are the sources of the coast and the link
    measure of their edges to it. `order` lists the node ids in the order of
    removal. Entry i of the result is the share of the summed weight that is
    left after the first i nodes are removed, so it starts at 1. Removing a
    node that is not a source changes nothing.
    """
    order = np.asarray(order)
    w = np.asarray(weights, float)
    position = np.full(int(max(order.max(), np.max(source_nodes))) + 1, len(order))
    position[order] = np.arange(len(order))
    lost = np.bincount(position[np.asarray(source_nodes)], weights=w, minlength=len(order) + 1)[:len(order)]
    return 1 - np.concatenate([[0.0], np.cumsum(lost)]) / w.sum()
