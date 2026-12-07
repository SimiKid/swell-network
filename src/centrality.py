"""
Centrality: which nodes are the main sources, the main sinks and the main corridors of the network.

This is the second half of Milestone 6, pipeline step `08_centrality.py`. A
centrality measure gives every node one number that says how important it is
in the network. What "important" means depends on the measure, so the step
uses three:

1. Strength. The sum of the link measure q over the outgoing edges of a node
   (out-strength) or over its incoming edges (in-strength). It looks one step
   far: a source is a node that sends swell to many nodes, a sink a node that
   receives it from many. It is computed in `src/measures.py`.

2. PageRank. A node is important when important nodes point to it. Picture a
   walker who follows the edges at random, choosing each edge with a
   probability in proportion to its weight. The PageRank of a node is the
   share of the time that the walker spends there. In the swell network the
   edges point from source to target, so the walker drifts downstream and
   PageRank ranks the sinks. On the reversed network, where every edge is
   turned around, the walker drifts upstream and PageRank ranks the sources.
   Unlike the strength, PageRank also counts what lies beyond the direct
   neighbours.

3. Betweenness. The share of the shortest paths between all pairs of nodes
   that run through a node. It marks the nodes that hold the network
   together, the corridors. The length of a path is the sum of the costs
   -ln q of its edges, so the shortest path is the chain of the strongest
   links.

A caution for betweenness and, in part, for PageRank: both follow chains of
edges, and swell does not travel in chains. A swell train that passes a node
is not sent out again from there. A chain i -> j -> k therefore does not
mean that swell from i reaches k by way of j. These two measures describe
the structure of the network, not the path of the swell. Strength rests on
direct edges only and has a direct physical reading.

All functions take the edges as arrays of source and target node ids and the
number of nodes. Node k is entry k of every result.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

DAMPING = 0.85              # PageRank: share of the steps on which the walker follows an edge
PAGERANK_TOL = 1e-10        # PageRank stops when the values change by less than this in total
PAGERANK_MAX_ITER = 500


def pagerank(sources, targets, weights, n_nodes, reverse=False, damping=DAMPING, tol=PAGERANK_TOL,
             max_iter=PAGERANK_MAX_ITER):
    """
    PageRank of every node of a directed, weighted network.

    The walker stands on a node. With probability `damping` it follows one of
    the outgoing edges, each with a probability in proportion to its weight.
    Otherwise, and always when the node has no outgoing edge, it jumps to a
    node chosen at random among all nodes. The jumps keep the walker from
    getting stuck in a part of the network that has no way out. The PageRank
    is the share of the time on each node in the long run. It is found by
    repeating the step for all nodes at once until the shares stop changing
    (power iteration).

    With `reverse` every edge is turned around first, which ranks the nodes
    by what they send out and not by what they receive.

    Returns one value per node. The values add up to 1, so a network of n
    equal nodes gives 1 / n for each. This is the method of
    `networkx.pagerank`, written with a sparse matrix.
    """
    s, t = (targets, sources) if reverse else (sources, targets)
    w = np.asarray(weights, float)
    out = np.bincount(s, weights=w, minlength=n_nodes)
    with np.errstate(divide="ignore"):
        share = w / out[s]                               # probability of each edge at its start node
    step = sparse.csr_matrix((share, (t, s)), shape=(n_nodes, n_nodes))
    stuck = out == 0
    rank = np.full(n_nodes, 1 / n_nodes)
    for _ in range(max_iter):
        new = damping * (step @ rank + rank[stuck].sum() / n_nodes) + (1 - damping) / n_nodes
        change = np.abs(new - rank).sum()
        rank = new
        if change < tol:
            return rank
    raise RuntimeError(f"PageRank did not settle within {max_iter} steps.")


def betweenness(sources, targets, costs, n_nodes, chunk=512):
    """
    Betweenness of every node: the share of the shortest paths between other nodes that pass through it.

    For every start node the shortest paths to all other nodes are found with
    Dijkstra's algorithm, with `costs` as the lengths of the edges. Together
    they form a tree that is rooted at the start node. A node lies on the
    path to every node below it in this tree, so the number of nodes below it
    is the number of shortest paths from this start node that pass through
    it. The nodes are visited from the farthest to the nearest, and each
    hands its count plus one up to the node before it on its path (the
    accumulation step of Brandes' algorithm). Summing over all start nodes
    gives the betweenness.

    The result is divided by (n - 1)(n - 2), the number of ordered pairs of
    other nodes, so it is a share between 0 and 1. All start nodes are used,
    so the result is exact and needs no random sample.

    Where two paths between a pair have exactly the same length, one of them
    is used and the other is not counted. With costs from the link measure
    such ties are rare, and `networkx.betweenness_centrality`, which splits
    the count between tied paths, gives the same result on networks without
    ties.
    """
    graph = sparse.csr_matrix((np.asarray(costs, float), (sources, targets)), shape=(n_nodes, n_nodes))
    through = np.zeros(n_nodes)
    for start in range(0, n_nodes, chunk):
        roots = np.arange(start, min(start + chunk, n_nodes))
        dist, before = dijkstra(graph, directed=True, indices=roots, return_predecessors=True)
        for k, root in enumerate(roots):
            reached = np.flatnonzero(np.isfinite(dist[k]))
            order = reached[np.argsort(-dist[k, reached], kind="stable")].tolist()     # farthest first
            parent = before[k].tolist()
            below = [0.0] * n_nodes
            for node in order:
                if node != root:
                    below[parent[node]] += below[node] + 1
            below[root] = 0.0
            through += below
    if n_nodes > 2:
        through /= (n_nodes - 1) * (n_nodes - 2)
    return through


def top_nodes(values, count):
    """Ids of the `count` nodes with the largest values, largest first. Missing values are never chosen."""
    v = np.asarray(values, float)
    order = np.argsort(-np.where(np.isfinite(v), v, -np.inf), kind="stable")
    return order[:min(count, int(np.isfinite(v).sum()))]
