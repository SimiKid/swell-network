"""
Spreading on the network: chains of edges, best spreaders and homophily.

This is the second half of Milestone 9, pipeline step `13_spreading.py`. It
applies three ideas of the course on epidemics and social networks. All
three follow chains of edges, and swell does not: a swell train that passes
a node is not sent out again from there. The results describe the network
as a structure and are labelled so.

1. Arrival times along chains (`fastest_arrival`, `chain_shortcuts`). In an
   SI process that starts at one node and moves along every edge in its
   travel time, a node is reached at the time of the fastest chain of edges
   from the start. If the edges were legs of real swell paths, no chain
   could be faster than the direct edge, because the direct edge follows
   the great circle. Counting the edges that a chain beats measures how far
   the travel times of the network add up.

2. Best spreaders (`outbreak_sizes`, `k_shell`). In an SIR process every
   infected node passes the infection along each of its outgoing edges with
   the same probability and then recovers. The spreading ability of a node
   is the mean size of the outbreak that it starts. The question from the
   course is which property of a node predicts it: its degree, or its
   k-shell, the layer of the network in which it lies. The k-shell is found
   by peeling: remove all nodes with one neighbour until none is left (shell
   1), then all with two or fewer (shell 2), and so on. Nodes in a high
   shell sit in the dense core.

3. Homophily (`assortativity`). The share of the edges that join two nodes
   of the same group, here the same hemisphere, compared with the share
   that chance gives. The coefficient is 0 for random mixing and 1 when no
   edge leaves its group.
"""
import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra, shortest_path


def fastest_arrival(sources, targets, lag, n_nodes):
    """
    Time of the fastest chain of edges between every ordered pair of nodes.

    The time of a chain is the sum of the travel times of its edges. Entry
    [i, j] is the smallest such sum from node i to node j, found with
    Dijkstra's algorithm, and infinity when no chain leads there. This is
    the time at which an SI process that starts at node i reaches node j.
    """
    graph = sparse.csr_matrix((np.asarray(lag, float), (sources, targets)), shape=(n_nodes, n_nodes))
    return dijkstra(graph, directed=True)


def chain_shortcuts(sources, targets, lag, n_nodes):
    """
    For every edge, the time of the fastest chain between its two nodes.

    The chain may be the edge itself, so the result is never above the
    travel time of the edge. Where it is below, some chain of two or more
    edges arrives earlier than the direct edge. Returns one time per edge.
    """
    return fastest_arrival(sources, targets, lag, n_nodes)[sources, targets]


def epidemic_threshold(sources, targets, n_nodes):
    """
    Probability per edge above which an outbreak can grow in a directed network.

    A node that was infected along an edge has, in the mean,
    <k_in x k_out> / <k> outgoing edges: nodes with many incoming edges are
    reached more often, and what counts is how many outgoing edges they have.
    With probability b per edge it infects b times that many nodes. The
    outbreak grows when this number is above 1, so the threshold is
    b_c = <k> / <k_in x k_out>, with <k> the mean number of edges per node.
    """
    k_out = np.bincount(sources, minlength=n_nodes).astype(float)
    k_in = np.bincount(targets, minlength=n_nodes).astype(float)
    return float(k_out.mean() / (k_in * k_out).mean())


def outbreak_sizes(sources, targets, n_nodes, probability, rng, runs=100):
    """
    Mean outbreak size of an SIR process started at every node in turn.

    In one run every edge is open with the given probability and closed
    otherwise. An outbreak that starts at a node reaches exactly the nodes
    that can be reached from it along open edges, because every infected
    node tries each of its outgoing edges once before it recovers. One draw
    of open edges therefore gives the outbreak of every start node at once.
    The start node is not counted. Returns the mean number of nodes reached
    from each start node over the runs.
    """
    sources, targets = np.asarray(sources), np.asarray(targets)
    total = np.zeros(n_nodes)
    for _ in range(runs):
        is_open = rng.random(len(sources)) < probability
        graph = sparse.csr_matrix((np.ones(int(is_open.sum())), (sources[is_open], targets[is_open])),
                                  shape=(n_nodes, n_nodes))
        total += np.isfinite(shortest_path(graph, directed=True, unweighted=True)).sum(1) - 1
    return total / runs


def k_shell(sources, targets, n_nodes):
    """
    k-shell of every node, with the direction of the edges ignored.

    The shell of a node is the largest k for which the node belongs to a
    group of nodes that all have at least k neighbours inside the group. It
    is found by peeling the network layer by layer (see the module text).
    Uses `networkx.core_number`. A node without edges is in shell 0.
    """
    graph = nx.Graph()
    graph.add_nodes_from(range(n_nodes))
    graph.add_edges_from(zip(np.asarray(sources).tolist(), np.asarray(targets).tolist()))
    shell = nx.core_number(graph)
    return np.array([shell[k] for k in range(n_nodes)])


def assortativity(sources, targets, group):
    """
    Homophily of the edges for a grouping of the nodes, from -1 to 1.

    e is the share of the edges that join two nodes of the same group. With
    a_g the share of the edges that start in group g and b_g the share that
    end in it, random mixing would give the sum of a_g x b_g. The
    coefficient is (e - chance) / (1 - chance): 0 for random mixing, 1 when
    every edge stays in its group, negative when edges prefer the other
    group. This is the assortativity coefficient for a categorical property.
    Returns the coefficient and the share e.
    """
    group = np.asarray(group)
    n_groups = int(group.max()) + 1
    gs, gt = group[sources], group[targets]
    same = float((gs == gt).mean())
    a = np.bincount(gs, minlength=n_groups) / len(gs)
    b = np.bincount(gt, minlength=n_groups) / len(gt)
    chance = float((a * b).sum())
    return (same - chance) / (1 - chance) if chance < 1 else np.nan, same
