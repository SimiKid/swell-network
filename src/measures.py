"""
Statistical properties of the swell network: degree, strength, reciprocity, clustering, link length.

This is the first half of Milestone 6, pipeline step `07_network_statistics.py`.
It reads the network of Milestone 5 (`src/network.py`) and describes it with
the measures of the course. The centrality measures follow in
`src/centrality.py`.

The network is directed. An edge i -> j means that swell from node i reaches
node j, and its weight is the link measure q. Every node therefore has two
sides:

- outgoing edges: the nodes that it sends swell to. A node with many of them
  lies upstream of a large part of the ocean.
- incoming edges: the nodes that it receives swell from. A node with many of
  them is reached from a large part of the ocean.

All functions take the edges as arrays of source and target node ids, as
`load_network` returns them, and the number of nodes. Node k is entry k of
every result.

Two properties of this network shape how the numbers must be read:

1. The grid cells are not equally large. A cell of 2 x 2 degrees covers
   49,000 km2 at the equator and half of that at 60 degrees. A count of nodes
   therefore gives the high latitudes too much weight. The area-weighted
   measures here count square kilometres of ocean in place of nodes.
2. The link measure q falls with distance, so a sum of q over the edges of a
   node favours nodes with many near neighbours. `relative_weights` divides
   every q by the mean q of the edges of similar length, which makes weights
   comparable across distances.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path

from src.geo import EARTH_RADIUS_KM

GRID_STEP_DEG = 2.0         # side of a grid cell in degrees
DISTANCE_BIN_KM = 500.0     # width of the distance classes of `relative_weights`


def cell_area_km2(latitude, step_deg=GRID_STEP_DEG):
    """
    Area in km2 of the grid cell centred on each latitude.

    A cell spans `step_deg` degrees in latitude and in longitude. On the
    sphere the area between two latitudes grows with the difference of their
    sines, so the area is R^2 x (width in radians) x (sin of the northern
    edge - sin of the southern edge). Cells shrink towards the poles: at 60
    degrees a cell has half the area of a cell at the equator.
    """
    lat = np.radians(np.asarray(latitude, float))
    half = np.radians(step_deg) / 2
    return EARTH_RADIUS_KM ** 2 * np.radians(step_deg) * (np.sin(lat + half) - np.sin(lat - half))


def degrees(sources, targets, n_nodes):
    """
    Out-degree and in-degree of every node.

    The out-degree counts the edges that start at a node, the in-degree the
    edges that end at it. Returns the two arrays in this order.
    """
    return np.bincount(sources, minlength=n_nodes), np.bincount(targets, minlength=n_nodes)


def strengths(sources, targets, weights, n_nodes):
    """
    Out-strength and in-strength of every node: the sum of the weights of its edges.

    The degree counts edges, the strength adds up how strong they are. With
    the link measure q as weight, a node with a few strong edges can have the
    same strength as a node with many weak ones.
    """
    w = np.asarray(weights, float)
    return (np.bincount(sources, weights=w, minlength=n_nodes),
            np.bincount(targets, weights=w, minlength=n_nodes))


def area_degrees(sources, targets, area, n_nodes):
    """
    Ocean area that every node is linked to, in km2.

    The out-area of a node is the summed cell area of the nodes that it sends
    swell to, and the in-area the summed cell area of the nodes that it
    receives swell from. It is the degree with every neighbour counted by its
    size. A node whose neighbours lie at high latitudes gets less than a node
    with as many neighbours in the tropics.
    """
    a = np.asarray(area, float)
    return (np.bincount(sources, weights=a[targets], minlength=n_nodes),
            np.bincount(targets, weights=a[sources], minlength=n_nodes))


def mean_edge_length(sources, targets, distance_km, n_nodes):
    """
    Mean length of the outgoing and of the incoming edges of every node, in km.

    Shows how far the swell of a node travels and from how far a node
    receives swell. A node without such edges gets NaN.
    """
    d = np.asarray(distance_km, float)
    out_deg, in_deg = degrees(sources, targets, n_nodes)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (np.bincount(sources, weights=d, minlength=n_nodes) / out_deg,
                np.bincount(targets, weights=d, minlength=n_nodes) / in_deg)


def has_reverse(sources, targets, n_nodes):
    """
    True for every edge i -> j whose reverse edge j -> i exists as well.

    Each ordered pair is turned into one number, source x n + target, and
    looked up among the numbers of the reversed pairs.
    """
    s, t = np.asarray(sources, np.int64), np.asarray(targets, np.int64)
    return np.isin(s * n_nodes + t, t * n_nodes + s)


def reciprocity(sources, targets, n_nodes):
    """
    Share of the edges that have a reverse edge.

    Swell travels one way, away from the storm, so a low value is expected: a
    pair with edges in both directions means that swell crosses between the
    two nodes in both directions at different times. In a random directed
    network every edge has a reverse edge with the probability of any edge,
    so the density of the network is the value to compare with.
    """
    if len(sources) == 0:
        return np.nan
    return float(has_reverse(sources, targets, n_nodes).mean())


def density(n_edges, n_nodes):
    """Share of the ordered pairs of nodes that are edges: edges / (n x (n - 1))."""
    return n_edges / (n_nodes * (n_nodes - 1))


def clustering(sources, targets, n_nodes):
    """
    Clustering coefficient of every node of the directed network.

    The clustering coefficient asks: of all pairs of neighbours of a node,
    how many are linked to each other? It is the number of triangles through
    the node divided by the number of triangles that its neighbours could
    form. Here every direction counts: a neighbour is a node with an edge to
    or from the node, and a triangle may run through the edges in any
    direction.

    With A the matrix of the edges (A[i, j] = 1 for an edge i -> j) and
    S = A + A', the number of directed triangles through node i is
    (S^3)[i, i] / 2. With d the total degree of the node (in plus out) and b
    the number of its neighbours with edges in both directions, the largest
    possible number is d (d - 1) - 2 b. The coefficient is the ratio of the
    two. This is the definition that `networkx.clustering` uses for directed
    graphs.

    Returns one value per node between 0 and 1. A node with fewer than two
    neighbours gets 0. In a random network the expected value equals the
    density, so a value far above the density shows that the neighbours of a
    node are linked far more often than chance gives. In a network on a map
    this is expected, because the neighbours of a node are close to each
    other.
    """
    a = np.zeros((n_nodes, n_nodes), np.float32)
    a[np.asarray(sources), np.asarray(targets)] = 1
    s = a + a.T
    # diagonal of S^3 without forming S^3: sum over j of (S^2)[i, j] x S[j, i]
    triangles = ((s @ s) * s.T).sum(1, dtype=np.float64) / 2
    total = s.sum(1, dtype=np.float64)
    both = (a * a.T).sum(1, dtype=np.float64)
    possible = total * (total - 1) - 2 * both
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(possible > 0, triangles / possible, 0.0)


def path_steps(sources, targets, n_nodes):
    """
    Number of edges on the shortest path between every ordered pair of nodes.

    Every edge counts as one step, whatever its weight. Entry [i, j] is the
    smallest number of edges that lead from node i to node j, and infinity
    when no chain of edges leads there. The diagonal is 0.

    Read the result as a property of the network and not of the swell: swell
    is not sent out again at the nodes that it passes, so a chain of edges is
    not a route of swell.
    """
    graph = sparse.csr_matrix((np.ones(len(sources)), (sources, targets)), shape=(n_nodes, n_nodes))
    return shortest_path(graph, directed=True, unweighted=True)


def relative_weights(distance_km, weights, bin_km=DISTANCE_BIN_KM):
    """
    Weight of every edge divided by the mean weight of the edges of similar length.

    The link measure q falls with distance: the events of two near nodes
    follow each other more reliably than those of two far nodes. A value of q
    therefore says little without the distance. The edges are sorted into
    classes of `bin_km` by their length, and every q is divided by the mean q
    of its class. The result is 1 for an edge that is as strong as is usual
    at its distance, above 1 for a stronger one.

    Returns the relative weights and a table of the classes as three arrays:
    lower limit in km, number of edges and mean weight.
    """
    d, w = np.asarray(distance_km, float), np.asarray(weights, float)
    cls = np.floor(d / bin_km).astype(int)
    count = np.bincount(cls)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.bincount(cls, weights=w) / count
    return w / mean[cls], (np.arange(len(count)) * bin_km, count, mean)


def weighted_mean(values, weights):
    """Mean of the values with a weight per value, ignoring missing values."""
    v, w = np.asarray(values, float), np.asarray(weights, float)
    ok = np.isfinite(v)
    return float((v[ok] * w[ok]).sum() / w[ok].sum()) if ok.any() else np.nan


def mean_direction(bearing, weights, groups, n_groups):
    """
    Mean direction per group of edges, as an arrow with a part to the east and a part to the north.

    Directions cannot be averaged as numbers, because 350 and 10 degrees lie
    close together. Each edge is therefore an arrow of length 1, and the
    arrows of a group are averaged with their weights. The mean arrow has the
    length 1 when all edges of the group point the same way and a length near
    0 when they point everywhere. A group without edges gets NaN.
    """
    b, w = np.radians(np.asarray(bearing, float)), np.asarray(weights, float)
    total = np.bincount(groups, weights=w, minlength=n_groups)
    with np.errstate(invalid="ignore", divide="ignore"):
        east = np.bincount(groups, weights=w * np.sin(b), minlength=n_groups) / total
        north = np.bincount(groups, weights=w * np.cos(b), minlength=n_groups) / total
    return east, north


def weighted_quantile(values, weights, share):
    """
    Quantile of the values with a weight per value, ignoring missing values.

    With the cell areas as weights and `share` = 0.5 this is the median over
    the ocean area: half of the area has a smaller value and half a larger
    one. The values are sorted, and the result is the first value at which
    the summed weight reaches the share.
    """
    v, w = np.asarray(values, float), np.asarray(weights, float)
    ok = np.isfinite(v)
    if not ok.any():
        return np.nan
    order = np.argsort(v[ok], kind="stable")
    v, w = v[ok][order], w[ok][order]
    return float(v[np.searchsorted(np.cumsum(w), share * w.sum(), side="left").clip(0, len(v) - 1)])


def survival(values):
    """
    Share of the values that are at least x, for every distinct x.

    This is the form in which a degree distribution is checked for a heavy
    tail. On two logarithmic axes a power law is a straight line, and a
    distribution with a typical size bends down. Returns the distinct values
    in rising order and the shares.
    """
    v = np.sort(np.asarray(values))
    x, first = np.unique(v, return_index=True)
    return x, 1 - first / len(v)
