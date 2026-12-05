"""
Null models: random networks that keep some properties of the swell network and nothing else.

This is the first half of Milestone 7, pipeline step `09_null_models.py`.

A number such as "the clustering coefficient is 0.29" says little alone. The
question is whether it is more than chance would give. A null model answers
it: build many random networks that share chosen properties with the real
one, compute the same number on each, and see where the real value lies. A
real value far outside the range of the random networks is structure that
the kept properties do not explain.

Each model here keeps more than the one before:

1. Random network (Erdos-Renyi). Keeps the number of nodes and edges. Every
   ordered pair of nodes is an edge with the same probability.
2. Configuration model. Keeps the out-degree and the in-degree of every node.
   It answers whether a result follows from the fact that some nodes have
   many edges and others few.
3. Distance model. Keeps the out-degree of every node and how the chance of
   an edge depends on the distance between two nodes. In the swell network
   near nodes are linked far more often than far ones, and that alone gives
   clustering and groups of nodes. This model answers what is more than
   geography. It does not know directions: for a node at 40 N a target to
   the north is as likely as one at the same distance to the south.

All models use random numbers. Every function takes a NumPy random generator,
and the pipeline step creates it from a fixed seed, so every laptop draws the
same networks.
"""
import numpy as np

SEED = 20261205             # seed of all random draws of the null models
SWAPS_PER_EDGE = 10         # edge swaps of the configuration model, per edge of the network
DISTANCE_CLASS_KM = 250.0   # width of the distance classes of the distance model


def random_network(n_nodes, n_edges, rng):
    """
    Random directed network with a given number of nodes and edges (Erdos-Renyi).

    The edges are drawn without replacement from all ordered pairs of
    different nodes, so every pair has the same chance. Returns the source
    and target node ids.
    """
    # number the n x (n - 1) ordered pairs without the diagonal, draw, and turn back into pairs
    pairs = rng.choice(n_nodes * (n_nodes - 1), size=n_edges, replace=False)
    s, t = pairs // (n_nodes - 1), pairs % (n_nodes - 1)
    return s, t + (t >= s)


def swap_edges(sources, targets, n_nodes, rng, swaps_per_edge=SWAPS_PER_EDGE):
    """
    Configuration model: shuffle the edges while every node keeps its out-degree and its in-degree.

    One swap takes two edges a -> b and c -> d and exchanges their targets:
    a -> d and c -> b. Node a still has one outgoing edge and node b one
    incoming edge, so no degree changes, but who is linked to whom does. A
    swap is skipped when it would give an edge from a node to itself or an
    edge that exists already, so the result is again a network without
    double edges. After many swaps per edge nothing is left of the real
    network except the degrees.

    The swaps are done in rounds. In each round the edges are paired at
    random and all pairs are swapped at once. Swaps of one round that would
    create the same new edge twice are skipped as well. Returns the new
    source and target node ids and the share of the tried swaps that were
    carried out.
    """
    s, t = np.array(sources, np.int64), np.array(targets, np.int64)
    m = len(s)
    exists = np.zeros((n_nodes, n_nodes), bool)
    exists[s, t] = True
    tried = done = 0
    for _ in range(2 * swaps_per_edge):                 # one round tries a swap on every pair of edges
        order = rng.permutation(m)
        first, second = order[:m // 2], order[m // 2:2 * (m // 2)]
        a, b, c, d = s[first], t[first], s[second], t[second]
        ok = (a != d) & (c != b) & ~exists[a, d] & ~exists[c, b]
        # the new edges of this round must all differ from each other
        new = np.concatenate([a * n_nodes + d, c * n_nodes + b])
        _, inverse, count = np.unique(new, return_inverse=True, return_counts=True)
        single = count[inverse] == 1
        ok &= single[:len(first)] & single[len(first):]
        exists[a[ok], b[ok]] = False
        exists[c[ok], d[ok]] = False
        exists[a[ok], d[ok]] = True
        exists[c[ok], b[ok]] = True
        t[first[ok]], t[second[ok]] = d[ok], b[ok]
        tried += len(first)
        done += int(ok.sum())
    return s, t, done / max(tried, 1)


def edge_share_by_distance(sources, targets, distance, class_km=DISTANCE_CLASS_KM):
    """
    Share of the pairs of nodes that are linked, for every class of distance.

    `distance` is the node x node matrix of distances in km. The ordered
    pairs are sorted into classes of `class_km`, and the result is the number
    of edges in a class divided by the number of pairs in it. It is the
    chance that two nodes at this distance are linked, the one property of
    the map that the distance model keeps. Returns one value per class,
    starting at distance 0.
    """
    cls = np.floor(distance / class_km).astype(np.int32)
    np.fill_diagonal(cls, -1)
    pairs = np.bincount(cls[cls >= 0])
    edges = np.bincount(cls[sources, targets], minlength=len(pairs))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(pairs > 0, edges / pairs, 0.0)


def distance_network(out_degree, distance, share, rng, class_km=DISTANCE_CLASS_KM):
    """
    Distance model: every node keeps its out-degree and draws new targets by distance alone.

    A node with k outgoing edges draws k different targets. The chance of a
    target is in proportion to `share` at its distance, the share of linked
    pairs in the real network (`edge_share_by_distance`). Near nodes are
    therefore as much more likely than far ones as in the real network, but
    the direction to the target plays no part.

    The draw without replacement uses the Gumbel trick: add random noise of
    the Gumbel distribution to the logarithm of every weight and keep the k
    largest. This gives the same result as drawing the targets one after the
    other, each in proportion to its weight among those that are left.

    Returns the source and target node ids.
    """
    n = len(out_degree)
    cls = np.floor(distance / class_km).astype(np.int32)
    with np.errstate(divide="ignore"):
        score = np.log(share)[np.minimum(cls, len(share) - 1)]
    np.fill_diagonal(score, -np.inf)
    score = score + rng.gumbel(size=score.shape)
    order = np.argsort(-score, axis=1)
    possible = np.isfinite(score).sum(1)
    k = np.minimum(np.asarray(out_degree, np.int64), possible)      # never more targets than have a chance
    keep = np.arange(n)[None, :] < k[:, None]
    return np.repeat(np.arange(n), k), order[keep]


def z_score(real, random_values):
    """
    How many standard deviations the real value lies above the mean of the random networks.

    Beyond about 2 or 3 in either direction, chance within the null model
    does not explain the real value. Returns NaN when the random values do
    not vary.
    """
    values = np.asarray(random_values, float)
    spread = values.std(ddof=1) if len(values) > 1 else 0.0
    return float((real - values.mean()) / spread) if spread > 0 else np.nan
