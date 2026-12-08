"""
Time slices: does the supply of a coast change with the season or with El Nino?

This is Milestone 11, pipeline step `15_time_slices.py`, and the extension
`ext_far_slices.py` for the far sources.

Fixed edges. The network of step 6 stays as it is. For each time slice only
the weight of every edge is counted again, from the events of that slice. One
network per slice would not work: the significance test needs many events per
pair, so networks built from a few years would differ mostly by noise. With
the same edges in every slice, a change is a change of the swell and not of
the links that passed a threshold.

The weight in a slice. The link measure of step 5 counts the target events
that follow a source event inside the window of the edge, and divides by
sqrt(n_source n_target). Here the same events are counted per quarter of a
year, and a slice is a set of quarters:
    q(slice) = matches in the slice / sqrt(n_source(slice) n_target(slice)).
Over all quarters this is the q of the network (the step checks it). A match
belongs to the quarter of its target event. The division makes q independent
of the number of events: it says how reliably source and coast have events
together, and the number of events at the coast is reported on its own.

The slices. A year runs from July to June, see `src/enso.py`.
- Climate state: El Nino years against La Nina years. The few neutral years
  are left out of the comparison and take part in the shuffling.
- Season: October to March against the April to September before it.
- Single years, as a description. One year holds few events per edge.

The numbers per coast.
- events: events at the coast per year,
- supply: the sum of q over the sources,
- distance: the mean distance of the sources, weighted by q,
- bearing: the mean direction in which the sources lie, weighted by q,
- across: the share of the supply from the other side of the equator (only
  for the far sources, because the network has no such source at a coast).

The test. Any two groups of years differ somewhat. The labels are therefore
shuffled many times, and the real difference is compared with the differences
after shuffling. For the climate state the labels move between the years. For
the season the two halves of a year are swapped at random, year by year. The
p-value is the share of shuffles with a difference at least as large in
either direction. It cannot fall below 1 / (shuffles + 1), and a value at
this limit is written as "at most" (`p_text`). The edges and their windows were found from all years
together, which favours no label, so the shuffling accounts for it. Whole
years are shuffled and not events, because the events of one winter are not
independent.

Many numbers are tested, so some small p-values are expected by chance. The
p-values are adjusted with the method of Benjamini and Hochberg (1995): when
all results with an adjusted value of 0.05 or less are called real, about 5%
of them are expected to be wrong.
"""
import numpy as np
import pandas as pd

from src.events import event_matrix
from src.links import MIN_LAG_STEPS, TOLERANCE_STEPS, max_lag_steps

SEED = 20261207             # seed of all shuffles
N_SHUFFLES = 9999           # shuffles per test of a coast
MIN_SLICE_EVENTS = 20       # events at the coast that each slice needs before its sources are compared
FDR = 0.05                  # limit of the adjusted p-values
MEASURES = ("events", "supply", "distance", "bearing", "across")


def quarter_index(years, months, first_year):
    """Number of the quarter of a year of every time step, counted from January of `first_year`."""
    return (np.asarray(years) - first_year) * 4 + (np.asarray(months) - 1) // 3


def year_quarters(years, first_year):
    """Quarters of the years from July to June that start in `years`: an array of years x 4."""
    start = (np.asarray(years) - first_year) * 4 + 2
    return start[:, None] + np.arange(4)[None, :]


def half_year_quarters(years, first_year):
    """Quarters of April to September of each year and of the October to March after it: two arrays of years x 2."""
    start = (np.asarray(years) - first_year) * 4 + 1
    return start[:, None] + np.arange(2)[None, :], start[:, None] + np.arange(2, 4)[None, :]


def matches(source_events, target_steps, sources, windows, tol=TOLERANCE_STEPS, min_lag=MIN_LAG_STEPS,
            max_lag=None):
    """
    Which events of one target follow an event of each source inside the window of the edge.

    `source_events` is a time x node table of True/False, `target_steps` the
    time steps of the target events, `sources` the columns of the sources
    and `windows` the window centre of each edge in time steps. Returns an
    array of target events x sources. The delays are those of the link scan:
    the centre and `tol` steps on either side, never below `min_lag` or above
    `max_lag`.
    """
    max_lag = max_lag_steps() if max_lag is None else max_lag
    sources, windows = np.asarray(sources), np.asarray(windows, np.int64)
    steps = np.asarray(target_steps, np.int64)
    hit = np.zeros((len(steps), len(sources)), bool)
    for offset in range(-tol, tol + 1):
        delay = windows + offset
        t = steps[:, None] - delay[None, :]
        ok = (delay >= min_lag) & (delay <= max_lag) & (t >= 0)
        hit |= source_events[np.where(ok, t, 0), sources[None, :]] & ok
    return hit


def count_per_quarter(hit, quarters, n_quarters):
    """Sum the rows of `hit` (events x edges) per quarter of the event. Returns edges x quarters."""
    out = np.zeros((n_quarters, hit.shape[1]), np.uint8)
    np.add.at(out, np.asarray(quarters), hit.astype(np.uint8))
    return out.T


def count_edges(edges, events, times, n_nodes, first_year, n_quarters, tolerance=1e-4):
    """
    Count the matches of every edge of the network per quarter of a year.

    This is the counting that every analysis in time slices starts from.
    `edges` is the edge table of the network with the columns `source`,
    `target`, `q` and `window_steps`, `events` the event table with `node_id`
    and `step`, and `times` the time of every time step. For each target node
    the function looks up which of its events follow an event of each source
    inside the window of the edge (`matches`), and sums them per quarter of
    the target event (`count_per_quarter`).

    Returns a dictionary:
    - `edges`: the edge table sorted by target, the order of all other rows,
    - `counts`: matches, edges x quarters,
    - `node_events`: events, nodes x quarters,
    - `bounds`: the edges into node j are the rows bounds[j] to bounds[j + 1],
    - `quarter`: the quarter of every time step,
    - `largest`: the largest difference between the q of the network and the
      q from all quarters together.

    The last number is a check: all quarters together must give back the link
    measure of the network. The function stops with an error when the
    difference is above `tolerance`.
    """
    stamp = pd.DatetimeIndex(times)
    quarter = quarter_index(stamp.year, stamp.month, first_year)
    table = event_matrix(events, len(quarter), n_nodes)
    node_events = np.zeros((n_nodes, n_quarters), np.float32)
    np.add.at(node_events, (events.node_id.to_numpy(), quarter[events.step.to_numpy()]), 1)

    order = np.argsort(edges.target.to_numpy(), kind="stable")
    edges = edges.iloc[order].reset_index(drop=True)
    src, tgt = edges.source.to_numpy(np.int64), edges.target.to_numpy(np.int64)
    window = edges.window_steps.to_numpy()
    bounds = np.searchsorted(tgt, np.arange(n_nodes + 1))
    counts = np.zeros((len(edges), n_quarters), np.uint8)
    for j in range(n_nodes):
        lo, hi = bounds[j], bounds[j + 1]
        if hi > lo:
            steps = np.flatnonzero(table[:, j])
            counts[lo:hi] = count_per_quarter(matches(table, steps, src[lo:hi], window[lo:hi]), quarter[steps],
                                              n_quarters)
    total = node_events.sum(1)
    q_again = counts.sum(1) / np.sqrt(total[src] * total[tgt])
    largest = float(np.abs(q_again - edges.q.to_numpy()).max())
    if largest > tolerance:
        raise ValueError("The quarters do not add up to the link measure of the network "
                         f"(largest difference {largest:.4f}).")
    return {"edges": edges, "counts": counts, "node_events": node_events, "bounds": bounds, "quarter": quarter,
            "largest": largest}


def group(counts, quarters):
    """Add up the quarters of every unit. `counts` is items x quarters, `quarters` units x k. Returns items x units."""
    return np.asarray(counts)[:, quarters].sum(-1, dtype=np.float32)


def slice_weight(matched, n_source, n_target, select):
    """
    Link measure of every edge in a slice.

    `matched` and `n_source` are edges x units (the matches, and the events
    of the source), `n_target` the events of the target per unit (for one
    target) or edges x units. `select` is units x slices with 1 for the
    units of each slice. Returns edges x slices. An edge whose source or
    target has no event in the slice gets 0.
    """
    select = np.asarray(select, np.float32)
    norm = np.sqrt((n_source @ select) * (np.atleast_2d(n_target) @ select))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(norm > 0, (matched @ select) / norm, 0.0)


def state_selections(states, n_shuffles, rng):
    """
    Units of the El Nino slice and of the La Nina slice, for the real labels and for shuffled ones.

    Returns two arrays of units x (1 + n_shuffles). Column 0 holds the real
    labels. The other columns hold the same labels in random order.
    """
    states = np.asarray(states)
    columns = [states] + [rng.permutation(states) for _ in range(n_shuffles)]
    labels = np.stack(columns, axis=1)
    return labels == 1, labels == -1


def season_selections(n_years, n_shuffles, rng):
    """
    Units of the two half-year slices, for the real halves and with the halves of random years swapped.

    The units are the first halves of all years, followed by the second
    halves. Returns the selection of the second halves and that of the first
    halves, each 2 n_years x (1 + n_shuffles), with the real ones in column 0.
    """
    swap = rng.random((n_years, 1 + n_shuffles)) < 0.5
    swap[:, 0] = False
    return np.concatenate([swap, ~swap]), np.concatenate([~swap, swap])


def describe(weight, distance, bearing, across):
    """Supply, mean distance (km), mean bearing (degrees) and share from across the equator, per slice (columns)."""
    supply = weight.sum(0)
    rad = np.radians(bearing)
    with np.errstate(invalid="ignore", divide="ignore"):
        return {
            "supply": supply,
            "distance": (distance @ weight) / supply,
            "bearing": np.degrees(np.arctan2(np.sin(rad) @ weight, np.cos(rad) @ weight)) % 360,
            "across": (np.asarray(across, float) @ weight) / supply,
        }


def difference(name, a, b):
    """a minus b. For a bearing the short way round, positive clockwise."""
    return (a - b + 180) % 360 - 180 if name == "bearing" else a - b


def shuffle_p(differences):
    """
    Two-sided p-value of the first entry among the others.

    The first entry is the real difference and the rest come from shuffled
    labels. The real one counts as one of the shuffles, so the p-value is
    never 0. A tiny margin keeps equal values equal in spite of rounding.
    """
    d = np.abs(np.asarray(differences, float))
    return float((d >= d[0] * (1 - 1e-6)).mean())


def p_text(p, n_shuffles=N_SHUFFLES, digits=4):
    """
    A p-value of the shuffle test as text.

    With n shuffles the smallest possible p-value is 1 / (n + 1): no shuffle
    reached the real difference. More shuffles could give a smaller value, so
    this case is written as "at most" the limit and not as an exact value.
    """
    lowest = 1 / (n_shuffles + 1)
    return f"at most {lowest:.{digits}f}" if p <= lowest * (1 + 1e-9) else f"{p:.{digits}f}"


def compare(matched, n_source, n_target, select_a, select_b, years_a, years_b, distance, bearing, across,
            min_events=MIN_SLICE_EVENTS):
    """
    Compare two slices of one coast.

    Column 0 of `select_a` and `select_b` holds the real slices and the other
    columns the shuffled ones. `years_a` and `years_b` are the lengths of the
    slices in years (or half years). Returns a dictionary with one entry per
    measure: the value in a, the value in b, the difference and the p-value.
    When one of the real slices has fewer than `min_events` events at the
    coast, only the number of events is compared.

    A shuffled slice can be empty, and its measures are then not a number.
    Such shuffles are left out of the p-value. The real difference must be a
    number: without it the first shuffle would take its place and the
    p-value would be wrong, so the function stops with an error.
    """
    n_target = np.asarray(n_target, np.float32)
    n_a, n_b = n_target @ select_a, n_target @ select_b
    values = {"events": (n_a / years_a, n_b / years_b)}
    if min(n_a[0], n_b[0]) >= min_events:
        a = describe(slice_weight(matched, n_source, n_target, select_a), distance, bearing, across)
        b = describe(slice_weight(matched, n_source, n_target, select_b), distance, bearing, across)
        values.update({name: (a[name], b[name]) for name in a})
    out = {}
    for name, (a, b) in values.items():
        d = difference(name, a, b)
        if not np.isfinite(d[0]):
            raise ValueError(f"The real difference of the measure '{name}' is not a number "
                             f"(value {float(a[0])} in the first slice, {float(b[0])} in the second). "
                             "One of the two slices has no supply, so the slices cannot be compared.")
        out[name] = (float(a[0]), float(b[0]), float(d[0]), shuffle_p(d[np.isfinite(d)]))
    return out


def adjust(p):
    """
    Adjusted p-values after Benjamini and Hochberg (1995).

    The p-values are sorted, the k-th smallest of m is multiplied by m / k,
    and a value is never larger than the one after it.
    """
    p = np.asarray(p, float)
    order = np.argsort(p)
    scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    return out


def map_test(values, limit=0.05):
    """
    Test a whole map at once.

    `values` is (1 + shuffles) x nodes, the difference of two slices at every
    node with the real labels in row 0. Every node gets a p-value from its
    own column. With thousands of nodes many are small by chance, and
    neighbouring nodes are small together. The map as a whole is therefore
    judged by the share of its nodes with a p-value at or below `limit`,
    against the same share in every shuffled map. Returns the p-values of
    the real map, the share of its nodes at or below the limit, the mean and
    the 95th percentile of this share over the shuffled maps, and the
    p-value of the map.
    """
    size = np.abs(values)
    n = len(size)
    ranks = np.empty(size.shape, np.float32)
    for k in range(size.shape[1]):
        ordered = np.sort(size[:, k])
        ranks[:, k] = (n - np.searchsorted(ordered, size[:, k] * (1 - 1e-6), side="left")) / n
    share = (ranks <= limit).mean(1)
    return ranks[0], float(share[0]), float(share[1:].mean()), float(np.quantile(share[1:], 0.95)), \
        float((share >= share[0]).mean())
