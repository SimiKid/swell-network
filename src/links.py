"""
Links: which nodes see the events of another node again, a few days later.

A storm sends a swell train across the ocean. If node i lies near the storm
and node j downstream, events at i are followed by events at j after the
travel time of the swell. Over 21 years this happens many times. A link
i -> j is drawn when events at j follow events at i at one delay much more
often than chance allows.

This is Milestone 4, pipeline step `05_build_links.py`. It reads the events of
Milestone 3 (`src/events.py`). The filters for speed and direction follow in
Milestone 5.

The method in four parts:

1. Count. For every ordered pair i -> j and every delay tau, count the events
   at j that follow an event at i after tau time steps:
       C_ij(tau) = sum over t of E_i(t) * E_j(t + tau).
   With the events as a time x node table of 0 and 1, this is one matrix
   product per delay, which takes about 0.4 s for all pairs.
2. Measure. Swell does not keep a timetable to the hour, so the count is
   summed over the delay and its two neighbours, and divided by the geometric
   mean of the two event numbers, so that busy nodes do not win by size alone:
       q_ij(tau) = (C(tau - 1) + C(tau) + C(tau + 1)) / sqrt(n_i * n_j).
   The window with the largest q gives the link, and the delay with the
   largest single count inside that window is the travel time. Delays run
   from 6 hours to 14 days. Delay 0 is left out, and C(0) is not counted in
   the window of the shortest delay: two events at the same time mean that
   one storm covers both nodes, not that swell travelled from one to the
   other, and they give no direction.
3. Chance. The same scan is repeated with the events of all target nodes
   shifted by whole years, 1 to 20 years, around the circle of 2005 to 2025.
   The shift breaks the link between single storms, but every node keeps its
   own season, because a January event stays in January. Northern events
   cluster in winter (results/04_event_summary.md), and a shift by any other
   time would move them into summer and make the test too lenient. The 20
   shifted scans give 20 chance values for every pair, and no random numbers
   are needed.
4. Significance. Chance values grow with the number of events: two nodes with
   700 events each meet by chance far more often than two nodes with 100,
   even after the division by sqrt(n_i n_j). One threshold for all pairs would
   therefore let through many chance links between busy nodes and miss real
   links between quiet ones. The pairs are grouped by sqrt(n_i n_j) into ten
   groups of equal size. In each group the threshold is the value that 0.1%
   of the chance values exceed. A link is significant when its q is above
   the threshold of its group.

Nodes with fewer than 42 events (two per year) take no part. They cannot give
a reliable link, and they stay in the network without links.

All arrays of pairs use the order of the tested nodes: row = source i,
column = target j.
"""
import numpy as np
import pandas as pd
import xarray as xr

from src.era5 import PROCESSED

MAX_LAG_DAYS = 14           # longest delay, about the time swell needs to cross the Pacific
STEPS_PER_DAY = 4           # ERA5 time step of 6 hours
MIN_LAG_STEPS = 1           # shortest delay: 6 hours; delay 0 is not a direction
TOLERANCE_STEPS = 1         # the count is summed over the delay and one step on either side
MIN_EVENTS = 42             # events a node needs to take part (two per year)
SHIFT_YEARS = tuple(range(1, 21))   # whole-year shifts of the chance scans
STEPS_PER_YEAR = 1461       # 365.25 days of 4 steps, so a shift keeps the date within a day
SIG_PCT = 99.9              # percentile of the chance values that a link must exceed
N_GROUPS = 10               # groups of pairs by event number, one threshold each

LINK_FILE = PROCESSED / "links.nc"


def max_lag_steps():
    return MAX_LAG_DAYS * STEPS_PER_DAY


def lag_scan(source, target, max_lag=None, min_lag=MIN_LAG_STEPS, tol=TOLERANCE_STEPS):
    """
    Best delay and link measure for every ordered pair source i -> target j.

    `source` and `target` are time x node tables of 0 and 1 with the same
    nodes in the same order. For each delay from `min_lag` to `max_lag` the
    counts C(tau - tol) ... C(tau + tol) are summed and divided by
    sqrt(n_i n_j); counts at delays below `min_lag` are not used. Returns the
    largest measure q and the travel time in time steps, as two node x node
    arrays. The diagonal (a node with itself) is set to 0.

    The travel time is the single delay with the largest count inside the
    best window. The window alone would not fix it: an exact delay of 8 steps
    gives the same q in the windows around 7, 8 and 9. When windows tie, the
    shortest is taken; inside a window, a tie goes to the centre.
    """
    max_lag = max_lag_steps() if max_lag is None else max_lag
    src = np.asarray(source, np.float32)
    tgt = np.asarray(target, np.float32)
    T, N = src.shape
    n_src, n_tgt = src.sum(0), tgt.sum(0)
    norm = np.sqrt(np.outer(n_src, n_tgt))
    norm[norm == 0] = np.inf

    def count(lag):
        if lag < min_lag or lag >= T:
            return np.zeros((N, N), np.float32)
        return src[:T - lag].T @ tgt[lag:]

    # inside a window, the centre is checked first, then the shorter and the longer neighbours
    order = [tol] + [tol + s * d for d in range(1, tol + 1) for s in (-1, 1)]
    window = [count(lag) for lag in range(min_lag - tol, min_lag + tol + 1)]
    best_q = np.zeros((N, N), np.float32)
    best_lag = np.zeros((N, N), np.int16)
    for lag in range(min_lag, max_lag + 1):
        q = sum(window) / norm
        better = q > best_q
        if better.any():
            peak = np.argmax(np.stack([window[k] for k in order]), axis=0)
            best_q[better] = q[better]
            best_lag[better] = (lag - tol + np.asarray(order)[peak])[better]
        window = window[1:] + [count(lag + tol + 1)]
    np.fill_diagonal(best_q, 0)
    np.fill_diagonal(best_lag, 0)
    return best_q, best_lag


def shift_years(events, years, steps_per_year=STEPS_PER_YEAR):
    """
    Move a time x node table forward by whole years, around the circle.

    Events at the end of the period wrap to its start. The calendar date
    stays within a day, so the season of every event is kept.
    """
    return np.roll(events, years * steps_per_year, axis=0)


def pair_groups(n_events, n_groups=N_GROUPS):
    """
    Group the ordered pairs by sqrt(n_i n_j) into groups of equal size.

    Returns a node x node array of group numbers 0 to n_groups - 1 (the
    diagonal is -1) and the group limits. Pairs with similar event numbers
    have similar chance values, so they share a threshold.
    """
    n = np.asarray(n_events, float)
    g = np.sqrt(np.outer(n, n))
    off = ~np.eye(len(n), dtype=bool)
    edges = np.quantile(g[off], np.linspace(0, 1, n_groups + 1))
    groups = np.clip(np.searchsorted(edges[1:-1], g, side="right"), 0, n_groups - 1).astype(np.int8)
    groups[~off] = -1
    return groups, edges


class ChanceTail:
    """
    Keeps the largest chance values of every group, enough to find its threshold.

    The 20 shifted scans give about 300 million chance values. Only the top
    0.1% decide the threshold, so each group keeps just its largest values
    and the memory stays small. The result is exact: the same threshold as
    sorting all values.
    """

    def __init__(self, groups, n_scans, pct=SIG_PCT):
        self.groups = groups
        self.masks = [groups == g for g in range(groups.max() + 1)]
        self.pct = pct
        self.sizes = [int(mask.sum()) * n_scans for mask in self.masks]
        self.keep = [int(np.floor(size * (100 - pct) / 100)) + 1 for size in self.sizes]
        self.tops = [np.zeros(0, np.float32) for _ in self.sizes]

    def add(self, q):
        for g, k in enumerate(self.keep):
            values = np.concatenate([self.tops[g], q[self.masks[g]]])
            if values.size > k:
                values = np.partition(values, values.size - k)[values.size - k:]
            self.tops[g] = values

    def thresholds(self):
        """
        Per group, the smallest value among the top 0.1% of the chance values.

        A link needs a q above this value. At most 0.1% of the chance values
        of its group lie above it.
        """
        return np.array([np.sort(top)[0] if top.size else np.inf for top in self.tops], np.float32)


def significance(q, groups, thresholds):
    """True where q is above the threshold of the pair's group (never on the diagonal)."""
    out = np.zeros(q.shape, bool)
    off = groups >= 0
    out[off] = q[off] > thresholds[groups[off]]
    return out


def links_table(q, lag, significant, node_ids, groups, thresholds):
    """
    List the significant links: source and target node id, measure, delay and the threshold used.
    """
    i, j = np.nonzero(significant)
    return pd.DataFrame({
        "source": node_ids[i],
        "target": node_ids[j],
        "q": q[i, j],
        "lag_steps": lag[i, j].astype(np.int16),
        "lag_h": lag[i, j].astype(np.int32) * (24 // STEPS_PER_DAY),
        "group": groups[i, j],
        "threshold": thresholds[groups[i, j]],
    })


def write_links(links, tested_nodes, thresholds, edges, path=LINK_FILE, attrs=None):
    """Save the significant links, the tested nodes and the thresholds per group as one NetCDF file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = xr.Dataset(
        {name: ("link", links[name].to_numpy()) for name in links.columns},
        coords={"tested_node": tested_nodes, "pair_group": np.arange(len(thresholds)), "group_edge": edges},
    )
    ds["threshold_per_group"] = ("pair_group", thresholds)
    ds.attrs.update({
        "max_lag_days": MAX_LAG_DAYS, "min_lag_steps": MIN_LAG_STEPS, "tolerance_steps": TOLERANCE_STEPS,
        "min_events": MIN_EVENTS, "shift_years": ",".join(str(y) for y in SHIFT_YEARS),
        "steps_per_year": STEPS_PER_YEAR, "sig_pct": SIG_PCT, "n_groups": N_GROUPS,
    })
    ds.attrs.update(attrs or {})
    ds.to_netcdf(path)


def load_links(path=LINK_FILE):
    """
    Load the links written by `pipeline/05_build_links.py`.

    Returns the link table (pandas) and the ids of the nodes that were tested.
    Nodes that are not in that list had too few events and have no links.
    """
    if not path.exists():
        raise FileNotFoundError(f"{path.name} is missing. Run pipeline/05_build_links.py first.")
    with xr.open_dataset(path) as ds:
        ds = ds.load()
    links = pd.DataFrame({name: ds[name].values for name in ds.data_vars if ds[name].dims == ("link",)})
    return links, ds.tested_node.values
