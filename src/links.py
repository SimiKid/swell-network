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
   from 6 hours to 14 days, and counts outside this range are never used,
   also not at the edges of a window. Delay 0 is left out: two events at the
   same time mean that one storm covers both nodes, not that swell travelled
   from one to the other, and they give no direction. The centre of the best
   window is kept as well, because the direction filter of Milestone 5 has to
   look at exactly the events that the window counted.
3. Chance. The same scan is repeated with the events of all target nodes
   shifted by whole years, 1 to 20 years, around the circle of 2005 to 2025.
   The shift breaks the link between single storms, but every node keeps its
   own season, because a January event stays in January. Northern events
   cluster in winter (results/04_event_summary.md), and a shift by any other
   time would move them into summer and make the test too lenient. The 20
   shifted scans give 20 chance values for every pair, and no random numbers
   are needed.
4. Significance. Chance values differ between pairs for two reasons. They
   grow with the number of events: two nodes with 700 events each meet by
   chance far more often than two nodes with 100, even after the division by
   sqrt(n_i n_j). And they depend on the season: northern nodes have most of
   their events in winter, so two northern nodes meet by chance more often
   than a northern and a southern node, whose events peak in opposite
   seasons. One threshold for all pairs would let through chance links in the
   first case and miss real links in the second. The pairs are therefore
   divided by the latitude band of source and target (north of 20 N, 20 S to
   20 N, south of 20 S; nine combinations), and within each combination into
   ten groups of equal size by sqrt(n_i n_j). In each of the 90 groups the
   threshold is the value that 0.1% of its chance values exceed. A link is
   significant when its q is above the threshold of its group.

Nodes with fewer than 42 events (two per year) take no part. They cannot give
a reliable link, and they stay in the network without links.

All arrays of pairs use the order of the tested nodes: row = source i,
column = target j.
"""
import numpy as np
import pandas as pd
import xarray as xr

from src.era5 import PROCESSED
from src.events import STEP_HOURS

# Every number of the link step is defined here once. `src/network.py` and the pipeline
# steps import these names and keep no copies (`tests/test_constants.py` checks it).
MAX_LAG_DAYS = 14           # longest delay, about the time swell needs to cross the Pacific
STEPS_PER_DAY = 24 // STEP_HOURS    # 4: the ERA5 time step of 6 hours, from src/events.py
MIN_LAG_STEPS = 1           # shortest delay: 6 hours; delay 0 is not a direction
TOLERANCE_STEPS = 1         # the count is summed over the delay and one step on either side
MIN_EVENTS = 42             # events a node needs to take part (two per year)
SHIFT_YEARS = tuple(range(1, 21))   # whole-year shifts of the chance scans
STEPS_PER_YEAR = 1461       # 365.25 days of 4 steps, so a shift keeps the date within a day
SIG_PCT = 99.9              # percentile of the chance values that a link must exceed
N_GROUPS = 10               # groups of pairs by event number within each band combination
BAND_LIMIT_DEG = 20.0       # latitude bands for the thresholds: north, tropics, south
BANDS = ("north", "tropics", "south")

LINK_FILE = PROCESSED / "links.nc"


def max_lag_steps():
    """Longest delay of the scan in time steps (56)."""
    return MAX_LAG_DAYS * STEPS_PER_DAY


def lag_scan(source, target, max_lag=None, min_lag=MIN_LAG_STEPS, tol=TOLERANCE_STEPS, return_window=False):
    """
    Best delay and link measure for every ordered pair source i -> target j.

    `source` and `target` are time x node tables of 0 and 1 with the same
    nodes in the same order. For each delay from `min_lag` to `max_lag` the
    counts C(tau - tol) ... C(tau + tol) are summed and divided by
    sqrt(n_i n_j). Counts at delays below `min_lag` or above `max_lag` are
    never used, so the windows at the two ends hold only the delays inside
    the range. Returns the largest measure q and the travel time in time
    steps, as two node x node arrays, and with `return_window` also the
    centre of the best window. The diagonal (a node with itself) is set to 0.

    The travel time is the single delay with the largest count inside the
    best window. The window alone would not fix it: an exact delay of 8 steps
    gives the same q in the windows around 7, 8 and 9. When windows tie, the
    shortest is taken; inside a window, a tie goes to the centre. The window
    centre and the travel time can differ by up to `tol` steps; the direction
    filter needs the window, because it must use the events that q counted.

    The scan itself does not limit q. When a node has two events inside one
    window of 2 tol + 1 steps, an event of the other node meets both, and q
    can pass 1. The event rule rules this out: two events of a node are at
    least 36 h apart (`MIN_EVENT_SPACING_STEPS` in `src/events.py`) and a
    window spans 18 h, so each event is counted at most once per window and
    q <= 1. `pipeline/05_build_links.py` checks this on the real events.
    """
    max_lag = max_lag_steps() if max_lag is None else max_lag
    src = np.asarray(source, np.float32)
    tgt = np.asarray(target, np.float32)
    T, N = src.shape
    n_src, n_tgt = src.sum(0), tgt.sum(0)
    norm = np.sqrt(np.outer(n_src, n_tgt))
    norm[norm == 0] = np.inf

    def count(lag):
        if lag < min_lag or lag > max_lag or lag >= T:
            return np.zeros((N, N), np.float32)
        return src[:T - lag].T @ tgt[lag:]

    # inside a window, the centre is checked first, then the shorter and the longer neighbours
    order = [tol] + [tol + s * d for d in range(1, tol + 1) for s in (-1, 1)]
    window = [count(lag) for lag in range(min_lag - tol, min_lag + tol + 1)]
    best_q = np.zeros((N, N), np.float32)
    best_lag = np.zeros((N, N), np.int16)
    best_window = np.zeros((N, N), np.int16)
    for lag in range(min_lag, max_lag + 1):
        q = sum(window) / norm
        better = q > best_q
        if better.any():
            peak = np.argmax(np.stack([window[k] for k in order]), axis=0)
            best_q[better] = q[better]
            best_lag[better] = (lag - tol + np.asarray(order)[peak])[better]
            best_window[better] = lag
        window = window[1:] + [count(lag + tol + 1)]
    for a in (best_q, best_lag, best_window):
        np.fill_diagonal(a, 0)
    if return_window:
        return best_q, best_lag, best_window
    return best_q, best_lag


def shift_years(events, years, steps_per_year=STEPS_PER_YEAR):
    """
    Move a time x node table forward by whole years, around the circle.

    Events at the end of the period wrap to its start. The calendar date
    stays within a day, so the season of every event is kept.
    """
    return np.roll(events, years * steps_per_year, axis=0)


def shift_days(events, days, steps_per_day=STEPS_PER_DAY):
    """
    Move a time x node table by a number of days (backward if negative), around the circle.

    Used by the check of the chance model in `pipeline/05b_check_null.py`: a
    shift by one or two months keeps every event in its own year and near
    its season, where a shift by whole years keeps the season exactly and
    changes the year.
    """
    return np.roll(events, int(round(days * steps_per_day)), axis=0)


def latitude_band(latitude, limit=BAND_LIMIT_DEG):
    """Band of each node: 0 north of `limit` N, 1 between, 2 south of `limit` S."""
    lat = np.asarray(latitude, float)
    return np.where(lat > limit, 0, np.where(lat < -limit, 2, 1)).astype(np.int8)


def pair_groups(n_events, latitude=None, n_groups=N_GROUPS):
    """
    Group the ordered pairs for the thresholds.

    Without `latitude`, the pairs are divided by sqrt(n_i n_j) into
    `n_groups` groups of equal size. With `latitude`, they are first divided
    by the latitude bands of source and target (nine combinations), and each
    combination into `n_groups` groups by sqrt(n_i n_j). Pairs in one group
    have similar event numbers and similar seasons, so they share a threshold.

    Returns a node x node array of group numbers (the diagonal is -1) and the
    limits of sqrt(n_i n_j) per band combination, as an array of
    combinations x (n_groups + 1). Group number = combination * n_groups +
    group within the combination, with combination = 3 * band(source) +
    band(target).
    """
    n = np.asarray(n_events, float)
    g = np.sqrt(np.outer(n, n))
    off = ~np.eye(len(n), dtype=bool)
    if latitude is None:
        combo = np.zeros(g.shape, np.int16)
        n_combos = 1
    else:
        band = latitude_band(latitude)
        combo = (3 * band[:, None] + band[None, :]).astype(np.int16)
        n_combos = 9
    groups = np.full(g.shape, -1, np.int16)
    edges = np.full((n_combos, n_groups + 1), np.nan)
    for c in range(n_combos):
        sel = off & (combo == c)
        if not sel.any():
            continue
        edges[c] = np.quantile(g[sel], np.linspace(0, 1, n_groups + 1))
        within = np.clip(np.searchsorted(edges[c, 1:-1], g[sel], side="right"), 0, n_groups - 1)
        groups[sel] = c * n_groups + within
    return groups, edges


class ChanceTail:
    """
    Keeps the largest chance values of every group, enough to find its threshold.

    The 20 shifted scans give about 300 million chance values. Only the top
    0.1% decide the threshold, so each group keeps just its largest values
    and the memory stays small. The result is exact: the same threshold as
    sorting all values.

    The values are kept per scan. This allows a held-out check of the
    thresholds without scanning again (`leave_one_out`): the threshold of a
    group is found from all scans but one, and the values of the scan left
    out are counted against it. A threshold tested on the values it was made
    from passes by construction; this test does not.

    `extra` multiplies the number of values kept per scan. More than 1 is
    only needed to count values above thresholds that are lower than the
    ones of this object (`count_above`).
    """

    def __init__(self, groups, n_scans, pct=SIG_PCT, extra=1):
        flat = groups.ravel()
        self.n_groups = int(flat.max()) + 1
        valid = np.flatnonzero(flat >= 0)
        self.order = valid[np.argsort(flat[valid], kind="stable")]       # pair positions, sorted by group
        self.bounds = np.searchsorted(flat[self.order], np.arange(self.n_groups + 1))
        self.pct = pct
        self.pairs = np.diff(self.bounds).astype(np.int64)               # pairs per group
        self.sizes = [int(n) * n_scans for n in self.pairs]
        self.keep = [self._rank(size) for size in self.sizes]
        self.stored = [k * extra for k in self.keep]
        self.tops = [[] for _ in self.sizes]                             # per group: one array per scan

    def _rank(self, size):
        """Rank, from the top, of the threshold among `size` values: the smallest of the top (100 - pct)%."""
        return int(np.floor(size * (100 - self.pct) / 100)) + 1

    @staticmethod
    def _kth_largest(values, k):
        """The k-th largest value, or the smallest when there are fewer than k."""
        if values.size > k:
            return np.partition(values, values.size - k)[values.size - k]
        return values.min()

    def add(self, q):
        """Add the chance values of one scan (a node x node array)."""
        values_sorted = q.ravel()[self.order]
        for g, k in enumerate(self.stored):
            values = values_sorted[self.bounds[g]:self.bounds[g + 1]]
            if values.size > k:
                values = np.partition(values, values.size - k)[values.size - k:]
            self.tops[g].append(np.array(values, np.float32))

    def thresholds(self):
        """
        Per group, the smallest value among the top 0.1% of the chance values.

        A link needs a q above this value. At most 0.1% of the chance values
        of its group lie above it. A group without pairs gets infinity.
        """
        out = np.full(self.n_groups, np.inf, np.float32)
        for g, top in enumerate(self.tops):
            if top and self.pairs[g]:
                out[g] = self._kth_largest(np.concatenate(top), self.keep[g])
        return out

    def leave_one_out(self):
        """
        Thresholds of every group with one scan left out, for each scan in turn.

        Returns an array of scans x groups: row s holds the thresholds found
        from all scans except scan s. They are exact, because the largest
        values of all scans together lie among the largest values of each scan.
        """
        n_scans = len(self.tops[0]) if self.tops else 0
        out = np.full((n_scans, self.n_groups), np.inf, np.float32)
        for g, top in enumerate(self.tops):
            if not self.pairs[g] or n_scans < 2:
                continue
            k = self._rank(int(self.pairs[g]) * (n_scans - 1))
            for s in range(n_scans):
                out[s, g] = self._kth_largest(np.concatenate(top[:s] + top[s + 1:]), k)
        return out

    def count_above(self, thresholds):
        """
        Number of chance values above the thresholds, per scan and group.

        `thresholds` has one value per group, or one row per scan (as from
        `leave_one_out`). Returns the counts (scans x groups) and an array of
        the same shape that is False where a count is only a lower limit:
        only the largest values of a scan are kept, and when even the
        smallest kept value lies above the threshold, more values may do so.
        """
        n_scans = len(self.tops[0]) if self.tops else 0
        thr = np.broadcast_to(np.asarray(thresholds, np.float32), (n_scans, self.n_groups))
        counts = np.zeros((n_scans, self.n_groups), np.int64)
        exact = np.ones((n_scans, self.n_groups), bool)
        for g, top in enumerate(self.tops):
            for s, values in enumerate(top):
                counts[s, g] = int((values > thr[s, g]).sum())
                exact[s, g] = values.size == self.pairs[g] or values.size == 0 or values.min() <= thr[s, g]
        return counts, exact


def significance(q, groups, thresholds):
    """True where q is above the threshold of the pair's group (never on the diagonal)."""
    out = np.zeros(q.shape, bool)
    off = groups >= 0
    out[off] = q[off] > thresholds[groups[off]]
    return out


def links_table(q, lag, significant, node_ids, groups, thresholds, window=None):
    """
    List the significant links: source and target node id, measure, travel time,
    centre of the best window and the threshold used.
    """
    i, j = np.nonzero(significant)
    table = pd.DataFrame({
        "source": node_ids[i],
        "target": node_ids[j],
        "q": q[i, j],
        "lag_steps": lag[i, j].astype(np.int16),
        "lag_h": lag[i, j].astype(np.int32) * STEP_HOURS,
        "window_steps": (window if window is not None else lag)[i, j].astype(np.int16),
        "group": groups[i, j],
        "threshold": thresholds[groups[i, j]],
    })
    return table


def write_links(links, tested_nodes, thresholds, edges, path=LINK_FILE, attrs=None):
    """Save the significant links, the tested nodes and the thresholds per group as one NetCDF file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = xr.Dataset(
        {name: ("link", links[name].to_numpy()) for name in links.columns},
        coords={"tested_node": tested_nodes, "pair_group": np.arange(len(thresholds))},
    )
    ds["threshold_per_group"] = ("pair_group", thresholds)
    ds["group_limits"] = (("band_combination", "group_limit"), np.atleast_2d(edges))
    ds.attrs.update({
        "max_lag_days": MAX_LAG_DAYS, "min_lag_steps": MIN_LAG_STEPS, "tolerance_steps": TOLERANCE_STEPS,
        "min_events": MIN_EVENTS, "shift_years": ",".join(str(y) for y in SHIFT_YEARS),
        "steps_per_year": STEPS_PER_YEAR, "sig_pct": SIG_PCT, "n_groups": N_GROUPS,
        "band_limit_deg": BAND_LIMIT_DEG,
        "band_combination": "3 * band(source) + band(target), band 0 north, 1 tropics, 2 south",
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
