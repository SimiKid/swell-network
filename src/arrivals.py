"""
Extension, not part of the swell network: far sources of a coast, from arrival events on the wave period.

This module and `pipeline/ext_far_sources.py` are a proposal. They change
nothing in the events, the links or the network of Milestones 3 to 5. The
group and the teaching assistants have to agree before the report uses them.

Why. The network misses far sources. Hawaii and California have no source in
the Southern Ocean, although swell from there reaches them every summer (see
the limitations in `report/main.tex`). The cause is the event rule, which
asks for a large swell height at the target. Swell from a storm 8,000 km away
has spread over a wide area and lost most of its height on the way, so it
rarely gives an event at the target. What it does change there is the period.
Long waves travel faster than short ones, so the longest waves of a far storm
arrive first: the peak wave period jumps to 17 s or more while the height
stays ordinary.

What. An arrival event at a target node is defined on the peak wave period
`pp1d` alone:

1. Threshold. The 95th percentile of the peak period of the node, for each
   calendar month, as for the swell height in `src/events.py`.
2. Episodes. Time steps above the threshold with at most 24 hours below it
   between them form one episode.
3. Arrival. One event per episode, at the time step with the longest period.

The sources stay the swell events of the main rule: near its source the
swell is large, and the height rule finds it. Everything after that is the
method of `src/links.py`, applied to the pairs source -> target coast: the
count of arrivals that follow source events after a delay of 6 hours to 14
days, summed over the delay and its two neighbours and divided by
sqrt(n_i n_j); chance values from the arrivals shifted by 1 to 20 whole
years; and a threshold at the 99.9th percentile of the chance values. The
thresholds are found per target, in groups of sources of the same latitude
band and with similar event numbers.

The speed filter and the land filter of `src/network.py` are applied as in
the network. The direction filter is not: the mean swell direction of ERA5
mixes all swell at a node, and a far swell of low height does not turn it.
The direction is checked afterwards with the single swells of ERA5
(`src/partitions.py`). The sources stay candidates and not edges of the
network.
"""
import numpy as np

from src.era5 import PEAK_PERIOD_VAR, PROJECT_YEARS, SWELL_VARS, open_year
from src.events import MAX_GAP_STEPS, find_episodes, monthly_thresholds, node_columns
from src.links import MIN_LAG_STEPS, TOLERANCE_STEPS, latitude_band, max_lag_steps

ARRIVAL_PCT = 95.0      # percentile of the peak wave period, per node and calendar month
SOURCE_GROUPS = 5       # groups of sources by event number within each latitude band


def period_at(masks, node_ids):
    """Peak wave period at the given nodes for all years: the time stamps and a time x node table (NaN where missing)."""
    rows, cols = node_columns(masks)
    rows, cols = rows[node_ids], cols[node_ids]
    times, parts = [], []
    for year in PROJECT_YEARS:
        ds = open_year(year, SWELL_VARS[:1], optional=(PEAK_PERIOD_VAR,))
        times.append(ds.valid_time.values)
        parts.append(ds[PEAK_PERIOD_VAR].values[:, rows, cols].astype(np.float32))
        ds.close()
    return np.concatenate(times), np.concatenate(parts)


def arrival_events(period, months, pct=ARRIVAL_PCT, max_gap=MAX_GAP_STEPS):
    """
    Arrival events of every node from its peak wave period.

    `period` is a time x node table, `months` the calendar month of every
    time step. A time step exceeds when the period lies above the node's
    `pct` percentile for the month. Exceedances with at most `max_gap` steps
    below the threshold between them form one episode, and the arrival is the
    step of the episode with the longest period. Missing values never exceed, so a year without
    the variable has no arrivals.

    Returns a time x node table that is True at the arrivals, and the
    thresholds (12 x nodes).
    """
    period = np.asarray(period, np.float32)
    thresholds = monthly_thresholds(period, months, pct)
    with np.errstate(invalid="ignore"):
        exceed = period > thresholds[months - 1]
    node, _, _, peak = find_episodes(exceed, period, max_gap)
    arrivals = np.zeros(period.shape, bool)
    arrivals[peak, node] = True
    return arrivals, thresholds


def scan(source, target, max_lag=None, min_lag=MIN_LAG_STEPS, tol=TOLERANCE_STEPS):
    """
    Link measure and travel time for every pair of a source node and a target node.

    The same measure as `src.links.lag_scan`, for two different sets of
    nodes: `source` is a time x sources table of events, `target` a
    time x targets table of arrivals. For each delay from `min_lag` to
    `max_lag` the counts of the delay and its `tol` neighbours on either
    side are summed and divided by sqrt(n_i n_j). Returns the largest
    measure q and the delay with the largest single count inside the best
    window, as two arrays of sources x targets.
    """
    max_lag = max_lag_steps() if max_lag is None else max_lag
    src = np.asarray(source, np.float32)
    tgt = np.asarray(target, np.float32)
    n_steps = src.shape[0]
    norm = np.sqrt(np.outer(src.sum(0), tgt.sum(0)))
    norm[norm == 0] = np.inf

    def count(lag):
        if lag < min_lag or lag > max_lag or lag >= n_steps:
            return np.zeros(norm.shape, np.float32)
        return src[:n_steps - lag].T @ tgt[lag:]

    # inside a window, the centre is checked first, then the shorter and the longer neighbours
    order = [tol] + [tol + s * d for d in range(1, tol + 1) for s in (-1, 1)]
    window = [count(lag) for lag in range(min_lag - tol, min_lag + tol + 1)]
    best_q = np.zeros(norm.shape, np.float32)
    best_lag = np.zeros(norm.shape, np.int16)
    for lag in range(min_lag, max_lag + 1):
        q = sum(window) / norm
        better = q > best_q
        if better.any():
            peak = np.argmax(np.stack([window[k] for k in order]), axis=0)
            best_q[better] = q[better]
            best_lag[better] = (lag - tol + np.asarray(order)[peak])[better]
        window = [*window[1:], count(lag + tol + 1)]
    return best_q, best_lag


def best_windows(source_events, target_steps):
    """
    Window centre and link measure of every source, as `scan` finds them.

    The far-source table holds the travel time and not the window, and the
    slices have to count the events of the window. The first window with the
    largest count is the best one, as in the scan.
    """
    top = max_lag_steps()
    counts = np.zeros((top + 2, source_events.shape[1]), np.int32)
    for lag in range(MIN_LAG_STEPS, top + 1):
        t = target_steps - lag
        counts[lag] = source_events[t[t >= 0]].sum(0)
    window = counts[:-2] + counts[1:-1] + counts[2:]            # row w holds the window centred on w + 1
    best = window.argmax(0)
    norm = np.sqrt(source_events.sum(0) * float(len(target_steps)))
    return best + 1, window[best, np.arange(window.shape[1])] / norm


def source_groups(n_events, latitude, n_targets, n_groups=SOURCE_GROUPS):
    """
    Group the pairs source -> target for the thresholds.

    Every target has its own arrivals and its own season, so every target
    gets its own thresholds. Within a target, the sources are divided by
    latitude band (north, tropics, south, as in `src/links.py`) and each band
    into `n_groups` groups of equal size by the number of events of the
    source. Sources in one group have similar event numbers and similar
    seasons.

    Returns an array of sources x targets with the group number of each
    pair: target * (3 * n_groups) + band * n_groups + group within the band.
    """
    n = np.asarray(n_events, float)
    band = latitude_band(latitude)
    within = np.zeros(len(n), np.int64)
    for b in range(3):
        sel = band == b
        if sel.any():
            edges = np.quantile(n[sel], np.linspace(0, 1, n_groups + 1))
            within[sel] = np.clip(np.searchsorted(edges[1:-1], n[sel], side="right"), 0, n_groups - 1)
    per_source = band.astype(np.int64) * n_groups + within
    return per_source[:, None] + np.arange(n_targets)[None, :] * (3 * n_groups)
