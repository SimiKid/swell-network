"""
Swell events: the times at which a node sees unusually large, long-period swell.

The network is not built on the full swell series of each node. It is built on
events, the rare moments when a strong swell train passes the node. A storm
sends such a train across the ocean, so an event at one node is followed by
events at the nodes downstream. The link step (Milestone 4) finds the links
from these sequences.

Pipeline steps and milestones are numbered differently: this is pipeline step
`04_build_events.py` and Milestone 3.

The rule, in three steps:

1. Threshold. For every node and every calendar month, the threshold is the
   95th percentile of the swell height `shts` over all years. A separate
   threshold per node makes the rule local: 4 m is normal in the Southern
   Ocean and rare in the tropics, and both places should have events. A
   separate threshold per month removes the seasonal cycle: with one
   threshold per node almost all events would fall in the local winter, and
   all nodes of a hemisphere would look linked through the season alone.
2. Exceedance. A time step exceeds when the swell height is above the
   threshold of its month and the mean swell period `mpts` is at least 10 s.
   Short-period swell is the remnant of local wind sea. It loses its energy
   on the way and does not cross the ocean. Long-period swell travels
   thousands of kilometres, and in deep water its energy moves at
   g T / (4 pi), which is about 670 km per day at 10 s.
3. Events. Exceeding time steps that follow each other form one episode. Gaps
   of up to 24 hours (four time steps) inside an episode are bridged, so that
   one swell train whose height or period dips below the limits for a moment
   counts once and not twice. Each episode gives one event at the exceeding
   time step with the largest swell height. The event carries the height,
   period and direction at that step and the length of the episode.

The event also carries the peak wave period `pp1d` at its peak step, where the
yearly file has it (2005 to 2024). It plays no part in the rule. The mean
period `mpts` is an average over the whole swell spectrum, and the energy of
a swell train travels with the group speed of its peak period, which is
longer. Step 6 therefore compares the speed of a link with the peak period
of its events, not with the mean period.

The constants below hold the three numbers of the rule. They were chosen by
judgement (see `report/main.tex`). The feasibility study used 95 and 10 and
no gap bridging. The summary of `pipeline/04_build_events.py` shows how the
number of events changes with other values.

Nodes are the columns of every array here, in the order of their node id, so
column k is node k of `results/02_nodes.csv`.
"""
import numpy as np
import pandas as pd
import xarray as xr

from src.era5 import PEAK_PERIOD_VAR, PROCESSED, PROJECT_YEARS, SWELL_VARS, open_year

EVENT_PCT = 95.0        # percentile of the swell height, per node and calendar month
MIN_PERIOD = 10.0       # s, smallest mean swell period of an exceedance
MAX_GAP_STEPS = 4       # time steps below the limits that an episode may bridge (4 x 6 h = 24 h)
STEP_HOURS = 6          # ERA5 time step of the yearly files
# Two exceeding steps start separate episodes when more than MAX_GAP_STEPS steps lie between
# them, so two events of one node are at least this many steps apart (6 steps, 36 h). The link
# measure of `src/links.py` stays at or below 1 because of this.
MIN_EVENT_SPACING_STEPS = MAX_GAP_STEPS + 2

EVENT_FILE = PROCESSED / "events.nc"


def node_columns(masks):
    """
    Grid positions of the nodes, ordered by node id.

    Returns the row and column indices into the latitude-longitude grid. Taking
    `field[:, rows, cols]` turns a gridded field into a time x node matrix
    whose column k is node k.
    """
    node = masks.node.values == 1
    rows, cols = np.nonzero(node)
    order = np.argsort(masks.node_id.values[rows, cols], kind="stable")
    return rows[order], cols[order]


def load_node_series(masks, years=PROJECT_YEARS, variables=SWELL_VARS, optional=()):
    """
    Read the swell variables at the nodes for the given years.

    Returns the time stamps and a dictionary with one time x node matrix per
    variable, as float32. The yearly files are read one at a time and reduced
    to the nodes at once, which keeps the memory use near the size of the
    result (about 0.5 GB per variable for 2005 to 2025). `optional` variables
    are NaN in the years whose file does not have them (see `open_year`).
    """
    rows, cols = node_columns(masks)
    names = (*variables, *optional)
    times, parts = [], {name: [] for name in names}
    for year in years:
        ds = open_year(year, variables, optional)
        times.append(ds.valid_time.values)
        for name in names:
            parts[name].append(ds[name].values[:, rows, cols].astype(np.float32))
        ds.close()
    series = {name: np.concatenate(parts[name]) for name in names}
    return np.concatenate(times), series


def check_time_steps(times, step_hours=STEP_HOURS):
    """
    Stop unless the time stamps are sorted and evenly spaced.

    The episodes and the later delay scan count time steps, so a missing or
    doubled time step would shift every delay after it.
    """
    steps = np.diff(times.astype("datetime64[h]").astype(np.int64))
    if steps.size and not np.all(steps == step_hours):
        bad = np.flatnonzero(steps != step_hours)[0]
        raise ValueError(f"Time steps are not {step_hours}-hourly near {times[bad]}.")


def monthly_thresholds(height, months, pct=EVENT_PCT):
    """
    Threshold per calendar month and node: the `pct` percentile of the height.

    `months` gives the calendar month (1 to 12) of every time step. Missing
    values are ignored. A node with no valid value in a month gets NaN, and NaN
    is never exceeded. Returns an array of 12 x nodes.
    """
    thresholds = np.full((12, height.shape[1]), np.nan, np.float32)
    for month in range(1, 13):
        rows = months == month
        if not rows.any():
            continue
        values = height[rows]
        valid = np.isfinite(values).any(0)
        if valid.any():
            thresholds[month - 1, valid] = np.nanpercentile(values[:, valid], pct, axis=0)
    return thresholds


def thresholds_long_period_only(height, period, months, pct=EVENT_PCT, min_period=MIN_PERIOD):
    """
    Alternative B (not used): the percentile of the long-period heights only.

    The threshold is the `pct` percentile of the heights at time steps with a
    period of at least `min_period`. Kept to document a tested alternative:
    where long-period swell is rare, as in the northern summer, 5% of few
    values are even fewer events, so the seasonal clustering grows.
    """
    with np.errstate(invalid="ignore"):
        long_height = np.where(period >= min_period, height, np.nan)
    return monthly_thresholds(long_height, months, pct)


def thresholds_equal_share(height, period, months, pct=EVENT_PCT, min_period=MIN_PERIOD):
    """
    Alternative C (not used): as many long-period exceedances as the percentile allows in every month.

    Per node and month, the threshold is set among the long-period heights so
    that the exceeding time steps are (100 - pct)% of all time steps of that
    month, as with the height alone. Where long-period swell is present at
    fewer time steps than that, every long-period step exceeds (threshold
    -inf). Kept to document a tested alternative: it is the strongest attempt
    to give every month the same number of events with the 10 s limit.
    """
    thresholds = np.full((12, height.shape[1]), np.nan, np.float32)
    for month in range(1, 13):
        rows = months == month
        if not rows.any():
            continue
        with np.errstate(invalid="ignore"):
            long_height = np.where(period[rows] >= min_period, height[rows], -np.inf)
        long_height = np.where(np.isnan(long_height), -np.inf, long_height)
        k = int(round(rows.sum() * (100 - pct) / 100))
        ranked = -np.sort(-long_height, axis=0)          # largest first, -inf at the end
        thresholds[month - 1] = ranked[min(k, ranked.shape[0] - 1)]
    return thresholds


def exceedances(height, period, thresholds, months, min_period=MIN_PERIOD):
    """
    True where the height is above the threshold of its month and the period is long enough.

    Comparisons with missing values are False, so a missing value is never an
    exceedance.
    """
    with np.errstate(invalid="ignore"):
        return (height > thresholds[months - 1]) & (period >= min_period)


def find_episodes(exceed, height, max_gap=MAX_GAP_STEPS):
    """
    Group the exceedances of every node into episodes and find their peaks.

    Two exceeding time steps belong to the same episode when at most `max_gap`
    non-exceeding steps lie between them. The peak is the exceeding step with the
    largest height inside the episode; the bridged steps between exceedances
    are never the peak, because they fail the threshold or the period limit.

    Returns four integer arrays of equal length, one entry per episode: node
    (column), first step, last step and peak step. The episodes are sorted by
    node and then by time.
    """
    nodes, firsts, lasts, peaks = [], [], [], []
    for k in range(exceed.shape[1]):
        steps = np.flatnonzero(exceed[:, k])
        if steps.size == 0:
            continue
        breaks = np.flatnonzero(np.diff(steps) > max_gap + 1)
        first = np.concatenate(([steps[0]], steps[breaks + 1]))
        last = np.concatenate((steps[breaks], [steps[-1]]))
        # the peak is searched among the exceeding steps only: a bridged gap step
        # can be higher but fail the period limit, and must not become the event
        column = np.where(exceed[:, k], height[:, k], -np.inf)
        peak = [s + int(np.argmax(column[s:e + 1])) for s, e in zip(first, last)]
        nodes.append(np.full(first.size, k))
        firsts.append(first)
        lasts.append(last)
        peaks.append(np.asarray(peak))
    if not nodes:
        empty = np.zeros(0, int)
        return empty, empty, empty, empty
    return tuple(np.concatenate(a).astype(np.int64) for a in (nodes, firsts, lasts, peaks))


def build_events(times, series, pct=EVENT_PCT, min_period=MIN_PERIOD, max_gap=MAX_GAP_STEPS):
    """
    Apply the full rule and return the events and the thresholds.

    `series` holds the time x node matrices `shts`, `mpts` and, if present,
    `mdts` and `pp1d`. The events come as a table with one row per event:
    node id, time and step index of the peak, height, mean period, direction
    and peak period at the peak, first and last step of the episode, its
    length in hours and the number of exceeding steps in it. The rule uses
    `shts` and `mpts` only; a missing `mdts` or `pp1d` gives NaN in its
    column and the same events.
    """
    check_time_steps(times)
    months = pd.DatetimeIndex(times).month.values
    height, period = series["shts"], series["mpts"]
    thresholds = monthly_thresholds(height, months, pct)
    exceed = exceedances(height, period, thresholds, months, min_period)
    node, first, last, peak = find_episodes(exceed, height, max_gap)
    cumulative = np.vstack([np.zeros((1, exceed.shape[1]), np.int64), np.cumsum(exceed, 0)])
    missing = np.full(peak.size, np.nan, np.float32)
    direction = series["mdts"][peak, node] if "mdts" in series else missing
    peak_period = series[PEAK_PERIOD_VAR][peak, node] if PEAK_PERIOD_VAR in series else missing
    events = pd.DataFrame({
        "node_id": node,
        "time": times[peak],
        "step": peak,
        "height": height[peak, node],
        "period": period[peak, node],
        "direction": direction,
        "peak_period": peak_period,
        "first_step": first,
        "last_step": last,
        "duration_h": (last - first + 1) * STEP_HOURS,
        "n_exceeding": cumulative[last + 1, node] - cumulative[first, node],
    })
    return events, thresholds


def count_events(times, series, pct=EVENT_PCT, min_period=MIN_PERIOD, max_gap=MAX_GAP_STEPS):
    """Number of events per node for one choice of the three constants (for the sensitivity table)."""
    months = pd.DatetimeIndex(times).month.values
    thresholds = monthly_thresholds(series["shts"], months, pct)
    exceed = exceedances(series["shts"], series["mpts"], thresholds, months, min_period)
    node, _, _, _ = find_episodes(exceed, series["shts"], max_gap)
    return np.bincount(node, minlength=exceed.shape[1])


def write_events(events, thresholds, times, path=EVENT_FILE, attrs=None):
    """
    Save the events, the thresholds and the time axis as one NetCDF file.

    The time axis is stored with the events, so that `event_matrix` can rebuild
    the time x node table that the link step scans, without reading ERA5 again.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = xr.Dataset(
        {name: ("event", events[name].to_numpy()) for name in events.columns},
        coords={"month": np.arange(1, 13), "node": np.arange(thresholds.shape[1]), "step_time": times},
    )
    ds["threshold"] = (("month", "node"), thresholds)
    ds.attrs.update({
        "event_pct": EVENT_PCT, "min_period_s": MIN_PERIOD, "max_gap_steps": MAX_GAP_STEPS,
        "step_hours": STEP_HOURS, "years": ",".join(str(y) for y in PROJECT_YEARS),
    })
    ds.attrs.update(attrs or {})
    ds.to_netcdf(path)


def load_events(path=EVENT_FILE):
    """
    Load the events written by `pipeline/04_build_events.py`.

    Returns the event table (pandas), the thresholds (12 x nodes) and the time
    axis of all steps. Later steps should load the events this way.
    """
    if not path.exists():
        raise FileNotFoundError(f"{path.name} is missing. Run pipeline/04_build_events.py first.")
    with xr.open_dataset(path) as ds:
        ds = ds.load()
    columns = [name for name in ds.data_vars if ds[name].dims == ("event",)]
    events = pd.DataFrame({name: ds[name].values for name in columns})
    return events, ds.threshold.values, ds.step_time.values


def event_matrix(events, n_steps, n_nodes):
    """
    Turn the event table into a time x node table of True/False.

    Entry (t, k) is True when node k has an event peak at step t. This is the
    form in which the link step compares the event sequences of two nodes at every
    delay. For 2005 to 2025 it takes about 130 MB.
    """
    matrix = np.zeros((n_steps, n_nodes), bool)
    matrix[events["step"].to_numpy(), events["node_id"].to_numpy()] = True
    return matrix
