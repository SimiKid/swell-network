"""
Validation: the data, the events and the edges against the buoys, and the code against a simulation.

This is Milestone 10, pipeline step `14_validation.py`. The course names
three steps of a validation, and a verification of the code comes first.

0. Verification of the code (`simulate_swell`). A swell field is simulated in
   which the answer is known: storms start at one place, and their swell
   reaches a row of nodes at a fixed speed. The event rule and the link scan
   of the project are run on it, and the travel times that they find are
   compared with distance divided by speed.

1. Input validation (`agreement`). The network is built on the ERA5
   reanalysis, which is a model. The buoys measure the sea. The total wave
   height and the peak period of ERA5 at the node of a buoy are compared
   with what the buoy measured, by bias, error and correlation.

2. Validation of the events (`monthly_rank`). An event marks a large swell
   in ERA5. If it is real, the buoy at the node measures a large wave
   height at that time. The rank of the buoy value among all values of the
   same calendar month says how large: 50 is an ordinary value, 95 is one
   that only 5% of the values exceed.

3. Output validation (`lagged_correlation`, `best_lag`). An edge of the
   network between the nodes of two buoys says that swell passes the first
   buoy and reaches the second after the travel time of the edge. The buoy
   records can show the same without ERA5: the wave height at the second
   buoy is compared with the wave height at the first buoy some time
   earlier, for every delay, and the delay with the largest correlation is
   the travel time that the buoys give.
"""
import numpy as np
import pandas as pd

from src.buoys import load_buoys, to_six_hourly
from src.events import STEP_HOURS, load_events
from src.links import max_lag_steps


def agreement(model, measured):
    """
    How well a model series matches a measured series.

    Uses the time steps at which both have a value. Returns the number of
    such steps, the mean of the measurement, the bias (mean of model minus
    measurement), the root mean square error, the scatter index (the error
    divided by the mean of the measurement, so that stations with small and
    large waves compare) and the correlation coefficient.
    """
    model, measured = np.asarray(model, float), np.asarray(measured, float)
    ok = np.isfinite(model) & np.isfinite(measured)
    n = int(ok.sum())
    if n < 2:
        return {"n": n, "mean": np.nan, "bias": np.nan, "rmse": np.nan, "scatter": np.nan, "r": np.nan}
    m, o = model[ok], measured[ok]
    rmse = float(np.sqrt(np.mean((m - o) ** 2)))
    return {"n": n, "mean": float(o.mean()), "bias": float((m - o).mean()), "rmse": rmse,
            "scatter": rmse / float(o.mean()), "r": float(np.corrcoef(m, o)[0, 1])}


def monthly_rank(values, months):
    """
    Rank of every value among the values of the same calendar month, from 0 to 100.

    The rank of a value is the share of the valid values of its calendar
    month that lie below it, in percent. The event rule compares the swell
    with the values of the same month, so the check of the events does the
    same. A missing value has no rank (NaN).
    """
    values, months = np.asarray(values, float), np.asarray(months)
    rank = np.full(values.shape, np.nan)
    for month in np.unique(months):
        sel = np.flatnonzero((months == month) & np.isfinite(values))
        if sel.size:
            ordered = np.sort(values[sel])
            rank[sel] = 100.0 * np.searchsorted(ordered, values[sel], side="left") / sel.size
    return rank


def remove_season(values, months):
    """
    Subtract from every value the mean of its calendar month.

    Two buoys in the same hemisphere both have high waves in winter. Without
    this step the season alone would correlate them at every delay.
    """
    values, months = np.asarray(values, float), np.asarray(months)
    out = values.copy()
    for month in np.unique(months):
        sel = months == month
        if np.isfinite(values[sel]).any():
            out[sel] = values[sel] - np.nanmean(values[sel])
    return out


def lagged_correlation(first, second, max_lag):
    """
    Correlation of two series for every delay from -max_lag to max_lag steps.

    At delay L the value of the first series at step t is compared with the
    value of the second at step t + L. A peak at a positive delay means that
    the second series follows the first. Steps at which one of the two is
    missing are left out. Returns the delays and one correlation per delay
    (NaN when fewer than 30 pairs of values exist).
    """
    first, second = np.asarray(first, float), np.asarray(second, float)
    n = len(first)
    lags = np.arange(-max_lag, max_lag + 1)
    out = np.full(lags.size, np.nan)
    for k, lag in enumerate(lags):
        a, b = (first[:n - lag], second[lag:]) if lag >= 0 else (first[-lag:], second[:n + lag])
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() >= 30 and a[ok].std() > 0 and b[ok].std() > 0:
            out[k] = np.corrcoef(a[ok], b[ok])[0, 1]
    return lags, out


def best_lag(lags, correlation):
    """Delay with the largest correlation and that correlation; NaN when no delay has one."""
    if not np.isfinite(correlation).any():
        return np.nan, np.nan
    k = int(np.nanargmax(correlation))
    return float(lags[k]), float(correlation[k])


def pair_delays(series, max_lag):
    """
    Delay between every two series of a table, from the series alone.

    `series` maps a name to a series, for example a buoy to its wave height
    without the season (`remove_season`). For every pair the delay with the
    largest correlation is found (`best_lag`). Returns a DataFrame with one
    row per pair: `first`, `second`, `lag` in time steps, positive when the
    second series follows the first, and the correlation `r` at that delay.
    """
    names = list(series)
    rows = []
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            lag, r = best_lag(*lagged_correlation(series[first], series[second], max_lag))
            rows.append({"first": first, "second": second, "lag": lag, "r": r})
    return pd.DataFrame(rows, columns=["first", "second", "lag", "r"])


def buoy_pairs():
    """
    Delay between every two buoys of the validation, from their own records, with their nodes.

    The wave height of each buoy without its monthly mean is compared with
    that of every other buoy at every delay up to 14 days, as in step 14.
    No ERA5 data enter. Returns the table of `pair_delays` with the network
    nodes of the two buoys in `node_first` and `node_second`.
    """
    buoys = load_buoys(validation_only=True)
    stations = [str(s) for s in buoys.station.values]
    node_of = dict(zip(stations, buoys.node_id.values.astype(int)))
    _, _, step_time = load_events()
    hourly = pd.DataFrame(buoys.wvht.values.T, index=pd.DatetimeIndex(buoys.time.values), columns=stations)
    height = to_six_hourly(hourly, step_time)
    months = pd.DatetimeIndex(step_time).month.values
    pairs = pair_delays({s: remove_season(height[s].to_numpy(), months) for s in stations}, max_lag_steps())
    return pairs.assign(node_first=pairs["first"].map(node_of), node_second=pairs["second"].map(node_of))


def edges_with_the_buoys(sources, targets, pairs, n_nodes):
    """
    How many edges join the nodes of two buoys, and how many of them point the way the buoys show.

    `pairs` holds one row per pair of buoys with the node of the first and of
    the second buoy (`node_first`, `node_second`) and the delay `lag` between
    them. An edge from the first to the second node is right when the second
    buoy follows the first (`lag` above 0), and the other way round. Pairs
    whose delay is 0 show no direction and are left out. The buoys took no
    part in building any network, so this is a test from outside. Returns the
    number of edges and the number of right ones.
    """
    known = pairs[pairs.lag != 0]
    first, second = known.node_first.to_numpy(np.int64), known.node_second.to_numpy(np.int64)
    forward = known.lag.to_numpy() > 0
    edges = np.asarray(sources, np.int64) * n_nodes + np.asarray(targets, np.int64)
    there, back = np.isin(first * n_nodes + second, edges), np.isin(second * n_nodes + first, edges)
    return int(there.sum() + back.sum()), int((there & forward).sum() + (back & ~forward).sum())


def simulate_swell(distances_km, speed_km_day, rng, n_years=4, n_storms=80, period_s=14.0):
    """
    Simulated swell at a row of nodes, with a known speed.

    A storm starts at a random time at distance 0. Its swell reaches the node
    at distance d after d / speed and raises the swell height there for three
    time steps, with the largest value in the middle. The height falls with
    the distance, as real swell does, and differs from storm to storm.
    Between the storms the sea is low and has a short period, below the limit
    of the event rule. Returns the time stamps and the series `shts` and
    `mpts` (time x node), in the form that `src.events.build_events` reads.

    The arrival time is rounded to the time step of 6 hours, so a travel time
    found from the events can differ from d / speed by half a step.
    """
    distances = np.asarray(distances_km, float)
    times = pd.date_range("2005-01-01", f"{2005 + n_years - 1}-12-31 18:00", freq=f"{STEP_HOURS}h").values
    n_steps = len(times)
    height = rng.uniform(0.3, 0.6, (n_steps, distances.size)).astype(np.float32)
    period = np.full((n_steps, distances.size), 7.0, np.float32)
    travel = distances / speed_km_day * 24 / STEP_HOURS            # in time steps
    last_start = n_steps - int(np.ceil(travel.max())) - 3
    # storms are at least 12 steps apart, so that the swell of two storms never overlaps at a node
    starts = np.sort(rng.choice(last_start // 12, n_storms, replace=False)) * 12 + 1
    for start in starts:
        size = rng.uniform(3.0, 6.0)
        for k, steps in enumerate(travel):
            peak = int(round(start + steps))
            amplitude = size / (1 + distances[k] / 4000)
            height[peak - 1:peak + 2, k] = amplitude * np.array([0.7, 1.0, 0.7])
            period[peak - 1:peak + 2, k] = period_s
    return times, {"shts": height, "mpts": period}
