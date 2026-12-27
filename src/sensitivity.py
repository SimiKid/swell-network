"""
Sensitivity: do the answers of the report depend on the constants of the method?

Used by `pipeline/06b_sensitivity.py`. The constants of the event rule and of
the filters were chosen by judgement. Steps 4 and 6 show how the number of
events and of edges changes with them. That does not tell whether the answers
change: a network with twice as many edges can still say that swell runs
towards the equator. This module builds the whole network again with one
constant changed and measures the answers themselves.

- `event_rule_links` repeats step 5 for another set of events: the link scan,
  the 20 chance scans and the 90 thresholds. The thresholds are found again
  for every variant, because more events also give more matches by chance.
- `link_values` computes for every significant link the values that the
  filters of step 6 look at, and `select_edges` applies the filters.
- `flow_shares`, `coast_answers` and `winter_share` read the answers from the
  edges: the direction of the flow, the sources of each coast and the season
  of its events.

The rules themselves are not written again here. They come from
`src/events.py`, `src/links.py` and `src/network.py`, so a variant with the
constants of the report gives exactly the network of the report. The pipeline
step checks this.
"""
import numpy as np
import pandas as pd

from src import links as L
from src import network as W
from src import sources as S
from src.geo import gc_km

BELT_LAT = -20.0            # the southern band of step 5: south of 20 S
TOP_SHARE = 0.05            # the strongest nodes by out-strength, as in step 8
WINTER_MONTHS = (10, 11, 12, 1, 2, 3)       # October to March, the slice of step 15


def largest_measure(source, target, max_lag=None, min_lag=L.MIN_LAG_STEPS, tol=L.TOLERANCE_STEPS):
    """
    The largest link measure q of every ordered pair, without the delay.

    Gives the same q as `src.links.lag_scan`. The chance scans need only this
    number, and leaving out the search for the delay makes them about twice as
    fast. The counts are whole numbers below 2^24, which float32 holds
    exactly, so the running sum over the window has no rounding error.
    """
    max_lag = L.max_lag_steps() if max_lag is None else max_lag
    src, tgt = np.asarray(source, np.float32), np.asarray(target, np.float32)
    T, N = src.shape

    def count(lag):
        if lag < min_lag or lag > max_lag or lag >= T:
            return np.zeros((N, N), np.float32)
        return src[:T - lag].T @ tgt[lag:]

    window = [count(lag) for lag in range(min_lag - tol, min_lag + tol + 1)]
    total = sum(window)
    best = total.copy()
    for lag in range(min_lag + 1, max_lag + 1):
        new = count(lag + tol)
        total += new
        total -= window.pop(0)
        window.append(new)
        np.maximum(best, total, out=best)
    norm = np.sqrt(np.outer(src.sum(0), tgt.sum(0)))
    norm[norm == 0] = np.inf
    best = (best / norm).astype(np.float32)
    np.fill_diagonal(best, 0)
    return best


def event_rule_links(matrix, latitude, min_events=L.MIN_EVENTS, shifts=L.SHIFT_YEARS, progress=None):
    """
    Significant links for a time x node table of events, by the rule of step 5.

    `matrix` holds all nodes and `latitude` their latitudes. Nodes with fewer
    than `min_events` events are not tested. Returns the link table of
    `src.links.links_table` and the ids of the tested nodes.
    """
    n_events = matrix.sum(0)
    tested = np.flatnonzero(n_events >= min_events)
    E = matrix[:, tested].astype(np.float32)
    q, lag, window = L.lag_scan(E, E, return_window=True)
    if q.max() > 1 + 1e-6:
        raise ValueError(f"Link measure above 1 ({q.max():.3f}): two events of one node lie inside one window.")
    groups, _ = L.pair_groups(n_events[tested], latitude=np.asarray(latitude)[tested])
    tail = L.ChanceTail(groups, n_scans=len(shifts))
    for years in shifts:
        tail.add(largest_measure(E, L.shift_years(E, years)))
        if progress:
            progress(years)
    thresholds = tail.thresholds()
    return L.links_table(q, lag, L.significance(q, groups, thresholds), tested, groups, thresholds, window), tested


def link_values(links, events, latitude, longitude, masks, n_steps):
    """
    For every significant link, the values that the filters and the period check of step 6 look at.

    Distance, length of the path over land and over barriers, difference
    between the swell direction and the bearing to the source, and the peak
    period of the counted target events.
    """
    s, t = links.source.to_numpy(), links.target.to_numpy()
    category = masks.category.values
    land_km, _, barrier_km = W.land_on_paths_chunked(
        latitude[s], longitude[s], latitude[t], longitude[t], category, masks.latitude.values,
        masks.longitude.values, barrier=W.barrier_cells(category))
    direction, _, _, means = W.matched_directions(events, s, t, links.window_steps.to_numpy().astype(int),
                                                  n_steps=n_steps, mean_of=("peak_period",))
    return pd.DataFrame({
        "source": s, "target": t, "q": links.q.to_numpy(float), "lag_steps": links.lag_steps.to_numpy(int),
        "distance_km": gc_km(latitude[s], longitude[s], latitude[t], longitude[t]),
        "land_km": land_km, "barrier_km": barrier_km,
        "direction_diff_deg": W.angle_diff_deg(direction, W.bearing_deg(latitude[t], longitude[t],
                                                                       latitude[s], longitude[s])),
        "peak_period_s": means["peak_period"],
    })


def select_edges(values, speed_range=W.SPEED_RANGE, land_tol=W.LAND_TOL_KM, barrier_tol=W.BARRIER_TOL_KM,
                 direction_tol=W.DIRECTION_TOL_DEG, period_margin=W.PERIOD_MARGIN):
    """
    The edges: links that pass the three filters of step 6 with the given limits.

    The column `strict` marks the edges that pass the period check as well.
    """
    with np.errstate(invalid="ignore"):
        keep = (W.speed_ok(values.distance_km, values.lag_steps, speed_range)
                & W.land_ok(values.land_km, values.barrier_km, land_tol, barrier_tol)
                & (values.direction_diff_deg.to_numpy() <= direction_tol))
    edges = values[keep].reset_index(drop=True)
    edges["strict"] = W.period_ok(edges.distance_km, edges.lag_steps, edges.peak_period_s, period_margin)
    return edges


def flow_shares(edges, latitude, longitude, tested):
    """
    Answer 1: the direction of the flow.

    The share of the edges whose target lies nearer to the equator than the
    source, and the share whose target lies further east, as in step 9 (edges
    along a parallel or a meridian are left out of the share they cannot
    decide). And the share of the strongest 5% of the tested nodes by
    out-strength that lie south of 20 S.
    """
    s, t = edges.source.to_numpy(), edges.target.to_numpy()
    a, b = np.abs(latitude[s]), np.abs(latitude[t])
    moves, turns = a != b, longitude[s] != longitude[t]
    strength = np.bincount(s, weights=edges.q, minlength=len(latitude))
    top = tested[np.argsort(-strength[tested], kind="stable")[:max(1, round(TOP_SHARE * len(tested)))]]
    return {"equatorward": float((b < a)[moves].mean()),
            "eastward": float((longitude[t] > longitude[s])[turns].mean()),
            "top_sources_south": float((latitude[top] < BELT_LAT).mean())}


def coast_answers(edges, node, latitude, longitude):
    """
    Answers 2 and 3 for the coast at `node`: how many sources, from which side, how far, how fast.

    `sector` is the compass sector with the largest share of the sources and
    `sector_share` that share. `across_equator` counts the sources in the
    other hemisphere. `speed_ratio` compares the speed fitted to distance and
    travel time in the strict network with the group speed of the median peak
    period, as in step 11.
    """
    mine = edges[edges.target == node]
    s = mine.source.to_numpy()
    out = {"sources": len(mine), "strict": int(mine.strict.sum()), "sector": "", "sector_share": np.nan,
           "across_equator": 0, "median_days": np.nan, "speed_ratio": np.nan}
    if not len(mine):
        return out
    share = S.bearing_sectors(latitude[node], longitude[node], latitude[s], longitude[s])
    strict = mine[mine.strict]
    speed, _ = S.fitted_speed(strict.distance_km, strict.lag_steps / L.STEPS_PER_DAY)
    out.update(sector=S.SECTORS[int(np.argmax(share))], sector_share=float(share.max()),
               across_equator=int((np.sign(latitude[s]) == -np.sign(latitude[node])).sum()),
               median_days=float(mine.lag_steps.median() / L.STEPS_PER_DAY))
    if np.isfinite(speed):
        out["speed_ratio"] = float(speed / W.group_speed_km_day(strict.peak_period_s.median()))
    return out


def winter_share(events, node):
    """Answer 4, season: share of the events of a node from October to March (0.5 is an even year)."""
    months = pd.DatetimeIndex(events.time[events.node_id == node]).month
    return float(np.isin(months, WINTER_MONTHS).mean()) if len(months) else np.nan
