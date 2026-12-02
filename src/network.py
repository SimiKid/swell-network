"""
Filters and network: keep only the links that can be travelling swell.

The significance test of Milestone 4 shows that the events of two nodes are
related. It does not show that swell travelled from one to the other. A storm
that moves, or that covers several nodes at once, relates their events too.
Three physical checks remove such links. What is left is the swell network.

One kind of false link survives in part. A storm that moves from node i to
node j relates their events too, but the event at j then comes from the storm
itself, not from swell that travelled from i. Storms move at about 700 to
1,400 km per day, which is the speed of swell, so the speed filter cannot
remove such links, and the direction filter removes only part of them. The
period check below marks the links that are too fast for the swell that was
measured at their target. See the limitations in `report/main.tex`.

This is Milestone 5, pipeline step `06_filter_network.py`. It reads the links
of Milestone 4 (`src/links.py`) and the events of Milestone 3 (`src/events.py`).

1. Speed. Swell energy travels with the group speed g T / (4 pi), where T is
   the wave period. Events need a mean swell period of at least 10 s, and
   swell periods above 25 s hardly occur. So the speed of a link, its
   great-circle distance divided by its travel time, must lie between the
   group speeds of 10 s and 25 s swell: 674 and 1,686 km per day. The travel
   time is only known to one time step (6 h), so the check allows this
   tolerance on either side.

2. Land. Swell cannot cross a continent. Swell travels along great circles,
   so the path of a link is the great circle from source to target. It is
   sampled every 50 km and looked up on the grid of the masks. A link is
   removed when more than 200 km of its path lie over land cells, or more
   than 100 km over a land mass of at least three connected cells. The
   first limit keeps links along a coast, whose path may clip the corner of
   a land cell because the grid is coarse, and links past an island that
   fills one cell of 2 degrees although it is much smaller (Hawaii, Fiji).
   The second, stricter limit is for real barriers: Honshu, Baja California
   and the South Island of New Zealand are one cell wide, 150 to 200 km of
   path, and would pass the first limit. Islands smaller than a grid cell
   do not appear as land and do not block swell here. Parts of a path
   outside the data box are not known and do not block either; the link
   carries the flag `leaves_box` for them.

3. Direction. The swell at the target must come from the source. ERA5 gives
   the mean swell direction `mdts` as the direction the swell comes from, in
   degrees clockwise from north. The documentation does not state this
   clearly; `pipeline/06_filter_network.py` checks it on the data and
   reports the check in its summary. For each link, only the target events
   that the link counted are used: those that follow a source event within
   the best window of the link, never at delay 0. A node like Hawaii
   receives swell from the north and from the south, and the mean over all
   its events would mix them. The circular mean of the directions of the
   counted events must lie within 45 degrees of the bearing from the target
   to the source.

The filters delete nothing. `network.nc` holds every significant link of
step 5 with the value that each filter looked at and one flag per filter
(`pass_speed`, `pass_land`, `pass_direction`). The network is the set of
links that pass all three, and `load_network` returns it by default. Other
choices of filters, or other limits on the stored values, need no new run.

The period check is a fourth test. It is stored as the flag `pass_period`
and is not a filter of the network: the group decided to keep the links that
fail it and to mark them. The delay of a link must be long enough for the
swell that was measured at the target. Each link carries the peak wave period
of the target events that it counted, and swell of that period travels with
its group speed c_g. A link fails when it is too fast for that swell:
distance > 1.2 c_g (delay + 6 h). The 6 h are the tolerance on the travel
time, as in the speed filter. The factor 1.2 is a margin of 20%, and it is a
choice. Edges from the mid-latitudes to the tropics, where no storm track
connects the two nodes, are 13% faster than their swell in the median, and
edges between two mid-latitude nodes 32%. The margin lies between the two;
step 6 counts the edges for 10% and 30% as well. The check has one side. A
link that is too fast is what a moving storm gives. A link that is slower
than its swell is left to the lower limit of the speed filter. A link whose
counted events have no peak period (the variable is missing in 2025) cannot
be tested and passes. `load_network(strict=True)` returns the strict
network: the edges that pass the check as well. Results that rest on travel
times, such as source maps and arrival times, should be checked on it.

The network is directed and weighted. An edge i -> j means that swell from
node i reaches node j. Its weight is the link measure q, and it carries the
travel time, the distance and the speed. The speed is the distance divided by
the travel time without tolerance, so for travel times of a few time steps it
can lie outside the speed range that the filter allows with its tolerance.
The flag `short_lag` marks the links with a travel time of 12 h or less,
where the tolerance is as long as the travel time or half of it and the
speed filter says little.

Each link also carries the peak wave period of the target events that it
counted (`peak_period_s`) and `speed_ratio`: its speed divided by the group
speed of that period. A ratio of 1 means that the delay is the travel time of
the swell that was measured at the target. The speed filter cannot show
this. It only asks whether some swell between 10 s and 25 s could have made
the trip, and every link that is left passes that test by construction. The
period check uses the same two numbers with its tolerance of 6 h, so it is
not a plain limit on `speed_ratio`: at short delays a link with a ratio above
1.2 can pass. The mean swell period of the same events is kept as
`mean_period_s`; it is shorter than the peak period and is not the period
that sets the speed.
"""
from collections import deque

import numpy as np
import pandas as pd
import xarray as xr

from src.era5 import PROCESSED
from src.events import MIN_PERIOD
from src.geo import EARTH_RADIUS_KM, gc_km
# The time step, the tolerance on the travel time (one step) and the shortest delay (delay 0
# is never counted) are those of the link scan. They are imported, not repeated.
from src.links import MIN_LAG_STEPS, STEPS_PER_DAY, TOLERANCE_STEPS, max_lag_steps
from src.masks import LAND

G = 9.81                    # m/s2
MIN_PERIOD_S = MIN_PERIOD   # the period limit of the events (src/events.py): 10 s
MAX_PERIOD_S = 25.0         # longest swell period that occurs in practice
MAX_LAG_STEPS = max_lag_steps()     # longest delay of the link scan (src/links.py): 56 steps, 14 days
PATH_STEP_KM = 50.0         # spacing of the points on the great-circle path
LAND_TOL_KM = 200.0         # path length over land cells that a link may have
BARRIER_MIN_CELLS = 3       # a land mass of at least this many connected cells is a barrier
BARRIER_TOL_KM = 100.0      # path length over barriers that a link may have
DIRECTION_TOL_DEG = 45.0    # largest difference between swell direction and bearing to the source
PERIOD_MARGIN = 0.2         # period check: a link may be this much faster than swell of its peak period
# Travel times up to this many steps (12 h) are at most twice the tolerance of the speed filter.
# The filter hardly limits them: at 6 h it sets no lower limit on the distance at all.
SHORT_LAG_STEPS = 2

FILTERS = ("speed", "land", "direction")    # the three filters, in the order of the summary
CHECKS = ("period",)        # stored as a flag like the filters, applied only in the strict network
# Edge attributes of the networkx graph, besides `weight` and `cost`.
GRAPH_ATTRIBUTES = ("lag_h", "distance_km", "speed_km_day", "peak_period_s", "speed_ratio", "pass_period",
                    "short_lag", "direction_diff_deg", "direction_spread", "matched_events", "land_km")

NETWORK_FILE = PROCESSED / "network.nc"


def group_speed_km_day(period_s):
    """Deep-water group speed of swell with period T in km per day: g T / (4 pi)."""
    return G * np.asarray(period_s, float) / (4 * np.pi) * 86.4


SPEED_RANGE = (float(group_speed_km_day(MIN_PERIOD_S)), float(group_speed_km_day(MAX_PERIOD_S)))
# The range of the feasibility study, in km per day. Not the filter: step 5 uses it for a
# first check, and step 6 as one row of its sensitivity table.
FEASIBILITY_SPEED_RANGE = (500.0, 1700.0)


# ---- 1. speed ----------------------------------------------------------------------------------

def speed_ok(distance_km, lag_steps, speed_range=SPEED_RANGE, tol=TOLERANCE_STEPS):
    """
    True when the distance can be covered at a swell speed within the travel time.

    The travel time may be off by `tol` time steps, so the shortest time is
    (lag - tol) and the longest (lag + tol). The link passes when
    v_min * shortest time <= distance <= v_max * longest time.
    """
    days = np.asarray(lag_steps, float) / STEPS_PER_DAY
    tol_days = tol / STEPS_PER_DAY
    lo = speed_range[0] * np.clip(days - tol_days, 0, None)
    hi = speed_range[1] * (days + tol_days)
    d = np.asarray(distance_km, float)
    return (d >= lo) & (d <= hi)


# ---- geometry ----------------------------------------------------------------------------------

def bearing_deg(lat1, lon1, lat2, lon2):
    """
    Initial bearing of the great circle from point 1 to point 2, clockwise from north, 0 to 360.

    Seen from the target, the bearing to the source is the direction from
    which swell of that source arrives.
    """
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    x = np.sin(dl) * np.cos(p2)
    y = np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)
    return np.degrees(np.arctan2(x, y)) % 360


def angle_diff_deg(a, b):
    """Smallest difference between two directions in degrees, 0 to 180."""
    return np.abs((np.asarray(a) - np.asarray(b) + 180) % 360 - 180)


def _unit_vectors(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def path_points(lat1, lon1, lat2, lon2, step_km=PATH_STEP_KM):
    """
    Points every `step_km` along the great circles from (lat1, lon1) to (lat2, lon2).

    Works on arrays of paths. Returns the latitude, longitude (0 to 360) and
    path number of every point, and the spacing of the points of each path.
    The end points are included.
    """
    lat1, lon1, lat2, lon2 = (np.atleast_1d(np.asarray(a, float)) for a in (lat1, lon1, lat2, lon2))
    a, b = _unit_vectors(lat1, lon1), _unit_vectors(lat2, lon2)
    omega = np.arccos(np.clip((a * b).sum(-1), -1, 1))
    dist = omega * EARTH_RADIUS_KM
    n = np.maximum(np.ceil(dist / step_km).astype(int), 1) + 1          # points per path
    path = np.repeat(np.arange(len(n)), n)
    start = np.cumsum(n) - n
    f = (np.arange(n.sum()) - start[path]) / (n[path] - 1)
    w = omega[path]
    s = np.sin(w)
    safe = s > 1e-12
    wa = np.where(safe, np.sin((1 - f) * w) / np.where(safe, s, 1), 1 - f)
    wb = np.where(safe, np.sin(f * w) / np.where(safe, s, 1), f)
    p = wa[:, None] * a[path] + wb[:, None] * b[path]
    lat = np.degrees(np.arcsin(np.clip(p[:, 2] / np.linalg.norm(p, axis=1), -1, 1)))
    lon = np.degrees(np.arctan2(p[:, 1], p[:, 0])) % 360
    return lat, lon, path, dist / (n - 1)


# ---- 2. land -----------------------------------------------------------------------------------

def land_masses(category):
    """
    Number the connected land masses of the grid.

    Two land cells belong to the same land mass when they touch, also at a
    corner: a chain of islands that runs diagonally across the grid (Japan,
    New Zealand) is one barrier for swell. Returns the grid of labels (0 for
    cells that are not land, 1, 2, ... for the land masses) and the number of
    cells of each land mass (index 0 is not used).
    """
    land = np.asarray(category) == LAND
    labels = np.zeros(land.shape, np.int32)
    count = 0
    for i, j in zip(*np.nonzero(land)):
        if labels[i, j]:
            continue
        count += 1
        labels[i, j] = count
        queue = deque([(i, j)])
        while queue:
            a, b = queue.popleft()
            for x in range(max(a - 1, 0), min(a + 2, land.shape[0])):
                for y in range(max(b - 1, 0), min(b + 2, land.shape[1])):
                    if land[x, y] and not labels[x, y]:
                        labels[x, y] = count
                        queue.append((x, y))
    return labels, np.bincount(labels.ravel(), minlength=count + 1)


def barrier_cells(category, min_cells=BARRIER_MIN_CELLS):
    """
    True for the land cells that belong to a land mass of at least `min_cells` connected cells.

    These are the continents and the large islands. A single land cell, or
    two, is an island that is smaller than the 2 degree cells that stand for
    it (Hawaii, Fiji, Timor), and swell passes on either side of it.
    """
    labels, cells = land_masses(category)
    return (labels > 0) & (cells[labels] >= min_cells)


def path_cells(lat1, lon1, lat2, lon2, grid_lat, grid_lon, step_km=PATH_STEP_KM):
    """
    Grid cell of every point along the great-circle paths.

    Every point is assigned to the nearest grid cell. Returns the row and
    column of each point, whether it lies inside the grid, the number of its
    path and the spacing of the points of each path.

    A cell reaches half a grid step to either side of its centre, so the box
    starts half a step west of its first column. A point on the first
    meridian can come out of the path computation a rounding error west of
    it (119.99999999999999 E). It belongs to the first column, not to the
    far side of the globe.
    """
    lat, lon, path, spacing = path_points(lat1, lon1, lat2, lon2, step_km)
    dlat = grid_lat[0] - grid_lat[1]                  # 2 degrees, latitudes run north to south
    dlon = grid_lon[1] - grid_lon[0]
    i = np.rint((grid_lat[0] - lat) / dlat).astype(int)
    east = (lon - grid_lon[0]) % 360                  # degrees east of the first column, 0 to 360
    east = np.where(east > 360 - dlon / 2, east - 360, east)      # up to half a step west of it
    j = np.rint(east / dlon).astype(int)
    inside = (i >= 0) & (i < len(grid_lat)) & (j >= 0) & (j < len(grid_lon))
    return i, j, inside, path, spacing


def land_on_path(lat1, lon1, lat2, lon2, category, grid_lat, grid_lon, step_km=PATH_STEP_KM, barrier=None):
    """
    Length of each great-circle path over land cells, in km, and whether it leaves the data box.

    Points outside the box count as not land, and the second result marks the
    paths that have such points. With `barrier`, a grid that is True on the
    cells of the large land masses (see `barrier_cells`), the length of each
    path over those cells is returned as a third result.
    """
    i, j, inside, path, spacing = path_cells(lat1, lon1, lat2, lon2, grid_lat, grid_lon, step_km)
    n_paths = len(np.atleast_1d(lat1))

    def length_over(cells):
        over = np.zeros(i.shape, bool)
        over[inside] = cells[i[inside], j[inside]]
        return np.bincount(path, weights=over, minlength=n_paths) * spacing

    land_km = length_over(np.asarray(category) == LAND)
    leaves = np.bincount(path, weights=~inside, minlength=n_paths) > 0
    if barrier is None:
        return land_km, leaves
    return land_km, leaves, length_over(np.asarray(barrier, bool))


def land_on_paths_chunked(lat1, lon1, lat2, lon2, category, grid_lat, grid_lon, chunk=100_000, barrier=None):
    """`land_on_path` for many links, in chunks to keep the memory small."""
    out = [np.zeros(len(lat1)), np.zeros(len(lat1), bool)] + ([np.zeros(len(lat1))] if barrier is not None else [])
    for s in range(0, len(lat1), chunk):
        e = s + chunk
        part = land_on_path(lat1[s:e], lon1[s:e], lat2[s:e], lon2[s:e], category, grid_lat, grid_lon,
                            barrier=barrier)
        for full, values in zip(out, part):
            full[s:e] = values
    return tuple(out)


def main_land_mass(lat1, lon1, lat2, lon2, labels, grid_lat, grid_lon, step_km=PATH_STEP_KM):
    """
    The land mass that each great-circle path crosses for the longest stretch.

    `labels` is the grid of land-mass numbers of `land_masses`, or a part of
    it (0 on the cells that are not to be counted). Returns the number of the
    land mass per path, 0 for a path that crosses none. Used to report where
    the land filter removes links.
    """
    i, j, inside, path, _ = path_cells(lat1, lon1, lat2, lon2, grid_lat, grid_lon, step_km)
    n_paths = len(np.atleast_1d(lat1))
    n_labels = int(np.max(labels)) + 1
    on = np.zeros(i.shape, np.int64)
    on[inside] = np.asarray(labels)[i[inside], j[inside]]
    points = np.bincount(path * n_labels + on, minlength=n_paths * n_labels).reshape(n_paths, n_labels)
    points[:, 0] = 0
    return points.argmax(1)


def land_ok(land_km, barrier_km=None, land_tol=LAND_TOL_KM, barrier_tol=BARRIER_TOL_KM):
    """
    True when the path can be open water: little land on it, and less still of the large land masses.

    The path may run over land cells for `land_tol` km in all, and over
    barriers (land masses of at least three connected cells) for
    `barrier_tol` km. Without `barrier_km` only the first limit is applied.
    """
    ok = np.asarray(land_km) <= land_tol
    if barrier_km is not None:
        ok = ok & (np.asarray(barrier_km) <= barrier_tol)
    return ok


# ---- 3. direction ------------------------------------------------------------------------------

def matched_directions(events, sources, targets, windows, n_steps, tol=TOLERANCE_STEPS,
                       min_lag=MIN_LAG_STEPS, max_lag=MAX_LAG_STEPS, mean_of=()):
    """
    Swell direction at the target, from the target events that the link counted.

    For a link i -> j whose best window is centred on `windows` = w, the link
    measure counted the target events at step t that follow an event of node
    i after a delay d with w - tol <= d <= w + tol and min_lag <= d <= max_lag.
    Exactly these target events are matched here. Delay 0 never counts, so
    events of one storm over both nodes at the same time are left out, as in
    the link step. The directions of the matched events are averaged on the
    circle (as unit vectors), so that 350 and 10 degrees give 0 and not 180.

    Returns per link the mean direction in degrees, the length of the mean
    vector (1 when all matched directions agree, near 0 when they scatter)
    and the number of matched events. A missing direction affects only the
    links whose matched events include it.

    `mean_of` names further columns of the event table, for example
    `peak_period`. For each of them the mean over the matched events that
    have a value is returned as well, as a dictionary in a fourth result. A
    link whose matched events all lack the value gets NaN.
    """
    sources, targets, windows = (np.asarray(a) for a in (sources, targets, windows))
    n_nodes = int(max(events.node_id.max(), sources.max(), targets.max())) + 1
    order = np.argsort(events.node_id.to_numpy(), kind="stable")
    steps_all = events.step.to_numpy()[order]
    rad_all = np.radians(events.direction.to_numpy()[order])
    bounds = np.searchsorted(events.node_id.to_numpy()[order], np.arange(n_nodes + 1))

    sin_sum = np.zeros(len(sources))
    cos_sum = np.zeros(len(sources))
    n_matched = np.zeros(len(sources), np.int64)
    extra = {name: events[name].to_numpy(float)[order] for name in mean_of}
    extra_sum = {name: np.zeros(len(sources)) for name in mean_of}
    extra_n = {name: np.zeros(len(sources)) for name in mean_of}
    link_order = np.argsort(sources, kind="stable")
    src_bounds = np.searchsorted(sources[link_order], np.arange(n_nodes + 1))
    for i in range(n_nodes):
        rows = link_order[src_bounds[i]:src_bounds[i + 1]]
        if rows.size == 0:
            continue
        has_event = np.zeros(n_steps, bool)
        has_event[steps_all[bounds[i]:bounds[i + 1]]] = True
        tgt = targets[rows]
        counts = bounds[tgt + 1] - bounds[tgt]
        link = np.repeat(np.arange(rows.size), counts)
        idx = np.concatenate([np.arange(bounds[j], bounds[j + 1]) for j in tgt])
        centre = windows[rows][link]
        hit = np.zeros(idx.shape, bool)
        for offset in range(-tol, tol + 1):
            delay = centre + offset
            t = steps_all[idx] - delay
            ok = (delay >= min_lag) & (delay <= max_lag) & (t >= 0)
            hit[ok] |= has_event[t[ok]]
        h_link, h_idx = link[hit], idx[hit]
        sin_sum[rows] = np.bincount(h_link, weights=np.sin(rad_all[h_idx]), minlength=rows.size)
        cos_sum[rows] = np.bincount(h_link, weights=np.cos(rad_all[h_idx]), minlength=rows.size)
        n_matched[rows] = np.bincount(h_link, minlength=rows.size)
        for name, values in extra.items():
            v = values[h_idx]
            have = np.isfinite(v)
            extra_sum[name][rows] = np.bincount(h_link[have], weights=v[have], minlength=rows.size)
            extra_n[name][rows] = np.bincount(h_link[have], minlength=rows.size)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_dir = np.degrees(np.arctan2(sin_sum, cos_sum)) % 360
        length = np.hypot(sin_sum, cos_sum) / n_matched
    mean_dir[n_matched == 0] = np.nan
    length[n_matched == 0] = np.nan
    if not mean_of:
        return mean_dir, length, n_matched
    with np.errstate(invalid="ignore", divide="ignore"):
        means = {name: np.where(extra_n[name] > 0, extra_sum[name] / extra_n[name], np.nan) for name in mean_of}
    return mean_dir, length, n_matched, means


def direction_ok(mean_dir, expected, tol_deg=DIRECTION_TOL_DEG):
    """True when the swell direction lies within `tol_deg` of the bearing to the source (never for NaN)."""
    with np.errstate(invalid="ignore"):
        return angle_diff_deg(mean_dir, expected) <= tol_deg


# ---- period check ------------------------------------------------------------------------------

def period_ok(distance_km, lag_steps, peak_period_s, margin=PERIOD_MARGIN, tol=TOLERANCE_STEPS):
    """
    True when the link is not too fast for the swell that was measured at its target.

    Swell with the peak period T travels with the group speed c_g(T). The
    travel time may be off by `tol` time steps, and the link may be faster
    than the swell by the share `margin`. The link passes when
    distance <= (1 + margin) * c_g(T) * (lag + tol).

    Only links that are too fast fail, which is what a storm gives that moves
    from the source to the target. A link without a peak period (NaN) cannot
    be tested and passes.
    """
    days = (np.asarray(lag_steps, float) + tol) / STEPS_PER_DAY
    limit = (1 + margin) * group_speed_km_day(peak_period_s) * days
    with np.errstate(invalid="ignore"):
        return ~(np.asarray(distance_km, float) > limit)


# ---- storage -----------------------------------------------------------------------------------

def _compact(values):
    """Smaller number types for the file: float32 and int32. Seven digits are enough for every column."""
    values = np.asarray(values)
    if values.dtype.kind == "f":
        return values.astype(np.float32)
    if values.dtype.kind in "iu" and values.size and np.abs(values).max() <= np.iinfo(np.int32).max:
        return values.astype(np.int32)
    return values


def _full_size(values):
    """
    Back to float64 and int64 after loading.

    Small integer types overflow without a warning: a travel time in hours
    times 3,600 does not fit into 16 bits. The tables in memory therefore use
    the full-size types, whatever the file holds.
    """
    if values.dtype.kind == "f":
        return values.astype(np.float64)
    if values.dtype.kind in "iu":
        return values.astype(np.int64)
    return values


def write_network(links, nodes, path=NETWORK_FILE, attrs=None):
    """
    Save the filtered links and the nodes in one NetCDF file.

    `links` has one row per significant link of step 5, with the values that
    the filters looked at and the flags `pass_speed`, `pass_land`,
    `pass_direction` and `pass_period`. No link is left out, so every
    combination of filters can be read back (see `load_network`). `nodes`
    lists all 4,136 nodes with their position, region, event count and
    whether they were tested for links. The link table is stored in small
    number types and compressed.
    """
    missing = [f"pass_{name}" for name in FILTERS + CHECKS if f"pass_{name}" not in links.columns]
    if missing:
        raise ValueError(f"The link table has no column {', '.join(missing)}.")
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = xr.Dataset({f"link_{c}": ("link", _compact(links[c].to_numpy())) for c in links.columns})
    for c in nodes.columns:
        ds[f"node_{c}"] = ("node", nodes[c].to_numpy())
    ds.attrs.update({
        "min_period_s": MIN_PERIOD_S, "max_period_s": MAX_PERIOD_S,
        "speed_min_km_day": SPEED_RANGE[0], "speed_max_km_day": SPEED_RANGE[1],
        "tolerance_steps": TOLERANCE_STEPS, "path_step_km": PATH_STEP_KM, "land_tol_km": LAND_TOL_KM,
        "barrier_min_cells": BARRIER_MIN_CELLS, "barrier_tol_km": BARRIER_TOL_KM,
        "direction_tol_deg": DIRECTION_TOL_DEG, "direction_convention": "coming from, clockwise from north",
        "period_margin": PERIOD_MARGIN, "short_lag_steps": SHORT_LAG_STEPS,
        "network": "the links with pass_speed, pass_land and pass_direction",
        "strict_network": "the links of the network with pass_period",
        "weight": "link measure q, a strength", "cost": "-ln(q), a length for shortest paths",
    })
    ds.attrs.update(attrs or {})
    ds.to_netcdf(path, encoding={f"link_{c}": {"zlib": True, "complevel": 4} for c in links.columns})


def load_network(path=NETWORK_FILE, as_graph=False, filters=FILTERS, attributes=GRAPH_ATTRIBUTES, strict=False):
    """
    Load the network written by `pipeline/06_filter_network.py`.

    With the default arguments this is the swell network: the links that pass
    all three filters. With `strict=True` it is the strict network: the links
    must pass the period check as well, so the edges that are too fast for
    the swell measured at their target are left out. The edges of the default
    network carry the flag `pass_period`, so `edges[edges.pass_period]` is
    the same selection.

    `filters` names the filters a link must pass, out of "speed", "land" and
    "direction". `filters=()` gives every significant link of step 5, and
    `filters=("speed", "land")` the links before the direction filter. All
    columns come with the links, so other limits can be set by hand, for
    example `edges[~edges.short_lag]`.

    Returns the edge table and the node table (pandas). With `as_graph`, it
    returns a networkx DiGraph instead: every node with its attributes, and
    every edge with two weights and the columns named in `attributes`.

    - `weight` is the link measure q, a strength: larger means a stronger
      link. Use it where weights are added up as strengths: node strength,
      PageRank, modularity.
    - `cost` is -ln(q), a length: 0 for q = 1, larger for weaker links. Use
      it where weights are added up along a path. Shortest paths,
      betweenness and closeness read a weight as a distance, so with
      `weight="weight"` they would prefer the weakest links. Pass
      `weight="cost"` to them. The costs along a path add up to -ln of the
      product of its q values, so the shortest path is the chain of links
      with the largest product. With `weight="lag_h"` the shortest path is
      the fastest one.

    The graph of the full network takes about 3 s and 2.5 GB with all
    attributes; name fewer in `attributes` to save memory. Later steps should
    load the network this way.
    """
    if not path.exists():
        raise FileNotFoundError(f"{path.name} is missing. Run pipeline/06_filter_network.py first.")
    filters = tuple(filters) + tuple(name for name in CHECKS if strict and name not in filters)
    unknown = [name for name in filters if name not in FILTERS + CHECKS]
    if unknown:
        raise ValueError(f"Unknown filter: {', '.join(unknown)}. Choose from {', '.join(FILTERS + CHECKS)}.")
    with xr.open_dataset(path) as ds:
        ds = ds.load()
    if "link_source" not in ds or any(f"link_pass_{name}" not in ds for name in filters):
        raise ValueError(f"{path.name} was written by an older version of step 6. "
                         "Run pipeline/06_filter_network.py again.")
    links = pd.DataFrame({n[5:]: _full_size(ds[n].values) for n in ds.data_vars if n.startswith("link_")})
    nodes = pd.DataFrame({n[5:]: ds[n].values for n in ds.data_vars if n.startswith("node_")})
    keep = np.ones(len(links), bool)
    for name in filters:
        keep &= links[f"pass_{name}"].to_numpy(bool)
    edges = links[keep].reset_index(drop=True)
    if not as_graph:
        return edges, nodes
    import networkx as nx
    graph = nx.DiGraph()
    for row in nodes.itertuples(index=False):
        graph.add_node(int(row.node_id), **{k: v for k, v in row._asdict().items() if k != "node_id"})
    names = ["weight", "cost"] + [name for name in attributes if name in edges.columns]
    q = edges.q.to_numpy(float)
    columns = [q.tolist(), (-np.log(q)).tolist()] + [edges[name].tolist() for name in names[2:]]
    graph.add_edges_from((s, t, dict(zip(names, values))) for s, t, *values in
                         zip(edges.source.tolist(), edges.target.tolist(), *columns))
    return graph


def edge_distances(nodes, sources, targets):
    """Great-circle distance in km for node id arrays."""
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    return gc_km(lat[sources], lon[sources], lat[targets], lon[targets])
