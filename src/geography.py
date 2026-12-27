"""
A network drawn from the map alone, without wave data.

This is pipeline step `17_geography_network.py`. The network of this project
rests on 21 years of wave data. For a time without data, such as one million
years ago, only the map is left. This module draws the network that somebody
would draw from the map and from what is generally known about swell. Step 17
compares it with the real network of today, the only time for which the
answer is known.

An edge goes from node A to node B when four rules hold:

1. Open water: B lies within `MAX_KM` of A, and the great circle between them
   passes the land filter of the network (`src/network.py`).
2. Storm belt: A lies more than `BELT_DEG` degrees from the equator, where the
   storms of the mid-latitudes are.
3. Equator: B lies nearer to the equator than A, because swell leaves the
   storm belts on this side.
4. East: B lies further east than A, because the storms move east and send
   their swell ahead.

There are no events, no link measure and no travel times, so an edge is there
or not and has no weight. The rules are not blind: they were written by people
who had seen the real network. The comparison is therefore a kind test of the
idea. If the rules fail today, they cannot be trusted for another time.

`score` compares two sets of edges with two shares. The share found is the
part of the real edges that the rules name. The share right is the part of the
named edges that are real. A rule that names every pair finds all and is
seldom right, so the two belong together.
"""
import numpy as np

from src.geo import gc_km
from src.network import barrier_cells, land_ok, land_on_paths_chunked

MAX_KM = 5000.0     # longest edge
BELT_DEG = 30.0     # a source lies further than this from the equator
RULES = ("open water", "+ storm belt", "+ towards the equator", "+ towards the east")


def open_water_pairs(latitude, longitude, category, grid_lat, grid_lon, max_km):
    """
    All ordered pairs of nodes within `max_km` whose great circle is open water.

    Uses the land filter of the network with its limits. The great circle is
    the same in both directions, so every pair is checked once and returned
    twice. Returns the source, the target and the distance in km of every
    ordered pair.
    """
    lat, lon = np.asarray(latitude, float), np.asarray(longitude, float)
    a, b = np.triu_indices(len(lat), 1)
    km = gc_km(lat[a], lon[a], lat[b], lon[b])
    near = km <= max_km
    a, b, km = a[near], b[near], km[near]
    land_km, _, barrier_km = land_on_paths_chunked(lat[a], lon[a], lat[b], lon[b], category, grid_lat, grid_lon,
                                                   barrier=barrier_cells(category))
    free = land_ok(land_km, barrier_km)
    a, b, km = a[free], b[free], km[free]
    return np.concatenate([a, b]), np.concatenate([b, a]), np.concatenate([km, km])


def follow_rules(sources, targets, distance_km, latitude, longitude, max_km=MAX_KM, belt_deg=BELT_DEG, n_rules=4):
    """
    True for the open-water pairs that also pass the first `n_rules` rules of the module.

    With `n_rules` = 1 only the distance counts, with 4 all rules. The
    longitudes run from 120 to 290 degrees east, so a larger number lies
    further east everywhere in the data box.
    """
    lat, lon = np.asarray(latitude, float), np.asarray(longitude, float)
    s, t = sources, targets
    rules = (np.asarray(distance_km) <= max_km, np.abs(lat[s]) > belt_deg, np.abs(lat[t]) < np.abs(lat[s]),
             lon[t] > lon[s])
    return np.logical_and.reduce(rules[:n_rules])


def score(named, real):
    """
    Share of the real edges that are named, and share of the named edges that are real.

    Both arguments are arrays of numbers that stand for edges or for sources
    of one coast. An empty set gives NaN for the share of which it is the
    whole.
    """
    named, real = np.unique(named), np.unique(real)
    both = np.isin(named, real).sum()
    return (float(both / len(real)) if len(real) else np.nan, float(both / len(named)) if len(named) else np.nan)
