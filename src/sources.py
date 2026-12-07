"""
Source maps: which cells feed a coast, how strongly and after how many days.

This is Milestone 8, pipeline step `11_source_maps.py`. It answers the
research question for single coasts.

A coast is one node of the network, the tested node nearest to a chosen
position. Its sources are the nodes with an edge to it. Every source comes
with the link measure q of the edge, which says how reliably its events are
followed by events at the coast, and with the travel time of the edge.

Only direct edges are used. Swell is not sent out again at the nodes that it
passes, so a chain of edges is not a route of swell, and the sources of the
sources are not sources of the coast.

"Source" means upstream, not storm centre. Under an active storm most wave
energy is wind sea, and an event marks swell passing a cell. The sources of
a coast are the cells that the swell crosses on its way, and the storm lies
at their far end or beyond.

The functions describe the set of sources of one coast:
- `bearing_sectors` sorts them by the compass direction in which they lie as
  seen from the coast,
- `fitted_speed` reads one swell speed from their distances and travel times,
- `footprint` compares them with all nodes that are as near to the coast,
  which shows from which directions the coast is fed and from which not.
"""
import numpy as np

from src.geo import gc_km
from src.network import bearing_deg, group_speed_km_day

# The coasts of the source maps: name, latitude, longitude in degrees east. The positions lie in the
# open water off each coast. `pipeline/06_filter_network.py` holds the same list for its figure.
COASTS = (("Hawaii (north shore)", 22.0, 202.0), ("California", 36.0, 236.0),
          ("central Chile", -34.0, 286.0), ("eastern Australia", -34.0, 152.0))

SECTORS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")      # compass sectors of 45 degrees, centred on N


def coast_node(latitude, longitude, tested, coast_lat, coast_lon):
    """Id of the tested node nearest to a position. `latitude` and `longitude` hold all nodes by node id."""
    ids = np.flatnonzero(tested)
    return int(ids[np.argmin(gc_km(latitude[ids], longitude[ids], coast_lat, coast_lon))])


def sector_of(bearing):
    """Index into `SECTORS` for a bearing in degrees clockwise from north. North covers 337.5 to 22.5 degrees."""
    return (np.floor((np.asarray(bearing, float) + 22.5) / 45.0) % 8).astype(int)


def bearing_sectors(coast_lat, coast_lon, latitude, longitude, weights=None):
    """
    Share of a set of nodes in each of the eight compass sectors, as seen from the coast.

    The bearing is the direction of the great circle from the coast to the
    node at the coast, which is the direction from which swell of that node
    arrives. With `weights` every node counts with its weight, for example
    the link measure of its edge to the coast. Returns eight shares that add
    up to 1, in the order of `SECTORS`.
    """
    sector = sector_of(bearing_deg(coast_lat, coast_lon, latitude, longitude))
    w = np.ones(len(sector)) if weights is None else np.asarray(weights, float)
    total = np.bincount(sector, weights=w, minlength=8)
    return total / total.sum() if total.sum() > 0 else total


def fitted_speed(distance_km, lag_days):
    """
    One speed for all sources of a coast: the slope of distance against travel time, through the origin.

    If the delays are travel times of swell, the distance of a source grows
    in proportion to its travel time, and the factor is the group speed of
    the swell. The slope of the line through the origin that fits best by
    least squares is sum(distance x time) / sum(time^2). Returns the speed in
    km per day and the share of the variation of the distance that the line
    explains (1 is a perfect line). Fewer than three sources give NaN.
    """
    d, lag = np.asarray(distance_km, float), np.asarray(lag_days, float)
    if len(d) < 3:
        return np.nan, np.nan
    speed = (d * lag).sum() / (lag ** 2).sum()
    spread = ((d - d.mean()) ** 2).sum()
    explained = 1 - ((d - speed * lag) ** 2).sum() / spread if spread > 0 else np.nan
    return float(speed), float(explained)


def period_of_speed(speed_km_day):
    """Wave period in s whose deep-water group speed g T / (4 pi) equals the speed."""
    return float(speed_km_day / group_speed_km_day(1.0))


def footprint(coast_lat, coast_lon, latitude, longitude, is_source, area, max_km):
    """
    Share of the ocean around a coast that feeds it, in all and per compass sector.

    All nodes within `max_km` of the coast are taken, with their cell areas.
    The result is the area of the sources among them divided by the area of
    all of them: first for the whole circle, then for each of the eight
    sectors. A sector with a share near 1 is one from which almost every
    cell feeds the coast, a sector with 0 one from which none does. Sectors
    without ocean get NaN. `latitude`, `longitude`, `is_source` and `area`
    hold the nodes that can be a source; the coast node itself is left out
    by its distance of 0.
    """
    d = gc_km(coast_lat, coast_lon, latitude, longitude)
    near = (d > 0) & (d <= max_km)
    sector = sector_of(bearing_deg(coast_lat, coast_lon, latitude[near], longitude[near]))
    all_area = np.bincount(sector, weights=area[near], minlength=8)
    source_area = np.bincount(sector, weights=(area * is_source)[near], minlength=8)
    with np.errstate(invalid="ignore", divide="ignore"):
        per_sector = np.where(all_area > 0, source_area / all_area, np.nan)
    whole = source_area.sum() / all_area.sum() if all_area.sum() > 0 else np.nan
    return float(whole), per_sector
