"""
Extension: swell that arrived against swell that a storm left behind, from the wind sea.

Status: an extension, used by `pipeline/ext_wind_sea.py`. It changes nothing in
the events, the links or the network of steps 4 to 6.

The problem. A storm that moves from node i to node j gives an edge i -> j,
although no swell travelled from i to j: the storm itself raised the sea at
both nodes. Storms move as fast as swell, so the speed filter keeps such
edges. The period check of step 6 finds only the storms that move faster than
their own swell.

The idea. The sea under a storm is wind sea: waves that the local wind is
still raising. Swell is what is left when the waves have left the wind. ERA5
gives the height of the total sea `swh` and of the swell `shts`. Wave heights
add up as energies, so the height of the wind sea is

    wind sea = sqrt(swh^2 - shts^2).

A storm was at a node when its wind sea was unusually high there: above the
95th percentile of its calendar month, the same limit as in the event rule
(`storm_steps`).

At the peak of an event the wind sea is always low, because the event rule
picks the time steps with the highest swell, and the swell of a storm is
highest when the wind has dropped. So the question is asked for the time
before the peak (`storm_before`): was a storm at the node in the 48 hours
before the swell peaked? If yes, the event is a local event: the swell is
most likely what this storm left behind. If no, the swell arrived from
somewhere else.

An edge i -> j counted certain events of node j (step 6 matches them). The
share of local events among them is the `storm_share` of the edge. An edge
fails the wind-sea check when more than half of its counted target events are
local (`windsea_ok`). Such an edge is more likely the track of a storm than
the path of swell.

Sources. The wave model of ECMWF calls wind sea "those wave components that
are subject to wind forcing" and the rest of the spectrum swell, and computes
each height from its own part of the spectrum (IFS Documentation Cy41r2, Part
VII, Section 6.1). The two parts make up the whole spectrum, so the energies
add up; the documentation does not write the formula for the heights.
Björkqvist et al. (2021, Ocean Science 17, 1815-1829, Eq. 6) write it for a
wave model with the same rule. They also describe what this check rests on:
"locally generated wind waves turn in to swell when the wind speed decays or
the wind turns", so the swell of a wave model holds old wind sea of a storm
that was at the place. The energy share of the swell is from Semedo et al.
(2011, Journal of Climate 24, 1461-1479). The rule for a local event and the
check of the edges are our own steps and have no published source.

Limits. The sum of the energies holds in the spectrum of the model. Our files
are on a grid of 2 degrees, and heights that were interpolated or averaged no
longer add up exactly. The files hold no wind-sea height of ERA5 to compare
with. A local storm before the peak does not prove that the swell is local:
swell from far away can arrive while a storm is passing. And the 2025 file has
no `swh`, so the events of 2025 have no value. The check therefore gives a
flag and not a filter, like the period check.
"""
import numpy as np
import pandas as pd
import xarray as xr

from src.era5 import PROCESSED
from src.events import EVENT_PCT, STEP_HOURS, monthly_thresholds

TOTAL_HEIGHT_VAR = "swh"    # significant height of combined wind waves and swell, in m; missing in 2025
STORM_PCT = EVENT_PCT       # a storm: wind sea above this percentile of the node and calendar month
LOOK_BACK_STEPS = 8         # time steps before the peak of an event that are searched for a storm (8 x 6 h = 48 h)
MAX_STORM_SHARE = 0.5       # an edge fails when more than this share of its counted target events are local

WIND_SEA_FILE = PROCESSED / "wind_sea.nc"


def wind_sea_height(total_height, swell_height):
    """
    Height of the wind sea in m, from the heights of the total sea and of the swell.

    The energy of the sea is proportional to the square of its significant
    height, and the energies of wind sea and swell add up to the total. The
    stored heights are rounded, so the swell can come out a little higher
    than the total where there is no wind sea; the result is 0 there. Where
    one of the two is missing the result is NaN.
    """
    total = np.asarray(total_height, np.float32)
    swell = np.asarray(swell_height, np.float32)
    return np.sqrt(np.clip(total ** 2 - swell ** 2, 0, None))


def storm_steps(wind_sea, months, pct=STORM_PCT):
    """
    Time steps at which a storm is at a node: its wind sea is above the percentile of the calendar month.

    `wind_sea` is a time x node table and `months` the calendar month of
    every time step. Returns a table of True/False of the same shape. A
    missing value is False here; `storm_before` keeps track of the missing
    values itself.
    """
    thresholds = monthly_thresholds(wind_sea, months, pct)
    with np.errstate(invalid="ignore"):
        return wind_sea > thresholds[np.asarray(months) - 1]


def storm_before(storm, known, steps, nodes, look_back=LOOK_BACK_STEPS):
    """
    For every event: was a storm at its node at the peak or in the `look_back` time steps before it?

    `storm` and `known` are time x node tables: a storm at this step, and a
    wind-sea value exists at this step. `steps` and `nodes` give the peak step
    and the node of every event. Returns 1.0 for a local event, 0.0 for an
    event without a storm before it and NaN when a wind-sea value is missing
    in the window and no storm was seen in the rest of it. Steps before the
    start of the record count as missing.
    """
    steps, nodes = np.asarray(steps), np.asarray(nodes)
    found = np.zeros(steps.size, bool)
    complete = np.ones(steps.size, bool)
    for back in range(look_back + 1):
        t = steps - back
        inside = t >= 0
        t = np.where(inside, t, 0)
        found |= inside & storm[t, nodes]
        complete &= inside & known[t, nodes]
    return np.where(found, 1.0, np.where(complete, 0.0, np.nan))


def windsea_ok(storm_share, limit=MAX_STORM_SHARE):
    """
    True when at most the share `limit` of the counted target events of a link are local events.

    A link without a value (all its counted events lie in 2025) cannot be
    tested and passes, as in the period check.
    """
    with np.errstate(invalid="ignore"):
        return ~(np.asarray(storm_share, float) > limit)


def write_wind_sea(event_local, link_share, link_pass, node_share, path=WIND_SEA_FILE, attrs=None):
    """
    Save the result: one value per event, per significant link and per node.

    The events are in the order of `events.nc`, the links in the order of
    `network.nc` and the nodes by node id, so the values join the other
    tables by position.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    ds = xr.Dataset({
        "event_local": ("event", np.asarray(event_local, np.float32)),
        "link_storm_share": ("link", np.asarray(link_share, np.float32)),
        "link_pass_windsea": ("link", np.asarray(link_pass, bool)),
        "node_local_share": ("node", np.asarray(node_share, np.float32)),
    })
    ds.attrs.update({"storm_pct": STORM_PCT, "look_back_steps": LOOK_BACK_STEPS, "step_hours": STEP_HOURS,
                     "max_storm_share": MAX_STORM_SHARE,
                     "event_local": "1 a storm was at the node within the look-back time before the peak, 0 none"})
    ds.attrs.update(attrs or {})
    ds.to_netcdf(path, encoding={name: {"zlib": True, "complevel": 4} for name in ds.data_vars})


def load_wind_sea(path=WIND_SEA_FILE):
    """
    Load the result of `pipeline/ext_wind_sea.py`.

    Returns three things: the value per event (1 local, 0 not, NaN unknown),
    a table per significant link with `storm_share` and `pass_windsea`, and
    the share of local events per node. To get the edges of the network with
    the flag, select the same links as `load_network` does:

        links, nodes = load_network(filters=())
        links = links.join(load_wind_sea()[1])
        edges = links[links.pass_speed & links.pass_land & links.pass_direction]
    """
    if not path.exists():
        raise FileNotFoundError(f"{path.name} is missing. Run pipeline/ext_wind_sea.py first.")
    with xr.open_dataset(path) as ds:
        ds = ds.load()
    links = pd.DataFrame({"storm_share": ds.link_storm_share.values.astype(float),
                          "pass_windsea": ds.link_pass_windsea.values.astype(bool)})
    return ds.event_local.values.astype(float), links, ds.node_local_share.values.astype(float)
