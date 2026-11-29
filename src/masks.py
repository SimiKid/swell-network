"""
Masks that decide which grid cells become nodes of the network.

Every cell of the ERA5 box gets exactly one category:

  0 node         ocean cell of the Pacific with a near-complete record
  1 land         the wave model never gives a value
  2 non-Pacific  water outside the Pacific (not assigned yet)
  3 sea ice      water that is frozen for part of the record
  4 isolated     water that passes the tests above but is not connected to
                 the main body of nodes

Only category 0 is used as a node.
"""
from collections import deque

import numpy as np
import xarray as xr

from .era5 import PROCESSED, SWELL_VARS, available_years, open_year

MASK_FILE = PROCESSED / "masks.nc"

# A cell is a node when at least this share of its time steps is valid. The
# feasibility test used the same value.
MIN_VALID = 0.99

CATEGORIES = ("node", "land", "non-Pacific", "sea ice", "isolated")
NODE, LAND, NON_PACIFIC, SEA_ICE, ISOLATED = range(5)


def valid_fraction(years):
    """Share of time steps, per cell, at which all three swell variables exist.

    ERA5 marks land and sea ice with NaN. Counting the valid steps per cell
    separates land (never valid), open ocean (always valid) and seasonal sea
    ice (valid only part of the year). The files are read one year at a time
    to keep the memory use small.

    Returns the fraction as a 2-D array, the latitudes, the longitudes and the
    number of time steps.
    """
    count, steps = None, 0
    for year in years:
        ds = open_year(year)
        ok = np.ones(ds[SWELL_VARS[0]].shape, bool)
        for name in SWELL_VARS:
            ok &= np.isfinite(ds[name].values)
        count = ok.sum(0) if count is None else count + ok.sum(0)
        steps += ok.shape[0]
        lat, lon = ds.latitude.values, ds.longitude.values
        ds.close()
    return count / steps, lat, lon, steps


def largest_component(mask):
    """Keep only the largest group of connected cells in a boolean grid.

    Two cells are connected when they touch at a side or a corner. A flood
    fill labels every group. Cells outside the largest group are lakes or
    enclosed bays on the Pacific side of the line. Swell from the open ocean
    cannot reach them, so they are not nodes.
    """
    seen = np.zeros(mask.shape, bool)
    best = np.zeros(mask.shape, bool)
    ny, nx = mask.shape
    for i0, j0 in zip(*np.nonzero(mask)):
        if seen[i0, j0]:
            continue
        group = [(i0, j0)]
        seen[i0, j0] = True
        queue = deque(group)
        while queue:
            i, j = queue.popleft()
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    a, b = i + di, j + dj
                    if 0 <= a < ny and 0 <= b < nx and mask[a, b] and not seen[a, b]:
                        seen[a, b] = True
                        group.append((a, b))
                        queue.append((a, b))
        if len(group) > best.sum():
            best[:] = False
            rows, cols = zip(*group)
            best[rows, cols] = True
    return best


def build_masks(years=None, min_valid=MIN_VALID):
    """Classify every cell of the box and return the result as a dataset.

    The tests run in a fixed order, and the first one that applies sets the
    category: land, then sea ice, then isolated. The rest
    are nodes. Nodes are numbered from 0 in row order, from north to south and
    west to east. Every later step uses this numbering, so each group member
    gets the same node ids.

    The valid fraction depends on the years that are used. Run this again when
    more years are downloaded.
    """
    years = available_years() if years is None else list(years)
    if not years:
        raise FileNotFoundError("no yearly ERA5 files in data/era5_pacific")
    frac, lat, lon, steps = valid_fraction(years)
    category = np.full(frac.shape, NODE, np.int8)
    water = frac > 0
    ice = frac < min_valid
    category[~water] = LAND
    category[water & ice] = SEA_ICE
    candidate = category == NODE
    category[candidate & ~largest_component(candidate)] = ISOLATED
    node = category == NODE
    node_id = np.full(frac.shape, -1, np.int32)
    node_id[node] = np.arange(node.sum())
    dims = ("latitude", "longitude")
    return xr.Dataset(
        {
            "valid_fraction": (dims, frac.astype(np.float32)),
            "category": (dims, category),
            "node": (dims, node.astype(np.int8)),
            "node_id": (dims, node_id),
        },
        coords={"latitude": lat, "longitude": lon},
        attrs={
            "years": ",".join(str(y) for y in years),
            "time_steps": steps,
            "min_valid": min_valid,
            "categories": ",".join(f"{k}={name}" for k, name in enumerate(CATEGORIES)),
        },
    )


def load_masks():
    """Load the masks written by `pipeline/02_build_masks.py`."""
    if not MASK_FILE.exists():
        raise FileNotFoundError(f"{MASK_FILE.name} is missing. Run pipeline/02_build_masks.py first.")
    with xr.open_dataset(MASK_FILE) as ds:
        return ds.load()
