"""
Masks that decide which grid cells become nodes of the network.

Every cell of the ERA5 box gets exactly one category:

  0 node         ocean cell of the Pacific with a near-complete record
  1 land         the wave model never gives a value
  2 non-Pacific  water east of the Americas or inland (Gulf of Mexico,
                 Caribbean, Atlantic, Hudson Bay, Great Lakes)
  3 sea ice      water that is frozen for part of the record: the Bering
                 Sea and the Sea of Okhotsk in the north, and a few cells
                 of the row at 60 S, where the Antarctic sea ice reaches
                 the edge of the box in some winters
  4 isolated     water that passes the tests above but is not connected to
                 the main body of nodes

Only category 0 is used as a node.

The node set must be the same on every laptop, because every later step
refers to cells by their node id. The sea-ice test counts valid time steps,
so it depends on the years that are read: 2005 to 2014 and 2015 to 2025 give
different sets. The masks are therefore always built from the full project
period, 2005 to 2025, and the step stops if a year is missing. The node list
is also written to `results/02_nodes.csv`, which is committed to Git.
`load_masks` compares the local masks with that file, so a laptop with a
different node set fails loudly instead of silently numbering cells another
way.

Every water cell on the Pacific side also gets a region label: open Pacific,
marginal sea or Indian Ocean sector. The label does not decide what is a
node. It lets the analysis separate or leave out these waters later.
"""
from collections import deque

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path as Polygon

from .era5 import PROCESSED, PROJECT_YEARS, RESULTS, SWELL_VARS, missing_years, open_year

MASK_FILE = PROCESSED / "masks.nc"
NODES_FILE = RESULTS / "02_nodes.csv"

# A cell is a node when at least this share of its time steps is valid. The
# feasibility test used the same value.
MIN_VALID = 0.99

CATEGORIES = ("node", "land", "non-Pacific", "sea ice", "isolated")
NODE, LAND, NON_PACIFIC, SEA_ICE, ISOLATED = range(5)

# Eastern limit of the Pacific as (latitude, longitude in degrees east). The
# line runs over land: down the North American continent at 260 E (100 W),
# then along the mountain spine of southern Mexico and Central America to
# Panama. North of 9 N a cell at or east of the line is not Pacific. South of
# 9 N the box ends at 290 E (70 W), where the only water is Pacific.
PACIFIC_EAST_LIMIT = ((60.0, 260.0), (20.0, 260.0), (16.0, 268.0), (9.0, 277.0))

REGIONS = ("none", "open Pacific", "marginal sea", "Indian Ocean sector")
NO_REGION, OPEN_PACIFIC, MARGINAL_SEA, INDIAN_SECTOR = range(4)

# Outlines as (longitude in degrees east, latitude). They are drawn by hand
# along the island chains and coasts that enclose each water body, and they are
# only as exact as the 2 degree grid needs. Where an outline crosses land its
# exact course does not matter.
#
# Indian Ocean sector, after the limits of the International Hydrographic
# Organization: the water south of Australia up to the meridian of the south
# cape of Tasmania (147 E), and the water north-west of Australia outside the
# line from Roti to Cape Londonderry, which closes the Timor Sea.
INDIAN_SECTOR_OUTLINES = {
    "south of Australia": ((119, -30.5), (147, -30.5), (147, -61), (119, -61)),
    "north-west of Australia": ((119, -10.5), (122.8, -10.9), (126.9, -13.8), (126.9, -25), (119, -25)),
}
# Marginal seas: water bodies that an island chain or a peninsula separates
# from the open ocean, so that swell from the open Pacific reaches them only
# through straits.
MARGINAL_SEA_OUTLINES = {
    # north of the Aleutian chain, from Kamchatka to the Alaska Peninsula
    "Bering Sea": ((162, 61), (162, 56.5), (166, 55), (173, 53), (183, 52.5), (194, 54.3),
                   (198, 55.5), (203, 58.5), (203, 61)),
    # behind Kamchatka and the Kuril chain
    "Sea of Okhotsk": ((135, 61), (163, 61), (156.5, 51), (145.5, 43.3), (141.8, 45.5),
                       (141.8, 52.5), (135, 52.5)),
    # between the Asian mainland, Sakhalin and Japan
    "Sea of Japan": ((128.5, 34.5), (127, 39.5), (130, 43), (135, 46), (140, 52), (141.8, 52),
                     (141.8, 45.5), (140.5, 41.5), (139.5, 38), (136, 35.5), (131, 33.8)),
    # behind the Ryukyu chain, with the Seto Inland Sea
    "Yellow Sea and East China Sea": ((119, 41), (125, 41), (127, 35), (129, 34.9), (133, 34.9), (133, 33),
                                      (131, 33), (131, 31), (128, 26.5), (122.5, 24.5), (119, 24.5)),
    # behind Taiwan, the Philippines, Halmahera and New Guinea, closed in the
    # south-west by the line from Roti to Cape Londonderry and in the east by
    # Torres Strait: South China, Sulu, Celebes, Molucca, Banda, Flores, Savu,
    # Timor and Arafura Sea and the Gulf of Carpentaria
    "South China Sea and Indonesian seas": (
        (119, 24.5), (121, 24.5), (121, 18.6), (122.3, 18.3), (122.3, 14.3), (125.4, 12.6), (126.7, 9.5),
        (126.7, 6.2), (127, 4.3), (128.8, 2.3), (129.3, -0.3), (131.3, -0.6), (134, -3.2), (138, -5),
        (141, -7), (143, -9.2), (143, -19), (126.9, -19), (126.9, -13.8), (122.8, -10.9), (119, -10.5)),
    # between Baja California and the Mexican mainland
    "Gulf of California": ((244.5, 32.5), (248, 32.5), (254.5, 23), (250, 23)),
}


def valid_fraction(years):
    """
    Share of time steps, per cell, at which all three swell variables exist.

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


def non_pacific(lat, lon):
    """
    Mark the cells east of the Americas and inland of them.

    The ERA5 box is a rectangle, so it also holds the Gulf of Mexico, the
    Caribbean, a strip of the Atlantic, Hudson Bay and the Great Lakes. Swell
    cannot cross the continent, and these waters would add nodes and links
    that have nothing to do with the Pacific. The test is a hand-drawn line
    over land (`PACIFIC_EAST_LIMIT`): for each latitude the line gives a
    longitude, and cells at or east of it are marked.

    A line is needed because the land bridge of Central America is narrower
    than one 2 degree cell at Panama. On the grid the two oceans touch there,
    so a search for connected water cannot separate them.
    """
    line_lat = np.array([p[0] for p in PACIFIC_EAST_LIMIT])[::-1]
    line_lon = np.array([p[1] for p in PACIFIC_EAST_LIMIT])[::-1]
    limit = np.interp(lat, line_lat, line_lon)
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    return (LAT > line_lat[0]) & (LON >= limit[:, None])


def region_labels(lat, lon):
    """
    Label every cell of the grid as open Pacific, marginal sea or Indian sector.

    The western edge of the box is not open Pacific. It holds the marginal
    seas of Asia and a part of the Indian Ocean south and north-west of
    Australia. These cells stay nodes, because swell from south of Australia
    travels on into the Pacific. The label makes it possible to show them
    apart and to test whether a result depends on them.

    A cell belongs to a region when its centre lies inside one of the
    hand-drawn outlines (`INDIAN_SECTOR_OUTLINES`, `MARGINAL_SEA_OUTLINES`).
    The Indian Ocean sector is tested first. Every other cell is open Pacific.
    The Coral Sea and the Tasman Sea count as open Pacific, because they are
    open to the ocean swell.

    The function labels by position only. `build_masks` removes the label
    from land and from non-Pacific water.
    """
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    points = np.column_stack([LON.ravel(), LAT.ravel()])
    region = np.full(LAT.shape, OPEN_PACIFIC, np.int8)
    for label, outlines in ((MARGINAL_SEA, MARGINAL_SEA_OUTLINES), (INDIAN_SECTOR, INDIAN_SECTOR_OUTLINES)):
        for outline in outlines.values():
            inside = Polygon(outline).contains_points(points).reshape(LAT.shape)
            region[inside] = label
    return region


def largest_component(mask):
    """
    Keep only the largest group of connected cells in a boolean grid.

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
    """
    Classify every cell of the box and return the result as a dataset.

    The tests run in a fixed order, and the first one that applies sets the
    category: land, then non-Pacific, then sea ice, then isolated. The rest
    are nodes. Nodes are numbered from 0 in row order, from north to south and
    west to east. Every later step uses this numbering, so each group member
    gets the same node ids.

    The valid fraction depends on the years that are used, so the default is
    the full project period `PROJECT_YEARS` and every year must be on disk.
    Other years can be passed for a test, but `load_masks` rejects masks that
    were not built from the full period.
    """
    years = list(PROJECT_YEARS if years is None else years)
    missing = missing_years(years)
    if missing:
        raise FileNotFoundError(
            f"ERA5 files missing in data/era5_pacific for {', '.join(map(str, missing))}. "
            "The node set depends on the years, so the masks need all of them (see README.md)."
        )
    frac, lat, lon, steps = valid_fraction(years)
    category = np.full(frac.shape, NODE, np.int8)
    water = frac > 0
    outside = non_pacific(lat, lon)
    ice = frac < min_valid
    category[~water] = LAND
    category[water & outside] = NON_PACIFIC
    category[water & ~outside & ice] = SEA_ICE
    candidate = category == NODE
    category[candidate & ~largest_component(candidate)] = ISOLATED
    node = category == NODE
    node_id = np.full(frac.shape, -1, np.int32)
    node_id[node] = np.arange(node.sum())
    region = region_labels(lat, lon)
    region[(category == LAND) | (category == NON_PACIFIC)] = NO_REGION
    dims = ("latitude", "longitude")
    return xr.Dataset(
        {
            "valid_fraction": (dims, frac.astype(np.float32)),
            "category": (dims, category),
            "node": (dims, node.astype(np.int8)),
            "node_id": (dims, node_id),
            "region": (dims, region),
        },
        coords={"latitude": lat, "longitude": lon},
        attrs={
            "years": ",".join(str(y) for y in years),
            "time_steps": steps,
            "min_valid": min_valid,
            "categories": ",".join(f"{k}={name}" for k, name in enumerate(CATEGORIES)),
            "regions": ",".join(f"{k}={name}" for k, name in enumerate(REGIONS)),
        },
    )


def node_table(masks):
    """
    List the nodes as a table: node id, latitude, longitude and region.

    The rows are ordered by node id. This is the table in
    `results/02_nodes.csv`, which lets every group member check that they
    have the same nodes with the same ids.
    """
    node = masks.node.values == 1
    LAT, LON = np.meshgrid(masks.latitude.values, masks.longitude.values, indexing="ij")
    table = pd.DataFrame({
        "node_id": masks.node_id.values[node],
        "latitude": LAT[node],
        "longitude": LON[node],
        "region": masks.region.values[node],
    })
    return table.sort_values("node_id", ignore_index=True)


def same_nodes(first, second):
    """True when two node tables list the same cells with the same ids and regions."""
    columns = ["node_id", "latitude", "longitude", "region"]
    return first.shape == second.shape and all(
        np.allclose(first[c].to_numpy(float), second[c].to_numpy(float)) for c in columns
    )


def check_masks(masks, nodes_file=NODES_FILE):
    """
    Stop if the masks are not the project's node set.

    Two checks, both about reproducibility:
    - the masks must come from all years of `PROJECT_YEARS`, because the
      sea-ice test and with it the node ids depend on the years;
    - the node table must equal the committed `results/02_nodes.csv`, so that
      node ids mean the same cell on every laptop.
    The second check is skipped when the file does not exist yet, that is
    before step 2 has run for the first time.
    """
    expected = ",".join(str(y) for y in PROJECT_YEARS)
    if masks.attrs.get("years") != expected:
        raise ValueError(
            f"The masks were built from the years {masks.attrs.get('years')}, not from "
            f"{PROJECT_YEARS[0]} to {PROJECT_YEARS[-1]}. Rerun pipeline/02_build_masks.py with all years on disk."
        )
    if nodes_file.exists():
        committed = pd.read_csv(nodes_file)
        local = node_table(masks)
        if not same_nodes(committed, local):
            raise ValueError(
                f"The local masks give {len(local)} nodes, but {nodes_file.name} lists {len(committed)} "
                "or numbers them differently. Check that your data matches the shared copy, then rerun "
                "pipeline/02_build_masks.py."
            )


def load_masks(check=True):
    """
    Load the masks written by `pipeline/02_build_masks.py`.

    With `check`, `check_masks` makes sure that they are the project's node
    set. Every later step should load the masks this way.
    """
    if not MASK_FILE.exists():
        raise FileNotFoundError(f"{MASK_FILE.name} is missing. Run pipeline/02_build_masks.py first.")
    with xr.open_dataset(MASK_FILE) as ds:
        masks = ds.load()
    if check:
        check_masks(masks)
    return masks
