"""
Extension, not part of the swell network: the direction of the far-source candidates, from single swells.

The far-source extension (`src/arrivals.py`) finds nodes whose swell events
are followed by long-period arrivals at a coast. It could not check whether
the swell of these arrivals comes from the direction of the source, because
the mean swell direction of ERA5 mixes all swell at a cell. ERA5 also splits
the swell into up to three single swells, each with its own height, mean
period and mean direction (`pipeline/01b_download_partitions.py`). The first
is the highest and the third the lowest.

The filter asks for every candidate how often the swell came from its side,
within 45 degrees of the bearing to the source as in the network, over the
arrivals that the candidate counted. A candidate passes when this holds for
more than half of them. Two rules say which swell has to come from there:

1. Any swell. One of the three swells is enough. This is the rule that was
   agreed on before the data was read. It turned out to be no test: at
   Hawaii and California some swell comes from the south almost all the time,
   so the rule keeps a source whether the arrival belongs to it or not.
2. The swell of the arrival. An arrival is a jump of the peak wave period, so
   it belongs to one of the three swells: the one whose mean period is
   closest to the peak period. Only this swell counts. This is the filter.

`usual_share` gives the comparison that shows the difference: how often the
rule holds at any time step of the same calendar months. A rule that holds as
often without an arrival says nothing about the arrival.
"""
import numpy as np
import xarray as xr

from src.era5 import DATA, PROJECT_YEARS
from src.network import DIRECTION_TOL_DEG, angle_diff_deg

PARTITION_DIR = DATA / "era5_partitions" / "full"
HALVES = ("H1", "H2")       # January to June, July to December
MIN_SWELL_M = 0.1           # lower swells do not count: ERA5 stores a missing one as 0 and many tiny ones
MIN_SHARE = 0.5             # a candidate passes when more than this share of its arrivals comes from its side


def partition_files(years=PROJECT_YEARS, folder=PARTITION_DIR, halves=HALVES):
    """Paths of the half-year files in the order of time."""
    return [folder / f"era5_partitions_{year}_{half}.nc" for year in years for half in halves]


def load_swells(latitude, longitude, years=PROJECT_YEARS, folder=PARTITION_DIR, halves=HALVES):
    """
    Height, mean period and direction of the three swells at a few positions.

    `latitude` and `longitude` are cell centres of the grid. Returns the time
    stamps and three arrays of time x positions x 3. A swell below
    `MIN_SWELL_M` is set to NaN in all three, so it never counts.
    `halves` selects the half years, for reading one file at a time.
    """
    at = {"latitude": xr.DataArray(np.asarray(latitude), dims="place"),
          "longitude": xr.DataArray(np.asarray(longitude), dims="place")}
    times, parts = [], {"swh": [], "mwp": [], "mwd": []}
    for path in partition_files(years, folder, halves):
        with xr.open_dataset(path) as ds:
            times.append(ds.valid_time.values)
            for name, values in parts.items():
                values.append(np.stack([ds[f"{name}{k}"].sel(at).values for k in (1, 2, 3)], axis=-1))
    height, period, direction = (np.concatenate(v).astype(np.float32) for v in parts.values())
    return np.concatenate(times), *drop_low(height, period, direction)


def drop_low(height, period, direction, min_height=MIN_SWELL_M):
    """Set the swells below `min_height` to NaN in all three arrays."""
    low = ~(height >= min_height)
    return tuple(np.where(low, np.nan, a) for a in (height, period, direction))


def swell_of_arrival(period, peak_period):
    """
    Which of the three swells the peak wave period belongs to.

    `period` is time x 3, `peak_period` one value per time step. Returns the
    column of the swell whose mean period is closest to the peak period, and
    -1 where there is no swell or no peak period.
    """
    gap = np.abs(period - np.asarray(peak_period)[:, None])
    known = np.isfinite(gap).any(1)
    return np.where(known, np.where(np.isfinite(gap), gap, np.inf).argmin(1), -1)


def any_swell_from(direction, bearings, tol_deg=DIRECTION_TOL_DEG):
    """
    True where one of the three swells comes from within `tol_deg` of a bearing.

    `direction` is time x 3, `bearings` one value per source. Returns an
    array of time x sources. A missing swell never counts.
    """
    with np.errstate(invalid="ignore"):
        return (angle_diff_deg(direction[:, :, None], np.asarray(bearings)[None, None, :]) <= tol_deg).any(1)


def one_swell_from(direction, which, bearings, tol_deg=DIRECTION_TOL_DEG):
    """The same for one swell per time step, given by its column `which` (-1 for none)."""
    chosen = np.where(which >= 0, direction[np.arange(len(which)), which], np.nan)
    return any_swell_from(chosen[:, None], bearings, tol_deg)


def share_at(holds, steps, hit):
    """
    Share of the arrivals of each source at which a rule holds.

    `holds` is time x sources, `steps` the time steps of the arrivals and
    `hit` arrivals x sources, True for the arrivals that a source counted
    (`src.slices.matches`).
    """
    return (holds[steps] & hit).sum(0) / np.maximum(hit.sum(0), 1)


def usual_share(holds, months, valid, steps, hit):
    """
    Share of all time steps at which a rule holds, in the calendar months of the arrivals of each source.

    The mean over the arrivals of a source of how often the rule holds in
    their calendar month, whether something arrives or not. `valid` marks the
    time steps that can hold an arrival.
    """
    by_month = np.stack([holds[valid & (months == m)].mean(0) if (valid & (months == m)).any()
                         else np.zeros(holds.shape[1]) for m in range(1, 13)])
    return (by_month[months[steps] - 1] * hit).sum(0) / np.maximum(hit.sum(0), 1)


# ---- step 19: how much swell arrives from the north and from the south, per year --------------------------------

HALF_NAMES = ("from the north", "from the south")


def energy_by_half(height, period, direction, min_period=0.0):
    """
    Swell energy that arrives from the northern and from the southern half of the compass.

    The energy of a swell is proportional to its height squared, so the unit
    is m^2. `height`, `period` and `direction` are time x places x 3, the
    three single swells of ERA5, with NaN for a missing swell (`drop_low`).
    `direction` is where the swell comes from, clockwise from north. A swell
    comes from the north when its direction lies within 90 degrees of north
    (270 over 0 to 90), and from the south otherwise. Only swells with a mean
    period of at least `min_period` count. Returns time x places x 2: the
    summed energy from the north and from the south.
    """
    with np.errstate(invalid="ignore"):
        counts = np.isfinite(height) & (period >= min_period)
        north = np.cos(np.deg2rad(direction)) > 0
    energy = np.where(counts, height.astype(np.float64) ** 2, 0.0)
    return np.stack([(energy * north).sum(-1), (energy * ~north).sum(-1)], axis=-1)


def july_year(times):
    """The year from July to June that each time stamp lies in, named by its first calendar year."""
    times = np.asarray(times, "datetime64[ns]")
    year = times.astype("datetime64[Y]").astype(int) + 1970
    month = times.astype("datetime64[M]").astype(int) % 12 + 1
    return year - (month < 7)


N_SECTORS = 16          # compass sectors of 22.5 degrees: sector 0 starts at north, and they run clockwise
NORTH_SECTORS = tuple(k for k in range(N_SECTORS) if not N_SECTORS // 4 <= k < 3 * N_SECTORS // 4)    # 270 over 0 to 90


def month_energy(latitude, longitude, groups, years=PROJECT_YEARS, min_periods=(0.0,), folder=PARTITION_DIR):
    """
    Swell energy per calendar month and compass sector, as the mean over groups of positions.

    The half-year files are read one after the other, so that the memory
    stays small, and only once for all period limits. The energy of every
    single swell (height squared, m^2) goes into the compass sector that its
    direction falls in. For a period limit only the swells with a mean
    period of at least that limit count. `groups` lists for every group the
    rows of its positions in `latitude` and `longitude`. `years` are
    calendar years without a gap.

    Returns
    - `months`: the first day of every calendar month that was read,
    - `steps`: the number of time steps of every month,
    - `energy`: months x groups x limits x sectors. A value is the sum over
      the time steps of the month of the mean energy over the positions of
      the group. Divided by the steps it is the mean energy of the month.
    """
    years = [int(year) for year in years]
    if years != list(range(years[0], years[-1] + 1)):
        raise ValueError("The years must follow each other without a gap.")
    first = np.datetime64(f"{years[0]}-01", "M")
    n_months = 12 * len(years)
    energy = np.zeros((n_months, len(groups), len(min_periods), N_SECTORS))
    steps = np.zeros(n_months, int)
    for year in years:
        for half in HALVES:
            times, height, period, direction = load_swells(latitude, longitude, (year,), folder, halves=(half,))
            month = (np.asarray(times, "datetime64[M]") - first).astype(int)
            steps += np.bincount(month, minlength=n_months)
            square = np.where(np.isfinite(height), height.astype(np.float64) ** 2, 0.0)
            sector = (np.nan_to_num(direction) // (360 / N_SECTORS)).astype(int) % N_SECTORS
            for g, rows in enumerate(groups):
                cell = (month[:, None, None] * N_SECTORS + sector[:, rows]).ravel()
                for k, limit in enumerate(min_periods):
                    with np.errstate(invalid="ignore"):
                        counted = (square[:, rows] * (period[:, rows] >= limit)).ravel()
                    summed = np.bincount(cell, weights=counted, minlength=n_months * N_SECTORS)
                    energy[:, g, k] += summed.reshape(n_months, N_SECTORS) / len(rows)
    return first + np.arange(n_months), steps, energy


def north_south(energy):
    """
    The energy from the northern and from the southern half of the compass.

    `energy` has the compass sectors as its last dimension. They are summed
    into two values: the sectors from 270 over 0 to 90 degrees, and the
    rest. This is the same split as in `energy_by_half`.
    """
    north = np.isin(np.arange(N_SECTORS), NORTH_SECTORS)
    return np.stack([energy[..., north].sum(-1), energy[..., ~north].sum(-1)], axis=-1)


def year_means(energy, steps, months, years, calendar_months=None):
    """
    Mean energy per year from July to June, from the sums per calendar month.

    `energy` is months x anything and `steps` the time steps per month, both
    from `month_energy`. For every year the sums of its months are added and
    divided by their time steps. `years` are the first calendar years of
    the years from July to June. `calendar_months` (1 to 12) keeps only some
    months of every year, for a season. Returns years x anything.
    """
    year = july_year(months)
    number = np.asarray(months, "datetime64[M]").astype(int) % 12 + 1
    use = np.ones(len(year), bool) if calendar_months is None else np.isin(number, calendar_months)
    rows = []
    for first in years:
        chosen = use & (year == first)
        if not steps[chosen].sum():
            raise ValueError(f"No time step in the year that starts in July {first}.")
        rows.append(energy[chosen].sum(0) / steps[chosen].sum())
    return np.stack(rows)
