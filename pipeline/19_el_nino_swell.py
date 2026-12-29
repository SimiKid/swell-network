#!/usr/bin/env python3
"""
Step 19: El Niño in depth, a second measure from the single swells of ERA5.

Steps 16 and 18 use the network: the in-strength of a node says how reliably
swell from its known sources arrives, and a source is the cell where an edge
starts. Step 18 found that the change with El Niño in the centre of the
tropics seems to come through northern sources and the change in the far east
through southern sources, but too weakly to count. This step asks the same
question with a measure that does not use the network at all.

ERA5 splits the swell at every cell into up to three single swells, each with
its own height, mean period and direction (`pipeline/01b_download_partitions.py`).
For every node of the two targets and every time step, the energy of the
single swells (height squared, in m^2) is summed separately for the swells
that come from the northern half of the compass and for those that come from
the southern half. Only swells with a mean period of at least 10 s count, the
period limit of the event rule, so that the measure looks at the same kind of
swell as the network. The mean over the nodes of a target and over the time
steps of a year from July to June gives four series of 20 years: centre from
the north, centre from the south, far east from the north, far east from the
south. Each is correlated with the RONI of November to January and tested by
shuffling the years. The methods are explained in `src/partitions.py` and
`src/elnino.py`.

What is different from step 18:
- It measures how much swell arrives, not how reliably events follow each other.
- It uses the direction at the target, not the place where an edge starts.
- It uses all time steps, not only the events.

The rule, fixed before the first run. Step 18 gives two expectations: the
energy from the north into the centre rises with the index, and the energy
from the south into the far east falls with it. The expectations count as
confirmed when both series have the expected sign and a p-value of 0.05 or
less after adjustment over these two series (Benjamini and Hochberg). The
other two series, the runs without single years and the runs with other
period limits are reported and do not decide.

Checks, added after the first run. They do not change the rule or the
verdict, and their p-values are not adjusted.
- Is the direction read the right way? The energy per calendar month must
  show the northern winter in the swell from the north and the southern
  winter in the swell from the south.
- Does a trend over the years make the correlation? The straight line over
  the years is removed from both series, and the changes from year to year
  are correlated.
- Are the years lined up with the index? The correlation must be largest
  with the index of the same year and small with the year before and after.
- Does it rest on single years or on the scale? Ranks in place of values,
  every year left out in turn, the strongest years left out, the older ONI.
- When in the year does it happen? October to March and April to September.
- Does one side rise, or all swell? The whole energy of a target and the
  share of the expected half in it, and the energy per compass sector.
- Does a measurement agree? A buoy inside a target measures the waves
  itself. Its record has gaps, so the value of a year is the mean of the
  differences to the usual value of each calendar month
  (`elnino.year_anomaly`). A buoy gives the height and the period of all
  waves and the direction of the dominant ones, so this split is coarser
  than that of ERA5.

Usage, from the repository root:
  python pipeline/19_el_nino_swell.py

Writes:
  results/19_el_nino_swell_summary.md    the rule, the verdict, the tables, the checks and the limits
  results/19_el_nino_swell.csv           the four series per year
  results/19_el_nino_swell.png           every series against the index

Needs steps 4 to 6 for the node set, the swell partitions of step 1b and the
buoy files of step 1. Runs for about 1 minute and needs about 2 GB of memory.
"""
import itertools
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import buoys as B  # noqa: E402
from src import elnino as E  # noqa: E402
from src import enso  # noqa: E402
from src import partitions as P  # noqa: E402
from src import slices as T  # noqa: E402
from src.era5 import PROJECT_YEARS, RESULTS  # noqa: E402
from src.events import MIN_PERIOD  # noqa: E402
from src.network import load_network  # noqa: E402

YEARS = E.YEARS
TARGETS = (f"Tropics, centre ({E.WEST_OF} to {E.FAR_EAST_FROM} E)", f"Tropics, far east (from {E.FAR_EAST_FROM} E)")
SHORT = ("centre", "far east")
N_HALVES = len(P.HALF_NAMES)
# the two expectations from step 18: position among the four series and expected sign
EXPECTED = ((0 * N_HALVES + 0, 1),      # into the centre from the north: rises with the index
            (1 * N_HALVES + 1, -1))     # into the far east from the south: falls with the index
ONI_PAIR = (2015, 2023)                 # left out in the checks, as in steps 16 and 18
OTHER_PERIODS = (0.0, 8.0, 12.0)        # s, period limits of the checks: all swell, shorter and longer swell
LIMITS = (MIN_PERIOD, *OTHER_PERIODS)
STREAM = {"main": 3000, "no_first": 3001, "no_second": 3002, "no_both": 3003, 0.0: 3010, 8.0: 3011, 12.0: 3012}
CHECK_STREAM = 3100                     # the checks draw their shuffles from the streams that follow this one
STRONG_FROM = 1.4                       # RONI of NDJ from which a year counts as strong, as in step 16
WINTER, SUMMER = (10, 11, 12, 1, 2, 3), (4, 5, 6, 7, 8, 9)      # calendar months of the two seasons
WIDE = 2                                # sectors of `partitions` that make one sector of the table (45 degrees)
MONTH_NAMES = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
COLOURS = ("#1f77b4", "#d62728")


def label(year):
    """A year from July to June as text, for example 2015/16."""
    return f"{year}/{(year + 1) % 100:02d}"


def test(series, index, stream):
    """
    The tests of one run.

    All four series are correlated with the index and tested with the same
    shuffles (`elnino.series_tests`). The adjustment runs over the two
    expected series only, because only they are tested: the other two are a
    description. Returns the result with `decided`, the adjusted p-values of
    the two expected series in the order of `EXPECTED`.
    """
    result = E.series_tests(series, index, rng=np.random.default_rng([E.SEED, stream]))
    result["decided"] = T.adjust(result["p"][[k for k, _ in EXPECTED]])
    return result


def one(values, index, stream):
    """
    Correlation of one series with the index, for the checks.

    Years without a value in either of the two are left out. Returns the
    correlation, its p-value from shuffling the years (`elnino.series_tests`,
    not adjusted), the number of years and the number of shuffles.
    """
    values, index = np.asarray(values, float), np.asarray(index, float)
    use = np.isfinite(values) & np.isfinite(index)
    result = E.series_tests(values[use, None], index[use], rng=np.random.default_rng([E.SEED, stream]))
    return float(result["r"][0]), float(result["p"][0]), int(use.sum()), result["n_shuffles"]


def cell(found):
    """A result of `one` as text: the correlation and, in brackets, the p-value."""
    r, p, _, n_shuffles = found
    return f"{r:+.2f} ({T.p_text(p, n_shuffles, digits=4)})"


def ranks(values):
    """The rank of every value, 1 for the smallest. Equal values share the mean of their ranks."""
    return pd.Series(values).rank().to_numpy()


def is_confirmed(result, limit=E.LIMIT):
    """The rule: both expected series have the expected sign and an adjusted p-value at or below the limit."""
    return all(np.sign(result["r"][k]) == sign and result["decided"][n] <= limit
               for n, (k, sign) in enumerate(EXPECTED))


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    missing = [path.name for path in P.partition_files(PROJECT_YEARS) if not path.exists()]
    if missing:
        sys.exit(f"Swell partitions are missing ({len(missing)} files, first {missing[0]}). Run step 1b first.")
    _, nodes = load_network()
    lat, lon, tested = nodes.latitude.to_numpy(), nodes.longitude.to_numpy(), nodes.tested.to_numpy(bool)
    index = enso.year_index(YEARS)
    if sorted(int(y) for y in YEARS[np.argsort(-enso.year_index(YEARS, enso.ONI))[:2]]) != sorted(ONI_PAIR):
        sys.exit("The two strongest El Niño years by the ONI are not the ones that the checks were written for.")

    _, centre, far_east = E.tropical_sectors(lat, lon)
    regions = [np.flatnonzero(region & tested) for region in (centre, far_east)]
    places = np.concatenate(regions)
    where = [np.arange(len(regions[0])), len(regions[0]) + np.arange(len(regions[1]))]

    # one pass over the files: months x targets x period limits x compass sectors
    months, steps, energy = P.month_energy(lat[places], lon[places], where, PROJECT_YEARS, LIMITS)
    halves = P.north_south(energy)
    year_steps = np.array([steps[P.july_year(months) == year].sum() for year in YEARS])
    print(f"Read the swell partitions: {len(places):,} nodes, {int(year_steps.sum()):,} time steps.", flush=True)

    def four(limit, calendar_months=None):
        """Years x 4: the centre from the north and from the south, then the far east."""
        chosen = halves[:, :, LIMITS.index(limit)]
        return P.year_means(chosen, steps, months, YEARS, calendar_months).reshape(len(YEARS), -1)

    series = four(MIN_PERIOD)

    # ---- the runs ----------------------------------------------------------------------------------
    first, second = ONI_PAIR
    runs = [    # key, name, years
        ("main", "All 20 years", np.ones(len(YEARS), bool)),
        ("no_first", f"Without {label(first)}", YEARS != first),
        ("no_second", f"Without {label(second)}", YEARS != second),
        ("no_both", f"Without {label(first)} and {label(second)}", ~np.isin(YEARS, ONI_PAIR)),
    ]
    results = {key: test(series[use], index[use], STREAM[key]) for key, _, use in runs}
    main_run = results["main"]
    confirmed = is_confirmed(main_run)
    other = {}
    for limit in OTHER_PERIODS:
        values = four(limit)
        other[limit] = (values, test(values, index, STREAM[limit]))

    # ---- checks, added after the first run ---------------------------------------------------------
    stream = itertools.count(CHECK_STREAM)
    before, after = enso.year_index(YEARS - 1), enso.year_index(YEARS + 1)
    oni = enso.year_index(YEARS, enso.ONI)
    calm = index < STRONG_FROM
    winter, summer = four(MIN_PERIOD, WINTER), four(MIN_PERIOD, SUMMER)

    def straight(values):
        """What is left of a series after the straight line over the years is removed."""
        return E.remainder(np.asarray(values, float)[:, None], YEARS, detrend=True)[:, 0]

    checks = [      # name, and the two series to correlate for the expected series k
        ("Straight line over the years removed from both", lambda k: (straight(series[:, k]), straight(index))),
        ("Changes from one year to the next", lambda k: (np.diff(series[:, k]), np.diff(index))),
        ("Ranks in place of values", lambda k: (ranks(series[:, k]), ranks(index))),
        (f"Without the {int((~calm).sum())} years with a RONI of {STRONG_FROM:g} or more",
         lambda k: (series[calm, k], index[calm])),
        ("With the ONI in place of the RONI", lambda k: (series[:, k], oni)),
        ("With the index of the year before", lambda k: (series[:, k], before)),
        ("With the index of the year after", lambda k: (series[:, k], after)),
        ("October to March only", lambda k: (winter[:, k], index)),
        ("April to September only", lambda k: (summer[:, k], index)),
    ]
    extra_rows = [f"| {name} | " + " | ".join(cell(one(*pair(k), next(stream))) for k, _ in EXPECTED) + " |"
                  for name, pair in checks]
    left_out = [E.leave_one_out(series[:, k], index) for k, _ in EXPECTED]
    extra_rows.append("| Every year left out in turn, smallest to largest | "
                      + " | ".join(f"{values.min():+.2f} to {values.max():+.2f}" for values in left_out) + " |")
    with_year = [np.corrcoef(values, YEARS)[0, 1] for values in (index, *(series[:, k] for k, _ in EXPECTED))]

    side_rows = []      # the whole energy of a target, and the share of the expected half in it
    for k, _ in EXPECTED:
        target, half = divmod(k, N_HALVES)
        both = series[:, target * N_HALVES:(target + 1) * N_HALVES]
        whole, share = both.sum(1), both[:, half] / both.sum(1)
        side_rows.append(f"| {SHORT[target]} | {cell(one(whole, index, next(stream)))} | {P.HALF_NAMES[half]} | "
                         f"{100 * share.mean():.0f}% | {cell(one(share, index, next(stream)))} |")

    number = np.asarray(months, "datetime64[M]").astype(int) % 12 + 1
    usual_month = np.array([halves[number == m][:, :, 0].sum(0) / steps[number == m].sum() for m in range(1, 13)])
    month_rows = [f"| {SHORT[t]} | {P.HALF_NAMES[h]} | " + " | ".join(f"{usual_month[m, t, h]:.2f}" for m in range(12))
                  + " |" for t in range(len(TARGETS)) for h in range(N_HALVES)]

    n_wide = P.N_SECTORS // WIDE
    width = 360 // n_wide
    wide = energy[:, :, 0].reshape(len(months), len(TARGETS), n_wide, WIDE).sum(-1)
    by_sector = P.year_means(wide, steps, months, YEARS)        # years x targets x sectors of 45 degrees
    sector_rows = []
    for sector in range(n_wide):
        cells = []
        for t in range(len(TARGETS)):
            values = by_sector[:, t, sector]
            cells += [f"{values.mean():.3f}", f"{100 * values.mean() / by_sector[:, t].sum(1).mean():.0f}%",
                      f"{np.corrcoef(values, index)[0, 1]:+.2f}", f"{E.slopes(values[:, None], index)[0]:+.4f}"]
        sector_rows.append(f"| {sector * width} to {(sector + 1) * width} | " + " | ".join(cells) + " |")

    buoy_rows = []      # buoys of the project inside a target: a measurement that does not depend on ERA5
    positions = B.station_positions()
    for station in B.STATIONS:
        b_lat, b_lon = positions[station][0], positions[station][1] % 360
        inside = [bool(region[0]) for region in E.tropical_sectors(np.array([b_lat]), np.array([b_lon]))[1:]]
        hourly = B.clean_station(station, direction=True)[0] if any(inside) else None
        if hourly is None:
            continue
        valid = hourly.WVHT.notna() & hourly.DPD.notna()
        long_energy = (hourly.WVHT ** 2).where(hourly.DPD >= MIN_PERIOD, 0.0)
        with_direction = valid & hourly.MWD.notna()
        north = np.cos(np.deg2rad(hourly.MWD)) > 0
        for name, values in (("all directions", long_energy.where(valid)),
                             (P.HALF_NAMES[0], long_energy.where(north, 0.0).where(with_direction)),
                             (P.HALF_NAMES[1], long_energy.where(~north, 0.0).where(with_direction))):
            per_year = E.year_anomaly(values, YEARS)
            if np.isfinite(per_year).sum() < 10:
                continue
            found = one(per_year, index, next(stream))
            buoy_rows.append(f"| {station} | {abs(b_lat):.1f} {'N' if b_lat >= 0 else 'S'}, {b_lon:.1f} E | "
                             f"{SHORT[inside.index(True)]} | {name} | {found[2]} | {cell(found)} |")
    if not buoy_rows:
        buoy_rows = ["| none | | | | | |"]

    def p_text(result, value):
        return T.p_text(value, result["n_shuffles"], digits=4)

    def parts(result, values, target):
        """Per half of one target: position, usual share and share of the change."""
        ks = [target * N_HALVES + h for h in range(N_HALVES)]
        return ks, E.shares(values[:, ks].mean(0)), E.shares(result["slope"][ks])

    # ---- summary -----------------------------------------------------------------------------------
    names = [f"{SHORT[t]} {P.HALF_NAMES[h]}" for t in range(len(TARGETS)) for h in range(N_HALVES)]
    expected = {k: n for n, (k, _) in enumerate(EXPECTED)}
    verdict = []
    for n, (k, sign) in enumerate(EXPECTED):
        target, half = divmod(k, N_HALVES)
        ks, usual, change = parts(main_run, series, target)
        total = main_run["slope"][ks].sum()
        verdict.append(
            f"- **{TARGETS[target]}:** with a higher index the swell energy {'rises' if total > 0 else 'falls'} "
            f"({total:+.4f} m^2 per unit of RONI). The energy {P.HALF_NAMES[half]} has r {main_run['r'][k]:+.2f} "
            f"(expected sign: {'yes' if np.sign(main_run['r'][k]) == sign else 'no'}), p "
            f"{p_text(main_run, main_run['p'][k])}, adjusted p {p_text(main_run, main_run['decided'][n])}. It gives "
            f"{100 * change[half]:.0f}% of the change against {100 * usual[half]:.0f}% of the usual energy.")
    met = [bool(np.sign(main_run["r"][k]) == sign and main_run["decided"][n] <= E.LIMIT)
           for n, (k, sign) in enumerate(EXPECTED)]
    short = [SHORT[k // N_HALVES] for k, _ in EXPECTED]
    if all(met):
        closing = "Both expectations are met."
    elif any(met):
        closing = (f"The rule asks for both. On its own the expectation for the {short[met.index(True)]} is met, "
                   f"and the one for the {short[met.index(False)]} is not.")
    else:
        closing = "Neither expectation is met on its own."
    rows = []
    for k in range(len(names)):
        target, half = divmod(k, N_HALVES)
        _, usual, change = parts(main_run, series, target)
        tested_here = k in expected
        rows.append(
            f"| {SHORT[target]} | {P.HALF_NAMES[half]} | {'tested' if tested_here else 'description'} | "
            f"{series[:, k].mean():.4f} | {100 * usual[half]:.0f}% | {main_run['r'][k]:+.2f} | "
            f"{p_text(main_run, main_run['p'][k])} | "
            f"{p_text(main_run, main_run['decided'][expected[k]]) if tested_here else ''} | "
            f"{main_run['slope'][k]:+.4f} | {100 * change[half]:.0f}% |")
    check_rows = []
    for k, _ in EXPECTED:
        cells = [f"{results[key]['r'][k]:+.2f} ({p_text(results[key], results[key]['decided'][expected[k]])})"
                 for key, _, _ in runs]
        check_rows.append(f"| {names[k]} | " + " | ".join(cells) + " |")
    period_rows = []
    for k, _ in EXPECTED:
        cells = [f"{main_run['r'][k]:+.2f} ({p_text(main_run, main_run['decided'][expected[k]])})"]
        cells += [f"{other[limit][1]['r'][k]:+.2f} ({p_text(other[limit][1], other[limit][1]['decided'][expected[k]])})"
                  for limit in OTHER_PERIODS]
        period_rows.append(f"| {names[k]} | " + " | ".join(cells) + " |")

    lines = [
        "# El Niño in depth: how much swell arrives from the north and from the south",
        "",
        "Question: does El Niño shift where swell arrives, and through which sources? Steps 16 and 18 answer with "
        "the network. This step answers with a second measure that does not use the network: the energy of the "
        "single swells of ERA5 at the nodes of the two targets, split by the half of the compass that the swell "
        "comes from.",
        "",
        f"Targets, as in step 18: the tested nodes of the tropics (20 S to 20 N) from {E.WEST_OF} to "
        f"{E.FAR_EAST_FROM} E ({len(regions[0]):,} nodes, centre) and from {E.FAR_EAST_FROM} E "
        f"({len(regions[1]):,} nodes, far east). For every node and time step the energy (height squared, m^2) of "
        f"the single swells with a mean period of at least {MIN_PERIOD:g} s is summed for the swells from the "
        "northern half of the compass (270 over 0 to 90 degrees) and from the southern half. Each number is the "
        f"mean over the nodes of the target and the {int(year_steps.min()):,} to {int(year_steps.max()):,} time steps "
        "of a year from July to June. The four series are correlated with the RONI of November to January. Methods: "
        "`src/partitions.py` and `src/elnino.py`.",
        "",
        "## What is different from step 18",
        "",
        "- The energy measures how much swell arrives. The in-strength measures how reliably events follow each "
        "other.",
        "- The direction is taken at the target. Step 18 takes the place where an edge starts.",
        "- All time steps count, not only the events.",
        "",
        "## The rule, fixed before the first run",
        "",
        "Step 18 gives two expectations: the energy from the north into the centre rises with the index, and the "
        "energy from the south into the far east falls with it. They count as confirmed when both series have the "
        "expected sign and a p-value of 0.05 or less after adjustment over these two series. The other two series, "
        "the runs without single years and the other period limits are reported and do not decide.",
        "",
        f"- p-values: two-sided, from {main_run['n_shuffles']:,} shuffles of the years, the same shuffles for all "
        f"series of a run. Adjusted with Benjamini and Hochberg over the two expected series. Seed {E.SEED}.",
        "",
        "## Verdict",
        "",
        ("**By the rule the two expectations are confirmed.**" if confirmed
         else "**By the rule the two expectations are not confirmed.**"),
        "",
        *verdict,
        "",
        closing,
        "",
        "The share of the change is the slope of the half divided by the sum of the two slopes of the target. The "
        "usual share is the mean energy of the half divided by that of the target. A share above 100% or below 0% "
        "means that the two halves change in opposite directions.",
        "",
        "## The four series",
        "",
        "| Target | Swell | Role | Mean energy (m^2) | Usual share | r with the RONI | p | Adjusted p | "
        "Change per unit of RONI | Share of the change |",
        "|---|---|---|---|---|---|---|---|---|---|",
        *rows,
        "",
        f"## Without {label(first)} and {label(second)}",
        "",
        "The same runs as in steps 16 and 18. Each cell holds the correlation and, in brackets, the p-value "
        "adjusted over the two expected series.",
        "",
        "| Series | " + " | ".join(name for _, name, _ in runs) + " |",
        "|---|" + "---|" * len(runs),
        *check_rows,
        "",
        "## Other period limits",
        "",
        f"The limit of {MIN_PERIOD:g} s is that of the event rule. A limit of 0 s counts all swell.",
        "",
        f"| Series | {MIN_PERIOD:g} s | " + " | ".join(f"{limit:g} s" for limit in OTHER_PERIODS) + " |",
        "|---|---|" + "---|" * len(OTHER_PERIODS),
        *period_rows,
        "",
        "## Checks, added after the first run",
        "",
        "The checks do not change the rule or the verdict. A cell holds the correlation and, in brackets, its "
        "p-value from shuffling the years. These p-values are not adjusted.",
        "",
        "### Is the direction read the right way?",
        "",
        f"Mean energy per calendar month in m^2, swells with a mean period of at least {MIN_PERIOD:g} s, "
        f"{PROJECT_YEARS[0]} to {PROJECT_YEARS[-1]}. Storms are strongest in the winter of their hemisphere. Swell "
        "from the north must therefore peak around December to February, and swell from the south around June to "
        "August.",
        "",
        "| Target | Swell | " + " | ".join(MONTH_NAMES) + " |",
        "|---|---|" + "---|" * 12,
        *month_rows,
        "",
        "### Trend, alignment, single years and season",
        "",
        f"The correlation with the calendar year is {with_year[0]:+.2f} for the index, {with_year[1]:+.2f} for the "
        f"{names[EXPECTED[0][0]]} and {with_year[2]:+.2f} for the {names[EXPECTED[1][0]]}. If the years were not "
        "lined up with the index, the correlation with the index of the year before or after would be the larger "
        "one.",
        "",
        "| Check | " + " | ".join(names[k] for k, _ in EXPECTED) + " |",
        "|---|" + "---|" * len(EXPECTED),
        *extra_rows,
        "",
        "### One side, or all swell?",
        "",
        "An expectation names one half of the compass. This table shows whether the whole swell energy of the "
        "target changes with the index, and whether the share of the expected half in it changes.",
        "",
        "| Target | Whole energy against the index | Expected half | Its usual share | Its share against the index |",
        "|---|---|---|---|---|",
        *side_rows,
        "",
        f"Energy per compass sector of {width} degrees, by the direction that the swell comes from: the mean in "
        "m^2, the share of the target, the correlation with the RONI and the change per unit of RONI. No test.",
        "",
        "| Sector (degrees) | Centre: mean | Share | r | Change | Far east: mean | Share | r | Change |",
        "|---|---|---|---|---|---|---|---|---|",
        *sector_rows,
        "",
        "### A buoy inside a target",
        "",
        "The NDBC buoys of the project that lie inside a target. A buoy measures the waves itself, so it does not "
        f"depend on ERA5. The energy is the wave height squared in the hours with a dominant period of at least "
        f"{MIN_PERIOD:g} s, and 0 in the other hours. The height includes the wind sea, and the direction is that of "
        "the dominant waves, so the split by direction is coarser than that of ERA5. A buoy has gaps: the value of a "
        "year is the mean of the differences to the usual value of each calendar month, and a year needs "
        f"{E.MIN_YEAR_MONTHS} months with at least {E.MIN_MONTH_HOURS} valid hours.",
        "",
        "| Station | Position | Target | Waves | Years | r with the RONI |",
        "|---|---|---|---|---|---|",
        *buoy_rows,
        "",
        "## Limits",
        "",
        "- The checks were added after the first run. They describe the result and are no further tests of the "
        "rule.",
        "- The two targets and the two expectations come from steps 16 and 18, which used the same 20 years. This "
        "step is a second measure on the same years, not new years.",
        "- The direction at the target says from which side the swell arrives. It does not say where the swell "
        "was made, and half a compass is a coarse split.",
        "- The split into single swells is made by the wave model of ERA5. A swell with a mean period below the "
        "limit does not count, even if part of its energy has a longer period.",
        "- The slope is a straight line through 20 years. It does not show that the change grows with the "
        "strength of El Niño.",
        f"- 20 years are few. The runs without {label(first)} and {label(second)} show how much the result rests "
        "on them.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "19_el_nino_swell_summary.md").write_text(text)
    print(text)

    table = [{"year": label(y), "roni_ndj": index[t], "target": SHORT[k // N_HALVES],
              "swell": P.HALF_NAMES[k % N_HALVES], "energy_m2": series[t, k]}
             for k in range(len(names)) for t, y in enumerate(YEARS)]
    pd.DataFrame(table).to_csv(RESULTS / "19_el_nino_swell.csv", index=False, float_format="%.5g",
                               lineterminator="\n")

    # ---- figure ------------------------------------------------------------------------------------
    fig, axes = plt.subplots(1, len(TARGETS), figsize=(13, 4.6), sharex=True)
    marked = np.isin(YEARS, ONI_PAIR)
    for target, ax in enumerate(axes):
        for h in range(N_HALVES):
            k = target * N_HALVES + h
            y = series[:, k]
            ax.scatter(index, y, s=22, color=COLOURS[h],
                       label=f"{P.HALF_NAMES[h]}: r {main_run['r'][k]:+.2f}, p {p_text(main_run, main_run['p'][k])}")
            ax.scatter(index[marked], y[marked], s=90, facecolors="none", edgecolors="black", linewidths=0.9)
            line = np.array([index.min(), index.max()])
            ax.plot(line, y.mean() + main_run["slope"][k] * (line - index.mean()), color=COLOURS[h], linewidth=1)
        ax.set_title(TARGETS[target], loc="left", fontsize=10)
        ax.set_xlabel("RONI, November to January")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, title=f"swell (circled: {label(first)} and {label(second)})", title_fontsize=8)
    axes[0].set_ylabel(f"swell energy per node, periods from {MIN_PERIOD:g} s (m$^2$)")
    fig.tight_layout()
    fig.savefig(RESULTS / "19_el_nino_swell.png", dpi=110)
    plt.close(fig)
    print("Written: results/19_el_nino_swell_summary.md, 19_el_nino_swell.csv and 19_el_nino_swell.png")


if __name__ == "__main__":
    main()
