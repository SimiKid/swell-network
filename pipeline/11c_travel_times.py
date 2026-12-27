#!/usr/bin/env python3
"""
Step 11c (optional): why the travel times are short, and a range for them.

Step 11 finds that the edges into Hawaii, California and Chile are 15% to 19%
faster than the swell measured at the same events. This step asks

- how the gap depends on the distance, in the whole network, without the
  edges that fail the period check, without those that fail the wind-sea
  check, and without both. The period check removes edges because they are
  fast, so it closes part of the gap by construction. The wind-sea check does
  not look at the speed;
- how much of the gap comes from taking the most common delay and not the mean
  delay. The mean delay needs a chance correction and is computed for the
  edges into the four coasts and into a sample of nodes, evenly spaced in the
  list of tested nodes. The method is explained in `src/traveltimes.py`;
- which range of travel times each coast has: the most common delay, the mean
  delay and the swell time for a source at the same distance, and the spread
  of the single arrivals.

Edges shorter than 1,000 km are left out of the ratios of the coasts: their
delay is a few steps of 6 hours, and one step changes the ratio by a third.

Usage, from the repository root, after steps 2 to 6 and `pipeline/ext_wind_sea.py`:
  python pipeline/11c_travel_times.py

Runs for about a minute and needs about 3 GB of memory. No random numbers.

Outputs:
  results/11c_travel_times.md       the gap by distance and check, mean and most common delay, ranges per coast
  results/11c_coast_ranges.csv      one row per coast
  results/11c_travel_times.png      the gap against the distance, and the spread of the arrivals per coast
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import sources as S  # noqa: E402
from src import traveltimes as D  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import STEP_HOURS, event_matrix, load_events  # noqa: E402
from src.network import FILTERS, load_network  # noqa: E402
from src.windsea import load_wind_sea  # noqa: E402

OUT = "11c_travel_times"
MIN_KM = 1000.0                             # shorter edges are left out of the ratios of the coasts
CLASSES = (0, 1000, 2000, 3000, 4000, 5000, 6000, np.inf)       # km
SAMPLE = 200                                # target nodes of the sample for the mean delay
EXAMPLE_KM = 3000.0                         # distance of the example range
BINS = np.arange(0.4, 1.81, 0.1)            # classes of delay / swell time
SHORT = {"Hawaii (north shore)": "Hawaii", "central Chile": "Chile"}


def add_mean_delay(edges, matrix, events_of):
    """
    The mean delay in hours of every edge of the table, target by target.

    Returns it for the window of the swell speeds and for the symmetric
    window, and the matches beyond chance.
    """
    wide, even, excess = np.full(len(edges), np.nan), np.full(len(edges), np.nan), np.zeros((len(edges), D.MAX_LAG_STEPS + 1), np.float32)
    for node, rows in edges.groupby("target").indices.items():
        part = D.excess_matches(matrix, edges.source.to_numpy()[rows], events_of[node])
        excess[rows] = part
        wide[rows] = D.mean_delay(part, D.swell_window(edges.distance_km.to_numpy()[rows])) * STEP_HOURS
        even[rows] = D.mean_delay(part, D.symmetric_window(edges.lag_steps.to_numpy()[rows])) * STEP_HOURS
    return wide, even, excess


def class_name(low, high):
    return f"{low:,} km or more" if np.isinf(high) else f"{low:,} to {high:,}"


def draw_gap(names, ratio, profiles):
    """Speed of the edges over the speed of their swell by distance, and the delays of the single arrivals."""
    with F.report_style():
        fig, axes = plt.subplots(1, 2, figsize=(F.TEXT_WIDTH, 2.35))
        centre = [500, 1500, 2500, 3500, 4500, 5500, 7000]
        for name, colour, marker in zip(names, (F.INK, F.GREEN, F.BLUE, F.VERMILION), "osD^"):
            axes[0].plot(centre, ratio[name], marker=marker, ms=4.5, mec="white", mew=0.6, color=colour,
                         label=name)
        axes[0].axhline(1, color=F.INK, lw=0.9, ls=(0, (4, 3)))
        axes[0].xaxis.set_major_formatter("{x:,.0f}")
        axes[0].set_xlabel("distance of the edge (km), last class 6,000 km or more")
        axes[0].set_ylabel("speed of the edge / speed of its swell")
        axes[0].set_title(F.lettered("a", "Speed of the edges by distance"))
        axes[0].legend()
        for (name, profile), colour, marker in zip(profiles.items(), (F.BLUE, F.PINK, F.ORANGE), "osD"):
            axes[1].plot((BINS[:-1] + BINS[1:]) / 2, 100 * profile, marker=marker, ms=4.5, mec="white", mew=0.6,
                         color=colour, label=SHORT.get(name, name))
        axes[1].axvline(1, color=F.INK, lw=0.9, ls=(0, (4, 3)))
        axes[1].set_xlabel("delay / swell time")
        axes[1].set_ylabel("share of the arrivals (%)")
        axes[1].set_title(F.lettered("b", "Arrivals at the coasts, sources from 1,000 km"))
        axes[1].legend()
        for ax in axes:
            ax.grid(axis="y")
        F.save_report_figure(fig, OUT)


def main():
    links, nodes = load_network(filters=())
    links = links.join(load_wind_sea()[1])
    edges = links[np.logical_and.reduce([links[f"pass_{f}"] for f in FILTERS])].reset_index(drop=True)
    edges["swell_h"] = D.swell_hours(edges.distance_km, edges.peak_period_s)
    events, _, times = load_events()
    matrix = event_matrix(events, len(times), len(nodes))
    events_of = {k: g.to_numpy() for k, g in events.groupby("node_id").step}
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    tested = np.flatnonzero(nodes.tested.to_numpy(bool))
    classes = [(CLASSES[i], CLASSES[i + 1]) for i in range(len(CLASSES) - 1)]

    # ---- 1. the gap against the distance, with the two checks ----------------------------------------
    period, wind = edges.pass_period.to_numpy(bool), edges.pass_windsea.to_numpy(bool)
    networks = (("Network", np.ones(len(edges), bool)), ("Wind-sea check", wind), ("Period check (strict)", period),
                ("Both checks", period & wind))
    ratio = {name: [] for name, _ in networks}
    early = {name: [] for name, _ in networks}
    count = []
    for low, high in classes:
        inside = ((edges.distance_km >= low) & (edges.distance_km < high)).to_numpy()
        count.append(int(inside.sum()))
        for name, keep in networks:
            sel = edges[inside & keep]
            ratio[name].append(sel.speed_ratio.median())
            early[name].append((sel.swell_h - sel.lag_h).median())
    overall = {name: edges.speed_ratio[keep].median() for name, keep in networks}

    # ---- 2. the most common against the mean delay ----------------------------------------------------
    picked = tested[np.linspace(0, len(tested) - 1, SAMPLE).round().astype(int)]
    sample = edges[edges.target.isin(picked) & np.isfinite(edges.swell_h)].reset_index(drop=True)
    sample["mean_h"], sample["even_h"], _ = add_mean_delay(sample, matrix, events_of)
    sample_rows = []
    for low, high in classes:
        sel = sample[(sample.distance_km >= low) & (sample.distance_km < high)]
        sample_rows.append((class_name(low, high), len(sel), (sel.lag_h / sel.swell_h).median(),
                            (sel.even_h / sel.swell_h).median(), (sel.mean_h / sel.swell_h).median()))
    far = sample[sample.distance_km >= MIN_KM]

    # ---- 3. ranges per coast --------------------------------------------------------------------------
    coast_rows, profiles = [], {}
    for name, la, lo in S.COASTS:
        node = S.coast_node(lat, lon, nodes.tested.to_numpy(bool), la, lo)
        mine = edges[edges.target == node].reset_index(drop=True)
        mine["mean_h"], mine["even_h"], excess = add_mean_delay(mine, matrix, events_of)
        low, high = np.percentile(mine.lag_h, [10, 90]) / 24
        row = {"coast": name, "sources": len(mine), "days_low": low, "days_median": mine.lag_h.median() / 24,
               "days_high": high}
        for label, keep in (("", np.ones(len(mine), bool)), ("strict_", mine.pass_period.to_numpy(bool))):
            use = (mine.distance_km >= MIN_KM).to_numpy() & keep
            row[f"{label}far_sources"] = int(use.sum())
            if use.sum() < 10:
                continue
            sel = mine[use]
            window = D.swell_window(sel.distance_km)
            profile = D.pooled_profile(excess[use], window, sel.swell_h / STEP_HOURS, BINS)
            q10, q50, q90 = D.profile_quantiles(profile, BINS)
            swell_days = EXAMPLE_KM * (sel.swell_h / sel.distance_km).median() / 24
            row.update({f"{label}common_ratio": (sel.lag_h / sel.swell_h).median(),
                        f"{label}even_ratio": (sel.even_h / sel.swell_h).median(),
                        f"{label}mean_ratio": (sel.mean_h / sel.swell_h).median(),
                        f"{label}q10": q10, f"{label}q50": q50, f"{label}q90": q90,
                        f"{label}swell_days": swell_days})
            if not label:
                profiles[name] = profile
        coast_rows.append(row)
    coasts = pd.DataFrame(coast_rows)
    coasts.to_csv(RESULTS / "11c_coast_ranges.csv", index=False, float_format="%.4g")

    # ---- summary --------------------------------------------------------------------------------------
    names = [name for name, _ in networks]
    lines = [
        "# Travel times: the gap to the swell, and a range per coast", "",
        "Step 11c. The swell time of an edge is its distance divided by the group speed of the peak period of its "
        "target events. The travel time of the network is the most common delay. The method is described in "
        "`src/traveltimes.py`.", "",
        "## The gap against the distance", "",
        "Speed of the edge divided by the group speed of its swell, median (1 is the speed of the swell). The period "
        "check removes edges because they are fast, so its columns are lower by construction. The wind-sea check does "
        "not use the speed.", "",
        "| Distance (km) | Edges | " + " | ".join(names) + " |", "|---|---|" + "---|" * len(names),
        *[f"| {class_name(*c)} | {n:,} | " + " | ".join(f"{ratio[k][i]:.2f}" for k in names) + " |"
          for i, (c, n) in enumerate(zip(classes, count))],
        f"| all | {len(edges):,} | " + " | ".join(f"{overall[k]:.2f}" for k in names) + " |",
        "", "The same in hours: swell time minus most common delay, median.", "",
        "| Distance (km) | " + " | ".join(names) + " |", "|---|" + "---|" * len(names),
        *[f"| {class_name(*c)} | " + " | ".join(f"{early[k][i]:.0f}" for k in names) + " |"
          for i, c in enumerate(classes)],
        "", "## The most common against the mean delay", "",
        f"{len(sample):,} edges into {SAMPLE} nodes, evenly spaced in the list of tested nodes. The mean delay is "
        "taken over the matches beyond chance, in two windows: within 48 h on both sides of the most common delay, and "
        "at all delays that swell of 10 to 25 s can have on the distance. The second window is long on far edges and "
        "pulls the mean towards its middle, so the first is the careful value.", "",
        "| Distance (km) | Edges | Most common delay / swell time | Mean within 48 h / swell time | Mean at all swell "
        "delays / swell time |", "|---|---|---|---|---|",
        *[f"| {n} | {k:,} | {a:.2f} | {b:.2f} | {c:.2f} |" for n, k, a, b, c in sample_rows],
        f"| all of {MIN_KM:,.0f} km or more | {len(far):,} | {(far.lag_h / far.swell_h).median():.2f} | "
        f"{(far.even_h / far.swell_h).median():.2f} | {(far.mean_h / far.swell_h).median():.2f} |",
        "", "## The coasts", "",
        "The travel times of the sources: median, and the range that holds the middle 80% of the sources.", "",
        "| Coast | Sources | Median (days) | Middle 80% (days) |", "|---|---|---|---|",
        *[f"| {r.coast} | {r.sources} | {r.days_median:.2f} | {r.days_low:.2f} to {r.days_high:.2f} |"
          for r in coasts.itertuples()],
        "", f"Sources at {MIN_KM:,.0f} km or more: the delays as a share of the swell time (median), and the range "
        "that holds the middle 80% of the single arrivals beyond chance.", "",
        "| Coast | Sources | Most common / swell time | Mean within 48 h / swell time | Mean at all swell delays / swell "
        "time | Middle 80% of the arrivals |", "|---|---|---|---|---|---|",
    ]
    known = coasts[coasts.common_ratio.notna()]
    for r in known.itertuples():
        for kind, p in (("network", ""), ("strict network", "strict_")):
            lines.append(f"| {r.coast}, {kind} | {getattr(r, p + 'far_sources')} | "
                         f"{getattr(r, p + 'common_ratio'):.2f} | {getattr(r, p + 'even_ratio'):.2f} | "
                         f"{getattr(r, p + 'mean_ratio'):.2f} | "
                         f"{getattr(r, p + 'q10'):.2f} to {getattr(r, p + 'q90'):.2f} |")
    lines += ["", f"The same for a source at {EXAMPLE_KM:,.0f} km, in days (network):", "",
              "| Coast | Most common delay | Mean within 48 h | Mean at all swell delays | Swell time | "
              "Middle 80% of the arrivals |", "|---|---|---|---|---|---|",
              *[f"| {r.coast} | {r.common_ratio * r.swell_days:.1f} | {r.even_ratio * r.swell_days:.1f} | {r.mean_ratio * r.swell_days:.1f} | "
                f"{r.swell_days:.1f} | {r.q10 * r.swell_days:.1f} to {r.q90 * r.swell_days:.1f} |"
                for r in known.itertuples()],
              "", *[f"- {r.coast}: only {r.far_sources} sources at {MIN_KM:,.0f} km or more, too few for a ratio."
                    for r in coasts[coasts.common_ratio.isna()].itertuples()],
              "", "## Limits", "",
              "- The mean delay depends on the delays that are allowed. Storms that follow each other give matches that "
              "are neither chance nor swell of one storm, and in a wide window they pull the mean to its middle. The "
              "two windows show how much this matters.",
              "- The peak period is measured at the target only. An error of the period of 10% changes the swell time "
              "by 10%.",
              "- The delays have steps of 6 hours."]
    (RESULTS / f"{OUT}.md").write_text("\n".join(lines) + "\n")

    # ---- figure --------------------------------------------------------------------------------------
    draw_gap(names, ratio, profiles)
    print(f"Wrote results/{OUT}.md and .png and results/11c_coast_ranges.csv")


if __name__ == "__main__":
    main()
