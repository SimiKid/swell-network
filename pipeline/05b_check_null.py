#!/usr/bin/env python3
"""
Step 5b (optional): is the year shift the right model of chance?

Step 5 finds its thresholds from the events of the target node shifted by
whole years. The shift keeps the season of every event and breaks everything
else. It also breaks one thing that is not a link: the year. If some years
are stormier than others at both nodes of a pair (El Nino years, for
example), their events fall into the same years more often than year-shifted
events do. Coincidences from this alone would then look significant, and the
thresholds of step 5 would be too low.

This check uses a second model of chance that keeps the year. The events of
the target node are shifted by 30, 45 and 60 days, forward and backward.
Every event stays in its own year and near its season, but it no longer
follows the storm that caused it, because the scan looks at delays of 14 days
at most. The price is that the season is not kept exactly, which is why this
is a check and not the method.

The step reports
- the share of the within-year chance values that pass the thresholds of
  step 5, per band combination (the nominal 0.1% if the two models agree),
- the thresholds that the within-year shifts would give, next to those of
  step 5,
- how many links stay significant with them, and how many edges of the
  network if step 6 has run.

It changes nothing in `links.nc` or `network.nc`. The thresholds of both
models are written to a small table, so that an analysis can be repeated on
the links that pass both: a link passes when its `q` is above the threshold
of its `group`.

Usage, from the repository root, after step 5:
  python pipeline/05b_check_null.py

Runs for about 6 minutes (7 scans: the real events and six shifts).

Writes:
  results/05b_null_check.md                  rates, thresholds and links kept per band combination
  results/05b_within_year_thresholds.csv     threshold per group for both models of chance
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import links as L  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.events import event_matrix, load_events  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402
from src.network import NETWORK_FILE, load_network  # noqa: E402

# Shifts of the target events in days. All are longer than the longest delay of the scan
# (14 days), so no real swell arrival survives them, and short enough to stay near the season.
SHIFT_DAYS = (30, -30, 45, -45, 60, -60)

COMBOS = [f"{a} -> {b}" for a in L.BANDS for b in L.BANDS]


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    assert min(abs(d) for d in SHIFT_DAYS) > L.MAX_LAG_DAYS, "a shift inside the scan range keeps real arrivals"
    nodes = node_table(load_masks())
    events, _, times = load_events()
    links, tested_stored = L.load_links()
    with xr.open_dataset(L.LINK_FILE) as ds:
        thr = ds.threshold_per_group.values.astype(np.float32)

    # the same tested nodes, event table and groups as in step 5
    n_all = np.bincount(events.node_id, minlength=len(nodes))
    tested = np.flatnonzero(n_all >= L.MIN_EVENTS)
    if not np.array_equal(tested, tested_stored):
        sys.exit("events.nc and links.nc do not belong together. Run pipeline/05_build_links.py again.")
    lat = nodes.latitude.to_numpy()[tested]
    E = event_matrix(events, len(times), len(nodes))[:, tested].astype(np.float32)
    groups, _ = L.pair_groups(n_all[tested], latitude=lat)
    off = groups >= 0
    n_pairs = int(off.sum())
    combo = (groups // L.N_GROUPS).astype(int)
    combo[~off] = -1
    pairs_combo = np.bincount(combo[off], minlength=9)

    start = time.time()
    q, _ = L.lag_scan(E, E)
    print(f"Scan of the real events: {time.time() - start:.0f} s")
    sig = L.significance(q, groups, thr)
    if int(sig.sum()) != len(links):
        sys.exit(f"The scan gives {int(sig.sum()):,} links, links.nc holds {len(links):,}. "
                 "Run pipeline/05_build_links.py again.")

    tail = L.ChanceTail(groups, n_scans=len(SHIFT_DAYS))
    rate = np.zeros((len(SHIFT_DAYS), 9))
    for a, days in enumerate(SHIFT_DAYS):
        start = time.time()
        q_chance, _ = L.lag_scan(E, L.shift_days(E, days))
        tail.add(q_chance)
        passed = L.significance(q_chance, groups, thr)
        rate[a] = np.bincount(combo[passed], minlength=9) / np.maximum(pairs_combo, 1)
        print(f"  chance scan, shift {days:+d} days: {time.time() - start:.0f} s")
    del q_chance
    rate_all = rate @ pairs_combo / n_pairs                 # all pairs, per shift
    thr_within = tail.thresholds()
    sig_within = L.significance(q, groups, thr_within)
    both = sig & sig_within
    ratio = thr_within[np.isfinite(thr)] / thr[np.isfinite(thr)]

    group_id = np.arange(len(thr))
    table = pd.DataFrame({
        "group": group_id,
        "source_band": [L.BANDS[g // L.N_GROUPS // 3] for g in group_id],
        "target_band": [L.BANDS[g // L.N_GROUPS % 3] for g in group_id],
        "threshold_year_shift": thr,
        "threshold_within_year": thr_within,
    })
    table.to_csv(RESULTS / "05b_within_year_thresholds.csv", index=False, float_format="%.6f", lineterminator="\n")

    nominal = 100 - L.SIG_PCT
    lines = [
        "# Check of the chance model (optional step 5b)",
        "",
        "Step 5 takes its thresholds from the events of the target node shifted by whole years. That keeps the "
        "season and changes the year. Here the target events are shifted inside the year instead, by "
        + ", ".join(f"{d:+d}" for d in SHIFT_DAYS) + " days. That keeps the year and moves the season by one or two "
        f"months. All shifts are longer than the longest delay of the scan ({L.MAX_LAG_DAYS} days), so no real "
        "arrival survives them.",
        "",
        "If stormy years that both nodes of a pair share produced links, the within-year values would pass the "
        "thresholds of step 5 far more often than the nominal rate, and far fewer links would stay significant "
        "with the within-year thresholds.",
        "",
        "## Within-year chance values above the thresholds of step 5",
        "",
        f"Share per band combination and shift. The nominal rate is {nominal:.1f}%.",
        "",
        "| Source -> target | " + " | ".join(f"{d:+d} d" for d in SHIFT_DAYS) + " | Mean |",
        "|---|" + "---|" * (len(SHIFT_DAYS) + 1),
    ]
    for c, name in enumerate(COMBOS):
        lines.append(f"| {name} | " + " | ".join(f"{100 * r:.3f}%" for r in rate[:, c])
                     + f" | {100 * rate[:, c].mean():.3f}% |")
    lines += [
        "| all pairs | " + " | ".join(f"{100 * r:.3f}%" for r in rate_all) + f" | {100 * rate_all.mean():.3f}% |",
        "",
        f"- Over all pairs: {100 * rate_all.min():.3f}% to {100 * rate_all.max():.3f}%, which is "
        f"{n_pairs * rate_all.min():,.0f} to {n_pairs * rate_all.max():,.0f} chance links among the {n_pairs:,} "
        f"pairs, or {100 * n_pairs * rate_all.min() / len(links):.1f}% to "
        f"{100 * n_pairs * rate_all.max() / len(links):.1f}% of the {len(links):,} significant links.",
        f"- Per band combination the mean lies between {100 * rate.mean(0).min():.3f}% "
        f"({COMBOS[int(rate.mean(0).argmin())]}) and {100 * rate.mean(0).max():.3f}% "
        f"({COMBOS[int(rate.mean(0).argmax())]}).",
        "",
        "## Thresholds and links with the within-year shifts",
        "",
        f"- Thresholds of step 5: {thr[np.isfinite(thr)].min():.3f} to {thr[np.isfinite(thr)].max():.3f}. "
        f"From the within-year shifts: {thr_within[np.isfinite(thr_within)].min():.3f} to "
        f"{thr_within[np.isfinite(thr_within)].max():.3f}. Ratio per group: median {np.median(ratio):.3f}, "
        f"lowest {ratio.min():.3f}, highest {ratio.max():.3f}.",
        f"- Significant links: {int(sig.sum()):,} with the thresholds of step 5, {int(sig_within.sum()):,} with the "
        f"within-year thresholds, {int(both.sum()):,} with both ({100 * both.sum() / sig.sum():.1f}% of the links "
        "of step 5).",
        "",
        "| Source -> target | Links of step 5 | With the within-year thresholds | With both | Share kept |",
        "|---|---|---|---|---|",
    ]
    for c, name in enumerate(COMBOS):
        m = combo == c
        n_sig = int((sig & m).sum())
        lines.append(f"| {name} | {n_sig:,} | {int((sig_within & m).sum()):,} | {int((both & m).sum()):,} | "
                     + (f"{100 * (both & m).sum() / n_sig:.1f}% |" if n_sig else "|"))
    lines.append("")
    if NETWORK_FILE.exists():
        edges, _ = load_network()
        position = np.full(len(nodes), -1)
        position[tested] = np.arange(len(tested))
        kept = sig_within[position[edges.source.to_numpy()], position[edges.target.to_numpy()]]
        lines.append(f"- Edges of the network (step 6) that stay significant with the within-year thresholds: "
                     f"{int(kept.sum()):,} of {len(edges):,} ({100 * kept.mean():.1f}%).")
    else:
        lines.append("- Step 6 has not run, so the edges of the network were not counted.")
    lines += [
        "",
        "## Reading",
        "",
        "The two models of chance break different things, and neither is the truth. The year shift cannot see "
        "year-to-year clustering; the within-year shift blurs the season, and it can pick up weather that repeats "
        "after 30 to 60 days. The links that pass both thresholds do not depend on the choice. "
        "`results/05b_within_year_thresholds.csv` holds both thresholds per group: a link passes a model when its "
        "`q` is above the threshold of its `group` in `links.nc`.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "05b_null_check.md").write_text(text)
    print(text)
    print("Written: results/05b_null_check.md, results/05b_within_year_thresholds.csv")


if __name__ == "__main__":
    main()
