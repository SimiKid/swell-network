#!/usr/bin/env python3
"""
Step 6b (optional): effect of the chosen constants on the four answers.

The percentile, the period limit and the gap of the event rule and the limits
of the filters were chosen by judgement. This step changes one of them at a
time, builds the whole network again and reads the answers of the report from
it: the direction of the flow, the sources of the four coasts, the sources
across the equator and the season of the events. The method is explained in
`src/sensitivity.py`.

The variants of the filters use the stored links of step 6 and take seconds.
The variants of the event rule need steps 4 to 6 again, with their own chance
scans and thresholds. The first of them repeats the constants of the report
and must give the network of step 6 link by link, otherwise the step stops.

The lower limit of the speed filter is the group speed of the period limit of
the event rule (`src/network.py`). It follows the period limit in the
variants with 8 s and 12 s, as it would if the constant were changed there.

The effect of El Nino is not part of this step.

Usage, from the repository root, after steps 2 to 6:
  python pipeline/06b_sensitivity.py                        all variants
  python pipeline/06b_sensitivity.py --variant pct90        one variant of the event rule, no summary

Every finished variant of the event rule is kept in `data/processed/sensitivity/`
and not computed again, so the step can be stopped and restarted, and variants
can run side by side in several terminals. Delete the folder after a change of
steps 2 to 6. Needs about 6 GB of memory per variant.

Outputs:
  results/06b_sensitivity.md      the answers per variant
  results/06b_sensitivity.csv     one row per variant and coast
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import events as E  # noqa: E402
from src import network as W  # noqa: E402
from src import sensitivity as V  # noqa: E402
from src import sources as S  # noqa: E402
from src.era5 import PEAK_PERIOD_VAR, PROCESSED, RESULTS  # noqa: E402
from src.masks import load_masks, node_table  # noqa: E402

CACHE = PROCESSED / "sensitivity"
OUT = "06b_sensitivity"
BASE = "base"

# name: label of the table, constants of `src.events.build_events` that change
EVENT_VARIANTS = {
    BASE: ("constants of the report, built again", {}),
    "pct90": ("90th percentile", {"pct": 90.0}),
    "pct97": ("97th percentile", {"pct": 97.0}),
    "period8": ("period limit 8 s", {"min_period": 8.0}),
    "period12": ("period limit 12 s", {"min_period": 12.0}),
    "gap12": ("gap of 12 h", {"max_gap": 2}),
    "gap48": ("gap of 48 h", {"max_gap": 8}),
}
# label of the table, limits of `src.sensitivity.select_edges` that change
FILTER_VARIANTS = (
    ("direction within 30 degrees", {"direction_tol": 30.0}),
    ("direction within 60 degrees", {"direction_tol": 60.0}),
    ("speed 500 to 1,700 km per day", {"speed_range": W.FEASIBILITY_SPEED_RANGE}),
    ("speed of 12 to 25 s swell", {"speed_range": (float(W.group_speed_km_day(12.0)), W.SPEED_RANGE[1])}),
    ("no land on the path", {"land_tol": 0.0, "barrier_tol": 0.0}),
    ("500 km of land on the path", {"land_tol": 500.0, "barrier_tol": np.inf}),
)


def answers(edges, events, tested, lat, lon):
    """All answers of one network, as plain numbers that JSON can hold."""
    is_tested = np.zeros(len(lat), bool)
    is_tested[tested] = True
    out = {"events": len(events), "tested": len(tested), "edges": len(edges),
           "strict": int(edges.strict.sum()), **V.flow_shares(edges, lat, lon, tested), "coasts": {}}
    for name, la, lo in S.COASTS:
        node = S.coast_node(lat, lon, np.ones(len(lat), bool), la, lo)      # the same node in every variant
        out["coasts"][name] = {"node": node, "tested": bool(is_tested[node]),
                               "events": int((events.node_id == node).sum()),
                               "winter": V.winter_share(events, node),
                               **V.coast_answers(edges, node, lat, lon)}
    return out


def run_event_variant(name, masks, nodes):
    """Steps 4 to 6 with the constants of one variant. Writes the answers to the cache."""
    label, constants = EVENT_VARIANTS[name]
    start = time.time()
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    times, series = E.load_node_series(masks, optional=(PEAK_PERIOD_VAR,))
    events, _ = E.build_events(times, series, **constants)
    del series
    print(f"{name}: {len(events):,} events, {time.time() - start:.0f} s", flush=True)
    links, tested = V.event_rule_links(
        E.event_matrix(events, len(times), len(nodes)), lat,
        progress=lambda k: print(f"{name}: shift {k}, {time.time() - start:.0f} s", flush=True) if k % 5 == 0 else None)
    values = V.link_values(links, events, lat, lon, masks, len(times))
    slowest = float(W.group_speed_km_day(constants.get("min_period", E.MIN_PERIOD)))
    edges = V.select_edges(values, speed_range=(slowest, W.SPEED_RANGE[1]))
    if name == BASE:
        stored, _ = W.load_network()
        same = (len(stored) == len(edges) and np.array_equal(stored.source, edges.source)
                and np.array_equal(stored.target, edges.target) and np.array_equal(stored.lag_steps, edges.lag_steps)
                and np.allclose(stored.q, edges.q, atol=1e-6) and np.array_equal(stored.pass_period, edges.strict))
        if not same:
            sys.exit("The constants of the report do not give the network of step 6. Run steps 4 to 6 again.")
    CACHE.mkdir(parents=True, exist_ok=True)
    result = {"label": label, "links": len(links), **answers(edges, events, tested, lat, lon)}
    (CACHE / f"{name}.json").write_text(json.dumps(result, indent=1))
    print(f"{name}: {len(edges):,} edges, done in {time.time() - start:.0f} s", flush=True)


def filter_variants(lat, lon):
    """The variants of the filters, from the stored links of step 6."""
    values, nodes = W.load_network(filters=())
    events, _, _ = E.load_events()
    tested = np.flatnonzero(nodes.tested.to_numpy(bool))
    return [{"label": label, "links": len(values),
             **answers(V.select_edges(values, **limits), events, tested, lat, lon)}
            for label, limits in FILTER_VARIANTS]


def summary(results, notes):
    """The two tables of the summary, as Markdown lines."""
    names = [name for name, _, _ in S.COASTS]
    base = results[0]

    def label(r):
        return f"**{r['label']}**" if r is base else r["label"]

    lines = [
        "# Effect of the chosen constants on the answers", "",
        "Step 6b. One constant is changed at a time, the network is built again, and the answers of the report are "
        "read from it. The method is described in `src/sensitivity.py`. The first row has the constants of the "
        "report (95th percentile, 10 s, gap of 24 h, direction within 45 degrees). It was built again from the "
        "ERA5 files and is identical to the network of step 6.", "",
        "## Answer 1: the flow", "",
        "Top sources: share of the strongest 5% of the nodes by out-strength that lie south of 20 S.", "",
        "| Variant | Events | Tested nodes | Edges | Strict network | Towards the equator | Towards the east | "
        "Top sources south of 20 S |", "|---|---|---|---|---|---|---|---|",
        *[f"| {label(r)} | {r['events']:,} | {r['tested']:,} | {r['edges']:,} | {r['strict']:,} | "
          f"{100 * r['equatorward']:.1f}% | {100 * r['eastward']:.1f}% | {100 * r['top_sources_south']:.0f}% |"
          for r in results],
        "", "## Answer 2: the sources of the coasts", "",
        "Number of sources, and the compass sector that holds most of them with its share.", "",
        "| Variant | " + " | ".join(names) + " |", "|---|" + "---|" * len(names),
    ]
    for r in results:
        cells = []
        for name in names:
            c = r["coasts"][name]
            cells.append(f"{c['sources']}, {c['sector']} {100 * c['sector_share']:.0f}%" if c["sources"] else
                         ("none" if c["tested"] else "not tested"))
        lines.append(f"| {label(r)} | " + " | ".join(cells) + " |")
    lines += ["", "Median travel time in days, and the fitted speed of the strict network over the group speed of "
              "the measured peak period (1 is the speed of the swell).", "",
              "| Variant | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for r in results:
        cells = [f"{c['median_days']:.2f}, "
                 + ("too few" if not np.isfinite(c["speed_ratio"]) else f"{c['speed_ratio']:.2f}")
                 if c["sources"] else "none" for c in (r["coasts"][n] for n in names)]
        lines.append(f"| {label(r)} | " + " | ".join(cells) + " |")
    lines += ["", "## Answers 3 and 4: across the equator, and the season", "",
              "Sources in the other hemisphere, summed over the coasts, and the share of the events from October to "
              "March. The filters do not change the events.", "",
              "| Variant | Sources across the equator | " + " | ".join(names) + " |",
              "|---|---|" + "---|" * len(names)]
    for r in results:
        lines.append(f"| {label(r)} | {sum(c['across_equator'] for c in r['coasts'].values())} | "
                     + " | ".join(f"{100 * r['coasts'][n]['winter']:.0f}%" for n in names) + " |")
    return lines + ["", "## Reading", "", *notes]


def reading(results):
    """What the variants have in common, written from the numbers."""
    base, others = results[0], results[1:]

    def span(key, scale=100, digits=0):
        v = [scale * r[key] for r in results]
        return f"{min(v):,.{digits}f} to {max(v):,.{digits}f}"

    notes = [
        f"- The number of edges runs from {span('edges', 1)}. The share towards the equator runs from "
        f"{span('equatorward')}% and the share towards the east from {span('eastward')}%, against 64% and 50% in the "
        "distance model of step 9 for the network of the report.",
        f"- The strongest 5% of the sources: {span('top_sources_south')}% of them lie south of 20 S.",
    ]
    for name, _, _ in S.COASTS:
        rows = [r["coasts"][name] for r in results]
        have = [c for c in rows if c["sources"]]
        moved = [f"{r['label']} ({r['coasts'][name]['sector']})" for r in others
                 if r["coasts"][name]["sources"]
                 and r["coasts"][name]["sector"] != base["coasts"][name]["sector"]]
        notes.append(
            f"- {name}: {min(c['sources'] for c in rows)} to {max(c['sources'] for c in rows)} sources. Main sector "
            f"{base['coasts'][name]['sector']} in {len(have) - len(moved)} of the {len(results)} networks"
            + (f"; another one with {', '.join(moved)}" if moved else "") + ".")
    crossing = [r["label"] for r in results if any(c["across_equator"] for c in r["coasts"].values())]
    notes.append("- Sources across the equator: " + (", ".join(crossing) if crossing else "none in any variant") + ".")
    north = [name for name, la, _ in S.COASTS if la > 0]
    winter = {r["label"]: [100 * r["coasts"][n]["winter"] for n in north] for r in results}
    notes.append(
        "- Season: the share of the winter events at " + " and ".join(north) + " depends on the period limit. "
        + "; ".join(f"{label}: " + " and ".join(f"{v:.0f}%" for v in winter[label])
                    for label in ("period limit 8 s", base["label"], "period limit 12 s"))
        + ". 50% is an even year. The monthly height threshold removes the season, and the period limit brings it "
        "back, because the summer swell of the north is short.")
    notes.append("- Not tested here: El Nino, and two constants changed at the same time.")
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--variant", choices=EVENT_VARIANTS, help="run one variant of the event rule and stop")
    chosen = parser.parse_args().variant
    masks = load_masks()
    nodes = node_table(masks)
    for name in ([chosen] if chosen else EVENT_VARIANTS):
        if not (CACHE / f"{name}.json").exists():
            run_event_variant(name, masks, nodes)
    if chosen:
        return
    results = [json.loads((CACHE / f"{name}.json").read_text()) for name in EVENT_VARIANTS]
    results += filter_variants(nodes.latitude.to_numpy(), nodes.longitude.to_numpy())
    (RESULTS / f"{OUT}.md").write_text("\n".join(summary(results, reading(results))) + "\n")
    rows = [{"variant": r["label"], **{k: r[k] for k in ("events", "tested", "links", "edges", "strict", "equatorward",
                                                        "eastward", "top_sources_south")},
             "coast": name, **{f"coast_{k}": v for k, v in c.items()}}
            for r in results for name, c in r["coasts"].items()]
    pd.DataFrame(rows).to_csv(RESULTS / f"{OUT}.csv", index=False, float_format="%.4g")
    print(f"Wrote results/{OUT}.md and .csv")


if __name__ == "__main__":
    main()
