#!/usr/bin/env python3
"""
Step 14: validation of the data, the events and the edges (Milestone 10).

Four parts, in the order of the course (`src/validation.py`):

0. Verification of the code. Swell is simulated at a row of nodes with a
   known speed. The event rule and the link scan of the project find the
   events and the travel times, and these are compared with the truth.

1. Input validation. ERA5 is a model, the buoys measure. The total wave
   height (`swh`) and the peak period (`pp1d`) of ERA5 at the node of each
   buoy are compared with the buoy, for 2005 to 2024 (the file for 2025
   does not hold these variables). The buoys measure the total sea state,
   so the total wave height is compared and not the swell height.

2. Validation of the events. For every event of the network at the node of a
   buoy, the rank of the wave height that the buoy measured at that time,
   among all buoy values of the same calendar month. A real event is a
   large value at the buoy.

3. Output validation. For every edge of the network between the nodes of two
   buoys, the delay at which the wave height of the target buoy follows
   that of the source buoy best. It is compared with the travel time of the
   edge. This uses the buoys alone and no ERA5.

The buoys are read with `load_buoys(validation_only=True)`: one station per
node, without the hours that carry the quality flag. All buoys lie in the
North Pacific, so the validation says nothing about the Southern Ocean.

Usage, from the repository root:
  python pipeline/14_validation.py

Writes:
  results/14_validation_summary.md     the four parts as tables
  results/14_era5_buoys.csv            one row per station: ERA5 against the buoy, and the events
  results/14_buoy_edges.csv            one row per edge between buoy nodes: travel time against the buoy delay
  results/14_era5_buoys.png            ERA5 against the buoys, wave height and peak period
  results/14_buoy_edges.png            travel time of the edges against the delay between the buoys

Needs steps 2 to 6 and the yearly ERA5 files. Runs for about 10 seconds and needs about 2 GB of memory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import figures as F  # noqa: E402
from src import nullmodels as N  # noqa: E402
from src import validation as V  # noqa: E402
from src.buoys import load_buoys, to_six_hourly  # noqa: E402
from src.era5 import PEAK_PERIOD_VAR, RESULTS  # noqa: E402
from src.events import STEP_HOURS, build_events, event_matrix, load_events, load_node_series  # noqa: E402
from src.geo import gc_km  # noqa: E402
from src.links import STEPS_PER_DAY, lag_scan, max_lag_steps  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

HEIGHT_VAR = "swh"                  # total wave height of ERA5, the quantity that the buoys measure
ERA5_YEARS = tuple(range(2005, 2025))       # the file for 2025 holds the swell variables only
SIM_DISTANCES = (0.0, 1000.0, 2500.0, 4000.0, 6000.0)       # km
SIM_SPEEDS = (800.0, 1100.0, 1400.0)                        # km per day
LARGE_RANK = 90.0                   # a buoy value counts as large above this rank within its month
AGREE_H = 12                # an edge agrees with the buoys when the two delays differ by this much or less


def verify_code(rng):
    """Run the event rule and the link scan on simulated swell and compare with the known travel times."""
    distances = np.array(SIM_DISTANCES)
    rows = []
    for speed in SIM_SPEEDS:
        times, series = V.simulate_swell(distances, speed, rng)
        events, _ = build_events(times, series)
        matrix = event_matrix(events, len(times), len(distances))
        q, lag = lag_scan(matrix, matrix)
        up = np.triu_indices(len(distances), 1)
        d = distances[up[1]] - distances[up[0]]
        found_h = lag[up] * STEP_HOURS
        true_h = d / speed * 24
        rows.append({
            "speed": speed, "events": len(events), "expected_events": 80 * len(distances),
            "max_error_h": float(np.abs(found_h - true_h).max()),
            "fitted_speed": float((d * found_h).sum() / (found_h ** 2).sum() * 24),
            "min_q": float(q[up].min()), "max_q_back": float(q[np.tril_indices(len(distances), -1)].max()),
        })
    return pd.DataFrame(rows)


def draw_buoy_edges(edge_table):
    """Travel time of the edges between two buoys against the delay between the two buoy records."""
    days = STEPS_PER_DAY * STEP_HOURS
    strict = edge_table.strict.to_numpy()
    with F.report_style():
        fig, ax = plt.subplots(figsize=(3.6, 2.75))
        top = max(edge_table.edge_lag_h.max(), edge_table.buoy_lag_h.max()) / days + 0.25
        within = AGREE_H / 24
        ax.fill_between([0, top], [-within, top - within], [within, top + within], color=F.PALE_BLUE, alpha=0.35, lw=0,
                        label=f"within {AGREE_H} hours")
        ax.plot([0, top], [0, top], color=F.INK, lw=0.9, ls=(0, (4, 3)), label="equal delays")
        for sel, marker, label in ((strict, "o", "edge in the strict network"),
                                   (~strict, "X", "fails the period check")):
            points = ax.scatter(edge_table.edge_lag_h[sel] / days, edge_table.buoy_lag_h[sel] / days,
                                c=edge_table.distance_km[sel], cmap=F.AMOUNT, vmin=0,
                                vmax=edge_table.distance_km.max(), marker=marker, s=34, edgecolors=F.INK,
                                linewidths=0.4, label=label, zorder=3)
        ax.set_xlim(0, top)
        ax.set_ylim(0, top)
        ax.set_aspect("equal")
        ax.set_xticks(range(int(top) + 1))
        ax.set_yticks(range(int(top) + 1))
        ax.set_xlabel("travel time of the edge (days)")
        ax.set_ylabel("delay between the two buoys (days)")
        ax.legend(loc="upper left", handletextpad=0.4, borderaxespad=0)
        F.colour_bar(fig, points, ax, "distance (km)", aspect=25, format="{x:,.0f}")
        F.save_report_figure(fig, "14_buoy_edges")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng([N.SEED, 14])
    lines = ["# Validation", ""]

    # ---- 0. verification of the code -------------------------------------------------------------
    sim = verify_code(rng)
    lines += [
        "## Verification of the code on simulated swell", "",
        f"80 storms in 4 years send swell along a row of {len(SIM_DISTANCES)} nodes at "
        + ", ".join(f"{d:,.0f}" for d in SIM_DISTANCES) + " km. The event rule and the link scan of the "
        "project run on the simulated field. The travel time between two nodes is known: distance divided by "
        "speed. The arrival is rounded to the time step, so an error of up to 6 h is expected.", "",
        "| Speed of the simulation (km/day) | Events found | Events expected | Largest error of a travel time | "
        "Speed fitted to the travel times (km/day) | Smallest q along the swell | Largest q against it |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in sim.itertuples():
        lines.append(f"| {r.speed:,.0f} | {r.events} | {r.expected_events} | {r.max_error_h:.1f} h | "
                     f"{r.fitted_speed:,.0f} | {r.min_q:.2f} | {r.max_q_back:.2f} |")
    missed = int((sim.expected_events - sim.events).sum())
    lines += [
        "",
        f"- The code finds {int(sim.events.sum()):,} of the {int(sim.expected_events.sum()):,} simulated events, "
        f"every travel time within {sim.max_error_h.max():.1f} h and the direction of the swell.",
        f"- The {missed} missed events are the rule at work: an event has to exceed the 95th percentile of its "
        "calendar month, and in a month in which swell fills more than 5% of the time steps, the smallest "
        "storm stays below it." if missed else "- No event is missed.",
        "- The automated tests repeat the simulation (`tests/test_validation.py`).",
    ]

    # ---- data ------------------------------------------------------------------------------------
    masks = load_masks()
    buoys = load_buoys(validation_only=True)
    stations = [str(s) for s in buoys.station.values]
    node_of = dict(zip(stations, buoys.node_id.values.astype(int)))
    hourly_height = pd.DataFrame(buoys.wvht.values.T, index=pd.DatetimeIndex(buoys.time.values), columns=stations)
    hourly_period = pd.DataFrame(buoys.dpd.values.T, index=pd.DatetimeIndex(buoys.time.values), columns=stations)
    events, _, step_time = load_events()
    months_all = pd.DatetimeIndex(step_time).month.values
    buoy_height = to_six_hourly(hourly_height, step_time)           # all steps of 2005 to 2025
    buoy_period = to_six_hourly(hourly_period, step_time)

    times, era5 = load_node_series(masks, ERA5_YEARS, variables=(HEIGHT_VAR, PEAK_PERIOD_VAR))
    in_era5 = np.isin(step_time, times)
    assert in_era5.sum() == len(times), "the ERA5 time steps are not a part of the event time axis"

    # ---- 1. ERA5 against the buoys, 2. events against the buoys -------------------------------------
    rows = []
    for station in stations:
        node = node_of[station]
        h = V.agreement(era5[HEIGHT_VAR][:, node], buoy_height[station].to_numpy()[in_era5])
        p = V.agreement(era5[PEAK_PERIOD_VAR][:, node], buoy_period[station].to_numpy()[in_era5])
        rank = V.monthly_rank(buoy_height[station].to_numpy(), months_all)
        steps = events.step.to_numpy()[events.node_id.to_numpy() == node]
        at_events = rank[steps]
        seen = np.isfinite(at_events)
        period_at = buoy_period[station].to_numpy()[steps]
        rows.append({
            "station": station, "node_id": node,
            "node_km": float(gc_km(float(buoys.lat.sel(station=station)), float(buoys.lon.sel(station=station)) % 360,
                                   float(masks.latitude.values[np.argwhere(masks.node_id.values == node)[0][0]]),
                                   float(masks.longitude.values[np.argwhere(masks.node_id.values == node)[0][1]]))),
            "steps": h["n"], "buoy_mean_m": h["mean"], "height_bias_m": h["bias"], "height_rmse_m": h["rmse"],
            "height_scatter": h["scatter"], "height_r": h["r"],
            "period_steps": p["n"], "period_bias_s": p["bias"], "period_rmse_s": p["rmse"], "period_r": p["r"],
            "events": int(len(steps)), "events_with_buoy": int(seen.sum()),
            "median_rank": float(np.median(at_events[seen])) if seen.any() else np.nan,
            "share_large": float((at_events[seen] >= LARGE_RANK).mean()) if seen.any() else np.nan,
            "median_buoy_period_s": float(np.nanmedian(period_at)) if np.isfinite(period_at).any() else np.nan,
        })
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "14_era5_buoys.csv", index=False, float_format="%.4g")

    all_model = np.concatenate([era5[HEIGHT_VAR][:, node_of[s]] for s in stations])
    all_buoy = np.concatenate([buoy_height[s].to_numpy()[in_era5] for s in stations])
    pooled = V.agreement(all_model, all_buoy)
    all_model_p = np.concatenate([era5[PEAK_PERIOD_VAR][:, node_of[s]] for s in stations])
    all_buoy_p = np.concatenate([buoy_period[s].to_numpy()[in_era5] for s in stations])
    pooled_p = V.agreement(all_model_p, all_buoy_p)

    lines += [
        "", "## Input validation: ERA5 against the buoys", "",
        f"Total wave height and peak period of ERA5 at the node of each buoy against the buoy, at the "
        f"six-hourly steps of {ERA5_YEARS[0]} to {ERA5_YEARS[-1]} at which the buoy has a value. The buoy value "
        "is the mean of the six hours around the step. The node is a cell of 2 degrees, and its centre lies up "
        "to 112 km from the buoy. Scatter index: error divided by the mean of the buoy.", "",
        "| Station | Node at (km) | Steps | Mean of the buoy (m) | Bias (m) | Error (m) | Scatter index | "
        "Correlation | Period: bias (s) | Period: error (s) | Period: correlation |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in table.itertuples():
        lines.append(f"| {r.station} | {r.node_km:.0f} | {r.steps:,} | {r.buoy_mean_m:.2f} | {r.height_bias_m:+.2f} | "
                     f"{r.height_rmse_m:.2f} | {r.height_scatter:.2f} | {r.height_r:.3f} | {r.period_bias_s:+.2f} | "
                     f"{r.period_rmse_s:.2f} | {r.period_r:.2f} |")
    lines.append(f"| all | | {pooled['n']:,} | {pooled['mean']:.2f} | {pooled['bias']:+.2f} | {pooled['rmse']:.2f} | "
                 f"{pooled['scatter']:.2f} | {pooled['r']:.3f} | {pooled_p['bias']:+.2f} | {pooled_p['rmse']:.2f} | "
                 f"{pooled_p['r']:.2f} |")
    high = all_buoy >= np.nanpercentile(all_buoy, 95)
    high_fit = V.agreement(all_model[high], all_buoy[high])
    lines += [
        "",
        f"- Wave height: correlation {table.height_r.min():.3f} to {table.height_r.max():.3f} per station, bias "
        f"{table.height_bias_m.min():+.2f} to {table.height_bias_m.max():+.2f} m.",
        f"- At the highest 5% of the buoy values (above {np.nanpercentile(all_buoy, 95):.1f} m) the bias is "
        f"{high_fit['bias']:+.2f} m, or {100 * high_fit['bias'] / high_fit['mean']:+.0f}% of their mean. The events "
        "use a percentile of ERA5 at every node and not a height in metres, so a bias of this kind moves the "
        "threshold with the data and changes few events.",
        "- The peak period agrees less well than the height. It is the period of the highest peak of the "
        "spectrum and jumps between wind sea and swell when the two are of similar size, at the buoy and in "
        "ERA5 not always at the same time.",
    ]

    lines += [
        "", "## Events against the buoys", "",
        "For every event of the network at the node of a buoy: the rank of the wave height that the buoy "
        "measured at the time step of the event, among all buoy values of the same calendar month. If the "
        f"events were unrelated to the buoy, the median rank would be 50 and {100 - LARGE_RANK:.0f}% of the "
        f"events would lie at rank {LARGE_RANK:.0f} or above.", "",
        f"| Station | Events at the node | With a buoy value | Median rank | Share at rank {LARGE_RANK:.0f} or above | "
        "Median dominant period of the buoy (s) |",
        "|---|---|---|---|---|---|",
    ]
    for r in table.itertuples():
        lines.append(f"| {r.station} | {r.events} | {r.events_with_buoy} | {r.median_rank:.0f} | "
                     f"{100 * r.share_large:.0f}% | {r.median_buoy_period_s:.1f} |")
    weights = table.events_with_buoy
    lines += [
        "",
        f"- Over all stations, {100 * (table.share_large * weights).sum() / weights.sum():.0f}% of the "
        f"{int(weights.sum()):,} events with a buoy value lie at rank {LARGE_RANK:.0f} or above at the buoy, "
        f"and the median rank per station is {table.median_rank.min():.0f} to {table.median_rank.max():.0f}.",
        "- The buoy measures the total wave height and the event rule uses the swell height, so an event does "
        "not have to be among the very highest values at the buoy.",
    ]

    # ---- 3. edges against the delay between the buoys ---------------------------------------------
    edges, _ = load_network()
    station_of = {node: s for s, node in node_of.items()}
    between = edges[edges.source.isin(station_of) & edges.target.isin(station_of)]
    anomalies = {s: V.remove_season(buoy_height[s].to_numpy(), months_all) for s in stations}
    max_lag = max_lag_steps()
    edge_rows = []
    for e in between.itertuples():
        a, b = station_of[e.source], station_of[e.target]
        lags, r = V.lagged_correlation(anomalies[a], anomalies[b], max_lag)
        lag, value = V.best_lag(lags, r)
        edge_rows.append({"source": a, "target": b, "distance_km": e.distance_km, "q": e.q,
                          "strict": bool(e.pass_period), "edge_lag_h": float(e.lag_h),
                          "buoy_lag_h": lag * STEP_HOURS, "buoy_r": value, "buoy_r_at_zero": float(r[max_lag])})
    edge_table = pd.DataFrame(edge_rows).sort_values(["source", "distance_km"])
    edge_table.to_csv(RESULTS / "14_buoy_edges.csv", index=False, float_format="%.4g")
    # pairs of buoys without an edge in either direction, as a comparison
    linked = {frozenset((r.source, r.target)) for r in edge_table.itertuples()}
    unlinked = []
    for i, a in enumerate(stations):
        for b in stations[i + 1:]:
            if frozenset((a, b)) not in linked:
                unlinked.append(V.best_lag(*V.lagged_correlation(anomalies[a], anomalies[b], max_lag))[1])
    diff = edge_table.buoy_lag_h - edge_table.edge_lag_h
    forward = edge_table.buoy_lag_h > 0
    fit = np.corrcoef(edge_table.edge_lag_h, edge_table.buoy_lag_h)[0, 1]
    lines += [
        "", "## Output validation: edges against the delay between the buoys", "",
        f"{len(edge_table)} edges of the network join the nodes of two buoys. For each, the wave height of the "
        "target buoy is correlated with the wave height of the source buoy at every delay from -14 to 14 "
        "days, after the mean of the calendar month is removed. The delay with the largest correlation is the "
        "travel time that the buoys give. A positive delay means that the target follows the source, as the "
        "edge says. No ERA5 data enter this delay.", "",
        "| Source | Target | Distance (km) | q | Strict network | Travel time of the edge (h) | Delay between the "
        "buoys (h) | Correlation at that delay |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in edge_table.itertuples():
        lines.append(f"| {r.source} | {r.target} | {r.distance_km:,.0f} | {r.q:.2f} | {'yes' if r.strict else 'no'} | "
                     f"{r.edge_lag_h:.0f} | {r.buoy_lag_h:.0f} | {r.buoy_r:.2f} |")
    lines += [
        "",
        f"- Direction: the target buoy follows the source buoy for {int(forward.sum())} of the {len(edge_table)} "
        "edges.",
        f"- Travel time: the delay between the buoys differs from the travel time of the edge by a median of "
        f"{np.median(np.abs(diff)):.0f} h, and by {AGREE_H} h or less for {int((np.abs(diff) <= AGREE_H).sum())} edges. "
        f"The buoy delay is shorter for {int((diff < 0).sum())} edges, equal for {int((diff == 0).sum())} and "
        f"longer for {int((diff > 0).sum())}. Correlation of the two over the edges: {fit:.2f}.",
        f"- The buoys give the longer delay for most edges, by a median of {np.median(diff):.0f} h over all "
        "edges. This agrees with step 11, in which the travel times of the edges are somewhat shorter than "
        "the travel time of the swell that carries most of the energy.",
        f"- The {len(unlinked)} pairs of buoys without an edge have a largest correlation of "
        f"{np.nanmedian(unlinked):.2f} in the median, against {edge_table.buoy_r.median():.2f} for the pairs "
        "with an edge.",
        "- The buoy delay comes from the total wave height. A storm that moves from one buoy to the next "
        "raises the wave height at both, so this delay has the same weakness as the edges and does not "
        "separate swell from a moving storm.",
        "- All buoys lie in the North Pacific between 17 N and 57 N. The edges of the Southern Ocean and "
        "of the tropics are not validated.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "14_validation_summary.md").write_text(text)
    print(text)

    # ---- figures ---------------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, model, buoy, limit, unit, name, fit_ in (
            (axes[0], all_model, all_buoy, 12, "m", "wave height", pooled),
            (axes[1], all_model_p, all_buoy_p, 25, "s", "peak period", pooled_p)):
        ok = np.isfinite(model) & np.isfinite(buoy)
        h = ax.hexbin(buoy[ok], model[ok], gridsize=70, extent=(0, limit, 0, limit), bins="log", cmap="viridis",
                      mincnt=1)
        ax.plot([0, limit], [0, limit], color="white", lw=1)
        ax.set_xlim(0, limit)
        ax.set_ylim(0, limit)
        ax.set_xlabel(f"buoy ({unit})")
        ax.set_ylabel(f"ERA5 at the node ({unit})")
        ax.set_title(f"{name}: correlation {fit_['r']:.2f}, bias {fit_['bias']:+.2f} {unit}", loc="left", fontsize=10)
        fig.colorbar(h, ax=ax, label="time steps")
    fig.savefig(RESULTS / "14_era5_buoys.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    draw_buoy_edges(edge_table)


if __name__ == "__main__":
    main()
