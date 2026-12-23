#!/usr/bin/env python3
"""
Step 17: a network drawn from the map alone, tested against the network of today.

Could the same question be answered for a time without wave data, for example
one million years ago? Then only the map is left. The hypothesis is that the
map and the position of the storm belts are enough to find the sources of a
coast. This step draws a network from four rules that need no wave data
(`src/geography.py`) and tests it today, where the real network is known.

It reports:
- how many of the real edges and sources the rules find, and how many of those
  that they name are real, for the whole network and for the four coasts,
- what every rule adds,
- the direction of the named edges between two buoys against the buoys,
- how much the result depends on the two numbers in the rules, the longest
  distance and the edge of the storm belt.
The last point carries over to another time: the map of one million years ago
is nearly the map of today on this grid, so the rules would draw nearly the
same network, and the numbers that could have been different are those that
nobody can check.

The hypothesis is not blind. The rules were written with the real network in
mind, and a first trial had shown the outcome before this step was written.

Usage, from the repository root:
  python pipeline/17_geography_network.py

Writes:
  results/17_geography_summary.md      the comparison
  results/17_geography_coasts.csv      one row per coast and version of the rules
  results/17_geography_coasts.png      sources by the rules against the real sources at the four coasts

Needs steps 2, 3, 4 and 6. Uses no random numbers.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import geography as G  # noqa: E402
from src import sources as S  # noqa: E402
from src import validation as V  # noqa: E402
from src.era5 import RESULTS  # noqa: E402
from src.maps import node_grid  # noqa: E402
from src.masks import load_masks  # noqa: E402
from src.network import load_network  # noqa: E402

OTHER_KM = (3000.0, 4000.0, 6000.0, 7000.0)     # other longest distances
OTHER_BELTS = (20.0, 25.0, 35.0, 40.0)          # other edges of the storm belt
CLASSES = (("real, found by the rules", "#1f4e79"), ("real, missed", "#e08e45"), ("named, but not real", "#c9d6e2"))


def percent(value):
    """A share as text."""
    return "none" if np.isnan(value) else f"{100 * value:.0f}%"


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    masks = load_masks()
    edges, nodes = load_network()
    n = len(nodes)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    tested = np.flatnonzero(nodes.tested.to_numpy(bool))
    s, t, km = G.open_water_pairs(lat[tested], lon[tested], masks.category.values, masks.latitude.values,
                                  masks.longitude.values, max(OTHER_KM))
    s, t = tested[s], tested[t]                          # back to node ids
    real_s, real_t = edges.source.to_numpy(np.int64), edges.target.to_numpy(np.int64)
    strict = edges.pass_period.to_numpy(bool)
    real_keys = real_s * n + real_t
    coasts = [(name, S.coast_node(lat, lon, nodes.tested.to_numpy(bool), la, lo)) for name, la, lo in S.COASTS]
    pairs = V.buoy_pairs()

    versions = [(rule, {"n_rules": k + 1}) for k, rule in enumerate(G.RULES)]
    versions += [(f"at most {km_:,.0f} km", {"max_km": km_}) for km_ in OTHER_KM]
    versions += [(f"storm belt from {deg:g} degrees", {"belt_deg": deg}) for deg in OTHER_BELTS]
    rows, chosen, numbers = [], None, {}
    for label, changed in versions:
        ok = G.follow_rules(s, t, km, lat, lon, **changed)
        vs, vt = s[ok], t[ok]
        keys = vs * n + vt
        found, right = G.score(keys, real_keys)
        n_buoy, n_right = V.edges_with_the_buoys(vs, vt, pairs, n)
        numbers[label] = {"edges": len(vs), "found": found, "right": right, "buoy_edges": n_buoy,
                          "buoy_right": n_right, "keys": keys}
        for name, node in coasts:
            f, r = G.score(vs[vt == node], real_s[real_t == node])
            f_strict, r_strict = G.score(vs[vt == node], real_s[(real_t == node) & strict])
            rows.append({"rules": label, "coast": name, "named": int((vt == node).sum()),
                         "real": int((real_t == node).sum()), "found": f, "right": r,
                         "found_strict": f_strict, "right_strict": r_strict})
        if label == G.RULES[-1]:
            chosen = vs, vt
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "17_geography_coasts.csv", index=False, float_format="%.4g")

    all_rules = G.RULES[-1]
    base = numbers[all_rules]
    vs, vt = chosen
    strict_found, strict_right = G.score(base["keys"], real_keys[strict])
    out_r = spearmanr(np.bincount(vs, minlength=n)[tested], np.bincount(real_s, minlength=n)[tested]).statistic
    in_r = spearmanr(np.bincount(vt, minlength=n)[tested], np.bincount(real_t, minlength=n)[tested]).statistic
    n_pairs = len(tested) * (len(tested) - 1)
    at = table[table.rules == all_rules].set_index("coast")

    aus, aus_node = coasts[-1]
    east_of_coast = int((lon[real_s[real_t == aus_node]] >= lon[aus_node]).sum())
    ca_node = coasts[1][1]
    missed = np.setdiff1d(real_s[real_t == ca_node], vs[vt == ca_node])
    low = int((np.abs(lat[missed]) <= abs(lat[ca_node])).sum())

    lines = [
        "# A network drawn from the map alone",
        "",
        "Hypothesis: the map and the position of the storm belts are enough to find the sources of a coast. If "
        "that is true, the sources can be named for a time without wave data. It is tested today, where the "
        "real network is known.",
        "",
        "An edge from A to B is drawn when four rules hold: the path is open water (the land filter of the "
        f"network) and at most {G.MAX_KM:,.0f} km long, A lies more than {G.BELT_DEG:g} degrees from the equator, B "
        "lies nearer to the equator than A, and B lies further east than A. No event, no wave height and no "
        "direction of a swell is used.",
        "",
        "The test is not blind. The rules were written with the real network in mind, and a first trial had "
        "shown the outcome before this step was written. This favours the rules.",
        "",
        "Found: share of the real edges or sources that the rules name. Right: share of the named ones that are "
        "real.",
        "",
        "## The four coasts and the whole network",
        "",
        "| | Real sources | Named by the rules | Found | Right | Found (strict network) | Right (strict network) |",
        "|---|---|---|---|---|---|---|",
    ]
    for name, _ in coasts:
        r = at.loc[name]
        lines.append(f"| {name} | {r.real} | {r.named} | {percent(r.found)} | {percent(r.right)} | "
                     f"{percent(r.found_strict)} | {percent(r.right_strict)} |")
    lines += [
        f"| all edges | {len(real_s):,} | {base['edges']:,} | {percent(base['found'])} | {percent(base['right'])} | "
        f"{percent(strict_found)} | {percent(strict_right)} |",
        "",
        "## What every rule adds",
        "",
        f"A pair of tested nodes drawn at random is an edge in {100 * len(real_s) / n_pairs:.1f}% of the cases.",
        "",
        "| Rules | Edges | Found | Right | " + " | ".join(f"{name}: found, right" for name, _ in coasts) + " |",
        "|---|---|---|---|" + "---|" * len(coasts),
    ]

    def version_row(label):
        v, c = numbers[label], table[table.rules == label].set_index("coast")
        return (f"| {label} | {v['edges']:,} | {percent(v['found'])} | {percent(v['right'])} | "
                + " | ".join(f"{percent(c.found[name])}, {percent(c.right[name])}" for name, _ in coasts) + " |")

    lines += [version_row(rule) for rule in G.RULES]
    lines += [
        "",
        "## Other numbers in the rules",
        "",
        f"The rules above use {G.MAX_KM:,.0f} km and {G.BELT_DEG:g} degrees. One number is changed at a time.",
        "",
        "| Rules | Edges | Found | Right | " + " | ".join(f"{name}: found, right" for name, _ in coasts) + " |",
        "|---|---|---|---|" + "---|" * len(coasts),
        version_row(all_rules).replace(all_rules, "as above"),
    ]
    lines += [version_row(label) for label, _ in versions[len(G.RULES):]]

    def same(label):
        """Edges that two versions of the rules share, over the edges of either."""
        a, b = base["keys"], numbers[label]["keys"]
        both = np.isin(a, b).sum()
        return both / (len(a) + len(b) - both)

    lines += [
        "",
        "## Reading",
        "",
        f"- Buoys: {base['buoy_edges']} named edges join the nodes of two buoys, and {base['buoy_right']} of them "
        "point the way the buoys show.",
        f"- Nodes: the rank correlation of the out-degree with the real one is {out_r:.2f}, and that of the "
        f"in-degree {in_r:.2f}, over the {len(tested):,} tested nodes.",
        "- The rules give the side from which a coast is fed. They cannot tell how strongly, how often, after how "
        "many days or in which season, because an edge without data has no weight and no delay.",
        f"- California: {low} of the {len(missed)} missed sources lie on the latitude of the coast or nearer to the "
        "equator, which the third rule excludes. The great circle from there bends towards the pole first, so "
        "swell can still arrive from the west.",
        f"- Eastern Australia: of the {at.real[aus]} real sources {east_of_coast} lie on the longitude of the coast or "
        "east of it, on the side that the fourth rule excludes. The rules name cells to the south-west instead, "
        "from which the way is open and little swell arrives (`results/11b_east_australia.md`).",
        f"- The storm belt is an assumption. Moving its edge from {G.BELT_DEG:g} to 25 or 35 degrees keeps "
        f"{100 * same('storm belt from 25 degrees'):.0f}% and {100 * same('storm belt from 35 degrees'):.0f}% of the "
        "edges (shared edges over the edges of either version).",
        "",
        "## One million years ago",
        "",
        "- The map would be nearly the same. Plates separate at rates from less than 2.5 cm to more than 15 cm "
        "per year (Kious and Tilling 1996, This Dynamic Earth, U.S. Geological Survey, "
        "https://pubs.usgs.gov/gip/dynamic/understanding.html), which is about 25 to 150 km in a million years. A "
        "cell of the grid is about 220 km wide at the equator.",
        "- The rules read nothing but the map and two numbers, so they would draw nearly the network of today. "
        "This is not a result about that time. It follows from the rules.",
        "- What may have been different, the position and the strength of the storm belts, enters as an assumption. "
        "No record of waves exists that could test it.",
    ]
    text = "\n".join(lines) + "\n"
    (RESULTS / "17_geography_summary.md").write_text(text)
    print(text)

    # ---- figure: the four coasts -----------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 7.2), sharex=True, sharey=True)
    cmap = ListedColormap([colour for _, colour in CLASSES])
    water = np.where(masks.node.values, 1.0, np.nan)
    for ax, (name, node) in zip(axes.ravel(), coasts):
        named, real = np.zeros(n, bool), np.zeros(n, bool)
        named[vs[vt == node]] = True
        real[real_s[real_t == node]] = True
        values = np.where(real & named, 0.0, np.where(real, 1.0, np.where(named, 2.0, np.nan)))
        ax.set_facecolor("#d8d8d8")
        ax.pcolormesh(masks.longitude, masks.latitude, water, cmap=ListedColormap(["#f7f8fa"]), shading="nearest")
        ax.pcolormesh(masks.longitude, masks.latitude, node_grid(masks, values), cmap=cmap, vmin=-0.5, vmax=2.5,
                      shading="nearest")
        ax.plot(lon[node], lat[node], marker="*", ms=13, color="#c0392b", mec="white", mew=0.8)
        ax.set_title(f"{name}: {percent(at.found[name])} found, {percent(at.right[name])} right", loc="left", fontsize=10)
        ax.set_aspect("equal")
        ax.set_xticks([120, 160, 200, 240, 280], ["120 E", "160 E", "200 E", "240 E", "280 E"])
        ax.set_yticks([-60, -30, 0, 30, 60], ["60 S", "30 S", "0", "30 N", "60 N"])
        ax.tick_params(length=0, labelsize=8, colors="#555555")
        ax.spines[:].set_visible(False)
    fig.legend(handles=[Patch(color=colour, label=label) for label, colour in CLASSES], loc="lower center", ncol=3,
               frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(RESULTS / "17_geography_coasts.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
