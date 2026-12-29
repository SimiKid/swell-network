"""
Numbers for the scenes on the season, El Niño and the answers, counted once and kept in data/processed/video/change.npz.

The link measure of the far sources per half of the year, as in
`pipeline/ext_far_slices.py`, and the in-strength per year with its correlation
with the El Niño index, as in `pipeline/16_el_nino.py`. Both print the values
that the result files give, so that they can be compared.
"""

import numpy as np
import pandas as pd

import stage as T
from src import arrivals as A
from src import elnino as E
from src import enso
from src import slices as S
from src.events import EVENT_FILE, event_matrix, load_events
from src.masks import load_masks, node_table
from src.era5 import PROJECT_YEARS
from src.network import NETWORK_FILE, load_network

FILE = T.WORK / "change.npz"
FAR_SOURCES = T.ROOT / "data/processed/far_sources.csv"


def refresh():
    """Count the numbers again when they are missing or older than the events, the network or the far sources."""
    if not T.is_current(FILE, EVENT_FILE, NETWORK_FILE, FAR_SOURCES):
        main()


def load():
    """The numbers of the current run."""
    refresh()
    return np.load(FILE)


def main():
    masks = load_masks()
    nodes = node_table(masks)
    lat, lon = nodes.latitude.to_numpy(), nodes.longitude.to_numpy()
    first, out = PROJECT_YEARS[0], {}
    n_quarters = 4 * len(PROJECT_YEARS)
    events, _, times = load_events()
    stamp = pd.DatetimeIndex(times)

    far = pd.read_csv(FAR_SOURCES)
    far = far[far.pass_speed & far.pass_land].reset_index(drop=True)
    quarter = S.quarter_index(stamp.year, stamp.month, first)
    table = event_matrix(events, len(times), len(nodes))
    names = ["Hawaii, south side", "California"]
    target = np.array([int(far.target_node[far.target == n].iloc[0]) for n in names])
    _, period = A.period_at(masks, target)
    arrivals, _ = A.arrival_events(period, stamp.month.to_numpy())
    last = int(stamp.year[np.isfinite(period).any(1)].max())
    halves = S.half_year_quarters(np.arange(first, last), first)
    for k, name in enumerate(names):
        src = far[far.target == name].source.to_numpy()
        steps = np.flatnonzero(arrivals[:, k])
        window, _ = A.best_windows(table[:, src], steps)
        hit = S.matches(table[:, src], steps, np.arange(len(src)), window)
        counts = S.count_per_quarter(hit, quarter[steps], n_quarters)
        step_of, source_of = np.nonzero(table[:, src])
        n_source = np.zeros((len(src), n_quarters), np.float32)
        np.add.at(n_source, (source_of, quarter[step_of]), 1)
        n_target = np.bincount(quarter[steps], minlength=n_quarters).astype(np.float32)[None, :]
        across = np.sign(lat[src]) == -np.sign(lat[target[k]])
        for half, q_of in zip(("summer", "winter"), halves):
            q_of = np.asarray(q_of).ravel()
            c, a, b = (v[:, q_of].sum(1, dtype=np.float64) for v in (counts, n_source, n_target))
            q = np.where((a > 0) & (b > 0), c / np.sqrt(np.maximum(a * b, 1)), 0)
            print(
                name,
                half,
                "share from across the equator",
                round(100 * q[across].sum() / q.sum(), 1),
                "sum",
                round(q[across].sum(), 1),
            )
            out[f"{half}_{k}"] = q
        out[f"source_{k}"] = src

    edges, nodes = load_network()
    edges = edges[["source", "target", "q", "window_steps", "pass_period"]]
    years = np.arange(first, PROJECT_YEARS[-1])
    counted = S.count_edges(edges, events[["node_id", "step"]], times, len(nodes), first, n_quarters)
    edges = counted["edges"]
    quarters = S.year_quarters(years, first)
    strength = E.year_strength(
        S.group(counted["counts"], quarters),
        S.group(counted["node_events"], quarters),
        edges.source.to_numpy(np.int64),
        edges.target.to_numpy(np.int64),
        len(nodes),
    )
    ids = np.flatnonzero(nodes.tested.to_numpy(bool))
    index = enso.year_index(years)
    r = E.correlations(strength[ids].T, index)[0]
    tropics = np.abs(lat[ids]) <= 20
    print(
        "centre",
        r[tropics & (lon[ids] >= 180) & (lon[ids] < 240)].mean(),
        "far east",
        r[tropics & (lon[ids] >= 240)].mean(),
    )
    FILE.parent.mkdir(parents=True, exist_ok=True)
    np.savez(FILE, ids=ids, r=r, strength=strength[ids], index=index, years=years, **out)


if __name__ == "__main__":
    main()
