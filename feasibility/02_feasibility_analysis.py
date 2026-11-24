#!/usr/bin/env python3
"""
Swell network feasibility test, step 2: clean the data, build swell events,
test whether lagged links between grid cells look like travelling swell, and
compare with buoys.

Usage:
  python 02_feasibility_analysis.py                 # uses ./data, writes ./results
  python 02_feasibility_analysis.py DATA_DIR OUT_DIR
"""
import gzip
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results"

# ---- settings --------------------------------------------------------------
TARGET_RES = 2.0        # degrees; finer grids are block-averaged to this
EVENT_PCT = 95          # swell height percentile, per cell and calendar month
MIN_PERIOD = 10.0       # s, long-period swell only
BUOY_MIN_PERIOD = 12.0  # s, dominant period at buoys
MAX_LAG_DAYS = 14
N_SURR = 20             # surrogate runs for the significance threshold
SURR_NODES = 300        # nodes used per surrogate run
SIG_PCT = 99.9          # percentile of the surrogate distribution
SPEED_RANGE = (500.0, 1700.0)   # km/day, deep-water swell of about 8 to 25 s
SOURCE_POINT = (46.0, 180.0)    # North Pacific storm track, for the lag map
FALLBACK_POS = {  # approximate, used only if the NOAA station table is missing
    "46035": (57.0, -177.7), "46066": (52.8, -155.0), "46001": (56.3, -148.0),
    "46005": (46.1, -131.0), "46002": (42.6, -130.5), "46006": (40.8, -137.4),
    "46059": (38.0, -130.0), "46042": (36.8, -122.4), "46047": (32.4, -119.5),
    "51001": (23.4, -162.3), "51101": (24.3, -162.1), "51000": (23.5, -153.8),
    "51004": (17.5, -152.3),
}
report = []


def say(text=""):
    print(text)
    report.append(text)


def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


# ---- ERA5 ------------------------------------------------------------------
def find_var(ds, short, words):
    if short in ds.data_vars:
        return short
    for name, var in ds.data_vars.items():
        label = (str(var.attrs.get("long_name", "")) + " " + name).lower()
        if all(w in label for w in words):
            return name
    raise KeyError(f"variable {short} not found, file has {list(ds.data_vars)}")


def load_era5():
    files = sorted((DATA / "era5").glob("era5_swell_*.nc"))
    if not files:
        files = sorted((DATA / "era5").glob("probe_*.nc"))
    if not files:
        return None
    parts = []
    for f in files:
        ds = xr.open_dataset(f)
        ren = {}
        for old, new in (("valid_time", "time"), ("lat", "latitude"), ("lon", "longitude")):
            if old in ds.dims or old in ds.coords:
                ren[old] = new
        ds = ds.rename(ren)
        for extra in ("number", "expver"):
            if extra in ds.dims:
                ds = ds.isel({extra: 0})
        keep = [find_var(ds, "shts", ("swell", "height")), find_var(ds, "mpts", ("swell", "period"))]
        ds = ds[keep].rename({keep[0]: "shts", keep[1]: "mpts"})
        parts.append(ds.drop_vars([c for c in ds.coords if c not in ("time", "latitude", "longitude")]).load())
    ds = xr.concat(parts, dim="time").sortby("time")
    ds = ds.isel(time=~ds.get_index("time").duplicated())
    ds = ds.assign_coords(longitude=ds.longitude % 360).sortby("longitude").sortby("latitude")
    res = float(np.abs(np.diff(ds.latitude.values)).mean())
    say(f"- files: {len(files)} ({', '.join(f.name for f in files)})")
    say(f"- period: {str(ds.time.values[0])[:16]} to {str(ds.time.values[-1])[:16]}, {ds.sizes['time']} time steps")
    step_h = np.median(np.diff(ds.time.values).astype('timedelta64[h]').astype(int))
    say(f"- time step: {step_h:.0f} h; grid as delivered: {res:.2f} degrees, "
        f"{ds.sizes['latitude']} x {ds.sizes['longitude']} cells")
    if res < TARGET_RES * 0.75:
        k = int(round(TARGET_RES / res))
        ds = ds.coarsen(latitude=k, longitude=k, boundary="trim").mean(skipna=True)
        say(f"- block-averaged {k} x {k} to {TARGET_RES:.0f} degrees: "
            f"{ds.sizes['latitude']} x {ds.sizes['longitude']} cells")
    return ds, float(step_h)


def build_events(h, p, months, min_period):
    """Event = peak of each run above the cell's monthly percentile with long period."""
    T, N = h.shape
    thr = np.full((12, N), np.nan, np.float32)
    for m in range(1, 13):
        sel = months == m
        if sel.any():
            thr[m - 1] = np.nanpercentile(h[sel], EVENT_PCT, axis=0)
    exceed = (h > thr[months - 1]) & (p >= min_period)
    events = np.zeros((T, N), bool)
    for j in range(N):
        x = exceed[:, j].astype(np.int8)
        if not x.any():
            continue
        d = np.diff(np.concatenate(([0], x, [0])))
        for s, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
            events[s + int(np.nanargmax(h[s:e, j])), j] = True
    return events, exceed


def lag_scan(E, max_lag):
    """For every ordered pair i -> j: best lag (i first) and normalised count there.
    Counts are summed over the lag and its two neighbours (tolerance of one step)."""
    Ef = E.astype(np.float32)
    T, N = Ef.shape
    n = Ef.sum(0)
    norm = np.sqrt(np.outer(n, n))
    norm[norm == 0] = np.inf
    def c(lag):
        if lag < 0 or lag > max_lag + 1:
            return np.zeros((N, N), np.float32)
        return Ef[: T - lag].T @ Ef[lag:]
    best_q = np.zeros((N, N), np.float32)
    best_lag = np.zeros((N, N), np.int16)
    prev, cur = np.zeros((N, N), np.float32), c(0)
    for lag in range(0, max_lag + 1):
        nxt = c(lag + 1)
        q = (prev + cur + nxt) / norm
        better = q > best_q
        best_q[better] = q[better]
        best_lag[better] = lag
        prev, cur = cur, nxt
    return best_q, best_lag


def surrogate_threshold(E, max_lag, rng):
    T, N = E.shape
    pool = []
    for _ in range(N_SURR):
        idx = rng.choice(N, size=min(N, SURR_NODES), replace=False)
        S = np.empty((T, len(idx)), bool)
        for k, j in enumerate(idx):
            S[:, k] = np.roll(E[:, j], rng.integers(T // 8, T - T // 8))
        q, _ = lag_scan(S, max_lag)
        off = ~np.eye(len(idx), dtype=bool)
        pool.append(q[off])
    return float(np.percentile(np.concatenate(pool), SIG_PCT))


# ---- buoys -----------------------------------------------------------------
def station_positions():
    pos = dict(FALLBACK_POS)
    table = DATA / "buoys" / "station_table.txt"
    source = "fallback positions (approximate)"
    if table.exists():
        pat = re.compile(r"([\d.]+)\s+([NS])\s+([\d.]+)\s+([EW])")
        for line in table.read_text(errors="replace").splitlines():
            if line.startswith("#") or "|" not in line:
                continue
            m = pat.search(line)
            if m:
                lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
                lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
                pos[line.split("|")[0].strip()] = (lat, lon)
        source = "NOAA station table"
    return pos, source


def read_buoy_year(path):
    with gzip.open(path, "rt", errors="replace") as fh:
        lines = fh.read().splitlines()
    header = lines[0].lstrip("#").split()
    rows = [ln.split() for ln in lines[1:] if ln and not ln.startswith("#")]
    rows = [r for r in rows if len(r) == len(header)]
    df = pd.DataFrame(rows, columns=header)
    ycol = "YY" if "YY" in df else "YYYY"
    year = df[ycol].astype(int)
    year = year.where(year > 100, year + 1900)
    minute = df["mm"].astype(int) if "mm" in df else 0
    idx = pd.to_datetime(dict(year=year, month=df["MM"].astype(int), day=df["DD"].astype(int),
                              hour=df["hh"].astype(int), minute=minute))
    out = pd.DataFrame({"WVHT": pd.to_numeric(df["WVHT"], errors="coerce").values,
                        "DPD": pd.to_numeric(df["DPD"], errors="coerce").values}, index=idx)
    out[out >= 99] = np.nan            # NDBC missing-value codes
    return out


def load_buoy(station, grid_time):
    files = sorted((DATA / "buoys").glob(f"{station}h*.txt.gz"))
    if not files:
        return None
    raw = pd.concat([read_buoy_year(f) for f in files]).sort_index()
    raw = raw[~raw.index.duplicated()]
    six = raw.copy()
    six.index = six.index + pd.Timedelta(hours=3)     # bin = +-3 h around 00/06/12/18
    six = six.resample("6h").mean().reindex(grid_time)
    return raw, six, [int(f.name[len(station) + 1: len(station) + 5]) for f in files]


# ---- main ------------------------------------------------------------------
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    t_start = time.time()
    say("# Swell network feasibility test")
    say()
    say(f"Data folder: `{DATA}`")
    say()
    say("## 1. ERA5 swell fields")
    loaded = load_era5()
    if loaded is None:
        say("- NO ERA5 FILES FOUND. Run 01_download_data.py first.")
        (OUT / "feasibility_report.md").write_text("\n".join(report) + "\n")
        return
    ds, step_h = loaded
    steps_per_day = int(round(24 / step_h))
    tindex = pd.DatetimeIndex(ds.time.values)
    lats, lons = ds.latitude.values, ds.longitude.values
    H = ds.shts.values.astype(np.float32)
    P = ds.mpts.values.astype(np.float32)
    T, ny, nx = H.shape
    valid = np.isfinite(H).mean(0)
    ocean = valid >= 0.99
    say(f"- cells: {ny * nx} total, {int(ocean.sum())} ocean cells with at least 99% valid data, "
        f"{int((valid == 0).sum())} land, {int(((valid > 0) & ~ocean).sum())} partly missing (ice or coast)")
    LAT, LON = np.meshgrid(lats, lons, indexing="ij")
    nlat, nlon = LAT[ocean], LON[ocean]
    h, p = H[:, ocean], P[:, ocean]
    N = h.shape[1]
    say(f"- swell height: median {np.nanmedian(h):.2f} m, 99th percentile {np.nanpercentile(h, 99):.2f} m; "
        f"swell period: median {np.nanmedian(p):.1f} s")

    say(f"- time steps with swell period of at least {MIN_PERIOD:.0f} s: {100 * np.nanmean(p >= MIN_PERIOD):.0f}%")

    say()
    say("## 2. Swell events")
    E, exceed = build_events(h, p, tindex.month.values, MIN_PERIOD)
    n_ev = E.sum(0)
    years = (tindex[-1] - tindex[0]).days / 365.25
    say(f"- rule: swell height above the cell's own {EVENT_PCT}th percentile for that calendar month, "
        f"swell period at least {MIN_PERIOD:.0f} s, consecutive steps merged into one event at the peak")
    say(f"- event table: {T} time steps x {N} cells, {int(E.sum())} events")
    say(f"- events per cell: median {np.median(n_ev):.0f}, min {n_ev.min()}, max {n_ev.max()} "
        f"({np.median(n_ev) / max(years, 0.1):.1f} per year); cells without events: {int((n_ev == 0).sum())}")
    by_month = pd.Series(E.sum(1), index=tindex).groupby(tindex.month).sum()
    say(f"- share of events per month (even spread would be 8.3% each): "
        + ", ".join(f"{m}: {100 * v / by_month.sum():.0f}%" for m, v in by_month.items()))

    say()
    say("## 3. Lagged links")
    max_lag = MAX_LAG_DAYS * steps_per_day
    t0 = time.time()
    q, lag = lag_scan(E, max_lag)
    t_scan = time.time() - t0
    thr = surrogate_threshold(E, max_lag, rng)
    np.fill_diagonal(q, 0)
    sig = q > thr
    lag_days = lag / steps_per_day
    D = gc_km(nlat[:, None], nlon[:, None], nlat[None, :], nlon[None, :])
    half = 0.5 / steps_per_day
    lo = SPEED_RANGE[0] * np.clip(lag_days - half, 0, None)
    hi = SPEED_RANGE[1] * (lag_days + half)
    plausible = (D >= lo) & (D <= hi)
    off = ~np.eye(N, dtype=bool)
    directed = sig & (lag >= 1)
    say(f"- lag scan over 0 to {MAX_LAG_DAYS} days for {N * (N - 1):,} ordered pairs: {t_scan:.0f} s")
    say(f"- significance threshold from {N_SURR} shifted surrogates ({SIG_PCT}th percentile): q > {thr:.3f}")
    say(f"- significant links: {int(sig.sum()):,} of {int(off.sum()):,} ordered pairs "
        f"({100 * sig.sum() / off.sum():.1f}%; {100 - SIG_PCT:.1f}% expected by chance)")
    say(f"- of these, same-time links (lag 0): {int((sig & (lag == 0)).sum()):,}; "
        f"directed links (lag of 6 h or more): {int(directed.sum()):,}")
    if directed.sum() > 0:
        base = plausible[off & ~sig & (lag >= 1)].mean()
        say(f"- directed links whose distance and lag fit swell speeds of "
            f"{SPEED_RANGE[0]:.0f} to {SPEED_RANGE[1]:.0f} km/day: "
            f"{100 * plausible[directed].mean():.0f}% (non-significant pairs: {100 * base:.0f}%)")
        far = directed & (lag_days >= 1.0)
        if far.sum() > 0:
            speed = D[far] / lag_days[far]
            say(f"- implied speed for directed links with a lag of 1 day or more: median {np.median(speed):.0f} km/day "
                f"(middle half {np.percentile(speed, 25):.0f} to {np.percentile(speed, 75):.0f}); "
                f"swell of 12 to 20 s travels 810 to 1350 km/day")
    # sources and sinks: outgoing minus incoming directed links per cell
    out_deg, in_deg = directed.sum(1), directed.sum(0)
    net = out_deg.astype(int) - in_deg.astype(int)
    top_src = np.argsort(-net)[:5]
    top_snk = np.argsort(net)[:5]
    say("- strongest net sources (outgoing minus incoming links): "
        + "; ".join(f"{nlat[k]:.0f} N {nlon[k]:.0f} E ({net[k]:+d})" for k in top_src))
    say("- strongest net sinks: "
        + "; ".join(f"{nlat[k]:.0f} N {nlon[k]:.0f} E ({net[k]:+d})" for k in top_snk))
    box = (np.abs(nlat - SOURCE_POINT[0]) <= 8) & (np.abs(nlon - SOURCE_POINT[1]) <= 25)
    src = int(np.flatnonzero(box)[np.argmax(out_deg[box])]) if box.any() else int(np.argmax(out_deg))
    say(f"- example source cell at {nlat[src]:.0f} N, {nlon[src]:.0f} E: {int(out_deg[src])} outgoing directed links, "
        f"{int(in_deg[src])} incoming")

    # figures
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.4))
    land_bg = np.where(ocean, np.nan, 1.0)
    ax = axes[0]
    grid = np.full((ny, nx), np.nan)
    grid[ocean] = net
    vmax = max(1, int(np.percentile(np.abs(net), 99)))
    ax.pcolormesh(lons, lats, land_bg, cmap="Greys", vmin=0, vmax=3, shading="nearest")
    im = ax.pcolormesh(lons, lats, grid, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="nearest")
    plt.colorbar(im, ax=ax, label="outgoing minus incoming links")
    ax.set_title("Net sources (red) and sinks (blue) of swell links")
    ax = axes[1]
    grid = np.full((ny, nx), np.nan)
    grid[ocean] = np.where(sig[src] & (lag[src] >= 1), lag_days[src], np.nan)
    ax.pcolormesh(lons, lats, land_bg, cmap="Greys", vmin=0, vmax=3, shading="nearest")
    im = ax.pcolormesh(lons, lats, grid, cmap="viridis", shading="nearest")
    ax.plot(nlon[src], nlat[src], marker="*", color="red", markersize=16, markeredgecolor="white")
    plt.colorbar(im, ax=ax, label="lag after the source cell (days)")
    ax.set_title("Cells reached from one source cell (star), coloured by lag")
    for ax in axes:
        ax.set_xlabel("longitude (degrees east)")
        ax.set_ylabel("latitude (degrees north)")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_sources_and_lag_map.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.6))
    ii, jj = np.nonzero(directed)
    if len(ii) > 40000:
        pick = rng.choice(len(ii), 40000, replace=False)
        ii, jj = ii[pick], jj[pick]
    jitter = rng.uniform(-0.1, 0.1, len(ii))
    ax.scatter(lag_days[ii, jj] + jitter, D[ii, jj], s=2, alpha=0.15, color="#2a6f97", rasterized=True)
    x = np.linspace(0, MAX_LAG_DAYS, 50)
    for period, style in ((12, "--"), (20, ":")):
        v = 9.81 * period / (4 * np.pi) * 86.4
        ax.plot(x, v * x, style, color="black", label=f"{period} s swell ({v:.0f} km/day)")
    ax.set_ylim(0, max(1000.0, float(D[directed].max()) * 1.05) if directed.any() else 10000)
    ax.set_xlabel("lag (days)")
    ax.set_ylabel("distance between cells (km)")
    ax.set_title("Significant directed links: distance against lag")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_distance_vs_lag.png", dpi=130)
    plt.close(fig)

    nodes = pd.DataFrame({"node": np.arange(N), "lat": nlat, "lon": nlon, "events": n_ev})
    nodes.to_csv(OUT / "nodes.csv", index=False)
    ii, jj = np.nonzero(sig)
    edges = pd.DataFrame({"source": ii, "target": jj, "lag_days": lag_days[ii, jj],
                          "q": np.round(q[ii, jj], 4), "distance_km": np.round(D[ii, jj])})
    edges.to_csv(OUT / "edges.csv.gz", index=False)

    say()
    say("## 4. Buoys")
    pos, pos_source = station_positions()
    stations = sorted({f.name[:5] for f in (DATA / "buoys").glob("*h*.txt.gz")})
    say(f"- stations with files: {len(stations)}; positions from: {pos_source}")
    rows, best = [], None
    for st in stations:
        if st not in pos:
            say(f"- {st}: no position, skipped")
            continue
        raw, six, yrs = load_buoy(st, tindex)
        la, lo = pos[st][0], pos[st][1] % 360
        d = gc_km(la, lo, nlat, nlon)
        cell = int(np.argmin(d))
        both = six["WVHT"].notna().values & np.isfinite(h[:, cell])
        cover = six["WVHT"].notna().mean()
        r = np.corrcoef(six["WVHT"].values[both], h[both, cell])[0, 1] if both.sum() > 50 else np.nan
        bh = six["WVHT"].values.astype(np.float32)[:, None]
        bp = six["DPD"].values.astype(np.float32)[:, None]
        if np.isfinite(bh).sum() > 200:
            be, _ = build_events(bh, np.nan_to_num(bp, nan=0.0), tindex.month.values, BUOY_MIN_PERIOD)
            bt = np.flatnonzero(be[:, 0])
            near = np.convolve(E[:, cell].astype(int), np.ones(2 * steps_per_day + 1, int), "same") > 0
            hit = near[bt].mean() if len(bt) else np.nan
            chance = near.mean()
        else:
            bt, hit, chance = [], np.nan, np.nan
        rows.append((st, la, pos[st][1], f"{min(yrs)}-{max(yrs)} ({len(yrs)} files)", len(raw),
                     100 * raw["WVHT"].isna().mean(), 100 * cover, d[cell], r, len(bt), 100 * hit, 100 * chance))
        if best is None or (np.isfinite(r) and cover > best[1]):
            best = (st, cover, six, cell)
    say()
    say("| Station | Lat | Lon | Years | Raw rows | Missing codes | 6 h coverage | Cell distance | "
        "Correlation with ERA5 | Buoy events | Matched by ERA5 event within 1 day | Match by chance |")
    say("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r_ in rows:
        say(f"| {r_[0]} | {r_[1]:.1f} | {r_[2]:.1f} | {r_[3]} | {r_[4]:,} | {r_[5]:.0f}% | {r_[6]:.0f}% | "
            f"{r_[7]:.0f} km | {r_[8]:.2f} | {r_[9]} | {r_[10]:.0f}% | {r_[11]:.0f}% |")
    if best is not None:
        st, _, six, cell = best
        fig, ax = plt.subplots(figsize=(10, 3.8))
        win = slice(0, min(T, 120 * steps_per_day))
        ax.plot(tindex[win], six["WVHT"].values[win], color="#bc4749", lw=1.2, label=f"buoy {st}: wave height")
        ax.plot(tindex[win], h[win, cell], color="#2a6f97", lw=1.2, label="ERA5 swell height, nearest cell")
        ax.set_ylabel("height (m)")
        ax.set_title("Buoy against ERA5, first 120 days")
        ax.legend(frameon=False)
        fig.autofmt_xdate()
        fig.tight_layout()
        fig.savefig(OUT / "fig3_buoy_vs_era5.png", dpi=130)
        plt.close(fig)

    say()
    say("## 5. Checks")
    def check(label, ok, detail):
        say(f"- {'PASS' if ok else 'FAIL'}: {label} ({detail})")
    check("ERA5 loads as a regular 6-hourly grid", abs(step_h - 6) < 0.01 and N >= 500,
          f"{step_h:.0f} h steps, {N} ocean cells")
    check("enough events per cell", np.median(n_ev) >= 20, f"median {np.median(n_ev):.0f}")
    share = sig.sum() / off.sum()
    check("more links than chance", share > 5 * (1 - SIG_PCT / 100), f"{100 * share:.1f}% against {100 - SIG_PCT:.1f}%")
    if directed.sum() > 0:
        pl, bl = plausible[directed].mean(), plausible[off & ~sig & (lag >= 1)].mean()
        check("links fit swell travel times", pl >= bl + 0.2, f"{100 * pl:.0f}% against {100 * bl:.0f}% for other pairs")
        far = directed & (lag_days >= 1.0)
        if far.sum() > 0:
            med = float(np.median(D[far] / lag_days[far]))
            check("implied speed is in the swell range", 600 <= med <= 1500, f"median {med:.0f} km/day")
    if rows:
        cov = np.array([r_[6] for r_ in rows]); cor = np.array([r_[8] for r_ in rows], float)
        hit = np.array([r_[10] for r_ in rows], float); ch = np.array([r_[11] for r_ in rows], float)
        check("buoys have usable records", (cov >= 70).sum() >= min(5, len(rows)),
              f"{int((cov >= 70).sum())} of {len(rows)} stations with at least 70% coverage")
        check("buoy wave height follows ERA5 swell", np.nanmedian(cor) >= 0.6, f"median correlation {np.nanmedian(cor):.2f}")
        check("buoy events are matched by ERA5 events", np.nanmedian(hit) >= 2 * np.nanmedian(ch),
              f"median {np.nanmedian(hit):.0f}% against {np.nanmedian(ch):.0f}% by chance")
    else:
        say("- no buoy files found")

    say()
    say(f"Run time: {time.time() - t_start:.0f} s. Figures and tables are in `{OUT.name}/`.")
    (OUT / "feasibility_report.md").write_text("\n".join(report) + "\n")


if __name__ == "__main__":
    main()
