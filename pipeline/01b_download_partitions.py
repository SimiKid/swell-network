#!/usr/bin/env python3
"""
Optional download: the three swell partitions of ERA5 at a few coasts.

Why. The far-source extension (`pipeline/ext_far_sources.py`, `src/arrivals.py`)
finds candidate sources south of the equator for Hawaii and California, but it
cannot apply the direction filter of the network. The mean swell direction
`mdts` mixes all swell at a cell, and a far swell of low height does not turn
it. ERA5 also splits the swell part of the wave spectrum into up to three
partitions, each with its own height, mean period and mean direction. A far
swell from the south that arrives while a larger swell from the north is
running shows up as a partition of its own. With the partitions, the
extension can keep only the candidates whose swell comes from the direction
of the source. Land and sea ice are NaN. A missing partition is stored as
0, and many third partitions are tiny (in the probe of January 2005, 0.9%
of the ocean values of the third partition are 0 and 16% lie below 5 cm),
so the analysis needs a minimum height for a partition to count.

What. Nine ERA5 single-level variables: the significant height, the mean
period and the mean direction of the first, second and third swell
partition. Six-hourly, on the 2 degree grid of the main download, 2005 to
2025. The cells are the full Pacific box of the main download (default),
which holds all five target coasts, or a small box around the coast nodes
of Hawaii and California. The area does not change the queue time, only
the disk space. The box edges lie on even degrees, so the grid points are
those of `data/era5_pacific`.

How the requests run. One year of the nine variables exceeds the cost limit
of the Climate Data Store (cost 157,680 against a limit of 121,000, checked
with its costing service in December 2026), so the script sends one request
per half year, which costs about 79,000. The area does not change the cost,
only the file size. As in `pipeline/01_download_data.py`, the requests run
one after another, because Copernicus rejects parallel requests, and the
script stops at the first failed request. It starts with a one-month probe
and checks that the file holds the nine variables on the expected grid
before it sends anything else. It skips files that exist, so it can be
stopped and restarted.

Nothing is sent on import, and `--dry-run` only prints the plan.

Usage, from the repository root:
  python pipeline/01b_download_partitions.py --dry-run          # print the plan, send nothing
  python pipeline/01b_download_partitions.py --probe-only       # one month, check it, stop
  python pipeline/01b_download_partitions.py                    # full Pacific box, 2005 to 2025
  python pipeline/01b_download_partitions.py --years=2016,2017  # only these years
  python pipeline/01b_download_partitions.py --area=coasts      # only the box around Hawaii and California
  python pipeline/01b_download_partitions.py --area=38,200,16,238   # own box: north, west, south, east

Output: `data/era5_partitions/<area>/era5_partitions_YYYY_H1.nc` (January to
June) and `..._H2.nc` (July to December), the probe, and
`download_report.json` in the same folder.
"""
import argparse
import json
import os
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT_ROOT = ROOT / "data" / "era5_partitions"
REPO_CDSAPIRC = ROOT / ".cdsapirc"

DATASET = "reanalysis-era5-single-levels"
# Names as listed by the Climate Data Store for this dataset.
PARTITION_VARS = [
    f"{quantity}_of_{order}_swell_partition"
    for order in ("first", "second", "third")
    for quantity in ("significant_wave_height", "mean_wave_period", "mean_wave_direction")
]
YEARS = list(range(2005, 2026))
HALVES = (("H1", list(range(1, 7))), ("H2", list(range(7, 13))))
TIMES = ["00:00", "06:00", "12:00", "18:00"]
GRID_DEG = 2

# Target coasts of the far-source extension, as `TARGETS` in `pipeline/ext_far_sources.py`:
# latitude and longitude in degrees east, in the open water off each coast.
TARGETS = {
    "Hawaii, north side": (22, 202),
    "Hawaii, south side": (18, 202),
    "California": (36, 236),
    "central Chile": (-34, 286),
    "eastern Australia": (-34, 152),
}
# Areas are [north, west, south, east] in degrees. "coasts" holds the Hawaii and California
# targets with one cell around each. "full" is the box of data/era5_pacific and holds all five.
AREAS = {
    "coasts": [38, 200, 16, 238],
    "full": [60, 120, -60, 290],
}
PROBE_MAX_FACTOR = 1.5      # the probe may be at most 1.5 times its size without compression
RETRY_WAIT_S = 300          # pause before the one retry after a failed request


def parse_area(text):
    """
    Turn the --area value into a folder label and a box [north, west, south, east].

    A named area keeps its name as the label. An own box needs four numbers on
    multiples of 2 degrees, so that its grid points are those of the main
    download, and gets a label built from its edges.
    """
    if text in AREAS:
        return text, list(AREAS[text])
    try:
        area = [float(x) for x in text.split(",")]
    except ValueError:
        raise ValueError(f"--area must be one of {sorted(AREAS)} or four numbers north,west,south,east") from None
    if len(area) != 4:
        raise ValueError("--area needs four numbers: north,west,south,east")
    if any(v % GRID_DEG for v in area):
        raise ValueError(f"the box edges must lie on multiples of {GRID_DEG} degrees, as the grid of the main download")
    north, west, south, east = (int(v) for v in area)
    if not 90 >= north > south >= -90 or not east > west:
        raise ValueError("the box needs north > south and east > west (degrees east, 0 to 360)")
    return f"N{north}_W{west}_S{south}_E{east}", [north, west, south, east]


def grid_points(area):
    """Latitudes (north to south) and longitudes (west to east) of the 2 degree grid inside the box."""
    north, west, south, east = area
    return list(range(north, south - 1, -GRID_DEG)), list(range(west, east + 1, GRID_DEG))


def targets_in(area):
    """Names of the target coasts that lie inside the box."""
    north, west, south, east = area
    return [name for name, (lat, lon) in TARGETS.items() if south <= lat <= north and west <= lon <= east]


def era5_request(year, months, area):
    """The request for one year and the given months. Days that do not exist are ignored by the server."""
    return {
        "product_type": ["reanalysis"],
        "variable": PARTITION_VARS,
        "year": [str(year)],
        "month": [f"{m:02d}" for m in months],
        "day": [f"{d:02d}" for d in range(1, 32)],
        "time": TIMES,
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": area,
        "grid": [float(GRID_DEG), float(GRID_DEG)],
    }


def raw_mb(area, days):
    """Size of the nine variables in MB without compression: cells x time steps x 9 x 4 bytes."""
    lats, lons = grid_points(area)
    return len(lats) * len(lons) * days * len(TIMES) * len(PARTITION_VARS) * 4 / 1e6


def check_probe(path, area):
    """
    Check the probe before any further request.

    It must hold nine variables on the grid points of the box. Returns the
    long name of every variable, for the report, and a list of problems
    (empty if the probe is fine). Longitudes are compared modulo 360, because
    the server may return them as negative degrees.
    """
    import xarray as xr

    lats, lons = grid_points(area)
    with xr.open_dataset(path) as ds:
        fields = {name: str(var.attrs.get("long_name", "")) for name, var in ds.data_vars.items()
                  if {"latitude", "longitude"} <= set(var.dims)}
        got_lat = sorted(round(float(v), 3) for v in ds.latitude.values)
        got_lon = sorted(round(float(v) % 360, 3) for v in ds.longitude.values)
    problems = []
    if len(fields) != len(PARTITION_VARS):
        problems.append(f"expected {len(PARTITION_VARS)} variables, found {len(fields)}: {sorted(fields)}")
    if got_lat != sorted(float(v) for v in lats):
        problems.append(f"latitudes differ from the 2 degree grid of the box: {got_lat[:3]} ... {got_lat[-3:]}")
    if got_lon != sorted(float(v % 360) for v in lons):
        problems.append(f"longitudes differ from the 2 degree grid of the box: {got_lon[:3]} ... {got_lon[-3:]}")
    return fields, problems


def make_client():
    """
    Start the CDS client, or return None.

    A .cdsapirc in the repository root is used if present (it is git-ignored),
    as in `pipeline/01_download_data.py`. Otherwise cdsapi falls back to
    ~/.cdsapirc. An existing CDSAPI_RC variable wins.
    """
    try:
        import cdsapi
    except ImportError:
        print("cdsapi is not installed. Run: pip install cdsapi")
        return None
    if REPO_CDSAPIRC.exists() and "CDSAPI_RC" not in os.environ:
        os.environ["CDSAPI_RC"] = str(REPO_CDSAPIRC)
        print(f"Using CDS credentials from {REPO_CDSAPIRC}")
    try:
        return cdsapi.Client()
    except Exception as exc:
        print(f"Could not start the CDS client: {exc}")
        print("Check the file .cdsapirc in the repository root or in your home folder (see README.md).")
        return None


def retrieve(client, request, target, log, label):
    """
    Send one request and save the file, with one retry after a pause unless the server rejected it.

    The file is written under a temporary name first, so that an interrupted
    download is never taken for a complete one. Returns True on success.
    """
    part = target.with_name(target.name + ".part")
    for attempt in (1, 2):
        t0 = time.time()
        try:
            print(f"{label}: requesting ...")
            client.retrieve(DATASET, request, str(part))
            part.replace(target)
            mb = target.stat().st_size / 1e6
            log[label] = {"seconds": round(time.time() - t0), "mb": round(mb, 2)}
            print(f"{label}: {mb:.1f} MB in {time.time() - t0:.0f} s")
            return True
        except Exception as exc:
            error = str(exc)
            print(f"{label}: failed ({exc})")
            log[label] = {"error": error}
            if part.exists():
                part.unlink()
        if "rejected" in error.lower() or attempt == 2:
            return False
        print(f"{label}: one more attempt in {RETRY_WAIT_S // 60} minutes")
        time.sleep(RETRY_WAIT_S)
    return False


def main(argv=None):
    parser = argparse.ArgumentParser(description="Download the three ERA5 swell partitions at a few coasts.")
    parser.add_argument("--area", default="full",
                        help="full (default), coasts, or north,west,south,east on multiples of 2 degrees")
    parser.add_argument("--years", default=None, help="comma separated years, default 2005 to 2025")
    parser.add_argument("--dry-run", action="store_true", help="print the plan and the first request, send nothing")
    parser.add_argument("--probe-only", action="store_true", help="download and check the one-month probe, then stop")
    parser.add_argument("--force", action="store_true", help="continue even if the probe is larger than expected")
    args = parser.parse_args(argv)
    try:
        label, area = parse_area(args.area)
        years = [int(y) for y in args.years.split(",")] if args.years else list(YEARS)
    except ValueError as exc:
        parser.error(str(exc))

    out_dir = OUT_ROOT / label
    lats, lons = grid_points(area)
    jobs = [(year, half, months) for year in years for half, months in HALVES]
    print("== ERA5 swell partitions ==")
    print(f"area {label} {area}: {len(lats)} x {len(lons)} grid points, targets inside: {', '.join(targets_in(area)) or 'none'}")
    print(f"years {years[0]} to {years[-1]} ({len(years)}), {len(jobs)} half-year requests, one after another")
    print(f"about {raw_mb(area, 182):.0f} MB per file before compression, into {out_dir}")
    if args.dry_run:
        print("Dry run, nothing sent. The probe request (one month) would be:")
        print(json.dumps(era5_request(years[0], [1], area), indent=1))
        return

    out_dir.mkdir(parents=True, exist_ok=True)
    report_path = out_dir / "download_report.json"
    log = json.loads(report_path.read_text()) if report_path.exists() else {}
    log.pop("stopped", None)
    log["area"] = area

    def save():
        report_path.write_text(json.dumps(log, indent=2))

    missing = [(y, h, m) for y, h, m in jobs if not (out_dir / f"era5_partitions_{y}_{h}.nc").exists()]
    if not missing and not args.probe_only:
        print("All files are there.")
        return
    client = make_client()
    if client is None:
        return

    # 1. Probe: one month. Tests the account, the licence, the variable names and the grid,
    #    with one small request, before the half-year requests.
    probe = out_dir / "probe_01.nc"
    if not probe.exists():
        log["probe_year"] = years[0]
        if not retrieve(client, era5_request(years[0], [1], area), probe, log, "probe"):
            log["stopped"] = "probe failed"
            save()
            print("The probe failed. See the message above. No further request was sent.")
            return
    fields, problems = check_probe(probe, area)
    log["variables"] = fields
    probe_mb = probe.stat().st_size / 1e6
    if probe_mb > PROBE_MAX_FACTOR * raw_mb(area, 31) and not args.force:
        problems.append(f"the probe has {probe_mb:.1f} MB, more than expected, so the server may have ignored the grid")
    if problems:
        log["stopped"] = "; ".join(problems)
        save()
        print("The probe does not look right, so no further request is sent:")
        for p in problems:
            print(f"  - {p}")
        print(f"Inspect {probe}, delete it and run again (or pass --force for the size check).")
        return
    print(f"probe: {probe_mb:.1f} MB, variables: " + ", ".join(f"{k} ({v})" for k, v in fields.items()))
    save()
    if args.probe_only:
        print("Probe only: stopping here.")
        return

    # 2. The half years. Copernicus rejects parallel requests, so they run one after another,
    #    and the script stops at the first failure, so that no further requests are sent.
    for year, half, months in missing:
        target = out_dir / f"era5_partitions_{year}_{half}.nc"
        ok = retrieve(client, era5_request(year, months, area), target, log, f"{year}_{half}")
        save()
        if not ok:
            log["stopped"] = f"request for {year} {half} failed"
            save()
            print("Stopping here, so that no further requests are sent.")
            print("Wait until none of your requests is queued at Copernicus, then start again.")
            return
    print(f"\nDone. Summary written to {report_path}")


if __name__ == "__main__":
    main()
