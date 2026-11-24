# Feasibility test

Feasibility test for the Network Science HS26 final project (UZH), status 15 November 2026. It covers the North Pacific and the years 2016 to 2019. The project covers the whole Pacific from 2005 to 2025 and is described in the README of the repository root.

## Question

Which ocean regions generate the swell that reaches a given coast? Can a network of synchronised swell events recover these source regions and the travel times?

## Network

Nodes are ocean grid cells of the North Pacific on a 2 degree grid. A directed edge runs from cell A to cell B when large-swell events at A are followed by large-swell events at B within 14 days more often than chance allows.

## Data

| Source | Content | Access |
|---|---|---|
| ERA5 reanalysis, Copernicus Climate Data Store | Total swell height, period and direction, every 6 hours, 0 to 60 N and 120 E to 110 W | Free account, licence CC-BY-4.0 |
| NOAA NDBC buoys | Hourly wave height and dominant period at 13 North Pacific stations | No account, public domain |

The data is not part of the repository. `pipeline/01_download_data.py` fetches it into `data/` in the repository root.

## Status of the feasibility test (15 November 2026)

Tested on real data

- Buoys, 2016 to 2019. All 13 stations downloaded. 12 have 70% coverage or more after cleaning. Each station gives 42 to 70 swell events. See `results/buoys_2016_2019/buoy_summary.md`.
- ERA5, January 2016. The request returned in 34 s. The file has the requested 2 degree grid across the date line, 124 time steps and 1729 ocean cells.
- ERA5 against buoys, January 2016. The median correlation between buoy wave height and ERA5 swell height at the nearest cell is 0.89 over 12 stations.
- Delay test, January 2016. 71 cells follow the cell at 44 N 170 E with a median implied speed of 1155 km/day. Swell with a period of 12 to 20 s travels 810 to 1350 km/day. Two other test cells show no followers in this month. See `results/probe_month_jan2016/`.

Tested on simulated data

- Simulated swell fields with a known speed of 1000 km/day, in the ERA5 file format.
- The analysis recovers a median speed of 1110 km/day and locates the simulated storm zone.
- Run time is 12 s for 1766 cells and 5844 time steps. See `results/simulated/`.

Not tested yet

- The event network on several years of real ERA5 data. The download for 2016 to 2019 is waiting in the Copernicus queue.

## Reproduce

1. Create a free account at https://cds.climate.copernicus.eu.
2. Accept the licence at the bottom of https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=download.
3. Save the two lines shown at https://cds.climate.copernicus.eu/how-to-api in a file named `.cdsapirc` in your home folder. Do not commit this file.
4. Run the scripts from the repository root.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python pipeline/01_download_data.py --buoys
.venv/bin/python pipeline/01_download_data.py --era5 --monthly
.venv/bin/python feasibility/03_probe_month_check.py
.venv/bin/python feasibility/02_feasibility_analysis.py
```

The ERA5 download sends one request per month. Copernicus queues the requests, so the download can take hours. The script skips files that exist and can be restarted. `--years=2017` limits it to one year. Copernicus rejects requests that are sent in parallel, so only one download runs at a time.

## Files

| Path | Content |
|---|---|
| `../pipeline/01_download_data.py` | Downloads the buoy files and the ERA5 swell fields into `data/` |
| `02_feasibility_analysis.py` | Cleans both sources, builds swell events, scans delays between all pairs of cells, tests the links and compares with the buoys. Writes a report with pass and fail checks to `results/` |
| `03_probe_month_check.py` | Checks on one real month of ERA5 with the continuous swell height |
| `simulated_test/make_simulated_data.py` | Creates simulated input with a known swell speed |
| `results/` | Reports and figures of the tests listed above |
| `docs/feasibility_one_pager.pdf` | One-page summary |

## Method of the test

- Event. Swell height above the cell's own 95th percentile for the calendar month, with a swell period of 10 s or more. Consecutive time steps count as one event at the peak.
- Link. For each ordered pair of cells and each delay from 0 to 14 days, the script counts events at the second cell that follow events at the first. The count is summed over the delay and its two neighbours and divided by the geometric mean of the two event numbers.
- Significance. The threshold is the 99.9th percentile of the same measure on time-shifted copies of the event series.
- Travel time. A directed link fits swell when its distance and delay imply a speed of 500 to 1700 km/day.

## Known risk

A storm between two cells reaches both at almost the same time. This creates links that are not propagation from one cell to the other. The simulated test shows this effect. The project needs a filter for such pairs.
