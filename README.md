# Where Do the Waves Come From?

A Network of Swell Propagation Across the Pacific. Final project for Network Science HS26 at UZH.

Group members are Simone Martinecz, Titouan Bregnard, Elia Aeberhard and Ali Elborady.

## Research question

Which ocean regions generate the swell that reaches a given coast, and can a network of synchronised swell events recover these source regions and travel times?

## Network

Nodes are ocean grid cells in the Pacific. A directed edge runs from A to B when large-swell events at A are significantly often followed by large-swell events at B within a few days. We analyse communities (swell basins) and hubs (storm source regions), and validate the result against buoy measurements.

## Data

| Source | Content | Access |
|---|---|---|
| ERA5 reanalysis, Copernicus Climate Data Store | Total swell height, period and direction, plus total wave height and peak wave period for the comparison with the buoys. Every 6 hours from 2005 to 2025, on a 2 degree grid of about 4,300 Pacific cells | Free account, licence CC-BY-4.0 |
| NOAA NDBC buoys | Hourly wave height and dominant period at 13 North Pacific stations, 2005 to 2025 | No account, public domain |

The data is not part of the repository. `pipeline/01_download_data.py` fetches it into `data/`.

The group shares a copy of the downloaded data in the OneDrive folder `swell-network-data`. The folder is shared with all group members and appears under Shared in their OneDrive. Group members copy its content into `data/` and can skip the download.

The ERA5 request covers 60 N to 60 S and 120 E to 70 W. This box also contains the Gulf of Mexico, the Caribbean and a strip of the Atlantic. These cells are not part of the Pacific and need a mask.

## Download

1. Create a free account at https://cds.climate.copernicus.eu.
2. Accept the licence at the bottom of https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=download.
3. Save the two lines shown at https://cds.climate.copernicus.eu/how-to-api in a file named `.cdsapirc` in your home folder. Do not commit this file.
4. Run the download.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python pipeline/01_download_data.py --full
```

The script fetches the buoys first. It then sends one ERA5 request per year. Copernicus rejects requests that are sent in parallel, so the requests run one after another. The script stops when a request is rejected. It skips files that exist and can be restarted.

## Pipeline

Run the steps in order from the repository root, after the data is in `data/`.

```bash
.venv/bin/python pipeline/02_build_masks.py
.venv/bin/python pipeline/03_clean_buoys.py
```

| Step | Content | Output |
|---|---|---|
| `02_build_masks.py` | Classifies every cell of the ERA5 box as node, land, non-Pacific, sea ice or isolated, numbers the nodes and labels each water cell as open Pacific, marginal sea or Indian Ocean sector. Uses all yearly files in `data/era5_pacific`. Run it again when more years are downloaded | `data/processed/masks.nc`, `results/02_mask_summary.md`, `results/02_masks.png` |
| `03_clean_buoys.py` | Removes missing-value codes and sensor faults from the buoy records, puts them on one hourly grid from 2005 to 2025 and finds the nearest node for each buoy. Flags the hours in which the neighbouring stations 51001 and 51101 disagree, at both stations. Needs step 2 | `data/processed/buoys_hourly.nc`, `results/03_buoy_summary.md`, `results/03_buoy_stations.csv`, `results/03_buoy_files.csv`, `results/03_buoy_coverage.png` |

Later steps read the cleaned buoys with `src.buoys.load_buoys`. It hides the flagged hours by default. The comparison with ERA5 uses `load_buoys(validation_only=True)`, which returns one station per node: 51101 and not 51001 at the node that both share. In the flagged periods neither of the two is used, because the flag shows that they disagree and not which one is right.

## Layout

| Path | Content |
|---|---|
| `data/` | Downloaded data, ignored by Git. The pipeline writes derived data to `data/processed/` |
| `src/` | Shared code: `era5.py` file access, `masks.py` cell categories, `buoys.py` buoy cleaning, `geo.py` distances |
| `pipeline/` | Numbered steps. `01_download_data.py` downloads the buoy files and the ERA5 swell fields into `data/`. The other steps are listed under Pipeline |
| `results/` | Figures and tables for the report |
| `report/` | Report, slides and recording |
| `docs/` | Project plan |
| `feasibility/` | Feasibility test of 15 November 2026 on the North Pacific, 2016 to 2019 |
