# Swell network

Final project for Network Science HS26 at UZH, group of four. The project builds a directed network of swell propagation across the Pacific from ERA5 data and analyses it with network science methods.

## Read first

- `README.md` for scope, data, download and layout.
- `docs/PLAN.md` for the pipeline, the analysis, the extensions and the milestones.
- `feasibility/README.md` and `feasibility/02_feasibility_analysis.py` for the tested method: event rule, link measure, significance and travel-time check.

Work through the milestones in `docs/PLAN.md` in order. Ask before starting an extension.

## Rules

- Never start, restart or parallelise a Copernicus download unless asked. Copernicus rejects parallel requests and can disable the account after repeated invalid requests. A download may be running in another Terminal.
- Never commit data. `data/` is ignored by Git and stays that way.
- Shared code goes in `src/`. Numbered steps go in `pipeline/` (`02_...`, `03_...`), each runnable from the repository root. Figures and tables go in `results/`. Report, slides and video material go in `report/`.
- `feasibility/` is frozen. Read it, reuse its logic in `src/`, do not change it.
- Every script must run without errors from a clean clone once the data is downloaded. No absolute paths. Resolve paths from the script location, as `pipeline/01_download_data.py` does.
- Fix every random seed, so that each group member gets the identical network. Steps 02 to 06 use no random numbers.
- Add new dependencies to `requirements.txt`.
- Keep `README.md` correct when commands or the layout change.
- Explain each method in its docstring in plain terms: what it computes and why. Every group member has to explain the methods to the instructors.
- Write report text and figures from the actual result files, so that the numbers match the analysis.
- Keep the report current. The report is `report/main.tex` in the course template. Whenever a pipeline step, a method, a result or a decision of the group is added or changed, update the matching section of the report in the same piece of work: describe the method, take the numbers from `results/`, add the choices and limitations to the discussion, and remove the `\pending{...}` marker that the new text replaces. Leave a `\pending{...}` marker for everything that is still missing.
- Commits carry the author's name only, without a co-author line.

## Environment

- Python environment: `.venv`, set up as described in the README from `requirements-lock.txt`. Refresh the lock file with `pip freeze` after adding a dependency to `requirements.txt`. Run the tests with `.venv/bin/python -m pytest`. On Simone's machine it is `~/swell-venv/bin/python`.
- Run scripts from the repository root.

## Data facts

- Full data: `data/era5_pacific/era5_swell_YYYY.nc`, one file per year, 2005 to 2025. Check which years exist before using them.
- Development sample: `data/era5/era5_swell_YYYY_MM.nc`, North Pacific (0 to 60 N, 120 E to 110 W), 2016 to 2019, complete. Use it while the full download runs.
- Swell variables: `shts` swell height in m, `mpts` swell period in s, `mdts` swell direction in degrees. The network is built on these.
- The yearly files also hold `swh` total wave height in m and `pp1d` peak wave period in s. They are for the comparison with the buoys, which measure the total sea state. `pp1d` is missing in a few more cells than the swell variables.
- Two exceptions hold the three swell variables only: the file for 2025 and the 2016 to 2019 sample. Select the variables by name when loading several years.
- Structure: Dimensions are `valid_time`, `latitude`, `longitude`. Six-hourly, 2 degree grid, float32.
- Full grid: 61 x 86 cells, latitude 60 to -60, longitude 120 to 290 in degrees east.
- `mdts` is the direction the swell comes from (checked on the data in step 06, see below).
- NaN marks land and sea ice. Sea ice is seasonal (Bering Sea, Sea of Okhotsk, and 12 cells of the row at 60 S where the Antarctic sea ice reaches the box), so some cells are missing only in winter.
- The full box holds about 4,300 ocean cells. This count includes the Gulf of Mexico, the Caribbean and a strip of the Atlantic. These cells are not Pacific and need a mask.
- Buoys: `data/buoys/{station}h{year}.txt.gz`, NOAA NDBC standard meteorological format, 13 North Pacific stations, 2005 to 2025. Wave height is `WVHT`, dominant period is `DPD`. Missing values are coded as 99.00. Some station years do not exist.
- Buoy files come in two header formats. Files from 2005 and 2006 have one header line that starts with `YYYY`. Later files have two header lines that start with `#YY` and `#yr`. The cleaning step has to read both. Read the columns `WVHT` and `DPD` by name, not by position.
- Rows with `WVHT` 0.00 and `DPD` 0.00 are invalid records, not calm sea. Treat them as missing. They occur in six files from 2005 to 2007.
- Buoy coverage over 2005 to 2025 is between 59% and 88% of hours per station. The stations with the best coverage are 46001, 46047, 46042 and 51004.
- Derived data: `data/processed/masks.nc` from `pipeline/02_build_masks.py` and `data/processed/buoys_hourly.nc` from `pipeline/03_clean_buoys.py`. Step 2 needs all 21 years, because the sea-ice mask and the node ids depend on the years. The node set from 2005 to 2025 is 4,136 nodes, listed in the committed `results/02_nodes.csv`. Load the masks with `src.masks.load_masks`, which checks them against that file.
- `masks.nc` holds `node`, `node_id`, `category` and `region` per cell. The western edge and the marginal seas are nodes. `region` labels them: 1 open Pacific, 2 marginal sea, 3 Indian Ocean sector.
- Read the buoys with `src.buoys.load_buoys`. The variable `suspect` flags the hours in which 51001 and 51101 disagree. It is set at both stations, because it shows that they disagree and not which one is right. The flag is defined from the two buoys only, and ERA5 never decides which buoy is right. The validation uses `load_buoys(validation_only=True)`: flagged hours of both stations are ignored, and outside them 51101 represents the node that it shares with 51001.
- Buoy cleaning rules and their row counts are in `results/03_buoy_summary.md`. The constants are in `src/buoys.py`.
- Events: `data/processed/events.nc` from `pipeline/04_build_events.py` (Milestone 3; pipeline steps and milestones are numbered differently). Rule and constants in `src/events.py`: 95th percentile per node and calendar month, mean swell period at least 10 s, gaps up to 24 h bridged, one event per episode at its peak. 1,422,891 events, median 15.3 per node and year. Read them with `src.events.load_events` and build the time x node table with `src.events.event_matrix`. Node k is column k everywhere.
- 66 nodes have no event and 168 fewer than two per year, mostly marginal seas and the western tropical Pacific. The link step does not test them (minimum 42 events).
- Northern events cluster in winter (12.7% in January, 3.2% in July) despite the monthly threshold, because the period limit removes short-period summer swell. Southern events are even across the year. The surrogates of the significance test must keep this seasonal clustering. Two alternative thresholds were tested and rejected (`src.events.thresholds_long_period_only`, `thresholds_equal_share`, comparison in `results/04_event_summary.md` and the report): neither removes the clustering, because in July 981 of 1,738 northern nodes have 10 s swell at fewer than 5% of the time steps. Do not change the event threshold to fix the seasonality.
- Links: `data/processed/links.nc` from `pipeline/05_build_links.py` (Milestone 4). Method and constants in `src/links.py`: nodes with at least 42 events (3,968), delays 6 h to 14 days, count summed over the delay ±1 step and divided by sqrt(n_i n_j), travel time = delay with the largest single count in the best window (`lag_steps`), the window centre is stored as `window_steps` for the direction filter, delay 0 and delays above 14 days never counted. Chance values from shifting the target events by 1 to 20 whole years (keeps the season, no random numbers). Threshold = 99.9th percentile of the chance values in 90 groups: 9 combinations of latitude bands of source and target (north of 20 N, tropics, south of 20 S) x 10 groups by sqrt(n_i n_j). The bands are needed: with event-number groups only, chance links ran at 0.66% between northern nodes and 0.01-0.02% between hemispheres; now 0.09-0.12% in every combination (`results/05_link_summary.md`). Read with `src.links.load_links`.
- 2,194,087 significant links (13.9% of 15.7 million pairs; about 15,700 expected by chance). Many are not travelling swell: 11% have a delay of 6 h, and short delays over long distances are too fast for swell (one storm system covering both nodes). The filters of Milestone 5 remove most of them. One scan takes about 30 to 45 s, the whole step 12 to 15 minutes.
- Network: `data/processed/network.nc` from `pipeline/06_filter_network.py` (Milestone 5). Filters in `src/network.py`: speed between the group speeds of 10 s and 25 s swell (674 to 1,686 km/day) with 6 h tolerance, at most 200 km of the great-circle path over land, mean swell direction of the target events that the link counted (its window, never delay 0) within 45 degrees of the bearing from target to source. 1,285,137 edges, weight = q, with `lag_h`, `distance_km`, `speed_km_day`. Load with `src.network.load_network(as_graph=True)` for a networkx DiGraph with all 4,136 nodes. `speed_km_day` is distance / travel time without the 6 h tolerance, so short edges can show speeds above 1,686 km/day.
- `mdts` is the direction the swell comes from, clockwise from north. The ERA5 documentation is unclear; step 06 checks it on the data: read as "from", 78% of the links lie within 45 degrees of the bearing to the source and 1% beyond 135 degrees (median 22 degrees). Read as "to", the same differences would be mirrored to 180 minus the value, so that reading adds no independent evidence and is not shown.
- Far sources are missing: Hawaii and California get no Southern Ocean sources, eastern Australia has only 23 near sources (cause unclear, not the box edge). The event rule favours the largest swell at a coast, mostly from nearer storms. Report this in Milestones 8 and 11.
- Moving storms are a known source of false edges that survives in part. A storm that moves from node i to node j gives an edge i -> j, but the event at j comes from the storm itself, not from swell from i. Storms move at 700 to 1,400 km/day, the speed of swell, so the speed filter cannot remove these edges and the direction filter removes only part. Sources stay storm regions, but single travel times and edges along the storm tracks (west to east in mid-latitudes) may be overcounted. The check is open (see `docs/PLAN.md`, open decisions) and the limitation is in the report.
- Before Milestones 6 to 11, read "Notes for the analysis" in `docs/PLAN.md`: no paths as travel times, sources are upstream regions, q falls with distance, the distance-preserving null model is required, use a backbone for robustness.
- The network is dense (8% of ordered pairs). Betweenness on all 1.29 million edges is slow in networkx; consider sampling (`k=` in `betweenness_centrality`) or a thinned network.
- The group shares a copy of `data/` in the OneDrive folder `swell-network-data`. Do not write to OneDrive unless asked.
- Size of the full problem: about 4,300 cells and about 30,700 time steps. Keep the link scan vectorised.
