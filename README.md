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
3. Save the two lines shown at https://cds.climate.copernicus.eu/how-to-api in a file named `.cdsapirc`, either in your home folder or in the repository root (the download script uses the repository copy first). The file is git-ignored. Do not commit it.
4. Run the download.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-lock.txt
.venv/bin/python pipeline/01_download_data.py --full
```

`requirements-lock.txt` pins the exact version of every package, so that every group member gets the same results. `requirements.txt` lists only the direct dependencies. After adding a dependency there, install it and refresh the lock file with `make lock`. It runs `pip freeze` and leaves out the linter, which is listed in `requirements-dev.txt`.

The script fetches the buoys first. It then sends one ERA5 request per year. Copernicus rejects requests that are sent in parallel, so the requests run one after another. The script stops when a request is rejected. It skips files that exist and can be restarted.

### Swell partitions (optional)

`pipeline/01b_download_partitions.py` fetches the height, mean period and mean direction of the first, second and third swell partition of ERA5, 2005 to 2025, for the direction check of the far-source candidates (see the extension below). Only step 19 (`19_el_nino_swell.py`) and the extension `ext_far_direction.py` need them. By default it takes the whole Pacific box, with all five targets of the extension, about 3 GB. `--area=coasts` takes only a small box around the Hawaii and California targets; it saves disk space but not queue time, because the area does not change the cost of a request. A year of the nine variables exceeds the cost limit of Copernicus, so the script sends one request per half year, 42 in all, one after another. It starts with a one-month probe and checks it before the large requests. The files go to `data/era5_partitions/<area>/`.

```bash
.venv/bin/python pipeline/01b_download_partitions.py --dry-run
.venv/bin/python pipeline/01b_download_partitions.py --probe-only
.venv/bin/python pipeline/01b_download_partitions.py
```

### Buoys of the southern hemisphere (optional)

`pipeline/01c_download_south_buoys.py` fetches six Waverider buoys off New South Wales from the Australian Ocean Data Network and NOAA buoy 51209 off American Samoa into `data/buoys_south/`, about 30 MB. Only step 14b needs them. The New South Wales data is licensed under CC BY 4.0 and has to be credited, as in the data section of the report. Its files also ask not to pass the data on to third parties, so every group member runs the script instead of copying the folder.

```bash
.venv/bin/python pipeline/01c_download_south_buoys.py
```

## Pipeline

Run the steps in order from the repository root, after the data is in `data/`. To read the data from another folder, for example a shared copy, set the environment variable `SWELL_DATA` to that folder. It needs the same layout as `data/`, and the derived files go to its `processed/` folder.

```bash
.venv/bin/python pipeline/02_build_masks.py
.venv/bin/python pipeline/03_clean_buoys.py
.venv/bin/python pipeline/04_build_events.py
.venv/bin/python pipeline/05_build_links.py
.venv/bin/python pipeline/06_filter_network.py
.venv/bin/python pipeline/07_network_statistics.py
.venv/bin/python pipeline/08_centrality.py
.venv/bin/python pipeline/09_null_models.py
.venv/bin/python pipeline/09b_richer_null_models.py
.venv/bin/python pipeline/10_communities.py
.venv/bin/python pipeline/11_source_maps.py
.venv/bin/python pipeline/12_robustness.py
.venv/bin/python pipeline/13_spreading.py
.venv/bin/python pipeline/14_validation.py
.venv/bin/python pipeline/15_time_slices.py
.venv/bin/python pipeline/16_el_nino.py
.venv/bin/python pipeline/17_geography_network.py
.venv/bin/python pipeline/18_el_nino_sources.py
```

| Step | Content | Output |
|---|---|---|
| `02_build_masks.py` | Classifies every cell of the ERA5 box as node, land, non-Pacific, sea ice or isolated, numbers the nodes and labels each water cell as open Pacific, marginal sea or Indian Ocean sector. Needs all yearly files from 2005 to 2025 and stops if one is missing, because the sea-ice mask and with it the node ids depend on the years | `data/processed/masks.nc`, `results/02_nodes.csv`, `results/02_mask_summary.md`, `results/02_masks.png` |
| `03_clean_buoys.py` | Removes missing-value codes and sensor faults from the buoy records, puts them on one hourly grid from 2005 to 2025 and finds the nearest node for each buoy. Flags the hours in which the neighbouring stations 51001 and 51101 disagree, at both stations. Needs step 2 | `data/processed/buoys_hourly.nc`, `results/03_buoy_summary.md`, `results/03_buoy_stations.csv`, `results/03_buoy_files.csv`, `results/03_buoy_coverage.png` |
| `04_build_events.py` | Milestone 3. Finds the swell events of every node: swell height above the node's own 95th percentile for the calendar month and mean swell period of at least 10 s. Exceedances with at most 24 hours below the limits between them form one episode, and each episode gives one event at its peak. Also counts the events for other values of these constants. Needs step 2 and all yearly files, takes about 1 minute and 6.5 GB of memory | `data/processed/events.nc`, `results/04_event_summary.md`, `results/04_events_per_node.png`, `results/04_event_example.png`, `results/04_events_per_month.png` |
| `05_build_links.py` | Milestone 4. For every ordered pair of nodes with at least 42 events, counts how often events at the target follow events at the source after 6 hours to 14 days, and keeps the delay where this happens most often as travel time. Tests the result against the same scan with the events shifted by 1 to 20 whole years, which keeps the season. A link is significant above the 99.9th percentile of these chance values, with one threshold per group of pairs in the same latitude bands (north, tropics, south for source and target) and with similar event numbers. Also stores the centre of the best window, which the direction filter needs, and checks the thresholds on held-out shifts: every shift is tested against thresholds found from the other 19. Needs step 4, takes about 20 minutes and 4.5 GB of memory | `data/processed/links.nc`, `results/05_link_summary.md`, `results/05_distance_vs_delay.png`, `results/05_links_per_node.png`, `results/05_links_example.png`, `results/05_chance_distribution.png` |
| `05b_check_null.py` | Optional check of step 5. No later step needs it. Repeats the scan with the target events shifted inside the year, by 30 to 60 days, and compares these chance values with the thresholds of step 5, which come from shifts by whole years. Needs steps 4 and 5, takes about 7 minutes and 4 GB of memory | `results/05b_null_check.md`, `results/05b_within_year_thresholds.csv` |
| `06_filter_network.py` | Milestone 5. Marks the significant links that can be travelling swell, with one flag per filter: speed between the group speeds of 10 s and 25 s swell (674 to 1,686 km per day), at most 200 km of the great-circle path over land cells and at most 100 km over a land mass of three or more connected cells, and swell direction at the target within 45 degrees of the bearing to the source, using exactly the target events that the link counted. The network is the set of links that pass all three filters. No link is deleted from the file. A fourth flag, `pass_period`, marks the links that are at most 20% faster than swell of the peak wave period measured at their target events. It is a check and not a filter: the links that fail it stay in the network. Checks on the data that the ERA5 direction is the direction the swell comes from, compares the speed of every edge with the peak wave period that was measured at its events, and counts the edges for other filter values. Needs steps 2, 4 and 5, takes about 40 seconds and 6 GB of memory | `data/processed/network.nc`, `results/06_network_summary.md`, `results/06_filter_steps.png`, `results/06_direction_check.png`, `results/06_edges_per_node.png`, `results/06_coast_sources.png` |
| `06b_sensitivity.py` | Optional. Effect of the chosen constants on the answers of the report. Changes one constant of the event rule or of the filters at a time, builds the network again with its own chance scans and thresholds, and reads from it the direction of the flow, the sources of the four coasts, the sources across the equator and the season of the events. The method is explained in `src/sensitivity.py`. The seven variants of the event rule are kept in `data/processed/sensitivity/` and not computed again. Needs steps 2 to 6, takes about an hour in all and 6 GB of memory per variant | `results/06b_sensitivity.md`, `results/06b_sensitivity.csv` |
| `07_network_statistics.py` | Milestone 6, first half. Describes the network with the measures of the course: out- and in-degree, strength, the ocean area that a node is linked to, reciprocity, clustering coefficient, path length and link length, each for the network and for the strict network. Averages are also given by ocean area, because the grid cells shrink towards the poles. Compares the degree distribution, the reciprocity and the clustering with a random network of the same density, and tabulates the link measure by distance. Needs step 6, takes about 10 seconds and 2 GB of memory | `results/07_statistics_summary.md`, `results/07_node_measures.csv`, `results/07_degree_distribution.png`, `results/07_link_length.png`, `results/07_strength.png`, `results/07_clustering.png` |
| `08_centrality.py` | Milestone 6, second half. Ranks the nodes as sources (out-strength, PageRank on the reversed network), sinks (in-strength, PageRank) and corridors (betweenness with the cost `-ln q`, exact over all start nodes). Strength and PageRank are also computed with relative weights, the link measure divided by the mean of the edges of similar length. Reports where the top 5% of the nodes lie, how far the measures agree, and how far the ranking changes in the strict network. Needs step 6, takes about 40 seconds and 2 GB of memory | `results/08_centrality_summary.md`, `results/08_node_centrality.csv`, `results/08_sources_sinks.png`, `results/08_pagerank.png`, `results/08_betweenness.png`, `results/08_relative_strength.png` |
| `09_null_models.py` | Milestone 7, first half. Compares the network with 20 random networks of each of three null models, drawn from a fixed seed: a random network with the same number of edges, the configuration model, which keeps the out- and in-degree of every node (edge swaps), and a distance model, which keeps the out-degree of every node and the chance of an edge at every distance but knows no directions. Compares reciprocity, clustering, the share of the edges towards the equator and towards the east, the edge length and the correlation of out- and in-degree. Needs step 6, takes about 3 minutes and 3 GB of memory | `results/09_null_model_summary.md`, `results/09_null_models.csv`, `results/09_null_models.png`, `results/09_edge_share_by_distance.png` |
| `09b_richer_null_models.py` | Follows step 9. Lets the random network keep one more property at a time: the distances (the distance model of step 9), then also the compass direction of the edges, then also the latitude band of the source. Every random network goes through the same tests as the real one: the share of the real edges that it finds, the numbers of step 9, the sources of the four coasts, and the direction of its edges between two buoys against the buoys. 20 random networks per model from a fixed seed. Needs steps 3, 4 and 6, takes about 3 minutes and 3 GB of memory | `results/09b_richer_null_models.md`, `results/09b_richer_null_models.csv`, `results/09b_richer_null_models.png` |
| `10_communities.py` | Milestone 7, second half. Divides the tested nodes into communities, the swell basins, with the Louvain method from ten fixed seeds and reports the division with the largest modularity. Checks the division across the seeds, on the strict network, with relative weights, without weights and at two other resolutions (adjusted Rand index), compares its modularity with the configuration model and the distance model, and sums the link measure that crosses from basin to basin. Needs step 6, takes about 3 minutes and 3 GB of memory | `results/10_community_summary.md`, `results/10_node_communities.csv`, `results/10_communities.png`, `results/10_community_variants.png`, `results/10_community_flow.png` |
| `11_source_maps.py` | Milestone 8. Answers the research question for four coasts (Hawaii, California, central Chile, eastern Australia): which cells feed the coast, how strongly and after how many days. Uses direct edges only. Reports the sources by compass sector, by swell basin, by distance and by travel time, the footprint (the share of the ocean within reach that feeds the coast, per sector), one swell speed fitted to distance against travel time, and the same in the strict network. Needs steps 6 and 10, takes about 10 seconds and 1 GB of memory | `results/11_source_summary.md`, `results/11_coast_sources.csv`, `results/11_source_maps.png`, `results/11_travel_times.png` |
| `11b_east_australia.py` | Optional check of step 11. Tests why eastern Australia has so few sources. Follows the nodes along the Australian coast and across the Tasman Sea at 34 S and 40 S, and compares for each node the sources, the links at each step of the network, the share of local events (rule of the wind-sea extension), the open ocean within 4,000 km and the direction from which the swell of its events comes. Also correlates the number of sources with the share of swell from the south-west over the region. No later step needs it. Needs steps 2 to 6 and the yearly ERA5 files, takes about 1 minute and 1 GB of memory | `results/11b_east_australia.md`, `results/11b_east_australia.csv`, `results/11b_east_australia.png` |
| `11c_travel_times.py` | Optional, follows step 11. Shows why the travel times are shorter than the swell needs: the gap against the distance, without the edges that fail the period check and the wind-sea check, and the most common against the mean delay after subtraction of the matches by chance. Gives each coast a range of travel times. The method is explained in `src/traveltimes.py`. Needs steps 2 to 6 and `ext_wind_sea.py`, takes about 1 minute and 3 GB of memory | `results/11c_travel_times.md`, `results/11c_coast_ranges.csv`, `results/11c_travel_times.png` |
| `12_robustness.py` | Milestone 9, first half. Removes nodes and follows the largest connected component: at random, as an attack on the strongest sources and as an attack on the hubs. The full network is too dense to break, so this is done on backbones, the network thinned to the 3, 5, 10 or 20 strongest outgoing edges of every node. Compares the breakdown with the Molloy-Reed prediction and with a shuffled backbone of the same degrees. Also reports how fast each of the four coasts loses its supply when sources are removed. Random orders from a fixed seed. Needs step 6, takes about 30 seconds and 2 GB of memory | `results/12_robustness_summary.md`, `results/12_removal_curves.csv`, `results/12_removal_curves.png`, `results/12_coast_supply.png` |
| `13_spreading.py` | Milestone 9, second half. Three analyses that follow chains of edges and so describe the network as a structure: the fastest chain of edges against the travel time of the direct edge (an SI process on travel times), the mean SIR outbreak of every start node and how well out-degree, k-shell and out-strength predict it, and the homophily of the edges by hemisphere, latitude band and swell basin against the distance model. Random draws from a fixed seed. Needs steps 6 and 10, takes about 2 minutes and 3 GB of memory | `results/13_spreading_summary.md`, `results/13_node_spreading.csv`, `results/13_chain_shortcuts.png`, `results/13_spreading_ability.png` |
| `14_validation.py` | Milestone 10. Validates in four parts: the code on simulated swell with a known speed, ERA5 against the buoys (total wave height and peak period, 2005 to 2024), the events of the network against the wave height that the buoy measured at the same time, and the edges between the nodes of two buoys against the delay between the two buoy records. Needs steps 2 to 6 and the yearly ERA5 files, takes about 10 seconds and 2 GB of memory | `results/14_validation_summary.md`, `results/14_era5_buoys.csv`, `results/14_buoy_edges.csv`, `results/14_era5_buoys.png`, `results/14_buoy_edges.png` |
| `14b_validation_south.py` | Optional check of step 14 in the southern hemisphere. Repeats its parts 1 to 3 (ERA5 against the buoys, events against the buoys, edges against the delay between two buoys) with six NSW Waverider buoys off eastern Australia and NDBC 51209 off American Samoa. Needs steps 2 to 6, the yearly ERA5 files and step 1c (`pipeline/01c_download_south_buoys.py`, which downloads the buoys into `data/buoys_south/`). Takes about 10 seconds and 1.5 GB of memory | `results/14b_validation_south.md`, `results/14b_south_buoys.csv`, `results/14b_south_edges.csv`, `results/14b_south_edges.png` |
| `15_time_slices.py` | Milestone 11. Keeps the edges of step 6 and counts their link measure again per time slice: October to March against April to September, and El Niño against La Niña years after the RONI of NOAA. Compares the events and the sources of the four coasts and the strength of every node, and tests the differences by shuffling whole years. Takes about 1 minute and 1.5 GB of memory. The method is explained in `src/slices.py` and the El Niño years in `src/enso.py` |
| `16_el_nino.py` | El Niño in depth, first half of the question whether El Niño shifts where swell arrives. Keeps the edges of step 6, counts the in-strength of every node in each of the 20 years from July to June with the counting of step 15, and relates it to the RONI of the season November to January as a number. Test A judges the map of the correlations as a whole against shuffled years, test B predicts the index of a left-out year from the pattern of the other 19. Repeats both for the strict network and for seven checks, among them runs without the strong El Niño years, and removes every one of the 190 pairs of years in turn. The rule for a finding was fixed before the run, after exploratory checks that the summary names. Takes about 1 minute and 4.5 GB of memory. The method is explained in `src/elnino.py` | `results/16_el_nino_summary.md`, `results/16_el_nino_map.png` |
| `17_geography_network.py` | Tests whether the map and the position of the storm belts are enough to find the sources of a coast, as one would have to do for a time without wave data. Draws a network from four rules that use no wave data (open water up to 5,000 km, a source more than 30 degrees from the equator, towards the equator, towards the east) and compares it with the real network: over all edges, at the four coasts, and against the buoys. Shows what every rule adds and what other numbers in the rules change. The method is explained in `src/geography.py`. Needs steps 2, 3, 4 and 6, takes about 1 minute and 3 GB of memory | `results/17_geography_summary.md`, `results/17_geography_coasts.csv`, `results/17_geography_coasts.png` |
| `18_el_nino_sources.py` | El Niño in depth, second half: through which sources the change of step 16 comes. Splits the in-strength of two targets, the tropics from 180 to 240 E and from 240 E, by the latitude band in which their edges start, and correlates the six series with the RONI of the season November to January. The p-values come from shuffling the years and are adjusted over the six series. Reports the share of the change that each band gives next to its usual share, for the network, the strict network and without 2015/16 and 2023/24. The rule was fixed before the run, after an exploratory check that the summary names. A source is an upstream cell, so the step does not say what causes the change. Takes about 15 seconds and 1.5 GB of memory. The method is explained in `src/elnino.py` | `results/18_el_nino_sources_summary.md`, `results/18_el_nino_sources.csv`, `results/18_el_nino_sources.png` |
| `19_el_nino_swell.py` | El Niño in depth, a second measure that does not use the network. Reads the single swells of ERA5 (step 1b) at the nodes of the two targets of step 18 and sums their energy, height squared, for the swells from the northern and from the southern half of the compass, with a mean period of at least 10 s. Correlates the four series of 20 years with the RONI of the season November to January. The two expectations from step 18 are tested, with p-values from shuffling the years, adjusted over the two. Reports the runs without 2015/16 and 2023/24 and with other period limits. The rule was fixed before the first run. Checks that were added after it show whether the direction is read the right way (energy per calendar month), whether a trend or a shift of the years makes the correlation, whether it rests on single years, in which season it lies, whether one side or all swell changes (also per compass sector), and whether buoy 51004 inside the centre agrees. Needs steps 4 to 6, the swell partitions and the buoy files, takes about 1 minute and 2 GB of memory. The methods are explained in `src/partitions.py` and `src/elnino.py` | `results/19_el_nino_swell_summary.md`, `results/19_el_nino_swell.csv`, `results/19_el_nino_swell.png` |

The times and the memory were measured on a laptop with 8 cores and 16 GB. Run the steps one after another: two of them at the same time do not fit into 16 GB.

`results/02_nodes.csv` lists every node with its id, position and region, and it is committed. Later steps load the masks with `src.masks.load_masks`, which stops if the local masks were not built from 2005 to 2025 or do not match this file. So a node id means the same cell on every laptop. If step 2 reports that the node list changed, check your data before you commit the new file.

Later steps read the cleaned buoys with `src.buoys.load_buoys`. It hides the flagged hours by default. The comparison with ERA5 uses `load_buoys(validation_only=True)`, which returns one station per node: 51101 and not 51001 at the node that both share. In the flagged periods neither of the two is used, because the flag shows that they disagree and not which one is right.

Later steps read the events with `src.events.load_events`, which returns one row per event (node id, time and step of the peak, swell height, period and direction, peak wave period, length of the episode), the thresholds and the time axis. `src.events.event_matrix` turns the rows into a table of time steps x nodes with True at every event, the input of the link step.

Later steps read the links with `src.links.load_links`, which returns one row per significant link (source and target node id, link measure `q`, travel time in steps and hours, group and threshold) and the ids of the tested nodes.

Later steps read the network with `src.network.load_network`. With the default arguments it returns the swell network: the table of the 1,277,739 edges that pass all three filters, and the node table. `filters=()` gives every significant link of step 5, and `filters=("speed", "land")` the links before the direction filter. Every row holds the values that the filters looked at, so other limits can be set by hand. `strict=True` returns the strict network, the 892,345 edges that also pass the period check. Use it to check results that rest on travel times, such as source maps and arrival times.

With `as_graph=True` it returns a networkx `DiGraph` with all 4,136 nodes. Every edge has two weights:

- `weight` is the link measure `q`, a strength. Use it for node strength, PageRank and modularity.
- `cost` is `-ln q`, a length. Use it for shortest paths, betweenness and closeness, with `weight="cost"`. These measures read a weight as a distance, so with `q` itself they would prefer the weakest edges.

Further edge attributes are the travel time `lag_h`, the distance, the speed, the peak wave period of the matched events (`peak_period_s`), the speed of the edge divided by the group speed of that period (`speed_ratio`), the flag `pass_period` of the period check, and the flag `short_lag` for travel times of 12 hours or less. The edge table also has the flag `leaves_box` for paths that leave the data box.

The pipeline steps and the milestones of `docs/PLAN.md` are numbered differently. Step 04 is Milestone 3, step 05 is Milestone 4, step 06 is Milestone 5, steps 07 and 08 are Milestone 6, steps 09 and 10 are Milestone 7, and step 11 is Milestone 8.

## Extension: far sources

`pipeline/ext_far_sources.py` is not part of the pipeline. It changes nothing in the events, the links or the network, and only the two extensions below read its output. The group agreed on 23 December 2026 to keep it in the report.

The network has no Southern Ocean sources for Hawaii and California, because swell from a far storm is too low at the coast to give an event there. The extension looks for the same swell by its period: the longest waves of a far storm arrive first, as a jump of the peak wave period. It defines arrival events on the peak period at five coastal nodes and tests every node as a source of these arrivals, with the link measure, the whole-year shifts and the 99.9th percentile of step 5, and with the speed and land filters of step 6. The direction is checked by the next extension. The sources are candidates and not edges of the network. `results/ext_far_sources.md` holds the result and its limits, and `src/arrivals.py` explains the method.

```bash
.venv/bin/python pipeline/ext_far_sources.py
```

Needs steps 2 and 4, and step 6 for the comparison with the network. Takes about 1 minute and 2 GB of memory. Writes `data/processed/far_sources.csv`, `results/ext_far_sources.md`, `results/ext_far_sources.png` and, for eastern Australia, `results/ext_far_sources_australia.png`.

## Extension: direction filter for the far sources

`pipeline/ext_far_direction.py` checks whether the swell of the arrivals comes from the side of the candidate source, within 45 degrees as in the network. It uses the three single swells per cell of ERA5, and of these the one that carries the arrival: the swell whose mean period is closest to the peak wave period. It compares the result with ordinary times of the same months, repeats it with other constants, and checks the seasonal shares with the candidates that remain. The method is explained in `src/partitions.py`. Result and limits: `results/ext_far_direction.md`.

```bash
.venv/bin/python pipeline/ext_far_sources.py
.venv/bin/python pipeline/ext_far_direction.py
```

Needs the swell partitions (`pipeline/01b_download_partitions.py`, see above). Takes about 30 seconds and 2 GB of memory. Writes `data/processed/far_direction.csv`, `results/ext_far_direction.md` and `results/ext_far_direction.png`.

## Extension: far sources in time slices

`pipeline/ext_far_slices.py` repeats the comparison of step 15 for the candidate sources of the far-source extension. The network has no source across the equator at Hawaii and California, so step 15 cannot show whether the Southern Ocean feeds them mostly in the northern summer. The candidates can. Result and limits: `results/ext_far_slices.md`.

```bash
.venv/bin/python pipeline/ext_far_sources.py
.venv/bin/python pipeline/ext_far_slices.py
```

Takes about 1 minute and 1.5 GB of memory after the far-source extension. Writes `results/ext_far_slices.md` and `results/ext_far_slices.png`.

## Extension: wind-sea check

`pipeline/ext_wind_sea.py` is not part of the pipeline. It changes nothing in the events, the links or the network, and only the optional step 11c reads its output, for the wind-sea curves of its figure and table. The group agreed on 23 December 2026 to keep it in the report.

A storm that moves from one node to the next gives an edge although no swell travelled between the two. The extension looks for these edges with the wind sea, the part of the sea that the local wind is raising: the square root of `swh`^2 - `shts`^2. A storm was at a node when its wind sea was above the 95th percentile of the calendar month. An event is local when a storm was at its node in the 48 hours before its peak. An edge fails the wind-sea check when more than half of the target events that it counted are local. The result is a flag per edge, like the period check of step 6, and a map of the share of local events per node. `results/ext_wind_sea.md` holds the result and its limits, and `src/windsea.py` explains the method.

```bash
.venv/bin/python pipeline/ext_wind_sea.py
```

Needs steps 2, 4 and 6. Takes about 30 seconds and 7 GB of memory. Writes `data/processed/wind_sea.nc`, `results/ext_wind_sea.md`, `results/ext_wind_sea_map.png` and `results/ext_wind_sea_edges.png`. Read the flags with `src.windsea.load_wind_sea`.

## Video

The video has 33 scenes and four parts of about five minutes, one per person: Simone, Titouan, Elia and Ali. Every scene consists of steps, and every press of the arrow key starts the next one.

| File | Content |
|---|---|
| `report/video/swell_video.pptx` | The slides, with one film per slide in 1080p and the words in the notes. The last slide is a page to place the camera. 66 MB |
| `report/video/swell_script.pdf` | The script for the recording: per slide the picture, what appears and what to say |
| `report/video/film/` | The code. `script.py` holds the order, the speakers and all words. `film.py` renders the scenes, `deck.py` builds the slides, `script_pdf.py` the PDF |

The slides and the PDF read `script.py`, so a change of the words belongs there. The films are only rendered again when a picture changes:

```bash
.venv/bin/python report/video/film/film.py swell --step 2   # one step of one scene
.venv/bin/python report/video/film/film.py --all            # everything, several hours
.venv/bin/python report/video/film/deck.py --small          # report/video/swell_video.pptx
.venv/bin/python report/video/film/deck.py                  # the same in 4K, about 620 MB, for the recording
.venv/bin/python report/video/film/script_pdf.py            # report/video/swell_script.pdf
```

`make video-films`, `make video-deck` and `make video-script` run the same commands. The films need `ffmpeg`, the ERA5 files of all years, the buoy files of step 1, the derived data of steps 2 to 6 and the files of the far-source extensions (`ext_far_sources.py`, `ext_far_direction.py`). The PDF needs `tectonic` or `latexmk`. Films, drafts and the deck in 4K go to `data/processed/video/`, which Git ignores: GitHub takes no file above 100 MB. All numbers and maps come from the network and from `results/`. The numbers that are counted once for the scenes (`change.npz` and `nets.npz`) are counted again when the network, the events or the far sources are newer. What is only drawn is named in the notes of the slide, such as the even speed of a swell on its way.

## Sharing the derived files

`events.nc`, `links.nc` and `network.nc` in `data/processed/` are too large for Git, with 60 to 100 MB each. There are two ways to get them:

1. Rebuild them with steps 4 to 6. This takes about 20 minutes.
2. Copy them from a group member who has built them into `data/processed/`.

Then check that they are the files that the committed results were made from:

```bash
.venv/bin/python pipeline/check_derived.py
```

The check compares the local files with `results/derived_files.csv`. This manifest holds two SHA-256 fingerprints per file: one of the file byte for byte, and one of its content, that is the nodes, time steps, delays and filter flags that define the result.

| Answer | Meaning |
|---|---|
| `identical` | The same bytes as the file of the manifest |
| `same content` | Other bytes, but the same events, links and filter flags. Another system or another library version can write the same content differently |
| `different` | Other data or other code. Pull the latest commit, then rebuild or copy again |
| `missing` | The file is not in `data/processed/` |

The pipeline uses no random numbers. Two runs of steps 4 to 6 on the same laptop gave identical bytes for all three files. Whether the bytes are also identical between two laptops has not been tested, which is why the manifest holds the fingerprint of the content as well.

Whoever changes steps 4 to 6 and commits new results writes the manifest again with `pipeline/check_derived.py --write` and commits it with the results.

`masks.nc` needs no entry: `src.masks.load_masks` checks it against `results/02_nodes.csv`.

## Tests

```bash
.venv/bin/python -m pytest
```

The tests in `tests/` check the great-circle distance, the non-Pacific line and the region outlines on known places, the node-set checks, both buoy header formats, the cleaning rules and the binning of the buoys onto the six-hourly ERA5 steps, the ERA5 file access, the event rule and its alternatives, the link scan and the significance test, and the speed, land and direction filters. They check the statistical measures and the centrality measures on small networks with a known answer and against networkx, that each null model keeps what it should, the community functions on planted groups, and the source-map functions on hand-made positions. The tests also cover the land masses and barriers of the land filter, the fingerprints of the derived files, the arrival events of the first extension and the wind sea, the storms and the local events of the second, the weights per time slice, the shuffle tests and the El Niño years, the two tests of step 16 on simulated in-strength with a planted signal and with none, the split by source band of step 18 on simulated series, the split of the swell energy of step 19 by direction, period, month and year, the wave direction of the buoys, the value per year of a record with gaps, and the rules of the network drawn from the map on a small ocean. For the video they check the order and the length of the four parts, two spoken numbers against `results/`, the drawing tools and the notes of the slides. They use small artificial cases whose answer is known and need no downloaded data. Eleven tests check the land filter on the real mask. They are marked `data` and are skipped where `data/processed/masks.nc` is missing.

GitHub runs the linter and the tests for every pull request and every push to `main` (`.github/workflows/ci.yml`). `make check` runs the same two commands on a laptop. `CONTRIBUTING.md` describes the workflow.

## Layout

| Path | Content |
|---|---|
| `data/` | Downloaded data, ignored by Git. The pipeline writes derived data to `data/processed/` |
| `src/` | Shared code: `era5.py` file access, `masks.py` cell categories, `buoys.py` buoy cleaning, `events.py` swell events, `links.py` link scan and significance, `network.py` filters and network, `measures.py` statistical properties of the network, `centrality.py` PageRank and betweenness, `nullmodels.py` random networks for comparison, `communities.py` swell basins, `sources.py` source maps of a coast, `maps.py` maps of node values for the figures, `figures.py` common look of the report figures (font, colours, map frame, distance circles, edges as great circles, key of the signs), `lowpoly.py` the sea and the land of the report maps as small triangles, `coastline.json` coastlines for drawing the maps, cut from Natural Earth 1:50 million (public domain) and not used by the analysis, `geo.py` distances, `derived.py` fingerprints of the derived files, `arrivals.py` arrival events of the far-source extension, `partitions.py` single swells of ERA5: direction filter of the far-source extension and swell energy by direction per year, `windsea.py` local events and the wind-sea check of the second extension, `slices.py` link measure per time slice and the shuffle tests, `enso.py` El Niño and La Niña years and the index per year, `elnino.py` in-strength per year against the El Niño index, as a map and split by the band of the sources, `geography.py` network drawn from the map alone |
| `pipeline/` | Numbered steps. `01_download_data.py` downloads the buoy files and the ERA5 swell fields into `data/`. The other steps are listed under Pipeline. `check_derived.py`, `ext_far_sources.py`, `ext_far_direction.py`, `ext_far_slices.py` and `ext_wind_sea.py` are not steps: see Sharing the derived files and the Extension sections |
| `tests/` | Tests of the shared code, run with pytest (no downloaded data needed) |
| `Makefile`, `pyproject.toml`, `.pre-commit-config.yaml`, `.github/` | Shortcuts for the commands of this page (`make help`), the settings of the linter and of pytest, optional checks before a commit, and the checks that GitHub runs on pull requests. See `CONTRIBUTING.md` |
| `results/` | Figures and tables for the report, and the node list `02_nodes.csv` |
| `report/` | Report, slides and recording. `report/main.tex` is the report in the course template (`report/Resources/`). `report/swell_network_report.pdf` is its PDF. Build it again with `make report` after every change of the text or of a figure, and commit both together. This needs `tectonic` or `latexmk`. Overleaf works too, with the folders `report/` and `results/`. The figures are read from `results/`. `report/method_diagram.py` draws the figure of the method from one real edge. It needs steps 2 and 4 to 6. `report/video/sources_animation.py` renders an animation of the sources of one coast for the video, as MP4 and as a still. A source lights up one travel time before the arrival, and a pulse moves from it along the great circle to the coast. The even speed of the pulse is a choice of the display: the network holds the travel time of an edge, not the position of the swell on the way. It needs step 6, and the rendered videos are ignored by Git. The slides, the script and the code of the video are described under Video |
| `docs/` | Project plan |
| `feasibility/` | Feasibility test of 15 November 2026 on the North Pacific, 2016 to 2019 |
