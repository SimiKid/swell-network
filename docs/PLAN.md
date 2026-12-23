# Project plan

## Goal

Build a directed network of swell propagation across the Pacific from ERA5 data (2005 to 2025), analyse it with the course methods, and show which regions feed which coasts.

## What the course grades

- **Involved and innovative:** an advanced analysis is "strongly encouraged". The data is public, so the innovation comes from building the network ourselves and from the analysis.
- **Individual contribution:** each member is graded on their own part and presents in the video. The report ends with an authorship statement.
- **Two checkpoints:** every member must understand the objectives and methods. A weak grasp can lower the grade or mean a fail.
- **Deliverables:** report of 7,000 to 8,500 words, code and data access, 20-minute video, slides.

## Data

- **Shared folder:** one member downloads the data with the script from the README and shares it in the OneDrive folder `swell-network-data`. The others copy it into `data/`.
- **Not on Git:** `data/` is ignored. The README and the script are the instructions to access the data.
- **Same network for all:** the link step uses no random numbers (its chance values come from whole-year shifts), so every laptop produces the identical network. Any later step that uses random numbers must fix its seed.

## Pipeline

1. **Data:** ERA5 fields, masks for land, sea ice and non-Pacific cells, cleaned buoys.
2. **Events:** per cell, swell above its own monthly 95th percentile with a period of 10 s or more.
3. **Links:** lagged event coincidence up to 14 days, significance from time-shifted surrogates.
4. **Filters:** keep links whose distance and delay fit swell speed, whose path does not cross land, and whose swell direction at the target points back to the source.
5. **Network:** directed, weighted, with a travel time on every edge.

## Analysis, mapped to class

| Course topic | Use in the project |
|---|---|
| Statistical properties | In and out degree, strength, link length, reciprocity, clustering, area-weighted by latitude |
| Centrality | Sources (out-strength, PageRank on the reversed graph), sinks, corridors (betweenness) |
| Random graphs | Null models: Erdős–Rényi, directed configuration model |
| Communities | Swell basins, tested against the null models and across thresholds |
| Scale-free | Test for heavy tails. Probably absent in a spatial network, which is a result too |
| Percolation and robustness | Remove cells one by one and track the largest connected component, once at random and once as an attack on the strongest sources. Compare the breakdown point with the Molloy–Reed prediction and with the null models. Measure the lost supply to a coast |
| Epidemic spreading | SI process seeded at a storm region, spreading along the edges with their travel times. Arrival-time map per coast, checked against the observed delays. Immunisation as the question of which cells block the supply to a coast |
| Social networks | k-shell of every cell and its spreading ability. Test whether k-shell or degree predicts spreading ability better. Homophily measure for the share of links that stay within a hemisphere |

The research question is answered with source maps: for a few surf coasts, which cells feed them and after how many days. Validation uses swell theory, the buoys and published source regions. It follows the three steps from the course: face validation, empirical input validation and empirical output validation. The code is verified with test cases, such as simulated data with a known swell speed.

## Core of the report (proposed on 7 December 2026, not agreed)

The report does not have to use every method of the course. It picks the methods that fit the data and shows what they say about swell. The proposed core is one question, where the waves of a coast come from, with four answers:

1. **Directional flow:** swell runs from the south and the west towards the equator and the east. 88% of the edges point towards the equator and 84% east, against 64% and 50% in the distance model, so this is more than geography (`results/09_null_model_summary.md`).
2. **Source maps of the coasts:** which cells feed a coast, from which side and after how many days (`results/11_source_summary.md`).
3. **Height against period:** the events on the swell height find the near sources of the largest swell. The arrivals on the wave period find far sources, such as the Southern Ocean for the south side of Hawaii and for California (`results/ext_far_sources.md`).
4. **Change over time:** whether the supply of a coast shifts with the season or with El Niño. Step 15 and the slices of the far sources answer it (`results/15_slice_summary.md`, `results/ext_far_slices.md`).

What this means for the other methods:

- **Shortened to about one sentence each:** betweenness (noise from cell to cell), PageRank (an effect of the box edge), k-shell (ignores direction), robustness and spreading (no physical counterpart). The sentence says why the method does not fit this network. Code and results stay in the repository.
- **Kept as support:** the basic statistics, the distance model and the validation. The swell basins stay short, because most of their modularity is geography.
- **Length:** the text of the report has about 13,000 words without tables and figures (rough count of 7 December 2026), and the limit is 8,500. The related work, Milestone 11, the discussion and the conclusion are still missing.

## Extensions beyond class

- **Spatial null model (recommended):** nearby cells link trivially. A null model that preserves distance shows which structure is more than geography.
- **Networks per time slice (proposed on 5 December 2026, built on 7 December 2026, for the group to review):** a wider version of the seasonal layers. Built as `pipeline/15_time_slices.py`, result in `results/15_slice_summary.md`. It follows the advice from the check-in with the teaching assistant to use several networks and a time series approach.
  - **Idea:** the network of steps 4 to 6 stays the fixed set of edges. For each time slice only the weight of every edge is counted again, from the events of that slice: the link measure q with the same window and travel time. An edge then has one weight per slice, and a node has one source strength per slice.
  - **Slices by season:** northern winter against northern summer.
  - **Slices by climate state:** El Niño, neutral and La Niña years. The events per year are highest in 2010, 2015 and 2016 (`results/04_event_summary.md`). Whether this is El Niño is the question to test, not a result.
  - **Slices by year:** 20 values per coast, from July to June, because El Niño peaks around the turn of the year, shown as a time series of the supply to that coast. Descriptive only, because one year holds few events per edge.
  - **Why fixed edges and not one network per slice:** the significance test needs many events per pair, and a year has about 1/21 of them. Networks built per year would differ mostly by noise. With the same edges in every slice, a change in a measure is a change in the swell and not in which links passed a threshold. A new count on the existing edges also takes minutes, where a link scan with its 20 shifted scans takes about 20 minutes per slice.
  - **Test for the differences:** shuffle the labels of the years (which years count as El Niño) many times with a fixed seed, and compare the real difference with the shuffled ones. Any two groups of years differ somewhat, so a difference without this test shows nothing. For the seasons the test shuffles which years supply the winter and which the summer events.
  - **Climate state from outside:** the El Niño years come from a published index and not from our own event counts, otherwise the result is circular. Used is the RONI of NOAA, the official index since February 2026, with the older ONI as a check (`src/enso.py`).
  - **Limit:** the slices keep the same events, so they do not recover the missing far sources. Hawaii is not expected to gain Southern Ocean sources in summer. A shift of the sources within the North Pacific would still be a result.
  - **Slices on the far sources (built on 7 December 2026, agreed on 23 December 2026):** `pipeline/ext_far_slices.py`, result in `results/ext_far_slices.md`. The same slices on the far-source extension below. Its sources of each coast stay fixed, and their link measure is counted again per slice from the arrival events on the wave period. This can test whether Hawaii and California get more of their long-period swell from the Southern Ocean in the northern summer, which the slices of the network cannot. It covers 2005 to 2024, because the file of 2025 has no peak period. Its sources are candidates and not edges.
  - **Sources:** every reference for this part (the index, temporal networks, climate networks under El Niño) is checked against the publisher by a separate review before it enters `report/thesis.bib`.
- **Richer random networks (built on 23 December 2026, from the feedback of the teaching assistant):** `pipeline/09b_richer_null_models.py`, result in `results/09b_richer_null_models.md`. The random network keeps the distances, then also the compass direction, then also the latitude band of the source, and goes through the same tests as the real one.
- **A network from the map alone (built on 23 December 2026, from the feedback of the teaching assistant):** `pipeline/17_geography_network.py`, result in `results/17_geography_summary.md`. A method that should not work here, with a hypothesis: the map and the storm belts are enough to find the sources of a coast. Tested against the network of today.
- **Optional:** flow-based communities (Infomap) vs modularity.
- **Far sources from the wave period (agreed on 23 December 2026):** `pipeline/ext_far_sources.py` defines arrival events on the peak wave period at five coasts and looks for their sources with the link measure and the year-shift test of step 5. It finds sources south of the equator for the south side of Hawaii (508 of 855) and for California (532 of 987), where the network has none. Its sources are candidates and not edges, and it does not change the network. The direction filter on the single swells of ERA5 keeps 507 of the 508 and 492 of the 532 (`pipeline/ext_far_direction.py`, `results/ext_far_direction.md`). The group agreed on 23 December 2026 to keep it in the report. Result and limits: `results/ext_far_sources.md`.

## Methods outside the course

The course asks us to say which methods are not course material. The analysis table above uses course methods. These parts do not, and the report names them in its own subsection:

- **Link measure:** event synchronisation (Quian Quiroga et al. 2002), as used for climate networks of extreme rainfall (Boers et al. 2019), with a fixed window and a scan over the delay.
- **Significance test:** chance values from time-shifted event series (whole-year shifts), thresholds per group of similar pairs, the check on held-out shifts and the second chance model with shifts inside the year (`pipeline/05b_check_null.py`).
- **False discovery rate** (Benjamini and Hochberg 1995): not applied to the links. About 0.7% of the significant links are expected by chance (15,800 of 2,194,087), below the usual limit of 5%. Applied to the p-values of the time slices.
- **Filters:** group speed of deep-water waves, great-circle paths over the land mask, circular mean of directions. Physics and geometry, not network methods.
- **Drawn networks:** the two richer null models of step 09b and the rules of step 17 are our own constructions.
- **Planned for the analysis:** the distance-preserving null model and the thinning to a backbone (strongest k edges per node, or the disparity filter of Serrano et al. 2009). Infomap, if the optional extension is done. The edge weights per time slice, the test with shuffled year labels and the adjustment for many tests (Benjamini and Hochberg 1995).

## Milestones

- **Milestone 1:** Data complete on every laptop
- **Milestone 2:** Masks and cleaned buoys ready
- **Milestone 3:** Events extracted for every cell
- **Milestone 4:** Links computed and tested for significance
- **Milestone 5:** Links filtered, network v1 exists
- **Milestone 6:** Network statistics and centrality done
- **Milestone 7:** Null models and communities done
- **Milestone 8:** Source maps for the target coasts done
- **Milestone 9:** Robustness, spreading simulation and best spreaders done
- **Milestone 10:** Validation done
- **Milestone 11:** Time slices by season, climate state and year done, for the network and for the far sources
- **Milestone 12:** Analysis frozen
- **Milestone 13:** Report and slides complete
- **Milestone 14:** Clean-clone rerun passed
- **Milestone 15:** Video recorded
- **Milestone 16:** Submission

## Open decisions

- **Swell partitions (settled: downloaded on 12 December 2026 and used for the direction filter of the far-source extension only):** the question was whether we should download the separate ERA5 swell partitions (height, period and direction of the first, second and third swell). For: each swell train has its own direction, so far sources such as Southern Ocean swell at Hawaii could be tested with the direction filter. Against: a new download from Copernicus for 2005 to 2025 and a rerun of the pipeline from the events on, with the submission on 11 January 2027. A smaller option is to download the partitions only for a few target coasts and use them in the far-source extension.
- **Development data:** start on the 2016 to 2019 sample and do not wait for the download.
- **Target coasts:** three or four, for example Hawaii, California, Chile and eastern Australia.
- **Fallback:** if the download stalls, a shorter period such as 2010 to 2025.
- **Moving storms:** a storm that moves from node i to node j gives an edge i -> j that is not travelling swell. Storms move at the speed of swell, so the speed filter cannot remove these edges and the direction filter removes only part. A count of west-to-east edges cannot separate the two, because real swell also travels mostly east and towards the equator. The check is done in step 6: swell obeys the dispersion relation, so for an edge of real swell the speed (distance over travel time) should match the group speed of the peak wave period of the matched events, c_g = g T / (4 pi). A moving storm has no such relation. The ratio of the two speeds is the column `speed_ratio` of the network. Result (`results/06_network_summary.md`): median 1.21 over all edges and 48% of the edges within 20% of 1; 1.32 for edges within the mid-latitudes, 1.13 from the mid-latitudes into the tropics, 1.10 for travel times of 4 days or more. Decision of 2 December 2026: the edges stay in the network and are flagged. The flag `pass_period` is False for an edge that is more than 20% faster than swell of its peak period, with the 6 h tolerance of the speed filter (385,394 edges, 30.2%). `load_network(strict=True)` returns the strict network without them (892,345 edges). Check the results that rest on travel times (source maps, arrival times) on the strict network, and compare both networks in the robustness milestone. The margin of 20% is a choice: 10% leaves 673,337 edges and 30% leaves 1,032,797. The limitation is in the report.

## Notes for the analysis (independent review of 2 December 2026)

These points come from a review of Milestones 3 to 5. They change how the network should be used in Milestones 6 to 11.

- **No paths as travel times.** Swell is not re-emitted at the cells it passes, so chaining edges is not propagation. Because short edges pass the speed filter with a tolerance of 6 hours, a chain of short edges often arrives earlier than the direct edge. Use direct edges for source maps and arrival times. Shortest paths, betweenness and spreading simulations on travel times measure this artefact and must not be read physically. If betweenness is used as a structural measure, use a distance such as 1/q or -log q, never q itself, and sample (`k=` in networkx). The graph of `load_network(as_graph=True)` has -ln q as the edge attribute `cost`.
- **"Source" means upstream, not storm centre.** Under an active storm ERA5 puts most of the energy into wind sea, so the swell height there is low. An event marks swell passing a cell. The sources of a coast are the cells upstream of it. Call them upstream regions or source areas, and name storm-generation areas only with separate evidence.
- **q falls with distance.** Strength and PageRank weighted by q favour near neighbours. Compare with a distance-matched expectation or report the measures together with distance.
- **Null models.** The network is dense and spatial. Erdős–Rényi and the configuration model are rejected trivially. The distance-preserving null model is therefore needed for every claim about structure, not only as an extension.
- **Robustness and percolation** on the full network never come near a breakdown. Use a thinned backbone (for example the strongest k edges per node or a disparity filter) and show how the result depends on the thinning.
- **Edges of the data box and grid density.** Nodes near 60 S and 120 E lose sources outside the box, and cells shrink towards the poles. Weight by area where counts are compared, and mention the box edges.
- **Far sources.** Southern Ocean swell at Hawaii is rare as an event (11 events from June to August in 21 years). Seasonal networks (Milestone 11) are unlikely to recover it. Events from the separate ERA5 swell partitions could recover it. This is up for discussion (see Open decisions). A simpler extension on the peak wave period is built (see Extensions beyond class).
- **Configuration model by edge swaps.** `nx.directed_configuration_model` builds a multigraph. At the density of this network (about 8% of the ordered pairs of tested nodes) about one edge in ten comes out as a parallel edge or a self-loop and is lost when the result is turned into a simple graph, so the degrees are not kept. Use degree-preserving edge swaps instead: start from the real network and exchange the targets of two random edges many times (a -> b and c -> d become a -> d and c -> b), skipping every swap that would create a self-loop or an edge that already exists. Every node keeps its in- and out-degree. `nx.directed_edge_swap` does the same with three edges at a time, but it needs about 20 minutes for 10 swaps per edge here; a version on numpy arrays of sources and targets is much faster. Fix the seed.
- **PageRank in networkx needs scipy.** It is in `requirements.txt` for this reason.
