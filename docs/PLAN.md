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
- **Same network for all:** fixed random seeds in the link step, so every laptop produces the identical network.

## Pipeline

1. **Data:** ERA5 fields, masks for land, sea ice and non-Pacific cells, cleaned buoys.
2. **Events:** per cell, swell above its own monthly 95th percentile with a period of 10 s or more.
3. **Links:** lagged event coincidence up to 14 days, significance from time-shifted surrogates.
4. **Filters:** keep links whose distance and delay fit swell speed, and whose swell direction at the target points back to the source.
5. **Network:** directed, weighted, with a travel time on every edge.

## Analysis, mapped to class

| Course topic | Use in the project |
|---|---|
| Statistical properties | In and out degree, strength, link length, reciprocity, clustering, area-weighted by latitude |
| Centrality | Sources (out-strength, PageRank on the reversed graph), sinks, corridors (betweenness) |
| Random graphs | Null models: Erdős–Rényi, directed configuration model |
| Communities | Swell basins, tested against the null models and across thresholds |
| Scale-free | Test for heavy tails. Probably absent in a spatial network, which is a result too |
| Robustness | Remove top source regions vs random cells, measure lost supply to a coast |

The research question is answered with source maps: for a few surf coasts, which cells feed them and after how many days. Validation uses swell theory, the buoys and published source regions.

## Extensions beyond class

- **Spatial null model (recommended):** nearby cells link trivially. A null model that preserves distance shows which structure is more than geography.
- **Seasonal layers (recommended):** separate networks for northern winter and summer. Hawaii should switch from North Pacific to Southern Ocean sources.
- **Optional:** flow-based communities (Infomap) vs modularity, or El Niño vs La Niña years.

## Milestones

- **Milestone 1:** Data complete on every laptop
- **Milestone 2:** Masks and cleaned buoys ready
- **Milestone 3:** Events extracted for every cell
- **Milestone 4:** Links computed and tested for significance
- **Milestone 5:** Links filtered, network v1 exists
- **Milestone 6:** Network statistics and centrality done
- **Milestone 7:** Null models and communities done
- **Milestone 8:** Source maps for the target coasts done
- **Milestone 9:** Validation done
- **Milestone 10:** Seasonal layers done
- **Milestone 11:** Analysis frozen
- **Milestone 12:** Report and slides complete
- **Milestone 13:** Clean-clone rerun passed
- **Milestone 14:** Video recorded
- **Milestone 15:** Submission

## Open decisions

- **Development data:** start on the 2016 to 2019 sample and do not wait for the download.
- **Target coasts:** three or four, for example Hawaii, California, Chile and eastern Australia.
- **Fallback:** if the download stalls, a shorter period such as 2010 to 2025.
