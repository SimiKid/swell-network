# Swell network

## Filters

- Speed: distance over travel time between 674 and 1,686 km per day (group speed of 10 s and 25 s swell), with 6 h of tolerance on the travel time.
- Land: at most 200 km of the great-circle path over land cells, path sampled every 50 km.
- Direction: circular mean of the swell direction at the matched target events within 45 degrees of the bearing from the target to the source.

| Step | Links left | Removed | Share of the significant links left |
|---|---|---|---|
| significant links (step 5) | 2,194,087 | | 100% |
| speed | 1,672,112 | 521,975 | 76.2% |
| land | 1,651,951 | 20,161 | 75.3% |
| direction | 1,285,137 | 366,814 | 58.6% |

- Paths that leave the data box (not known there, not counted as land): 0.4% of the links that pass the speed filter.
- Links that pass speed and land but have no matched event: 0.

## Direction convention of ERA5

Difference between the mean swell direction `mdts` at the target and the bearing from the target to the source, for the 1,651,951 links that pass speed and land, with `mdts` read as the direction the swell comes from:

- median 22 degrees,
- within 45 degrees: 78% of the links, 135 degrees or more: 1%.

If `mdts` were the direction the swell travels to, the differences would cluster near 180 degrees. Random directions would spread evenly, with a median of 90 degrees. The data therefore confirm "coming from", which the filter uses.

## Sensitivity to the filter constants

One constant is changed at a time. The row in bold is the network.

| Change | Edges |
|---|---|
| **speed 674 to 1,686 km/day, land 200 km, direction 45 degrees** | **1,285,137** |
| speed 500 to 1,700 km/day (feasibility study) | 1,290,748 |
| speed 12 to 25 s swell | 1,283,818 |
| land tolerance 0 km | 1,268,210 |
| land tolerance 500 km | 1,295,911 |
| land tolerance none | 1,299,809 |
| direction tolerance 30 degrees | 1,024,767 |
| direction tolerance 60 degrees | 1,436,005 |
| direction tolerance none | 1,651,951 |

## Network

- Nodes: 4,136, of which 3,968 were tested for links.
- Edges: 1,285,137 (8.16% of the ordered pairs of tested nodes).
- Pairs with edges in both directions: 15,224.
- Outgoing edges per tested node: median 248, max 1164, without any 32.
- Incoming edges per tested node: median 227, max 1439, without any 14.
- Travel time: median 2.25 days, middle half 1.50 to 3.50 days, longest 14.00 days. At 6 h: 2.9%.
- Distance: median 3,090 km, 90th percentile 5,765 km.
- Speed of edges with a travel time of 1 day or more: median 1,250 km per day.
- Direction difference: median 16 degrees. Matched events per edge: median 58.
- Weight q: median 0.158. By distance: 0 to 1,000 km 0.41, 1,000 to 3,000 km 0.21, 3,000 to 6,000 km 0.13, 6,000 to 20,000 km 0.10. q falls with distance, so measures built on q favour near neighbours.
- Edges whose distance over travel time exceeds the group speed of 25 s swell (1,686 km/day): 12.0%. They pass only through the tolerance of one time step on short travel times.
- Spread of the matched directions (1 - mean resultant length): median 0.09, 90th percentile 0.31.
- Pairs with edges in both directions after each filter: significant 193,231, speed 86,814, land 86,693, direction 15,224.
- Edges between the hemispheres (north of 20 N <-> south of 20 S): 2,193.

| Region of the source | Edges | Region of the target | Edges |
|---|---|---|---|
| open Pacific | 1,238,600 | open Pacific | 1,269,790 |
| marginal sea | 5,103 | marginal sea | 6,711 |
| Indian Ocean sector | 41,434 | Indian Ocean sector | 8,636 |
