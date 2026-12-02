# Swell network

## Filters

- Speed: distance over travel time between 674 and 1,686 km per day (group speed of 10 s and 25 s swell), with 6 h of tolerance on the travel time.
- Land: at most 200 km of the great-circle path over land cells, path sampled every 50 km.
- Direction: circular mean of the swell direction at the matched target events within 45 degrees of the bearing from the target to the source.

| Step | Links left | Removed | Share of the significant links left |
|---|---|---|---|
| significant links (step 5) | 2,147,725 | | 100% |
| speed | 1,634,913 | 512,812 | 76.1% |
| land | 1,616,876 | 18,037 | 75.3% |
| direction | 1,262,298 | 354,578 | 58.8% |

- Paths that leave the data box (not known there, not counted as land): 0.5% of the links that pass the speed filter.
- Links that pass speed and land but have no matched event: 0.

## Direction convention of ERA5

Difference between the mean swell direction `mdts` at the target and the bearing from the target to the source, for the 1,616,876 links that pass speed and land, with `mdts` read as the direction the swell comes from:

- median 22 degrees,
- within 45 degrees: 78% of the links, 135 degrees or more: 1%.

If `mdts` were the direction the swell travels to, the differences would cluster near 180 degrees. Random directions would spread evenly, with a median of 90 degrees. The data therefore confirm "coming from", which the filter uses.

## Sensitivity to the filter constants

One constant is changed at a time. The row in bold is the network.

| Change | Edges |
|---|---|
| **speed 674 to 1,686 km/day, land 200 km, direction 45 degrees** | **1,262,298** |
| speed 500 to 1,700 km/day (feasibility study) | 1,268,263 |
| speed 12 to 25 s swell | 1,260,734 |
| land tolerance 0 km | 1,246,260 |
| land tolerance 500 km | 1,272,274 |
| land tolerance none | 1,275,745 |
| direction tolerance 30 degrees | 1,010,226 |
| direction tolerance 60 degrees | 1,406,536 |
| direction tolerance none | 1,616,876 |

## Network

- Nodes: 4,136, of which 3,968 were tested for links.
- Edges: 1,262,298 (8.02% of the ordered pairs of tested nodes).
- Pairs with edges in both directions: 13,289.
- Outgoing edges per tested node: median 242, max 1120, without any 32.
- Incoming edges per tested node: median 226, max 1388, without any 13.
- Travel time: median 2.25 days, middle half 1.50 to 3.50 days, longest 14.00 days. At 6 h: 2.4%.
- Distance: median 3,073 km, 90th percentile 5,637 km.
- Speed of edges with a travel time of 1 day or more: median 1,250 km per day.
- Direction difference: median 16 degrees. Matched events per edge: median 57.
- Weight q: median 0.159.

| Region of the source | Edges | Region of the target | Edges |
|---|---|---|---|
| open Pacific | 1,216,369 | open Pacific | 1,246,781 |
| marginal sea | 5,593 | marginal sea | 6,949 |
| Indian Ocean sector | 40,336 | Indian Ocean sector | 8,568 |
