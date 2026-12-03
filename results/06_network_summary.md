# Swell network

## Filters

- Speed: distance over travel time between 674 and 1,686 km per day (group speed of 10 s and 25 s swell), with 6 h of tolerance on the travel time.
- Land: at most 200 km of the great-circle path over land cells, and at most 100 km over a land mass of 3 or more connected cells. Path sampled every 50 km.
- Direction: circular mean of the swell direction at the matched target events within 45 degrees of the bearing from the target to the source.

| Step | Links left | Removed | Share of the significant links left |
|---|---|---|---|
| significant links (step 5) | 2,194,087 | | 100% |
| speed | 1,672,112 | 521,975 | 76.2% |
| land | 1,642,778 | 29,334 | 74.9% |
| direction | 1,277,739 | 365,039 | 58.2% |

- Paths that leave the data box (not known there, not counted as land): 3,850 of the significant links (0.18%) and 3,014 edges of the network (0.24%). They leave to the south 3,850, to the north 0, to the east or west 0. South of the box lie open water and, farther south, the sea ice and the coast of Antarctica, so these paths are not checked for land. The flag `leaves_box` marks them.
- Links that pass speed and land but have no matched event: 0.

## Land filter: islands and barriers

The land mask holds 868 land cells in 21 connected land masses (cells that touch, also at a corner). 13 of them have 3 or more cells and count as barriers: the continents and the large islands. The other 8 are islands of one or two cells, which are smaller than the cells that stand for them. A path may cross 200 km of land cells in all and 100 km of barriers.

The 1,299,809 links that pass the speed and the direction filter, by their path:

| Path | Links | Kept |
|---|---|---|
| no land | 1,268,198 | yes |
| land, within both limits | 9,541 | yes |
| of these: more than 100 km of land, at most 100 km of it over barriers (paths past an island of one or two cells) | 3,123 | yes |
| more than 100 km over barriers, up to 200 km of land in all | 7,386 | no |
| more than 200 km of land | 14,684 | no |

The limit for barriers removes 7,386 links that a single limit of 200 km would keep. By the barrier that their path crosses for the longest stretch:

| Barrier | Cells | Links removed |
|---|---|---|
| South Island of New Zealand | 3 | 2,353 |
| North Island of New Zealand | 4 | 1,694 |
| Australia with Tasmania | 154 | 1,468 |
| Japan (Honshu and Hokkaido) | 10 | 863 |
| South America north of 18 S | 67 | 445 |
| North America | 439 | 405 |
| South America south of 22 S | 29 | 115 |
| Kamchatka | 12 | 41 |
| Asia | 110 | 2 |

- Barriers without such a link: Alaska, coast of China at 120 E, Sulawesi, New Guinea.
- Islands of one or two cells, by their first cell: 56 N 200 E, 22 N 280 E, 20 N 204 E, 8 N 124 E, 6 S 150 E, 10 S 120 E, 10 S 124 E, 18 S 178 E.

## Direction convention of ERA5

Difference between the mean swell direction `mdts` at the target and the bearing from the target to the source, for the 1,642,778 links that pass speed and land, with `mdts` read as the direction the swell comes from:

- median 22 degrees,
- within 45 degrees: 78% of the links, 135 degrees or more: 1%.

If `mdts` were the direction the swell travels to, the differences would cluster near 180 degrees. Random directions would spread evenly, with a median of 90 degrees. The data therefore confirm "coming from", which the filter uses.

## Speed of the edges against the swell of their events

The speed filter keeps a link when some swell between 10 s and 25 s could have made the trip. That the edges lie inside this range is therefore true by construction and shows nothing. The test that is left is the period that was measured: each edge is compared with the group speed of the peak wave period `pp1d` at the target events that it counted (column `peak_period_s`). The ratio of the two speeds is the column `speed_ratio`; 1 means that the delay is the travel time of that swell.

- Peak period of the counted target events, per edge: median 15.6 s, middle half 14.8 to 16.0 s, largest 18.0 s. Edges whose peak period reaches 20 s: 0. Edges without a value (all counted events in the year without `pp1d`): 77.
- Group speed at the median peak period of all events (14.0 s): 942 km per day. Median speed of the edges with a travel time of 1 day or more: 1,249 km per day.

| Edges | With a peak period | Speed ratio, median | Middle half | Within 20% of 1 |
|---|---|---|---|---|
| all edges | 1,277,662 | 1.21 | 1.09 to 1.45 | 48% |
| travel time of 12 h or less (`short_lag`) | 91,864 | 1.78 | 1.34 to 2.19 | 15% |
| travel time of 1 day or more | 1,130,605 | 1.19 | 1.09 to 1.38 | 52% |
| travel time of 2 days or more | 803,905 | 1.15 | 1.07 to 1.28 | 62% |
| travel time of 4 days or more | 255,081 | 1.10 | 1.05 to 1.16 | 86% |
| 1 day or more, mid-latitudes -> tropics | 574,625 | 1.13 | 1.06 to 1.24 | 68% |
| 1 day or more, mid-latitudes -> mid-latitudes | 405,622 | 1.32 | 1.18 to 1.53 | 29% |
| 1 day or more, tropics -> tropics | 146,519 | 1.18 | 1.07 to 1.35 | 54% |
| all edges, with the mean swell period `mpts` in place of the peak period | 1,277,739 | 1.50 | 1.37 to 1.73 | 3% |

- Edges with a travel time of 1 day or more arrive 0.53 days earlier in the median than swell of their peak period would (travel time minus distance over group speed).
- The mean swell period is shorter than the peak period, so it gives a lower group speed and a ratio that is further from 1. It is not the period that sets the speed of the energy, and it is not used.
- The speed filter does not make this result: the median speed of the links with a travel time of 2 days or more is 1,223 km per day before the filters, 1,217 after the speed filter and 1,220 in the network.
- A ratio above 1 means that the events at the target follow those at the source sooner than swell of the measured period can travel. A storm that moves towards the target, or that covers source and target one after the other, shortens the delay in this way. Edges with a ratio far above 1 are therefore candidates for storm motion. The period check of the next section flags them.

## Period check: edges that are faster than their swell

A link fails the check when its distance is more than 1.2 x the group speed of its peak period x (travel time + 6 h). The margin of 20% allows a link to be that much faster than its swell, and the 6 h are the tolerance on the travel time of the speed filter. Only links that are too fast fail. They are what a storm gives that moves from the source to the target.

The check is not a filter. The edges that fail stay in the network with the flag `pass_period` set to False. `load_network(strict=True)` returns the strict network, the edges that pass.

- Share of the links that pass the check: 51.9% of the 2,194,087 significant links before any filter, 67.5% after the speed filter, 69.8% of the edges of the network.
- Strict network: 892,345 of the 1,277,739 edges. 385,394 edges fail the check (30.2%).
- Links without a peak period cannot be tested and pass: 289 of the significant links, 77 of them edges of the network.
- The limit of the check equals the upper limit of the speed filter at a peak period of 20.8 s and is stricter below it. The longest peak period of a link is 18.1 s.
- Median speed ratio: 1.21 in the network, 1.13 in the strict network. The second number follows from the selection and is no further evidence.
- The strict network in numbers: travel time median 2.75 days, distance median 3,318 km, outgoing edges per tested node median 154, incoming 125.

Edges of the network that fail the check:

| Travel time | Edges | Fail | Share |
|---|---|---|---|
| 6 h | 37,052 | 10,240 | 28% |
| 12 h | 54,850 | 23,838 | 43% |
| 18 h | 55,207 | 26,567 | 48% |
| 1 day to under 2 days | 326,724 | 153,957 | 47% |
| 2 days to under 4 days | 548,825 | 157,851 | 29% |
| 4 days or more | 255,081 | 12,941 | 5% |

| Latitude of source -> target (mid-latitudes: beyond 20 degrees) | Edges | Fail | Share |
|---|---|---|---|
| mid-latitudes -> tropics | 583,301 | 109,661 | 19% |
| mid-latitudes -> mid-latitudes | 503,550 | 226,705 | 45% |
| tropics -> tropics | 186,289 | 47,991 | 26% |
| tropics -> mid-latitudes | 4,599 | 1,037 | 23% |

The strict network for other margins. The row in bold is the check as stored.

| Margin | Edges of the strict network |
|---|---|
| 10% | 673,337 |
| **20%** | **892,345** |
| 30% | 1,032,797 |
| 20%, without the tolerance of 6 h | 619,350 |

## Sensitivity to the filter constants

One constant is changed at a time. The row in bold is the network.

| Change | Edges |
|---|---|
| **speed 674 to 1,686 km/day, land 200 km and 100 km over large land masses, direction 45 degrees** | **1,277,739** |
| speed 500 to 1,700 km/day (feasibility study) | 1,283,291 |
| speed 12 to 25 s swell | 1,276,438 |
| land: no stricter limit for large land masses (200 km over any land) | 1,285,125 |
| land: 100 km over any land | 1,274,616 |
| land: no land at all on the path | 1,268,198 |
| land: 500 km over any land | 1,295,899 |
| land: no land filter | 1,299,809 |
| land: large land masses from 2 connected cells | 1,277,711 |
| land: large land masses from 5 connected cells | 1,281,786 |
| direction tolerance 30 degrees | 1,019,301 |
| direction tolerance 60 degrees | 1,427,947 |
| direction tolerance none | 1,642,778 |
| speed filter without the tolerance of 6 h on the travel time | 1,122,514 |
| without the edges with a travel time of 12 h or less | 1,185,837 |

## Network

- Nodes: 4,136, of which 3,968 were tested for links.
- Edges: 1,277,739 (8.12% of the ordered pairs of tested nodes).
- Pairs with edges in both directions: 15,224.
- Outgoing edges per tested node: median 246, max 1163, without any 34.
- Incoming edges per tested node: median 224, max 1439, without any 16.
- Most outgoing edges: 1,163 at 54 S 210 E. North of the equator: 870 at 36 N 188 E. Most incoming edges: 1,439 at 8 N 252 E.
- Travel time: median 2.25 days, middle half 1.50 to 3.50 days, longest 14.00 days. At 6 h: 2.9%.
- Distance: median 3,095 km, 90th percentile 5,772 km.
- Speed of edges with a travel time of 1 day or more: median 1,249 km per day.
- Direction difference: median 16 degrees. Matched events per edge: median 59.
- Weight q: median 0.158. By distance: 0 to 1,000 km 0.41, 1,000 to 3,000 km 0.21, 3,000 to 6,000 km 0.13, 6,000 to 20,000 km 0.10. q falls with distance, so measures built on q favour near neighbours.
- Edges whose distance over travel time exceeds the group speed of 25 s swell (1,686 km/day): 12.0%. They pass only through the tolerance of one time step on short travel times.
- Short travel times (flag `short_lag`): 37,052 edges (2.9%) at 6 h and 91,902 (7.2%) at 12 h or less. At 6 h the tolerance is as long as the travel time, so the speed filter sets no lower limit on the distance: these edges span 206 to 775 km (5th to 95th percentile), a nominal speed of 1,835 km per day in the median. A storm that covers both nodes within a few hours gives the same pattern as swell that travels between them, so these edges are the least certain ones.
- Spread of the matched directions (1 - mean resultant length): median 0.09, 90th percentile 0.31.
- Pairs with edges in both directions after each filter: significant 193,231, speed 86,814, land 86,563, direction 15,224.
- Edges between the hemispheres (north of 20 N <-> south of 20 S): 2,183.

| Region of the source | Edges | Region of the target | Edges |
|---|---|---|---|
| open Pacific | 1,233,591 | open Pacific | 1,262,453 |
| marginal sea | 4,255 | marginal sea | 6,674 |
| Indian Ocean sector | 39,893 | Indian Ocean sector | 8,612 |

## Sources of the four coasts

The coasts of `06_coast_sources.png`. The sources of a coast are the nodes with an edge to its node. The strict network holds the sources whose edge passes the period check.

| Coast | Node | Position | Sources | In the strict network | Within 4 days | Longest travel time | Farthest source | South of the equator |
|---|---|---|---|---|---|---|---|---|
| Hawaii (north shore) | 948 | 22 N 202 E | 247 | 201 | 247 | 4.00 days | 5,440 km at 28 N 148 E | 0 |
| California | 528 | 36 N 236 E | 275 | 200 | 274 | 8.75 days | 7,525 km at 0 N 174 E | 0 |
| central Chile | 3068 | 34 S 286 E | 405 | 343 | 394 | 4.50 days | 5,828 km at 58 S 214 E | 405 |
| eastern Australia | 3001 | 34 S 152 E | 23 | 12 | 23 | 1.00 days | 1,428 km at 46 S 158 E | 23 |
