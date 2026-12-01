# Links

Events of step 4, 30680 time steps. Delays from 6 h to 14 days, counted with a tolerance of 1 time step on either side.

## Method

- Tested nodes: 3968 of 4136, those with at least 42 events. The other 168 nodes have no links.
- Ordered pairs tested: 15,741,056.
- Chance values: the same scan with the events of the target node shifted by 1 to 20 whole years (20 scans, 314,821,120 values). No random numbers are used.
- Threshold: 99.9th percentile of the chance values, separately in 10 groups of pairs with similar sqrt(n_i n_j).
- Time: 31 s per scan.

## Counts

- Significant links: 2,147,725 of 15,741,056 ordered pairs (13.64%).
- Expected by chance at the 99.9th percentile: about 15,741 (0.1% of the pairs).
- Links in both directions (i -> j and j -> i): 198,998 pairs.
- Outgoing links per tested node: median 502, max 1287, without any 0.
- Incoming links per tested node: median 394, max 1775, without any 0.
- Link measure q of the significant links: median 0.139.

## Delays

- Delay of the significant links: median 1.75 days, middle half 0.75 to 3.00 days.
- At the shortest delay (6 h): 11.2%. At the longest (14 days): 0.0%.
- Distance of the significant links: median 2,878 km, 90th percentile 5,376 km.

## Check against swell speeds (not a filter)

- Share of significant links whose distance and delay fit 500 to 1700 km per day: 72%. Non-significant pairs: 55%.
- Implied speed of links with a delay of 1 day or more: median 1,278 km per day, middle half 1,157 to 1,549. Swell of 12 to 20 s travels 810 to 1,350 km per day.

## Thresholds per group

Groups of pairs by sqrt(n_i n_j), the geometric mean of the two event numbers.

| Group | sqrt(n_i n_j) | Pairs | Threshold | Links |
|---|---|---|---|---|
| 0 | 42 to 187 | 1,574,098 | 0.075 | 155,893 |
| 1 | 187 to 237 | 1,574,026 | 0.076 | 166,042 |
| 2 | 237 to 271 | 1,573,938 | 0.078 | 286,851 |
| 3 | 271 to 301 | 1,573,996 | 0.080 | 274,427 |
| 4 | 301 to 329 | 1,574,442 | 0.082 | 225,712 |
| 5 | 329 to 359 | 1,573,712 | 0.084 | 212,164 |
| 6 | 359 to 394 | 1,574,114 | 0.086 | 184,490 |
| 7 | 394 to 434 | 1,574,510 | 0.089 | 181,787 |
| 8 | 434 to 495 | 1,574,072 | 0.091 | 202,870 |
| 9 | 495 to 751 | 1,574,148 | 0.103 | 257,489 |

## Comparison with one threshold for all pairs

- One threshold: q > 0.096, 1,807,619 links.
- Share of the links that start south of 20 S: 45% with the thresholds per group, 51% with one threshold (39% of the tested nodes lie there).
