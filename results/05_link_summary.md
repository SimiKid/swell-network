# Links

Events of step 4, 30680 time steps. Delays from 6 h to 14 days, counted with a tolerance of 1 time step on either side.

## Method

- Tested nodes: 3968 of 4136, those with at least 42 events. The other 168 nodes have no links.
- Ordered pairs tested: 15,741,056.
- Chance values: the same scan with the events of the target node shifted by 1 to 20 whole years (20 scans, 314,821,120 values). No random numbers are used.
- Threshold: 99.9th percentile of the chance values, separately in 90 groups: 9 combinations of the latitude bands of source and target (north of 20 N, tropics, south of 20 S), each split into 10 groups of equal size by sqrt(n_i n_j).

## Counts

- Significant links: 2,194,087 of 15,741,056 ordered pairs (13.94%).
- Expected by chance at the 99.9th percentile: about 15,741 (0.1% of the pairs, in every band combination; see the calibration below).
- Links in both directions (i -> j and j -> i): 193,231 pairs.
- Outgoing links per tested node: median 521, max 1332, without any 0.
- Incoming links per tested node: median 388, max 1834, without any 0.
- Link measure q of the significant links: median 0.137.

## Delays

- Delay of the significant links: median 1.75 days, middle half 0.75 to 3.25 days.
- At the shortest delay (6 h): 11.1%. At the longest (14 days): 0.0%. Longest travel time: 14.00 days.
- Travel time differs from the centre of the best window: 57% of the links (by one time step).
- Distance of the significant links: median 2,923 km, 90th percentile 5,555 km.

## Check against swell speeds (not a filter)

- Share of significant links whose distance and delay fit 500 to 1700 km per day: 72%. Non-significant pairs: 55%.
- Implied speed of links with a delay of 1 day or more: median 1,280 km per day, middle half 1,159 to 1,557. Swell of 12 to 20 s travels 810 to 1,350 km per day.

## Thresholds and links per band combination

Each combination has ten thresholds, one per group of sqrt(n_i n_j); the table gives their range.

| Source -> target | Pairs | Thresholds | Links | Share significant |
|---|---|---|---|---|
| north -> north | 907,256 | 0.076 to 0.100 | 243,297 | 26.82% |
| north -> tropics | 1,395,192 | 0.077 to 0.084 | 309,070 | 22.15% |
| north -> south | 1,478,103 | 0.071 to 0.095 | 2,133 | 0.14% |
| tropics -> north | 1,395,192 | 0.076 to 0.084 | 34,965 | 2.51% |
| tropics -> tropics | 2,141,832 | 0.074 to 0.078 | 548,844 | 25.62% |
| tropics -> south | 2,270,664 | 0.068 to 0.088 | 19,780 | 0.87% |
| south -> north | 1,478,103 | 0.071 to 0.094 | 6,236 | 0.42% |
| south -> tropics | 2,270,664 | 0.067 to 0.088 | 507,562 | 22.35% |
| south -> south | 2,404,050 | 0.079 to 0.108 | 522,200 | 21.72% |

## Calibration: chance values above the threshold

Share of the chance values of the shifts 7, 13 years that pass the thresholds, per band combination. The nominal rate is 0.1%. The second column uses the thresholds by event number only, without the bands, as in the first version of this step.

| Source -> target | With bands (used) | Event number only |
|---|---|---|
| north -> north | 0.094% | 0.663% |
| north -> tropics | 0.119% | 0.193% |
| north -> south | 0.097% | 0.016% |
| tropics -> north | 0.112% | 0.173% |
| tropics -> tropics | 0.104% | 0.071% |
| tropics -> south | 0.118% | 0.020% |
| south -> north | 0.093% | 0.011% |
| south -> tropics | 0.093% | 0.014% |
| south -> south | 0.098% | 0.076% |

## Comparison with simpler thresholds

- Thresholds by event number only (10 groups): 2,151,195 links.
- One threshold for all pairs: q > 0.096, 1,810,080 links.
- Share of the links that start south of 20 S: 47% with the thresholds used, 45% by event number only, 51% with one threshold (39% of the tested nodes lie there).
- Links between the hemispheres (north <-> south): 8,369 with the thresholds used, 3,089 by event number only.
