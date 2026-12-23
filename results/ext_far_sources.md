# Extension: far sources from arrival events on the wave period

Status: a proposal, not part of the swell network. It changes nothing in the events, links or network of steps 4 to 6. The group and the teaching assistants have to agree before the report uses it.

## Rule

- Arrival event at a target: peak wave period `pp1d` above the 95th percentile of the node for the calendar month. Exceedances with at most 24 h below the threshold between them form one episode, with one arrival at its longest period.
- Sources: the swell events of step 4 at the 3,968 tested nodes.
- Link measure and delays as in step 5 (6 h to 14 days). Chance values from the arrivals shifted by 1 to 20 whole years. Threshold: 99.9th percentile, per target in 15 groups of sources (3 latitude bands x 5 groups by event number).
- Filters of step 6: speed and land. No direction filter: the mean swell direction of ERA5 mixes all swell at a node, and a far swell of low height does not turn it. The direction is checked with the single swells of ERA5 in `ext_far_direction.md`.
- Years with a peak period: 2005 to 2024. A year without it has no arrivals.

## Arrival events

| Target | Node | Position | Arrivals | In May to September | Period at the arrivals (median) | Threshold (lowest and highest month) |
|---|---|---|---|---|---|---|
| Hawaii, north side | 948 | 22 N, 202 E | 461 | 31% | 16.6 s | 9.7 to 17.0 s |
| Hawaii, south side | 1083 | 18 N, 202 E | 453 | 33% | 17.3 s | 14.7 to 16.7 s |
| California | 528 | 36 N, 236 E | 477 | 36% | 17.6 s | 14.8 to 17.4 s |
| central Chile | 3068 | 34 S, 286 E | 528 | 44% | 17.2 s | 15.1 to 16.5 s |
| eastern Australia | 3001 | 34 S, 152 E | 419 | 45% | 14.9 s | 11.7 to 14.5 s |

## Sources per target

Far means 5,000 km or more. The other hemisphere is the other side of the equator.

| Target | Significant | After speed | After land | Far | Other hemisphere | Farthest | Longest travel time |
|---|---|---|---|---|---|---|---|
| Hawaii, north side | 692 | 400 | 399 | 49 | 1 | 9,283 km | 13.00 days |
| Hawaii, south side | 1,344 | 864 | 855 | 432 | 508 | 9,260 km | 10.25 days |
| California | 1,544 | 993 | 987 | 647 | 532 | 12,077 km | 11.00 days |
| central Chile | 880 | 607 | 604 | 266 | 25 | 9,723 km | 10.75 days |
| eastern Australia | 277 | 187 | 108 | 2 | 2 | 11,645 km | 10.50 days |

The same nodes in the swell network of step 6 (events on the swell height at the target, all three filters):

| Target | Sources | Far | Other hemisphere | Farthest | Longest travel time |
|---|---|---|---|---|---|
| Hawaii, north side | 247 | 2 | 0 | 5,440 km | 4.00 days |
| Hawaii, south side | 273 | 0 | 0 | 4,700 km | 6.25 days |
| California | 275 | 1 | 0 | 7,525 km | 8.75 days |
| central Chile | 405 | 22 | 0 | 5,828 km | 4.50 days |
| eastern Australia | 23 | 0 | 0 | 1,428 km | 1.00 days |

## Chance

Held-out test as in step 5: every shift is tested against the thresholds found from the other 19. The table counts the sources that a shift gives by chance, before the filters.

| Target | Pairs tested | Chance sources per shift (mean) | Lowest shift | Highest shift | Significant sources |
|---|---|---|---|---|---|
| Hawaii, north side | 3,967 | 4.7 | 0 | 19 | 692 |
| Hawaii, south side | 3,967 | 4.8 | 0 | 17 | 1,344 |
| California | 3,967 | 4.5 | 0 | 12 | 1,544 |
| central Chile | 3,967 | 4.5 | 0 | 16 | 880 |
| eastern Australia | 3,967 | 4.7 | 0 | 22 | 277 |

## Speed of the far sources

Sources at 5,000 km or more that pass both filters. The group speed is that of the median peak period at the arrivals of the target. The last column is the correlation between travel time and distance over these sources: for travelling swell the travel time grows with the distance.

| Target | Far sources | Travel time (median) | Speed (median) | Group speed at the arrivals | Ratio | Correlation |
|---|---|---|---|---|---|---|
| Hawaii, north side | 49 | 3.75 days | 1,430 km/day | 1,122 km/day | 1.27 | 0.93 |
| Hawaii, south side | 432 | 4.75 days | 1,348 km/day | 1,165 km/day | 1.16 | 0.88 |
| California | 647 | 5.00 days | 1,362 km/day | 1,188 km/day | 1.15 | 0.95 |
| central Chile | 266 | 4.50 days | 1,434 km/day | 1,162 km/day | 1.23 | 0.82 |
| eastern Australia | 2 | | | 1,005 km/day | | |

## Limits

- No direction filter. A source here is a node whose swell events are followed by long-period arrivals at the coast more often than chance allows, at a delay and along a path that swell can take. It is a candidate, not an edge of the network.
- The delay runs from the largest swell height at the source to the longest period at the target. The longest waves of a storm travel fastest and arrive first, so this delay is shorter than the travel time of the swell that carries most of the energy. A ratio above 1 in the speed table is expected for this reason alone.
- `pp1d` is the peak period of the total sea state. At its 95th percentile it is long-period swell, but the rule does not separate swell trains that arrive at the same time.
- A storm that sends swell to the coast also raises events at the nodes around it and along the path, so the sources of one arrival are many neighbouring nodes. They are upstream cells, as in the network.
