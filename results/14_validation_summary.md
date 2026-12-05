# Validation

## Verification of the code on simulated swell

80 storms in 4 years send swell along a row of 5 nodes at 0, 1,000, 2,500, 4,000, 6,000 km. The event rule and the link scan of the project run on the simulated field. The travel time between two nodes is known: distance divided by speed. The arrival is rounded to the time step, so an error of up to 6 h is expected.

| Speed of the simulation (km/day) | Events found | Events expected | Largest error of a travel time | Speed fitted to the travel times (km/day) | Smallest q along the swell | Largest q against it |
|---|---|---|---|---|---|---|
| 800 | 400 | 400 | 3.0 h | 800 | 1.00 | 0.20 |
| 1,100 | 400 | 400 | 3.3 h | 1,092 | 1.00 | 0.20 |
| 1,400 | 396 | 400 | 3.4 h | 1,426 | 0.99 | 0.20 |

- The code finds 1,196 of the 1,200 simulated events, every travel time within 3.4 h and the direction of the swell.
- The 4 missed events are the rule at work: an event has to exceed the 95th percentile of its calendar month, and in a month in which swell fills more than 5% of the time steps, the smallest storm stays below it.
- The automated tests repeat the simulation (`tests/test_validation.py`).

## Input validation: ERA5 against the buoys

Total wave height and peak period of ERA5 at the node of each buoy against the buoy, at the six-hourly steps of 2005 to 2024 at which the buoy has a value. The buoy value is the mean of the six hours around the step. The node is a cell of 2 degrees, and its centre lies up to 112 km from the buoy. Scatter index: error divided by the mean of the buoy.

| Station | Node at (km) | Steps | Mean of the buoy (m) | Bias (m) | Error (m) | Scatter index | Correlation | Period: bias (s) | Period: error (s) | Period: correlation |
|---|---|---|---|---|---|---|---|---|---|---|
| 46035 | 112 | 21,216 | 2.62 | -0.10 | 0.39 | 0.15 | 0.974 | -0.23 | 1.35 | 0.82 |
| 46066 | 109 | 20,656 | 2.81 | +0.02 | 0.36 | 0.13 | 0.968 | +0.16 | 1.71 | 0.76 |
| 46001 | 33 | 25,872 | 2.63 | -0.03 | 0.30 | 0.11 | 0.977 | +0.39 | 1.97 | 0.70 |
| 46005 | 73 | 19,413 | 2.67 | -0.01 | 0.32 | 0.12 | 0.973 | +0.08 | 1.86 | 0.77 |
| 46002 | 76 | 20,449 | 2.60 | -0.03 | 0.30 | 0.12 | 0.976 | +0.26 | 1.95 | 0.78 |
| 46006 | 95 | 17,976 | 2.76 | -0.10 | 0.38 | 0.14 | 0.971 | +0.05 | 1.89 | 0.76 |
| 46059 | 12 | 19,511 | 2.65 | -0.05 | 0.30 | 0.11 | 0.974 | +0.10 | 1.82 | 0.79 |
| 46042 | 95 | 27,258 | 2.19 | -0.15 | 0.35 | 0.16 | 0.957 | +0.17 | 1.87 | 0.78 |
| 46047 | 64 | 26,161 | 2.11 | +0.08 | 0.24 | 0.11 | 0.967 | -0.37 | 1.89 | 0.80 |
| 51101 | 39 | 20,565 | 2.30 | -0.00 | 0.22 | 0.10 | 0.968 | +0.15 | 1.62 | 0.82 |
| 51000 | 58 | 21,984 | 2.30 | +0.00 | 0.31 | 0.14 | 0.921 | +0.04 | 1.75 | 0.79 |
| 51004 | 59 | 24,248 | 2.30 | -0.01 | 0.18 | 0.08 | 0.952 | +0.30 | 1.85 | 0.78 |
| all | | 265,309 | 2.47 | -0.03 | 0.31 | 0.12 | 0.968 | +0.09 | 1.81 | 0.80 |

- Wave height: correlation 0.921 to 0.977 per station, bias -0.15 to +0.08 m.
- At the highest 5% of the buoy values (above 4.8 m) the bias is -0.43 m, or -7% of their mean. The events use a percentile of ERA5 at every node and not a height in metres, so a bias of this kind moves the threshold with the data and changes few events.
- The peak period agrees less well than the height. It is the period of the highest peak of the spectrum and jumps between wind sea and swell when the two are of similar size, at the buoy and in ERA5 not always at the same time.

## Events against the buoys

For every event of the network at the node of a buoy: the rank of the wave height that the buoy measured at the time step of the event, among all buoy values of the same calendar month. If the events were unrelated to the buoy, the median rank would be 50 and 10% of the events would lie at rank 90 or above.

| Station | Events at the node | With a buoy value | Median rank | Share at rank 90 or above | Median dominant period of the buoy (s) |
|---|---|---|---|---|---|
| 46035 | 340 | 244 | 93 | 72% | 12.5 |
| 46066 | 438 | 287 | 95 | 77% | 13.1 |
| 46001 | 402 | 352 | 96 | 78% | 12.7 |
| 46005 | 385 | 253 | 96 | 83% | 14.0 |
| 46002 | 369 | 245 | 97 | 89% | 13.9 |
| 46006 | 369 | 231 | 96 | 85% | 14.3 |
| 46059 | 354 | 249 | 97 | 86% | 14.3 |
| 46042 | 303 | 274 | 97 | 90% | 14.3 |
| 46047 | 327 | 301 | 95 | 72% | 14.5 |
| 51101 | 279 | 202 | 97 | 83% | 14.9 |
| 51000 | 256 | 203 | 96 | 81% | 14.8 |
| 51004 | 279 | 247 | 94 | 66% | 14.2 |

- Over all stations, 80% of the 3,088 events with a buoy value lie at rank 90 or above at the buoy, and the median rank per station is 93 to 97.
- The buoy measures the total wave height and the event rule uses the swell height, so an event does not have to be among the very highest values at the buoy.

## Output validation: edges against the delay between the buoys

28 edges of the network join the nodes of two buoys. For each, the wave height of the target buoy is correlated with the wave height of the source buoy at every delay from -14 to 14 days, after the mean of the calendar month is removed. The delay with the largest correlation is the travel time that the buoys give. A positive delay means that the target follows the source, as the edge says. No ERA5 data enter this delay.

| Source | Target | Distance (km) | q | Strict network | Travel time of the edge (h) | Delay between the buoys (h) | Correlation at that delay |
|---|---|---|---|---|---|---|---|
| 46001 | 46002 | 2,024 | 0.13 | yes | 36 | 42 | 0.20 |
| 46001 | 46059 | 2,407 | 0.12 | no | 36 | 48 | 0.14 |
| 46001 | 46042 | 2,961 | 0.10 | yes | 60 | 66 | 0.16 |
| 46001 | 46047 | 3,436 | 0.11 | yes | 72 | 78 | 0.12 |
| 46001 | 51000 | 3,592 | 0.10 | yes | 72 | 18 | 0.11 |
| 46002 | 46042 | 960 | 0.43 | yes | 18 | 24 | 0.63 |
| 46002 | 46047 | 1,421 | 0.36 | yes | 30 | 36 | 0.57 |
| 46005 | 46042 | 1,391 | 0.30 | yes | 24 | 30 | 0.57 |
| 46005 | 46047 | 1,866 | 0.26 | yes | 36 | 42 | 0.51 |
| 46006 | 46002 | 707 | 0.55 | yes | 12 | 12 | 0.77 |
| 46006 | 46059 | 726 | 0.52 | yes | 12 | 18 | 0.68 |
| 46006 | 46005 | 826 | 0.39 | no | 6 | 6 | 0.67 |
| 46006 | 46042 | 1,468 | 0.38 | yes | 30 | 36 | 0.54 |
| 46006 | 46047 | 1,842 | 0.33 | yes | 42 | 48 | 0.52 |
| 46042 | 46047 | 481 | 0.63 | yes | 12 | 12 | 0.77 |
| 46059 | 46042 | 744 | 0.51 | yes | 18 | 18 | 0.68 |
| 46059 | 46047 | 1,128 | 0.41 | yes | 24 | 30 | 0.56 |
| 46066 | 46001 | 593 | 0.46 | yes | 12 | 12 | 0.68 |
| 46066 | 46005 | 1,729 | 0.18 | yes | 36 | 42 | 0.23 |
| 46066 | 46006 | 1,811 | 0.16 | yes | 30 | 42 | 0.20 |
| 46066 | 46002 | 2,118 | 0.15 | yes | 42 | 48 | 0.22 |
| 46066 | 46059 | 2,426 | 0.14 | yes | 48 | 60 | 0.17 |
| 46066 | 46042 | 3,078 | 0.11 | yes | 60 | 72 | 0.18 |
| 46066 | 46047 | 3,529 | 0.12 | yes | 78 | 84 | 0.15 |
| 46066 | 51004 | 3,785 | 0.12 | no | 54 | 18 | 0.11 |
| 51000 | 51004 | 699 | 0.52 | yes | 18 | 18 | 0.60 |
| 51000 | 46047 | 3,439 | 0.10 | no | 48 | 48 | 0.24 |
| 51101 | 46047 | 4,192 | 0.09 | no | 54 | 66 | 0.14 |

- Direction: the target buoy follows the source buoy for 28 of the 28 edges.
- Travel time: the delay between the buoys differs from the travel time of the edge by a median of 6 h, and by 12 h or less for 26 edges. The buoy delay is shorter for 2 edges, equal for 7 and longer for 19. Correlation of the two over the edges: 0.78.
- The buoys give the longer delay for most edges, by a median of 6 h over all edges. This agrees with step 11, in which the travel times of the edges are somewhat shorter than the travel time of the swell that carries most of the energy.
- The 38 pairs of buoys without an edge have a largest correlation of 0.14 in the median, against 0.37 for the pairs with an edge.
- The buoy delay comes from the total wave height. A storm that moves from one buoy to the next raises the wave height at both, so this delay has the same weakness as the edges and does not separate swell from a moving storm.
- All buoys lie in the North Pacific between 17 N and 57 N. The edges of the Southern Ocean and of the tropics are not validated.
