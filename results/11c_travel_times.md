# Travel times: the gap to the swell, and a range per coast

Step 11c. The swell time of an edge is its distance divided by the group speed of the peak period of its target events. The travel time of the network is the most common delay. The method is described in `src/traveltimes.py`.

## The gap against the distance

Speed of the edge divided by the group speed of its swell, median (1 is the speed of the swell). The period check removes edges because they are fast, so its columns are lower by construction. The wind-sea check does not use the speed.

| Distance (km) | Edges | Network | Wind-sea check | Period check (strict) | Both checks |
|---|---|---|---|---|---|
| 0 to 1,000 | 100,781 | 1.46 | 1.30 | 1.31 | 1.23 |
| 1,000 to 2,000 | 223,667 | 1.36 | 1.27 | 1.18 | 1.17 |
| 2,000 to 3,000 | 291,746 | 1.28 | 1.24 | 1.14 | 1.14 |
| 3,000 to 4,000 | 251,622 | 1.22 | 1.20 | 1.13 | 1.13 |
| 4,000 to 5,000 | 187,145 | 1.16 | 1.16 | 1.12 | 1.12 |
| 5,000 to 6,000 | 116,491 | 1.14 | 1.14 | 1.11 | 1.11 |
| 6,000 km or more | 106,287 | 1.11 | 1.11 | 1.10 | 1.10 |
| all | 1,277,739 | 1.21 | 1.18 | 1.13 | 1.13 |

The same in hours: swell time minus most common delay, median.

| Distance (km) | Network | Wind-sea check | Period check (strict) | Both checks |
|---|---|---|---|---|
| 0 to 1,000 | 5 | 4 | 4 | 3 |
| 1,000 to 2,000 | 9 | 7 | 5 | 5 |
| 2,000 to 3,000 | 13 | 11 | 7 | 7 |
| 3,000 to 4,000 | 14 | 13 | 9 | 9 |
| 4,000 to 5,000 | 14 | 14 | 11 | 11 |
| 5,000 to 6,000 | 15 | 15 | 12 | 12 |
| 6,000 km or more | 15 | 15 | 15 | 15 |

## The most common against the mean delay

63,726 edges into 200 nodes, evenly spaced in the list of tested nodes. The mean delay is taken over the matches beyond chance, in two windows: within 48 h on both sides of the most common delay, and at all delays that swell of 10 to 25 s can have on the distance. The second window is long on far edges and pulls the mean towards its middle, so the first is the careful value.

| Distance (km) | Edges | Most common delay / swell time | Mean within 48 h / swell time | Mean at all swell delays / swell time |
|---|---|---|---|---|
| 0 to 1,000 | 5,102 | 0.69 | 0.67 | 0.79 |
| 1,000 to 2,000 | 11,371 | 0.73 | 0.74 | 0.79 |
| 2,000 to 3,000 | 14,535 | 0.78 | 0.85 | 0.84 |
| 3,000 to 4,000 | 12,623 | 0.82 | 0.91 | 0.89 |
| 4,000 to 5,000 | 9,359 | 0.86 | 0.93 | 0.94 |
| 5,000 to 6,000 | 5,793 | 0.88 | 0.95 | 0.97 |
| 6,000 km or more | 4,943 | 0.90 | 0.96 | 1.00 |
| all of 1,000 km or more | 58,624 | 0.83 | 0.89 | 0.89 |

## The coasts

The travel times of the sources: median, and the range that holds the middle 80% of the sources.

| Coast | Sources | Median (days) | Middle 80% (days) |
|---|---|---|---|
| Hawaii (north shore) | 247 | 2.00 | 0.75 to 3.00 |
| California | 275 | 1.75 | 0.75 to 2.75 |
| central Chile | 405 | 2.25 | 1.00 to 3.75 |
| eastern Australia | 23 | 0.50 | 0.25 to 0.75 |

Sources at 1,000 km or more: the delays as a share of the swell time (median), and the range that holds the middle 80% of the single arrivals beyond chance.

| Coast | Sources | Most common / swell time | Mean within 48 h / swell time | Mean at all swell delays / swell time | Middle 80% of the arrivals |
|---|---|---|---|---|---|
| Hawaii (north shore), network | 228 | 0.83 | 0.92 | 0.90 | 0.63 to 1.15 |
| Hawaii (north shore), strict network | 182 | 0.85 | 0.95 | 0.91 | 0.66 to 1.15 |
| California, network | 253 | 0.80 | 0.91 | 0.89 | 0.58 to 1.24 |
| California, strict network | 179 | 0.84 | 0.93 | 0.91 | 0.62 to 1.23 |
| central Chile, network | 385 | 0.83 | 0.92 | 0.91 | 0.68 to 1.14 |
| central Chile, strict network | 323 | 0.84 | 0.92 | 0.92 | 0.71 to 1.15 |

The same for a source at 3,000 km, in days (network):

| Coast | Most common delay | Mean within 48 h | Mean at all swell delays | Swell time | Middle 80% of the arrivals |
|---|---|---|---|---|---|
| Hawaii (north shore) | 2.3 | 2.6 | 2.5 | 2.8 | 1.8 to 3.2 |
| California | 2.3 | 2.6 | 2.5 | 2.8 | 1.6 to 3.5 |
| central Chile | 2.3 | 2.6 | 2.5 | 2.8 | 1.9 to 3.2 |

- eastern Australia: only 7 sources at 1,000 km or more, too few for a ratio.

## Limits

- The mean delay depends on the delays that are allowed. Storms that follow each other give matches that are neither chance nor swell of one storm, and in a wide window they pull the mean to its middle. The two windows show how much this matters.
- The peak period is measured at the target only. An error of the period of 10% changes the swell time by 10%.
- The delays have steps of 6 hours.
