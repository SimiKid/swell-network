# Extension: local events and the wind-sea check of the edges

Status: a proposal, not part of the swell network. It changes nothing in the events, links or network of steps 4 to 6. The group and the teaching assistants have to agree before the report uses it.

## Rule

- Wind sea: sqrt(`swh`^2 - `shts`^2), the height of the part of the sea that is not swell.
- Storm at a node: wind sea above the 95th percentile of the node for the calendar month.
- Local event: a storm at the node at the peak of the event or in the 48 h before it.
- Wind-sea check of an edge: it fails when more than 50% of the target events that it counted are local. The counted events are those of step 6 (the window of the edge, never delay 0).
- Years with `swh`: 2005 to 2024. Events of other years have no value: 55,222 of 1,422,891 events (3.9%).

## The definition of the wind sea on the data

The definition needs the swell height to be at most the total height. The swell is higher than the total at 2.7% of the values, by at most 0.0006 m, which is the rounding of the stored values. The wind sea is set to 0 there. The files hold no wind-sea height of ERA5 itself, so the sum of the two energies is not checked here. It follows from the wave model, which computes each height from its own part of the spectrum (see Sources), and holds for the spectrum of the model. Heights that were interpolated or averaged onto the grid of 2 degrees no longer add up exactly.

## Why the time before the peak

Share of the wave energy that is wind sea (1 - `shts`^2 / `swh`^2):

| | Median | 95th percentile | Wind sea holds more than half |
|---|---|---|---|
| All time steps | 0.11 | 0.76 | 12.7% |
| At the peak of the events | 0.09 | 0.38 | 1.6% |

At the peak of an event the sea is swell, whatever raised it: the event rule picks the highest swell, and the sea of a storm counts as swell once the wind has dropped. The wind sea at the peak therefore separates nothing. The time before the peak does:

| Time searched before the peak | Events with a storm in it | The same for all time steps | Ratio |
|---|---|---|---|
| 0 h | 5.5% | 5.0% | 1.1 |
| 12 h | 39.1% | 9.2% | 4.3 |
| 24 h | 44.2% | 12.7% | 3.5 |
| **48 h** | **49.0%** | 18.9% | 2.6 |
| 72 h | 53.0% | 24.5% | 2.2 |

The middle column is the share that events at random times would have. With 48 h, 49.0% of the events are local, 2.6 times the share of random times.

## Local events by region

| Band | Events with a value | Local | Tested nodes | Local share per node (median, lowest, highest) |
|---|---|---|---|---|
| north of 20 N | 300,581 | 53.5% | 953 | 56.8%, 14.5%, 97.5% |
| tropics | 317,539 | 29.5% | 1,464 | 29.1%, 12.5%, 73.3% |
| south of 20 S | 749,549 | 55.5% | 1,551 | 58.1%, 17.2%, 79.5% |

Coasts of step 11:

| Coast | Node | Events with a value | Local |
|---|---|---|---|
| Hawaii (north shore) | 948 | 234 | 16.7% |
| California | 528 | 306 | 29.1% |
| central Chile | 3068 | 412 | 31.3% |
| eastern Australia | 3001 | 249 | 66.3% |

Random times would give 18.9%. eastern Australia has the largest share (66.3%): most of its events follow a storm at the coast itself. Below the share of random times: Hawaii (north shore).

## Edges

The storm share of an edge is the share of local events among the target events that it counted. Links without a value: 0; they pass.

| Links | Number | Storm share (median) | Storm share (90th percentile) | Fail the check | Share |
|---|---|---|---|---|---|
| All significant links | 2,194,087 | 0.28 | 0.53 | 264,402 | 12.1% |
| Fail the speed filter | 521,975 | 0.29 | 0.56 | 75,193 | 14.4% |
| Pass speed and land, fail the direction filter | 365,039 | 0.29 | 0.58 | 48,866 | 13.4% |
| **Network** | 1,277,739 | 0.27 | 0.51 | **133,195** | **10.4%** |
| Strict network (pass the period check) | 892,345 | 0.25 | 0.42 | 41,382 | 4.6% |
| Network, fail the period check | 385,394 | 0.36 | 0.58 | 91,813 | 23.8% |

By travel time, edges of the network:

| Links | Number | Storm share (median) | Storm share (90th percentile) | Fail the check | Share |
|---|---|---|---|---|---|
| 6 to 12 h | 91,902 | 0.45 | 0.65 | 38,676 | 42.1% |
| 18 to 24 h | 133,754 | 0.33 | 0.58 | 31,847 | 23.8% |
| 30 to 48 h | 338,475 | 0.28 | 0.52 | 42,101 | 12.4% |
| 54 to 96 h | 501,565 | 0.25 | 0.41 | 17,911 | 3.6% |
| 102 to 336 h | 212,043 | 0.28 | 0.39 | 2,660 | 1.3% |

By the speed of the edge divided by the group speed of its peak period (`speed_ratio` of step 6; 1 is the speed of the swell), edges of the network:

| Links | Number | Storm share (median) | Storm share (90th percentile) | Fail the check | Share |
|---|---|---|---|---|---|
| 0 to 0.9 | 9,863 | 0.29 | 0.64 | 2,513 | 25.5% |
| 0.9 to 1.1 | 334,289 | 0.24 | 0.35 | 3,270 | 1.0% |
| 1.1 to 1.2 | 275,121 | 0.25 | 0.38 | 4,226 | 1.5% |
| 1.2 to 1.4 | 292,193 | 0.28 | 0.46 | 16,977 | 5.8% |
| 1.4 and above | 366,196 | 0.39 | 0.60 | 106,159 | 29.0% |

The check rests on the wind sea and the period check on the speed, so neither uses the data of the other. Among the edges at the speed of their swell (ratio 0.9 to 1.1) 1.0% fail the wind-sea check, among the edges that are 40% or more too fast 29.0%. Rank correlation of storm share and speed ratio over the edges of the network: 0.37.

| Edges of the network | Pass the wind-sea check | Fail the wind-sea check |
|---|---|---|
| Pass the period check | 850,963 | 41,382 |
| Fail the period check | 293,581 | 91,813 |

68.9% of the edges that fail the wind-sea check also fail the period check; of all edges of the network 30.2% fail the period check.

## Sensitivity

Edges of the network that fail, for other values of the two constants. The chosen values are bold.

| Time searched before the peak | Limit 30% | Limit 40% | Limit 50% | Limit 60% | Limit 70% |
|---|---|---|---|---|---|
| 0 h | 4,585 (0.4%) | 2,020 (0.2%) | 793 (0.1%) | 323 (0.0%) | 102 (0.0%) |
| 12 h | 227,454 (17.8%) | 127,881 (10.0%) | 45,126 (3.5%) | 8,297 (0.6%) | 2,069 (0.2%) |
| 24 h | 313,164 (24.5%) | 186,255 (14.6%) | 85,785 (6.7%) | 21,631 (1.7%) | 4,364 (0.3%) |
| 48 h | 522,386 (40.9%) | 266,467 (20.9%) | **133,195 (10.4%)** | 43,168 (3.4%) | 8,321 (0.7%) |
| 72 h | 743,697 (58.2%) | 379,810 (29.7%) | 203,395 (15.9%) | 83,523 (6.5%) | 15,936 (1.2%) |

## The network without the failing edges

| | Network | Network, wind-sea check | Strict network | Strict network, wind-sea check |
|---|---|---|---|---|
| Edges | 1,277,739 | 1,144,544 | 892,345 | 850,963 |
| Speed ratio (median) | 1.21 | 1.18 | 1.13 | 1.13 |
| Out-strength south of 20 S | 58.0% | 55.4% | 56.9% | 55.9% |
| Strongest 5% of the sources south of 20 S | 100.0% | 100.0% | 100.0% | 100.0% |
| In-strength in the tropics | 55.7% | 63.5% | 63.0% | 67.2% |
| Edges from the mid-latitudes into the tropics | 45.7% | 50.7% | 53.1% | 55.4% |
| Edges with a travel time of 12 h or less | 7.2% | 4.7% | 6.5% | 4.4% |

Sources of the coasts of step 11 (direct edges):

| Coast | Network | Network, wind-sea check | Strict network | Strict network, wind-sea check |
|---|---|---|---|---|
| Hawaii (north shore) | 247 | 247 | 201 | 201 |
| California | 275 | 275 | 200 | 200 |
| central Chile | 405 | 404 | 343 | 342 |
| eastern Australia | 23 | 10 | 12 | 5 |

## Sources

Checked by a separate review against the documents themselves.

- Wind sea and swell in the wave model of ECMWF: IFS Documentation Cy41r2, Part VII: ECMWF Wave Model (2016), Section 6.1. Wind sea is the part of the spectrum that is subject to wind forcing, swell is the rest, and each height comes from its own part. The formula for the heights is not written there. Not checked: that ERA5 uses this cycle.
- The formula for the heights, and old wind sea in the swell of a wave model: Björkqvist, Pärt, Alari, Rikka, Lindgren and Tuomi (2021), Swell hindcast statistics for the Baltic Sea, Ocean Science 17, 1815-1829, doi:10.5194/os-17-1815-2021. Their Eq. 6 is the formula. They find that waves raised at a place count as swell once the wind drops or turns. Their model is WAM for the Baltic Sea, not ERA5.
- Share of the wave energy in the swell: Semedo, Sušelj, Rutgersson and Sterl (2011), Journal of Climate 24, 1461-1479, doi:10.1175/2010JCLI3718.1.
- The rule for a local event and the check of the edges are our own steps. No published source uses them.

## Limits

- A storm at the node before the peak does not prove that the swell is local. Swell from far away can arrive while a storm passes, and the event is then called local although part of it arrived. The check can therefore fail an edge of travelling swell.
- The opposite error exists as well: a storm that passes beside a node raises swell there without a wind sea above the limit at the node itself. Such an event is not local here, although its storm was near.
- ERA5 calls the part of the sea swell that the local wind no longer drives. The sea of a storm changes from wind sea to swell at the node when the wind drops or turns, without travelling.
- The two constants (48 h and 50%) are choices; the sensitivity table shows what they change.
- No `swh` in the file of 2025, so the events of that year are not classified.
- The edges stay in the network. The result is a flag, like the period check.
