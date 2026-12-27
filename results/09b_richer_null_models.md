# Random networks that keep one more property at a time

20 random networks per model and network, drawn from the seed 20261205. Every node keeps its out-degree and draws new targets. The chance of a target is the share of linked pairs of the same class in the real network. The models differ in the classes, and each keeps what the one before keeps:

- distance: classes of 250 km (the distance model of step 9),
- + direction: every distance class split into the eight compass sectors in which the target lies,
- + latitude band: these classes for sources north of 20 N, in the tropics and south of 20 S.

The table gives the mean of the random networks and their range in brackets. The first row is 100% for the real network by definition, so it measures how close a model comes and cannot show that it is better. The buoys took no part in building any network. Only they can show that. A first trial had shown the outcome before this step was written, so it is not a prediction made in advance.

## Network

| Test | Real | distance | + direction | + latitude band |
|---|---|---|---|---|
| Edges of the real network found | 100.0% | 29.9% (29.9% to 30.0%) | 47.0% (47.0% to 47.1%) | 54.8% (54.8% to 54.9%) |
| Edges towards the equator | 88.0% | 63.6% (63.5% to 63.6%) | 66.6% (66.6% to 66.7%) | 80.5% (80.5% to 80.6%) |
| Edges towards the east | 83.6% | 49.7% (49.6% to 49.8%) | 76.7% (76.7% to 76.8%) | 77.5% (77.4% to 77.5%) |
| Reciprocity | 0.024 | 0.237 (0.236 to 0.239) | 0.167 (0.166 to 0.168) | 0.088 (0.087 to 0.088) |
| Clustering coefficient | 0.294 | 0.224 (0.224 to 0.225) | 0.230 (0.229 to 0.230) | 0.216 (0.215 to 0.216) |
| Rank correlation of out- and in-degree | -0.16 | 0.66 (0.66 to 0.67) | 0.17 (0.16 to 0.17) | -0.05 (-0.05 to -0.05) |
| Edges between the nodes of two buoys | 28 | 26 (21 to 34) | 45 (38 to 55) | 30 (23 to 36) |
| of these, in the direction of the buoys | 100% | 51% (29% to 71%) | 66% (60% to 72%) | 81% (62% to 90%) |
| Hawaii (north shore): sources found | 100% | 43% (38% to 48%) | 62% (57% to 67%) | 73% (68% to 77%) |
| California: sources found | 100% | 35% (30% to 42%) | 72% (68% to 77%) | 70% (65% to 73%) |
| central Chile: sources found | 100% | 35% (31% to 39%) | 73% (68% to 76%) | 78% (73% to 82%) |
| eastern Australia: sources found | 100% | 19% (4% to 35%) | 12% (4% to 22%) | 12% (0% to 22%) |
| Hawaii (north shore): own sources in the main sector (NW) | 58% | 25% (20% to 30%) | 33% (29% to 35%) | 34% (31% to 37%) |
| California: own sources in the main sector (NW) | 52% | 28% (19% to 31%) | 29% (27% to 32%) | 33% (31% to 35%) |
| central Chile: own sources in the main sector (SW) | 69% | 55% (52% to 61%) | 56% (54% to 60%) | 58% (55% to 62%) |
| eastern Australia: own sources in the main sector (S) | 61% | 17% (13% to 21%) | 40% (34% to 47%) | 41% (35% to 48%) |

## Strict network

| Test | Real | distance | + direction | + latitude band |
|---|---|---|---|---|
| Edges of the real network found | 100.0% | 19.3% (19.3% to 19.4%) | 37.3% (37.2% to 37.4%) | 49.2% (49.1% to 49.2%) |
| Edges towards the equator | 94.0% | 62.5% (62.5% to 62.6%) | 66.1% (66.1% to 66.2%) | 85.1% (85.0% to 85.1%) |
| Edges towards the east | 89.4% | 48.1% (48.0% to 48.2%) | 81.2% (81.2% to 81.3%) | 81.5% (81.4% to 81.5%) |
| Reciprocity | 0.021 | 0.158 (0.157 to 0.159) | 0.111 (0.110 to 0.111) | 0.064 (0.063 to 0.064) |
| Clustering coefficient | 0.254 | 0.152 (0.151 to 0.152) | 0.159 (0.159 to 0.159) | 0.160 (0.160 to 0.160) |
| Rank correlation of out- and in-degree | -0.14 | 0.65 (0.65 to 0.66) | 0.20 (0.20 to 0.20) | 0.06 (0.06 to 0.06) |
| Edges between the nodes of two buoys | 23 | 19 (12 to 24) | 32 (25 to 38) | 21 (13 to 26) |
| of these, in the direction of the buoys | 100% | 54% (38% to 70%) | 69% (59% to 83%) | 86% (79% to 96%) |
| Hawaii (north shore): sources found | 100% | 31% (24% to 36%) | 45% (38% to 51%) | 64% (56% to 69%) |
| California: sources found | 100% | 25% (19% to 29%) | 54% (48% to 60%) | 60% (52% to 66%) |
| central Chile: sources found | 100% | 22% (19% to 27%) | 52% (48% to 56%) | 60% (57% to 63%) |
| eastern Australia: sources found | 100% | 20% (0% to 42%) | 15% (0% to 25%) | 11% (0% to 25%) |
| Hawaii (north shore): own sources in the main sector (NW) | 69% | 22% (18% to 25%) | 31% (25% to 35%) | 35% (33% to 40%) |
| California: own sources in the main sector (NW) | 64% | 24% (18% to 28%) | 24% (20% to 27%) | 32% (28% to 36%) |
| central Chile: own sources in the main sector (SW) | 77% | 55% (50% to 60%) | 54% (49% to 60%) | 61% (57% to 64%) |
| eastern Australia: own sources in the main sector (S) | 67% | 11% (7% to 17%) | 49% (35% to 67%) | 49% (39% to 67%) |

## Reading

- Every property brings the random network closer to the real one in the direction of its edges. It finds 30% of the real edges with the distance, 47% with the direction and 55% with the latitude band. Reciprocity falls from 0.237 to 0.167 to 0.088, against 0.024, and the correlation of out- and in-degree from 0.66 to 0.17 to -0.05, against -0.16.
- The clustering does not get closer: 0.224, 0.230, 0.216 in the models and 0.294 in the network. The part that the distance leaves open does not come from the average direction either.
- The richest model still misses 45% of the edges. It knows the average of a band and not the single cell, for example which coast lies in the lee of land. At eastern Australia it finds 12% of the sources, fewer than the distance alone (19%).
- The buoys give a direction for 64 of their 66 pairs. All 28 edges of the real network between two buoys point the way the buoys show. The random networks have 26 to 45 such edges in the mean, and 51%, 66% and 81% of them point the right way. No random network is better on the test from outside (best single draw 90%).
- The models know the real network: their chances are counted from its edges. They show how much of it a few averages describe, and not what could be known without wave data. Step 17 asks that.
