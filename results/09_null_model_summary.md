# The network against three null models

20 random networks per model and network, drawn from the seed 20261205. Each model keeps more of the real network than the one before:

- random network: the number of nodes and edges,
- configuration model: the out-degree and the in-degree of every node (edge swaps, 10 tried per edge),
- distance model: the out-degree of every node and the share of linked pairs in every distance class of 250 km. It knows no directions.

The z-score is the distance of the real value from the mean of the random networks, in their standard deviations. The random networks vary little, so a small difference gives a large z-score. Read the z-score as the answer to whether the difference is chance, and the ratio as its size.

## Network

| Number | Real | Model | Mean of the random networks | Range | Real over mean | z-score |
|---|---|---|---|---|---|---|
| Reciprocity | 0.0238 | random network | 0.0811 | 0.0804 to 0.0816 | 0.29 | -179 |
| Reciprocity | 0.0238 | configuration model | 0.0507 | 0.0501 to 0.0512 | 0.47 | -93 |
| Reciprocity | 0.0238 | distance model | 0.2375 | 0.2367 to 0.2387 | 0.10 | -467 |
| Clustering coefficient | 0.2939 | random network | 0.0812 | 0.0812 to 0.0812 | 3.62 | +19,291 |
| Clustering coefficient | 0.2939 | configuration model | 0.1302 | 0.1300 to 0.1304 | 2.26 | +2,072 |
| Clustering coefficient | 0.2939 | distance model | 0.2245 | 0.2242 to 0.2248 | 1.31 | +451 |
| Edges towards the equator | 0.880 | random network | 0.500 | 0.499 to 0.501 | 1.76 | +820 |
| Edges towards the equator | 0.880 | configuration model | 0.799 | 0.799 to 0.800 | 1.10 | +651 |
| Edges towards the equator | 0.880 | distance model | 0.636 | 0.635 to 0.636 | 1.38 | +501 |
| Edges towards the east | 0.836 | random network | 0.500 | 0.499 to 0.501 | 1.67 | +845 |
| Edges towards the east | 0.836 | configuration model | 0.640 | 0.640 to 0.641 | 1.31 | +679 |
| Edges towards the east | 0.836 | distance model | 0.497 | 0.496 to 0.498 | 1.68 | +726 |
| Median edge length (km) | 3,095 | random network | 6,811 | 6,804 to 6,818 | 0.45 | -1,205 |
| Median edge length (km) | 3,095 | configuration model | 6,332 | 6,326 to 6,341 | 0.49 | -823 |
| Median edge length (km) | 3,095 | distance model | 3,150 | 3,148 to 3,153 | 0.98 | -46 |
| Rank correlation of out- and in-degree | -0.159 | random network | -0.004 | -0.035 to 0.039 |  | -8 |
| Rank correlation of out- and in-degree | -0.159 | configuration model | -0.159 | -0.159 to -0.159 |  | +1 |
| Rank correlation of out- and in-degree | -0.159 | distance model | 0.663 | 0.661 to 0.667 |  | -433 |

## Strict network

| Number | Real | Model | Mean of the random networks | Range | Real over mean | z-score |
|---|---|---|---|---|---|---|
| Reciprocity | 0.0209 | random network | 0.0566 | 0.0558 to 0.0573 | 0.37 | -89 |
| Reciprocity | 0.0209 | configuration model | 0.0288 | 0.0283 to 0.0292 | 0.73 | -33 |
| Reciprocity | 0.0209 | distance model | 0.1579 | 0.1565 to 0.1586 | 0.13 | -225 |
| Clustering coefficient | 0.2543 | random network | 0.0567 | 0.0567 to 0.0567 | 4.49 | +12,565 |
| Clustering coefficient | 0.2543 | configuration model | 0.1071 | 0.1069 to 0.1072 | 2.37 | +1,426 |
| Clustering coefficient | 0.2543 | distance model | 0.1517 | 0.1514 to 0.1520 | 1.68 | +701 |
| Edges towards the equator | 0.940 | random network | 0.500 | 0.499 to 0.501 | 1.88 | +643 |
| Edges towards the equator | 0.940 | configuration model | 0.855 | 0.855 to 0.856 | 1.10 | +317 |
| Edges towards the equator | 0.940 | distance model | 0.625 | 0.625 to 0.626 | 1.50 | +862 |
| Edges towards the east | 0.894 | random network | 0.500 | 0.499 to 0.501 | 1.79 | +881 |
| Edges towards the east | 0.894 | configuration model | 0.662 | 0.661 to 0.662 | 1.35 | +788 |
| Edges towards the east | 0.894 | distance model | 0.481 | 0.481 to 0.482 | 1.86 | +1,380 |
| Median edge length (km) | 3,318 | random network | 6,812 | 6,804 to 6,820 | 0.49 | -785 |
| Median edge length (km) | 3,318 | configuration model | 6,191 | 6,183 to 6,202 | 0.54 | -654 |
| Median edge length (km) | 3,318 | distance model | 3,305 | 3,297 to 3,311 | 1.00 | +4 |
| Rank correlation of out- and in-degree | -0.142 | random network | 0.006 | -0.013 to 0.031 |  | -14 |
| Rank correlation of out- and in-degree | -0.142 | configuration model | -0.142 | -0.142 to -0.142 |  | -1 |
| Rank correlation of out- and in-degree | -0.142 | distance model | 0.652 | 0.649 to 0.656 |  | -316 |

## Reading

- Clustering: 0.294 in the network, 0.081 in the random network, 0.130 in the configuration model and 0.224 in the distance model. The distance model reaches 76% of the real value (60% in the strict network). Most of the clustering is geography, and a part of it is not.
- Reciprocity: 0.024 in the network and 0.238 in the distance model, where near nodes are often linked in both directions. Geography alone would give 10 times as many two-way pairs as the network has.
- Direction: 88% of the edges point towards the equator and 84% towards the east. The distance model gives 64% and 50%. The values of the models are not exactly 50%, because the shape of the ocean and the out-degrees that the models keep favour some directions.
- Edge length: the median is 3,095 km in the network, 3,150 km in the distance model, which keeps it by design, and 6,811 km in the random network.
- The configuration model carried out 41% of the swaps that it tried. The others would have given an edge from a node to itself, an edge that exists already, or an edge that another swap of the same round creates.
- The configuration model keeps the degrees, so it keeps the correlation of out- and in-degree by design. In the distance model the correlation is positive: without directions a node with many near nodes sends to many and receives from many. The negative value of the network is therefore a result of the directions and not of the map.
