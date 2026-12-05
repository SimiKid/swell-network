# Statistical properties of the network

Network of step 6: 4,136 nodes, of which 3,968 were tested for links. All shares and averages refer to the tested nodes. The strict network leaves out the edges that fail the period check.

A grid cell covers 49,455 km2 at the equator and 24,727 km2 at 60 degrees. The tested nodes cover 163.6 million km2. "By area" means that every node counts with the area of its cell.

## Size and density

|  | network | strict network |
|---|---|---|
| Edges | 1,277,739 | 892,345 |
| Density (share of the ordered pairs) | 8.12% | 5.67% |
| Nodes without outgoing edges | 34 | 52 |
| Nodes without incoming edges | 16 | 16 |
| Nodes without any edge | 0 | 0 |

## Degree and strength

The out-degree is the number of nodes that a node sends swell to, the in-degree the number that it receives swell from. The strength adds up the link measure q of these edges. The area share is the share of the tested ocean area that the neighbours of a node cover.

|  | network | strict network |
|---|---|---|
| Out-degree: mean | 322 | 225 |
| Out-degree: median, middle half | 246, 98 to 490 | 154, 63 to 345 |
| Out-degree: median by area | 219 | 145 |
| Out-degree: largest | 1,163 at 54 S 210 E | 822 at 48 S 208 E |
| In-degree: mean | 322 | 225 |
| In-degree: median, middle half | 224, 159 to 403 | 125, 43 to 305 |
| In-degree: median by area | 246 | 153 |
| In-degree: largest | 1,439 at 8 N 252 E | 1,244 at 8 N 252 E |
| Out-strength: mean | 62.9 | 46.7 |
| Out-strength: median, middle half | 50.5, 19.8 to 97.5 | 34.3, 14.1 to 72.7 |
| Out-strength: median by area | 44.9 | 31.6 |
| Out-strength: largest | 200.8 at 48 S 230 E | 166.5 at 44 S 232 E |
| In-strength: mean | 62.9 | 46.7 |
| In-strength: median, middle half | 47.0, 33.6 to 79.6 | 29.3, 11.7 to 64.5 |
| In-strength: median by area | 50.3 | 35.4 |
| In-strength: largest | 236.0 at 0 N 268 E | 208.3 at 4 N 252 E |
| Out-area share: median | 6.8% | 4.3% |
| In-area share: median | 4.9% | 2.9% |
| Rank correlation of out-degree and in-degree | -0.16 | -0.14 |
| Rank correlation of out-degree and out-strength | 0.97 | 0.96 |

- A negative correlation of out-degree and in-degree means that the nodes that send swell to many nodes receive it from few, and the other way round: sources and sinks are different places.

## Degree distribution

A random network with the same number of nodes and edges has degrees that follow a Poisson distribution: the mean equals the variance, so the standard deviation is the square root of the mean. A scale-free network has a few nodes with a degree far above the mean and no typical size.

|  | network | strict network |
|---|---|---|
| Out-degree: standard deviation (random network) | 273 (18) | 202 (15) |
| Out-degree: largest over mean | 3.6 | 3.7 |
| Out-degree: share of the edges at the top 1% of the nodes | 3.4% | 3.4% |
| In-degree: standard deviation (random network) | 280 (18) | 260 (15) |
| In-degree: largest over mean | 4.5 | 5.5 |
| In-degree: share of the edges at the top 1% of the nodes | 4.1% | 5.1% |

- The largest possible degree is 3,967. The degrees spread far more widely than in a random network, but the largest is only a few times the mean, and the distribution bends down on logarithmic axes (`07_degree_distribution.png`). The network has no heavy tail and is not scale-free.

## Reciprocity and clustering

In a random network both values equal the density.

|  | network | strict network |
|---|---|---|
| Density | 0.0812 | 0.0567 |
| Reciprocity (share of the edges with a reverse edge) | 0.0238 | 0.0209 |
| Reciprocity over density | 0.29 | 0.37 |
| Clustering coefficient: mean over the nodes | 0.294 | 0.254 |
| Clustering coefficient: mean by area | 0.294 | 0.255 |
| Clustering over density | 3.6 | 4.5 |

- Reciprocity below the density means fewer two-way pairs than chance gives: the edges have a direction, as travelling swell has.
- Clustering far above the density means that the neighbours of a node are linked to each other. In a network on a map this is expected, because neighbours are near each other. Whether it is more than geography is a question for the null model that keeps the distances (Milestone 7).

## Path length

Smallest number of edges between two tested nodes, over all ordered pairs. This is a property of the network and not of the swell: swell is not sent out again at the nodes that it passes, so a chain of edges is not a route of swell.

|  | network | strict network |
|---|---|---|
| Pairs joined by a chain of edges | 86.5% | 84.0% |
| Mean number of edges, joined pairs | 3.31 | 4.31 |
| Pairs joined by one or two edges | 24.1% | 17.5% |
| Longest shortest path | 11 edges | 17 edges |

## Link length

|  | network | strict network |
|---|---|---|
| Median | 3,095 km | 3,318 km |
| Middle half | 1,977 to 4,448 km | 2,013 to 4,769 km |
| 90th percentile | 5,772 km | 6,118 km |
| Longest | 17,088 km | 15,311 km |
| Shorter than 1,000 km | 7.9% | 8.9% |
| 5,000 km or longer | 17.4% | 21.8% |

## By latitude band

The bands of the link step. Medians over the tested nodes of each band, in the network (strict network in brackets).

| Band | Tested nodes | Share of the area | Out-degree | In-degree | Clustering | Mean length of the outgoing edges | of the incoming edges |
|---|---|---|---|---|---|---|---|
| north of 20 N | 953 | 22% | 396 (257) | 165 (61) | 0.266 (0.237) | 2,948 (2,908) km | 1,990 (1,504) km |
| 20 S to 20 N | 1,464 | 43% | 104 (78) | 442 (321) | 0.294 (0.255) | 1,741 (1,583) km | 3,236 (3,157) km |
| south of 20 S | 1,551 | 34% | 414 (281) | 196 (59) | 0.292 (0.267) | 3,339 (3,306) km | 2,134 (1,680) km |

Edges by the band of source and target, as a share of all edges of the network (strict network in brackets):

| Source \ target | north of 20 N | 20 S to 20 N | south of 20 S |
|---|---|---|---|
| north of 20 N | 11.8% (9.7%) | 16.0% (17.7%) | 0.0% (0.0%) |
| 20 S to 20 N | 0.4% (0.4%) | 14.6% (15.5%) | 0.0% (0.0%) |
| south of 20 S | 0.2% (0.2%) | 29.6% (35.4%) | 27.4% (21.1%) |

- From the mid-latitudes into the tropics: 45.7% of the edges (53.1% in the strict network). From the tropics into the mid-latitudes: 0.4% (0.4%). Swell runs from the storm belts towards the equator.

## Link measure by distance

Mean q of the edges of the network in classes of 500 km. The relative weight of an edge is its q divided by the mean of its class (`src.measures.relative_weights`).

| Distance | Edges | Mean q |
|---|---|---|
| 0 to 500 km | 29,095 | 0.391 |
| 500 to 1,000 km | 71,686 | 0.387 |
| 1,000 to 1,500 km | 100,415 | 0.311 |
| 1,500 to 2,000 km | 123,252 | 0.251 |
| 2,000 to 2,500 km | 148,185 | 0.211 |
| 2,500 to 3,000 km | 143,561 | 0.181 |
| 3,000 to 3,500 km | 135,214 | 0.162 |
| 3,500 to 4,000 km | 116,408 | 0.151 |
| 4,000 to 4,500 km | 104,227 | 0.141 |
| 4,500 to 5,000 km | 82,918 | 0.132 |
| 5,000 to 5,500 km | 66,478 | 0.125 |
| 5,500 to 6,000 km | 50,013 | 0.118 |
| 6,000 to 6,500 km | 37,772 | 0.113 |
| 6,500 to 7,000 km | 25,309 | 0.110 |
| 7,000 to 7,500 km | 17,052 | 0.106 |
| 7,500 to 8,000 km | 11,302 | 0.102 |
| 8,000 to 8,500 km | 6,919 | 0.098 |
| 8,500 to 9,000 km | 3,833 | 0.095 |
| 9,000 to 9,500 km | 1,989 | 0.092 |
| 9,500 to 10,000 km | 1,081 | 0.090 |
| 10,000 km or more | 1,030 | 0.087 |

- Rank correlation of q and distance: -0.67. Relative weights: median 0.95, middle half 0.76 to 1.20.

## Network against strict network

Rank correlation of the node measures between the two networks, over the tested nodes. A value near 1 means that the edges that fail the period check do not change which nodes rank high.

| Measure | Rank correlation |
|---|---|
| Out-degree | 0.97 |
| In-degree | 0.95 |
| Out-strength | 0.97 |
| In-strength | 0.95 |
| Clustering coefficient | 0.75 |
| Mean length of the outgoing edges | 0.96 |
