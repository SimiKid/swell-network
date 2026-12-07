# Spreading on the network

The three parts follow chains of edges. Swell is not sent out again at the nodes that it passes, so they describe the network as a structure and not the path of the swell.

## Chains against direct edges

For every edge, the travel time of the edge is compared with the fastest chain of edges between the same two nodes. Along great circles a detour cannot be faster than the direct way, so for real swell paths no chain would win.

| | Network | Strict network |
|---|---|---|
| Edges that a chain beats | 85% | 88% |
| Median gain of the chain, in hours | 18 h | 18 h |
| Median gain, as a share of the travel time of the edge | 28% | 25% |
| Edges that a chain beats by 12 h or more | 68% | 71% |
| Beaten, among edges with a travel time under 2 days | 62% | 59% |
| Beaten, among edges with a travel time of 2 days or more | 99% | 99% |
| Beaten, when all edges with a travel time of 12 h or less are left out | 65% | 64% |
| Beaten, when all edges with a travel time of 24 h or less are left out | 45% | 45% |

- The edges do not all have the speed of one swell. The speed filter of step 06 allows 674 to 1,686 km per day, a factor of 2.5, and 6 h on top. A chain of fast edges therefore beats a slow direct edge, and nearly every edge of 2 days or more is beaten.
- Very short edges are a part of it and not the cause: without the edges of 12 h or less a chain still beats most edges (last rows).
- The travel times of the network therefore do not add up. Arrival times are read from direct edges only, and shortest paths, betweenness and spreading on travel times are not read as swell.

## Best spreaders

SIR process: every edge passes the infection on with the same probability, 200 draws per probability, every node as the start in every draw. The spreading ability is the mean number of nodes reached. The table gives its rank correlation with three properties of the start node. The probability is a multiple of the epidemic threshold of the network.

| Network | Threshold | Probability | Mean outbreak (share of the nodes) | Largest mean outbreak | Out-degree | k-shell | Out-strength |
|---|---|---|---|---|---|---|---|
| full network | 0.0039 | 1.5 x threshold | 0.4% | 3.4% | 0.87 | 0.20 | 0.79 |
| full network | 0.0039 | 3 x threshold | 4.5% | 28.8% | 0.79 | 0.07 | 0.69 |
| backbone, 5 strongest edges | 0.2068 | 1.5 x threshold | 2.0% | 13.2% | 0.23 | -0.19 | 0.54 |
| backbone, 5 strongest edges | 0.2068 | 3 x threshold | 18.9% | 54.8% | 0.22 | -0.29 | 0.51 |

- Best predictor in the 4 cases: out-degree 2 times, k-shell 0 times, out-strength 2 times.
- k-shell of the full network: 5 to 542, with 432 different values. Backbone: 0 to 6, 7 values.
- The k-shell ignores the direction of the edges. In the full network its rank correlation with the in-degree is 0.65 and with the out-degree 0.51: a node can lie in the core because it receives from many nodes, and such a node passes little on. In this directed network the outgoing edges of a node say more about spreading than its layer.

## Homophily

Share of the edges that join two nodes of the same group, and the assortativity coefficient: 0 for random mixing, 1 when no edge leaves its group. The distance model is the mean of 5 networks in which only the distance decides who is linked.

| Grouping | Edges inside a group | Coefficient | Strict network | Distance model: inside | Distance model: coefficient |
|---|---|---|---|---|---|
| hemisphere (north or south of the equator) | 79.1% | 0.57 | 0.49 | 86.9% | 0.72 |
| latitude band (north of 20 N, tropics, south of 20 S) | 53.8% | 0.36 | 0.28 | 66.7% | 0.47 |
| swell basin (communities of step 10) | 68.9% | 0.59 | 0.61 | 51.5% | 0.38 |

- 79.1% of the edges stay within their hemisphere, fewer than the 86.9% of the distance model. Hemisphere and latitude band are grouped by position, so distance alone gives high values. The network lies below them because its edges point towards the equator (step 09) and so leave their band, and part of them cross the equator.
- The basins were found by maximising the weight inside them, so their high value is by design. The distance model shows how much of it geography gives.
