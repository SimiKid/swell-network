# Centrality: sources, sinks and corridors

Network of step 6, 3,968 tested nodes. Sources are ranked by what they send out, sinks by what they receive, corridors by the shortest paths through them. PageRank is given as a multiple of the value that every node would have in a network of equal nodes. Relative weights divide the link measure q of an edge by the mean q of the edges of similar length.

Betweenness and PageRank follow chains of edges. Swell is not sent out again at the nodes that it passes, so these two describe the structure of the network, not the path of the swell. Strength rests on direct edges.

## Where the top 5% of the nodes lie

The 198 nodes with the largest value of each measure. The centre is the mean position by area. The share of the total is the share of the summed measure that these nodes hold; with equal nodes it would be 5%.

| Measure | Ranks | north of 20 N | 20 S to 20 N | south of 20 S | Latitudes | Centre of the largest group | Share of the total | In the Indian Ocean sector | In a marginal sea |
|---|---|---|---|---|---|---|---|---|---|
| Out-strength | sources | 0 | 0 | 198 | 56 S to 34 S | 45 S 228 E | 14% | 0 | 0 |
| PageRank on the reversed network | sources | 131 | 23 | 44 | 60 S to 44 N | 31 N 143 E | 38% | 44 | 12 |
| Out-strength, relative weights | sources | 0 | 0 | 198 | 58 S to 36 S | 47 S 224 E | 17% | 0 | 0 |
| PageRank on the reversed network, relative weights | sources | 128 | 25 | 45 | 60 S to 44 N | 30 N 142 E | 40% | 45 | 13 |
| In-strength | sinks | 0 | 198 | 0 | 10 S to 16 N | 3 N 256 E | 16% | 0 | 0 |
| PageRank | sinks | 3 | 194 | 1 | 34 S to 56 N | 1 N 228 E | 38% | 0 | 2 |
| In-strength, relative weights | sinks | 0 | 198 | 0 | 10 S to 20 N | 4 N 258 E | 20% | 0 | 0 |
| PageRank, relative weights | sinks | 4 | 193 | 1 | 34 S to 56 N | 2 N 231 E | 41% | 0 | 2 |
| Betweenness | corridors | 49 | 80 | 69 | 60 S to 58 N | 0 N 195 E | 57% | 0 | 4 |

- The Indian Ocean sector holds 192 of the tested nodes and the marginal seas 107.
- PageRank on the reversed network collects at the nodes that nothing leads into. Its top nodes have a median of 58 incoming edges (all tested nodes: 224), and 26 of them lie at 124 E or west of it, at the western edge of the data box. Swell enters the box there from the Indian Ocean, and its sources outside the box are not in the network. The high values at the edge are therefore in part an effect of the box, and out-strength is the safer measure of a source.
- PageRank collects in the same way at the nodes that lead nowhere. Its top nodes have a median of 39 outgoing edges (all tested nodes: 246).

## The 5 top nodes of each measure

Neighbouring cells see the same swell and rank alike, so the top nodes of a measure lie together.

| Measure | Top nodes (value) |
|---|---|
| Out-strength | 48 S 230 E (200.8), 46 S 234 E (199.4), 48 S 224 E (199.3), 48 S 228 E (198.6), 46 S 232 E (196.4) |
| PageRank on the reversed network | 54 S 120 E (25.1), 52 S 120 E (24.9), 48 S 120 E (24.7), 56 S 120 E (24.6), 50 S 120 E (24.1) |
| Out-strength, relative weights | 48 S 230 E (1250.5), 48 S 224 E (1250.4), 48 S 228 E (1248.2), 46 S 234 E (1232.3), 48 S 222 E (1226.3) |
| PageRank on the reversed network, relative weights | 48 S 120 E (28.5), 54 S 120 E (28.2), 52 S 120 E (28.2), 56 S 120 E (27.9), 50 S 120 E (27.5) |
| In-strength | 0 N 268 E (236.0), 4 N 252 E (235.6), 2 N 254 E (231.7), 2 N 252 E (231.0), 4 N 250 E (229.8) |
| PageRank | 12 N 272 E (31.9), 10 N 274 E (26.6), 6 S 154 E (25.1), 14 S 164 E (23.8), 16 S 166 E (22.9) |
| In-strength, relative weights | 0 N 268 E (1598.1), 4 N 252 E (1543.9), 12 N 272 E (1533.2), 0 N 264 E (1525.5), 8 N 252 E (1519.9) |
| PageRank, relative weights | 12 N 272 E (39.1), 10 N 274 E (33.3), 8 N 280 E (28.3), 16 N 266 E (27.9), 6 S 154 E (22.3) |
| Betweenness | 58 S 270 E (0.0343), 42 S 174 E (0.0342), 6 N 268 E (0.0320), 4 N 192 E (0.0311), 38 N 146 E (0.0309) |

## Spread of the measures

The last column is the rank correlation between the value of a node and the mean value of the nodes next to it on the grid. Near 1 the measure forms regions on the map, near 0 it jumps from cell to cell.

| Measure | Median | 95th percentile | Largest | Nodes with a value of 0 | Agreement with the neighbouring cells |
|---|---|---|---|---|---|
| Out-strength | 50.50 | 161.19 | 200.76 | 34 | 1.00 |
| PageRank on the reversed network | 0.36 | 3.48 | 25.10 | 0 | 0.99 |
| Out-strength, relative weights | 226.01 | 968.95 | 1250.45 | 34 | 1.00 |
| PageRank on the reversed network, relative weights | 0.34 | 3.70 | 28.49 | 0 | 0.98 |
| In-strength | 46.98 | 173.75 | 236.01 | 16 | 0.99 |
| PageRank | 0.39 | 3.94 | 31.88 | 0 | 0.96 |
| In-strength, relative weights | 194.47 | 1106.64 | 1598.15 | 16 | 0.99 |
| PageRank, relative weights | 0.37 | 3.75 | 39.13 | 0 | 0.95 |
| Betweenness | 0.00012 | 0.00202 | 0.03430 | 82 | 0.31 |

- Betweenness agrees with its neighbouring cells at 0.31, against 1.00 for the out-strength. The network is dense and its paths are short (`07_statistics_summary.md`), so many chains of nearly the same cost join a pair of nodes, and small differences in q decide which single node carries the path. Betweenness therefore marks single cells and no corridors (`08_betweenness.png`).

## Agreement between the measures

Rank correlation over the tested nodes, and the share of the top 5% of the first measure that is also in the top of the second.

| Measures | Rank correlation | Shared top nodes |
|---|---|---|
| Out-strength and PageRank on the reversed network | 0.65 | 0% |
| Out-strength with q and with relative weights | 1.00 | 86% |
| PageRank on the reversed network with q and with relative weights | 1.00 | 97% |
| In-strength and PageRank | 0.62 | 41% |
| In-strength with q and with relative weights | 1.00 | 93% |
| PageRank with q and with relative weights | 0.99 | 95% |
| Out-strength and in-strength | 0.03 | 0% |
| Betweenness and out-strength | -0.04 | 5% |
| Betweenness and in-strength | 0.05 | 2% |

## Network against strict network

The same measure in the network and in the strict network, which leaves out the edges that fail the period check.

| Measure | Rank correlation | Shared top nodes |
|---|---|---|
| Out-strength | 0.97 | 73% |
| PageRank on the reversed network | 0.98 | 75% |
| Out-strength, relative weights | 0.98 | 80% |
| PageRank on the reversed network, relative weights | 0.98 | 75% |
| In-strength | 0.95 | 97% |
| PageRank | 0.96 | 87% |
| In-strength, relative weights | 0.96 | 97% |
| PageRank, relative weights | 0.95 | 87% |
| Betweenness | 0.62 | 54% |

## Strength by latitude band

Share of the summed strength that the nodes of each band hold, next to their share of the tested ocean area. A band that sends out more than its area is a net source.

| Band | Area | Out-strength | In-strength | Out-strength, relative weights | In-strength, relative weights |
|---|---|---|---|---|---|
| north of 20 N | 22% | 26% | 13% | 25% | 10% |
| 20 S to 20 N | 43% | 16% | 56% | 13% | 63% |
| south of 20 S | 34% | 58% | 31% | 61% | 27% |
