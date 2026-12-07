# Robustness of the network

Nodes are removed from the 3,968 tested nodes, and the largest connected component is followed. Two nodes are connected when a chain of edges joins them in any direction. The breakdown point is the removed share at which the largest component first falls below 5% of all nodes. Random failure is the mean of 20 random orders. The attack on sources removes the nodes with the largest out-strength first, the attack on hubs the nodes with the most neighbours in the network that is tested. The robustness index is the mean size of the largest component over the whole removal: 0.5 for a network that only loses the removed nodes.

Removing a node has no physical counterpart: this part describes the structure of the network.

## Percolation

| Network | Edges | Mean number of neighbours | Largest component at the start | Breakdown, random | Molloy-Reed prediction | Breakdown, shuffled | Breakdown, attack on sources | Breakdown, attack on hubs | Robustness index, random | Robustness index, attack on sources | Robustness index, attack on hubs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| backbone, 3 strongest edges | 11,729 | 5.9 | 100% | 69% | 82% | 80% | 91% | 54% | 0.43 | 0.49 | 0.34 |
| backbone, 5 strongest edges | 19,452 | 9.8 | 100% | 78% | 89% | 87% | 91% | 70% | 0.47 | 0.49 | 0.42 |
| backbone, 10 strongest edges | 38,544 | 19.3 | 100% | 87% | 95% | 92% | 92% | 85% | 0.49 | 0.49 | 0.47 |
| backbone, 20 strongest edges | 75,933 | 37.8 | 100% | 92% | 97% | 95% | 94% | 91% | 0.50 | 0.50 | 0.49 |
| strict backbone, 5 strongest edges | 19,306 | 9.7 | 100% | 78% | 89% | 87% | 91% | 70% | 0.46 | 0.49 | 0.42 |
| full network | 1,277,739 | 636.3 | 100% | 95% | 100% | not computed | 94% | 93% | 0.50 | 0.50 | 0.50 |

- "Never" means that the largest component stays above the limit until the last point of the curve before all nodes are gone.
- The backbone of 5 edges breaks at 78% under random failure. The Molloy-Reed prediction from its degrees is 89%, and the shuffled backbone, which has the same degrees and no geography, breaks at 87%. The real backbone breaks earlier than its degrees predict: its edges join near nodes, so removing nodes cuts the map into pieces.
- Under the attack on the strongest sources it breaks at 91%, later than under random failure. Under the attack on its hubs, the nodes with the most neighbours in the backbone, it breaks at 70%. The strongest sources lie together in the Southern Ocean (step 08). Removing them takes one region off the map and leaves the rest in one piece, where random removal makes holes everywhere. Even the attack on the hubs needs most of the nodes, so no small set of nodes holds the network together.

## Supply of four coasts

Share of the tested nodes that must be removed until a coast has lost a given share of the link measure of its direct edges. Global attack: the nodes with the largest out-strength of the whole ocean first. Own sources: the strongest sources of this coast first. Under random removal the supply falls in step with the removed share, so half of it is lost at 50%.

| Coast | Sources | Lose 50%: global attack | own sources (nodes) | Lose 90%: global attack | own sources (nodes) | Supply held by the strongest 10% of its sources |
|---|---|---|---|---|---|---|
| Hawaii (north shore) | 247 | 17.3% | 1.64% (65) | 29.5% | 4.79% (190) | 25% |
| California | 275 | 30.1% | 1.94% (77) | 66.3% | 5.49% (218) | 24% |
| central Chile | 405 | 24.8% | 2.90% (115) | 58.0% | 8.01% (318) | 23% |
| eastern Australia | 23 | 57.1% | 0.20% (8) | 70.1% | 0.48% (19) | 16% |

- A coast whose sources are among the strongest of the whole ocean loses its supply early under the global attack. A coast far from the main source regions keeps it until late.
