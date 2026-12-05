# Communities of the network: swell basins

Louvain method on the 3,968 tested nodes with the link measure q as weight, from 10 seeds. The division reported is the run with the largest modularity. Communities with fewer than 20 nodes are listed as small.

- Modularity Q: 0.525 (the 10 runs: 0.511 to 0.525).
- Communities: 6, of which 5 have 20 nodes or more. The small ones hold 10 nodes.
- Share of the link measure inside the communities: 77%.

## The communities

The centre is the mean position by area. The share kept inside is the share of the link measure of the outgoing edges of a community that ends in the same community.

| Community | Nodes | Share of the area | Latitudes | Longitudes | Centre | Kept inside | Sent out / received from outside |
|---|---|---|---|---|---|---|---|
| 1 | 964 | 26% | 18 S to 60 N | 120 to 198 E | 19 N 161 E | 76% | 2.76 |
| 2 | 930 | 23% | 60 S to 24 N | 212 to 290 E | 26 S 260 E | 88% | 0.46 |
| 3 | 849 | 22% | 16 S to 60 N | 178 to 258 E | 23 N 220 E | 86% | 0.34 |
| 4 | 730 | 18% | 60 S to 6 N | 162 to 240 E | 29 S 204 E | 58% | 2.40 |
| 5 | 485 | 11% | 60 S to 2 S | 120 to 184 E | 36 S 154 E | 72% | 9.33 |

- A ratio of sent to received above 1 marks a basin that feeds others, below 1 a basin that is fed.

## Swell between the communities

Share of the link measure of the outgoing edges of each community (row) that ends in each community (column).

| From \ to | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| 1 | 76% | 0% | 19% | 5% | 0% |
| 2 | 0% | 88% | 8% | 4% | 0% |
| 3 | 4% | 7% | 86% | 4% | 0% |
| 4 | 1% | 27% | 13% | 58% | 1% |
| 5 | 2% | 0% | 0% | 25% | 72% |

## Stability across the seeds

- Adjusted Rand index between two runs: mean 0.83, lowest 0.71, highest 1.00 (1 is identical, 0 is chance).
- Number of communities with 20 nodes or more in the runs: 5 to 5.
- Runs that agree with the reported division at 0.9 or more: 3 of the other 9.

## Variants

Agreement of each variant with the reported division (adjusted Rand index). Each variant is the best of 3 runs.

| Variant | Communities with 20 nodes or more | Modularity Q | Agreement with the reported division |
|---|---|---|---|
| network, link measure q (reported) | 5 | 0.525 | 1.00 |
| strict network | 6 | 0.544 | 0.72 |
| relative weights | 5 | 0.467 | 0.97 |
| without weights | 4 | 0.460 | 0.80 |
| resolution 0.5 | 3 | 0.670 | 0.54 |
| resolution 2 | 9 | 0.340 | 0.65 |

- The modularity depends on the resolution by its definition, so the values of the two last rows cannot be compared with the others. Their number of communities and their agreement can.

## Against the null models

The random networks have no weights, so the network is taken without weights here. Louvain is run on 5 random networks of each model, and the modularity that it finds is compared.

| Network | Modularity Q | Communities with 20 nodes or more |
|---|---|---|
| network, without weights | 0.460 | 4 |
| configuration model | 0.038 (0.038 to 0.038) | 5 to 6 |
| distance model | 0.376 (0.376 to 0.376) | 3 to 3 |

- The configuration model has almost no communities (Q 0.038), so the degrees do not explain the division.
- The distance model reaches Q 0.376, 82% of the network. A network in which only the distance decides who is linked also falls into compact regions. The modularity of the swell network lies above it, so the basins are sharper than geography alone makes them, but most of the modularity is geography.
