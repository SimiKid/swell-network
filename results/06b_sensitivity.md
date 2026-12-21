# Effect of the chosen constants on the answers

Step 6b. One constant is changed at a time, the network is built again, and the answers of the report are read from it. The method is described in `src/sensitivity.py`. The first row has the constants of the report (95th percentile, 10 s, gap of 24 h, direction within 45 degrees). It was built again from the ERA5 files and is identical to the network of step 6.

## Answer 1: the flow

Top sources: share of the strongest 5% of the nodes by out-strength that lie south of 20 S.

| Variant | Events | Tested nodes | Edges | Strict network | Towards the equator | Towards the east | Top sources south of 20 S |
|---|---|---|---|---|---|---|---|
| **constants of the report, built again** | 1,422,891 | 3,968 | 1,277,739 | 892,345 | 88.0% | 83.6% | 100% |
| 90th percentile | 2,124,125 | 3,982 | 1,275,283 | 864,627 | 87.9% | 83.3% | 100% |
| 97th percentile | 1,018,155 | 3,934 | 1,232,255 | 883,340 | 87.9% | 84.1% | 100% |
| period limit 8 s | 1,675,402 | 4,057 | 1,213,723 | 811,899 | 87.6% | 81.9% | 100% |
| period limit 12 s | 891,363 | 3,519 | 1,266,154 | 969,714 | 89.1% | 89.8% | 98% |
| gap of 12 h | 1,523,064 | 3,971 | 1,300,492 | 893,929 | 88.0% | 83.5% | 100% |
| gap of 48 h | 1,279,534 | 3,966 | 1,246,248 | 886,682 | 88.0% | 83.4% | 100% |
| direction within 30 degrees | 1,422,891 | 3,968 | 1,019,301 | 719,171 | 88.3% | 84.5% | 100% |
| direction within 60 degrees | 1,422,891 | 3,968 | 1,427,947 | 984,853 | 87.5% | 83.1% | 100% |
| speed 500 to 1,700 km per day | 1,422,891 | 3,968 | 1,283,291 | 893,493 | 87.9% | 83.4% | 100% |
| speed of 12 to 25 s swell | 1,422,891 | 3,968 | 1,276,438 | 891,044 | 88.0% | 83.6% | 100% |
| no land on the path | 1,422,891 | 3,968 | 1,268,198 | 885,898 | 88.0% | 83.5% | 100% |
| 500 km of land on the path | 1,422,891 | 3,968 | 1,295,899 | 900,701 | 88.0% | 83.7% | 100% |

## Answer 2: the sources of the coasts

Number of sources, and the compass sector that holds most of them with its share.

| Variant | Hawaii (north shore) | California | central Chile | eastern Australia |
|---|---|---|---|---|
| **constants of the report, built again** | 247, NW 58% | 275, NW 52% | 405, SW 69% | 23, S 61% |
| 90th percentile | 267, NW 62% | 285, NW 52% | 416, SW 68% | 31, S 61% |
| 97th percentile | 238, NW 58% | 245, NW 48% | 404, SW 68% | 21, S 57% |
| period limit 8 s | 226, NW 56% | 245, NW 51% | 403, SW 69% | 19, S 58% |
| period limit 12 s | 280, NW 58% | 318, NW 52% | 425, SW 69% | 29, S 59% |
| gap of 12 h | 251, NW 57% | 280, NW 52% | 410, SW 68% | 25, S 68% |
| gap of 48 h | 239, NW 56% | 240, NW 50% | 394, SW 67% | 23, S 57% |
| direction within 30 degrees | 184, NW 66% | 236, NW 56% | 364, SW 77% | 18, S 78% |
| direction within 60 degrees | 289, NW 49% | 283, NW 50% | 419, SW 67% | 34, S 41% |
| speed 500 to 1,700 km per day | 247, NW 58% | 276, NW 51% | 406, SW 69% | 24, S 58% |
| speed of 12 to 25 s swell | 247, NW 58% | 275, NW 52% | 405, SW 69% | 23, S 61% |
| no land on the path | 247, NW 58% | 275, NW 52% | 404, SW 69% | 23, S 61% |
| 500 km of land on the path | 247, NW 58% | 276, NW 51% | 408, SW 68% | 25, S 56% |

Median travel time in days, and the fitted speed of the strict network over the group speed of the measured peak period (1 is the speed of the swell).

| Variant | Hawaii (north shore) | California | central Chile | eastern Australia |
|---|---|---|---|---|
| **constants of the report, built again** | 2.00, 1.15 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.50 |
| 90th percentile | 2.25, 1.15 | 2.00, 1.18 | 2.50, 1.18 | 0.50, 1.44 |
| 97th percentile | 1.88, 1.15 | 1.75, 1.18 | 2.25, 1.17 | 0.50, 1.49 |
| period limit 8 s | 1.75, 1.16 | 1.75, 1.21 | 2.25, 1.19 | 0.50, 1.65 |
| period limit 12 s | 2.00, 1.16 | 2.00, 1.17 | 2.25, 1.17 | 0.50, 1.31 |
| gap of 12 h | 2.00, 1.15 | 1.75, 1.19 | 2.25, 1.19 | 0.50, 1.69 |
| gap of 48 h | 1.75, 1.17 | 1.75, 1.18 | 2.25, 1.14 | 0.50, 1.55 |
| direction within 30 degrees | 2.00, 1.14 | 2.00, 1.19 | 2.50, 1.18 | 0.50, 1.59 |
| direction within 60 degrees | 1.75, 1.16 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.42 |
| speed 500 to 1,700 km per day | 2.00, 1.15 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.50 |
| speed of 12 to 25 s swell | 2.00, 1.15 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.50 |
| no land on the path | 2.00, 1.15 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.50 |
| 500 km of land on the path | 2.00, 1.15 | 1.75, 1.16 | 2.25, 1.19 | 0.50, 1.49 |

## Answers 3 and 4: across the equator, and the season

Sources in the other hemisphere, summed over the coasts, and the share of the events from October to March. The filters do not change the events.

| Variant | Sources across the equator | Hawaii (north shore) | California | central Chile | eastern Australia |
|---|---|---|---|---|---|
| **constants of the report, built again** | 0 | 72% | 65% | 50% | 40% |
| 90th percentile | 2 | 77% | 64% | 52% | 38% |
| 97th percentile | 0 | 73% | 64% | 49% | 40% |
| period limit 8 s | 0 | 51% | 51% | 51% | 51% |
| period limit 12 s | 1 | 89% | 81% | 44% | 23% |
| gap of 12 h | 0 | 73% | 64% | 50% | 39% |
| gap of 48 h | 0 | 72% | 62% | 52% | 40% |
| direction within 30 degrees | 0 | 72% | 65% | 50% | 40% |
| direction within 60 degrees | 5 | 72% | 65% | 50% | 40% |
| speed 500 to 1,700 km per day | 0 | 72% | 65% | 50% | 40% |
| speed of 12 to 25 s swell | 0 | 72% | 65% | 50% | 40% |
| no land on the path | 0 | 72% | 65% | 50% | 40% |
| 500 km of land on the path | 0 | 72% | 65% | 50% | 40% |

## Reading

- The number of edges runs from 1,019,301 to 1,427,947. The share towards the equator runs from 88 to 89% and the share towards the east from 82 to 90%, against 64% and 50% in the distance model of step 9 for the network of the report.
- The strongest 5% of the sources: 98 to 100% of them lie south of 20 S.
- Hawaii (north shore): 184 to 289 sources. Main sector NW in 13 of the 13 networks.
- California: 236 to 318 sources. Main sector NW in 13 of the 13 networks.
- central Chile: 364 to 425 sources. Main sector SW in 13 of the 13 networks.
- eastern Australia: 18 to 34 sources. Main sector S in 13 of the 13 networks.
- Sources across the equator: 90th percentile, period limit 12 s, direction within 60 degrees.
- Season: the share of the winter events at Hawaii (north shore) and California depends on the period limit. period limit 8 s: 51% and 51%; constants of the report, built again: 72% and 65%; period limit 12 s: 89% and 81%. 50% is an even year. The monthly height threshold removes the season, and the period limit brings it back, because the summer swell of the north is short.
- Not tested here: El Nino, and two constants changed at the same time.
