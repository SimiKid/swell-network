# Validation in the southern hemisphere

Step 14b repeats parts 1 to 3 of step 14 with buoys south of the equator. The method is described in the docstring of `pipeline/14b_validation_south.py`. Chile has no free buoy record for 2005 to 2025 (see `pipeline/01c_download_south_buoys.py`).

## Stations

| Station | Position | Node | Node at (km) | Record |
|---|---|---|---|---|
| Byron_Bay | 28.85 S 153.69 E | 2787 (28 S 154 E) | 99 | 2005-01-01 to 2017-12-31 |
| Coffs_Harbour | 30.36 S 153.27 E | 2855 (30 S 154 E) | 81 | 2005-01-01 to 2017-12-31 |
| Crowdy_Head | 31.82 S 152.86 E | 2926 (32 S 154 E) | 110 | 2005-01-01 to 2017-12-31 |
| Sydney | 33.77 S 151.41 E | 3001 (34 S 152 E) | 60 | 2005-01-01 to 2017-12-31 |
| Batemans_Bay | 35.71 S 150.34 E | 3080 (36 S 150 E) | 45 | 2005-01-01 to 2015-12-31 |
| Eden | 37.28 S 150.19 E | 3160 (38 S 150 E) | 81 | 2005-01-01 to 2017-12-31 |
| 51209 | 14.27 S 189.50 E | 2313 (14 S 190 E) | 62 | 2014-10-27 to 2025-12-31 |

## ERA5 against the buoys

Total wave height and peak period of ERA5 at the node, against the buoy, 2005 to 2024.

| Station | Steps | Mean of the buoy (m) | Bias (m) | Error (m) | Scatter index | Correlation | Period: bias (s) | Period: error (s) | Period: correlation |
|---|---|---|---|---|---|---|---|---|---|
| Byron_Bay | 16,922 | 1.66 | +0.08 | 0.39 | 0.24 | 0.835 | -0.73 | 1.95 | 0.61 |
| Coffs_Harbour | 17,035 | 1.57 | +0.37 | 0.50 | 0.32 | 0.879 | -0.53 | 1.87 | 0.65 |
| Crowdy_Head | 17,257 | 1.58 | +0.57 | 0.74 | 0.46 | 0.809 | -0.39 | 1.98 | 0.63 |
| Sydney | 18,049 | 1.64 | +0.32 | 0.50 | 0.31 | 0.862 | -0.71 | 2.10 | 0.60 |
| Batemans_Bay | 14,475 | 1.44 | -0.21 | 0.36 | 0.25 | 0.885 | -0.84 | 1.94 | 0.59 |
| Eden | 17,373 | 1.67 | +0.41 | 0.79 | 0.48 | 0.639 | -0.77 | 2.00 | 0.63 |
| 51209 | 12,127 | 2.17 | -0.19 | 0.30 | 0.14 | 0.908 | +0.25 | 1.70 | 0.74 |

## Events against the buoys

Rank of the buoy height at each event among the buoy values of the same month. Unrelated events would give a median rank of 50 and 10% at rank 90 or above.

| Station | Events at the node | With a buoy value | Median rank | Share at rank 90 or above |
|---|---|---|---|---|
| Byron_Bay | 191 | 113 | 95 | 70% |
| Coffs_Harbour | 256 | 148 | 94 | 68% |
| Crowdy_Head | 314 | 188 | 93 | 68% |
| Sydney | 258 | 161 | 96 | 78% |
| Batemans_Bay | 75 | 33 | 97 | 82% |
| Eden | 194 | 122 | 96 | 77% |
| 51209 | 225 | 88 | 93 | 57% |

- Over all stations, 71% of the 853 events with a buoy value lie at rank 90 or above.

## Edges against the delay between the buoys

| Source | Target | Distance (km) | q | Strict network | Travel time of the edge (h) | Delay between the buoys (h) | Correlation at that delay |
|---|---|---|---|---|---|---|---|
| Batemans_Bay | Crowdy_Head | 578 | 0.16 | no | 6 | 12 | 0.65 |
| Coffs_Harbour | Byron_Bay | 222 | 0.27 | yes | 6 | 6 | 0.82 |
| Crowdy_Head | Coffs_Harbour | 222 | 0.36 | yes | 6 | 0 | 0.86 |
| Crowdy_Head | Byron_Bay | 445 | 0.24 | yes | 12 | 6 | 0.74 |
| Eden | Batemans_Bay | 222 | 0.10 | yes | 6 | 6 | 0.77 |
| Eden | Sydney | 480 | 0.34 | yes | 6 | 6 | 0.66 |
| Eden | Crowdy_Head | 760 | 0.32 | yes | 12 | 12 | 0.51 |
| Eden | Coffs_Harbour | 963 | 0.32 | yes | 18 | 18 | 0.43 |
| Sydney | Crowdy_Head | 290 | 0.41 | yes | 6 | 6 | 0.78 |
| Sydney | Coffs_Harbour | 483 | 0.48 | yes | 12 | 12 | 0.69 |

- Direction: the target buoy follows the source buoy for 9 of the 10 edges, and the two are at the same step for 1.
- Travel time: the buoy delay differs from the edge by a median of 0 h, and by 12 h or less for 10 edges.

## Limits

- The NSW buoys lie close to the shore, inside the coastal cell of ERA5. Part of a difference from ERA5 comes from the shelf and from the sheltering of the coast, not from the model.
- The edges between the NSW buoys are short (220 to 960 km) and run along one coast. The validation does not reach the Southern Ocean or the edges across the Pacific.
- The buoy delay comes from the total wave height, so a storm that moves along the coast gives the same delay as swell. As in step 14, this test does not separate the two.
- American Samoa has one buoy, so it tests ERA5 and the events, but no edge.
