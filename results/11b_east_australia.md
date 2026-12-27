# Why eastern Australia has so few sources

Step 11b. The coast node off Sydney has few sources. This step follows the nodes along the coast and across the Tasman Sea and tests two explanations: local storms and the exposure of a node to the swell of the storm belt. The method is described in the docstring of `pipeline/11b_east_australia.py`.

## Main numbers

- The coast node 3001 at 34 S 152 E has 23 sources. Along 34 S from 160 E to 172 E the nodes have 170 to 230.
- Local events: 66% at the coast node and 53% to 57% at those offshore nodes, against 17% at Hawaii (`results/ext_wind_sea.md`). Local storms are common over the whole Tasman Sea. The share falls slightly away from the coast while the sources grow tenfold, so local storms alone cannot explain the gap. Over the nodes of the lines the rank correlation with the number of sources is -0.60 (p 5.3e-05) for the local share and +0.85 (p 5.5e-12) for the share of swell from the south-west (39 nodes).
- Swell from the south-west: 0% of the events at the coast node, 57% to 79% offshore. Over the 340 tested nodes of the region the rank correlation of this share with the number of sources is +0.32 (p 1.9e-09), and that of the number of events +0.02 (p 0.7).
- The open ocean within reach does not differ as much: 477 nodes (231 south of 40 S) at the coast node against 664 to 744 (233 to 296) offshore. Paths to the coast are open, but the swell on them seldom gives events at the coast.
- The links are lost mostly at the significance test: 71 significant links at the coast node, against 295 to 366 offshore. The filters take a larger part as well: 32% of the significant links pass them at the coast node, against 58% to 66% offshore.

## The nodes of the lines

| Node | Position | Line | Events | Local events | Swell from SW | from S | from E and SE | Open ocean within 4,000 km | of it south of 40 S | Significant links | + speed | + land | Sources (+ direction) | Sources south of 40 S |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2719 | 26 S 154 E | coast | 170 | 52% | 0% | 40% | 59% | 567 | 157 | 76 | 62 | 58 | 43 | 0 |
| 2787 | 28 S 154 E | coast | 191 | 60% | 0% | 46% | 54% | 567 | 179 | 78 | 64 | 61 | 45 | 6 |
| 2855 | 30 S 154 E | coast | 256 | 56% | 0% | 70% | 30% | 569 | 201 | 83 | 59 | 54 | 40 | 20 |
| 2926 | 32 S 154 E | coast | 314 | 60% | 4% | 76% | 19% | 578 | 239 | 107 | 85 | 64 | 49 | 35 |
| 3080 | 36 S 150 E | coast | 75 | 56% | 0% | 16% | 84% | 411 | 220 | 35 | 34 | 33 | 25 | 3 |
| 3160 | 38 S 150 E | coast | 194 | 65% | 5% | 55% | 38% | 459 | 250 | 64 | 54 | 39 | 20 | 20 |
| 3322 | 42 S 150 E | coast | 433 | 54% | 66% | 17% | 8% | 510 | 317 | 237 | 185 | 126 | 109 | 109 |
| 3403 | 44 S 146 E | coast | 528 | 63% | 67% | 1% | 0% | 485 | 383 | 207 | 146 | 144 | 123 | 120 |
| 3001 | 34 S 152 E | coast, offshore 34 S | 258 | 66% | 0% | 70% | 29% | 477 | 231 | 71 | 52 | 48 | 23 | 15 |
| 3240 | 40 S 146 E | coast, offshore 40 S | 235 | 69% | 13% | 0% | 1% | 194 | 112 | 154 | 109 | 88 | 83 | 70 |
| 3002 | 34 S 154 E | offshore 34 S | 341 | 63% | 29% | 55% | 14% | 571 | 256 | 112 | 89 | 63 | 43 | 36 |
| 3003 | 34 S 156 E | offshore 34 S | 372 | 64% | 51% | 37% | 9% | 610 | 276 | 170 | 145 | 100 | 86 | 78 |
| 3004 | 34 S 158 E | offshore 34 S | 394 | 62% | 56% | 32% | 7% | 637 | 285 | 214 | 193 | 134 | 119 | 109 |
| 3005 | 34 S 160 E | offshore 34 S | 401 | 57% | 57% | 29% | 6% | 664 | 293 | 295 | 265 | 191 | 170 | 159 |
| 3006 | 34 S 162 E | offshore 34 S | 403 | 56% | 66% | 21% | 6% | 685 | 296 | 321 | 288 | 233 | 205 | 192 |
| 3007 | 34 S 164 E | offshore 34 S | 411 | 57% | 68% | 16% | 8% | 695 | 291 | 323 | 279 | 228 | 202 | 186 |
| 3008 | 34 S 166 E | offshore 34 S | 416 | 53% | 70% | 15% | 6% | 699 | 278 | 346 | 299 | 250 | 227 | 207 |
| 3009 | 34 S 168 E | offshore 34 S | 419 | 56% | 72% | 12% | 6% | 726 | 276 | 358 | 307 | 260 | 230 | 205 |
| 3010 | 34 S 170 E | offshore 34 S | 411 | 55% | 77% | 9% | 5% | 727 | 241 | 361 | 307 | 244 | 224 | 195 |
| 3011 | 34 S 172 E | offshore 34 S | 420 | 56% | 79% | 4% | 5% | 744 | 233 | 366 | 310 | 243 | 225 | 193 |
| 3012 | 34 S 174 E | offshore 34 S | 261 | 58% | 3% | 0% | 38% | 751 | 225 | 206 | 173 | 157 | 122 | 50 |
| 3013 | 34 S 176 E | offshore 34 S | 210 | 59% | 0% | 0% | 55% | 713 | 171 | 107 | 87 | 86 | 63 | 0 |
| 3014 | 34 S 178 E | offshore 34 S | 216 | 60% | 1% | 15% | 51% | 805 | 250 | 119 | 91 | 86 | 60 | 6 |
| 3015 | 34 S 180 E | offshore 34 S | 314 | 61% | 6% | 43% | 28% | 864 | 302 | 190 | 144 | 110 | 65 | 27 |
| 3241 | 40 S 150 E | offshore 40 S | 248 | 60% | 14% | 52% | 24% | 442 | 240 | 117 | 88 | 43 | 23 | 23 |
| 3242 | 40 S 152 E | offshore 40 S | 403 | 61% | 60% | 21% | 6% | 517 | 287 | 229 | 193 | 112 | 96 | 96 |
| 3243 | 40 S 154 E | offshore 40 S | 455 | 59% | 68% | 10% | 4% | 561 | 314 | 257 | 204 | 145 | 124 | 124 |
| 3244 | 40 S 156 E | offshore 40 S | 447 | 55% | 76% | 6% | 2% | 583 | 325 | 279 | 225 | 174 | 150 | 150 |
| 3245 | 40 S 158 E | offshore 40 S | 474 | 53% | 75% | 7% | 2% | 599 | 332 | 299 | 248 | 197 | 169 | 169 |
| 3246 | 40 S 160 E | offshore 40 S | 465 | 55% | 75% | 6% | 2% | 596 | 324 | 296 | 239 | 198 | 173 | 173 |
| 3247 | 40 S 162 E | offshore 40 S | 464 | 54% | 74% | 6% | 2% | 612 | 335 | 308 | 246 | 216 | 188 | 188 |
| 3248 | 40 S 164 E | offshore 40 S | 467 | 51% | 75% | 5% | 2% | 610 | 327 | 312 | 259 | 232 | 205 | 202 |
| 3249 | 40 S 166 E | offshore 40 S | 475 | 52% | 76% | 2% | 3% | 621 | 338 | 329 | 265 | 233 | 210 | 206 |
| 3250 | 40 S 168 E | offshore 40 S | 482 | 52% | 77% | 1% | 3% | 610 | 330 | 336 | 277 | 241 | 225 | 220 |
| 3251 | 40 S 170 E | offshore 40 S | 495 | 55% | 75% | 1% | 2% | 581 | 318 | 350 | 289 | 239 | 222 | 216 |
| 3252 | 40 S 172 E | offshore 40 S | 465 | 56% | 60% | 1% | 0% | 603 | 370 | 359 | 297 | 219 | 211 | 200 |
| 3253 | 40 S 174 E | offshore 40 S | 372 | 58% | 8% | 0% | 0% | 456 | 294 | 236 | 198 | 122 | 114 | 90 |
| 3254 | 40 S 178 E | offshore 40 S | 410 | 53% | 5% | 72% | 21% | 600 | 364 | 263 | 207 | 125 | 100 | 99 |
| 3255 | 40 S 180 E | offshore 40 S | 442 | 52% | 48% | 32% | 11% | 739 | 394 | 297 | 228 | 151 | 128 | 128 |

Local events: share of the events with a storm at the node in the 48 hours before the peak. Swell direction: sector of `mdts` at the peak of the event, the direction the swell comes from. Open ocean: tested nodes whose path to the node passes the land filter of step 6.

## Limits

- The shadow is read from the direction at the node, not traced along the paths. ERA5 has a 2 degree grid, which is coarse next to Tasmania and Bass Strait.
- The lines are chosen by hand. The correlations over the region use all tested nodes there, but neighbouring nodes are not independent, so the p-values are too small.
- The direction sectors use the mean swell direction. Two swells from different directions at the same time are mixed into one.
