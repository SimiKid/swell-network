# Extension: the direction filter for the far-source candidates

Status: an extension. It uses the candidates of `ext_far_sources.md` and the three single swells per cell of ERA5. The method is explained in `src/partitions.py`.

## Rule

- An arrival comes from the side of a source when the swell of the arrival lies within 45 degrees of the bearing to the source, the tolerance of the network.
- The swell of the arrival is the one of the three whose mean period is closest to the peak wave period.
- A candidate passes when this holds for more than 50% of the arrivals that it counted.
- Swells below 0.1 m do not count.

## Candidates that remain

Far means 5,000 km or more. Across means on the other side of the equator.

| Target | Candidates | Far | Across | After the filter | Far | Across |
|---|---|---|---|---|---|---|
| California | 987 | 647 | 532 | 944 | 606 | 492 |
| Hawaii, north side | 399 | 49 | 1 | 365 | 48 | 0 |
| Hawaii, south side | 855 | 432 | 508 | 853 | 431 | 507 |
| eastern Australia | 108 | 2 | 2 | 91 | 0 | 0 |
| central Chile | 604 | 266 | 25 | 578 | 242 | 8 |

## The filter against ordinary times

The share at any time covers all time steps in the calendar months of the arrivals, 2005 to 2024. The filter is a test only where the two shares differ. The last column counts the candidates that would pass with the share at any time. Groups of fewer than 10 candidates are left out.

| Target | Candidates | Number | Share at their arrivals (median) | Share at any time (median) | Pass | Would pass at any time |
|---|---|---|---|---|---|---|
| California | across the equator | 532 | 69% | 52% | 492 | 391 |
| California | own hemisphere | 455 | 85% | 52% | 452 | 338 |
| Hawaii, north side | own hemisphere | 398 | 92% | 55% | 365 | 273 |
| Hawaii, south side | across the equator | 508 | 80% | 23% | 507 | 0 |
| Hawaii, south side | own hemisphere | 347 | 90% | 45% | 346 | 0 |
| eastern Australia | own hemisphere | 106 | 93% | 43% | 91 | 4 |
| central Chile | across the equator | 25 | 48% | 38% | 8 | 0 |
| central Chile | own hemisphere | 579 | 84% | 68% | 570 | 552 |

## The rule that was agreed on first: any of the three swells

This rule removes almost nothing, and it is no test: a swell from the side of the source is there almost all the time, with or without an arrival. The filter above replaces it for this reason, after the result was seen.

| Target | Candidates | Number | Share at their arrivals (median) | Share at any time (median) | Pass | Would pass at any time |
|---|---|---|---|---|---|---|
| California | across the equator | 532 | 96% | 98% | 532 | 532 |
| California | own hemisphere | 455 | 100% | 94% | 455 | 455 |
| Hawaii, north side | own hemisphere | 398 | 99% | 93% | 395 | 395 |
| Hawaii, south side | across the equator | 508 | 90% | 92% | 508 | 508 |
| Hawaii, south side | own hemisphere | 347 | 98% | 93% | 346 | 346 |
| eastern Australia | own hemisphere | 106 | 100% | 94% | 105 | 106 |
| central Chile | across the equator | 25 | 79% | 76% | 25 | 25 |
| central Chile | own hemisphere | 579 | 100% | 98% | 579 | 579 |

## The highest swell

How often the highest of the three swells comes from the side of the source. For the candidates across the equator it seldom does. The mean direction of all swell follows the highest one, so it could not show them.

| Target | Candidates | Number | Share at their arrivals (median) | Share at any time (median) | Pass | Would pass at any time |
|---|---|---|---|---|---|---|
| California | across the equator | 532 | 7% | 13% | 0 | 0 |
| California | own hemisphere | 455 | 94% | 90% | 404 | 404 |
| Hawaii, north side | own hemisphere | 398 | 54% | 52% | 259 | 231 |
| Hawaii, south side | across the equator | 508 | 5% | 7% | 0 | 0 |
| Hawaii, south side | own hemisphere | 347 | 38% | 36% | 60 | 0 |
| eastern Australia | own hemisphere | 106 | 74% | 52% | 91 | 70 |
| central Chile | across the equator | 25 | 0% | 5% | 0 | 0 |
| central Chile | own hemisphere | 579 | 99% | 96% | 569 | 567 |

## Other constants

Candidates that pass the filter, in brackets those across the equator. One constant is changed at a time.

| Tolerance | Share of the arrivals | Lowest swell | California | Hawaii, north side | Hawaii, south side | eastern Australia | central Chile |
|---|---|---|---|---|---|---|---|
| 45 degrees | 0.50 | 0.1 m | 944 (492) | 365 (0) | 853 (507) | 91 (0) | 578 (8) |
| 30 degrees | 0.50 | 0.1 m | 897 (453) | 353 (0) | 828 (486) | 86 (0) | 552 (8) |
| 60 degrees | 0.50 | 0.1 m | 948 (495) | 366 (0) | 853 (507) | 93 (0) | 588 (15) |
| 45 degrees | 0.67 | 0.1 m | 763 (320) | 365 (0) | 842 (496) | 89 (0) | 567 (1) |
| 45 degrees | 0.50 | 0.25 m | 942 (492) | 366 (0) | 853 (507) | 91 (0) | 574 (5) |
| 45 degrees | 0.50 | 0.5 m | 928 (480) | 366 (0) | 852 (506) | 93 (0) | 569 (1) |

## The season with the candidates that remain

Share of the supply from across the equator, as in `ext_far_slices.md`.

| Target | Candidates | October to March | April to September |
|---|---|---|---|
| California | all | 28.1% | 56.4% |
| California | after the direction filter | 26.0% | 54.9% |
| Hawaii, south side | all | 28.8% | 69.5% |
| Hawaii, south side | after the direction filter | 28.8% | 69.5% |

## Limits

- The filter gives the side from which the swell came and not the distance. All nodes on one side of a coast pass or fail together, so it does not tell a source from its neighbours or from a nearer node on the same path.
- The three swells of ERA5 come from a model that splits the wave spectrum. The split can cut one swell into two or join two into one.
- The mean period of a swell is shorter than its peak period. The swell of the arrival is the closest one, not an exact match.
- The candidates stay beside the network and are not edges. The event rule of the network is not changed.
