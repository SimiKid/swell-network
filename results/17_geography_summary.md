# A network drawn from the map alone

Hypothesis: the map and the position of the storm belts are enough to find the sources of a coast. If that is true, the sources can be named for a time without wave data. It is tested today, where the real network is known.

An edge from A to B is drawn when four rules hold: the path is open water (the land filter of the network) and at most 5,000 km long, A lies more than 30 degrees from the equator, B lies nearer to the equator than A, and B lies further east than A. No event, no wave height and no direction of a swell is used.

The test is not blind. The rules were written with the real network in mind, and a first trial had shown the outcome before this step was written. This favours the rules.

Found: share of the real edges or sources that the rules name. Right: share of the named ones that are real.

## The four coasts and the whole network

| | Real sources | Named by the rules | Found | Right | Found (strict network) | Right (strict network) |
|---|---|---|---|---|---|---|
| Hawaii (north shore) | 247 | 306 | 66% | 53% | 67% | 44% |
| California | 275 | 296 | 71% | 66% | 82% | 56% |
| central Chile | 405 | 365 | 87% | 96% | 92% | 87% |
| eastern Australia | 23 | 54 | 17% | 7% | 33% | 7% |
| all edges | 1,277,739 | 658,259 | 37% | 71% | 39% | 53% |

## What every rule adds

A pair of tested nodes drawn at random is an edge in 8.1% of the cases.

| Rules | Edges | Found | Right | Hawaii (north shore): found, right | California: found, right | central Chile: found, right | eastern Australia: found, right |
|---|---|---|---|---|---|---|---|
| open water | 4,691,566 | 83% | 22% | 99%, 16% | 100%, 29% | 95%, 48% | 100%, 4% |
| + storm belt | 1,960,403 | 54% | 35% | 72%, 33% | 94%, 67% | 94%, 89% | 100%, 7% |
| + towards the equator | 1,335,858 | 44% | 42% | 72%, 33% | 71%, 66% | 87%, 95% | 100%, 8% |
| + towards the east | 658,259 | 37% | 71% | 66%, 53% | 71%, 66% | 87%, 96% | 17%, 7% |

## Other numbers in the rules

The rules above use 5,000 km and 30 degrees. One number is changed at a time.

| Rules | Edges | Found | Right | Hawaii (north shore): found, right | California: found, right | central Chile: found, right | eastern Australia: found, right |
|---|---|---|---|---|---|---|---|
| as above | 658,259 | 37% | 71% | 66%, 53% | 71%, 66% | 87%, 96% | 17%, 7% |
| at most 3,000 km | 264,757 | 18% | 86% | 36%, 97% | 51%, 94% | 42%, 100% | 17%, 8% |
| at most 4,000 km | 443,165 | 28% | 81% | 64%, 79% | 67%, 83% | 68%, 100% | 17%, 7% |
| at most 6,000 km | 894,804 | 43% | 62% | 66%, 45% | 71%, 53% | 92%, 83% | 17%, 7% |
| at most 7,000 km | 1,155,290 | 47% | 52% | 66%, 38% | 71%, 47% | 92%, 69% | 17%, 7% |
| storm belt from 20 degrees | 876,172 | 46% | 67% | 89%, 55% | 71%, 66% | 87%, 96% | 17%, 7% |
| storm belt from 25 degrees | 789,771 | 43% | 69% | 88%, 58% | 71%, 66% | 87%, 96% | 17%, 7% |
| storm belt from 35 degrees | 570,357 | 32% | 71% | 51%, 48% | 71%, 66% | 87%, 96% | 17%, 7% |
| storm belt from 40 degrees | 446,511 | 24% | 69% | 28%, 38% | 53%, 61% | 69%, 99% | 9%, 4% |

## Reading

- Buoys: 35 named edges join the nodes of two buoys, and 33 of them point the way the buoys show.
- Nodes: the rank correlation of the out-degree with the real one is 0.59, and that of the in-degree 0.59, over the 3,968 tested nodes.
- The rules give the side from which a coast is fed. They cannot tell how strongly, how often, after how many days or in which season, because an edge without data has no weight and no delay.
- California: 79 of the 79 missed sources lie on the latitude of the coast or nearer to the equator, which the third rule excludes. The great circle from there bends towards the pole first, so swell can still arrive from the west.
- Eastern Australia: of the 23 real sources 19 lie on the longitude of the coast or east of it, on the side that the fourth rule excludes. The rules name cells to the south-west instead, from which the way is open and little swell arrives (`results/11b_east_australia.md`).
- The storm belt is an assumption. Moving its edge from 30 to 25 or 35 degrees keeps 83% and 87% of the edges (shared edges over the edges of either version).

## One million years ago

- The map would be nearly the same. Plates separate at rates from less than 2.5 cm to more than 15 cm per year (Kious and Tilling 1996, This Dynamic Earth, U.S. Geological Survey, https://pubs.usgs.gov/gip/dynamic/understanding.html), which is about 25 to 150 km in a million years. A cell of the grid is about 220 km wide at the equator.
- The rules read nothing but the map and two numbers, so they would draw nearly the network of today. This is not a result about that time. It follows from the rules.
- What may have been different, the position and the strength of the storm belts, enters as an assumption. No record of waves exists that could test it.
