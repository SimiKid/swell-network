# The network in time slices

The edges of step 6 stay fixed. The link measure of every edge is counted again from the events of each slice, and differences are tested by shuffling whole years (`src/slices.py`). Over all quarters the counts give back the link measure of the network (largest difference 3.0e-08 over 1,277,739 edges).

## Years

A year runs from July to June. The data covers 20 of them, 2005/06 to 2024/25. The state comes from the RONI of NOAA and is that of the season November to January. The ONI is the older index, used as a check.

| State | RONI (used) | ONI (check) |
|---|---|---|
| El Niño | 6: 2006/07, 2009/10, 2014/15, 2015/16, 2018/19, 2023/24 | 7: 2006/07, 2009/10, 2014/15, 2015/16, 2018/19, 2019/20, 2023/24 |
| neutral | 3: 2012/13, 2013/14, 2019/20 | 4: 2012/13, 2013/14, 2016/17, 2024/25 |
| La Niña | 11: 2005/06, 2007/08, 2008/09, 2010/11, 2011/12, 2016/17, 2017/18, 2020/21, 2021/22, 2022/23, 2024/25 | 9: 2005/06, 2007/08, 2008/09, 2010/11, 2011/12, 2017/18, 2020/21, 2021/22, 2022/23 |

## El Niño against La Niña, per coast

9,999 shuffles of the labels. The adjusted p-value covers the 32 tests of this table and the next one together (Benjamini and Hochberg). Bold: 0.05 or less. Events are the events at the coast, supply is the sum of the link measure over its sources, distance and bearing are means over the sources weighted by the link measure. A positive difference of the bearing is clockwise.

| Coast | Measure | El Niño | La Niña | Difference | p | Adjusted p |
|---|---|---|---|---|---|---|
| Hawaii (north shore) | events (per year) | 15.3 | 9.4 | +6.0 | 0.0068 | 0.054 |
| Hawaii (north shore) | supply (sum of q) | 57.3 | 51.1 | +6.3 | 0.2608 | 0.695 |
| Hawaii (north shore) | distance (km) | 1,972 | 1,928 | +43 | 0.4589 | 0.864 |
| Hawaii (north shore) | bearing (degrees) | 327 | 328 | -0 | 0.8909 | 0.950 |
| California | events (per year) | 17.2 | 16.2 | +1.0 | 0.7124 | 0.950 |
| California | supply (sum of q) | 62.3 | 57.0 | +5.4 | 0.4491 | 0.864 |
| California | distance (km) | 2,024 | 1,929 | +95 | 0.2252 | 0.655 |
| California | bearing (degrees) | 295 | 297 | -1 | 0.3684 | 0.786 |
| central Chile | events (per year) | 21.3 | 20.8 | +0.5 | 0.8500 | 0.950 |
| central Chile | supply (sum of q) | 92.8 | 95.5 | -2.6 | 0.7108 | 0.950 |
| central Chile | distance (km) | 2,473 | 2,493 | -20 | 0.7054 | 0.950 |
| central Chile | bearing (degrees) | 224 | 227 | -3 | 0.0275 | 0.110 |
| eastern Australia | events (per year) | 11.3 | 12.9 | -1.6 | 0.3172 | 0.781 |
| eastern Australia | supply (sum of q) | 5.0 | 4.0 | +1.1 | 0.0901 | 0.320 |
| eastern Australia | distance (km) | 679 | 683 | -4 | 0.8924 | 0.950 |
| eastern Australia | bearing (degrees) | 167 | 166 | +1 | 0.5703 | 0.950 |

## October to March against April to September, per coast

20 pairs of half years. In a shuffle the two halves of random years are swapped. The sources are compared only when both slices have at least 20 events at the coast. Events are per year at the rate of the half year.

| Coast | Measure | October to March | April to September | Difference | p | Adjusted p |
|---|---|---|---|---|---|---|
| Hawaii (north shore) | events (per year) | 16.6 | 6.4 | +10.2 | at most 0.0001 | **0.003** |
| Hawaii (north shore) | supply (sum of q) | 57.2 | 49.7 | +7.5 | 0.1416 | 0.453 |
| Hawaii (north shore) | distance (km) | 1,921 | 2,084 | -163 | 0.0096 | 0.059 |
| Hawaii (north shore) | bearing (degrees) | 327 | 327 | +0 | 0.8137 | 0.950 |
| California | events (per year) | 19.9 | 10.9 | +9.0 | 0.0003 | **0.005** |
| California | supply (sum of q) | 62.6 | 46.1 | +16.5 | 0.0110 | 0.059 |
| California | distance (km) | 1,947 | 1,957 | -10 | 0.8817 | 0.950 |
| California | bearing (degrees) | 296 | 297 | -1 | 0.3666 | 0.786 |
| central Chile | events (per year) | 20.8 | 20.3 | +0.5 | 0.8403 | 0.950 |
| central Chile | supply (sum of q) | 96.1 | 91.4 | +4.7 | 0.5236 | 0.931 |
| central Chile | distance (km) | 2,463 | 2,478 | -15 | 0.7747 | 0.950 |
| central Chile | bearing (degrees) | 225 | 227 | -2 | 0.0248 | 0.110 |
| eastern Australia | events (per year) | 9.7 | 15.0 | -5.3 | 0.0049 | 0.052 |
| eastern Australia | supply (sum of q) | 4.1 | 4.1 | -0.0 | 0.9500 | 0.950 |
| eastern Australia | distance (km) | 689 | 687 | +2 | 0.9428 | 0.950 |
| eastern Australia | bearing (degrees) | 167 | 167 | +0 | 0.9266 | 0.950 |

## Does the result depend on our choices?

Difference El Niño minus La Niña with its p-value (not adjusted), for the network and the RONI as above, for the strict network, and for the labels of the ONI.

| Coast | Measure | Network, RONI | Strict network, RONI | Network, ONI |
|---|---|---|---|---|
| Hawaii (north shore) | events | +6.0 (p 0.007) | +6.0 (p 0.007) | +5.5 (p 0.012) |
| Hawaii (north shore) | supply | +6.3 (p 0.261) | +4.9 (p 0.278) | +7.2 (p 0.196) |
| Hawaii (north shore) | distance | +43 (p 0.459) | +49 (p 0.442) | +51 (p 0.384) |
| Hawaii (north shore) | bearing | -0 (p 0.891) | -0 (p 0.784) | -1 (p 0.499) |
| California | events | +1.0 (p 0.712) | +1.0 (p 0.712) | +0.4 (p 0.869) |
| California | supply | +5.4 (p 0.449) | +3.3 (p 0.540) | +4.8 (p 0.496) |
| California | distance | +95 (p 0.225) | +73 (p 0.294) | +145 (p 0.059) |
| California | bearing | -1 (p 0.368) | -1 (p 0.345) | -2 (p 0.239) |
| central Chile | events | +0.5 (p 0.850) | +0.5 (p 0.850) | -1.0 (p 0.701) |
| central Chile | supply | -2.6 (p 0.711) | -0.6 (p 0.930) | -7.5 (p 0.284) |
| central Chile | distance | -20 (p 0.705) | -8 (p 0.887) | -52 (p 0.323) |
| central Chile | bearing | -3 (p 0.028) | -2 (p 0.029) | -2 (p 0.134) |
| eastern Australia | events | -1.6 (p 0.317) | -1.6 (p 0.317) | -1.7 (p 0.282) |
| eastern Australia | supply | +1.1 (p 0.090) | +0.8 (p 0.057) | +0.7 (p 0.244) |
| eastern Australia | distance | -4 (p 0.892) | +10 (p 0.554) | -11 (p 0.693) |
| eastern Australia | bearing | +1 (p 0.570) | +0 (p 0.888) | +2 (p 0.240) |

## Maps of all nodes, El Niño minus La Niña

999 shuffles. A node counts as changed when its own p-value is 0.05 or less. By chance about 5% of the nodes are, and more in some shuffles, because neighbouring nodes change together. The p-value of the map is the share of the shuffled maps with at least as many changed nodes.

| Map | Changed nodes | Shuffled maps, mean | Shuffled maps, 95th percentile | p of the map |
|---|---|---|---|---|
| out-strength (sources) | 10.1% | 5.0% | 10.5% | 0.062 |
| in-strength (sinks) | 12.2% | 5.0% | 8.9% | 0.007 |

Total strength of the nodes of a latitude band, El Niño over La Niña:

| Band | Out-strength | In-strength |
|---|---|---|
| north of 20 N | 1.12 | 1.07 |
| 20 S to 20 N | 1.02 | 1.00 |
| south of 20 S | 0.98 | 1.04 |

## Limits

- 6 El Niño and 11 La Niña years are few. A difference that is not significant can be real and too small for this number of years.
- The edges come from all years and all seasons. A source that matters only in one slice can be missing, because it was not significant over all events. The slices show how the known sources change.
- Northern events cluster in winter, so the edges of the northern coasts mostly describe winter swell, and their summer slice rests on few events.
- The thresholds of the events are per calendar month and not per year. A stormy year has more events.
- An event at the start of a slice can have its source event in the slice before. Delays are 14 days at most.
