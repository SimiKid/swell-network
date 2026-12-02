# Swell events

Years: 2005 to 2025, 30680 time steps of 6 h, 4136 nodes.

## Rule

- Threshold: 95th percentile of the swell height `shts`, per node and calendar month, over all years.
- Exceedance: swell height above the threshold of its month and mean swell period `mpts` of at least 10 s.
- Episode: exceedances with at most 4 time steps (24 h) without exceedance between them.
- Event: the time step with the largest swell height in each episode.

## Counts

- Events: 1,422,891.
- Events per node and year: median 15.3, middle half 11.4 to 21.3, min 0.0, max 35.9.
- Nodes without any event: 66.
- Nodes with fewer than 2 events per year: 168.
- Episode length: median 18 h, 90th percentile 48 h, longest 468 h.
- Episodes of a single exceeding time step: 26%.
- At the event peak: swell height median 4.44 m, mean swell period median 12.2 s.
- Peak wave period `pp1d` at the event peak (96.1% of the events; the file for 2025 does not have it): median 14.0 s, 95th percentile 17.1 s, 99th percentile 18.1 s. At 20 s or more: 0.03% of the events.
- The mean swell period of the same events has a median of 12.2 s and a largest value of 18.1 s. The peak period is the longer one at 95.8% of the events, by 12% in the median.
- Group speed at the median peak period: 942 km per day. At the median mean period: 823 km per day. Swell energy travels at the first.

| Region | Nodes | Events per node and year (median) | Without events | Fewer than 2 per year |
|---|---|---|---|---|
| open Pacific | 3733 | 15.2 | 8 | 64 |
| marginal sea | 206 | 2.4 | 56 | 99 |
| Indian Ocean sector | 197 | 29.8 | 2 | 5 |

| Latitude band | Nodes | Events per node and year (median) | Fewer than 2 per year |
|---|---|---|---|
| 20 N to 60 N | 1042 | 15.2 | 22 |
| 20 S to 20 N | 1538 | 11.1 | 141 |
| 60 S to 20 S | 1556 | 23.3 | 5 |

## Events per calendar month

Share of the events of each hemisphere. Northern nodes lie north of the equator, southern nodes on it or south of it. (The latitude bands of the link step are a different division, at 20 N and 20 S.) An even spread would be 8.3% per month.

| Month | Northern nodes | Southern nodes |
|---|---|---|
| 1 | 12.7% | 7.9% |
| 2 | 10.9% | 7.5% |
| 3 | 11.1% | 8.6% |
| 4 | 9.2% | 8.6% |
| 5 | 6.1% | 8.9% |
| 6 | 4.2% | 8.5% |
| 7 | 3.2% | 8.7% |
| 8 | 4.1% | 8.5% |
| 9 | 6.9% | 8.3% |
| 10 | 9.5% | 8.7% |
| 11 | 10.3% | 7.9% |
| 12 | 11.8% | 7.7% |

## Events per year

| Year | Events |
|---|---|
| 2005 | 64,783 |
| 2006 | 71,220 |
| 2007 | 61,247 |
| 2008 | 66,276 |
| 2009 | 69,116 |
| 2010 | 79,145 |
| 2011 | 75,629 |
| 2012 | 64,797 |
| 2013 | 63,006 |
| 2014 | 66,258 |
| 2015 | 78,631 |
| 2016 | 84,002 |
| 2017 | 69,151 |
| 2018 | 71,226 |
| 2019 | 74,099 |
| 2020 | 61,278 |
| 2021 | 63,846 |
| 2022 | 63,113 |
| 2023 | 64,703 |
| 2024 | 56,400 |
| 2025 | 54,965 |

## Sensitivity to the constants

The row in bold is the rule used. Fewer than 2 per year means fewer than 42 events in 21 years. Single step is the share of episodes that last one time step.

| Percentile | Period (s) | Gap bridged (h) | Events | Per node and year (median) | Nodes without events | Nodes with fewer than 2 per year | Single step |
|---|---|---|---|---|---|---|---|
| 90 | 8 | 24 | 2,570,296 | 27.6 | 20 | 72 | 20% |
| 90 | 10 | 24 | 2,124,125 | 23.4 | 66 | 154 | 20% |
| 90 | 12 | 24 | 1,213,239 | 12.3 | 107 | 573 | 23% |
| 95 | 8 | 24 | 1,675,402 | 17.5 | 22 | 79 | 27% |
| **95** | **10** | **24** | **1,422,891** | **15.3** | **66** | **168** | **26%** |
| 95 | 10 | 0 | 1,706,756 | 18.0 | 66 | 155 | 35% |
| 95 | 12 | 24 | 891,363 | 9.0 | 109 | 617 | 28% |
| 97.5 | 8 | 24 | 1,030,813 | 10.6 | 23 | 87 | 33% |
| 97.5 | 10 | 24 | 895,704 | 9.4 | 68 | 212 | 33% |
| 97.5 | 12 | 24 | 609,789 | 6.1 | 114 | 725 | 34% |

## Alternative thresholds

Northern events cluster in winter, because in the northern summer the largest swell at a node often has a period below 10 s. Two other thresholds were tested to see whether they remove this clustering. They are not used. An even spread would be 8.3% per month. The Hawaii node is node 948; south means a swell direction between 90 and 270 degrees.

| Rule | Events | Northern events in January | Northern events in July | Nodes with fewer than 2 per year | Hawaii events June to August | of these from the south |
|---|---|---|---|---|---|---|
| used: 95th percentile of all heights | 1,422,891 | 12.7% | 3.2% | 168 | 11 | 18% |
| B: 95th percentile of the long-period heights | 939,153 | 16.8% | 2.7% | 497 | 5 | 20% |
| C: 5% of all time steps, chosen among long-period heights | 1,558,970 | 11.2% | 5.0% | 133 | 19 | 21% |

Neither alternative removes the clustering. In July, 981 of the 1738 northern nodes have long-period swell (at least 10 s) at fewer than 5% of the time steps, against 128 in January. The median share is 4% in July and 55% in January. So no threshold can give July as many events as January while the period limit holds.
