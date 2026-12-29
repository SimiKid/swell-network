# El Niño in depth: how much swell arrives from the north and from the south

Question: does El Niño shift where swell arrives, and through which sources? Steps 16 and 18 answer with the network. This step answers with a second measure that does not use the network: the energy of the single swells of ERA5 at the nodes of the two targets, split by the half of the compass that the swell comes from.

Targets, as in step 18: the tested nodes of the tropics (20 S to 20 N) from 180 to 240 E (628 nodes, centre) and from 240 E (407 nodes, far east). For every node and time step the energy (height squared, m^2) of the single swells with a mean period of at least 10 s is summed for the swells from the northern half of the compass (270 over 0 to 90 degrees) and from the southern half. Each number is the mean over the nodes of the target and the 1,460 to 1,464 time steps of a year from July to June. The four series are correlated with the RONI of November to January. Methods: `src/partitions.py` and `src/elnino.py`.

## What is different from step 18

- The energy measures how much swell arrives. The in-strength measures how reliably events follow each other.
- The direction is taken at the target. Step 18 takes the place where an edge starts.
- All time steps count, not only the events.

## The rule, fixed before the first run

Step 18 gives two expectations: the energy from the north into the centre rises with the index, and the energy from the south into the far east falls with it. They count as confirmed when both series have the expected sign and a p-value of 0.05 or less after adjustment over these two series. The other two series, the runs without single years and the other period limits are reported and do not decide.

- p-values: two-sided, from 9,999 shuffles of the years, the same shuffles for all series of a run. Adjusted with Benjamini and Hochberg over the two expected series. Seed 20261208.

## Verdict

**By the rule the two expectations are not confirmed.**

- **Tropics, centre (180 to 240 E):** with a higher index the swell energy rises (+0.1257 m^2 per unit of RONI). The energy from the north has r +0.84 (expected sign: yes), p at most 0.0001, adjusted p 0.0002. It gives 65% of the change against 47% of the usual energy.
- **Tropics, far east (from 240 E):** with a higher index the swell energy rises (+0.0195 m^2 per unit of RONI). The energy from the south has r -0.19 (expected sign: yes), p 0.4167, adjusted p 0.4167. It gives -119% of the change against 78% of the usual energy.

The rule asks for both. On its own the expectation for the centre is met, and the one for the far east is not.

The share of the change is the slope of the half divided by the sum of the two slopes of the target. The usual share is the mean energy of the half divided by that of the target. A share above 100% or below 0% means that the two halves change in opposite directions.

## The four series

| Target | Swell | Role | Mean energy (m^2) | Usual share | r with the RONI | p | Adjusted p | Change per unit of RONI | Share of the change |
|---|---|---|---|---|---|---|---|---|---|
| centre | from the north | tested | 0.7629 | 47% | +0.84 | at most 0.0001 | 0.0002 | +0.0812 | 65% |
| centre | from the south | description | 0.8588 | 53% | +0.56 | 0.0087 |  | +0.0445 | 35% |
| far east | from the north | description | 0.4674 | 22% | +0.59 | 0.0061 |  | +0.0426 | 219% |
| far east | from the south | tested | 1.6874 | 78% | -0.19 | 0.4167 | 0.4167 | -0.0231 | -119% |

## Without 2015/16 and 2023/24

The same runs as in steps 16 and 18. Each cell holds the correlation and, in brackets, the p-value adjusted over the two expected series.

| Series | All 20 years | Without 2015/16 | Without 2023/24 | Without 2015/16 and 2023/24 |
|---|---|---|---|---|
| centre from the north | +0.84 (0.0002) | +0.77 (0.0006) | +0.84 (0.0002) | +0.74 (0.0012) |
| far east from the south | -0.19 (0.4167) | -0.29 (0.2346) | -0.13 (0.5870) | -0.23 (0.3641) |

## Other period limits

The limit of 10 s is that of the event rule. A limit of 0 s counts all swell.

| Series | 10 s | 0 s | 8 s | 12 s |
|---|---|---|---|---|
| centre from the north | +0.84 (0.0002) | +0.81 (0.0002) | +0.85 (0.0002) | +0.76 (0.0006) |
| far east from the south | -0.19 (0.4167) | -0.09 (0.7029) | -0.13 (0.5802) | -0.20 (0.3964) |

## Checks, added after the first run

The checks do not change the rule or the verdict. A cell holds the correlation and, in brackets, its p-value from shuffling the years. These p-values are not adjusted.

### Is the direction read the right way?

Mean energy per calendar month in m^2, swells with a mean period of at least 10 s, 2005 to 2025. Storms are strongest in the winter of their hemisphere. Swell from the north must therefore peak around December to February, and swell from the south around June to August.

| Target | Swell | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| centre | from the north | 1.99 | 1.60 | 1.20 | 0.60 | 0.19 | 0.07 | 0.05 | 0.06 | 0.18 | 0.62 | 1.05 | 1.60 |
| centre | from the south | 0.35 | 0.51 | 0.76 | 1.03 | 1.26 | 1.35 | 1.23 | 1.03 | 1.00 | 0.83 | 0.54 | 0.39 |
| far east | from the north | 1.23 | 0.90 | 0.76 | 0.44 | 0.12 | 0.04 | 0.02 | 0.02 | 0.09 | 0.40 | 0.62 | 0.98 |
| far east | from the south | 0.74 | 1.05 | 1.66 | 2.05 | 2.46 | 2.36 | 2.22 | 2.01 | 1.95 | 1.65 | 1.24 | 0.76 |

### Trend, alignment, single years and season

The correlation with the calendar year is +0.01 for the index, +0.02 for the centre from the north and +0.04 for the far east from the south. If the years were not lined up with the index, the correlation with the index of the year before or after would be the larger one.

| Check | centre from the north | far east from the south |
|---|---|---|
| Straight line over the years removed from both | +0.84 (at most 0.0001) | -0.19 (0.4099) |
| Changes from one year to the next | +0.86 (at most 0.0001) | -0.25 (0.3022) |
| Ranks in place of values | +0.81 (at most 0.0001) | -0.25 (0.2803) |
| Without the 3 years with a RONI of 1.4 or more | +0.61 (0.0089) | -0.11 (0.6834) |
| With the ONI in place of the RONI | +0.83 (at most 0.0001) | -0.20 (0.3862) |
| With the index of the year before | -0.02 (0.9332) | -0.09 (0.7180) |
| With the index of the year after | +0.02 (0.9376) | +0.18 (0.4405) |
| October to March only | +0.85 (at most 0.0001) | -0.25 (0.2896) |
| April to September only | +0.49 (0.0298) | -0.06 (0.7890) |
| Every year left out in turn, smallest to largest | +0.77 to +0.89 | -0.31 to -0.09 |

### One side, or all swell?

An expectation names one half of the compass. This table shows whether the whole swell energy of the target changes with the index, and whether the share of the expected half in it changes.

| Target | Whole energy against the index | Expected half | Its usual share | Its share against the index |
|---|---|---|---|---|
| centre | +0.82 (at most 0.0001) | from the north | 47% | +0.45 (0.0495) |
| far east | +0.14 (0.5438) | from the south | 78% | -0.59 (0.0056) |

Energy per compass sector of 45 degrees, by the direction that the swell comes from: the mean in m^2, the share of the target, the correlation with the RONI and the change per unit of RONI. No test.

| Sector (degrees) | Centre: mean | Share | r | Change | Far east: mean | Share | r | Change |
|---|---|---|---|---|---|---|---|---|
| 0 to 45 | 0.082 | 5% | +0.16 | +0.0031 | 0.007 | 0% | +0.40 | +0.0014 |
| 45 to 90 | 0.016 | 1% | +0.63 | +0.0052 | 0.004 | 0% | +0.12 | +0.0002 |
| 90 to 135 | 0.021 | 1% | +0.40 | +0.0028 | 0.004 | 0% | -0.03 | -0.0001 |
| 135 to 180 | 0.162 | 10% | +0.16 | +0.0052 | 0.074 | 3% | +0.04 | +0.0010 |
| 180 to 225 | 0.660 | 41% | +0.51 | +0.0323 | 1.568 | 73% | -0.29 | -0.0331 |
| 225 to 270 | 0.016 | 1% | +0.56 | +0.0042 | 0.042 | 2% | +0.65 | +0.0091 |
| 270 to 315 | 0.086 | 5% | +0.52 | +0.0104 | 0.169 | 8% | +0.70 | +0.0282 |
| 315 to 360 | 0.579 | 36% | +0.79 | +0.0625 | 0.287 | 13% | +0.29 | +0.0129 |

### A buoy inside a target

The NDBC buoys of the project that lie inside a target. A buoy measures the waves itself, so it does not depend on ERA5. The energy is the wave height squared in the hours with a dominant period of at least 10 s, and 0 in the other hours. The height includes the wind sea, and the direction is that of the dominant waves, so the split by direction is coarser than that of ERA5. A buoy has gaps: the value of a year is the mean of the differences to the usual value of each calendar month, and a year needs 9 months with at least 240 valid hours.

| Station | Position | Target | Waves | Years | r with the RONI |
|---|---|---|---|---|---|
| 51004 | 17.5 N, 207.8 E | centre | all directions | 17 | +0.80 (at most 0.0001) |
| 51004 | 17.5 N, 207.8 E | centre | from the north | 14 | +0.68 (0.0091) |
| 51004 | 17.5 N, 207.8 E | centre | from the south | 14 | +0.82 (0.0005) |

## Limits

- The checks were added after the first run. They describe the result and are no further tests of the rule.
- The two targets and the two expectations come from steps 16 and 18, which used the same 20 years. This step is a second measure on the same years, not new years.
- The direction at the target says from which side the swell arrives. It does not say where the swell was made, and half a compass is a coarse split.
- The split into single swells is made by the wave model of ERA5. A swell with a mean period below the limit does not count, even if part of its energy has a longer period.
- The slope is a straight line through 20 years. It does not show that the change grows with the strength of El Niño.
- 20 years are few. The runs without 2015/16 and 2023/24 show how much the result rests on them.
