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

## Limits

- The two targets and the two expectations come from steps 16 and 18, which used the same 20 years. This step is a second measure on the same years, not new years.
- The direction at the target says from which side the swell arrives. It does not say where the swell was made, and half a compass is a coarse split.
- The split into single swells is made by the wave model of ERA5. A swell with a mean period below the limit does not count, even if part of its energy has a longer period.
- The slope is a straight line through 20 years. It does not show that the change grows with the strength of El Niño.
- 20 years are few. The runs without 2015/16 and 2023/24 show how much the result rests on them.
