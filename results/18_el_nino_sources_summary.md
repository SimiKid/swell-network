# El Niño in depth: through which sources the change comes

Question: does El Niño shift where swell arrives, and which source regions drive that shift? Step 16 covered the first half. This step covers the second: it splits the in-strength of two target regions by where their sources lie.

Targets, as in step 16: the tested nodes of the tropics (20 S to 20 N) from 180 to 240 E (628 nodes, centre) and from 240 E (407 nodes, far east). For each target and each of the 20 years from July to June, the in-strength is split by the band in which its edges start: north of 20 N, tropics, south of 20 S. Each number is the mean over the nodes of the target. The six series are correlated with the RONI of November to January. Methods: `src/elnino.py`.

## Wording

A source is the cell in which an edge starts. It is an upstream cell, and the swell can have been made further away. This summary therefore says through which source band a change comes. It does not say which region causes or drives it.

## What came before

This is not an independent test.

- The two target regions were chosen after seeing the map of step 16, because the correlation there has opposite signs in the two.
- An exploratory check on 7 December 2026, with temporary scripts that were not kept, pointed to northern sources for the centre and to southern sources for the far east.

This step describes the split and reproduces that check with code that is kept and tested.

## The rule, fixed before this run

The exploratory result counts as reproduced when the series from north of 20 N into the centre has a positive correlation with the index, and the series from south of 20 S into the far east a negative one, both with an adjusted p-value of 0.05 or less in the network, and both with the same sign in the strict network. The p-values of the strict network and the runs without single years are reported and do not decide.

- p-values: two-sided, from 9,999 shuffles of the years, the same shuffles for all six series of a run. Adjusted with Benjamini and Hochberg over the six. Seed 20261208.

## Verdict

**By the rule the exploratory result is not reproduced.**

- **Tropics, centre (180 to 240 E):** with a higher index the in-strength rises (+4.35 per unit of RONI), and the rule is not met for the sources north of 20 N (expected sign, adjusted p above 0.05, same sign in the strict network): r +0.45, adjusted p 0.0840, 62% of the change against 36% of the usual in-strength (strict network: r +0.44, adjusted p 0.1080, 62% of the change against 36%). The other bands: tropics 26% of the change against 26% (r +0.46, adjusted p 0.0840); south of 20 S 11% of the change against 38% (r +0.13, adjusted p 0.5841).
- **Tropics, far east (from 240 E):** with a higher index the in-strength falls (-6.41 per unit of RONI), and the rule is not met for the sources south of 20 S (expected sign, adjusted p above 0.05, same sign in the strict network): r -0.52, adjusted p 0.0840, 110% of the change against 64% of the usual in-strength (strict network: r -0.49, adjusted p 0.1080, 112% of the change against 65%). The other bands: north of 20 N -31% of the change against 9% (r +0.41, adjusted p 0.1079); tropics 20% of the change against 28% (r -0.21, adjusted p 0.4427).

Both expected series have the sign of the exploratory check, in the network and in the strict network, and each gives a larger share of the change than its usual share. After the adjustment for six series no series is at or below 0.05 (smallest adjusted p 0.0840). The direction of the exploratory check is seen again, and the evidence from 20 years is too weak to count it as reproduced.

The share of the change is the slope of the band divided by the sum of the three slopes of the target. The usual share is the mean in-strength of the band divided by that of the target. A share above 100% or below 0% means that the bands change in opposite directions.

## Network

Bold: adjusted p of 0.05 or less. Edges are the edges from the band into the nodes of the target.

| Target | Sources | Edges | Mean in-strength | Usual share | r with the RONI | p | Adjusted p | Change per unit of RONI | Share of the change |
|---|---|---|---|---|---|---|---|---|---|
| centre | north of 20 N | 117,982 | 30.77 | 36% | +0.45 | 0.0420 | 0.0840 | +2.714 | 62% |
| centre | tropics | 74,498 | 22.75 | 26% | +0.46 | 0.0414 | 0.0840 | +1.146 | 26% |
| centre | south of 20 S | 121,230 | 33.07 | 38% | +0.13 | 0.5841 | 0.5841 | +0.491 | 11% |
| centre | all | 313,710 | 86.59 | 100% | +0.55 | not tested | | +4.351 | 100% |
| far east | north of 20 N | 43,439 | 14.65 | 9% | +0.41 | 0.0719 | 0.1079 | +1.964 | -31% |
| far east | tropics | 84,772 | 46.56 | 28% | -0.21 | 0.3689 | 0.4427 | -1.298 | 20% |
| far east | south of 20 S | 245,711 | 106.65 | 64% | -0.52 | 0.0172 | 0.0840 | -7.079 | 110% |
| far east | all | 373,922 | 167.86 | 100% | -0.33 | not tested | | -6.413 | 100% |

## Strict network

| Target | Sources | Edges | Mean in-strength | Usual share | r with the RONI | p | Adjusted p | Change per unit of RONI | Share of the change |
|---|---|---|---|---|---|---|---|---|---|
| centre | north of 20 N | 90,313 | 25.15 | 36% | +0.44 | 0.0518 | 0.1080 | +2.125 | 62% |
| centre | tropics | 55,990 | 18.33 | 26% | +0.42 | 0.0595 | 0.1080 | +0.862 | 25% |
| centre | south of 20 S | 90,520 | 26.51 | 38% | +0.14 | 0.5531 | 0.5531 | +0.431 | 13% |
| centre | all | 236,823 | 70.00 | 100% | +0.53 | not tested | | +3.419 | 100% |
| far east | north of 20 N | 41,722 | 14.21 | 10% | +0.41 | 0.0720 | 0.1080 | +1.913 | -35% |
| far east | tropics | 63,396 | 38.10 | 26% | -0.26 | 0.2708 | 0.3250 | -1.239 | 23% |
| far east | south of 20 S | 217,940 | 96.95 | 65% | -0.49 | 0.0267 | 0.1080 | -6.111 | 112% |
| far east | all | 323,058 | 149.26 | 100% | -0.32 | not tested | | -5.437 | 100% |

## Without 2015/16 and 2023/24

2015/16 and 2023/24 are the two strongest El Niño years by the older ONI. By the RONI of November to January the strongest are 2015/16 (2.3) and 2009/10 (1.5), and 2023/24 has 1.4. Step 16 found that its result is weakest without this pair, so the same runs are shown here. Each cell holds the correlation and, in brackets, the p-value adjusted over the six series of the run.

| Series | Network | Strict network | Network without 2015/16 | Network without 2023/24 | Network without 2015/16 and 2023/24 |
|---|---|---|---|---|---|
| centre from north of 20 N | +0.45 (0.0840) | +0.44 (0.1080) | +0.32 (0.3386) | +0.40 (0.1860) | +0.21 (0.6121) |
| centre from tropics | +0.46 (0.0840) | +0.42 (0.1080) | +0.42 (0.2028) | +0.40 (0.1860) | +0.34 (0.5169) |
| centre from south of 20 S | +0.13 (0.5841) | +0.14 (0.5531) | +0.01 (0.9775) | +0.33 (0.2393) | +0.25 (0.6121) |
| far east from north of 20 N | +0.41 (0.1079) | +0.41 (0.1080) | +0.24 (0.3898) | +0.31 (0.2393) | +0.02 (0.9393) |
| far east from tropics | -0.21 (0.4427) | -0.26 (0.3250) | -0.25 (0.3898) | -0.12 (0.6280) | -0.13 (0.7207) |
| far east from south of 20 S | -0.52 (0.0840) | -0.49 (0.1080) | -0.57 (0.0534) | -0.43 (0.1860) | -0.45 (0.3330) |

Share of the change of each target that each band gives in these runs:

| Series | Network | Strict network | Network without 2015/16 | Network without 2023/24 | Network without 2015/16 and 2023/24 |
|---|---|---|---|---|---|
| centre from north of 20 N | 62% | 62% | 62% | 52% | 40% |
| centre from tropics | 26% | 25% | 36% | 22% | 29% |
| centre from south of 20 S | 11% | 13% | 1% | 26% | 31% |
| far east from north of 20 N | -31% | -35% | -12% | -30% | -1% |
| far east from tropics | 20% | 23% | 18% | 16% | 13% |
| far east from south of 20 S | 110% | 112% | 94% | 114% | 88% |

## Limits

- The targets were chosen after seeing the map of step 16, and the expected bands after the exploratory check. This run describes and reproduces. It is not an independent test.
- A source band says where the edges start. The swell can come from further upstream, and a storm that moves along a track gives edges of its own (see the limit on moving storms in step 6). The strict network removes part of these edges.
- The tropical band holds the targets themselves and the edges between neighbouring tropical nodes.
- The network has no source across the equator at some coasts (step 11), and far sources are missing in general. A band with few edges into a target can still matter for the real swell.
- The in-strength measures how reliably swell from the known sources arrives, not how much swell arrives.
- The slope is a straight line through 20 years. Step 16 showed that its result does not prove a shift that grows with the strength of El Niño, and the same holds here.
- 20 years are few. The runs without 2015/16 and 2023/24 show how much the result rests on them.
