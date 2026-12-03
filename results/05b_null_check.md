# Check of the chance model (optional step 5b)

Step 5 takes its thresholds from the events of the target node shifted by whole years. That keeps the season and changes the year. Here the target events are shifted inside the year instead, by +30, -30, +45, -45, +60, -60 days. That keeps the year and moves the season by one or two months. All shifts are longer than the longest delay of the scan (14 days), so no real arrival survives them.

If stormy years that both nodes of a pair share produced links, the within-year values would pass the thresholds of step 5 far more often than the nominal rate, and far fewer links would stay significant with the within-year thresholds.

## Within-year chance values above the thresholds of step 5

Share per band combination and shift. The nominal rate is 0.1%.

| Source -> target | +30 d | -30 d | +45 d | -45 d | +60 d | -60 d | Mean |
|---|---|---|---|---|---|---|---|
| north -> north | 0.074% | 0.046% | 0.046% | 0.028% | 0.026% | 0.020% | 0.040% |
| north -> tropics | 0.135% | 0.072% | 0.081% | 0.047% | 0.050% | 0.058% | 0.074% |
| north -> south | 0.120% | 0.097% | 0.098% | 0.100% | 0.128% | 0.102% | 0.108% |
| tropics -> north | 0.094% | 0.095% | 0.082% | 0.059% | 0.052% | 0.049% | 0.072% |
| tropics -> tropics | 0.169% | 0.231% | 0.229% | 0.163% | 0.159% | 0.116% | 0.178% |
| tropics -> south | 0.102% | 0.116% | 0.135% | 0.133% | 0.118% | 0.110% | 0.119% |
| south -> north | 0.116% | 0.108% | 0.113% | 0.148% | 0.122% | 0.124% | 0.122% |
| south -> tropics | 0.136% | 0.143% | 0.123% | 0.122% | 0.136% | 0.144% | 0.134% |
| south -> south | 0.132% | 0.123% | 0.118% | 0.111% | 0.110% | 0.115% | 0.118% |
| all pairs | 0.124% | 0.124% | 0.123% | 0.110% | 0.109% | 0.102% | 0.116% |

- Over all pairs: 0.102% to 0.124%, which is 16,061 to 19,586 chance links among the 15,741,056 pairs, or 0.7% to 0.9% of the 2,194,087 significant links.
- Per band combination the mean lies between 0.040% (north -> north) and 0.178% (tropics -> tropics).

## Thresholds and links with the within-year shifts

- Thresholds of step 5: 0.067 to 0.108. From the within-year shifts: 0.068 to 0.108. Ratio per group: median 1.004, lowest 0.957, highest 1.056.
- Significant links: 2,194,087 with the thresholds of step 5, 2,189,158 with the within-year thresholds, 2,161,270 with both (98.5% of the links of step 5).

| Source -> target | Links of step 5 | With the within-year thresholds | With both | Share kept |
|---|---|---|---|---|
| north -> north | 243,297 | 258,478 | 243,297 | 100.0% |
| north -> tropics | 309,070 | 317,981 | 309,070 | 100.0% |
| north -> south | 2,133 | 1,985 | 1,966 | 92.2% |
| tropics -> north | 34,965 | 38,273 | 34,951 | 100.0% |
| tropics -> tropics | 548,844 | 529,405 | 529,405 | 96.5% |
| tropics -> south | 19,780 | 18,836 | 18,836 | 95.2% |
| south -> north | 6,236 | 5,660 | 5,660 | 90.8% |
| south -> tropics | 507,562 | 499,679 | 499,679 | 98.4% |
| south -> south | 522,200 | 518,861 | 518,406 | 99.3% |

- Edges of the network (step 6) that stay significant with the within-year thresholds: 1,270,119 of 1,277,739 (99.4%).

## Reading

The two models of chance break different things, and neither is the truth. The year shift cannot see year-to-year clustering; the within-year shift blurs the season, and it can pick up weather that repeats after 30 to 60 days. The links that pass both thresholds do not depend on the choice. `results/05b_within_year_thresholds.csv` holds both thresholds per group: a link passes a model when its `q` is above the threshold of its `group` in `links.nc`.
