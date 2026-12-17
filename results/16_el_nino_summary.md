# El Niño in depth: where swell arrives

Question: does El Niño shift where swell arrives, and which source regions drive that shift? This step covers the first half only.

The edges of step 6 stay fixed. The link measure of every edge is counted again in each of the 20 years from July to June, 2005/06 to 2024/25, with the counting of step 15 (largest difference to the link measure of the network 3.0e-08). The measure is the in-strength of a node in a year, the sum of the link measure over the edges into it. The index is the RONI of NOAA for the season November to January, one number per year. Methods: `src/elnino.py`.

## What came before

This run is not an independent test. Exploratory checks came first, and the tests of this step were chosen after seeing their results:

- Step 15 compared El Niño with La Niña years as two classes. Its map of the in-strength differed as a whole (p 0.007).
- On 7 December 2026 temporary scripts, which were not kept, used the RONI as a number and a prediction with one year left out, on both networks. They gave: map of the in-strength p 0.009, prediction r 0.63 (p 0.009), strict network r 0.50 (p 0.042), and the map without 2015/16 and 2023/24 p 0.072.

This step confirms these results with code that is kept and tested, and makes them reproducible. A p-value below shows that the result is unlikely for years without a link to the index. It does not count as a test of a question that was asked before any look at the data.

## The rule, fixed before this run

It is a finding when test A and test B both have a p-value of 0.05 or less in the network, and both also in the strict network. The result is reported either way. Only these two runs decide. The other runs are checks and do not change the verdict.

- Test A: correlation (Pearson) of in-strength and index at every node. The share of the nodes with a p-value of 0.05 or less is compared with the same share in maps with the index in random order of the years.
- Test B: each year is left out in turn, the pattern is fitted on the other years, and the index of the left-out year is predicted from its map. The result is the correlation of predicted and real index. The p-value repeats the whole procedure for every shuffled index and is one-sided.
- Shuffles: 9,999 for the network and the strict network, 999 for the checks. Seed 20261208.

## Number of shuffles

The first run of this step used 999 shuffles for every run. In it the strict network passed close to the limit. A p-value from shuffles is itself uncertain: near 0.05 it varies by about 0.014 up or down with 999 shuffles, and by about 0.004 with 9,999. After the first run the number was therefore raised to 9,999 for the two runs that decide the verdict. The rule and the tests are as before, and the verdict below is that of the new p-values, whatever it is.

First run, 999 shuffles: network A p 0.006 and B p 0.007, strict network A p 0.038 and B p 0.044.

## Verdict

- Network: A p 0.0065, B r +0.58 with p 0.0063: both pass.
- Strict network: A p 0.0274, B r +0.44 with p 0.0360: both pass.

**By the rule this is a finding:** the map of the in-strength is linked to the El Niño index of the year, in the network and in the strict network.

## What the finding rests on

- The strongest year alone does not carry it: without 2015/16 (2.3) both tests pass, and without 2015/16 (2.3) and 2009/10 (1.5), the two strongest years by the RONI, both tests pass.
- Without 2023/24 (1.4) both tests pass. Without 2015/16 (2.3) and 2023/24 (1.4) the two tests do not both pass, and without all 3 years with a RONI of 1.4 or more the two tests do not both pass.
- Of all 190 pairs of years, 172 can be removed and both tests still pass (499 shuffles each). Of the 18 pairs where they do not, 1 contains 2015/16, 8 contain 2009/10, 9 contain 2023/24.
- The pair 2015/16 and 2023/24 was removed in the exploratory check, as the two strongest years by the older ONI. Among all 190 pairs it is at place 1 by the p-value of test A, counted from the largest, and at place 2 by the correlation of test B, counted from the smallest. It is close to the worst case for the result and not a typical pair.
- Together: the result holds for most sets of 18 years. It fails mostly when 2009/10 or 2023/24 is among the removed years (16 of the 18 pairs that fail). The 17 years without the 3 strong El Niño years do not show it. The data cannot tell whether this is because the arrival of swell shifts only in strong episodes, or because a few unusual years carry the result.

## All runs

The number behind a year is its RONI of November to January.

| Run | Shuffles | Years | Nodes | Nodes with p of 0.05 or less | Shuffled maps, mean | Shuffled maps, 95th percentile | A: p of the map | B: r of predicted and real index | B: p | Same map as the main run |
|---|---|---|---|---|---|---|---|---|---|---|
| Network, all tested nodes | 9,999 | 20 | 3,968 | 11.8% | 5.0% | 9.0% | 0.0065 | +0.58 | 0.0063 |  |
| Strict network | 9,999 | 20 | 3,968 | 9.5% | 5.0% | 8.6% | 0.0274 | +0.44 | 0.0360 | 0.95 |
| Nodes with at least 5 events in every year | 999 | 20 | 3,001 | 12.7% | 5.0% | 9.5% | 0.009 | +0.50 | 0.028 | 1.00 |
| Without 2015/16 (2.3) | 999 | 19 | 3,968 | 10.8% | 5.0% | 9.1% | 0.012 | +0.55 | 0.016 | 0.91 |
| Without 2023/24 (1.4) | 999 | 19 | 3,968 | 9.1% | 5.0% | 8.7% | 0.043 | +0.48 | 0.024 | 0.95 |
| Without 2015/16 (2.3) and 2023/24 (1.4), the two strongest by the ONI | 999 | 18 | 3,968 | 6.8% | 5.0% | 8.7% | 0.169 | +0.26 | 0.124 | 0.86 |
| Without 2015/16 (2.3) and 2009/10 (1.5), the two strongest by the RONI | 999 | 18 | 3,968 | 12.9% | 5.0% | 9.0% | 0.003 | +0.64 | 0.009 | 0.84 |
| Without the 3 years with a RONI of 1.4 or more | 999 | 17 | 3,968 | 7.8% | 5.0% | 8.8% | 0.098 | +0.42 | 0.055 | 0.73 |
| Straight line over the years removed | 999 | 20 | 3,968 | 11.2% | 5.0% | 8.8% | 0.012 | +0.64 | 0.010 | 1.00 |

The last column is the correlation, over the nodes, between the map of correlations of the run and that of the main run. It is a description. The strict network holds 70% of the edges of the network, so its map is similar by construction.

## What the checks show

- Nodes with at least 5 events in every year (3,001 of 3,968): A p 0.009, B r +0.50 with p 0.028: both pass.
- Without 2015/16 (2.3): A p 0.012, B r +0.55 with p 0.016: both pass.
- Without 2023/24 (1.4): A p 0.043, B r +0.48 with p 0.024: both pass.
- Without 2015/16 (2.3) and 2023/24 (1.4), the two strongest by the ONI: A p 0.169, B r +0.26 with p 0.124: neither passes.
- Without 2015/16 (2.3) and 2009/10 (1.5), the two strongest by the RONI: A p 0.003, B r +0.64 with p 0.009: both pass.
- Without the 3 years with a RONI of 1.4 or more: A p 0.098, B r +0.42 with p 0.055: neither passes.
- Straight line over the years removed: A p 0.012, B r +0.64 with p 0.010: both pass.

The p-values of the checks are not adjusted for their number. They show what the result depends on and are not tests of their own.

## Every pair of years removed (description, no test)

The runs above remove years that were picked by hand. Here each of the 190 pairs of years is removed in turn, and tests A and B run on the other 18 years of the network, with 499 shuffles per pair instead of 999. The smallest possible p-value is then 0.002, and a p-value near 0.05 can fall on either side of the limit.

- 172 of 190 pairs pass both tests. Test A passes for 179 pairs and test B for 176.
- Of the 18 pairs that do not pass both, 1 contains 2015/16, 8 contain 2009/10, 9 contain 2023/24. Each year is part of 19 pairs.
- 2015/16 and 2023/24, the two strongest by the ONI: A p 0.196 (place 1 of 190, counted from the largest p), B r +0.26 with p 0.132 (place 2 of 190, counted from the smallest r).
- 2015/16 and 2009/10, the two strongest by the RONI: A p at most 0.002 (place 180 of 190, counted from the largest p), B r +0.64 with p at most 0.002 (place 180 of 190, counted from the smallest r).
- Pairs with the same value share a place.
- Median over all pairs: A p 0.014, B r +0.55.

The ten pairs with the lowest correlation of predicted and real index:

| Years removed | Nodes with p of 0.05 or less | A: p of the map | B: r | B: p |
|---|---|---|---|---|
| 2009/10 and 2023/24 | 8.5% | 0.062 | +0.22 | 0.164 |
| 2015/16 and 2023/24 | 6.5% | 0.196 | +0.26 | 0.132 |
| 2006/07 and 2009/10 | 9.0% | 0.052 | +0.29 | 0.116 |
| 2009/10 and 2018/19 | 8.9% | 0.044 | +0.32 | 0.096 |
| 2009/10 and 2017/18 | 9.8% | 0.032 | +0.36 | 0.066 |
| 2018/19 and 2023/24 | 7.6% | 0.090 | +0.36 | 0.080 |
| 2008/09 and 2009/10 | 9.8% | 0.022 | +0.38 | 0.066 |
| 2009/10 and 2022/23 | 10.3% | 0.024 | +0.38 | 0.052 |
| 2009/10 and 2014/15 | 9.2% | 0.048 | +0.40 | 0.064 |
| 2017/18 and 2023/24 | 8.2% | 0.078 | +0.40 | 0.056 |

## Predicted and real index

The index of each year, predicted from the map of that year with the pattern of the other 19 years.

| Year | RONI, November to January | Predicted, network | Predicted, strict network |
|---|---|---|---|
| 2005/06 | -0.8 | -0.10 | -0.03 |
| 2006/07 | +0.9 | +0.61 | +0.34 |
| 2007/08 | -1.6 | -0.17 | -0.09 |
| 2008/09 | -0.9 | -1.38 | -1.61 |
| 2009/10 | +1.5 | +0.43 | +0.35 |
| 2010/11 | -1.5 | -0.35 | -0.10 |
| 2011/12 | -1.0 | -0.12 | +0.00 |
| 2012/13 | -0.3 | -1.14 | -0.91 |
| 2013/14 | -0.3 | -0.68 | -0.69 |
| 2014/15 | +0.6 | +0.08 | +0.10 |
| 2015/16 | +2.3 | +0.13 | -0.07 |
| 2016/17 | -0.9 | +0.06 | +0.05 |
| 2017/18 | -1.1 | -1.18 | -0.99 |
| 2018/19 | +0.8 | +0.57 | +0.53 |
| 2019/20 | +0.2 | -0.56 | -0.79 |
| 2020/21 | -1.4 | -0.18 | -0.05 |
| 2021/22 | -1.2 | -0.14 | -0.07 |
| 2022/23 | -1.0 | -0.98 | -0.91 |
| 2023/24 | +1.4 | +0.85 | +0.64 |
| 2024/25 | -1.0 | -0.60 | -0.58 |

## Where the nodes change (description, no test)

A positive correlation means a higher in-strength in years with a higher index, towards El Niño. Network:

| Region | Nodes | Nodes with p of 0.05 or less | Of these: positive / negative | Mean correlation | Nodes with a positive correlation |
|---|---|---|---|---|---|
| North of 20 N | 953 | 3.0% | 83% / 17% | +0.09 | 68% |
| Tropics, 20 S to 20 N | 1,464 | 12.5% | 52% / 48% | +0.05 | 61% |
| South of 20 S | 1,551 | 16.5% | 91% / 9% | +0.13 | 65% |
| Tropics, west of 180 E | 429 | 4.9% | 76% / 24% | +0.05 | 57% |
| Tropics, centre, 180 to 240 E | 628 | 12.4% | 100% / 0% | +0.24 | 91% |
| Tropics, far east, from 240 E | 407 | 20.6% | 2% / 98% | -0.23 | 17% |

Strict network:

| Region | Nodes | Nodes with p of 0.05 or less | Of these: positive / negative | Mean correlation | Nodes with a positive correlation |
|---|---|---|---|---|---|
| North of 20 N | 953 | 2.7% | 81% / 19% | +0.08 | 65% |
| Tropics, 20 S to 20 N | 1,464 | 11.3% | 57% / 43% | +0.05 | 59% |
| South of 20 S | 1,551 | 11.9% | 94% / 6% | +0.12 | 67% |
| Tropics, west of 180 E | 429 | 4.7% | 80% / 20% | +0.04 | 54% |
| Tropics, centre, 180 to 240 E | 628 | 12.1% | 100% / 0% | +0.22 | 88% |
| Tropics, far east, from 240 E | 407 | 17.2% | 3% / 97% | -0.21 | 19% |

These numbers describe the map. The regions were not tested one by one, and about 5% of the nodes of any region have a p-value of 0.05 or less by chance.

## Limits

- The tests were chosen after the exploratory checks named above. This run confirms and reproduces them.
- The result does not show that the shift grows with the strength of El Niño. The strongest year 2015/16 is predicted at +0.13 for a real 2.3 (strict network -0.07). The predicted and the real index go up and down together over the years, which is what the correlation of test B measures. The size of the predicted value says little.
- The edges and their windows come from all 20 years. The left-out year of test B took part in finding them, so it is not fully unseen. The pattern and the scaling of the nodes are fitted without it.
- The in-strength measures how reliably swell from the known sources arrives at a node, not how much swell arrives or how high it is. The link measure is divided by the number of events, so a year with more events does not have a higher in-strength for that reason alone.
- 20 years are few, and the few strong El Niño years carry much of the spread of the index. The section on what the finding rests on shows how much.
- Nodes without variation: 16 in the network and 16 in the strict network have the same in-strength in every year (16 and 16 of them have 0 in every year: no edge leads into them, or none of their edges has a match). They get the correlation 0 and the p-value 1 and stay in the count of the nodes. In test B a node without variation in the 19 other years is left out of that fit.
- Nodes without events in a year: the in-strength is then 0, because no edge has a match. This is the case for 308 of 79,360 pairs of node and year, at 197 of 3,968 tested nodes. These zeros stay in. The check on nodes with at least 5 events in every year shows the result without them.
- An edge whose source has no event in a year also counts 0 in that year.
- This step does not say which source regions drive a shift. That is the second half of the question.
