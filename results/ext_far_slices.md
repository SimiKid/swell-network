# Extension: the far sources in time slices

Status: a proposal. It uses all candidate sources of `ext_far_sources.py`, before the direction filter. `ext_far_direction.md` repeats the shares with the candidates that pass the filter. The group and the teaching assistants have to agree before the report uses it.

The candidates stay fixed and their link measure is counted again per slice, with the method and the shuffle test of step 15 (`src/slices.py`, 9,999 shuffles). The windows give back the link measure of the extension (largest difference 5.0e-05). The peak period ends in 2024, so there are 19 years from July to June, 6 of them El Niño and 10 La Niña (RONI). The adjusted p-value covers all 42 tests of this file (Benjamini and Hochberg). Bold: 0.05 or less.

## October to March against April to September

| Target | Measure | October to March | April to September | Difference | p | Adjusted p |
|---|---|---|---|---|---|---|
| California | arrivals per year | 26.1 | 21.8 | +4.3 | 0.0734 | 0.206 |
| California | sum of q | 134.1 | 125.8 | +8.3 | 0.3701 | 0.529 |
| California | km | 5,226 | 6,107 | -881 | at most 0.0001 | **0.001** |
| California | share from across the equator | 0.28 | 0.56 | -0.28 | at most 0.0001 | **0.001** |
| California | sum of q from across the equator | 37.6 | 70.9 | -33.3 | at most 0.0001 | **0.001** |
| Hawaii, north side | arrivals per year | 27.1 | 18.9 | +8.1 | 0.0024 | **0.013** |
| Hawaii, north side | sum of q | 94.4 | 64.2 | +30.3 | 0.0003 | **0.002** |
| Hawaii, north side | km | 3,190 | 3,099 | +92 | 0.1552 | 0.358 |
| Hawaii, south side | arrivals per year | 25.7 | 19.4 | +6.3 | 0.0347 | 0.132 |
| Hawaii, south side | sum of q | 120.6 | 135.7 | -15.1 | 0.0464 | 0.150 |
| Hawaii, south side | km | 4,277 | 5,188 | -911 | at most 0.0001 | **0.001** |
| Hawaii, south side | share from across the equator | 0.29 | 0.70 | -0.41 | at most 0.0001 | **0.001** |
| Hawaii, south side | sum of q from across the equator | 34.7 | 94.3 | -59.6 | at most 0.0001 | **0.001** |
| eastern Australia | arrivals per year | 20.0 | 21.9 | -1.9 | 0.2268 | 0.460 |
| eastern Australia | sum of q | 19.4 | 18.0 | +1.3 | 0.4254 | 0.550 |
| eastern Australia | km | 1,829 | 1,885 | -56 | 0.3388 | 0.529 |
| central Chile | arrivals per year | 24.7 | 28.8 | -4.1 | 0.0251 | 0.105 |
| central Chile | sum of q | 109.3 | 124.0 | -14.8 | 0.0380 | 0.133 |
| central Chile | km | 3,974 | 4,046 | -72 | 0.5063 | 0.591 |
| central Chile | share from across the equator | 0.02 | 0.01 | +0.01 | 0.0178 | 0.083 |
| central Chile | sum of q from across the equator | 2.7 | 1.7 | +1.0 | 0.0798 | 0.209 |

The share from across the equator can also rise when only the supply from the own hemisphere falls. The sum of q from across the equator is therefore tested on its own. The supply from the own hemisphere is the sum of q minus this value.

| Target | Supply from | October to March | April to September |
|---|---|---|---|
| Hawaii, south side | across the equator | 34.7 | 94.3 |
| Hawaii, south side | own hemisphere | 85.9 | 41.4 |
| California | across the equator | 37.6 | 70.9 |
| California | own hemisphere | 96.4 | 54.8 |

## El Niño against La Niña

| Target | Measure | El Niño | La Niña | Difference | p | Adjusted p |
|---|---|---|---|---|---|---|
| California | arrivals per year | 25.7 | 22.4 | +3.3 | 0.2299 | 0.460 |
| California | sum of q | 139.7 | 128.8 | +10.9 | 0.3256 | 0.529 |
| California | km | 5,406 | 5,628 | -222 | 0.1618 | 0.358 |
| California | share from across the equator | 0.35 | 0.43 | -0.08 | 0.0945 | 0.233 |
| California | sum of q from across the equator | 49.1 | 55.3 | -6.2 | 0.3901 | 0.529 |
| Hawaii, north side | arrivals per year | 24.0 | 21.7 | +2.3 | 0.3555 | 0.529 |
| Hawaii, north side | sum of q | 83.4 | 81.4 | +2.0 | 0.7834 | 0.836 |
| Hawaii, north side | km | 3,121 | 3,176 | -55 | 0.4325 | 0.550 |
| Hawaii, south side | arrivals per year | 23.7 | 21.6 | +2.1 | 0.3140 | 0.529 |
| Hawaii, south side | sum of q | 138.9 | 129.3 | +9.6 | 0.3874 | 0.529 |
| Hawaii, south side | km | 4,664 | 4,763 | -98 | 0.3588 | 0.529 |
| Hawaii, south side | share from across the equator | 0.47 | 0.49 | -0.02 | 0.6807 | 0.752 |
| Hawaii, south side | sum of q from across the equator | 66.0 | 63.8 | +2.2 | 0.7964 | 0.836 |
| eastern Australia | arrivals per year | 23.8 | 18.8 | +5.0 | 0.0520 | 0.156 |
| eastern Australia | sum of q | 18.3 | 18.2 | +0.1 | 0.9688 | 0.969 |
| eastern Australia | km | 1,906 | 1,811 | +95 | 0.2606 | 0.498 |
| central Chile | arrivals per year | 27.0 | 27.3 | -0.3 | 0.9149 | 0.937 |
| central Chile | sum of q | 122.1 | 114.8 | +7.3 | 0.4569 | 0.564 |
| central Chile | km | 4,023 | 3,953 | +70 | 0.5879 | 0.667 |
| central Chile | share from across the equator | 0.02 | 0.02 | +0.00 | 0.4779 | 0.573 |
| central Chile | sum of q from across the equator | 2.6 | 2.1 | +0.5 | 0.2919 | 0.529 |

## Limits

- The direction filter is not applied here. A candidate across the equator is a node whose events are followed by long-period arrivals, and not a proven source.
- An arrival is defined per calendar month, so every month has arrivals by construction. The slices can show where the arrivals of a season come from and not whether a season has more long-period swell.
- The share and the sum of q from across the equator are tested only for targets with at least 10 such candidates.
- The sum of q says how reliably the events of the candidates are followed by arrivals in a slice. It is not an amount of wave energy.
