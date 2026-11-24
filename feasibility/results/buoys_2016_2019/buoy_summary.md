# NOAA NDBC buoys, 2016 to 2019

Source. https://www.ndbc.noaa.gov/data/historical/stdmet/ (standard meteorological files, one per station and year).

Cleaning. Missing-value codes (99 and 999) removed, years joined, values averaged to 6-hourly steps.
A swell event is a wave height above the station's 95th percentile for that calendar month with a dominant period of at least 12 s. Consecutive steps count as one event.

| Station | Lat | Lon | Raw rows | Coverage after cleaning | Longest gap (days) | Median height (m) | 99th percentile (m) | Median dominant period (s) | Time with period of 12 s or more | Swell events |
|---|---|---|---|---|---|---|---|---|---|---|
| 46001 | 56.3 | -148.0 | 32,205 | 92.0% | 116 | 2.32 | 6.72 | 9.6 | 13% | 56 |
| 46002 | 42.6 | -130.5 | 99,268 | 72.2% | 325 | 2.31 | 6.86 | 11.0 | 28% | 49 |
| 46005 | 46.1 | -131.1 | 109,135 | 89.6% | 150 | 2.27 | 6.73 | 10.8 | 32% | 62 |
| 46006 | 40.7 | -137.4 | 159,351 | 58.6% | 388 | 2.18 | 6.96 | 11.3 | 24% | 42 |
| 46035 | 57.0 | -177.5 | 31,209 | 89.5% | 97 | 2.45 | 8.15 | 9.1 | 10% | 53 |
| 46042 | 36.8 | -122.4 | 40,978 | 99.8% | 1 | 2.03 | 5.26 | 11.7 | 47% | 56 |
| 46047 | 32.4 | -119.5 | 61,565 | 99.8% | 2 | 1.86 | 4.76 | 12.2 | 53% | 55 |
| 46059 | 38.1 | -129.9 | 208,816 | 99.5% | 5 | 2.25 | 6.38 | 11.2 | 41% | 54 |
| 46066 | 52.8 | -155.0 | 34,708 | 99.1% | 10 | 2.50 | 7.51 | 10.1 | 22% | 70 |
| 51000 | 23.5 | -153.8 | 34,769 | 99.8% | 1 | 2.14 | 4.94 | 10.1 | 31% | 56 |
| 51001 | 24.5 | -162.0 | 181,269 | 85.8% | 123 | 2.18 | 5.24 | 10.6 | 29% | 43 |
| 51004 | 17.5 | -152.2 | 131,520 | 99.5% | 4 | 2.19 | 4.08 | 9.5 | 25% | 44 |
| 51101 | 24.3 | -162.1 | 87,192 | 90.1% | 141 | 2.18 | 5.26 | 10.6 | 30% | 46 |

Stations with at least 70% coverage. 12 of 13.
Stations with more than 99% coverage. 6 of 13.
Swell events per station over the four years. 42 to 70.

Several stations write a row every 10 minutes and measure waves once per hour. Their raw files therefore contain many rows with the missing-value code. This does not reduce the coverage after cleaning.
