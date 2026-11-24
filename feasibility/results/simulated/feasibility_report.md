# Swell network feasibility test on simulated data

Data folder: `simulated_test/simulated_data` (simulated fields with a known swell speed of 1000 km/day)

## 1. Swell fields (simulated, in the ERA5 file format)
- files: 4 (era5_swell_2016.nc, era5_swell_2017.nc, era5_swell_2018.nc, era5_swell_2019.nc)
- period: 2016-01-01T00:00 to 2019-12-31T18:00, 5844 time steps
- time step: 6 h; grid as delivered: 2.00 degrees, 31 x 66 cells
- cells: 2046 total, 1766 ocean cells with at least 99% valid data, 280 land, 0 partly missing (ice or coast)
- swell height: median 1.44 m, 99th percentile 4.69 m; swell period: median 8.6 s
- time steps with swell period of at least 10 s: 33%

## 2. Swell events
- rule: swell height above the cell's own 95th percentile for that calendar month, swell period at least 10 s, consecutive steps merged into one event at the peak
- event table: 5844 time steps x 1766 cells, 128582 events
- events per cell: median 72, min 58, max 97 (18.0 per year); cells without events: 0
- share of events per month (even spread would be 8.3% each): 1: 8%, 2: 9%, 3: 9%, 4: 8%, 5: 8%, 6: 9%, 7: 8%, 8: 5%, 9: 9%, 10: 8%, 11: 10%, 12: 9%

## 3. Lagged links
- lag scan over 0 to 14 days for 3,116,990 ordered pairs: 6 s
- significance threshold from 20 shifted surrogates (99.9th percentile): q > 0.429
- significant links: 120,206 of 3,116,990 ordered pairs (3.9%; 0.1% expected by chance)
- of these, same-time links (lag 0): 97; directed links (lag of 6 h or more): 120,109
- directed links whose distance and lag fit swell speeds of 500 to 1700 km/day: 88% (non-significant pairs: 36%)
- implied speed for directed links with a lag of 1 day or more: median 1110 km/day (middle half 1047 to 1199); swell of 12 to 20 s travels 810 to 1350 km/day
- strongest net sources (outgoing minus incoming links): 40 N 204 E (+318); 36 N 204 E (+306); 38 N 206 E (+303); 38 N 202 E (+298); 42 N 202 E (+294)
- strongest net sinks: 56 N 238 E (-183); 50 N 236 E (-177); 44 N 238 E (-176); 12 N 242 E (-173); 14 N 228 E (-166)
- example source cell at 40 N, 204 E: 372 outgoing directed links, 54 incoming

## 4. Buoys
- stations with files: 4; positions from: NOAA station table

| Station | Lat | Lon | Years | Raw rows | Missing codes | 6 h coverage | Cell distance | Correlation with ERA5 | Buoy events | Matched by ERA5 event within 1 day | Match by chance |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 46006 | 40.8 | -137.4 | 2016-2019 (3 files) | 26,299 | 3% | 75% | 102 km | 1.00 | 34 | 94% | 10% |
| 46042 | 36.8 | -122.4 | 2016-2019 (4 files) | 35,059 | 3% | 100% | 96 km | 0.99 | 39 | 100% | 10% |
| 46066 | 52.8 | -155.0 | 2016-2019 (4 files) | 35,059 | 3% | 100% | 112 km | 1.00 | 60 | 98% | 10% |
| 51001 | 23.4 | -162.3 | 2016-2019 (4 files) | 33,595 | 3% | 96% | 73 km | 1.00 | 52 | 98% | 11% |

## 5. Checks
- PASS: ERA5 loads as a regular 6-hourly grid (6 h steps, 1766 ocean cells)
- PASS: enough events per cell (median 72)
- PASS: more links than chance (3.9% against 0.1%)
- PASS: links fit swell travel times (88% against 36% for other pairs)
- PASS: implied speed is in the swell range (median 1110 km/day)
- PASS: buoys have usable records (4 of 4 stations with at least 70% coverage)
- PASS: buoy wave height follows ERA5 swell (median correlation 1.00)
- PASS: buoy events are matched by ERA5 events (median 98% against 10% by chance)

Run time: 12 s. Figures and tables are in `synth_results/`.
