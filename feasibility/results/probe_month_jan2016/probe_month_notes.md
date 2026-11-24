# One real month of ERA5 (January 2016)

## ERA5 file
- file. `era5_swell_2016_01.nc`, 1.6 MB
- grid. 31 x 66 cells at 2 degrees, 0 to 60 N, 120 to 250 E
- time. 124 steps of 6 h, 2016-01-01 00:00 to 2016-01-31 18:00
- ocean cells with at least 99% valid data. 1729 of 2046
- swell height. median 2.32 m, maximum 9.54 m
- swell period. median 10.1 s

## Buoy wave height against ERA5 swell height at the nearest cell

| Station | Lat | Lon | Distance to cell (km) | Buoy coverage in the month | Correlation |
|---|---|---|---|---|---|
| 46001 | 56.3 | -148.0 | 33 | 100% | 0.68 |
| 46002 | 42.6 | -130.5 | 76 | 100% | 0.85 |
| 46005 | 46.1 | -131.1 | 73 | 100% | 0.76 |
| 46006 | 40.7 | -137.4 | 95 | 0% | no data |
| 46035 | 57.0 | -177.5 | 112 | 100% | 0.38 |
| 46042 | 36.8 | -122.4 | 95 | 100% | 0.96 |
| 46047 | 32.4 | -119.5 | 64 | 100% | 0.94 |
| 46059 | 38.1 | -129.9 | 12 | 100% | 0.83 |
| 46066 | 52.8 | -155.0 | 109 | 100% | 0.63 |
| 51000 | 23.5 | -153.8 | 58 | 100% | 0.97 |
| 51001 | 24.5 | -162.0 | 53 | 100% | 0.96 |
| 51004 | 17.5 | -152.2 | 59 | 100% | 0.94 |
| 51101 | 24.3 | -162.1 | 39 | 100% | 0.96 |

Median correlation over 12 stations with data. 0.89.
The buoy value is the total wave height. The ERA5 value is the swell part only. Stations in Alaska and the Bering Sea have more local wind waves, which lowers the correlation there.

## Delay of best correlation from three source cells

For each source cell, a cell counts as a follower when its swell height correlates with the source at 0.6 or more, at a delay of 1 day or more.

- source 44 N 170 E. 71 followers, implied speed median 1155 km/day, middle half 1104 to 1295 km/day
- source 40 N 190 E. no followers
- source 46 N 180 E. no followers

Deep-water swell with a period of 12 to 20 s travels 810 to 1350 km/day (group speed g T / 4 pi).
One month is one sample of the weather. The result depends on where the storms were in January 2016.
