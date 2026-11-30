# Buoy cleaning

246 files of 13 stations, 2005 to 2025. The rules are explained in `src/buoys.py`. Each row is counted under the first rule that removes it.

## Rows

| Rule | Constant | Rows |
|---|---|---|
| Rows read | | 5,146,792 |
| Removed: wrong number of columns | | 0 |
| Removed: no wave height (code 99.00) | `MISSING_CODE` | 3,153,635 |
| Removed: wave height 0.00 | | 136 |
| Removed: wave height above 0 and below 0.2 m | `MIN_HEIGHT` | 4,809 |
| Removed: failing sensor (46035 from 2012-08-06 to 2012-09-01) | `DROPPED_PERIODS` | 373 |
| Rows kept | | 1,987,839 |

- Of the rows without a wave height, 185 carry a period. It is dropped with the row.
- Of the rows with wave height 0.00, 15 also have period 0.00. The others have period 99.00.
- Of the rows kept, 50 have no period (99.00 or 0.00). The height is kept and the period is missing.

## Hours

The kept rows are assigned to the nearest full hour and averaged per hour.

| Step | Station hours |
|---|---|
| Hours in the grid (13 stations x 184,080 hours) | 2,393,040 |
| Hours with a wave height | 1,752,590 |
| Of these flagged as suspect | 14,922 |
| Usable hours | 1,737,668 |

## Quality flag

Neighbouring stations checked against each other: 51001 and 51101. A day is suspect when the running median over 31 days of the daily relative difference is above 0.12 (`FLAG_MAX_REL_DIFF`). The relative difference is the root mean square difference of the two buoys divided by their mean height. A period runs across gaps until the two buoys are seen to agree again.

The flag shows that the two buoys disagree. It does not show which one is right. ERA5 is not used to decide this, because both buoys are later compared with ERA5. The flag is therefore set at both stations. Flagged hours stay in the file and are marked in the variable `suspect`.

| First day | Last day | Flagged hours with data, 51001 | Flagged hours with data, 51101 | Hours with data at both |
|---|---|---|---|---|
| 2016-03-19 | 2016-04-19 | 765 | 766 | 763 |
| 2016-04-22 | 2016-10-19 | 2,382 | 4,313 | 2,363 |
| 2017-12-21 | 2018-09-18 | 3,563 | 3,133 | 3,129 |

## Validation

The comparison with ERA5 uses one station per node and ignores the flagged hours of every station (`load_buoys(validation_only=True)`). Not used: 51001, because another station lies in the same node. In the flagged periods the station that represents the shared node is excluded as well, so the validation has no buoy at that node then.

## Stations

Coverage is the share of usable hours from 2005 to 2025.

| Station | Node | Distance to node | Coverage | Suspect hours | Used in validation |
|---|---|---|---|---|---|
| 46035 | 15 | 112 km | 70.9% | 0 | yes |
| 46066 | 119 | 109 km | 68.7% | 0 | yes |
| 46001 | 50 | 33 km | 88.4% | 0 | yes |
| 46005 | 260 | 73 km | 62.6% | 0 | yes |
| 46002 | 361 | 76 km | 66.8% | 0 | yes |
| 46006 | 410 | 95 km | 59.0% | 0 | yes |
| 46059 | 470 | 12 km | 65.7% | 0 | yes |
| 46042 | 529 | 95 km | 83.8% | 0 | yes |
| 46047 | 647 | 64 km | 87.4% | 0 | yes |
| 51001 | 879 | 53 km | 64.0% | 6,710 | no |
| 51101 | 879 | 39 km | 71.2% | 8,212 | yes |
| 51000 | 883 | 58 km | 73.3% | 0 | yes |
| 51004 | 1086 | 59 km | 82.2% | 0 | yes |
