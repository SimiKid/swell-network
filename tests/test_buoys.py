"""
Tests for reading, cleaning and binning the buoy records in `src/buoys.py`.

The files below are small hand-written copies of the two NDBC header formats.
The rows use the real column layout of station 46001, so the reader is tested
on the same text that it meets in `data/buoys`.
"""
import gzip

import numpy as np
import pandas as pd
import pytest

from src import buoys as B

# 2005 and 2006: one header line that starts with YYYY, no units line
OLD_FORMAT = """\
YYYY MM DD hh mm  WD  WSPD GST  WVHT  DPD   APD  MWD  BAR    ATMP  WTMP  DEWP  VIS  TIDE
2005 01 01 00 00 191  6.2  7.1  1.61  9.09  5.68 999 1024.3   4.3   5.1 999.0 99.0 99.00
2005 01 01 01 00 195  5.5  6.8 99.00 99.00  5.60 999 1024.5   4.3   5.1 999.0 99.0 99.00
2005 01 01 02 00 186  5.0  6.0  0.00  0.00  5.61 999 1024.2   4.4   5.1 999.0 99.0 99.00
2005 01 01 03 00 186  5.0  6.0  0.10 99.00  5.61 999 1024.2   4.4   5.1 999.0 99.0 99.00
2005 01 01 04 00 186  5.0  6.0  2.20 99.00  5.61 999 1024.2   4.4   5.1 999.0 99.0 99.00
"""

# from 2007: a header line that starts with #YY and a units line with #yr
NEW_FORMAT = """\
#YY  MM DD hh mm WDIR WSPD GST  WVHT   DPD   APD MWD   PRES  ATMP  WTMP  DEWP  VIS  TIDE
#yr  mo dy hr mn degT m/s  m/s     m   sec   sec degT   hPa  degC  degC  degC  nmi    ft
2010 01 01 00 50 260  5.0  5.9  0.98  5.56  5.24 999 1019.5  11.1  12.3 999.0 99.0 99.00
2010 01 01 01 10 258  5.6  6.6  1.02  6.67  5.09 999 1019.7  12.4  12.4 999.0 99.0 99.00
2010 01 01 02 40 258  5.6  6.6  3.00 14.00  5.09 999 1019.7  12.4  12.4 999.0 99.0 99.00
"""


def write_gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def test_old_format_with_one_header_line(tmp_path):
    records, counts = B.read_buoy_file(write_gz(tmp_path / "46001h2005.txt.gz", OLD_FORMAT))
    # rows 1 (code 99.00), 2 (0.00) and 3 (below MIN_HEIGHT) are removed
    assert list(records.index) == [pd.Timestamp("2005-01-01 00:00"), pd.Timestamp("2005-01-01 04:00")]
    assert records["WVHT"].tolist() == [1.61, 2.20]
    assert records["DPD"].iloc[0] == pytest.approx(9.09)
    assert np.isnan(records["DPD"].iloc[1])  # height kept, missing period becomes NaN
    assert counts == {
        "rows": 5, "malformed": 0, "no_height": 1, "no_height_but_period": 0, "zero_height": 1,
        "zero_height_and_period": 1, "low_height": 1, "kept_without_period": 1,
    }


def test_new_format_with_two_header_lines(tmp_path):
    records, counts = B.read_buoy_file(write_gz(tmp_path / "46001h2010.txt.gz", NEW_FORMAT))
    # the units line (#yr) is skipped, not read as data
    assert counts["rows"] == 3
    assert records.index[0] == pd.Timestamp("2010-01-01 00:50")
    assert records["WVHT"].tolist() == [0.98, 1.02, 3.00]
    assert records["DPD"].tolist() == [5.56, 6.67, 14.00]


def test_columns_are_read_by_name(tmp_path):
    # move WVHT and DPD to other positions: the values must follow the names
    lines = NEW_FORMAT.splitlines()
    swapped = []
    for line in lines:
        cols = line.split()
        cols[5], cols[6], cols[8], cols[9] = cols[8], cols[9], cols[5], cols[6]
        swapped.append(" ".join(cols))
    records, _ = B.read_buoy_file(write_gz(tmp_path / "46001h2010.txt.gz", "\n".join(swapped) + "\n"))
    assert records["WVHT"].tolist() == [0.98, 1.02, 3.00]
    assert records["DPD"].tolist() == [5.56, 6.67, 14.00]


def test_records_go_to_the_nearest_full_hour(tmp_path, monkeypatch):
    # 00:50 and 01:10 both belong to 01:00 and are averaged; 02:40 belongs to 03:00.
    # The record of 23:50 on 31 December 2009, stored in the 2010 file, belongs to 1 January 00:00.
    text = NEW_FORMAT.replace("2010 01 01 00 50", "2009 12 31 23 50", 1)
    text += "2010 01 01 00 50 260  5.0  5.9  2.00  8.00  5.24 999 1019.5  11.1  12.3 999.0 99.0 99.00\n"
    write_gz(tmp_path / "46001h2010.txt.gz", text)
    monkeypatch.setattr(B, "BUOY_DIR", tmp_path)
    hourly, log, missing_years = B.clean_station("46001")
    assert hourly.loc["2010-01-01 00:00", "WVHT"] == pytest.approx(0.98)
    assert hourly.loc["2010-01-01 01:00", "WVHT"] == pytest.approx((1.02 + 2.00) / 2)
    assert hourly.loc["2010-01-01 03:00", "WVHT"] == pytest.approx(3.00)
    assert np.isnan(hourly.loc["2010-01-01 02:00", "WVHT"])  # gaps stay visible
    assert 2010 not in missing_years and 2005 in missing_years
    assert len(hourly) == len(B.hourly_index())


def test_the_direction_is_read_on_request_and_averaged_as_an_arrow(tmp_path, monkeypatch):
    rows = NEW_FORMAT.splitlines()
    rows[2] = rows[2].replace(" 999 1019.5", " 350 1019.5")        # 00:50 and 01:10 share the hour 01:00
    rows[3] = rows[3].replace(" 999 1019.7", "  10 1019.7")
    path = write_gz(tmp_path / "46001h2010.txt.gz", "\n".join(rows) + "\n")
    assert list(B.read_buoy_file(path)[0].columns) == ["WVHT", "DPD"]
    records, _ = B.read_buoy_file(path, direction=True)
    assert records.MWD.iloc[:2].tolist() == [350.0, 10.0] and np.isnan(records.MWD.iloc[2])     # 999 is no direction
    monkeypatch.setattr(B, "BUOY_DIR", tmp_path)
    hourly, _, _ = B.clean_station("46001", direction=True)
    at = hourly.loc["2010-01-01 01:00"]
    assert min(at.MWD, 360 - at.MWD) < 1e-6 and at.WVHT == pytest.approx(1.0)
    assert np.isnan(hourly.loc["2010-01-01 03:00"].MWD)
    no_column = write_gz(tmp_path / "46001h2005.txt.gz", OLD_FORMAT.replace(" MWD ", " XXX "))
    old, _ = B.read_buoy_file(no_column, direction=True)
    assert old.MWD.isna().all()                                    # a file without the column


def test_six_hourly_bins_take_three_hours_before_to_two_after():
    hours = pd.date_range("2010-01-01 00:00", "2010-01-01 23:00", freq="h")
    hourly = pd.DataFrame({"WVHT": np.arange(24.0)}, index=hours)
    steps = pd.date_range("2010-01-01 00:00", periods=4, freq="6h")
    binned = B.to_six_hourly(hourly, steps)
    # 06 UTC uses 03, 04, 05, 06, 07 and 08 UTC
    assert binned.loc["2010-01-01 06:00", "WVHT"] == pytest.approx(np.mean([3, 4, 5, 6, 7, 8]))
    # 00 UTC would use 21 to 02 UTC; only 00 to 02 exist here
    assert binned.loc["2010-01-01 00:00", "WVHT"] == pytest.approx(1.0)
    # 18 UTC uses 15 to 20 UTC
    assert binned.loc["2010-01-01 18:00", "WVHT"] == pytest.approx(np.mean(range(15, 21)))


def test_six_hourly_step_without_data_stays_missing():
    hours = pd.date_range("2010-01-01 00:00", "2010-01-01 02:00", freq="h")
    hourly = pd.DataFrame({"WVHT": [1.0, 2.0, 3.0]}, index=hours)
    steps = pd.DatetimeIndex(["2010-01-01 00:00", "2010-01-01 12:00"])
    binned = B.to_six_hourly(hourly, steps)
    assert np.isnan(binned.loc["2010-01-01 12:00", "WVHT"])
