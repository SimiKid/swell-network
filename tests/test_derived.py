"""
Tests for the fingerprints of the derived files in `src/derived.py`.

They use small hand-made tables and files, so they need no data.
"""
import numpy as np
import pandas as pd

from src import derived as D


def small_table():
    return pd.DataFrame({"source": [0, 1, 2], "target": [1, 2, 0], "lag_steps": [4, 8, 12],
                         "q": [0.5, 0.25, 0.125], "pass_speed": [True, False, True]})


def test_content_fingerprint_changes_with_any_value():
    table = small_table()
    columns = ("source", "target", "lag_steps", "pass_speed")
    base = D.content_fingerprint(table, columns)
    assert len(base) == 64
    for column in columns:
        changed = table.copy()
        changed.loc[1, column] = not changed.loc[1, column] if column == "pass_speed" else changed.loc[1, column] + 1
        assert D.content_fingerprint(changed, columns) != base


def test_content_fingerprint_does_not_depend_on_the_number_type():
    table = small_table()
    columns = ("source", "target", "lag_steps", "pass_speed")
    narrow = table.astype({"source": np.int32, "target": np.int16, "lag_steps": np.int8})
    assert D.content_fingerprint(narrow, columns) == D.content_fingerprint(table, columns)


def test_content_fingerprint_ignores_columns_that_are_not_named():
    table = small_table()
    other = table.assign(q=table.q * (1 + 1e-7))               # a last digit, as another system might round it
    assert D.content_fingerprint(other, ("source", "target")) == D.content_fingerprint(table, ("source", "target"))


def test_content_fingerprint_depends_on_the_order_of_the_rows_and_columns():
    table = small_table()
    assert D.content_fingerprint(table[::-1], ("source", "target")) != D.content_fingerprint(table, ("source", "target"))
    assert D.content_fingerprint(table, ("target", "source")) != D.content_fingerprint(table, ("source", "target"))


def test_file_fingerprint_is_the_sha256_of_the_bytes(tmp_path):
    path = tmp_path / "file.bin"
    path.write_bytes(b"abc")
    # the known SHA-256 of "abc"
    assert D.file_fingerprint(path) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    assert D.file_fingerprint(path, block=1) == D.file_fingerprint(path)


def test_compare_tells_identical_same_content_different_and_missing():
    manifest = pd.DataFrame({"file": ["events.nc", "links.nc", "network.nc", "extra.nc"], "rows": [3, 3, 3, 3],
                             "sha256_file": ["a", "b", "c", "d"], "sha256_content": ["A", "B", "C", "D"]})
    local = pd.DataFrame({"file": ["events.nc", "links.nc", "network.nc"], "rows": [3, 3, 4],
                          "sha256_file": ["a", "x", "y"], "sha256_content": ["A", "B", "Z"]})
    assert D.compare(local, manifest) == {"events.nc": D.IDENTICAL, "links.nc": D.SAME_CONTENT,
                                          "network.nc": D.DIFFERENT, "extra.nc": D.MISSING}


def test_file_of_an_older_version_never_matches(tmp_path):
    import xarray as xr

    from src import network as W
    links = pd.DataFrame({"source": [0, 1], "target": [1, 0], "q": [0.3, 0.2], "lag_steps": [4, 8],
                          "pass_speed": True, "pass_land": True, "pass_direction": True, "pass_period": [True, False]})
    nodes = pd.DataFrame({"node_id": [0, 1], "latitude": [0.0, 2.0], "longitude": [180.0, 182.0]})
    W.write_network(links, nodes, path=tmp_path / "network.nc")
    new = D.describe(tmp_path)
    assert new.file.tolist() == ["network.nc"] and len(new.sha256_content[0]) == 64
    with xr.open_dataset(tmp_path / "network.nc") as ds:
        older = ds.load().drop_vars("link_pass_period")
    older.to_netcdf(tmp_path / "network.nc")                         # as step 6 wrote it before the period check
    old = D.describe(tmp_path)
    assert old.sha256_content[0] == ""
    assert D.compare(old, new) == {"network.nc": D.DIFFERENT}
