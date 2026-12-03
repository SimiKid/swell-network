"""
Fingerprints of the derived files, to check that two group members hold the same ones.

The pipeline uses no random numbers. From the same data and the same code,
every member gets the same events, links and network. The three files are too
large for Git (60 to 100 MB each), so they are shared as copies or rebuilt.
Either way a member should be able to check that the local files are the ones
the committed results were made from.

The manifest `results/derived_files.csv` holds two fingerprints (SHA-256) of
each file:

- of the file, byte for byte. Equal fingerprints mean identical files.
- of its content: the whole numbers that define the result. For the events
  these are the node and the time step of every event, for the links the two
  nodes, the delay and the window of every link, and for the network the two
  nodes, the delay and the four flags of every link (the three filters and
  the period check). Whole numbers are stored exactly, so this fingerprint
  is the same on every system. The
  bytes of a file can differ between systems although the content is the
  same, because another version of a library compresses differently or
  rounds the last digit of a sine differently.

A SHA-256 fingerprint is a number of 64 hexadecimal digits that is computed
from the data. Any change of the data changes it, so equal fingerprints mean
equal data for every practical purpose.
"""
import hashlib

import numpy as np
import pandas as pd

from src.era5 import PROCESSED, RESULTS

MANIFEST = RESULTS / "derived_files.csv"

# The derived files and the columns that define their content. All are whole numbers or flags.
CONTENT = {
    "events.nc": ("node_id", "step"),
    "links.nc": ("source", "target", "lag_steps", "window_steps"),
    "network.nc": ("source", "target", "lag_steps", "pass_speed", "pass_land", "pass_direction", "pass_period"),
}

IDENTICAL = "identical"
SAME_CONTENT = "same content"
DIFFERENT = "different"
MISSING = "missing"


def file_fingerprint(path, block=1 << 20):
    """SHA-256 of a file, read in blocks of 1 MB."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(block):
            digest.update(chunk)
    return digest.hexdigest()


def content_fingerprint(table, columns):
    """
    SHA-256 of the named columns of a table, in the order of its rows.

    Every column is turned into 64-bit integers first, so the result does not
    depend on the number type that a file or a system uses for it (int32,
    int64, bool).
    """
    digest = hashlib.sha256()
    for name in columns:
        digest.update(name.encode())
        digest.update(np.ascontiguousarray(table[name].to_numpy()).astype("<i8").tobytes())
    return digest.hexdigest()


def load_table(name, folder=PROCESSED):
    """The table of one derived file: events, significant links, or all links with their filter flags."""
    path = folder / name
    if name == "events.nc":
        from src.events import load_events
        return load_events(path)[0]
    if name == "links.nc":
        from src.links import load_links
        return load_links(path)[0]
    if name == "network.nc":
        from src.network import load_network
        return load_network(path, filters=())[0]
    raise ValueError(f"Unknown derived file: {name}")


def describe(folder=PROCESSED):
    """
    One row per derived file that exists in `folder`: rows, fingerprint of the file and of its content.

    A file that lacks one of its content columns was written by an older
    version of its step. Its content fingerprint is left empty, so it never
    matches the manifest.
    """
    rows = []
    for name, columns in CONTENT.items():
        if not (folder / name).exists():
            continue
        table = load_table(name, folder)
        complete = all(column in table.columns for column in columns)
        rows.append({"file": name, "rows": len(table), "sha256_file": file_fingerprint(folder / name),
                     "sha256_content": content_fingerprint(table, columns) if complete else ""})
    return pd.DataFrame(rows, columns=["file", "rows", "sha256_file", "sha256_content"])


def compare(local, manifest):
    """
    Compare the local files with the manifest. Returns one status per file of the manifest.

    `identical`: the same bytes. `same content`: other bytes, but the same
    events, links or flags. `different`: the content differs. `missing`: the
    file is not there.
    """
    local = local.set_index("file")
    status = {}
    for row in manifest.itertuples(index=False):
        if row.file not in local.index:
            status[row.file] = MISSING
        elif local.sha256_file[row.file] == row.sha256_file:
            status[row.file] = IDENTICAL
        elif local.sha256_content[row.file] == row.sha256_content:
            status[row.file] = SAME_CONTENT
        else:
            status[row.file] = DIFFERENT
    return status
