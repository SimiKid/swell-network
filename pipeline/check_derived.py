#!/usr/bin/env python3
"""
Check the derived files against the manifest of the group (not a pipeline step).

`events.nc`, `links.nc` and `network.nc` are not in the repository. A member
either rebuilds them with steps 4 to 6 or copies them from another member.
This script tells whether the local files are the ones that the committed
results were made from. It compares their fingerprints with
`results/derived_files.csv`. The fingerprints are explained in
`src/derived.py`.

Usage, from the repository root:
  python pipeline/check_derived.py            compare the local files with the manifest
  python pipeline/check_derived.py --write    write the manifest from the local files

Write the manifest only after a rerun of steps 4 to 6 whose results you
commit, and commit it with them.

For each file the check prints one of:
  identical       the same bytes as the file of the manifest
  same content    other bytes, but the same events, links and filter flags (another system
                  or library version writes the file differently)
  different       the content differs: other data, other code, or an old file
  missing         the file is not in data/processed

Takes about 10 seconds. The exit code is 1 when a file is different or missing.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src import derived as D  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description="Check the derived files against results/derived_files.csv.")
    parser.add_argument("--write", action="store_true", help="write the manifest from the local files")
    args = parser.parse_args()

    local = D.describe()
    if args.write:
        missing = [name for name in D.CONTENT if name not in set(local.file)]
        if missing:
            sys.exit(f"Missing in data/processed: {', '.join(missing)}. Run steps 4 to 6 first.")
        local.to_csv(D.MANIFEST, index=False, lineterminator="\n")
        print(local.to_string(index=False))
        print(f"Written: results/{D.MANIFEST.name}")
        return

    if not D.MANIFEST.exists():
        sys.exit(f"results/{D.MANIFEST.name} is missing.")
    manifest = pd.read_csv(D.MANIFEST)
    status = D.compare(local, manifest)
    rows = local.set_index("file").rows
    for row in manifest.itertuples(index=False):
        note = ""
        if status[row.file] == D.DIFFERENT:
            note = f"  ({rows[row.file]:,} rows here, {row.rows:,} in the manifest)"
        print(f"{row.file:12s} {status[row.file]}{note}")
    bad = [name for name, s in status.items() if s in (D.DIFFERENT, D.MISSING)]
    if bad:
        sys.exit("Not the files of the manifest: " + ", ".join(bad) + ". Pull the latest code and results, then "
                 "rerun steps 4 to 6 or copy the files again.")
    print("The derived files are those of the manifest.")


if __name__ == "__main__":
    main()
