"""
Make the repository root importable, so that the tests can import `src`.

The pipeline scripts do the same with `sys.path`. Run the tests from the
repository root with `.venv/bin/python -m pytest`.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))


def pytest_configure(config):
    config.addinivalue_line("markers", "data: needs the derived files in data/processed (skipped without them)")


@pytest.fixture(scope="session")
def real_masks():
    """
    The masks of step 2, for the few tests that check a method on the real grid.

    Almost all tests build their own small data. These ones need
    `data/processed/masks.nc`, which is not in the repository. They are
    skipped where the file is missing: on GitHub and in a fresh clone.
    """
    from src.masks import MASK_FILE, load_masks
    if not MASK_FILE.exists():
        pytest.skip("data/processed/masks.nc is missing (run pipeline/02_build_masks.py)")
    return load_masks()
