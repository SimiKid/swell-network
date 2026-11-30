"""
Make the repository root importable, so that the tests can import `src`.

The pipeline scripts do the same with `sys.path`. Run the tests from the
repository root with `.venv/bin/python -m pytest`.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
