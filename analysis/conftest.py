"""pytest configuration for analysis/: puts this folder on sys.path, so that the tests import read_rules.py
whatever folder pytest is started from (for example: python -m pytest analysis/tests from the repository root)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
