"""
Shared pytest configuration.

The helper scripts live in bin/ and are executed by Nextflow as standalone
commands, so they are not an installable package. Adding bin/ to sys.path lets
the tests import their functions directly.
"""
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "bin"
sys.path.insert(0, str(BIN))
