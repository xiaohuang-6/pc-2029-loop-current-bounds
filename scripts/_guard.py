"""Shared execution guard for PC-2029 scripts.

Refuses Python optimization flags (-O, -OO, PYTHONOPTIMIZE) with exit code 2
so that assertions cannot be stripped during verification runs.
"""
from __future__ import annotations

import os
import sys


def enforce_unoptimized() -> None:
    """Exit with status 2 if Python optimization is active."""
    if (not __debug__) or (sys.flags.optimize != 0) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
        sys.stderr.write(
            "ERROR: Refusing to run with Python optimization enabled (-O / PYTHONOPTIMIZE).\n"
        )
        sys.exit(2)


enforce_unoptimized()
