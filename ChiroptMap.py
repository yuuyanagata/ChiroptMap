#!/usr/bin/env python3
"""Source-checkout entry point for ChiroptMap."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from chiroptmap.cli import main


if __name__ == "__main__":
    main()
