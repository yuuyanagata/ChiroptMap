#!/usr/bin/env python3
"""Source-checkout entry point for checkpoint-free Gaussian/WFX maps."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from chiroptmap.wfx_cubes import main


if __name__ == "__main__":
    main()
