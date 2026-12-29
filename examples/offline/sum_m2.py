"""Recover the M2/R2 S1 reduced coupling from seven regional contributions."""

import csv
from math import fsum, isclose
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
# Independent whole-grid value from fields/M2_R2/S1/h010/result.json.
# Nagata & Hirose, doi:10.5281/zenodo.24347726, CC BY 4.0.
Q_GRID = -0.015303216374386553


def main():
    with (DATA / "m2_r2_s1_regions.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 7 or len({r["region"] for r in rows}) != 7:
        raise SystemExit("Expected seven distinct regions.")
    print("M2/R2 S1, 0.10 bohr, common zero, equal-radius Becke partition")
    for row in rows:
        print(f"{row['region']:<22} {float(row['q']):+.10f}")
    wings = fsum(float(row["q"]) for row in rows if row["region"].startswith("helix_wing_"))
    total = fsum(float(row["q"]) for row in rows)
    print(f"Both wings together    {wings:+.10f}")
    print(f"All seven regions      {total:+.10f}")
    print(f"Whole-grid coupling    {Q_GRID:+.10f}")
    if not isclose(total, Q_GRID, rel_tol=0.0, abs_tol=1e-12):
        raise SystemExit("Regional sum disagrees with the archived whole-grid coupling.")


if __name__ == "__main__":
    main()
