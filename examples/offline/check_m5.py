"""Check both grid pairs for M5/S2 using only the bundled ElOri records."""

import json
from pathlib import Path

from chiroptmap.analysis.convergence import compare_grids


DATA = Path(__file__).resolve().parent / "data"


def main():
    grids = [
        json.loads((DATA / f"m5_s2_h{h}.json").read_text(encoding="utf-8"))
        for h in ("020", "010", "005")
    ]
    print("M5/S2, ElOri, whole molecule")
    print("Grid pair (bohr)   Electric error   Magnetic error   |delta C_R|   Verdict")
    for index, (coarse, fine) in enumerate(zip(grids, grids[1:])):
        result = compare_grids(
            coarse, fine, origin="ElOri", partition="whole_molecule",
            electric_rtol=0.005, magnetic_rtol=0.0001, cancellation_atol=0.001,
        )
        measured = result["measured"]
        verdict = "PASS" if result["precision_confirmed"] else "FAIL"
        print(
            f"{result['coarse_steps_bohr'][0]:.2f} -> {result['fine_steps_bohr'][0]:.2f}"
            f"       {measured['electric_relative_vector_error']:>11.6%}"
            f"      {measured['magnetic_relative_vector_error']:>11.8%}"
            f"     {measured['C_R_absolute_difference']:.5e}   {verdict}"
        )
        expected = {
            "electric_relative_vector_error": index == 1,
            "magnetic_relative_vector_error": True,
            "C_R_absolute_difference": True,
        }
        if result["checks"] != expected or result["precision_confirmed"] != all(expected.values()):
            raise SystemExit(f"Unexpected grid decision: {result['checks']}")
    print("Reproduced both decisions. Only the first electric error exceeds its target.")


if __name__ == "__main__":
    main()
