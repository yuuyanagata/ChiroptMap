"""Verify the offline examples using the package selected by the test run."""

from pathlib import Path
import runpy


DEMO = Path(__file__).resolve().parents[1] / "examples" / "offline"


def test_m5_two_grid_decisions(capsys):
    runpy.run_path(str(DEMO / "check_m5.py"), run_name="__main__")
    lines = [line.split() for line in capsys.readouterr().out.splitlines() if "->" in line]
    assert lines == [
        ["0.20", "->", "0.10", "3.521091%", "0.00814579%", "1.42938e-04", "FAIL"],
        ["0.10", "->", "0.05", "0.257315%", "0.00070618%", "1.36402e-05", "PASS"],
    ]


def test_m2_seven_region_sum(capsys):
    runpy.run_path(str(DEMO / "sum_m2.py"), run_name="__main__")
    lines = [line.split() for line in capsys.readouterr().out.splitlines()]
    assert ["central_ring_with_H", "+0.0230189759"] in lines
    assert ["Both", "wings", "together", "-0.0302480920"] in lines
    assert ["All", "seven", "regions", "-0.0153032164"] in lines
    assert ["Whole-grid", "coupling", "-0.0153032164"] in lines
