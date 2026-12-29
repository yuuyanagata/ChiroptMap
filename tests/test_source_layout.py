"""Check provenance for installed packages and both supported source layouts."""
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from chiroptmap.analysis import stream


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("wrapper", [
    "ChiroptMap.py", "gaussian_wfx_transition_cubes.py", "orca_transition_cubes.py",
])
def test_checkout_wrapper_from_another_directory(wrapper, tmp_path):
    result = subprocess.run(
        [sys.executable, "-B", str(ROOT / wrapper), "--help"],
        cwd=tmp_path, capture_output=True, check=True,
    )
    assert b"usage:" in result.stdout.lower()


@pytest.mark.parametrize("layout", ["src/chiroptmap", "chiroptmap"])
def test_repo_checks_sources_against_the_imported_package(layout, tmp_path):
    checkout = tmp_path / layout
    checkout.mkdir(parents=True)
    running = stream.field_sources()
    assert all(source.is_file() and source.parent == stream.PACKAGE_DIR for source in running)
    for source in running:
        shutil.copyfile(source, checkout / source.name)
    assert stream.field_sources(tmp_path) == running
    (checkout / "wfx.py").write_text("# different implementation", encoding="utf-8")
    with pytest.raises(ValueError, match="wfx.py"):
        stream.field_sources(tmp_path)


def test_explicit_missing_repo_cannot_fall_back_to_installed_sources(tmp_path):
    with pytest.raises(FileNotFoundError):
        stream.field_sources(tmp_path)
