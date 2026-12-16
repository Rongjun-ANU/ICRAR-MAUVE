"""Verify combined gas products against the independent IC3392 runs."""

import json
import os
from pathlib import Path

import pytest

from scripts import check_combined_models as checks
from sigmango.io.provenance import digest, fingerprint
from sigmango.pipeline import sources


def test_guard_against_substituted_receipt(tmp_path):
    name, _ = checks.SNAPSHOTS["jy22"]
    folder = tmp_path / name
    folder.mkdir()
    (folder / "SHA256SUMS").write_text("wrong comparison\n")
    with pytest.raises(ValueError, match="receipt"):
        checks.reference_files(tmp_path, "jy22", "7000")


def test_command_protects_existing_report(tmp_path):
    path = tmp_path / "models.json"
    path.write_text("occupied")
    with pytest.raises(FileExistsError):
        checks.report(tmp_path, "trial", tmp_path / "absent", path)
    assert path.read_text() == "occupied"


@pytest.mark.parametrize("band,prior,quality,bins,valid,passed,reliable,pixels", [
    ("7000", 183, 156, 3700, 3684, 777, 1956, (15031, 18321)),
    ("8900", 222, 181, 3990, 3953, 874, 2050, (14845, 18029)),
])
def test_shared_fields_and_independent_apertures(band, prior, quality, bins, valid, passed, reliable, pixels):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    build = os.getenv("SIGMANGO_P5_BUILD")
    report = os.getenv("SIGMANGO_P5_REPORT")
    path = os.getenv("SIGMANGO_COMBINED_REPORT")
    if not (root and build and report and path):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT, SIGMANGO_P5_BUILD, SIGMANGO_P5_REPORT and SIGMANGO_COMBINED_REPORT")
    doc = json.loads(Path(path).read_text())
    assert doc["build"] == build and doc["sources"] == fingerprint(sources())
    assert doc["script"] == digest(checks.__file__) and doc["fresh"] == digest(report)
    row = checks.compare(Path(root), band, build, json.loads(Path(report).read_text())["by_band"][band])
    assert row == doc["by_band"][band]
    assert row["unchanged"] == {"gas": prior, "ewha": 4}
    assert row["gas_images"] == prior + 45 + (30 if band == "7000" else 32) and row["quality"] == quality
    assert len(row["flags"]) == 10 and len(row["measurements"]) == 35
    assert max(row["flags"].values()) < min(row["measurements"].values())
    assert row["jy22_fit_ok"] == passed and row["nb_all_reliable"] == reliable
    assert row["models"]["pyqz"]["valid"] == valid
    for method, n in (("pyqz", 9), ("nebulabayes", 19), ("jy22", 17)):
        actual = row["models"][method]
        assert actual["bins"] == bins and actual["valid_outside_pixels"] > 0
        assert len(actual["full"]) == n and len(actual["selected"]) == 2 * n
        assert not any(c["different"] for group in ("full", "selected") for c in actual[group].values())
        assert actual["archive_changed"] == {"pyqz": 12, "nebulabayes": 8, "jy22": 28}[method]
    for region, n in zip(("HII", "SF"), pixels, strict=True):
        info = row["integrated"][region]
        assert info["pixels"] == n and 0 < info["bins"] < n
        assert info["pyqz_recovery"]
        assert info["nb_pressure_reliable"] == 0 and info["nb_pressure_lower"] == "-inf"
        assert info["jy22_chi2_min"] > 25 and info["jy22_fit_ok"] == 0
        assert info["matched"] == 45
