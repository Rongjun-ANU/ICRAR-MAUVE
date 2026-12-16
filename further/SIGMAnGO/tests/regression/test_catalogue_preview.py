"""Read-only P6.2 rehearsal on the accepted IC3392 files, with real pair metadata."""

import json
import os
from pathlib import Path

from astropy.table import Table
import pytest

from scripts import catalogue_schema as cat
from scripts import check_catalogue
from sigmango.io.provenance import digest


def test_rehearsal_refuses_occupied_directory(tmp_path):
    with pytest.raises(FileExistsError):
        check_catalogue.rehearse(tmp_path / "absent", tmp_path)


def test_receipt_only_includes_portable_files(tmp_path):
    for name in ("integrated.json", "integrated.dat", "report.json", "._report.json"):
        (tmp_path / name).write_text("example")
    check_catalogue.finish(tmp_path, tmp_path / "new")
    _check_receipt(tmp_path / "new")


def _check_receipt(folder):
    sums = (folder / "SHA256SUMS").read_text().splitlines()
    assert len(sums) == 3
    assert {s.split()[1] for s in sums} == {"integrated.json", "integrated.dat", "report.json"}
    for line in sums:
        sha, name = line.split()
        assert digest(folder / name) == sha


def test_reference_links_and_display(tmp_path):
    if not (env := os.getenv("SIGMANGO_REGRESSION_ROOT")):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT for the P6.2 live example")
    root = Path(env)
    output = tmp_path / "example"
    check_catalogue.rehearse(root, output)
    _check_receipt(output)
    table, d = cat.read(output)
    mass = Table.read(root / "work" / check_catalogue.STARS / "IC3392_stellar.dat", format="ascii.ecsv")
    assert list(table["galaxy"]) == ["IC3392"] * 3 + ["NGC4567", "NGC4568"]
    assert len(d["runs"]) == 7
    assert all(table["OH_M13"].mask)
    assert all(table["logMstar"].mask[3:])
    assert table["z"][3] != table["z"][4]
    assert table["wiki_logMstar"][3] != table["wiki_logMstar"][4]
    for i, obs in enumerate(table[:3]):
        link = cat.resolve(d, obs, "logMstar")
        assert link["value"] == mass["logMstar"][i]
        assert link["aperture"]["n_spax"] == mass["n_spax"][i]
        assert link["aperture"]["n_bin"] == mass["n_bin"][i]
        assert link["run"]["build"] == check_catalogue.STARS
        for column in ("logSFR", "logSFR_HII", "logSFR_SF"):
            rate = cat.resolve(d, obs, column)
            assert rate["run"]["build"] == check_catalogue.GAS
            assert rate["value"] is not None
        for name in cat.PROPS:
            assert cat.resolve(d, obs, name)["value"] == mass[name][i]
    for column in ("logSFR", "logSFR_HII", "logSFR_SF"):
        assert cat.resolve(d, table[0], column)["result_id"] == cat.resolve(d, table[1], column)["result_id"]
    models = [r for r in d["results"].values() if r["method_id"] in ("pyqz", "nebulabayes", "jy22")]
    assert len(models) == 12 and sum(len(r["values"]) for r in models) == 180
    for r in models:
        ap = d["apertures"][r["aperture_id"]]
        assert ap["support"] == "common6" and ap["n_bin"] < ap["n_spax"] <= ap["n_selected"]
        if r["method_id"] == "pyqz":
            assert r["diagnostics"]["recovery_reason"]
        elif r["method_id"] == "nebulabayes":
            assert r["values"]["log_pk_ci68_low"] == "-inf"
        else:
            assert r["values"]["valid"] == 1 and r["values"]["fit_ok"] == 0
    report = json.loads((output / "report.json").read_text())
    for name, sha in report["files"].items():
        assert digest(output / name) == sha
    assert len(report["manifests"]) == 5
