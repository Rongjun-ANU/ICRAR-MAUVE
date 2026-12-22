"""Reopen the private three-run P5B acceptance record and its text table."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from sigmango import Layout, read_fresh
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest
from sigmango.pipeline import sources
from scripts.check_stellar import LABELS, WIKIS, _run, wiki_rows


@pytest.fixture(scope="module")
def accepted():
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    build = os.getenv("SIGMANGO_P5B_BUILD")
    if not (root and build):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_P5B_BUILD for the three real mass checks")
    root = Path(root)
    folder = Path(os.getenv("SIGMANGO_P5B_REPORT_DIR", root / "work" / build))
    for line in (folder / "SHA256SUMS").read_text().splitlines():
        sha, filename = line.split()
        assert Path(filename).name == filename and digest(folder / filename) == sha
    report = json.loads((folder / "report.json").read_text())
    assert report["script_sha256"] == digest(CHECKOUT / "scripts/check_stellar.py")
    inputs = [CHECKOUT / "new_redshifts", *(CHECKOUT.parent / name for name in WIKIS)]
    assert report["catalogue_inputs"] == {path.name: digest(path) for path in inputs}
    assert report["build"] == build and set(report["runs"]) == set(LABELS)
    assert {(row["expected"], row["supplied"]) for row in report["config_swaps"]} == {
        (a, b) for a in LABELS for b in LABELS if a != b}
    table = Table.read(folder / "IC3392_stellar.dat", format="ascii.ecsv")
    assert list(table["run"]) == list(LABELS) and set(table["galaxy"]) == {"IC3392"}
    assert table.meta["build"] == build
    return root, build, report, table


@pytest.mark.parametrize("label", LABELS)
def test_reference_fits_and_quick_table(accepted, label):
    root, build, report, table = accepted
    layout = Layout.from_workspace(_run(label), root)
    manifest = layout.build_dir(build) / "manifest.json"
    results = report["runs"][label]
    assert results["manifest_sha256"] == digest(manifest)
    stellar = read_fresh(manifest, "stellar")
    assert stellar.provenance["sources"] == sources()
    assert len(results["controls"]) == len(results["archive"]) == 11
    assert len(results["inherited"]) == 6
    assert results["intermediate"]["prepared_means"]["finite"] == 477
    for comparison in ("controls", "inherited", "intermediate"):
        assert all(row["status"] == "exact" for row in results[comparison].values())
    assert all(not row["coverage_changes"] for row in results["archive"].values())
    assert results["coordinates"]["max_shift_arcsec"] == 0.
    assert results["max_fraction_residual"] <= 1.e-12
    summary = stellar.metadata["integrated"]
    assert summary == results["integrated"]
    quick = table[LABELS.index(label)]
    for name, key in (("logMstar", "log_mstar"), ("logL_R", "log_l_r"), ("mag_R", "magnitude_r"),
                      ("mag_R_obs", "magnitude_r_uncorrected"),
                      ("ML_R", "ml_r"), ("n_spax", "mass_spaxels"), ("n_bin", "mass_bins")):
        assert quick[name] == summary[key]
    valid = np.isfinite(stellar.images["LOG_MSTAR"])
    mass = np.sum(10. ** stellar.images["LOG_MSTAR"][valid])
    light = np.sum(stellar.images["L_R"][valid])
    np.testing.assert_allclose([np.log10(mass), np.log10(light), mass / light],
                               [quick["logMstar"], quick["logL_R"], quick["ML_R"]], rtol=0., atol=1.e-12)
    assert valid.sum() == quick["n_spax"]
    wiki = wiki_rows(CHECKOUT.parent, CHECKOUT / "new_redshifts")["IC3392"]
    assert all(quick[k] == value for k, value in wiki.items())
    assert not stellar.masks and len(stellar.images) == 13
    assert stellar.metadata["ebv_error_source"] is None and "ML_R_ERR" not in stellar.images
    np.testing.assert_allclose(stellar.images["LOG_MSTAR_ERR"][valid],
                               .4 * stellar.images["MAG_R_CORR_ERR"][valid])
    assert layout.run.variant == stellar.provenance["run"]["variant"]


def test_stellar_pairings(accepted):
    root, build, report, table = accepted
    regular, refit, full = [report["runs"][k]["input_sha256"] for k in LABELS]
    assert regular["config"] == refit["binning_config"]
    assert regular["spatial_binning"] == refit["spatial_binning"] != full["spatial_binning"]
    for key in ("observed_cube", "lsf_data", "lsf_temp", "templates", "photometry"):
        assert regular[key] == refit[key] == full[key]
    for key in ("config", "sfh_maps", "sfh_weights"):
        assert len({regular[key], refit[key], full[key]}) == 3
    assert table["n_spax"][0] == table["n_spax"][1]
    assert table["n_bin"][0] == table["n_bin"][1]
    assert len(set(table["mag_R_obs"])) == 1
    assert table["logL_R"][0] == table["logL_R"][1]
    assert table["ML_R"][0] != table["ML_R"][1]
    assert table["logMstar"][0] != table["logMstar"][1]
    products = [read_fresh(Layout.from_workspace(_run(k), root).build_dir(build) / "manifest.json", "stellar")
                for k in ("7000", "7000_SFH16")]
    np.testing.assert_equal(*(np.isfinite(p.images["LOG_MSTAR"]) for p in products))
    np.testing.assert_equal(*(p.images["L_R"] for p in products))
