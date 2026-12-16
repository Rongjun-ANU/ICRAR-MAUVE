"""Reopen the private two-band JY22 comparison without repeating the grid search."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts import check_jy22 as check
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import jy22
from sigmango.pipeline import sources


@pytest.mark.parametrize("suffix", ["spatial.npz", "check.json"])
def test_preserve_occupied_path(tmp_path, suffix):
    path = tmp_path / ("7000-" + suffix)
    path.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        check.run(tmp_path, "7000", tmp_path)
    assert path.read_bytes() == b"keep"


@pytest.mark.parametrize("band,n,passes,no_edge,extra,prior,lower_fail,aperture_pixels", [
    ("7000", 3700, 777, 732, 7, 183, 2211, (15031, 18321)),
    ("8900", 3990, 874, 823, 8, 222, 2319, (14845, 18029)),
])
def test_jy22_comparison(band, n, passes, no_edge, extra, prior, lower_fail, aperture_pixels):
    root, folder = os.getenv("SIGMANGO_REGRESSION_ROOT"), os.getenv("SIGMANGO_JY22_DIR")
    if not (root and folder):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_JY22_DIR")
    root, folder = Path(root), Path(folder)
    report = json.loads((folder / f"{band}-check.json").read_text())
    path = folder / f"{band}-spatial.npz"
    assert report["spatial_sha256"] == digest(path) and report["band"] == band
    assert report["source"] == fingerprint(sources()) and report["script"] == digest(check.__file__)
    assert report["audit_script"] == digest(check.audit.__file__)
    assert report["product_script"] == digest(check.products.__file__)
    assert report["recipe"] == jy22.recipe() and report["baseline"] == check.BASELINE
    assert report["inputs"] == digest(root / "work" / check.BASELINE / f"{band}-inputs.npz")
    graph, original, _ = check.reference(root)
    assert report["reference"] == graph["files"][band+".gas_reference"]["sha256"]
    assert check.grids(root, original)[2] == report["grid"]
    _, layers, models = check.native_inputs(root, band, graph)
    assert fingerprint(models.raw.summary()) == report["raw_batch"]
    with np.load(path, allow_pickle=False) as data:
        proof = json.loads(data["evidence"].item())
        assert proof == {k: report[k] for k in proof}
        np.testing.assert_equal(models.raw.spectra.bin_ids, data["bin_ids"])
        values = {k: data[k] for k in jy22.IMAGES}
        fit = jy22.JY22Fit(data["bin_ids"], data["ratios"], data["covariances"], values, (), models.raw)
        lower, nodes = data["chi2_lower_bound"], data["nonzero_weights"]
    ratios, covariance = check.audit._analytic(models.raw.spectra)
    np.testing.assert_allclose(fit.ratios, ratios, rtol=1.e-13, atol=1.e-15)
    np.testing.assert_allclose(fit.covariances, covariance, rtol=1.e-13, atol=0.)
    assert np.all(fit.covariances[:, 0, 1] > 0.)
    assert np.all(fit.covariances[:, :2, 2] == 0.)
    assert np.all(np.linalg.eigvalsh(covariance) > 0.)
    stats = check.statistics(fit, layers)
    assert stats == report["spatial"]["statistics"]
    assert stats["all"]["valid"] == stats["all"]["bins"] == n
    assert stats["all"]["fit_ok"] == passes and stats["all"]["fit_ok_no_edge"] == no_edge
    assert stats["extra"]["fit_ok"] == extra
    assert (lower > 25.).sum() == lower_fail and np.all(lower <= values["chi2_min"]+1.e-8)
    assert np.all(nodes > 0)
    for key in ("spatial", "aperture_checks"):
        assert set(report[key]["fields"]) == set(jy22.IMAGES)
        assert not any(c["different"] for c in report[key]["fields"].values())
        assert not report[key]["ratios"]["different"] and not report[key]["covariances"]["different"]
    for suffix in ("", "_16", "_84"):
        np.testing.assert_equal(values["o_h"+suffix], values["o_h_pre"+suffix] - .22)
    np.testing.assert_equal(values["fit_ok"] == 1, values["chi2_min"] <= 25.)
    np.testing.assert_equal((values["flag"] & 32) != 0, values["fit_ok"] == 0)
    resid = np.column_stack([values["resid_"+k] for k in ("n2", "s2", "r3")])
    np.testing.assert_allclose(values["resid_norm"], np.linalg.norm(resid, axis=1), rtol=1.e-14)
    maps, gate = fit.images(), layers["MODEL_RAW_INPUT_OK"]
    assert int(gate.sum()) == report["pixels"]
    for k, name in jy22.IMAGES.items():
        if k in jy22.INTEGERS:
            assert maps[name].dtype == np.int16 and np.all(maps[name][~gate] == -99)
        else:
            assert np.all(np.isnan(maps[name][~gate])) and np.all(np.isfinite(maps[name][gate]))
    assert np.any((maps["JY22_FIT_OK"] == 1) & ~(layers["HII"] | layers["SF"]))
    trial = report["trial"]
    assert (trial["previous"], trial["total"]) == (prior, prior+17)
    flags = set(jy22.INTEGERS.values())
    assert set(trial["quality"]) == flags and set(trial["fields"]) == set(maps)
    assert max(trial["fields"][k] for k in flags) < min(trial["fields"][k] for k in maps.keys()-flags)
    for kind, size in (("full", 17), ("selected", 34), ("archive", 34)):
        group = report["comparisons"][kind]
        assert len(group) == size
        for item in group.values():
            assert not item["coverage_changes"]
            if kind != "archive" or item["dtype"] == "int16":
                assert not item["different"]
    for region, pixels in zip(check.REGIONS, aperture_pixels, strict=True):
        ap = report["integrated"][region]
        assert ap["pixels"] == pixels == stats[region]["pixels"]
        assert ap["bins"] == stats[region]["bins"]
        f, e = np.asarray(ap["raw"])
        expected = jy22.ratios_and_covariance(f, e)
        np.testing.assert_equal(ap["ratios"], expected[0])
        np.testing.assert_equal(ap["covariance"], expected[1])
        row = jy22.infer(jy22.load_grid(), *expected)
        assert ap["results"] == row
        assert row["valid"] == 1 and row["fit_ok"] == 0 and row["flag"] == 32
        assert row["o_h_16"] == row["o_h_84"] and row["log_u_16"] == row["log_u_84"]
        assert 25. < ap["chi2_lower_bound"] <= row["chi2_min"]
