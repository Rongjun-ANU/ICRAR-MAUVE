"""IC3392 evidence for independent spatial and integrated pyqz inference."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts import check_pyqz, pyqz_spatial
from scripts.check_baseline import MODELS
from scripts.check_model_compatibility import BASELINE
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import pyqz
from sigmango.models.inputs import LINE_NAMES
from sigmango.pipeline import sources


def test_spatial_command_refuses_occupied_destination(tmp_path):
    path = tmp_path / "7000-spatial.npz"
    path.write_bytes(b"prior result")
    with pytest.raises(FileExistsError):
        pyqz_spatial.run(tmp_path, "7000", path)
    assert path.read_bytes() == b"prior result"


@pytest.mark.parametrize("band,n,invalid,prior,nhii,nsf", [
    ("7000", 3700, 16, 183, 15031, 18321),
    ("8900", 3990, 37, 222, 14845, 18029),
])
def test_verified_native_pyqz(band, n, invalid, prior, nhii, nsf):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    folder = os.getenv("SIGMANGO_PYQZ_DIR")
    if not root or not folder:
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_PYQZ_DIR")
    root, folder = Path(root), Path(folder)
    spatial = folder / f"{band}-spatial.npz"
    report = json.loads((folder / f"{band}-check.json").read_text())
    assert report["baseline"] == BASELINE and report["band"] == band
    assert report["source"] == fingerprint(sources()) and report["script"] == digest(check_pyqz.__file__)
    assert report["spatial"] == digest(spatial)
    graph, _ = check_pyqz.load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    assert report["reference"] == graph["files"][band + ".gas_reference"]["sha256"]
    _, layers, models = check_pyqz.native_inputs(root, band, graph)
    fit, counts, _ = check_pyqz.read_batch(root, band, models, spatial)
    assert counts == report["fields"] and set(counts) == set(MODELS)
    assert len(fit.bin_ids) == report["bins"] == n
    assert np.count_nonzero(fit.batch.legacy_counts) == report["historical"]
    assert np.count_nonzero(fit.results["valid"]) == report["valid"] == n - invalid
    assert report["flags"]["8"] == invalid and sum(report["flags"].values()) == n
    assert report["central"]["outside"] == invalid
    assert report["central"]["q_disagreements"] == 0 and report["central"]["oxygen_disagreements"] == 1
    assert report["central"]["at_least_half_outside"] == (152 if band == "7000" else 144)
    assert report["central"]["maximum_percent"] == np.nanmax(fit.results["rs_offgrid"])
    np.testing.assert_equal(fit.results["flag"] == 8, fit.results["valid"] == 0)
    assert not fit.failures and not fit.recoveries
    images = fit.images()
    assert images["PYQZ_FLAG"].dtype == np.int32 and images["PYQZ_VALID"].dtype == np.int16
    eligible = layers["MODEL_CORR_INPUT_OK"]
    np.testing.assert_equal(images["PYQZ_VALID"] != -99, eligible)
    assert int(eligible.sum()) == report["pixels"]
    finite = np.isfinite(images["O_H_PYQZ"])
    np.testing.assert_equal(finite, images["PYQZ_VALID"] == 1)
    np.testing.assert_equal(images["LOG_U_PYQZ"], images["LOG_Q_PYQZ"] - 10.47712125472)
    np.testing.assert_equal(images["LOG_U_PYQZ_ERR"], images["LOG_Q_PYQZ_ERR"])
    fraction = images["PYQZ_RS_OFFGRID"][finite]
    assert np.all((fraction >= 0.) & (fraction <= 100.))
    assert np.count_nonzero(finite & ~(layers["HII"] | layers["SF"])) > 0
    trial = report["trial"]
    assert (trial["previous"], trial["total"]) == (prior, prior + 9)
    assert set(trial["quality"]) == {"PYQZ_FLAG", "PYQZ_VALID"}
    assert set(trial["fields"]) == set(pyqz.IMAGES.values())
    positions = trial["fields"]
    assert max(positions[k] for k in trial["quality"]) < min(
        positions[k] for k in positions if k not in trial["quality"])
    comparisons = report["comparisons"]
    assert set(comparisons["full"]) == set(images)
    targets = {template.format(region) for template in MODELS.values() for region in ("HII", "SF")}
    assert set(comparisons["selected"]) == set(comparisons["archive"]) == targets
    for group in ("full", "selected"):
        assert all(not c["different"] for c in comparisons[group].values())
    for name, c in comparisons["archive"].items():
        assert not c["coverage_changes"]
        if name.startswith(("PYQZ_VALID", "PYQZ_FLAG")):
            assert not c["different"]

    assert tuple(report["lines"]) == LINE_NAMES
    raw_batch = models.raw
    for region, pixels in (("HII", nhii), ("SF", nsf)):
        region_result = report["integrated"][region]
        assert region_result["pixels"] == pixels
        assert region_result["recovered"] and region_result["recovery_reason"]
        assert region_result["results"]["valid"] == 1
        assert set(region_result["comparison"]) == set(MODELS)
        assert all(not c["different"] for c in region_result["comparison"].values())
        raw, corrected = (np.asarray(region_result[k]) for k in ("raw", "corrected"))
        assert raw.shape == corrected.shape == (2, 6)
        assert np.all(raw > 0.) and np.all(corrected > 0.)
        rows = raw_batch.rows[layers[region] & (raw_batch.rows >= 0)]
        assert len(rows) == pixels and len(np.unique(rows)) == region_result["bins"]
        for j in range(6):
            assert np.sum(raw_batch.spectra.fluxes[rows, j]) == raw[0, j]
            assert np.sqrt(np.sum(raw_batch.spectra.errors[rows, j]**2)) == raw[1, j]
        assert corrected[0, 2] / corrected[0, 0] == pytest.approx(2.86)
