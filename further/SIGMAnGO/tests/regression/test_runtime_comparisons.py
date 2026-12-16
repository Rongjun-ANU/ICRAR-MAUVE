"""Check the private P5.19 comparisons without repeating 800 draws per bin."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts import check_model_compatibility as check
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import compatibility as compat
from sigmango.pipeline import sources


def test_refuse_substituted_model_record(tmp_path):
    (tmp_path / "models.json").write_text("{}")
    with pytest.raises(ValueError, match="Changed P5.18"):
        check.inputs(tmp_path, "7000")


@pytest.mark.parametrize("band", ["7000", "8900"])
@pytest.mark.parametrize("package", ["pyqz", "NebulaBayes"])
def test_runtime_comparison(band, package):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    folder = os.getenv("SIGMANGO_MODEL_RUNTIME_DIR")
    if not (root and folder):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_MODEL_RUNTIME_DIR")
    root = Path(root)
    result = json.loads((Path(folder) / f"{band}-{package}.json").read_text())
    assert result["baseline"] == check.BASELINE
    assert result["band"] == band and result["package"] == package
    assert result["version"] == compat.VERSIONS[package]
    assert result["sources"] == fingerprint(sources())
    assert result["checker"] == digest(check.__file__)
    with compat.model_runtime(package) as module:
        assert result["runtime_sha256"] == check.check_runtime(root, package, module)
    assert not Path(module.__file__).parent.exists()

    baseline = root / "work" / check.BASELINE
    batch = check.inputs(baseline, band)
    _, original, _ = check.reference(root)
    ids = batch.spectra.bin_ids
    assert result["bins"] == len(ids)
    previous = batch.legacy_counts > 0
    assert result["historical"] == np.count_nonzero(previous)
    if package == "pyqz":
        ids = np.r_[ids[previous], ids[~previous]]
        keys = original.PYQZ_FLOAT_FIELDS + original.PYQZ_INTEGER_FIELDS
        with np.load(baseline / f"{band}-pyqz.npz", allow_pickle=False) as saved:
            np.testing.assert_equal(ids, saved["bin_ids"])
            assert result["valid"] == np.count_nonzero(saved["valid"] == 1)
            for name in keys:
                field = result["comparisons"][name]
                assert field["dtype"] == saved[name].dtype.name
                assert field["finite"] == np.count_nonzero(np.isfinite(saved[name]))
    else:
        keys = original.NB_FLOAT_FIELDS + original.NB_INTEGER_FIELDS
    assert result["order_sha256"] == fingerprint(ids.tolist())
    assert set(result["comparisons"]) == set(keys)
    assert not result["failures"] and 0 < result["valid"] <= len(ids)
    for field in result["comparisons"].values():
        assert field["shape"] == [len(ids)]
        assert field["different"] == field["coverage_changes"] == 0
        assert field["max_abs"] == (0. if field["finite"] else None)
