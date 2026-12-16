"""P5.18 checks on saved six-line spectra and the private pyqz control run."""

from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts.check_baseline import MODELS
from scripts.check_model_inputs import COLUMNS, PREVIOUS, save_arrays
from sigmango import Layout, Run, read_fresh
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.pipeline import sources


def test_snapshot_keeps_signed_flags_and_refuses_overwrite(tmp_path):
    target = tmp_path / "control.npz"
    fields = dict(flag=np.array([91234, -99], np.int32), z=np.array([8.5, np.nan]),
                  names=np.asarray(LINE_NAMES))
    assert save_arrays(target, fields) == digest(target)
    with np.load(target, allow_pickle=False) as saved:
        assert saved["flag"].dtype == np.int32
        np.testing.assert_equal(saved["flag"], [91234, -99])
    with pytest.raises(FileExistsError):
        save_arrays(target, fields)


@pytest.mark.parametrize("band,full,legacy,pixels,historical,shifted", [
    ("7000", 3700, 2473, 91418, 18321, 2113),
    ("8900", 3990, 2679, 91232, 18029, 2255),
])
def test_input_and_order_evidence(band, full, legacy, pixels, historical, shifted):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    build = os.getenv("SIGMANGO_P5_BUILD")
    report = os.getenv("SIGMANGO_MODEL_REPORT")
    if not (root and build and report):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT, SIGMANGO_P5_BUILD and SIGMANGO_MODEL_REPORT")
    folder = Path(report).parent
    doc = json.loads(Path(report).read_text())
    assert doc["build"] == build and doc["previous"] == PREVIOUS and doc["sources"] == fingerprint(sources())
    for key, expected in doc["scripts"].items():
        assert digest(CHECKOUT / "scripts" / (key + ".py")) == expected
    row = doc["by_band"][band]
    layout = Layout.from_workspace(Run("IC3392", band), Path(root))
    manifest = layout.build_dir(build) / "manifest.json"
    assert digest(manifest) == row["products"]["manifest"]
    assert digest(layout.build_dir(PREVIOUS) / "manifest.json") == row["products"]["previous_manifest"]
    assert row["products"]["unchanged"] == {"gas": 183 if band == "7000" else 222, "ewha": 4}
    gas = read_fresh(manifest, "gas")
    summary = gas.metadata["model_inputs"]
    assert summary == row["summary"]
    # The two selections coincide on IC3392. Synthetic tests exercise unequal support.
    np.testing.assert_equal(gas.masks["MODEL_CORR_INPUT_OK"], gas.masks["MODEL_RAW_INPUT_OK"])
    assert set(row["files"]) == {f"{band}-inputs.npz", f"{band}-pyqz.npz"}
    for filename, checksum in row["files"].items():
        assert checksum == digest(folder / filename)
    with np.load(folder / f"{band}-inputs.npz", allow_pickle=False) as data:
        assert tuple(data["line_names"]) == LINE_NAMES
        for key, mask in (("raw", "MODEL_RAW_INPUT_OK"), ("corrected", "MODEL_CORR_INPUT_OK")):
            checks = row["checks"][key]
            assert len(checks) == 22 and all(not r["different"] for r in checks.values())
            assert summary[key]["bins"] == full and summary[key]["legacy_bins"] == legacy
            assert summary[key]["new_bins"] == full - legacy
            assert summary[key]["pixels"] == pixels and summary[key]["legacy_pixels"] == historical
            assert summary[key]["new_pixels"] == pixels - historical and summary[key]["shared_bins"] == 0
            for col in (*COLUMNS, "legacy_counts", "rows"):
                values = data[key + "_" + col]
                assert sha256(values.astype(values.dtype.newbyteorder("<"), copy=False).tobytes()).hexdigest() == (
                    summary[key]["sha256"][col])
            ids = data[key + "_bin_ids"]
            assert len(ids) == full and np.all(np.diff(ids) > 0)
            rows = data[key + "_rows"]
            eligible = gas.masks[mask]
            np.testing.assert_equal(rows >= 0, eligible)
            np.testing.assert_equal(np.bincount(rows[eligible]), data[key + "_pixel_counts"])
            old = eligible & (gas.masks["HII"] | gas.masks["SF"])
            counts = data[key + "_legacy_counts"]
            np.testing.assert_equal(np.bincount(rows[old], minlength=full), counts)
            for name in ("fluxes", "errors"):
                values = data[key + "_" + name]
                assert values.shape == (full, 6) and np.all(np.isfinite(values) & (values > 0))
                if key == "corrected":
                    suffix = "_FLUX_CORR" if name == "fluxes" else "_FLUX_ERR_CORR"
                    for j, line in enumerate(LINE_NAMES):
                        np.testing.assert_equal(values[rows[eligible], j], gas.images[line + suffix][eligible])
        expected_order = np.r_[ids[counts > 0], ids[counts == 0]]
    assert all(not v["different"] for v in row["transformations"].values())
    stats = row["pyqz"]
    assert (stats["seed"], stats["draws"], stats["processes"]) == (20260823, 800, 1)
    assert stats["shifted_if_sorted"] == shifted
    assert stats["historical_bins"] == legacy and stats["extra_bins"] == full - legacy
    assert set(stats["compared"]) == MODELS.keys()
    assert all(not v["different"] and v["shape"] == [legacy] for v in stats["compared"].values())
    for method in ("PYQZ", "NB", "JY22"):
        for region in ("HII", "SF"):
            assert not row["archive"][f"{method}_VALID_{region}_support"]["different"]
    with np.load(folder / f"{band}-pyqz.npz", allow_pickle=False) as fitted:
        np.testing.assert_equal(fitted["bin_ids"], expected_order)
        assert sha256(expected_order.astype("<i8", copy=False).tobytes()).hexdigest() == summary["pyqz_order_sha256"]
        assert fitted["flag"].dtype == np.int32
        assert np.isin(fitted["valid"], [0, 1]).all()
        for name in MODELS:
            assert fitted[name].shape == (full,)
        assert np.count_nonzero(fitted["valid"][:legacy]) == stats["legacy_valid"] > 0
        assert np.count_nonzero(fitted["valid"][legacy:]) == stats["extra_valid"] > 0
        finite = np.logical_and.reduce([np.isfinite(fitted[k]) for k in ("o_h", "o_h_err", "log_q", "log_q_err")])
        np.testing.assert_equal(fitted["valid"] == 1, finite)
