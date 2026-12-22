"""The quality check must detect a lost mask, a changed offset or a substituted reference."""

import csv
from types import SimpleNamespace

import numpy as np
import pytest

from scripts import check_masks as checks
from sigmango.io.inputs import CHECKOUT
from sigmango.metallicity.curti20 import calculate_v1
from sigmango.metallicity.strong_lines import abundances
from sigmango.regions import select_regions


def quality():
    fluxes = {"HA6562": 500., "HB4861": 100., "NII6583": 50.,
              "OIII5006": 75., "SII6716": 50., "SII6730": 50.}
    raw = {k: (np.full((1, 3), v), np.ones((1, 3))) for k, v in fluxes.items()}
    raw["HB4861"][0][0, 1] = 0.
    raw["NII6583"][0][0, 2] = np.nan
    reg = select_regions(raw, raw)
    values, flags = abundances(raw)
    c20 = calculate_v1(raw, values["O_H_D16"])
    m = {**reg.masks, **reg.classes, **reg.diagnostics, **flags, "KEEP": np.ones((1, 3), bool)}
    for key, q in reg.quality.items():
        m[key + "_GOOD"] = q.good
        m[key + "_BAD"] = q.bad
    m.update({k: v for k, v in c20.items() if v.dtype == bool})
    return m


def test_boolean_capture_scope_and_integrity():
    maps = quality()
    reference = {k: v.copy() for k, v in checks.original_states(maps).items()}
    assert len(checks.compare_states(maps, reference)) == 146
    np.testing.assert_equal(reference["upper_mask"], [[True, True, False]])
    np.testing.assert_equal(maps["PG16_UPPER"], [[True, False, False]])
    np.testing.assert_equal(reference["mask_N2_left_HII"], [[True, False, False]])
    maps["NII_BPT_LEFT"][0, 0] = 2
    with pytest.raises(ValueError, match="mask_N2_left"):
        checks.compare_states(maps, reference)
    del reference["mask_N2_left_HII"]
    with pytest.raises(ValueError, match="inventory"):
        checks.compare_states(maps, reference)


def test_mask_index_covers_the_original_driver_and_only_quality_inputs():
    from scripts.mask_index import render

    content = render()
    assert content == (CHECKOUT / "schemas/legacy_masks.csv").read_text()
    rows = list(csv.DictReader(content.splitlines()))
    names = {row["original_name"] for row in rows}
    assert names == checks.original_states(quality()).keys() and len(rows) == len(names)
    for row in rows:
        assert row["source"].startswith("SFR+Z.py:") and row["dtype"] == "bool"
        assert row["quality_expression"]
    expressions = {row["original_name"]: row["quality_expression"] for row in rows}
    assert expressions["mask_N2_left_Comp"] == "(NII_BPT_LEFT == 2)"
    assert expressions["mask_HII"] == "HII"
    assert expressions["upper_mask"] == "(PG16_UPPER | (PG16_LOG_INF == 1))"


def test_missing_signed_model_codes_cannot_trigger_exception_bits():
    bins = np.array([[1., 2., 3., 4.]])
    support = bins < 4
    maps = dict(PYQZ_EXCEPTION=bins == 2, MODEL_RAW_INPUT_OK=support, MODEL_CORR_INPUT_OK=support,
                PYQZ_FLAG=np.array([[0, -99, 8, -99]]), NB_FLAG=np.array([[17, 1, 0, -99]]),
                JY22_FLAG=np.array([[32, 0, 16, -99]]))
    models = {method: {"failures": [[i, "error"]]} for method, i in (("pyqz", 2), ("nebulabayes", 1), ("jy22", 3))}
    gas = SimpleNamespace(images=maps, metadata={"models": models})
    counts = checks.model_exceptions(gas, bins)
    assert all(c == {"bins": 1, "pixels": 1} for c in counts.values())
    maps["NB_FLAG"][0, 0] = 0
    with pytest.raises(ValueError, match="nebulabayes"):
        checks.model_exceptions(gas, bins)


def test_checked_output_and_previous_manifest(tmp_path):
    receipt = tmp_path / "work" / checks.PREVIOUS / "summary.json"
    receipt.parent.mkdir(parents=True)
    receipt.write_text("foreign")
    with pytest.raises(ValueError, match="summary"):
        checks.previous_manifest(tmp_path, "8900")
    with pytest.raises(FileExistsError):
        checks.report(tmp_path, "trial", tmp_path, receipt)
    assert receipt.read_text() == "foreign"
    with pytest.raises(ValueError):
        checks.additions("7000_SFH16")


def test_old_field_validation_rejects_substitutions_before_grid_check():
    old = SimpleNamespace(images={"x": np.array([[1., 0.]])}, metadata={"recipe": "original"})
    trial = SimpleNamespace(images={"x": np.array([[1., -0.]]), "flag": np.array([[1, 0]])},
                            metadata=old.metadata.copy())
    with pytest.raises(ValueError, match="x differs"):
        checks.unchanged(old, trial, {"flag"})
    trial.images["x"] = old.images["x"]
    with pytest.raises(ValueError, match="inventory"):
        checks.unchanged(old, trial, {"flag", "unexpected"})
    trial.metadata["recipe"] = "other"
    with pytest.raises(ValueError, match="metadata"):
        checks.unchanged(old, trial, {"flag"})
