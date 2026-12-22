"""Masks and codes precede a single copy of every physical quantity."""

import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from sigmango.io.schema import load_schema


@pytest.fixture(scope="module")
def schema():
    return load_schema()


def test_published_development_index_matches_the_writer(schema):
    from scripts.development_index import render

    path = Path(__file__).resolve().parents[2] / "schemas" / "development_hdus.csv"
    assert render(schema) == path.read_text()
    rows = list(csv.DictReader(path.read_text().splitlines()))
    for run in ("7000", "8900"):
        gas = [r for r in rows if r["run"] == run and r["family"] == "gas"]
        assert [int(r["index"]) for r in gas] == list(range(len(gas)))
        assert [r["extname"] for r in gas[6:8]] == ["HII", "SF"]
        flag, = [r for r in gas if r["extname"] == "PYQZ_FLAG"]
        assert (flag["section"], flag["dtype"], flag["archive_fill"]) == ("quality", "int32", "-99")
        assert flag["archive_sources"] == "PYQZ_FLAG_HII|PYQZ_FLAG_SF"
        assert flag["preview_coverage"] == "HII_OR_SF"
        assert not any(r["extname"].endswith(("_SF", "_HII")) for r in gas)


@pytest.mark.parametrize("run,family", [
    ("7000", "gas"), ("8900", "gas"), ("7000", "ewha"), ("8900", "ewha"),
    ("7000", "stellar"), ("8900", "stellar"), ("7000_SFH16", "stellar"),
])
def test_development_layout(schema, run, family):
    from sigmango.io.development import development_layout

    layout = development_layout(schema, run, family)
    order = layout.order
    assert len(order) == len(set(order))
    assert order[0] == "PRIMARY"
    assert order[1:] == layout.quality + layout.measurements
    assert all(not set(k.split("_")) & {"HII", "SF", "NONHII", "NONSF", "UNCLASSIFIED1",
                                        "UNCLASSIFIED2", "UPPER"} for k in layout.measurements)
    assert not {"BINID", "BIN_ID", "V_STARS2", "SNRBIN", "HA6562_FLUX"} & set(order)
    if family == "stellar":
        assert "LOGMSTAR" in layout.measurements
        return
    if family == "ewha":
        assert layout.quality == ("CONT_HA_NPIX",)
        assert "OBS_HA6562_FLUX" in layout.measurements
        return
    assert order[:14] == (
        "PRIMARY", "KEEP", "VALID_BIN", "BALMER", "NII_BPT", "SII_BPT", "HII", "SF",
        "NONHII", "NONSF", "UNCLASSIFIED1", "UNCLASSIFIED2", "UPPER", "SUBSTITUTED",
    )
    assert {"PYQZ_FLAG", "PYQZ_VALID", "JY22_FIT_OK", "NB_VALID", "NB_OH_RELIABLE",
            "NII_K25_VALID", "NII_HA_BPT", "SII_HA_BPT"} <= set(layout.quality)
    assert layout.targets["PYQZ_FLAG_HII"] == layout.targets["PYQZ_FLAG_SF"] == "PYQZ_FLAG"
    assert order.count("PYQZ_FLAG") == 1
    assert {"HA6562_FLUX_CORR", "HA6562_FLUX_ERR_CORR", "O_H_JY22_84",
            "O_H_D16", "O_H_COMBINED_C20_ERR", "LOG_U_NEBULABAYES_CI68_HIGH",
            "NB_NLOCALMAX", "L_HA", "SFR_HA", "SIGMA_SFR", "LOG_SIGMA_SFR"} <= set(layout.measurements)
    assert ("OII7318_DETECTED" in order) == (run == "8900")
    for k, v in schema.layouts[run, family].items():
        if v.selection:
            assert k not in order
            if k not in layout.targets:
                target = v.target if v.action == "View" else "_".join(
                    part for part in k.split("_") if part != v.selection)
                assert target in layout.skipped and target not in order
                continue
            if v.scale in {"code", "boolean"} and not k.startswith("NB_NLOCALMAX_"):
                assert layout.targets[k] in layout.quality
            else:
                assert layout.targets[k] in layout.measurements
    assert layout.targets["HALPHA_SFR_CORR"] == "SFR_HA"
    assert layout.targets["HALPHA_SFR_CORR_HII"] == layout.targets["HALPHA_SFR_CORR_SF"] == "SIGMA_SFR"
    assert layout.targets["LOGSFR_SURFACE_DENSITY_UPPER"] == "LOG_SIGMA_SFR"


def test_duplicate_mask_cannot_replace_a_source_layer(schema):
    from sigmango.io.development import development_layout

    broken = replace(schema, masks={**schema.masks, "PYQZ_FLAG_HII": "accidental override"})
    with pytest.raises(ValueError, match="mask"):
        development_layout(broken, "7000", "gas")


def test_reject_broken_pair_or_cross_unit_mapping(schema):
    from sigmango.io.development import development_layout

    for change in ("missing", "unit"):
        gas = schema.layouts["7000", "gas"].copy()
        d16 = gas.pop("O_H_D16_SF")
        if change == "unit":
            gas[d16.name] = replace(d16, unit="K")
        broken = replace(schema, layouts={("7000", "gas"): gas})
        with pytest.raises(ValueError, match="O_H_D16"):
            development_layout(broken, "7000", "gas")


def test_one_flag_cannot_disappear_silently(schema):
    from sigmango.io.development import development_layout

    gas = schema.layouts["7000", "gas"].copy()
    gas.pop("PYQZ_FLAG_HII")
    broken = replace(schema, layouts={("7000", "gas"): gas})
    with pytest.raises(ValueError, match="PYQZ_FLAG"):
        development_layout(broken, "7000", "gas")


def test_archive_pair_merge_preserves_missing_support_and_rejects_conflicts():
    from sigmango.io.development import merge_regional

    masks = {"HII": np.array([[1,1,0,0]], dtype=bool), "SF": np.array([[1,0,1,0]], dtype=bool)}
    left = np.array([[1., 2., np.nan, np.nan]])
    right = np.array([[1., np.nan, 3., np.nan]])
    np.testing.assert_equal(merge_regional(left, right, masks, np.nan), [[1., 2., 3., np.nan]])
    for change in [4., np.nan]:
        right[0, 0] = change
        with pytest.raises(ValueError, match="overlap"):
            merge_regional(left, right, masks, np.nan)
    a = np.array([[1, 2, -99, -99]], dtype=np.int16)
    b = np.array([[1, -99, 3, -99]], dtype=np.int16)
    np.testing.assert_equal(merge_regional(a, b, masks, -99), [[1, 2, 3, -99]])
    b[0, 3] = 0
    with pytest.raises(ValueError, match="outside"):
        merge_regional(a, b, masks, -99)


def test_full_model_inputs_are_independent_of_regions_and_fit_success():
    from sigmango.io.development import gas_layers

    def pairs():
        return {key: (np.full((1, 6), value), np.ones((1, 6)))
                for key, value in dict(HA6562=500., HB4861=150., NII6583=50.,
                                       OIII5006=75., SII6716=50., SII6730=50.).items()}

    raw, corrected = pairs(), pairs()
    raw["HA6562"][0][0, 1] = 10.   # UPPER, still a positive input
    raw["NII6583"][1][0, 2] = 0.   # only the raw model loses this input
    corrected["HB4861"][0][0, 3] = np.nan
    raw["OI6300"] = (np.full((1, 6), 10.), np.ones((1, 6)))
    bins = np.array([[0., 1., 2., 3., 4., np.nan]])
    masks, ha = gas_layers(bins, np.array([0, 0, 0, 0, 1, 0]), raw, corrected, cut=3., noise=20.)
    np.testing.assert_equal(masks["KEEP"], [[1, 1, 1, 1, 0, 1]])
    np.testing.assert_equal(masks["VALID_BIN"], [[1, 1, 1, 1, 1, 0]])
    assert ha[0, 1] == 20.
    assert masks["UPPER"][0, 1] and masks["NONHII"][0, 1]
    assert not (masks["HII"][0, 1] or masks["SF"][0, 1])
    np.testing.assert_equal(masks["MODEL_CORR_INPUT_OK"], [[1, 1, 1, 0, 0, 0]])
    np.testing.assert_equal(masks["MODEL_RAW_INPUT_OK"], [[1, 1, 0, 1, 0, 0]])
    assert masks["NII6583_GOOD"][0, 2] and masks["NII6583_UNUSABLE"][0, 2]
    assert masks["OI6300_FAILED"][0, 0]
    assert not masks["OI6300_DETECTED"].any()
    assert all(v.dtype == bool for v in masks.values())
    assert raw["HA6562"][0][0, 1] == 10.
