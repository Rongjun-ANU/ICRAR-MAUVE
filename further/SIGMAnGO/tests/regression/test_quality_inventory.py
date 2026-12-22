"""Check the seven IC3392 quality sections and the selection rules in the guide."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts import check_masks, quality_inventory
from scripts.check_combined_models import FLAGS
from sigmango import Layout, Run, plan_run, read_fresh
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import imported_gas_name
from sigmango.metallicity.curti20 import METHODS
from sigmango.nebular.lines import spatial_bins
from sigmango.pipeline import sources


@pytest.fixture(scope="module")
def saved():
    env = ["SIGMANGO_REGRESSION_ROOT", "SIGMANGO_P5_BUILD", "SIGMANGO_QUALITY_REPORT"]
    if not all(os.getenv(k) for k in env):
        pytest.skip("Set " + ", ".join(env))
    data = json.loads(Path(os.environ[env[2]]).read_text())
    assert data["script"] == digest(quality_inventory.__file__)
    assert set(data["products"]) == {"7000.stellar", "7000_SFH16.stellar", "8900.stellar",
                                     "7000.gas", "8900.gas", "7000.ewha", "8900.ewha"}
    return Path(os.environ[env[0]]), os.environ[env[1]], data["products"]


def test_held_stellar_and_ew_sections(saved):
    root, build, products = saved
    mass = "P5B-IC3392-20261214-v1"
    receipt = root / "work" / mass / "report.json"
    assert digest(receipt) == "8e5924ed2fbf495f8a7ee798e2efb6ef7056a9c7db855fbee3b0024d0cac6c07"
    accepted = json.loads(receipt.read_text())["runs"]
    cube_photometry = None
    for label in ("7000", "7000_SFH16", "8900"):
        band, _, variant = label.partition("_")
        layout = Layout.from_workspace(Run("IC3392", band, variant or "regular"), root)
        path = layout.build_dir(mass) / "manifest.json"
        assert digest(path) == accepted[label]["manifest_sha256"]
        result = quality_inventory.inventory(path, "stellar")
        assert result == products[label + ".stellar"]
        assert len(result["fields"]) == 5
        assert result["fields"]["STELLAR_EBV_ERR_USED"]["counts"] == {"0": result["pixels"]}
        assert result["fields"]["STELLAR_MASS_VALID"]["counts"]["1"] == (94891 if band == "7000" else 94575)
        stellar = read_fresh(path, "stellar")
        source = plan_run(layout, mass, ["stellar"]).inputs["spatial_binning"]
        assert digest(source) == stellar.provenance["inputs"]["spatial_binning"]["sha256"]
        bins, _ = spatial_bins(source)
        binned = np.isfinite(bins) & (bins >= 0)
        masks = stellar.masks
        photo = stellar.metadata["photometry"]
        if cube_photometry is None:
            cube_photometry = masks["PHOT_VALID"]
        np.testing.assert_equal(cube_photometry, masks["PHOT_VALID"])
        assert masks["PHOT_VALID"].sum() == photo["phot_valid_pixels"]
        np.testing.assert_equal(masks["PHOT_BIN_VALID"], binned & masks["PHOT_VALID"])
        np.testing.assert_equal(masks["PHOT_BIN_VALID"], np.isfinite(stellar.images["MAGNITUDE_R_UNCORRECTED"]))
        np.testing.assert_equal(masks["STELLAR_MASS_VALID"], np.isfinite(stellar.images["LOGMSTAR"]))
        assert stellar.metadata["ebv_error_source"] is None and not masks["STELLAR_EBV_ERR_USED"].any()
        assert photo["stat_pixels"] == masks["PHOT_BIN_VALID"].sum() and photo["scatter_bins"] == 0
        np.testing.assert_equal(masks["PHOT_USE_STAT"], masks["PHOT_BIN_VALID"])
        assert len(np.unique(bins[masks["PHOT_USE_STAT"]])) == photo["stat_bins"]
        if not variant:
            current = quality_inventory.inventory(layout.build_dir(build) / "manifest.json", "ewha")
            assert current == products[band + ".ewha"]
            assert list(current["fields"]) == ["CONT_HA_NPIX"]
            assert current["fields"]["CONT_HA_NPIX"]["maximum"] == (23287 if band == "7000" else 21054)
            ew = read_fresh(layout.build_dir(build) / "manifest.json", "ewha")
            assert digest(source) == ew.provenance["inputs"]["spatial_binning"]["sha256"]
            assert ew.metadata["fallback_velocity_bins"] == ew.metadata["bins_without_samples"] == 0
            counts, continuum = ew.images["CONT_HA_NPIX"], ew.images["CONT_HA_MEAN"]
            np.testing.assert_equal(counts > 0, binned)
            np.testing.assert_equal(np.isfinite(continuum), counts > 0)
            _, first, index = np.unique(bins[binned], return_index=True, return_inverse=True)
            np.testing.assert_equal(counts[binned], counts[binned][first][index])
            good = np.isfinite(ew.images["OBS_HA6562_FLUX"]) & np.isfinite(continuum) & (continuum > 0)
            np.testing.assert_equal(np.isfinite(ew.images["PROXY_EWHA"]), good)


@pytest.mark.parametrize("band", ["7000", "8900"])
def test_flags_and_mask_algebra(saved, band):
    root, build, products = saved
    layout = Layout.from_workspace(Run("IC3392", band), root)
    manifest = layout.build_dir(build) / "manifest.json"
    row = products[band + ".gas"]
    assert row["manifest"] == digest(manifest)
    gas = read_fresh(manifest, "gas")
    masks, images = gas.masks, gas.images
    info = json.loads(manifest.read_text())["products"]["gas"]
    assert info["sha256"] == row["product"]
    assert list(row["fields"]) == info["quality"]
    codes = {"NII_HA_BPT", "SII_HA_BPT", "NII_BPT", "SII_BPT", "COMBINED_C20_METHOD",
             "COMBINED_C20_NMETHOD", *(f"C20_{k}_NROOT" for k in METHODS)}
    assert check_masks.BOOLEAN <= masks.keys()
    assert set(map(imported_gas_name, info["quality"])) == masks.keys() | FLAGS | codes | check_masks.additions(band)
    assert len(masks) == (119 if band == "7000" else 142)
    assert len(info["quality"]) == (156 if band == "7000" else 181)
    assert set(info["order"]) - set(info["quality"]) == set(info["order"][len(info["quality"]):])
    for index, (name, entry) in enumerate(row["fields"].items(), 1):
        values = images[imported_gas_name(name)]
        assert entry == dict(hdu=index, **quality_inventory.distribution(name, values))
        assert sum(entry["counts"].values()) == row["pixels"] == values.size

    for line in gas.metadata["coverage"]["lines"]:
        valid = ~masks[line + "_UNUSABLE"]
        np.testing.assert_equal(masks[line + "_DETECTED"], valid & masks[line + "_GOOD"])
        np.testing.assert_equal(masks[line + "_FAILED"], valid & masks[line + "_BAD"])
        np.testing.assert_equal(masks[line + "_DETECTED"] | masks[line + "_FAILED"], valid)
    np.testing.assert_equal(masks["BALMER"], masks["HA6562_GOOD"] & masks["HB4861_GOOD"])
    np.testing.assert_equal(masks["UPPER"], masks["HA6562_BAD"] | (masks["HA6562_GOOD"] & masks["HB4861_BAD"]))
    np.testing.assert_equal(masks["SUBSTITUTED"], ~masks["BALMER"] & np.isfinite(images["HA_SFR_INPUT"]))
    np.testing.assert_equal(masks["SII_DENSITY_VALID"], masks["SII6716_DETECTED"] & masks["SII6730_DETECTED"])
    for name in ("NII_BPT", "SII_BPT"):
        assert set(np.unique(images[name])) <= {-1, 0, 1, 2, 3}
    for region, other, unclassified in (("SF", "NONSF", "UNCLASSIFIED1"), ("HII", "NONHII", "UNCLASSIFIED2")):
        assert not (masks[region] & masks[other]).any()
        np.testing.assert_equal(masks[unclassified], masks["BALMER"] & ~(masks[region] | masks[other]))
    # These counts come from the independent frozen two-diagram control.
    targets = {"7000": {"HII": (15088, 2766, 57), "SF": (18378, 4938, 57)},
               "8900": {"HII": (14845, 2989, 0), "SF": (18029, 5283, 0)}}
    for region, (pixels, missed, excluded) in targets[band].items():
        nii = (1,) if region == "HII" else (1, 2)
        intersection = np.isin(images["NII_BPT"], nii) & (images["SII_BPT"] == 1)
        assert masks[region].sum() == pixels
        assert not (intersection & ~masks[region]).any()
        assert (masks[region] & ~intersection).sum() == missed
        assert (masks[region] & ~masks["MODEL_RAW_INPUT_OK"]).sum() == excluded
        assert gas.metadata["integrated"][region]["pixels"] == pixels - excluded
    assert (masks["NONHII"] & masks["UPPER"]).sum() == (20960 if band == "7000" else 18488)
    if band == "7000":
        source = plan_run(layout, build, ["gas"]).inputs["spatial_binning"]
        assert digest(source) == gas.provenance["inputs"]["spatial_binning"]["sha256"]
        bins, _ = spatial_bins(source)
        excluded = masks["HII"] & ~masks["MODEL_RAW_INPUT_OK"]
        np.testing.assert_equal(excluded, masks["SF"] & ~masks["MODEL_RAW_INPUT_OK"])
        np.testing.assert_equal(np.unique(bins[excluded]), [2775])
        assert (images["SII6730_FLUX_CORR"][excluded] == 0.).all()
        assert (images["SII6716_FLUX_CORR"][excluded] > 0.).all()
    for method in METHODS:
        roots = images[f"C20_{method}_NROOT"]
        assert (roots >= -1).all()
        assert not (masks[f"O_H_{method}_C20_VALID"] & (roots <= 0)).any()
        label = "O3S2_RS32" if method in ("O3S2", "RS32") else method
        assert not (masks[f"O_H_{method}_C20_VALID"] & ~masks[f"C20_{label}_INPUT_OK"]).any()
    n = images["COMBINED_C20_NMETHOD"]
    np.testing.assert_equal(n > 0, images["COMBINED_C20_METHOD"] >= 0)
    np.testing.assert_equal(n > 0, masks["O_H_COMBINED_C20_VALID"])
    for key in ("PYQZ_VALID", "NB_VALID", "JY22_VALID"):
        support = masks["MODEL_RAW_INPUT_OK" if key == "JY22_VALID" else "MODEL_CORR_INPUT_OK"]
        np.testing.assert_equal(images[key] != -99, support)
    evaluated = images["JY22_VALID"] == 1
    np.testing.assert_equal(images["JY22_FIT_OK"][evaluated] == 1, images["JY22_CHI2_MIN"][evaluated] <= 25.)


@pytest.mark.parametrize("band", ["7000", "8900"])
def test_control_record_and_reconstruction_from_leading_hdus(saved, band):
    root, build, products = saved
    folder = Path(os.environ["SIGMANGO_QUALITY_REPORT"]).parent
    result = json.loads((folder / "masks.json").read_text())
    assert result["build"] == build and result["previous"] == check_masks.PREVIOUS
    assert result["prior_summary"] == check_masks.SUMMARY and result["sources"] == fingerprint(sources())
    assert set(result["scripts"]) == {"check_masks", "check_solver_flags", "fresh_control"}
    for name, sha in result["scripts"].items():
        assert digest(CHECKOUT / "scripts" / (name + ".py")) == sha
    row = result["by_band"][band]
    summary = json.loads((folder / "summary.json").read_text())
    assert {k: summary["controls"][k] for k in row["controls"]} == row["controls"]
    assert row["unchanged"] == {"gas": 228 if band == "7000" else 267, "ewha": 4}
    assert row["prior"] == digest(check_masks.previous_manifest(root, band))
    manifest = Layout.from_workspace(Run("IC3392", band), root).build_dir(build) / "manifest.json"
    assert row["manifest"] == digest(manifest) == products[band + ".gas"]["manifest"]
    gas = read_fresh(manifest, "gas")
    info = products[band + ".gas"]["fields"]
    assert row["hdu"] == check_masks.check_headers(manifest, band, gas)
    assert len(row["hdu"]) == (30 if band == "7000" else 32)
    states = check_masks.original_states({key: gas.images[key] for key in map(imported_gas_name, info)})
    assert len(states) == 146 and row["original_true"] == {k: int(v.sum()) for k, v in states.items()}
    check_masks.check_invariants(gas.images)
    assert row["solvers"] == {k: info[k]["counts"] for k in check_masks.solver_flags(band)}
    assert all(e == {"bins": 0, "pixels": 0} for e in row["exceptions"].values())
    inf = gas.images["PG16_LOG_INF"] == 1
    assert row["positive_infinity"] == inf.sum() == (1813 if band == "7000" else 1824)
    assert (gas.images["HB4861_FLUX_CORR"][inf] == 0).all()
    assert not np.any(inf & (gas.masks["BALMER"] | gas.masks["O_H_PG16_SCAL_VALID"]))
    assert not np.isfinite(gas.images["O_H_PG16_SCAL"][inf]).any()
    for key in check_masks.solver_flags(band):
        flag = gas.images[key]
        assert flag.dtype.name == "int16"
        assert np.all((flag == -99) | ((flag >= 0) & (flag <= (127 if key.startswith("NE_") else 511))))
        if not key.startswith("NE_"):
            value = gas.images["O_PLUS_NII_OII7325" if key == "O_PLUS_SOLVER_FLAG" else key.removesuffix("_SOLVER_FLAG")]
            np.testing.assert_equal(np.isfinite(value), (flag >= 0) & ((flag & 12) == 0))
