"""Exercise the private P5 products and the frozen comparison boundary."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from scripts.check_fresh import compare_ew
from scripts.fresh_control import control_source, halpha_control, quality_control
from sigmango.metallicity.curti20 import METHODS
from sigmango import Layout, Run, read_fresh
from sigmango.io.development import development_layout
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest
from sigmango.io.schema import imported_gas_name, load_schema
from sigmango.pipeline import sources


def test_frozen_capture_is_pinned_and_ends_before_models():
    source = (CHECKOUT / "SFR+Z.py").read_text()
    probe = control_source(source)
    compile(probe, "probe.py", "exec")
    assert "= choose_BPT(classification=2)" in probe
    assert "pyqz_bin_run = run_pyqz_spectra(" not in probe
    assert "SFR_map_" in probe and "O_H_" in probe
    revised = halpha_control(source)
    compile(revised, "comparison.py", "exec")
    assert "sii_hb = sii_total / hb4861_flux" in probe
    assert "sii_hb = sii_total / HA6562_FLUX_corr" in revised
    assert "sii_total, HA6562_FLUX_corr, sii_total_err, HA6562_FLUX_ERR_corr" in revised
    assert "pyqz_bin_run = run_pyqz_spectra(" not in revised
    flags = quality_control(source)
    compile(flags, "quality.py", "exec")
    assert "np.savez_compressed(" in flags and "array.dtype == bool" in flags
    assert "pyqz_bin_run = run_pyqz_spectra(" not in flags
    with pytest.raises(ValueError):
        quality_control(source + "\n")
    with pytest.raises(ValueError):
        control_source(source + "\n")


def test_counts_cannot_be_silently_narrowed():
    old = np.array([[13]], np.int16)
    for count in (np.int32, np.int64):
        assert compare_ew(old, old.astype(count), "CONT_HA_NPIX")["different"] == 0
        with pytest.raises(ValueError):
            compare_ew(old, np.array([[65549]], count), "CONT_HA_NPIX")
    with pytest.raises(ValueError):
        compare_ew(old, old.astype(np.int32), "PROXY_EWHA")


@pytest.mark.parametrize("band", ["7000", "8900"])
def test_verified_products_and_independent_control_results(band):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    build = os.getenv("SIGMANGO_P5_BUILD")
    report = os.getenv("SIGMANGO_P5_REPORT")
    if not (root and build and report):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT, SIGMANGO_P5_BUILD and SIGMANGO_P5_REPORT")
    layout = Layout.from_workspace(Run("IC3392", band), Path(root))
    manifest = layout.build_dir(build) / "manifest.json"
    evidence = json.loads(Path(report).read_text())
    assert evidence["build"] == build
    for script, expected in evidence["scripts"].items():
        assert digest(CHECKOUT / "scripts" / (script + ".py")) == expected
    checks = evidence["by_band"][band]
    assert digest(manifest) == checks["manifest_sha256"]
    gas, ew = (read_fresh(manifest, module) for module in ("gas", "ewha"))
    assert gas.provenance == ew.provenance
    assert gas.provenance["sources"] == sources()
    assert len(gas.images) == checks["gas_images"] and len(ew.images) == checks["ew_images"]
    assert len(checks["outside_selection"]) == 14
    schema = load_schema()
    layout_names = development_layout(schema, band, "gas").targets
    for field, support in checks["outside_selection"].items():
        name = imported_gas_name(field)
        outside = ~(gas.masks["HII"] | gas.masks["SF"])
        assert np.count_nonzero(np.isfinite(gas.images[name]) & outside) == support["outside_regions"] > 0
        for region in ("HII", "SF"):
            source = next(k for k, target in layout_names.items() if target == name and k.endswith("_" + region))
            assert checks["controls"][source]["different"] == 0
            assert np.isnan(gas.view(name, region)[~gas.masks[name + "_VALID"]]).all()
    assert ("OII7318_FLUX_CORR" in gas.images) == (band == "8900")
    assert not any("SIII906" in name or "BR24" in name for name in gas.images)
    assert all(not v["different"] for v in checks["controls"].values())
    assert len(checks["controls"]) == {"7000": 145, "8900": 153}[band]
    # Each of the 45 model fields now contributes two historical selections.
    assert len(checks["archive"]) == {"7000": 322, "8900": 384}[band]
    check_plasma_products(band, gas, checks, manifest.parent / "IC3392_gas.fits")
    c20 = checks["c20"]
    assert c20["recipe"] == gas.metadata["c20"]
    assert c20["recipe"]["o3s2_denominator"] == "HA6562"
    assert len(c20["legacy_controls"]) == 59
    assert all(v["status"] == "exact" for v in c20["legacy_controls"].values())
    assert len(c20["published_vs_archive"]) == 29
    assert checks["archive"]["COMBINED_C20_METHOD"]["different"] == 0
    assert c20["diagnostics"]["spaxels"] == gas.masks["O_H_COMBINED_C20_VALID"].sum()
    assert c20["diagnostics"]["methods"]["S2"]["multiple"] > 0
    assert c20["diagnostics"]["outside_regions"] > 0
    assert c20["published_minus_legacy"]["O3S2"]["HII"]["median_delta"] < 0.
    for name in (*METHODS, "COMBINED"):
        key = f"O_H_{name}_C20"
        for suffix in ("", "_HII", "_SF"):
            for error in ("", "_ERR"):
                field = key + suffix + error
                assert checks["controls"][field]["status"] == "exact"
                if suffix:
                    assert field not in gas.images
                    assert checks["archive"][field]["max_abs"] < 1.e-10
                    if name not in ("O3S2", "COMBINED"):
                        assert checks["archive"][field] == c20["published_vs_archive"][field]
    assert all(not v["coverage_changes"] for v in checks["archive"].values())
    for key in ("HII", "SF", "NONHII", "NONSF", "NII_BPT", "SII_BPT", "NII_HA_BPT", "SII_HA_BPT",
                "SUBSTITUTED", "UPPER", "with_R.CONT_HA_NPIX", "with_R.PROXY_EWHA"):
        assert not checks["archive"][key]["different"]
    for key, result in checks["archive"].items():
        if result["dtype"] != "float64":
            assert not result["different"]
    for name in ("gas", "ewha"):
        assert checks["coordinates"][name]["max_shift_arcsec"] == 0.
    assert len([k for k in checks["controls"] if k.startswith("with_R.")]) == 7
    assert len([k for k in checks["controls"] if k.startswith("standalone.")]) == 4
    assert "PSEUDO_EWHA" not in ew.images
    assert np.max(ew.images["CONT_HA_NPIX"]) == checks["ew_max_count"]


def check_plasma_products(band, gas, checks, path):
    report = checks["plasma"]
    long = band == "8900"
    assert report["recipe"] == gas.metadata["plasma"]
    assert set(report["recipe"]["atoms"]) == ({"S2", "N2", "O2", "O3"} if long else {"S2", "N2"})
    assert report["recipe"]["lookup_sha256"] == gas.provenance["inputs"]["sii_lookup"]["sha256"]
    assert len(report["regional"]) == (28 if long else 10)
    for domain in ("numerical", "legacy", "regional"):
        assert report[domain] and all(not v["different"] for v in report[domain].values())
    masks, images = gas.masks, gas.images
    assert not any(k.endswith(("_HII", "_SF", "_HII_ERR", "_SF_ERR")) for k in images)
    assert ("O_H_NII_OII7325" in images) == long
    assert ("OII7325_DETECTED" in masks) == long
    assert ("TE_OIII_NII_CHAIN" in images) == long
    assert not any("7325" in k or k.startswith("OII73") for k in images) or long
    with fits.open(path) as hdus:
        assert hdus[0].header["PYNEB"] == report["recipe"]["pyneb"]
        assert ("OIIEXPR" in hdus[0].header) == long
        assert hdus["TE_NII"].header["BUNIT"] == "K"
        assert hdus["NE_SII_ERR"].header["BUNIT"] == "cm-3"
        section = [h.header["SECTION"] for h in hdus[1:]]
        # P5.25 adds 30 leading images and two ionic flags only in the longer run.
        quality, measurements = (181, 118) if long else (156, 102)
        assert section == ["quality"] * quality + ["measurement"] * measurements
    detected = masks["SII6716_DETECTED"] & masks["SII6730_DETECTED"]
    np.testing.assert_equal(masks["SII_DENSITY_VALID"], detected)
    finite = np.isfinite(images["NE_SII"])
    filled = masks["NE_SII_FILLED"]
    assert finite.sum() == (93219 if long else 93428)
    assert filled.sum() == (72002 if long else 72475)
    assert (finite & detected).sum() == (22573 if long else 22500)
    assert np.all(images["NE_SII_ALL"][filled] == 20.)
    np.testing.assert_equal(filled, np.isfinite(images["NE_SII_ALL"]) & ~(finite & detected))
    assert not (masks["NE_SII_FLOOR"] & masks["NE_SII_FIXED20"]).any()
    assert (masks["NE_SII_FLOOR"] & (images["NE_SII_ERR"] > 0)).any()
    assert np.all(images["NE_SII_ERR"][masks["NE_SII_FIXED20"]] == 0.)
    assert not (masks["NE_SII_EXACT_FAILED"] & ~masks["NE_SII_EXACT_HIDEN"]).any()
    assert (masks["NE_SII_ERR_MISSING"] & detected).sum() == (30 if long else 64)
    te = images["TE_NII"]
    assert np.isfinite(te).sum() == (38594 if long else 38773)
    assert np.isnan(te[~finite]).all()
    assert np.isfinite(te[~detected]).any()
    gate = masks["COMMON_TE"] & masks["NII5754_DETECTED"] & masks["NII6548_6583_DETECTED"]
    np.testing.assert_equal(masks["NII_TE_VALID"], gate)
    np.testing.assert_equal(masks["NII_K25_IN_RANGE"], (te >= 8000.) & (te <= 13000.))
    assert masks["NII_K25_IN_RANGE"].sum() == (9649 if long else 9698)
    np.testing.assert_equal(masks["NII_K25_VALID"], gate & (te >= 8000.) & (te <= 13000.))
    assert masks["NII_K25_VALID"].sum() == (0 if long else 14)
    np.testing.assert_equal(np.isfinite(images["O_H_NII_K25"]), np.isfinite(te))
    for region, count in (("HII", 256 if long else 244), ("SF", 269 if long else 257)):
        selected = masks[region] & gate & np.isfinite(te)
        assert selected.sum() == count
        for key in ("TE_NII", "TE_NII_ERR"):
            np.testing.assert_equal(np.isfinite(gas.view(key, region)), selected)
    if long:
        assert masks["NII_OII7325_VALID"].sum() == 29
        a, b = (images[k + "_NII_OII7325"] for k in ("O_PLUS", "O_DPLUS"))
        np.testing.assert_equal(images["O_H_NII_OII7325"], 12. + np.log10(a + b))
        for key, n in (("O_PLUS", 23), ("O_DPLUS", 11), ("O_H", 11)):
            assert np.isfinite(gas.view(key + "_NII_OII7325", "HII")).sum() == n
        change = report["transition_change"]["O_H_NII_OII7325"]["HII"]
        assert change["shared"] == 11 and change["median_dex"] < 0 and not change["coverage_changes"]
    else:
        assert report["transition_change"] == {}
