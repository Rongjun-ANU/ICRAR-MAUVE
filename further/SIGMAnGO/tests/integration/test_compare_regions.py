"""Synthetic checks for the archived HII/SF comparison, independent of the new reader."""

import hashlib

import numpy as np
import pytest
from astropy.io import fits


def test_exact_overlap_keeps_nonfinite_states_signs_and_non_detections_separate():
    from scripts.compare_regions import compare_overlap

    hii = np.array([[np.nan, np.nan, -np.inf, 1., 0., 2., 3.]])
    sf = np.array([[np.nan, np.inf, np.inf, np.nan, -0., np.nextafter(2., 3.), 1.]])
    overlap = np.array([[True, True, True, True, True, True, False]])
    result = compare_overlap(hii, sf, overlap)
    assert result["status"] == "different"
    assert result["different"] == 5 and result["first_yx"] == [0, 1]
    assert result["both_finite"] == 2 and result["hii_only_finite"] == 1
    assert result["sf_only_finite"] == 0
    missing = np.full_like(sf, np.nan)
    assert compare_overlap(missing, missing, overlap)["status"] == "no_finite"
    assert compare_overlap(hii, hii, ~overlap)["status"] == "exact"
    assert compare_overlap(hii, sf, overlap & False)["status"] == "no_overlap"
    codes = np.array([[-99, 0, 91537, -99, 0, 1, 2]], dtype=np.int32)
    record = compare_overlap(codes, codes, overlap)
    assert record["status"] == "codes_equal"
    assert record["hii_codes"] == {-99: 2, 0: 2, 1: 1, 91537: 1}
    with pytest.raises(ValueError, match="shape"):
        compare_overlap(codes, codes, overlap.T)


def test_region_tokens_preserve_each_interval_bound_and_version():
    from scripts.compare_regions import region_pairs

    def field(name, index=0, version=1):
        return dict(extname=name, index=index, version=version, occurrence=1)

    suffixes = ["", "_ERR", "_16", "_84", "_CI68_LOW", "_CI68_HIGH", "_MODE"]
    rows = [field("X_" + region + suffix, i) for region in ("SF", "HII")
            for i, suffix in enumerate(suffixes)]
    rows.extend([field("X_NONHII"), field("X_NONSF"), field(None)])
    pairs = list(region_pairs(rows))
    assert {(a["extname"], b["extname"]) for a, b in pairs} == {
        ("X_HII" + suffix, "X_SF" + suffix) for suffix in suffixes}
    with pytest.raises(ValueError, match="Unpaired"):
        list(region_pairs([field("X_HII"), field("X_SF", version=2)]))
    with pytest.raises(ValueError, match="Unpaired"):
        list(region_pairs([field("X_SF_ERR")]))
    with pytest.raises(ValueError, match="Duplicate"):
        list(region_pairs(rows + [field("X_SF_16")]))


def sample(tmp_path, *, wrong_unit=False):
    """HII and SF both cover 0 and 1. Only SF covers 2. Pixel 3 is excluded."""
    files = {}

    def image(name, values, dtype=float):
        hdu = fits.ImageHDU(np.broadcast_to(np.asarray(values, dtype=dtype), (1, 4)).copy(), name=name)
        hdu.header.update(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=10., CRVAL2=1.,
                          CDELT1=-0.1, CDELT2=0.1, CRPIX1=1., CRPIX2=1.)
        return hdu

    def save(role, hdus):
        path = tmp_path / (role + ".fits")
        fits.HDUList(hdus).writeto(path)
        files["7000." + role] = dict(path=path.name, hdus=len(hdus),
                                     sha256=hashlib.sha256(path.read_bytes()).hexdigest())

    save("mass_reference", [fits.PrimaryHDU(), image("BINID", [0., 1., 2., 3.])])
    save("mask", [fits.PrimaryHDU(), fits.BinTableHDU.from_columns([
        fits.Column(name="MASK", format="I", array=[0, 0, 0, 1])], name="MASKFILE")])
    raw, gas = [fits.PrimaryHDU()], [fits.PrimaryHDU()]
    gas[0].header.update(BPTMODE="both", CUT_SN=3, NOISE=20)
    levels = dict(HA6562=1000., HB4861=350., OIII5006=70., NII6583=[50., 50., 600., 50.],
                  SII6716=60., SII6730=60., NII5754=30., NII6548=30.)
    for line, flux in levels.items():
        raw.extend([image(line + "_FLUX", flux), image(line + "_FLUX_ERR", 1.)])
        for suffix, value in (("_FLUX_CORR", flux), ("_FLUX_ERR_CORR", 1.)):
            name = line + suffix
            base = image(name, value)
            if name == "NII6583_FLUX_ERR_CORR":
                base.data[0, 1] = 0.  # Valid BPT classification, ineligible corrected model input.
            gas.append(base)
            for region, stop in (("HII", 2), ("SF", 3)):
                layer = image(name + "_" + region, base.data)
                layer.data[0, stop:] = np.nan
                if name == "HA6562_FLUX_ERR_CORR" and region == "SF":
                    layer.data[0, 2] = 4.  # Invisible if only the intersection is checked.
                    if wrong_unit:
                        layer.header["BUNIT"] = "K"
                gas.append(layer)
    gas.extend([image("NII_BPT", [1, 1, 2, -1], np.int16),
                image("SII_BPT", [1, 1, 1, -1], np.int16), image("NE_SII", 20.)])
    for region in ("HII", "SF"):
        stop = 2 if region == "HII" else 3
        gas.append(image("O_H_JY22_" + region + "_16", np.nan))
        gas.append(image("O_H_JY22_" + region + "_84", 0.5 if stop == 2 else 0.6))
        gas.append(image("TE_NII_" + region, [8000., 13001., 13000., np.nan]))
        gas.append(image("NII_K25_VALID_" + region, [1, 0, int(stop == 3), 0], np.int16))
        for gate in ("BR24_DIRECT", "NII_OII7325"):
            gas.append(image(gate + "_VALID_" + region, 0, np.int16))
        for model in ("PYQZ", "NB", "JY22"):
            val = np.array([0, 1 if model == "JY22" else -99, 1, -99])
            val[stop:] = -99
            gas.append(image(model + "_VALID_" + region, val, np.int16))
    save("gas_bin", raw)
    save("gas_reference", gas)
    return {"files": files}


def test_comparison_replays_selection_and_checks_line_values_outside_overlap(tmp_path):
    from scripts.compare_regions import compare_run

    ref = sample(tmp_path)
    report = compare_run(tmp_path, ref, "7000")
    assert (report["hii"], report["sf"], report["overlap"]) == (2, 3, 2)
    rows = {item["hii"]: item for item in report["pairs"]}
    assert rows["O_H_JY22_HII_16"]["status"] == "no_finite"
    assert rows["O_H_JY22_HII_84"]["different"] == 2
    assert rows["HA6562_FLUX_ERR_CORR_HII"]["status"] == "exact"
    assert rows["HA6562_FLUX_ERR_CORR_HII"]["line_mismatches"] == {"HII": 0, "SF": 1}
    assert report["line_maps"] == 32 and report["line_mismatches"] == 1
    assert report["gates"]["PYQZ"]["eligible"] == 1
    assert report["gates"]["PYQZ"]["both_valid"] == 0
    assert report["gates"]["JY22"]["eligible"] == 2
    assert report["gates"]["NII_K25"]["eligible"] == 1
    assert report["gates"]["BR24_DIRECT"]["eligible"] == 0
    assert all(g["mismatches"] == 0 for g in report["gates"].values())
    ref["files"]["7000.gas_reference"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="SHA-256"):
        compare_run(tmp_path, ref, "7000")


def test_comparison_rejects_incompatible_units(tmp_path):
    from scripts.compare_regions import compare_run

    with pytest.raises(ValueError, match="bunit"):
        compare_run(tmp_path, sample(tmp_path, wrong_unit=True), "7000")


def test_matching_codes_do_not_establish_eligibility(tmp_path):
    from scripts.compare_regions import compare_run

    ref = sample(tmp_path)
    path = tmp_path / "gas_reference.fits"
    with fits.open(path, mode="update") as gas:
        for region in ("HII", "SF"):
            gas["NB_VALID_" + region].data[0, 1] = 1  # Corrected uncertainty is zero.
            gas["BR24_DIRECT_VALID_" + region].data[0, 1] = 1  # Missing lines.
    ref["files"]["7000.gas_reference"]["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    report = compare_run(tmp_path, ref, "7000")
    for method in ("NB", "BR24_DIRECT"):
        row = next(r for r in report["pairs"] if r["hii"] == method + "_VALID_HII")
        assert row["status"] == "codes_equal"
        assert report["gates"][method]["both_valid"] == 0
        assert report["gates"][method]["mismatches"] == 2
