"""P7.2 case boundaries. Only the saved-report test needs private data."""

import json
import os
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest


def test_ngc4698_continuum_truncation_stops_before_ew(tmp_path, monkeypatch):
    from sigmango import ew

    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                            CRVAL1=131., CRVAL2=4., CDELT1=-.0001, CDELT2=.0001))
    gas = tmp_path / "NGC4698_gas_BIN_maps.fits"
    hdus = [fits.PrimaryHDU()]
    for field, value, unit in (("FLUX", 6., "erg s-1 cm-2"), ("VEL", 0., "km/s")):
        h = fits.ImageHDU(np.full((1, 2), value), header=grid, name="HA6562_" + field)
        h.header["BUNIT"] = unit
        hdus.append(h)
    fits.HDUList(hdus).writeto(gas)
    data = fits.ImageHDU(np.full((600, 1, 2), 2.), header=grid, name="DATA")
    data.header.update(CTYPE3="WAVE", CUNIT3="Angstrom", CRPIX3=1., CRVAL3=6550., CDELT3=1.,
                       BUNIT="erg s-1 cm-2 Angstrom-1")
    intact = tmp_path / "NGC4698_cont_cube.fits"
    fits.HDUList([fits.PrimaryHDU(), data]).writeto(intact)
    damaged = tmp_path / "truncated.fits"
    original = intact.read_bytes()
    damaged.write_bytes(original[:-2880])  # damage beyond the H-alpha window
    z = tmp_path / "new_redshifts"
    z.write_text("NGC4698 0.003366\n")
    kwargs = dict(cube="NGC4698", gas_path=gas, grid=grid, bins=np.zeros((1, 2)), redshift_path=z)
    with monkeypatch.context() as guard:
        guard.setattr(ew, "_ratio", lambda *_: pytest.fail("EW evaluated after truncation"))
        with pytest.raises(ValueError, match="truncated"):
            ew.compute_ew(continuum_path=damaged, **kwargs)
    images, meta = ew.compute_ew(continuum_path=intact, **kwargs)
    assert meta["redshift_ids"] == ["NGC4698"] and meta["nwave_window"] > 0
    np.testing.assert_allclose(images["PROXY_EWHA"], 3. / 1.003366, rtol=1e-14)
    assert intact.read_bytes() == original


def test_k25_detection_is_distinct_from_range_and_finite_support():
    from scripts.case_reference import temperature_support

    bins = np.array([[0, 0, 5, 9, 10, 11, np.nan]])
    t = np.array([[8000., 8000., 13000., 7999., 13001., np.nan, np.nan]])
    masks = dict(NII_TE_VALID=np.isfinite(bins), HII=bins == 0, SF=bins <= 5,
                 NII_K25_VALID=bins <= 5)
    result = temperature_support(bins, t, masks)
    assert result["all"]["eligible"] == {"pixels": 6, "bins": 5}
    assert result["all"]["below"]["bins"] == result["all"]["above"]["bins"] == 1
    assert result["HII"]["calibrated"] == {"pixels": 2, "bins": 1}
    assert result["SF"]["calibrated"] == {"pixels": 3, "bins": 2}
    masks["NII_K25_VALID"][0, 3] = True
    with pytest.raises(ValueError, match="K25"):
        temperature_support(bins, t, masks)


def test_residual_drift_or_changed_support_is_fatal():
    from scripts.case_reference import match_residual

    saved = dict(status="different", different=1, finite=2, max_abs=1e-14,
                 coverage_changes=0, first_yx=[0, 2], p95_abs=1e-15, dtype="float64")
    match_residual("HA", saved, saved)
    for bad in (dict(max_abs=1e-13), dict(first_yx=[2, 0]), dict(different=2)):
        with pytest.raises(ValueError, match="HA"):
            match_residual("HA", dict(saved, **bad), saved)
    drift = dict(saved, coverage_changes=1)
    with pytest.raises(ValueError, match="HA"):
        match_residual("HA", drift, drift)


def test_restart_rejects_changed_bin_order_and_signed_codes():
    from scripts.case_benchmark import equivalent

    data = dict(bin_ids=np.array([4, 80]), flag=np.array([-99, 2], dtype="i2"),
                o_h=np.array([np.nan, 8.6]))
    equivalent(data, data)
    for changed in (dict(bin_ids=data["bin_ids"][::-1]), dict(flag=np.array([0, 2], dtype="i2")),
                    dict(flag=data["flag"].astype("i4")), dict(o_h=np.array([0., 8.6]))):
        with pytest.raises(ValueError, match="restart"):
            equivalent(data, dict(data, **changed))


def test_negative_counts_are_reported_per_bin_without_repair():
    from scripts.case_archive import negative_counts

    bins = np.array([[3., 3., 5., 18., np.nan]])
    counts = np.array([[-29907, -29907, 2, -1, 0]], dtype=">i2")
    copy = counts.copy()
    result = negative_counts(bins, counts)
    assert (result["bins"], result["pixels"]) == (2, 3)
    assert result["affected"][0] == dict(bin_id=3, pixels=2, stored=-29907)
    np.testing.assert_equal(counts, copy)
    counts[0, 0] = 12
    with pytest.raises(ValueError, match="inconsistent"):
        negative_counts(bins, counts)


def test_logged_phangs_requires_matching_selection_and_loading():
    from scripts.case_archive import logged_cube

    name = "NGC4254_PHANGS_DATACUBE_native_fixed.fits.gz"
    text = f"Cube     : /folder/{name}\nLoading: /folder/{name}\n"
    assert logged_cube(text, "NGC4254") == name
    with pytest.raises(ValueError, match="NGC4254"):
        logged_cube(text.replace("Loading: /folder/", "Loading: /other/"), "NGC4254")


def test_case_report_requires_checksums_and_all_cases(tmp_path):
    from scripts.check_cases import verify

    (tmp_path / "cases.json").write_text(json.dumps({"profile": "P7-CASES-1"}))
    with pytest.raises((OSError, ValueError)):
        verify(tmp_path)
