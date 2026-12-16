import numpy as np
import pytest
from astropy.io import fits

from scripts.check_views import bin_report, geometry, log_trial, verify_views
from sigmango.io.schema import load_schema


def test_bin_identity_checks_grid_nulls_and_signs():
    a = np.array([[0., np.nan, -1., 4.]])
    keep = np.array([[True, False, False, True]])
    record = bin_report(a, a, keep)
    assert record["different"] == 0 and record["outside_mask"] == 0
    assert record["spatial"] == {"negative": 1, "nan": 1, "zero": 1, "positive": 1}
    b = np.array([[-0., 1., np.nan, -4.]])
    assert bin_report(a, b, keep)["different"] == 4
    with pytest.raises(ValueError):
        bin_report(a, b.T, keep)


def test_pixel_geometry_uses_both_axes_and_full_factor():
    header = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
                              CDELT1=-0.2/3600, CDELT2=0.4/3600))
    config = dict(distance_Mpc=16.5, inclination_deg=60, intrinsic_axis_ratio=0.2,
                  apply_inclination_correction=True, missing_inclination_factor=1.)
    g = geometry(header, config)
    assert g["area_kpc2"] == pytest.approx(np.deg2rad(1/3600)**2 * .2 * .4 * 16500**2)
    assert g["inclination_factor"] == pytest.approx(np.sqrt(.28))
    assert geometry(header, dict(config, apply_inclination_correction=False))["inclination_factor"] == 1
    assert geometry(header, dict(config, inclination_deg=None))["inclination_factor"] == 1


def test_detect_bad_sfr_view_and_line_error_without_changing_masks():
    fields = load_schema().layouts["7000", "gas"]
    names = ["HA6562_FLUX_ERR_CORR_HII", "HALPHA_SFR_CORR_HII", "LOGSFR_SURFACE_DENSITY_UPPER"]
    images = {"SIGMA_SFR": np.array([[8., 4.]]), "LOG_SIGMA_SFR": np.array([[.9, .6]]),
              "HA6562_FLUX_ERR_CORR": np.array([[np.nan, 2.]])}
    masks = {"HII": np.array([[True, False]]), "UPPER": np.array([[False, True]])}
    observed = {names[0]: np.array([[np.nan, np.nan]]), names[1]: np.array([[8., np.nan]]),
                names[2]: np.array([[np.nan, .6]])}
    selected = [fields[k] for k in names]
    assert not any(verify_views(selected, images, masks, observed.__getitem__).values())
    observed[names[0]][0, 0] = 0.
    observed[names[1]][0, 0] = 1.
    assert verify_views(selected, images, masks, observed.__getitem__) == dict(zip(names, [1,1,0]))


def test_one_float_step_rejects_log_derivation_even_when_coverage_is_unchanged():
    stored = np.array([[np.nan, -np.inf, np.nextafter(1., 2.), 2.]])
    density = np.array([[np.nan, 0., 10., 100.]])
    report = log_trial(stored, density)
    assert report["different"] == 1 and report["first_yx"] == [0, 2]
    assert report["max_abs_dex"] == np.spacing(1.)
    assert report["adjacent"] == 1 and report["status"] == "rejected"
    stored[0, 2] = 1.
    assert log_trial(stored, density)["status"] == "exact"
    stored[0, 1] = np.nan
    assert log_trial(stored, density)["nonfinite_differences"] == 1
