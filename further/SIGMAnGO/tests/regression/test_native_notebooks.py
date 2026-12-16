"""Keep the D08 decision separate from a notebook's selection agreement."""

import numpy as np
import pytest

from scripts.check_native_notebooks import compare_fields, gas_header, verify_profile


def test_residuals_visible_even_when_ids_match():
    old = dict(sf_x=np.array([8., 9.]), sf_ids=np.array([9, 11]), a=np.array([np.nan]))
    new = dict(old, sf_x=np.nextafter(old["sf_x"], np.inf))
    result = compare_fields(old, new)
    assert result["sf_x"]["different"] == 2
    assert result["a"]["status"] == "no_coverage"
    for changes in (dict(sf_ids=np.array([11, 9])), dict(sf_x=np.array([8., np.inf])),
                    dict(a=np.array([-np.inf]))):
        with pytest.raises(ValueError):
            compare_fields(old, dict(new, **changes))
    with pytest.raises(ValueError):
        compare_fields(dict(BIN_ID=np.array([1.])), dict(BIN_ID=np.array([2.])), exact=True)


def test_native_header_uses_fits_precision_and_both_diagrams():
    settings = dict(cut=3., noise=20., law="Calzetti", distance_mpc=16.5,
                    sfr_coefficient=5.3e-42 * (0.63 / 0.67))
    archive = dict(CUT_SN=3, NOISE=20, BPTMODE="both", DUSTLAW="calzetti",
                   DIST_MPC=16.5, SFRCOEF=4.98358208955223e-42)
    assert gas_header(settings, archive)["SFRCOEF"] == archive["SFRCOEF"]
    for changes in (dict(BPTMODE="either"), dict(SFRCOEF=5.3e-42), dict(CUT_SN=2)):
        with pytest.raises(ValueError):
            gas_header(settings, dict(archive, **changes))


def test_profile_counts_spaxels_in_linear_units():
    p = dict(sf_x=np.full(10, 7.25), sf_y=np.array([0.] * 9 + [1.]),
             upper_x=np.array([7.29]), upper_y=np.array([0.]),
             trend_left=np.array([7.20]), trend_right=np.array([7.35]),
             trend_N_SF=np.array([10]), trend_N_upper=np.array([1]),
             trend_log_mean_linear_SF=np.log10([1.9]),
             trend_log_mean_linear_SF_upper=np.log10([20 / 11]))
    verify_profile(p)
    with pytest.raises(ValueError):
        verify_profile(dict(p, trend_log_mean_linear_SF=np.array([.1])))
