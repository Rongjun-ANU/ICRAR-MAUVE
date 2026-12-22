"""Cross-check C20 errors against perturbations of the observed fluxes."""

import numpy as np
import pytest

from sigmango.config import GasSettings
from sigmango.metallicity import curti20 as c20
from sigmango.nebular.extinction import correct_resolved_lines
from sigmango.regions import BPT_LINES, select_regions


def observed():
    # Positive reddening, a detected pair below the floor, a faint Hβ,
    # and a missing Hβ. Vary the doublet weights across the map.
    flux = dict(HA6562=[470, 240, 470, 470], HB4861=[100, 100, 12, np.nan],
                OIII5006=[65, 55, 45, 35], NII6583=[80, 60, 55, 40],
                SII6716=[86, 38, 72, 50], SII6730=[44, 48, 48, 50])
    return {k: (np.array([v], float), np.full((1, 4), 1. + i/3.))
            for i, (k, v) in enumerate(flux.items())}


def correct(raw, settings):
    return correct_resolved_lines(raw, np.ones_like(raw["HA6562"][0]), settings)[2]


def ratios(raw, settings):
    lines = correct(raw, settings)
    a, b, o, n, s, t = [lines[k][0] for k in
                         ("HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730")]
    r3, n2, s2 = o/b, n/a, (s+t)/a
    return np.log10(np.stack((r3/n2, r3/s2, r3+s2, r3, n2, s2)))


@pytest.mark.parametrize("settings", [GasSettings(), GasSettings(intrinsic=3.1, rv=3.8)])
def test_all_six_jacobians_and_s2_r3_covariance(settings):
    raw = observed()
    corr = correct(raw, settings)
    balmer = select_regions(raw, corr).masks["BALMER"]
    np.testing.assert_equal(balmer, [[True, True, False, False]])
    errors, cross = c20._ratio_errors(raw, corr, balmer, settings)
    # Differentiate the actual correction, including the dependence of
    # E(B-V) on Hα and Hβ. Vary each independent measured line once.
    steps = []
    for k in BPT_LINES:
        f, e = raw[k]
        plus = ratios({**raw, k: (f + 1.e-4*e, e)}, settings)
        minus = ratios({**raw, k: (f - 1.e-4*e, e)}, settings)
        steps.append((plus - minus) / 2.e-4)
    expected = np.linalg.norm(steps, axis=0)
    for i, method in enumerate(c20.METHODS):
        np.testing.assert_allclose(errors[method], expected[i], rtol=2.e-8, atol=1.e-11)
    expected_cross = sum(step[3]*step[5] for step in steps)
    np.testing.assert_allclose(cross, expected_cross, rtol=2.e-7, atol=1.e-12)
    assert cross[0, 0] != 0. and cross[0, 1] == cross[0, 2] == 0.
    assert np.isfinite(errors["N2"][0, 3]) and np.isfinite(errors["S2"][0, 3])


def test_central_ratios_use_corrected_flux_and_errors_use_only_raw_pairs():
    raw = observed()
    corr = correct(raw, GasSettings())
    masks = {k + "_DETECTED": np.ones((1, 4), bool) for k in BPT_LINES}
    masks["BALMER"] = np.array([[True, True, False, False]])
    expected = c20.calculate(corr)
    result = c20.report_individual(corr, masks, raw=raw)
    ignored = {k: (v, np.full_like(e, np.nan)) for k, (v, e) in corr.items()}
    changed = c20.report_individual(ignored, masks, raw=raw)
    for k in c20.METHODS:
        np.testing.assert_equal(result[k].solutions.abundances, expected[k].abundances)
        np.testing.assert_equal(changed[k].value, result[k].value)
        np.testing.assert_equal(changed[k].error, result[k].error)
    assert np.isfinite(result["N2"].error).all()
    assert np.isfinite(result["S2"].branch_chi2[:, 0, 0]).all()
    assert not np.allclose(c20.calculate(raw)["N2"].abundances[0], result["N2"].value)
    with pytest.raises(ValueError, match="HB4861"):
        c20.report_individual(corr, masks, raw={**raw, "HB4861": (np.ones(4), np.ones(4))})


def test_missing_raw_hbeta_preserves_n2_only_where_zero_dust_was_assumed():
    raw = observed()
    corr = correct(raw, GasSettings())
    regions = select_regions(raw, corr)
    masks = {k + "_DETECTED": qc.detected for k, qc in regions.quality.items()}
    masks["BALMER"] = regions.masks["BALMER"]
    del raw["HB4861"]
    n2 = c20.report_individual(corr, masks, raw=raw)["N2"]
    np.testing.assert_equal(np.isfinite(n2.error), [[False, False, True, True]])
    np.testing.assert_equal(np.isfinite(n2.value), np.isfinite(n2.error))
    np.testing.assert_equal(n2.solutions.count, c20.calculate(corr)["N2"].count)


def test_ic3392_7000_n2_observed_lines_and_shared_decrement():
    # Zero-based (288, 153). Rounded raw values from the original nGIST maps.
    raw = {k: (np.array([[f]]), np.array([[e]])) for k, f, e in (
        ("HA6562", 535.49822802, 4.4363038), ("HB4861", 68.04107460, 3.80060898),
        ("NII6583", 251.25276988, 3.68300553))}
    corr = correct(raw, GasSettings())
    masks = {k + "_DETECTED": np.ones((1, 1), bool) for k in raw}
    n2 = c20.report_n2_s2(corr, masks, raw=raw)["N2"]
    assert n2.value.item() == pytest.approx(8.86955085, abs=2.e-8)
    assert n2.error.item() == pytest.approx(.10573089, abs=2.e-8)


def test_s2_profile_includes_covariance_with_both_signs():
    s = np.array([-.575, -.5, -.49])
    r = np.array([-.72, .08, -.2])
    ds, dr = np.full(3, .08), np.full(3, .12)
    cross = np.array([.005, -.004, 0.])
    chi = c20._s2_minima(s, ds, r, dr, cross)
    ps, pr = [np.polynomial.Polynomial(c20.CALIBRATIONS[k][0]) for k in ("S2", "R3")]
    turn = 8.659469502260592 - 8.69
    for i, cov in enumerate(cross):
        precision = np.linalg.inv([[ds[i]**2 + .11**2, cov], [cov, dr[i]**2 + .09**2]])
        for j, span in enumerate([(-1.09, turn), (turn, .21)]):
            x = np.linspace(*span, 100001)
            residual = np.stack((ps(x)-s[i], pr(x)-r[i]))
            score = np.einsum("ij,ik,jk->k", precision, residual, residual)
            assert np.isfinite(score).all()
            assert chi[j, i] == pytest.approx(score.min(), abs=1.e-6)
