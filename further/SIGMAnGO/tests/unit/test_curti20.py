"""V1 branch choices, uncertainty propagation and contributing methods on tiny spectra."""

import numpy as np
import pytest

from sigmango.metallicity.curti20 import METHODS, _roots_v1, _solve_v1, calculate_v1, combine


def spectrum():
    return {k: (np.array([[v]], float), np.array([[.05]], float)) for k, v in
            dict(HA6562=3., HB4861=1., OIII5006=.5, NII6583=.7, SII6716=.4, SII6730=.2).items()}


def test_input_eligibility_is_distinct_from_roots_and_final_validity():
    lines = spectrum()
    lines["HA6562"][1][:] = 0.
    result = calculate_v1(lines, 8.59)
    assert result["C20_O3S2_RS32_INPUT_OK"].item() and result["C20_O3N2_INPUT_OK"].item()
    assert not result["C20_N2_INPUT_OK"].item() and result["C20_N2_NROOT"].item() > 0
    assert not result["C20_S2_INPUT_OK"].item() and result["C20_R3_INPUT_OK"].item()
    lines["HA6562"][1][:] = np.nan
    old = calculate_v1(lines, 8.59, o3s2_balmer="HB4861")
    assert old["C20_O3S2_INPUT_OK"].item() and not old["C20_RS32_INPUT_OK"].item()


def test_all_six_forward_polynomials_and_propagation():
    # Independent forward evaluation on one spectrum, including the linear RS32 sum.
    lines = spectrum()
    result = calculate_v1(lines, 8.59, o3s2_balmer="HA6562")
    o, n, s = .5, .7 / 3., .6 / 3.
    do = np.hypot(.05 / .5, .05)
    dn = np.hypot(.05 / .7, .05 / 3)
    ds = np.hypot(np.sqrt(2.) * .05 / .6, .05 / 3)
    checks = {
        "O3N2": (o/n, np.hypot(do, dn), [.281, -4.765, -2.268], .09),
        "O3S2": (o/s, np.hypot(do, ds), [.191, -4.292, -2.538, .053, .332], .11),
        "RS32": (o+s, np.hypot(o*do, s*ds)/(o+s), [-.054, -2.546, -1.970, .082, .222], .08),
        "R3": (o, do, [-.277, -3.549, -3.593, -.981], .07),
        "N2": (n, dn, [-.489, 1.513, -2.554, -5.293, -2.867], .10),
        "S2": (s, ds, [-.442, -.360, -6.271, -8.339, -3.559], .06),
    }
    assert tuple(checks) == METHODS
    for name, (ratio, relative, coeffs, floor) in checks.items():
        p = np.polynomial.Polynomial(coeffs)
        key = "O_H_" + name + "_C20"
        x = result[key].item() - 8.69
        assert result[key + "_VALID"].item()
        assert -.7 <= x <= .3
        assert p(x) == pytest.approx(np.log10(ratio), abs=2e-14)
        expected = np.hypot(relative / np.log(10) / p.deriv()(x), floor)
        assert result[key + "_ERR"].item() == pytest.approx(expected, abs=1e-14)
    assert result["COMBINED_C20_NMETHOD"].item() == 6
    assert sum(result[f"C20_{k}_WEIGHT"].item() for k in METHODS) == pytest.approx(1.)


def test_allowed_roots_prior_fallback_and_nonfinite_inputs():
    # One ratio, two roots in range. Distinct priors must survive any ratio caching.
    y = np.array([[-.6] * 5 + [9., np.nan]])
    x, count = _solve_v1("S2", y, np.array([[8.4, 8.9, np.nan, 7.62, 9.24, 8.69, 8.69]]))
    np.testing.assert_equal(count, [[2, 2, 2, 2, 2, 0, -1]])
    assert x[0, 0] < 0 < x[0, 1]
    assert abs(x[0, 0]) > abs(x[0, 1])
    np.testing.assert_equal(x[0, 2:5], x[0, 1])
    assert np.isnan(x[0, -2:]).all()
    x, count = _solve_v1("O3N2", np.array([[10., -12.]]), None)
    assert not count.any() and np.isnan(x).all()


@pytest.mark.parametrize("bad", [np.nan, 0.])
def test_line_errors_do_not_remove_an_obtainable_abundance(bad):
    lines = spectrum()
    lines["OIII5006"][1][:] = bad
    result = calculate_v1(lines, None)
    assert np.isfinite(result["O_H_R3_C20"]).all()
    assert np.isnan(result["O_H_R3_C20_ERR"]).all()
    assert not result["O_H_R3_C20_VALID"].any()
    assert result["O_H_O3N2_C20_VALID"].item() == (bad == 0.)
    assert result["COMBINED_C20_NMETHOD"].item() == (5 if bad == 0. else 2)
    assert result["C20_R3_WEIGHT"].item() == 0.
    assert result["O_H_N2_C20_VALID"].all()


def test_missing_flux_and_legacy_denominator():
    lines = spectrum()
    legacy = calculate_v1(lines, None, o3s2_balmer="HB4861")
    current = calculate_v1(lines, None, o3s2_balmer="HA6562")
    assert current["O_H_O3S2_C20"].item() < legacy["O_H_O3S2_C20"].item()
    assert current["O_H_O3S2_C20_ERR"].item() != legacy["O_H_O3S2_C20_ERR"].item()
    lines["HA6562"][0][:] = 0.
    assert np.isnan(calculate_v1(lines, None, o3s2_balmer="HA6562")["O_H_O3S2_C20"]).all()
    assert calculate_v1(lines, None, o3s2_balmer="HB4861")["O_H_O3S2_C20_VALID"].all()
    lines["SII6716"][0][:] = -0.1
    assert not calculate_v1(lines, None, o3s2_balmer="HB4861")["O_H_O3S2_C20_VALID"].any()
    with pytest.raises(ValueError):
        calculate_v1(lines, None, o3s2_balmer="NII6583")


def test_empty_single_tied_and_unequal_weight_combinations():
    values = np.array([[np.nan, 8., 8., 8., 8.], [8., 9., 9., 9., np.nan]])
    errors = np.array([[.2, .2, .1, .1, np.inf], [0., np.nan, .1, .2, .1]])
    r = combine(values, errors)
    np.testing.assert_equal(r.count, [0, 1, 2, 2, 0])
    np.testing.assert_equal(r.dominant, [-1, 0, 0, 0, -1])
    np.testing.assert_allclose(r.value, [np.nan, 8., 8.5, 8.2, np.nan])
    np.testing.assert_allclose(r.fractions[0], [0., 1., .5, .8, 0.])
    np.testing.assert_allclose(r.scatter, [np.nan, 0., .5, .4, np.nan])
    np.testing.assert_allclose(r.inverse_variance_error, [np.nan, .2, .1/np.sqrt(2), 1/np.sqrt(125), np.nan])
    np.testing.assert_allclose(r.error, np.hypot(r.scatter, r.inverse_variance_error))
    assert r.value[3] != values[0, 3]
    with pytest.raises(ValueError):
        combine(values, errors[:, :1])


def test_closed_interval_tolerance_and_no_clipping(monkeypatch):
    coeffs = (1., 2., 3., 4.)

    def accepted(*candidate):
        monkeypatch.setattr(np, "roots", lambda _: np.array(candidate, complex))
        return _roots_v1(coeffs, 0.)

    np.testing.assert_equal(accepted(-.7, .3, .300001), [-.7, .3])
    np.testing.assert_equal(accepted(-.72, .25 + 1.e-8j, .2 + 2.e-8j), [.25])
    np.testing.assert_equal(accepted(.21 + 1.e-6j, .19 + 2.e-6j), [.21])
    assert not accepted(-.8, .21 + 2.e-8j).size
    assert not accepted(.24 + 1.01e-6j).size


def test_empty_and_unaligned_spectra():
    lines = spectrum()
    for flux, _ in lines.values():
        flux[:] = np.nan
    result = calculate_v1(lines, None)
    for method in METHODS:
        assert result[f"C20_{method}_NROOT"].item() == -1
        assert not result[f"O_H_{method}_C20_VALID"].any()
        assert result[f"C20_{method}_WEIGHT"].item() == 0
    assert np.isnan(result["O_H_COMBINED_C20"]).all()
    assert result["COMBINED_C20_METHOD"].item() == -1
    with pytest.raises(ValueError, match="prior"):
        calculate_v1(lines, np.ones((1, 2)))
    lines["SII6716"] = np.zeros((2, 2)), np.zeros((2, 2))
    with pytest.raises(ValueError, match="grid"):
        calculate_v1(lines, None)


def test_rounding_regression_on_distinct_measurement_errors():
    # The reference evaluates the Jacobian and scatter on individual scalar roots.
    lines = {k: (np.repeat(f, 250, axis=1), np.repeat(e, 250, axis=1))
             for k, (f, e) in spectrum().items()}
    lines["OIII5006"][1][0] = np.linspace(.05, .9, 250)
    result = calculate_v1(lines, 8.55)
    x, _ = _solve_v1("R3", np.log10(lines["OIII5006"][0]), 8.55)
    dr = (1. / np.log(10.)) * np.sqrt((lines["OIII5006"][1] / .5)**2 + .05**2)
    slope = abs(-3.549 - 2*3.593*x[0, 0] - 3*.981*x[0, 0]**2)
    expected = [np.sqrt(((1. / slope) * d)**2 + .07**2) for d in dr[0]]
    np.testing.assert_equal(result["O_H_R3_C20_ERR"][0], expected)
