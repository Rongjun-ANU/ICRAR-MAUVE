"""Exercise the active SFR+Z solvers without running its file-writing CLI."""

import ast
from pathlib import Path

import numpy as np
import pytest


DRIVER = Path(__file__).resolve().parents[1] / "SFR+Z.py"


@pytest.fixture(scope="module")
def calculations():
    tree = ast.parse(DRIVER.read_text())
    helpers = {
        "_real_roots", "select_c20_root", "c20_prior_value", "ratio_linear_error",
        "bpt_error_propagation", "s2_error_propagation", "combine_c20_measurements",
        "pyneb_ion_abundance_map", "pyneb_ion_abundance_error_map",
        "finite_difference_error", "quadrature_sum", "oxygen_abundance_log_map",
        "sii_density_from_ratio_lookup", "sii_density_measurement", "sii_ratio_uncertainty",
        "integrated_flux", "integrated_flux_error", "correct_flux_error_with_ebv",
        "convert_bd_to_ebv_error", "complete_quadrature",
    }
    body = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and (
            node.name in helpers or node.name.endswith("_c20_metallicity")
        ):
            body.append(node)
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id in {
                "C20_X_RANGE", "OII_RED_EXPRESSION", "SIII_TE_EXPRESSION"
            }
            for target in node.targets
        ):
            body.append(node)
    scope = {"np": np}
    exec(compile(ast.Module(body=body, type_ignores=[]), str(DRIVER), "exec"), scope)
    return scope


def pixel(value):
    return np.array([[value]], dtype=float)


def test_empty_sums_do_not_create_dust_only_errors(calculations):
    error = calculations["integrated_flux_error"]
    values = np.array([[np.nan, 3., 4.]])
    assert np.isnan(error(values, np.zeros_like(values, bool)))
    assert np.isnan(error(values, np.isnan(values)))
    assert np.isnan(error(pixel(np.nan), flux=30., ebv=.2, k=3.3, ebv_err=.04))
    assert error(values) == 5.
    assert error(pixel(0.)) == 0.
    flux = calculations["integrated_flux"]
    assert np.isnan(flux(pixel(np.nan)))
    assert np.isnan(flux(values, np.isnan(values)))
    assert flux(np.array([[3., np.nan, -3.]])) == 0.
    assert flux(values, np.array([[True, True, False]])) == 3.


def test_missing_aperture_error_reaches_c20_and_balmer(calculations):
    absent = calculations["integrated_flux_error"](pixel(np.nan))
    err = calculations["correct_flux_error_with_ebv"](80., absent, 0., 3.3, .02)
    assert np.isnan(err)
    value, sigma, valid = calculations["calculate_n2_c20_metallicity"](
        pixel(286.), pixel(5.), pixel(80.), pixel(err), None)
    assert not valid.item() and np.isnan(value.item()) and np.isnan(sigma.item())
    assert np.isnan(calculations["convert_bd_to_ebv_error"](286., 100., 5., absent, 4.6, 3.3))


def test_missing_component_keeps_plasma_centre_without_partial_uncertainty(calculations):
    class Atom:
        def getIonAbundance(self, *, int_ratio, tem, den, **kwargs):
            return int_ratio * tem / den

    solve = calculations["pyneb_ion_abundance_error_map"]
    for index in (1, 3, 5):
        values = [3., .1, 10000., 100., 200., 15.]
        values[index] = np.nan
        centre, err = solve(Atom(), *map(pixel, values), np.ones((1, 1), bool), to_eval="test")
        assert centre.item() == 150. and np.isnan(err.item())
    complete = calculations["complete_quadrature"]
    np.testing.assert_equal(complete(np.array([3., 3.]), np.array([4., np.nan])), [5., np.nan])
    # The separate observed sum detection keeps its original available terms.
    assert calculations["quadrature_sum"](pixel(3.), pixel(np.nan)).item() == 3.


@pytest.mark.parametrize("ha, ha_err", [(286., 17.), (227., 1.5), (330., 4.)])
def test_o3s2_uses_both_measured_balmer_lines(calculations, ha, ha_err):
    # Distinct errors and decrements detect a repeated Hbeta or a fixed factor of 2.86.
    args = [100., ha, 70., 32., 31., 2., ha_err, 3., 4., 5.]
    z, err, valid = calculations["calculate_o3s2_c20_metallicity"](*map(pixel, args), None)
    assert valid.item()
    x = z.item() - 8.69
    # Curti et al. 2020, Table 2. Forward evaluation is independent of root selection.
    y = .191 - 4.292*x - 2.538*x**2 + .053*x**3 + .332*x**4
    assert y == pytest.approx(np.log10((70./100.) / (63./ha)), abs=1.e-12)
    var = (3./70.)**2 + (2./100.)**2 + (4.**2 + 5.**2)/63.**2 + (ha_err/ha)**2
    slope = -4.292 - 2*2.538*x + 3*.053*x**2 + 4*.332*x**3
    assert err.item() == pytest.approx(np.hypot(np.sqrt(var)/np.log(10.)/slope, .11), abs=1.e-12)


@pytest.mark.parametrize("index,bad", [(1, 0.), (1, -1.), (1, np.nan), (6, np.nan), (6, -1.)])
def test_o3s2_invalid_halpha_or_error(calculations, index, bad):
    values = [100., 286., 70., 32., 31., 2., 17., 3., 4., 5.]
    values[index] = bad
    z, err, valid = calculations["calculate_o3s2_c20_metallicity"](*map(pixel, values), None)
    assert not valid.item() and np.isnan(z.item()) and np.isnan(err.item())


def test_all_six_c20_indices_and_combination(calculations, monkeypatch):
    # Check the actual combined-map calls and the independent log-ratio polynomials.
    pairs = dict(HB4861=(100., 2.), HA6562=(286., 17.), OIII5006=(70., 3.),
                 NII6583=(80., 6.), SII6716=(32., 4.), SII6730=(31., 5.))
    for name, (flux, err) in pairs.items():
        monkeypatch.setitem(calculations, name + "_FLUX_corr", pixel(flux))
        monkeypatch.setitem(calculations, name + "_FLUX_ERR_corr", pixel(err))
    monkeypatch.setitem(calculations, "O_H_D16", pixel(8.63))
    original = calculations["combine_c20_measurements"]
    checks = []

    def capture(values, errors):
        checks.append((values[:, 0, 0], errors[:, 0, 0]))
        return original(values, errors)

    monkeypatch.setitem(calculations, "combine_c20_measurements", capture)
    z, err, dominant, valid = calculations["calculate_combined_c20_metallicity"]("test")
    ratios = [.7/(80/286), .7/(63/286), .7+63/286, .7, 80/286, 63/286]
    coefs = [
        (.281, -4.765, -2.268), (.191, -4.292, -2.538, .053, .332),
        (-.054, -2.546, -1.970, .082, .222), (-.277, -3.549, -3.593, -.981),
        (-.489, 1.513, -2.554, -5.293, -2.867), (-.442, -.360, -6.271, -8.339, -3.559),
    ]
    (values, errors), = checks
    predicted = [np.polynomial.polynomial.polyval(v-8.69, c) for v, c in zip(values, coefs, strict=True)]
    np.testing.assert_allclose(predicted, np.log10(ratios), rtol=0, atol=1.e-12)
    weights = errors**-2
    mean = np.average(values, weights=weights)
    variance = 1/weights.sum() + np.average((values-mean)**2, weights=weights)
    assert valid.item() and dominant.item() == np.argmax(weights)
    assert z.item() == pytest.approx(mean)
    assert err.item() == pytest.approx(np.sqrt(variance))


def test_red_oxygen_recovers_known_ionic_abundance(calculations):
    pn = pytest.importorskip("pyneb")
    atom = pn.Atom("O", 2)
    hydrogen = pn.RecAtom("H", 1)
    # nGIST fits these wavelengths. The integer map labels are ambiguous in PyNeb.
    waves = (7318.92, 7319.99, 7329.67, 7330.73)
    assert [atom.getTransition(w) for w in waves] == [(5, 2), (4, 2), (5, 3), (4, 3)]
    for t, n in [(8000., 20.), (10000., 100.), (12500., 1700.), (15000., 100000.)]:
        hbeta = hydrogen.getEmissivity(t, n, wave=4861)
        emissivity = sum(atom.getEmissivity(t, n, wave=w) for w in waves)
        known = 1.e-4
        intensity = 100 * known * emissivity / hbeta
        o_plus, err = calculations["pyneb_ion_abundance_error_map"](
            atom, pixel(intensity), pixel(.1 * intensity), pixel(t), pixel(0), pixel(n), pixel(0),
            np.array([[True]]), to_eval=calculations["OII_RED_EXPRESSION"],
        )
        assert o_plus.item() == pytest.approx(known, rel=1.e-12, abs=0)
        assert err.item() == pytest.approx(.1 * known, rel=1.e-12, abs=0)
        total, _ = calculations["oxygen_abundance_log_map"](
            o_plus, err, pixel(2.e-4), pixel(0.), np.array([[True]]),
        )
        assert total.item() == pytest.approx(12 + np.log10(3.e-4))


def test_siii_inverts_the_two_measured_lines(calculations):
    pn = pytest.importorskip("pyneb")
    atom = pn.Atom("S", 3)
    for temperature, density in [(7700., 50.), (11800., 1000.), (9800., 99000.)]:
        auroral = atom.getEmissivity(temperature, density, wave=6312)
        nebular = atom.getEmissivity(temperature, density, wave=9069)
        estimate = atom.getTemDen(auroral / nebular, den=density,
                                  to_eval=calculations["SIII_TE_EXPRESSION"])
        assert estimate == pytest.approx(temperature, abs=5.)


def test_sii_recovers_low_branch_and_bounds_perturbations(calculations, monkeypatch):
    pn = pytest.importorskip("pyneb")
    atom = pn.Atom("S", 2)

    def ratio(n):
        return atom.getEmissivity(10000., n, wave=6716) / atom.getEmissivity(10000., n, wave=6731)

    grid = np.geomspace(20., 1.e5, 4096)
    table = (grid, ratio(grid))
    monkeypatch.setitem(calculations, "load_or_create_sii_density_lookup", lambda *a, **k: table)
    # The 99,000 cm^-3 ratio also has a solution far beyond the turnover.
    r = np.array([[ratio(99000.), ratio(110000.), 1.48, 0., np.nan, ratio(90000.)]])
    e = np.array([[.001, .005, .12, .1, .1, np.nan]])
    n, err, refined = calculations["sii_density_measurement"](atom, r, e, np.ones_like(r, bool))
    np.testing.assert_allclose(n, [[99000., 100000., 20., np.nan, np.nan, 90000.]], rtol=1.e-9)
    np.testing.assert_equal(refined, [[True, False, False, False, False, True]])
    assert np.all((err[0, :3] > 0) & (err[0, :3] <= 99980.))
    assert np.isnan(err[0, 3:]).all()
    # The high-density error takes the longer excursion towards lower density.
    assert ratio(n[0, 0] - err[0, 0]) == pytest.approx(r[0, 0] + e[0, 0], abs=1.e-10)
    n, err, _ = calculations["sii_density_measurement"](atom, pixel(1.), pixel(1.1), pixel(True) > 0)
    assert err.item() == pytest.approx(1.e5 - n.item())


def test_sii_corrected_ratio_shares_the_decrement(calculations):
    measure = calculations["sii_ratio_uncertainty"]
    lines = ((pixel(120.), pixel(6.)), (pixel(100.), pixel(4.)))
    balmer = ((pixel(400.), pixel(20.)), (pixel(100.), pixel(10.)))
    measured = np.ones((1, 1), bool)
    power = .009
    r = 1.2 * (4. / 2.86)**power
    err = measure(pixel(r), lines, balmer, measured, power, 2.86)
    variance = .05**2 + .04**2 + power**2 * (.05**2 + .1**2)
    assert err.item() == pytest.approx(r * np.sqrt(variance))
    fixed = measure(pixel(1.2), lines, balmer, ~measured, power, 2.86)
    assert fixed.item() == pytest.approx(1.2 * np.hypot(.05, .04))
    floor = ((pixel(270.), pixel(20.)), balmer[1])
    draws = np.random.default_rng(741).standard_normal((6, 32768))
    ha, hb = 270. + 20.*draws[0], 100. + 10.*draws[1]
    ratio = (120. + 6.*draws[4])/(100. + 4.*draws[5])
    lo, hi = np.percentile(ratio * np.maximum(1., ha/hb/2.86)**power, [16, 84])
    err = measure(pixel(1.2), lines, floor, measured, power, 2.86)
    assert err.item() == pytest.approx(max(1.2 - lo, hi - 1.2))
