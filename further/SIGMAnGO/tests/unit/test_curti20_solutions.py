"""Individual C20 inversions on the calibrated abundance interval."""

import numpy as np
import pytest

from sigmango.metallicity import curti20 as c20


@pytest.mark.parametrize("method", c20.METHODS)
def test_invert_published_interval_and_check_all_candidates(method):
    p = np.polynomial.Polynomial(c20.CALIBRATIONS[method][0])
    z = np.linspace(7.6, 8.9, 301)
    ratios = p(z - 8.69)
    result = c20.solve(method, ratios)
    roots = result.abundances
    assert roots.shape == (2, z.size)
    assert result.count.dtype == np.int16
    assert np.all((result.count >= 1) & (result.count <= 2))
    assert roots[0, 0] == 7.6 and np.nanmax(roots[:, -1]) == 8.9
    assert np.nanmin(roots) == 7.6 and np.nanmax(roots) == 8.9
    assert np.nanmin(abs(roots - z), axis=0).max() < 1.e-10
    for row in roots:
        valid = np.isfinite(row)
        np.testing.assert_allclose(p(row[valid] - 8.69), ratios[valid], atol=2.e-14, rtol=0.)
    np.testing.assert_array_equal(np.isfinite(roots).sum(axis=0), result.count)
    two = result.count == 2
    assert np.all(roots[0, two] < roots[1, two])
    assert bool(two.any()) == (method != "O3S2")


@pytest.mark.parametrize("method", ["O3N2", "RS32", "R3", "N2", "S2"])
def test_turning_point_is_one_distinct_root(method):
    p = np.polynomial.Polynomial(c20.CALIBRATIONS[method][0])
    turn, = [v.real for v in p.deriv().roots() if np.isreal(v) and -1.09 < v.real < .21]
    y = p(turn)
    result = c20.solve(method, [y - 1.e-8, y, y + 1.e-8])
    np.testing.assert_equal(result.count, [2, 1, 0])
    assert result.abundances[0, 1] == pytest.approx(8.69 + turn, abs=1.e-12)
    assert np.isnan(result.abundances[1, 1]) and np.isnan(result.abundances[:, 2]).all()


def test_s2_missing_unattainable_and_two_roots_have_distinct_states():
    result = c20.solve("S2", [[np.nan, np.inf, -np.inf], [-.6, -.6, -.3]])
    np.testing.assert_equal(result.count, [[-1, -1, -1], [2, 2, 0]])
    np.testing.assert_allclose(result.abundances[:, 1, 0], [8.45958901, 8.81408435], atol=1.e-8, rtol=0.)
    np.testing.assert_equal(result.abundances[:, 1, 0], result.abundances[:, 1, 1])
    assert np.isnan(result.abundances[:, 0]).all() and np.isnan(result.abundances[:, 1, 2]).all()
    assert c20.solve("S2", np.nan).count.item() == -1
    assert c20.solve("S2", -.6).count.item() == 2


def test_s2_depends_only_on_the_sulphur_and_halpha_fluxes():
    # Vary [N II] across the former D16 switch, then remove it entirely.
    line_flux = dict(HA6562=3129.00756321, HB4861=1094.05858854, OIII5006=196.91341665,
                     NII6583=866.85328113, SII6716=492.78982784, SII6730=338.43381686)
    lines = {k: (np.full((1, 4), v), np.ones((1, 4))) for k, v in line_flux.items()}
    lines["NII6583"][0][0, 1] *= .998
    lines["NII6583"][0][0, 2] = np.nan
    lines["SII6716"][1][0, 2] = np.nan
    lines["SII6730"][0][0, 3] = 0.
    results = c20.calculate(lines)
    assert tuple(results) == c20.METHODS
    assert results["N2"].count[0, 2] == -1
    s2 = results["S2"]
    np.testing.assert_equal(s2.count, [[2, 2, 2, -1]])
    expected = np.repeat([[8.47767126], [8.80315185]], 3, axis=1)
    np.testing.assert_allclose(s2.abundances[:, 0, :3], expected, atol=1.e-8, rtol=0.)
    with pytest.raises(TypeError):
        c20.calculate(lines, d16=8.4)
    with pytest.raises(TypeError):
        c20.solve("S2", -.6, 8.69)


def test_unchanged_line_ratio_can_gain_or_lose_a_root_at_the_new_limits():
    p = np.polynomial.Polynomial(c20.CALIBRATIONS["O3S2"][0])
    result = c20.solve("O3S2", p(np.array([7.5999, 7.7, 8.8999, 8.9001]) - 8.69))
    np.testing.assert_equal(result.count, [0, 1, 1, 0])
    assert np.isnan(result.abundances[:, [0, 3]]).all()
    # The upper S2 root at this ratio lies above 8.9.
    single = c20.solve("S2", -.9)
    assert single.count.item() == 1 and np.isnan(single.abundances[1])
    assert single.abundances[0] == pytest.approx(8.26348716, abs=1.e-8)
