"""Individual C20 reports, separate from the unselected roots and the v1 FITS recipe."""

import numpy as np
import pytest

from sigmango.metallicity import curti20 as c20


def spectrum(s, r, ds=.02, dr=.03):
    """Synthetic pairs with Hα/Hβ at the floor, so raw and corrected fluxes agree."""
    s, r, ds, dr = [np.atleast_2d(x) for x in np.broadcast_arrays(s, r, ds, dr)]
    ha = np.full(s.shape, 286.)
    hb = np.full(s.shape, 100.)
    sulphur = ha * 10.**s / 2
    oxygen = hb * 10.**r
    nitrogen = ha * 10.**(-.336)
    es = ds * np.log(10.) / np.sqrt(2.)
    er = dr * np.log(10.) / np.sqrt(2.)
    lines = dict(HA6562=(ha, ha*es), HB4861=(hb, hb*er),
                 SII6716=(sulphur, sulphur*es*np.sqrt(2.)),
                 SII6730=(sulphur, sulphur*es*np.sqrt(2.)),
                 OIII5006=(oxygen, oxygen*er), NII6583=(nitrogen, nitrogen*.02))
    masks = {k + "_DETECTED": np.ones(s.shape, bool) for k in lines}
    return lines, masks


def test_profile_both_branches_including_turnover_and_calibration_limits():
    s = np.array([-.5756887244, -.467097, -.447, -.6, -.75, -.60])
    r = np.array([-.74476527, .0316067, -.191715, .43, -1.6, -2.])
    lines, masks = spectrum(s, r)
    result = c20.report_n2_s2(lines, masks, raw=lines)
    s2, n2 = result["S2"], result["N2"]
    np.testing.assert_equal(s2.solutions.count, np.full((1, 6), 2))
    np.testing.assert_equal(n2.solutions.count, np.full((1, 6), 2))
    np.testing.assert_equal(n2.value, n2.solutions.abundances[0])
    # Independent dense scan in x, using the published ratio-axis RMS.
    turn = 8.659469502260592 - 8.69
    for i, (left, right) in enumerate([(-1.09, turn), (turn, .21)]):
        x = np.linspace(left, right, 100001)[:, None]
        ps = -.442 - .360*x - 6.271*x**2 - 8.339*x**3 - 3.559*x**4
        pr = -.277 - 3.549*x - 3.593*x**2 - .981*x**3
        chi2 = (ps-s)**2 / (.02**2 + .11**2) + (pr-r)**2 / (.03**2 + .09**2)
        np.testing.assert_allclose(s2.branch_chi2[i, 0], chi2.min(axis=0), rtol=0., atol=1.e-6)
    # The third is ambiguous. The last has a large preference but a poor fit.
    assert np.ptp(s2.branch_chi2[:, 0, -1]) > 2*np.log(10.)
    assert np.min(s2.branch_chi2[:, 0, -1]) > 4.
    assert np.isnan(s2.value[0, [2, -1]]).all() and np.isnan(s2.error[0, [2, -1]]).all()


def test_same_s2_can_select_either_exact_root_or_neither():
    lines, masks = spectrum(-.6, [[-.75, .39, -.17], [-.75, .39, -.17]])
    lines["NII6583"][0][:] = np.nan
    masks["OIII5006_DETECTED"][1, 1] = False
    result = c20.report_n2_s2(lines, masks, raw=lines)["S2"]
    low, high = c20.solve("S2", -.6).abundances
    np.testing.assert_allclose(result.value, [[high, low, np.nan], [high, np.nan, np.nan]],
                               rtol=0., atol=1.e-13)
    assert np.isnan(result.branch_chi2[:, 1, 1]).all()
    assert np.isfinite(result.branch_chi2[:, 0, 2]).all()
    np.testing.assert_equal(np.isnan(result.error), np.isnan(result.value))
    # Both displaced ratios have two roots. Stay on the branch chosen by R3.
    edges = c20.solve("S2", [-.62, -.58]).abundances
    excursions = np.max(abs(edges - np.array([[low], [high]])), axis=1)
    np.testing.assert_allclose(result.error[0, :2], np.hypot(excursions[::-1], .06))


def test_thresholds_are_inclusive_and_ties_and_missing_scores_fail():
    limit = 2*np.log(10.)
    above = np.nextafter(4., np.inf)
    below = np.nextafter(limit, 0.)
    scores = np.array([[0., limit, 4., 11., above, 0., .1, np.nan],
                       [limit, 0., 11., 4., 11., below, .1, 0.]])
    np.testing.assert_equal(c20._s2_winners(scores),
                            [[True, False, True, False, False, False, False, False],
                             [False, True, False, True, False, False, False, False]])


@pytest.mark.parametrize("line", ["HB4861", "OIII5006"])
@pytest.mark.parametrize("missing", ["measurement", "detection", "error", "absent"])
def test_unavailable_r3_leaves_only_the_unique_s2_estimate(line, missing):
    lines, masks = spectrum([-.6, -.9, -.3, np.nan], -.75)
    if missing == "measurement":
        lines[line][0][:] = np.nan
    elif missing == "detection":
        masks[line + "_DETECTED"][:] = False
    elif missing == "error":
        lines[line][1][:] = 0.
    else:
        del lines[line], masks[line + "_DETECTED"]
    s2 = c20.report_n2_s2(lines, masks, raw=lines)["S2"]
    np.testing.assert_equal(s2.solutions.count, [[2, 1, 0, -1]])
    np.testing.assert_equal(np.isfinite(s2.value), [[False, True, False, False]])
    np.testing.assert_equal(np.isfinite(s2.error), np.isfinite(s2.value))
    assert np.isnan(s2.branch_chi2).all()


def test_plateau_invalid_sulphur_and_singular_slope():
    lines, masks = spectrum([-.6, -.6, -.6, -.6, -.43662007312331436],
                            [.5, .5001, -.75, -.75, np.nan])
    masks["SII6716_DETECTED"][0, 2] = False
    lines["SII6730"][1][0, 3] = np.nan
    s2 = c20.report_n2_s2(lines, masks, raw=lines)["S2"]
    assert np.isfinite(s2.branch_chi2[:, 0, 0]).all()
    assert np.isnan(s2.branch_chi2[:, 0, 1:]).all()
    assert np.isnan(s2.value[0, 1:4]).all() and np.isnan(s2.error[0, 1:4]).all()
    assert s2.value[0, -1] == pytest.approx(8.659469502260592)
    # At a shared peak both adjacent segments contain the same unique root.
    roots = c20.solve("S2", -.43662007312331436 - .02).abundances
    assert s2.error[0, -1] == pytest.approx(np.hypot(max(abs(roots - s2.value[0, -1])), .06))
    masks["OIII5006_DETECTED"] = np.ones(1, bool)
    with pytest.raises(ValueError, match="OIII5006"):
        c20.report_n2_s2(lines, masks, raw=lines)


def test_o3n2_keeps_the_higher_root_and_o3s2_is_monotonic():
    lines, masks = spectrum(-.7, [.2, .2, .2])
    y = np.array([[2.782, 1.3, 2.8]])
    n = lines["HA6562"][0] * 10.**(.2 - y)
    lines["NII6583"] = n, .02*n
    reports = c20.report_individual(lines, masks, raw=lines)
    assert tuple(reports) == c20.METHODS
    result = reports["O3N2"]
    np.testing.assert_equal(result.solutions.count, [[2, 1, 0]])
    assert result.value[0, 0] == result.solutions.abundances[1, 0, 0]
    assert result.value[0, 1] == result.solutions.abundances[0, 0, 1]
    assert np.isnan(result.value[0, 2]) and np.isnan(result.error[0, 2])
    o3s2 = reports["O3S2"]
    np.testing.assert_equal(o3s2.solutions.count, [[1, 1, 1]])
    np.testing.assert_allclose(o3s2.value, c20.solve("O3S2", .9).abundances[0], atol=1.e-13, rtol=0.)
    assert np.isfinite(o3s2.error).all()


def test_r3_plateau_does_not_veto_composite_ratios_and_rs32_rejects_two_roots():
    lines, masks = spectrum(-.7, [.5, .50001, .7, .85])
    reports = c20.report_individual(lines, masks, raw=lines)
    r3, rs32 = reports["R3"], reports["RS32"]
    np.testing.assert_equal(r3.solutions.count, [[1, 1, 2, 0]])
    np.testing.assert_equal(rs32.solutions.count, [[1, 1, 2, 0]])
    np.testing.assert_equal(np.isfinite(r3.value), [[True, False, False, False]])
    np.testing.assert_equal(np.isfinite(rs32.value), [[True, True, False, False]])
    assert np.isfinite(reports["O3S2"].value).all() and np.isfinite(reports["O3N2"].value).all()
    assert np.isfinite(rs32.solutions.abundances[:, 0, 2]).all()
    for name in ("R3", "RS32", "O3N2", "O3S2"):
        estimate = reports[name]
        np.testing.assert_equal(np.isfinite(estimate.value), np.isfinite(estimate.error))
        assert estimate.branch_chi2 is None


def test_only_the_lines_required_for_each_estimate_can_reject_it():
    lines, masks = spectrum(-.6, -.75)
    masks["NII6583_DETECTED"][:] = False
    reports = c20.report_individual(lines, masks, raw=lines)
    assert {k for k, v in reports.items() if np.isnan(v.value).all()} == {"O3N2", "N2"}
    lines["SII6716"][1][:] = 0.
    reports = c20.report_individual(lines, masks, raw=lines)
    assert {k for k, v in reports.items() if np.isfinite(v.value).all()} == {"R3"}
    del lines["HA6562"]
    only_r3 = c20.report_individual(lines, masks, raw=lines)["R3"]
    np.testing.assert_equal(only_r3.value, reports["R3"].value)
    np.testing.assert_equal(only_r3.error, reports["R3"].error)


def test_all_reports_preserve_solutions_and_n2_s2_selection():
    lines, masks = spectrum([-.6, -.6, -.6, -.9], [-.75, .39, -.17, np.nan])
    results = c20.report_individual(lines, masks, raw=lines)
    for name, original in c20.calculate(lines).items():
        np.testing.assert_equal(results[name].solutions.abundances, original.abundances)
        np.testing.assert_equal(results[name].solutions.count, original.count)
    for name, original in c20.report_n2_s2(lines, masks, raw=lines).items():
        np.testing.assert_equal(results[name].value, original.value)
        np.testing.assert_equal(results[name].error, original.error)
        np.testing.assert_equal(results[name].branch_chi2, original.branch_chi2)


def test_final_cut_preserves_c20_roots_and_rejects_only_reported_pair():
    lines, masks = spectrum(-.7, [.2, .2, .2])
    z = np.array([[7.62, 7.63, 7.64]])
    p = np.polynomial.Polynomial(c20.CALIBRATIONS["N2"][0])
    n = lines["HA6562"][0] * 10.**p(z - c20.ZERO)
    lines["NII6583"] = n, .02*n
    n2 = c20.report_individual(lines, masks, raw=lines)["N2"]
    np.testing.assert_allclose(n2.solutions.abundances[0], z, rtol=0., atol=1.e-13)
    np.testing.assert_equal(np.isfinite(n2.value), [[False, True, True]])
    np.testing.assert_equal(np.isfinite(n2.error), np.isfinite(n2.value))
    assert n2.value[0, 1] == 7.63
    assert n2.error[0, 1] > .1


def test_n2_excursion_for_saved_ratio_error_and_above_peak():
    # Isolate the interval calculation with the former IC3392 measurement
    # error. The actual raw Balmer pair is tested in test_curti20_covariance.
    n, dn = 3511.138178911021, 519.1047262213204
    ha, dha = 7563.845372585928, 1119.0388866374044
    lines = {"HA6562": (np.full((1, 2), ha), np.full((1, 2), dha)),
             "NII6583": (np.array([[n, ha*10.**(-.32)]]), np.full((1, 2), dn))}
    masks = {k + "_DETECTED": np.ones((1, 2), bool) for k in lines}
    n2 = c20.report_individual(lines, masks, raw=lines)["N2"]
    np.testing.assert_equal(n2.solutions.count, [[2, 0]])
    np.testing.assert_allclose(n2.value, [[8.86955084681378, np.nan]], atol=1.e-12, rtol=0.)
    np.testing.assert_allclose(n2.error, [[.16606432496600676, np.nan]], atol=1.e-12, rtol=0.)


@pytest.mark.parametrize("method", c20.METHODS)
def test_excursions_use_full_selected_segment_and_one_abundance_scatter(method):
    p = np.polynomial.Polynomial(c20.CALIBRATIONS[method][0])
    # Check both endpoints, interior points and the turnover with a dense
    # forward scan independent of the inverse solver.
    turns = [x.real + 8.69 for x in p.deriv().roots() if np.isreal(x) and -1.09 < x.real < .21]
    bounds = [7.6, *turns, 8.9]
    grid = np.unique(np.r_[np.linspace(7.6, 8.9, 260001), bounds])
    curve = p(grid - 8.69)
    for z in [*bounds, 7.62, 8.39, 8.62, 8.88]:
        y = p(z - 8.69)
        if method == "R3" and y > .5:
            continue
        on_branch = np.zeros_like(grid, bool)
        for a, b in zip(bounds, bounds[1:]):
            if a <= z <= b:
                on_branch |= (grid >= a) & (grid <= b)
        if method == "R3":
            on_branch &= curve <= .5
        for dy in (.025, .14, 4.):
            allowed = grid[on_branch & (abs(curve - y) <= dy)]
            expected = np.hypot(np.max(abs(allowed - z)), c20.CALIBRATIONS[method][1])
            actual = c20._excursion_error(method, np.array([y]), np.array([dy]), np.array([z]))
            assert actual[0] == pytest.approx(expected, abs=5.1e-6)


def test_r3_interval_stops_at_plateau_for_an_accepted_central_ratio():
    lines, masks = spectrum(-.7, [.5, .50001], dr=.03)
    result = c20.report_individual(lines, masks, raw=lines)["R3"]
    edge = c20.solve("R3", .47).abundances[0]
    assert result.error[0, 0] == pytest.approx(np.hypot(edge - result.value[0, 0], .07))
    assert np.isnan(result.error[0, 1])
