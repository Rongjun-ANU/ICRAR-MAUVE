"""Independent forward scans of the joint C20 Monte Carlo fits."""

import numpy as np
import pytest

from sigmango.metallicity import curti20 as c20


@pytest.mark.parametrize("methods, centre, rms", [
    (("R3", "N2", "S2"), [-.41650, -.33329, -.52237], [.09, .16, .11]),
    (("N2", "S2"), [-.645, -.844], [.16, .11]),
    (("R3", "N2"), [-.21, -.44], [.09, .16]),
    (("N2", "S2", "O3N2", "O3S2"), [-1.32, -.89, 1.87, 1.44], [.16, .11, .21, .17]),
])
def test_joint_draws_match_global_grid_with_one_curve_offset_per_draw(methods, centre, rms):
    n = len(methods)
    obs = np.random.default_rng(7).normal(centre, .035, size=(16, n))
    common = np.linspace(-.09, .08, n)
    cov = np.outer(common, common) + np.eye(n)*.001
    draws = c20.joint_draws(methods, obs, cov, rng=np.random.default_rng(13))
    # Independently shift the published curves and score every allowed Z.
    offsets = np.random.default_rng(13).normal(size=obs.shape) * rms
    z = np.linspace(7.6, 8.9, 65001)
    curves = np.array([np.polynomial.polynomial.polyval(z-8.69, c20.CALIBRATIONS[k][0])
                       for k in methods])
    precision = np.linalg.inv(cov + np.diag(np.square(rms)))
    for fitted, ratio, offset in zip(draws, obs, offsets, strict=True):
        residual = ratio[:, None] - (curves + offset[:, None])
        chi = np.einsum("ij,ik,jk->k", precision, residual, residual)
        assert fitted == pytest.approx(z[np.argmin(chi)], abs=1.1e-5)


def test_calibration_residuals_alone_have_spread_and_preserve_boundaries():
    obs = np.tile([-.645, -.844], (256, 1))
    before = obs.copy()
    draws = c20.joint_draws(("N2", "S2"), obs, np.zeros((2, 2)), rng=np.random.default_rng(55))
    np.testing.assert_equal(obs, before)
    assert np.all((7.6 <= draws) & (draws <= 8.9))
    assert np.any(draws < 8.5) and np.any(draws == 8.9)
    obs[4, 0] = np.nan
    masked = c20.joint_draws(("N2", "S2"), obs, np.zeros((2, 2)), rng=np.random.default_rng(55))
    draws[4] = np.nan
    np.testing.assert_equal(masked, draws)


def test_joint_draws_reject_inconsistent_inputs():
    rng = np.random.default_rng(21)
    valid = ("N2", "S2")
    obs = np.array([[-.6, -.8]])
    for names in (("N2", "N2"), ("N2", "unknown"), ("N2",)):
        with pytest.raises(ValueError):
            c20.joint_draws(names, obs, np.eye(2), rng=rng)
    for cov in (np.eye(3), [[1, 0], [1, 1]], [[1, 2], [2, 1]], [[1, np.nan], [np.nan, 1]]):
        with pytest.raises(ValueError):
            c20.joint_draws(valid, obs, cov, rng=rng)
    with pytest.raises(ValueError):
        c20.joint_draws(valid, obs.ravel(), np.eye(2), rng=rng)


@pytest.mark.parametrize("values, percentiles, error, hits", [
    ([8.2, 8.5, 8.6], (8.296, 8.5, 8.568), .204, (0, 0)),
    ([8.2, 8.3, 8.6], (8.232, 8.3, 8.504), .204, (0, 0)),
    ([8.7, 8.8, 8.9, 8.9], (8.748, 8.85, 8.9), .102, (0, 2)),
    ([8.8, 8.9, 8.9], (8.832, 8.9, 8.9), .068, (0, 2)),
    ([7.6, 7.6, 7.7], (7.6, 7.6, 7.668), .068, (2, 0)),
    ([7.6, 7.6, 7.6], (7.6, 7.6, 7.6), 0., (3, 0)),
])
def test_joint_summary_keeps_endpoints_and_uses_larger_excursion(values, percentiles, error, hits):
    result = c20.summarize_joint([np.nan, *reversed(values)])
    assert (result.p16, result.median, result.p84) == pytest.approx(percentiles)
    assert result.raw_error == pytest.approx(error)
    assert result.n_valid == len(values)
    assert (result.n_lower, result.n_upper) == hits


@pytest.mark.parametrize("values, endpoint", [
    ([7.6, 7.6, 7.7], 7.6),
    ([8.8, 8.9, 8.9], 8.9),
    ([7.6, 7.6, 7.6], 7.6),
    ([8.9, 8.9, 8.9], 8.9),
])
def test_boundary_median_masks_both_outputs_but_retains_fit_details(values, endpoint):
    result = c20.summarize_joint([np.nan, *values])
    assert result.median == endpoint
    assert np.isfinite(result.raw_error)
    assert np.isnan(result.value) and np.isnan(result.error)


@pytest.mark.parametrize("values, median, error", [
    ([7.6, 7.6, 7.7, 7.8], 7.65, .102),
    ([8.7, 8.8, 8.9, 8.9], 8.85, .102),
    ([7.6, 7.6, 8.4, 8.9, 8.9], 8.4, .8),
    ([8.2, 8.5, 8.6], 8.5, .204),
])
def test_interior_median_keeps_full_error_even_with_boundary_percentiles(values, median, error):
    result = c20.summarize_joint(values)
    assert (result.value, result.error) == pytest.approx((median, error))
    assert (result.value, result.error) == (result.median, result.raw_error)


@pytest.mark.parametrize("z", [7.63, np.nextafter(8.9, 8.)])
def test_joint_median_uses_full_precision_before_reporting(z):
    result = c20.summarize_joint([7.6, z, 8.9])
    assert result.value == z and np.isfinite(result.error)
    assert result.error == result.raw_error


def test_final_cut_keeps_raw_joint_draws_and_rejects_subthreshold_median():
    z = np.nextafter(7.63, 7.6)
    result = c20.summarize_joint([7.6, z, 8.9])
    assert result.median == z and result.n_valid == 3 and np.isfinite(result.raw_error)
    assert np.isnan(result.value) and np.isnan(result.error)


def test_final_cut_on_joint_fit_singleton_and_weighted_contributors():
    z = np.array([[7.62, 7.63, 8.5, 8.5]])
    err = np.full_like(z, .05)
    used = {"R3": np.array([[1, 1, 0, 0]], bool), "N2": np.ones_like(z, bool)}
    solutions = c20.Solutions(np.zeros((1, *z.shape)), np.ones_like(z, int))
    reports = {k: c20.Individual(solutions, np.full_like(z, np.nan), err) for k in c20.METHODS}
    reports["N2"] = c20.Individual(solutions, np.array([[8.4, 7.63, 7.62, 7.63]]), err)
    reports["S2"] = c20.Individual(solutions, np.array([[8.5, 7.62, 7.61, 7.63]]), err)
    result = c20.joint_and_weighted_images(z, err, used=used, individual=reports)
    np.testing.assert_equal(result["O_H_COMBINED_C20"], [[np.nan, 7.63, np.nan, 7.63]])
    np.testing.assert_equal(result["O_H_COMBINED_C20_ERR"], [[np.nan, .05, np.nan, .05]])
    np.testing.assert_equal(result["COMBINED_C20_NMETHOD"], [[0, 2, 0, 1]])
    np.testing.assert_allclose(result["O_H_COMBINED_C20_WEIGHTED"], [[8.45, 7.63, np.nan, 7.63]])
    np.testing.assert_equal(result["COMBINED_C20_WEIGHTED_NMETHOD"], [[2, 1, 0, 2]])
    assert np.isnan(result["O_H_COMBINED_C20_WEIGHTED_ERR"][0, 2])
    assert np.isnan(result["COMBINED_C20_WEIGHTED_SCATTER"][0, 2])


def test_joint_summary_counts_only_exact_endpoint_fits():
    values = [7.6, np.nextafter(7.6, 8.), np.nextafter(8.9, 8.), 8.9]
    result = c20.summarize_joint(values)
    assert (result.n_lower, result.n_upper) == (1, 1)
    assert 7.6 < result.median < 8.9


@pytest.mark.parametrize("draws", [[], [np.nan, np.nan]])
def test_joint_summary_without_finite_draws(draws):
    result = c20.summarize_joint(draws)
    assert np.isnan([result.p16, result.median, result.p84, result.raw_error,
                     result.value, result.error]).all()
    assert (result.n_valid, result.n_lower, result.n_upper) == (0, 0, 0)


@pytest.mark.parametrize("draws", [[[8.2], [8.3]], [7.59], [8.91]])
def test_joint_summary_rejects_mixed_spectra_or_extrapolation(draws):
    with pytest.raises(ValueError):
        c20.summarize_joint(draws)


def test_joint_images_count_only_final_diagnostics_and_copy_individual_pair():
    # A full fit, a reduced fit, two singletons and no selected diagnostic.
    used = {name: np.array([mask], bool) for name, mask in {
        "R3": [1, 1, 0, 0, 0], "N2": [1, 1, 1, 0, 0], "S2": [1, 0, 0, 1, 0],
    }.items()}
    z = np.array([[8.72, 8.61, 8.79, np.nan, 8.42]])
    err = np.array([[.03, .06, .35, np.nan, .09]])
    solutions = c20.Solutions(np.zeros((1, *z.shape)), np.ones_like(z, int))
    reports = {k: c20.Individual(solutions, np.full_like(z, v), np.full_like(z, e))
               for k, v, e in [("N2", 8.604, .10004), ("S2", 8.25, .08)]}
    result = c20.joint_images(z, err, used=used, individual=reports)
    count = result["COMBINED_C20_NMETHOD"]
    assert count.dtype == np.int16
    np.testing.assert_equal(count, [[3, 2, 1, 1, 0]])
    np.testing.assert_equal(result["O_H_COMBINED_C20"], [[8.72, 8.61, 8.604, 8.25, np.nan]])
    np.testing.assert_equal(result["O_H_COMBINED_C20_ERR"], [[.03, .06, .10004, .08, np.nan]])
    np.testing.assert_equal(z, [[8.72, 8.61, 8.79, np.nan, 8.42]])
    np.testing.assert_equal(err, [[.03, .06, .35, np.nan, .09]])


def test_joint_images_rejections_have_count_zero_and_no_implicit_fallback():
    z = np.array([[7.6, 8.9, np.nan, 8.5, 8.6, 8.5, 8.5]])
    used = {"N2": np.ones_like(z, bool), "S2": np.arange(z.size)[None, :] < 3}
    n2 = c20.Individual(c20.Solutions(np.zeros((1, *z.shape)), np.ones_like(z, int)),
                        np.array([[8.4, 8.4, 8.4, np.nan, 8.3, 8.4, 8.3]]),
                        np.array([[.1, .1, .1, .1, np.nan, 0., np.inf]]))
    result = c20.joint_images(z, np.full_like(z, .04), used=used, individual={"N2": n2})
    assert np.isnan(result["O_H_COMBINED_C20"]).all()
    assert np.isnan(result["O_H_COMBINED_C20_ERR"]).all()
    assert not result["COMBINED_C20_NMETHOD"].any()


def test_joint_images_require_aligned_final_masks():
    z = np.array([[8.5]])
    for used in ({"N2": z}, {"S2": np.ones((2, 1), bool)}, {"other": z > 0}):
        with pytest.raises(ValueError):
            c20.joint_images(z, z, used=used, individual={})
    with pytest.raises(ValueError):
        c20.joint_images(z, z.ravel(), used={}, individual={})


def test_seven_images_count_joint_ratios_and_weighted_abundances_independently():
    # Three ratios vs six abundances, N2 fallback, no valid individual
    # abundance despite a joint fit, then a rejected joint median.
    z = np.array([[8.7, 8.8, 8.6, 8.9]])
    dz = np.full_like(z, .03)
    used = {"R3": np.array([[1, 0, 0, 1]], bool), "N2": np.ones_like(z, bool),
            "S2": np.array([[1, 0, 1, 1]], bool)}
    solutions = c20.Solutions(np.zeros((1, *z.shape)), np.ones_like(z, int))
    reports = {}
    for i, name in enumerate(c20.METHODS):
        values = np.array([[8.4 if i < 3 else 8.6, 8.61 if name == "N2" else np.nan,
                            np.nan, 8.5]])
        errors = np.array([[.1 if i < 3 else .2, .12, np.nan, .1 if i < 4 else np.nan]])
        reports[name] = c20.Individual(solutions, values, errors)
    result = c20.joint_and_weighted_images(z, dz, used=used, individual=reports)
    expected = {
        "O_H_COMBINED_C20": [8.7, 8.61, 8.6, np.nan],
        "O_H_COMBINED_C20_ERR": [.03, .12, .03, np.nan],
        "COMBINED_C20_NMETHOD": [3, 1, 2, 0],
        "O_H_COMBINED_C20_WEIGHTED": [8.44, 8.61, np.nan, 8.5],
        "O_H_COMBINED_C20_WEIGHTED_ERR": [np.sqrt(1./375 + .08**2), .12, np.nan, .05],
        "COMBINED_C20_WEIGHTED_NMETHOD": [6, 1, 0, 4],
        "COMBINED_C20_WEIGHTED_SCATTER": [.08, 0., np.nan, 0.],
    }
    assert result.keys() == expected.keys()
    for key, values in expected.items():
        assert result[key].dtype == (np.int16 if key.endswith("_NMETHOD") else np.float64)
        np.testing.assert_allclose(result[key], [values], atol=1.e-14)
    reports["RS32"] = c20.Individual(solutions, z.T, dz.T)
    with pytest.raises(ValueError, match="joint grid"):
        c20.joint_and_weighted_images(z, dz, used=used, individual=reports)
