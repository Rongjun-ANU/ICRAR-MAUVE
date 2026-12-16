"""Raw six-line JY22 covariance, grid inference, depletion and pixel support."""

import json

import numpy as np
import pytest
from astropy.io import fits

from sigmango.models import jy22, _jy22_grid as grids
from sigmango.models.inputs import BinInputs, BinSpectra, ModelInputs


def sample():
    ids = np.array([0, 3, 7])
    raw = np.array([[2., 1., 6., 3., 2., 1.]]) + ids[:, None]
    errors = raw * .05
    counts = np.array([2, 1, 1])
    rows = np.array([[1, 0, 2], [-1, 0, -1]])
    old = np.array([0, 1, 1])
    return ModelInputs(BinInputs(BinSpectra(ids, raw**2, errors, counts), rows, old),
                       BinInputs(BinSpectra(ids, raw, errors, counts), rows, old))


def example_grid():
    z, u = np.arange(5.) * .1 + 8., np.arange(5.) * .25 - 4.
    i, j = np.meshgrid(np.arange(-2., 3.), np.arange(-2., 3.), indexing="ij")
    return jy22.Grid(z, u, np.stack([i, j, i*0.], axis=-1))


def test_locked_grid_limits_shape_and_recipe(tmp_path):
    grid = jy22.load_grid()
    assert grid.ratios.shape == (200, 200, 3) and grid.ratios.dtype == np.float64
    np.testing.assert_allclose(grid.oh_pre[[0, -1]], [7.38897, 9.19], atol=1e-7)
    np.testing.assert_equal(grid.log_u[[0, -1]], [-4., -.5])
    assert grid.ratios.flags.writeable is False
    recipe = jy22.recipe()
    assert json.loads(json.dumps(recipe, allow_nan=False)) == recipe
    assert recipe["depletion_dex"] == .22 and recipe["chi2_max"] == 25.
    assert recipe["grid_sha256"] == "d7a219b60c9a1ea8b29339988c84b1832028b28b3c417d1c3c58b420831eb38a"
    changed = tmp_path / "other.fits"
    changed.write_bytes(b"wrong grid")
    with pytest.raises(ValueError, match="checksum"):
        jy22.load_grid(changed)


@pytest.mark.parametrize("problem", ["missing", "duplicate", "kind", "nan", "column"])
def test_incomplete_or_corrupt_grid_rejected(problem):
    with fits.open(grids.GRID_PATH, memmap=False) as hdus:
        rows = np.array(hdus[1].data)
    if problem == "missing":
        rows = rows[:-1]
    elif problem == "duplicate":
        rows[0] = rows[1]
    elif problem == "kind":
        rows["grid_kind"][0] = "native"
    elif problem == "column":
        rows = rows[["log_U", "log_Z_Zsun"]]
    else:
        rows["log_N2_NII6584_Halpha"][0] = np.nan
    with pytest.raises(ValueError):
        grids._source(rows)


def test_order_independent_ratio_surface():
    with fits.open(grids.GRID_PATH, memmap=False) as hdus:
        rows = np.array(hdus[1].data)
    z, u, data = grids._source(rows[::-1])
    assert data.shape == (40, 40, 3)
    assert (np.diff(z) > 0).all() and (np.diff(u) > 0).all()
    ix, iy = np.searchsorted(z, rows["log_Z_Zsun"]), np.searchsorted(u, rows["log_U"])
    columns = ("log_N2_NII6584_Halpha", "log_S2_SII6717_6731_Halpha", "log_R3_OIII5007_Hbeta")
    for k, col in enumerate(columns):
        np.testing.assert_equal(data[ix, iy, k], rows[col])


def test_raw_log_ratios_and_shared_denominator_by_finite_differences():
    flux = np.array([2., 1., 7., 2.5, 1., .5])
    errors = np.array([.13, .04, .31, .08, .1, .15])
    ratios, cov = jy22.ratios_and_covariance(flux, errors)
    np.testing.assert_allclose(ratios, np.log10([2.5/7., 1.5/7., .5]))
    step = 1.e-5
    def transform(f):
        return np.log10([f[3], f[4]+f[5], f[1]]) - np.log10([f[2], f[2], f[0]])
    derivatives = np.stack([(transform(flux+d) - transform(flux-d))/(2*step)
                            for d in np.eye(6)*step], axis=1)
    np.testing.assert_allclose(cov, (derivatives*errors**2) @ derivatives.T, rtol=1.e-9, atol=1.e-14)
    assert cov[0, 1] == pytest.approx((errors[2]/flux[2]/np.log(10.))**2)
    assert cov[0, 2] == cov[1, 2] == 0.
    assert np.min(np.linalg.eigvalsh(cov)) > 0.
    scaled, new_cov = jy22.ratios_and_covariance(100.*flux, 100.*errors)
    np.testing.assert_allclose(scaled, ratios)
    np.testing.assert_allclose(new_cov, cov)


@pytest.mark.parametrize("bad", [np.zeros((3, 3)), np.eye(2), np.diag([np.nan, 1, 1]),
                                 np.diag([-1., 2., 3.]), np.triu(np.ones((3, 3)))])
def test_invalid_covariance_has_own_failure_code(bad):
    row = jy22.infer(example_grid(), np.zeros(3), bad)
    assert row["flag"] == 8 and row["fit_ok"] == row["valid"] == 0
    assert np.isnan(row["chi2_min"])


def test_invalid_observation_with_valid_covariance():
    row = jy22.infer(example_grid(), [0., np.nan, 0.], np.eye(3))
    assert row["flag"] == 4 and row["valid"] == 0


@pytest.mark.parametrize("r3,ok,flag", [(5., 1, 0), (5.01, 0, 32), (-6., 0, 32)])
def test_threshold_preserves_finite_mismatch_and_signed_residuals(r3, ok, flag):
    row = jy22.infer(example_grid(), np.array([0., 0., r3]), np.diag([.001, .001, 1.]))
    assert row["flag"] == flag and row["fit_ok"] == ok and row["valid"] == 1
    assert row["chi2_min"] == pytest.approx(r3**2)
    assert row["resid_r3"] == r3 and row["resid_norm"] == abs(r3)
    assert row["o_h_pre"] == pytest.approx(8.2) and row["log_u"] == pytest.approx(-3.5)
    for suffix in ("", "_16", "_84"):
        assert row["o_h"+suffix] == row["o_h_pre"+suffix] - .22


@pytest.mark.parametrize("offset,flag", [([-2., 0., 0.], 1), ([0., 2., 0.], 2), ([-2., 2., 8.], 35)])
def test_edges_and_collapsed_percentiles(offset, flag):
    row = jy22.infer(example_grid(), offset, np.eye(3)*1.e-10)
    assert row["flag"] == flag and row["fit_ok"] == int(flag < 32)
    assert row["o_h_16"] == row["o_h"] == row["o_h_84"]
    assert row["log_u_16"] == row["log_u"] == row["log_u_84"]


def test_quantile_uses_only_positive_nodes_and_reports_any_tied_edge():
    axis = np.array([1., 2., 3., 4.])
    lo, hi, edge = jy22._limits(axis, np.array([0., .2, 0., .8]))
    assert lo == 2. and hi == pytest.approx(3.6) and edge
    assert jy22._limits(axis, np.array([.1, .4, .1, .4]))[2]
    assert jy22._limits(axis, np.array([.2, .4, .3, .1]))[2]


def test_spatial_order_uses_raw_errors_and_preserves_failure_states(monkeypatch):
    inputs = sample()
    events = []
    actual = jy22.infer
    def solve(grid, values, cov):
        if len(events) == 1:
            raise ArithmeticError("one bad fit")
        return actual(grid, values, cov)
    monkeypatch.setattr(jy22, "infer", solve)
    fit = jy22.fit_spatial(inputs, progress=lambda *args: events.append(args))
    assert events == [(1, 3, 0), (2, 3, 3), (3, 3, 7)]
    assert fit.failures == ((3, "ArithmeticError: one bad fit"),)
    np.testing.assert_equal(fit.ratios[0], np.log10([.5, .5, .5]))
    assert np.all(fit.covariances[:, 0, 1] > 0.)
    maps = fit.images()
    assert len(maps) == len(fit.results) == 17
    assert all(v.dtype == (np.int16 if k in jy22.INTEGERS else np.float64) for k, v in fit.results.items())
    np.testing.assert_equal(maps["JY22_VALID"], [[0, 1, 1], [-99, 1, -99]])
    assert maps["JY22_FLAG"][0, 0] == 16 and maps["JY22_FIT_OK"][0, 0] == 0
    assert maps["JY22_FLAG"][1, 0] == -99
    assert np.isnan(maps["O_H_JY22"][0, 0]) and np.isnan(maps["O_H_JY22"][1, 0])
    assert maps["O_H_JY22"][0, 1] == maps["O_H_JY22"][1, 1]
    assert np.isfinite(maps["O_H_JY22"][0, 1])


def test_empty_or_failed_batch(monkeypatch):
    inputs = sample()
    empty = BinInputs(inputs.raw.spectra.take(slice(0, 0)), np.full((2, 2), -1), np.array([], int))
    monkeypatch.setattr(jy22, "load_grid", lambda: pytest.fail("empty batch read grid"))
    assert np.all(jy22.fit_spatial(ModelInputs(inputs.corrected, empty)).images()["JY22_FLAG"] == -99)
    monkeypatch.setattr(jy22, "load_grid", example_grid)
    monkeypatch.setattr(jy22, "infer", lambda *args: 1/0)
    with pytest.raises(RuntimeError, match="every eligible"):
        jy22.fit_spatial(inputs)
    fit = jy22.fit_integrated(inputs.raw.spectra)
    assert np.all(fit.results["flag"] == 16)
    with pytest.raises(ValueError, match="integrated"):
        fit.images()


@pytest.mark.parametrize("column,bad", [("fluxes", 0.), ("errors", -1.), ("errors", np.nan)])
def test_invalid_row_does_not_contaminate_other_apertures(column, bad):
    fields = {k: v.copy() for k, v in vars(sample().raw.spectra).items()}
    fields[column][1, 3] = bad
    fit = jy22.fit_integrated(BinSpectra(**fields))
    np.testing.assert_equal(fit.results["valid"], [1, 0, 1])
    assert fit.results["flag"][1] == 8 and np.isnan(fit.ratios[1]).all()
    assert np.isnan(fit.covariances[1]).all()


@pytest.mark.parametrize("key,bad", [("bin_ids", [0, 2, 2]), ("pixel_counts", [1, 0, 1]),
                                     ("errors", np.ones((3, 5)))])
def test_malformed_batch_fails_before_loading_grid(monkeypatch, key, bad):
    monkeypatch.setattr(jy22, "load_grid", lambda: pytest.fail("invalid batch read grid"))
    fields = dict(vars(sample().raw.spectra), **{key: np.asarray(bad)})
    with pytest.raises(ValueError, match="six-line spectrum"):
        jy22.fit_integrated(BinSpectra(**fields))


def test_nonzero_cross_covariance_changes_minimum_and_normalised_marginals():
    grid = example_grid()
    observed = np.array([.42, -.44, .03])
    covariance = np.array([[.25, .19, 0.], [.19, .25, 0.], [0., 0., .12]])
    row = jy22.infer(grid, observed, covariance)
    residual = observed - grid.ratios
    chi = np.einsum("...i,ij,...j->...", residual, np.linalg.inv(covariance), residual)
    weight = np.exp(-.5*chi)
    assert row["chi2_min"] == pytest.approx(chi.min())
    assert row["o_h_pre"] == pytest.approx(np.average(grid.oh_pre, weights=weight.sum(axis=1)))
    assert row["log_u"] == pytest.approx(np.average(grid.log_u, weights=weight.sum(axis=0)))
    diagonal = jy22.infer(grid, observed, np.diag(np.diag(covariance)))
    assert row["chi2_min"] != pytest.approx(diagonal["chi2_min"])
