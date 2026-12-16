"""Behaviour of the corrected six-line HII model and its three independent flags."""

from contextlib import nullcontext
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from sigmango.models import nebulabayes as nb
from sigmango.models.inputs import BinInputs, BinSpectra, ModelInputs


def sample():
    ids = np.array([0, 4, 11])
    flux = np.array([[2., 1., 6., 3., 2., 1.]]) + ids[:, None]
    error = np.broadcast_to([.1, .2, .3, .15, .1, .3], flux.shape)
    rows = np.array([[1, 0, 2], [1, -1, 0]])
    counts = np.array([2, 2, 1])
    old = np.array([0, 1, 1])
    corrected = BinInputs(BinSpectra(ids, flux, error, counts), rows, old)
    raw = BinInputs(BinSpectra(ids, flux**2, error, counts), rows, old)
    return ModelInputs(corrected, raw)


def result():
    axes, densities, rows = {}, {}, {}
    for i, (param, offset) in enumerate([("log P/k", 5.), ("12 + log O/H", 8.), ("log U", -4.)]):
        axes[param] = np.array([0., 1., 3.]) + offset
        densities[param] = np.array([1., 3., 1.])
        rows[param] = {"Estimate": offset+1., "CI68_low": offset, "CI68_high": offset+3.,
                       "Est_at_lower?": "N", "Est_at_upper?": "N", "n_local_maxima": i+1}
    grid = SimpleNamespace(paramName2paramValueArr=axes)
    return SimpleNamespace(Posterior=SimpleNamespace(Grid_spec=grid, marginalised_1D=densities,
                           DF_estimates=pd.DataFrame.from_dict(rows, orient="index"), best_model={"chi2": 3.5}))


def model(monkeypatch, solve):
    monkeypatch.setattr(nb, "model_runtime", lambda package: nullcontext(package))

    def make(package, names, **settings):
        assert package == "NebulaBayes" and tuple(names) == nb.LINES
        assert settings == dict(interpd_grid_shape=(40, 20, 160), interp_order=1, grid_error=.10)
        return solve

    monkeypatch.setattr(nb, "make_hii_model", make)


def test_settings_normalisation_and_spatial_placement(monkeypatch):
    calls, events = [], []

    def solve(flux, error, names, **kwargs):
        calls.append((flux, error, names, kwargs))
        if len(calls) == 2:
            raise ArithmeticError("bad bin")
        return result()

    model(monkeypatch, solve)
    fit = nb.fit_spatial(sample(), progress=lambda *args: events.append(args))
    assert events == [(1, 3, 0), (2, 3, 4), (3, 3, 11)]
    assert len(calls) == 3 and fit.failures == ((4, "ArithmeticError: bad bin"),)
    flux, error, names, settings = calls[0]
    assert names == ["Hbeta", "OIII5007", "Halpha", "NII6583", "SII6716", "SII6731"]
    assert settings == dict(norm_line="Hbeta", deredden=False, prior="Uniform",
                            likelihood_lines=None, verbosity="ERROR")
    np.testing.assert_equal(flux, [1., .5, 3., 1.5, 1., .5])
    np.testing.assert_allclose(error, flux * np.hypot([.05, .20, .05, .05, .05, .30], .05))
    maps = fit.images()
    assert len(maps) == len(fit.results) == 19
    assert all(data.dtype == (np.int16 if key in nb.INTEGERS else np.float64)
               for key, data in fit.results.items())
    np.testing.assert_equal(maps["NB_FLAG"], [[16, 0, 0], [16, -99, 0]])
    for key in ("NB_VALID", "NB_OH_RELIABLE", "NB_LOGU_RELIABLE", "NB_LOGPK_RELIABLE"):
        np.testing.assert_equal(maps[key], [[0, 1, 1], [0, -99, 1]])
    np.testing.assert_equal(maps["NB_NLOCALMAX"], [[-99, 3, 3], [-99, -99, 3]])
    np.testing.assert_equal(maps["O_H_NEBULABAYES"], [[np.nan, 9.25, 9.25], [np.nan, np.nan, 9.25]])
    assert maps["O_H_NEBULABAYES_MODE"][0, 1] == 9.
    assert maps["NB_CHI2_RED"][0, 1] == 3.5
    assert json.loads(json.dumps(nb.recipe(), allow_nan=False)) == nb.recipe()


@pytest.mark.parametrize("field,stem,bit", [
    ("12 + log O/H", "o_h", 1), ("log U", "log_u", 2), ("log P/k", "log_pk", 4),
])
@pytest.mark.parametrize("side,mark", [("lower", "Y"), ("upper", True)])
def test_each_edge_only_excludes_its_own_parameter(field, stem, bit, side, mark):
    data = result()
    data.Posterior.DF_estimates.loc[field, "Est_at_" + side + "?"] = mark
    row = nb._extract(data)
    assert row["flag"] == bit and row["valid"] == 1
    for key in ("o_h", "log_u", "log_pk"):
        assert row[key + "_reliable"] == int(key != stem)


def test_open_bounds_survive_the_spatial_broadcast(monkeypatch):
    data = result()
    table = data.Posterior.DF_estimates
    table.loc["log U", "CI68_high"] = np.inf
    table.loc["log P/k", ["CI68_low", "Est_at_lower?"]] = [-np.inf, "Y"]
    model(monkeypatch, lambda *a, **kw: data)
    maps = nb.fit_spatial(sample()).images()
    np.testing.assert_equal(maps["NB_FLAG"], [[12, 12, 12], [12, -99, 12]])
    assert maps["NB_VALID"][0, 1] == maps["NB_OH_RELIABLE"][0, 1] == 1
    assert maps["NB_LOGU_RELIABLE"][0, 1] == maps["NB_LOGPK_RELIABLE"][0, 1] == 0
    assert np.isposinf(maps["LOG_U_NEBULABAYES_CI68_HIGH"][0, 1])
    assert np.isneginf(maps["LOG_PK_NEBULABAYES_CI68_LOW"][0, 1])
    assert np.isnan(maps["LOG_PK_NEBULABAYES_CI68_LOW"][1, 1])


def test_nonfinite_mode_affects_validity_without_redefining_reliability():
    data = result()
    data.Posterior.DF_estimates.loc["log U", "Estimate"] = np.nan
    row = nb._extract(data)
    assert row["valid"] == 0 and row["log_u_reliable"] == 1


@pytest.mark.parametrize("axis,pdf", [
    ([0, 1], [1]), ([1], [1]), ([0, 0], [1, 2]), ([0, np.nan], [1, 2]),
    ([0, 1], [0, 0]), ([0, 1], [np.inf, 1]), ([0, 1], [-1, 2]),
])
def test_bad_marginal_is_a_failed_fit(axis, pdf):
    data = result()
    data.Posterior.Grid_spec.paramName2paramValueArr["log U"] = axis
    data.Posterior.marginalised_1D["log U"] = pdf
    with pytest.raises(ValueError):
        nb._extract(data)


def test_empty_and_all_failed_spatial_runs(monkeypatch):
    inputs = sample()
    empty = BinInputs(inputs.corrected.spectra.take(slice(0, 0)), np.full((1, 2), -1), np.array([], int))
    monkeypatch.setattr(nb, "model_runtime", lambda *_: pytest.fail("unnecessary import"))
    images = nb.fit_spatial(ModelInputs(empty, inputs.raw)).images()
    assert np.all(images["NB_VALID"] == -99) and np.all(np.isnan(images["LOG_U_NEBULABAYES"]))
    model(monkeypatch, lambda *a, **kw: None)
    with pytest.raises(RuntimeError, match="every eligible"):
        nb.fit_spatial(inputs)


def test_integrated_failure_is_retained_and_has_no_map(monkeypatch):
    model(monkeypatch, lambda *a, **kw: None)
    fit = nb.fit_integrated(sample().corrected.spectra.take([2]))
    assert fit.failures[0][0] == 11 and fit.results["flag"][0] == 16
    assert np.isnan(fit.results["o_h"][0])
    with pytest.raises(ValueError, match="integrated"):
        fit.images()


@pytest.mark.parametrize("column,bad", [("fluxes", 0.), ("errors", -1.), ("errors", np.nan)])
def test_invalid_spectra_rejected_before_starting_model(monkeypatch, column, bad):
    fields = {k: v.copy() for k, v in vars(sample().corrected.spectra).items()}
    fields[column][1, 3] = bad
    monkeypatch.setattr(nb, "model_runtime", lambda *_: pytest.fail("invalid inputs"))
    with pytest.raises(ValueError, match="positive"):
        nb.fit_integrated(BinSpectra(**fields))
