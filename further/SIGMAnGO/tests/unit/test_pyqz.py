"""The native spatial and integrated pyqz recipes use different random streams."""

from contextlib import nullcontext
from types import SimpleNamespace

import numpy as np
import pytest

from sigmango.models import pyqz
from sigmango.models.inputs import BinInputs, BinSpectra, ModelInputs


def sample():
    ids = np.array([0, 1, 7, 12])
    flux = np.array([[1., 2., 3., 4., 5., 6.]]) + ids[:, None]
    errors = np.tile([.1, .2, .3, .4, .3, .4], (4, 1))
    rows = np.array([[2, 0, 2], [1, -1, 3]])
    counts = np.array([1, 1, 2, 1])
    old = np.array([0, 1, 1, 0])
    corrected = BinInputs(BinSpectra(ids, flux, errors, counts), rows, old)
    raw = BinInputs(BinSpectra(ids, flux / 2, errors / 2, counts), rows, old)
    return ModelInputs(corrected, raw)


def row(q=7.6, z=8.4, flag=13, offgrid=1.2, error=.05):
    return (np.array([[1., flag, error, z, .03, q, offgrid]]),
            ["LogQ", "flag", "err(LogQ{KDE})", "<gas[O]+12{KDE}>",
             "err(gas[O]+12{KDE})", "<LogQ{KDE}>", "rs_offgrid"])


def fake(monkeypatch, solve):
    runtime = SimpleNamespace(get_global_qz=solve)
    monkeypatch.setattr(pyqz, "model_runtime", lambda name: nullcontext(runtime))


def assert_state(state):
    for before, after in zip(state, np.random.get_state(), strict=True):
        np.testing.assert_equal(before, after)


def test_spatial_order_settings_errors_and_maps(monkeypatch):
    calls = []
    draws = []

    def solve(data, columns, diagnostics, **settings):
        calls.append((data.copy(), columns, diagnostics, settings))
        draws.append(np.random.random())
        if len(calls) == 2:
            return row(np.nan, np.nan, 8, np.nan)
        if len(calls) == 3:
            raise ArithmeticError("one failed bin")
        return row(flag=91234)

    fake(monkeypatch, solve)
    state = np.random.get_state()
    run = pyqz.fit_spatial(sample())
    assert_state(state)
    np.testing.assert_equal(draws, np.random.RandomState(20260823).random(4))
    np.testing.assert_equal(run.bin_ids, [1, 7, 0, 12])
    data, columns, diagnostics, settings = calls[0]
    np.testing.assert_equal(data, [[5., .4, 13., .5, 3., .2]])
    assert columns == ["[NII]", "std[NII]", "[SII]+", "std[SII]+", "[OIII]", "std[OIII]"]
    assert diagnostics == ["[NII]/[SII]+;[OIII]/[SII]+"]
    assert settings == dict(qzs=["LogQ", "gas[O]+12"], Pk=5., kappa=np.inf, struct="pp",
                            sampling=2, error_pdf="normal", srs=800, flag_level=2.,
                            KDE_method="multiv", KDE_qz_sampling=101j, KDE_do_singles=True,
                            verbose=False, nproc=1)
    assert not run.recoveries and len(run.failures) == 1
    assert run.failures[0][0] == 0 and "one failed bin" in run.failures[0][1]
    maps = run.images()
    assert maps["PYQZ_FLAG"].dtype == np.int32 and maps["PYQZ_VALID"].dtype == np.int16
    np.testing.assert_equal(maps["PYQZ_VALID"], [[0, 0, 0], [1, -99, 1]])
    np.testing.assert_equal(maps["PYQZ_FLAG"], [[8, -99, 8], [91234, -99, 91234]])
    np.testing.assert_equal(maps["O_H_PYQZ"], [[np.nan]*3, [8.4, np.nan, 8.4]])
    assert maps["LOG_Q_PYQZ"][1, 0] == 7.6 and maps["O_H_PYQZ_ERR"][1, 0] == .03
    assert maps["LOG_U_PYQZ"][1, 0] == 7.6 - 10.47712125472
    assert maps["LOG_Q_PYQZ_ERR"][1, 0] == maps["LOG_U_PYQZ_ERR"][1, 0] == .05
    assert maps["PYQZ_RS_OFFGRID"][1, 2] == 1.2


def test_zero_eligible_bins_need_no_model_installation(monkeypatch):
    inputs = sample()
    spec = inputs.corrected.spectra.take(slice(0, 0))
    empty = BinInputs(spec, np.full((2, 3), -1), np.array([], dtype=int))
    monkeypatch.setattr(pyqz, "model_runtime", lambda *_: pytest.fail("unnecessary import"))
    result = pyqz.fit_spatial(ModelInputs(empty, inputs.raw))
    assert result.results["flag"].dtype == np.int32 and result.bin_ids.shape == (0,)
    assert np.all(result.images()["PYQZ_VALID"] == -99)
    assert np.isnan(result.images()["LOG_U_PYQZ"]).all()


def test_nonempty_batch_without_a_solution_stops(monkeypatch):
    fake(monkeypatch, lambda *a, **kw: row(q=np.nan, flag=8))
    with pytest.raises(RuntimeError, match="every eligible"):
        pyqz.fit_spatial(sample())


def test_progress_exception_restores_rng(monkeypatch):
    fake(monkeypatch, lambda *a, **kw: row())
    state = np.random.get_state()

    def stop(done, total, identifier):
        assert (done, total, identifier) == (1, 4, 1)
        raise LookupError("interrupted")

    with pytest.raises(LookupError, match="interrupted"):
        pyqz.fit_spatial(sample(), progress=stop)
    assert_state(state)


def test_no_spatial_recovery_even_for_an_undefined_contour_error(monkeypatch):
    def solve(data, *args, **kwargs):
        return row(error=np.nan) if data[0, 0] == 5. else row()
    fake(monkeypatch, solve)
    run = pyqz.fit_spatial(sample())
    assert not run.failures and not run.recoveries
    assert run.results["valid"][0] == 0
    assert run.results["o_h"][0] == 8.4 and np.isnan(run.results["log_u_err"][0])


def test_integrated_resets_each_aperture_and_never_recovers_flag_eight(monkeypatch):
    draws = []

    def solve(*args, **kwargs):
        draws.append(np.random.random())
        return row(q=np.nan, flag=8)

    fake(monkeypatch, solve)
    state = np.random.get_state()
    fit = pyqz.fit_integrated(sample().corrected.spectra)
    assert_state(state)
    assert draws == [np.random.RandomState(20260823).random()] * 4
    assert not fit.recoveries and not fit.failures
    assert np.all(fit.results["flag"] == 8) and not fit.results["valid"].any()
    with pytest.raises(ValueError, match="integrated"):
        fit.images()


@pytest.mark.parametrize("field", ["flag", "shape", "columns"])
def test_bad_package_row_is_diagnosed_without_narrowing_or_guessing(field):
    values, names = row()
    if field == "flag":
        values[0, 1] = 2**31
    elif field == "shape":
        values = np.vstack([values, values])
    else:
        names[-1] = "different"
    with pytest.raises((ValueError, KeyError)):
        pyqz._extract(values, names)


@pytest.mark.parametrize("value", [0., -1., np.nan, np.inf])
def test_integrated_rejects_ineligible_flux_or_uncertainty(value, monkeypatch):
    monkeypatch.setattr(pyqz, "model_runtime", lambda *_: pytest.fail("ineligible spectrum"))
    for name in ("fluxes", "errors"):
        spec = sample().corrected.spectra
        values = getattr(spec, name).copy()
        values[0, 1] = value
        args = {**vars(spec), name: values}
        with pytest.raises(ValueError, match="positive corrected"):
            pyqz.fit_integrated(BinSpectra(**args))


def narrow():
    return BinSpectra(np.array([4]), np.array([[10., 5., 28.6, 4., 3., 2.]]),
                      np.full((1, 6), .01), np.ones(1, dtype=int))


class NarrowGrid:
    """A smooth diagnostic whose narrow PDF the native grid fails to resolve."""

    def __init__(self, mode):
        self.mode = mode
        self.calls = 0
        self.pyqzm = SimpleNamespace(
            diagnostics={pyqz.DIAGNOSTIC: {"coeffs": [[1, 0], [0, 1]]}},
            QZs_lim={"MV": {"LogQ": (6.5, 8.5), "gas[O]+12": (8., 8.875)}},
            M_version="MV", PDF_cont_level=.61,
        )

    def get_global_qz(self, data, *args, **kwargs):
        from scipy.stats import truncnorm

        # An independent replay of the package's sampling before its contour fails.
        draws = []
        for value, error in zip(data[0, ::2], data[0, 1::2], strict=True):
            draws.append(np.r_[value, truncnorm(-value / error, np.inf, loc=value, scale=error).rvs(800)])
        self.ratios = [np.log10(draws[j] / draws[1]) for j in (0, 2)]
        if self.mode == "exception":
            raise LookupError("native contour")
        return row(q=np.nan, z=np.nan, flag=0)

    def interp_qz(self, key, ratios, diagnostic, **kwargs):
        self.calls += 1
        np.testing.assert_array_equal(ratios, self.ratios)
        if key == "LogQ":
            values = 7.2 + .08 * ratios[0] + .03 * ratios[1]
        else:
            values = 8.5 + .02 * ratios[0] - .04 * ratios[1]
        if self.mode == "offgrid":
            values[0] = np.nan
        elif self.mode == "too-few":
            values[3:] = np.nan
        elif self.mode == "zero-width":
            values[:] = 8.
        return values


@pytest.mark.parametrize("mode", ["nonfinite", "exception"])
def test_adaptive_integrated_fit_replays_identical_draws(monkeypatch, mode):
    runtime = NarrowGrid(mode)
    monkeypatch.setattr(pyqz, "model_runtime", lambda *_: nullcontext(runtime))
    state = np.random.get_state()
    fit = pyqz.fit_integrated(narrow())
    assert_state(state)
    assert runtime.calls == 2 and not fit.failures
    assert len(fit.recoveries) == 1 and fit.recoveries[0][0] == 4
    assert ("LookupError" in fit.recoveries[0][1]) == (mode == "exception")
    assert fit.results["valid"].item() == 1 and fit.results["rs_offgrid"].item() == 0
    assert fit.results["log_q"].item() == pytest.approx(7.2 + .08*np.log10(.8), abs=.001)
    assert fit.results["o_h"].item() == pytest.approx(8.5 + .02*np.log10(.8), abs=.001)
    for name in ("log_q_err", "o_h_err"):
        assert 0. < fit.results[name].item() < .001


@pytest.mark.parametrize("mode,message", [("offgrid", "outside"), ("too-few", "three joint"),
                                         ("zero-width", "bandwidth")])
def test_failed_adaptive_fit_preserves_native_qc(monkeypatch, mode, message):
    runtime = NarrowGrid(mode)
    monkeypatch.setattr(pyqz, "model_runtime", lambda *_: nullcontext(runtime))
    fit = pyqz.fit_integrated(narrow())
    assert not fit.recoveries and len(fit.failures) == 1
    assert message in fit.failures[0][1]
    assert fit.results["valid"][0] == 0 and fit.results["flag"][0] == 0
    assert np.isnan(fit.results["o_h"][0])
