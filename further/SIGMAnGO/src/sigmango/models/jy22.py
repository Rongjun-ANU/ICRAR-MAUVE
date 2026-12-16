"""JY22 inference for raw MAUVE line fluxes and their shared-denominator covariance."""

from dataclasses import dataclass

import numpy as np

from ._jy22_grid import GRID_PATH, GRID_SHA256, SHAPE, SOLAR_OH, U_RANGE, Grid, load_grid
from .inputs import BinInputs, BinSpectra, LINE_NAMES, ModelInputs


DEPLETION = .22
CHI2_MAX = 25.
OH_EDGE, U_EDGE, BAD_POSTERIOR, BAD_COVARIANCE, EXCEPTION, POOR_FIT = 1, 2, 4, 8, 16, 32
INTEGERS = dict(flag="JY22_FLAG", fit_ok="JY22_FIT_OK", valid="JY22_VALID")
IMAGES = {stem + suffix: name + suffix for stem, name in (
    ("o_h", "O_H_JY22"), ("o_h_pre", "O_H_JY22_PREDEP"), ("log_u", "LOG_U_JY22")
) for suffix in ("", "_16", "_84")}
IMAGES.update(chi2_min="JY22_CHI2_MIN", resid_n2="JY22_RESID_N2", resid_s2="JY22_RESID_S2",
              resid_r3="JY22_RESID_R3", resid_norm="JY22_RESID_NORM", **INTEGERS)


def recipe():
    return dict(grid=GRID_PATH.name, grid_sha256=GRID_SHA256, shape=list(SHAPE), log_u=list(U_RANGE),
                solar_o_h=SOLAR_OH, interpolation="linear", prior="flat grid", ratios=["N2", "S2", "R3"],
                lines=list(LINE_NAMES), inputs="raw", covariance="six independent errors, shared Halpha",
                error_inflation=1., depletion_dex=DEPLETION, chi2_max=CHI2_MAX,
                summaries="marginal means, 16th and 84th percentiles",
                residuals="observed minus model log ratios at minimum chi-square")


@dataclass(frozen=True)
class JY22Fit:
    bin_ids: np.ndarray
    ratios: np.ndarray
    covariances: np.ndarray
    results: dict[str, np.ndarray]
    failures: tuple[tuple[int, str], ...]
    batch: BinInputs | None

    def images(self):
        if self.batch is None:
            raise ValueError("An integrated JY22 fit has no spatial grid")
        maps = self.batch.broadcast(self.results)
        return {name: maps[key] for key, name in IMAGES.items()}


def ratios_and_covariance(flux, error):
    """Log N2, S2 and R3, then J diag(variance) Jᵀ in the same order."""
    flux, error = np.asarray(flux, dtype=float), np.asarray(error, dtype=float)
    for values in (flux, error):
        if values.shape != (6,) or not np.all(np.isfinite(values) & (values > 0.)):
            raise ValueError("Expected positive finite raw fluxes and errors in six lines")
    hb, oiii, ha, nii, blue, red = flux
    sulphur = blue + red
    ratios = np.array([np.log10(nii / ha), np.log10(sulphur / ha), np.log10(oiii / hb)])
    jacobian = np.zeros((3, 6))
    scale = 1. / np.log(10.)
    jacobian[:2, 2] = -scale / ha
    jacobian[0, 3] = scale / nii
    jacobian[1, 4:] = scale / sulphur
    jacobian[2, :2] = (-scale / hb, scale / oiii)
    cov = jacobian @ np.diag(error**2) @ jacobian.T
    cov = .5 * (cov + cov.T)
    if not np.isfinite(ratios).all() or not np.isfinite(cov).all():
        raise ValueError("Non-finite JY22 inputs")
    return ratios, cov


def _limits(axis, mass):
    """Match the historical cumulative interpolation, omitting zero-weight nodes."""
    positive = mass > 0.
    weights = mass[positive]
    points = axis[positive]
    cdf = np.cumsum(weights / weights.sum())
    lo, hi = np.interp([.16, .84], cdf, points, left=points[0], right=points[-1])
    edge = (np.isclose(mass[[0, -1]], mass.max(), rtol=1.e-12, atol=1.e-15).any()
            or np.isclose([lo, hi], axis[[0, -1]], rtol=0., atol=1.e-12).any())
    return lo, hi, bool(edge)


def _failed(flag):
    return {**dict.fromkeys(IMAGES, np.nan), "flag": flag, "fit_ok": 0, "valid": 0}


def infer(grid: Grid, ratios, covariance):
    """Use the joint error ellipse at each node. The fit screen never removes measurements."""
    cov = np.asarray(covariance, dtype=float)
    if (cov.shape != (3, 3) or not np.isfinite(cov).all()
            or not np.allclose(cov, cov.T, rtol=1.e-10, atol=1.e-14)):
        return _failed(BAD_COVARIANCE)
    try:
        factor = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError:
        return _failed(BAD_COVARIANCE)
    observed = np.asarray(ratios, dtype=float)
    if observed.shape != (3,) or not np.isfinite(observed).all():
        return _failed(BAD_POSTERIOR)
    differences = (grid.ratios - observed).reshape(-1, 3)
    whitened = np.linalg.solve(factor, differences.T).T
    chi2 = np.sum(whitened**2, axis=1).reshape(grid.ratios.shape[:2])
    if not np.isfinite(chi2).any():
        return _failed(BAD_POSTERIOR)
    best = np.nanargmin(chi2)
    minimum = float(chi2.flat[best])
    with np.errstate(under="ignore"):
        likelihood = np.exp(-.5 * (chi2 - minimum))
    total = likelihood.sum()
    if not np.isfinite(total) or total <= 0.:
        return _failed(BAD_POSTERIOR)
    posterior = likelihood / total
    mz, mu = posterior.sum(axis=1), posterior.sum(axis=0)
    lo, hi, z_edge = _limits(grid.oh_pre, mz)
    u_lo, u_hi, u_edge = _limits(grid.log_u, mu)
    z = np.sum(mz * grid.oh_pre)
    residual = -differences[best]
    flag = (OH_EDGE if z_edge else 0) | (U_EDGE if u_edge else 0)
    if minimum > CHI2_MAX:
        flag |= POOR_FIT
    values = dict(o_h_pre=z, o_h_pre_16=lo, o_h_pre_84=hi, o_h=z-DEPLETION,
                  o_h_16=lo-DEPLETION, o_h_84=hi-DEPLETION,
                  log_u=np.sum(mu * grid.log_u), log_u_16=u_lo, log_u_84=u_hi,
                  chi2_min=minimum, resid_n2=residual[0], resid_s2=residual[1], resid_r3=residual[2],
                  resid_norm=np.linalg.norm(residual))
    if not np.isfinite(list(values.values())).all():
        return _failed(BAD_POSTERIOR)
    return dict(values, flag=flag, fit_ok=int(minimum <= CHI2_MAX), valid=1)


def _run(spectra, *, batch, progress, grid):
    ids, counts = spectra.bin_ids, spectra.pixel_counts
    n = ids.size
    if (ids.ndim != 1 or ids.dtype.kind not in "iu" or np.any(ids < 0) or np.unique(ids).size != n
            or spectra.line_names != LINE_NAMES or counts.shape != (n,) or not np.all(counts > 0)
            or spectra.fluxes.shape != (n, 6) or spectra.errors.shape != (n, 6)):
        raise ValueError("Expected distinct nonnegative IDs and one nonempty raw six-line spectrum per ID")
    ratios = np.full((n, 3), np.nan)
    cov = np.full((n, 3, 3), np.nan)
    results = {k: np.empty(n, dtype=np.int16 if k in INTEGERS else np.float64) for k in IMAGES}
    failures = []
    if n:
        if grid is None:
            grid = load_grid()
        for i, identifier in enumerate(ids):
            try:
                ratios[i], cov[i] = ratios_and_covariance(spectra.fluxes[i], spectra.errors[i])
            except ValueError:
                row = _failed(BAD_COVARIANCE)
            else:
                try:
                    row = infer(grid, ratios[i], cov[i])
                except Exception as exc:
                    failures.append((int(identifier), f"{type(exc).__name__}: {exc}"))
                    row = _failed(EXCEPTION)
            for key, array in results.items():
                array[i] = row[key]
            if progress is not None:
                progress(i + 1, n, int(identifier))
        if batch is not None and not results["valid"].any():
            detail = f" First failure: {failures[0]}" if failures else ""
            raise RuntimeError("JY22 failed for every eligible spatial bin." + detail)
    return JY22Fit(ids, ratios, cov, results, tuple(failures), batch)


def fit_spatial(inputs: ModelInputs, *, progress=None, grid=None) -> JY22Fit:
    """Fit each eligible raw BINID once, including those outside the historical selections."""
    batch = inputs.for_method("jy22")
    return _run(batch.spectra, batch=batch, progress=progress, grid=grid)


def fit_integrated(spectra: BinSpectra, *, grid=None) -> JY22Fit:
    """Fit raw sums and their errors for each nonempty aperture."""
    return _run(spectra, batch=None, progress=None, grid=grid)
