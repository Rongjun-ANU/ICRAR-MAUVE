"""MAUVE NebulaBayes inference on corrected six-line spatial or aperture spectra."""

from dataclasses import dataclass

import numpy as np

from .compatibility import FILES, NB_AXES, NB_GRID, VERSIONS, make_hii_model, model_runtime
from .inputs import BinInputs, BinSpectra, LINE_NAMES, ModelInputs, NOT_EVALUATED


LINES = ("Hbeta", "OIII5007", "Halpha", "NII6583", "SII6716", "SII6731")
GRID = dict(interpd_grid_shape=(40, 20, 160), interp_order=1, grid_error=0.10)
OPTIONS = dict(norm_line="Hbeta", deredden=False, prior="Uniform", likelihood_lines=None)
PARAMETERS = {"o_h": ("12 + log O/H", 1), "log_u": ("log U", 2), "log_pk": ("log P/k", 4)}
OPEN_INTERVAL = 8
EXCEPTION = 16

INTEGERS = dict(n_localmax="NB_NLOCALMAX", flag="NB_FLAG", o_h_reliable="NB_OH_RELIABLE",
                log_u_reliable="NB_LOGU_RELIABLE", log_pk_reliable="NB_LOGPK_RELIABLE", valid="NB_VALID")
IMAGES = {stem + suffix: stem.upper() + "_NEBULABAYES" + suffix.upper()
          for stem in PARAMETERS for suffix in ("", "_mode", "_ci68_low", "_ci68_high")}
IMAGES.update(chi2_red="NB_CHI2_RED", **INTEGERS)


def recipe():
    """Keep line order, interpolation and estimator conventions in the build record."""
    return dict(package=VERSIONS["NebulaBayes"], grid=NB_GRID, grid_sha256=FILES["NebulaBayes"][NB_GRID],
                axes=list(NB_AXES), lines=list(LINES), shape=list(GRID["interpd_grid_shape"]),
                interp_order=GRID["interp_order"], grid_error=GRID["grid_error"], **OPTIONS,
                inputs="corrected ratios with Hbeta error in quadrature, no covariance",
                estimates="trapezoidal marginal means, sampled modes, equal-tailed 68% bounds",
                chi2="reduced at marginal modes, excludes grid error")


@dataclass(frozen=True)
class NebulaBayesFit:
    bin_ids: np.ndarray
    results: dict[str, np.ndarray]
    failures: tuple[tuple[int, str], ...]
    batch: BinInputs | None

    def images(self):
        """Preserve signed limits and distinguish attempted failures from outside pixels."""
        if self.batch is None:
            raise ValueError("An integrated NebulaBayes fit has no spatial grid")
        maps = self.batch.broadcast(self.results)
        return {target: maps[name] for name, target in IMAGES.items()}


def _normalise(flux, error):
    # Match the original denominator term even for the normalisation line itself.
    ratios = flux / flux[0]
    ratio_errors = ratios * np.sqrt((error / flux)**2 + (error[0] / flux[0])**2)
    return ratios, ratio_errors


def _mean(posterior, parameter):
    axis = np.asarray(posterior.Grid_spec.paramName2paramValueArr[parameter], dtype=np.float64)
    pdf = np.asarray(posterior.marginalised_1D[parameter], dtype=np.float64)
    if (axis.ndim != 1 or axis.size < 2 or axis.shape != pdf.shape or not np.isfinite(axis).all()
            or not (np.diff(axis) > 0.).all() or not np.all(np.isfinite(pdf) & (pdf >= 0.))):
        raise ValueError(f"Invalid {parameter} marginal")
    area = np.trapezoid(pdf, axis)
    if not np.isfinite(area) or area <= 0.:
        raise ValueError(f"No probability mass for {parameter}")
    return float(np.trapezoid(axis * pdf, axis) / area)


def _marked(value):
    if isinstance(value, str):
        return value.strip().upper() in {"Y", "YES", "TRUE", "T", "1"}
    return bool(value)


def _extract(result):
    posterior = result.Posterior
    record = dict(flag=0, n_localmax=0, valid=1, chi2_red=float(posterior.best_model["chi2"]))
    for stem, (parameter, bit) in PARAMETERS.items():
        row = posterior.DF_estimates.loc[parameter]
        mean = record[stem] = _mean(posterior, parameter)
        mode = record[stem + "_mode"] = float(row["Estimate"])
        low = record[stem + "_ci68_low"] = float(row["CI68_low"])
        high = record[stem + "_ci68_high"] = float(row["CI68_high"])
        peaks = int(row["n_local_maxima"])
        if not 0 <= peaks <= np.iinfo(np.int16).max:
            raise ValueError(f"Invalid {parameter} peak count")
        record["n_localmax"] = max(record["n_localmax"], peaks)
        edge = _marked(row["Est_at_lower?"]) or _marked(row["Est_at_upper?"])
        closed = np.isfinite(low) and np.isfinite(high)
        if edge:
            record["flag"] |= bit
        if not closed:
            record["flag"] |= OPEN_INTERVAL
        record[stem + "_reliable"] = int(np.isfinite(mean) and closed and not edge)
        record["valid"] &= int(np.isfinite(mean) and np.isfinite(mode))
    return record


def _run(spectra, *, batch, progress):
    ids, counts = spectra.bin_ids, spectra.pixel_counts
    n = ids.size
    if (ids.ndim != 1 or ids.dtype.kind not in "iu" or np.any(ids < 0) or np.unique(ids).size != n
            or spectra.line_names != LINE_NAMES or counts.shape != (n,) or not np.all(counts > 0)):
        raise ValueError("Expected distinct nonnegative IDs and nonempty NebulaBayes spectra")
    fluxes = np.asarray(spectra.fluxes, dtype=np.float64)
    errors = np.asarray(spectra.errors, dtype=np.float64)
    for values in (fluxes, errors):
        if values.shape != (n, len(LINES)) or not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("Expected six finite positive corrected fluxes and errors per spectrum")

    results = {k: np.zeros(n, dtype=np.int16) if k in INTEGERS else np.full(n, np.nan) for k in IMAGES}
    failures = []
    if n:
        with model_runtime("NebulaBayes") as runtime:
            model = make_hii_model(runtime, LINES, **GRID)
            for i, identifier in enumerate(ids):
                try:
                    ratios, sigma = _normalise(fluxes[i], errors[i])
                    record = _extract(model(ratios, sigma, list(LINES), **OPTIONS, verbosity="ERROR"))
                except Exception as exc:
                    results["flag"][i] = EXCEPTION
                    results["n_localmax"][i] = NOT_EVALUATED
                    failures.append((int(identifier), f"{type(exc).__name__}: {exc}"))
                else:
                    for key, array in results.items():
                        array[i] = record[key]
                if progress is not None:
                    progress(i + 1, n, int(identifier))
        if batch is not None and not results["valid"].any():
            detail = f" First failure: {failures[0]}" if failures else ""
            raise RuntimeError("NebulaBayes failed for every eligible spatial bin." + detail)
    return NebulaBayesFit(ids, results, tuple(failures), batch)


def fit_spatial(inputs: ModelInputs, *, progress=None) -> NebulaBayesFit:
    """Fit each eligible corrected BINID once across all regions."""
    batch = inputs.for_method("nebulabayes")
    return _run(batch.spectra, batch=batch, progress=progress)


def fit_integrated(spectra: BinSpectra) -> NebulaBayesFit:
    """Fit the corrected six-line sums, one row per nonempty aperture."""
    return _run(spectra, batch=None, progress=None)
