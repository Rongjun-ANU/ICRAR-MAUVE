"""Shared model maps and independent fits to summed HII and SF spectra."""

import warnings

import numpy as np

from . import jy22, nebulabayes, pyqz
from .inputs import BinSpectra, LINE_NAMES
from ..nebular.extinction import correct_lines


REGIONS = ("HII", "SF")


def _number(value):
    """Preserve the direction of open limits in strict JSON."""
    if np.isinf(value):
        return "+inf" if value > 0 else "-inf"
    return np.asarray(value).item() if np.isfinite(value) else None


def _apertures(raw, layers, settings):
    """Sum observed maps on common support, then correct each summed spectrum once."""
    records, batches = {}, {"raw": [], "corrected": []}
    s = raw.spectra
    for index, region in enumerate(REGIONS):
        rows = raw.rows[layers[region] & (raw.rows >= 0)]
        record = dict(pixels=len(rows), bins=len(np.unique(rows)), models={})
        records[region] = record
        if not len(rows):
            record["status"] = "empty"
            continue

        # Match the historical pixel weighting, including repeated BINIDs.
        with np.errstate(over="ignore", invalid="ignore"):
            sums = {name: (s.fluxes[rows, j].sum(), np.sqrt(np.sum(s.errors[rows, j]**2)))
                    for j, name in enumerate(LINE_NAMES)}
            ebv, error, corrected = correct_lines(sums, np.asarray(np.nan), settings)
        record.update(ebv=_number(ebv), ebv_error=_number(error), status="ready")
        for kind, values in (("raw", sums), ("corrected", corrected)):
            pair = np.array([values[line] for line in LINE_NAMES]).T
            if not np.all(np.isfinite(pair) & (pair > 0.)):
                record["status"] = "invalid " + kind
                break
            record[kind] = pair.tolist()
            batches[kind].append((index, pair, len(rows)))

    def spectra(batch):
        ids = np.array([i for i, _, _ in batch], dtype=np.int64)
        values = np.array([v for _, v, _ in batch]).reshape(len(ids), 2, len(LINE_NAMES))
        counts = np.array([n for _, _, n in batch], dtype=np.int64)
        return BinSpectra(ids, values[:, 0], values[:, 1], counts)

    return records, {kind: spectra(batch) for kind, batch in batches.items()}


def _integrated(records, method, driver, spectra, options):
    # A narrow integrated pyqz PDF can give a zero peak before adaptive recovery.
    with warnings.catch_warnings(record=True) as diagnostics:
        warnings.simplefilter("always", RuntimeWarning)
        fit = driver.fit_integrated(spectra, **options)
    failures = dict(fit.failures)
    recoveries = dict(getattr(fit, "recoveries", ()))
    for i, index in enumerate(fit.bin_ids):
        result = dict(results={key: _number(values[i]) for key, values in fit.results.items()},
                      failure=failures.get(index), recovery_reason=recoveries.get(index))
        if method == "jy22":
            result.update(ratios=[_number(v) for v in fit.ratios[i]],
                          covariance=[[_number(v) for v in row] for row in fit.covariances[i]])
        records[REGIONS[index]]["models"][method] = result
    return [f"{w.category.__name__}: {w.message}" for w in diagnostics]


def pyqz_exceptions(batch, failures):
    """Separate an exception from an absent package code on an eligible bin."""
    failed = np.isin(batch.spectra.bin_ids, [bin_id for bin_id, _ in failures])
    exception = np.zeros(batch.rows.shape, bool)
    eligible = batch.rows >= 0
    exception[eligible] = failed[batch.rows[eligible]]
    return exception


def calculate(inputs, layers, settings, grid_path, *, progress=None):
    """Keep all eligible spatial fits. Only the two summed spectra use region cuts."""
    grid = jy22.load_grid(grid_path)
    records, spectra = _apertures(inputs.raw, layers, settings)
    images, models = {}, {}
    for method, driver, kind, options in (
        ("pyqz", pyqz, "corrected", {}),
        ("nebulabayes", nebulabayes, "corrected", {}),
        ("jy22", jy22, "raw", {"grid": grid}),
    ):
        def report(done, total, bin_id):
            if progress and (done == 1 or done % 500 == 0 or done == total):
                progress(method, done, total, bin_id)

        fit = driver.fit_spatial(inputs, progress=report, **options)
        if images.keys() & driver.IMAGES.values():
            raise ValueError(f"Duplicate model field for {method}")
        images.update(fit.images())
        if method == "pyqz":
            images["PYQZ_EXCEPTION"] = pyqz_exceptions(fit.batch, fit.failures)
        diagnostics = _integrated(records, method, driver, spectra[kind], options)
        models[method] = dict(recipe=driver.recipe(), inputs=kind, bins=len(fit.bin_ids),
                              valid=int(np.sum(fit.results["valid"] == 1)),
                              failures=list(fit.failures), integrated_warnings=diagnostics)
    return images, models, records
