"""MAUVE pyqz fits on corrected six-line spectra in the pinned MAPPINGS V grid."""

from dataclasses import dataclass
import warnings

import numpy as np

from .compatibility import FILES, PYQZ_GRID, VERSIONS, model_runtime
from .inputs import BinInputs, BinSpectra, LINE_NAMES, ModelInputs, NOT_EVALUATED


DIAGNOSTIC = "[NII]/[SII]+;[OIII]/[SII]+"
COLUMNS = ("[NII]", "std[NII]", "[SII]+", "std[SII]+", "[OIII]", "std[OIII]")
QUANTITIES = ("LogQ", "gas[O]+12")
SEED = 20260823
DRAWS = 800
FLAG_LEVEL = 2.
LOG_C = 10.47712125472  # Original conversion uses c = 3.0e10 cm/s.
GRID = dict(Pk=5., kappa=np.inf, struct="pp", sampling=2)
IMAGES = dict(flag="PYQZ_FLAG", valid="PYQZ_VALID", rs_offgrid="PYQZ_RS_OFFGRID",
              o_h="O_H_PYQZ", o_h_err="O_H_PYQZ_ERR", log_q="LOG_Q_PYQZ",
              log_q_err="LOG_Q_PYQZ_ERR", log_u="LOG_U_PYQZ", log_u_err="LOG_U_PYQZ_ERR")


def recipe():
    """JSON-safe model identity and numerical conventions for the build record."""
    return dict(package=VERSIONS["pyqz"], grid=PYQZ_GRID, grid_sha256=FILES["pyqz"][PYQZ_GRID],
                diagnostic=DIAGNOSTIC, quantities=list(QUANTITIES), seed=SEED, draws=DRAWS,
                processes=1, error_pdf="normal", kde="multiv", kde_samples=101, singles=True,
                flag_level=FLAG_LEVEL, log10_c_cm_s=LOG_C, spatial_order="historical bins first",
                integrated="reset seed per aperture, adaptive KDE only for non-8 invalid fits")


@dataclass(frozen=True)
class PyqzFit:
    """The failure and recovery lists use BINID or the integrated aperture ID."""

    bin_ids: np.ndarray
    results: dict[str, np.ndarray]
    failures: tuple[tuple[int, str], ...]
    recoveries: tuple[tuple[int, str], ...]
    batch: BinInputs | None

    def images(self):
        """Broadcast each field once on the ordered input's eligible pixels."""
        if self.batch is None:
            raise ValueError("An integrated pyqz fit has no spatial grid")
        maps = self.batch.broadcast(self.results)
        return {target: maps[name] for name, target in IMAGES.items()}


def _extract(values, columns):
    values = np.asarray(values, dtype=np.float64)
    if values.shape != (1, len(columns)):
        raise ValueError(f"Expected one pyqz result row, got {values.shape}")
    row = dict(zip(columns, values[0], strict=True))
    q, dq = row["<LogQ{KDE}>"], row["err(LogQ{KDE})"]
    z, dz = row["<gas[O]+12{KDE}>"], row["err(gas[O]+12{KDE})"]
    flag = row["flag"]
    if not np.isfinite(flag):
        flag = NOT_EVALUATED
    if int(flag) != flag or not np.iinfo(np.int32).min <= flag <= np.iinfo(np.int32).max:
        raise ValueError(f"Invalid signed pyqz flag {flag}")
    return dict(o_h=z, o_h_err=dz, log_q=q, log_q_err=dq, log_u=q-LOG_C, log_u_err=dq,
                flag=int(flag), rs_offgrid=row["rs_offgrid"], valid=int(np.isfinite([q, dq, z, dz]).all()))


def _native(runtime, data):
    with warnings.catch_warnings():
        # The package computes intermediate statistics on empty off-grid draws.
        warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
        warnings.filterwarnings("ignore", "Degrees of freedom <= 0 for slice", RuntimeWarning)
        values, columns = runtime.get_global_qz(
            data, list(COLUMNS), [DIAGNOSTIC], qzs=list(QUANTITIES), **GRID, error_pdf="normal",
            srs=DRAWS, flag_level=FLAG_LEVEL, KDE_method="multiv", KDE_qz_sampling=101j,
            KDE_do_singles=True, verbose=False, nproc=1,
        )
    return _extract(values, columns)


def _spectrum(runtime, data, *, integrated):
    """Return a record, an optional failure and an optional recovery reason."""
    if integrated:
        np.random.seed(SEED)
        before = np.random.get_state()
    failure = None
    try:
        record = _native(runtime, data)
    except Exception as exc:
        record = dict.fromkeys(IMAGES, np.nan)
        record.update(valid=0, flag=NOT_EVALUATED)
        failure = f"{type(exc).__name__}: {exc}"
    if not integrated or record["valid"] or record["flag"] == 8:
        return record, failure, None

    # Only an integrated spectrum can retry, using the very same random draws.
    from ._pyqz_recovery import recover

    after = np.random.get_state()
    reason = failure or f"non-finite native flag={record['flag']}"
    try:
        np.random.set_state(before)
        recovered = recover(runtime, data)
    except Exception as exc:
        return record, f"{reason}, adaptive recovery failed: {type(exc).__name__}: {exc}", None
    finally:
        np.random.set_state(after)
    return recovered, None, reason


def _run(spectra, *, batch, progress):
    ids, fluxes, errors = spectra.bin_ids, spectra.fluxes, spectra.errors
    n = ids.size
    if (ids.ndim != 1 or ids.dtype.kind not in "iu" or np.any(ids < 0) or len(np.unique(ids)) != n
            or spectra.line_names != LINE_NAMES or spectra.pixel_counts.shape != (n,)
            or np.any(spectra.pixel_counts <= 0)):
        raise ValueError("Expected distinct nonnegative IDs and nonempty pyqz spectra")
    for values in (fluxes, errors):
        if values.shape != (n, len(LINE_NAMES)) or not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("Expected six finite positive corrected fluxes and errors per pyqz spectrum")
    # pyqz concatenates decimal diagnostics, so an int16 flag can overflow.
    dtypes = {"flag": np.int32, "valid": np.int16}
    results = {k: np.empty(n, dtype=dtypes.get(k, np.float64)) for k in IMAGES}
    failures, recoveries = [], []
    if not n:
        return PyqzFit(ids, results, (), (), batch)

    state = np.random.get_state()
    try:
        with model_runtime("pyqz") as runtime:
            if batch is not None:
                np.random.seed(SEED)
            for i, identifier in enumerate(ids):
                f, e = fluxes[i], errors[i]
                data = np.array([[f[3], e[3], f[4]+f[5], np.hypot(e[4], e[5]), f[1], e[1]]], dtype=float)
                record, problem, recovery = _spectrum(runtime, data, integrated=batch is None)
                if problem:
                    failures.append((int(identifier), problem))
                if recovery:
                    recoveries.append((int(identifier), recovery))
                for key, array in results.items():
                    array[i] = record[key]
                if progress is not None:
                    progress(i+1, n, int(identifier))
    finally:
        np.random.set_state(state)
    if batch is not None and not np.any(results["valid"] == 1):
        detail = f" First failure: {failures[0]}" if failures else ""
        raise RuntimeError("pyqz failed for every eligible spatial bin." + detail)
    return PyqzFit(ids, results, tuple(failures), tuple(recoveries), batch)


def fit_spatial(inputs: ModelInputs, *, progress=None) -> PyqzFit:
    """Fit all corrected bins in one seeded pass, preserving the historical prefix."""
    batch = inputs.for_method("pyqz")
    return _run(batch.spectra, batch=batch, progress=progress)


def fit_integrated(spectra: BinSpectra) -> PyqzFit:
    """Fit corrected sums, independently seeding each nonempty aperture."""
    return _run(spectra, batch=None, progress=None)
