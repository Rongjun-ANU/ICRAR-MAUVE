"""Observed-cube Bessell-R photometry and native MAUVE bin uncertainties."""

import gzip
from pathlib import Path
import warnings

from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from speclite import filters

from ..geometry import check_grid
from ..nebular.lines import validate_bins


_F0 = 3631e-23
_FLUX_UNIT = 1e-20 * u.erg / (u.s * u.cm**2 * u.AA)
_MIN_SUPPORT = .90


def _check_unit(name, header, metadata):
    unit = str(header.get("BUNIT", "")).strip()
    metadata["bunit" if name == "DATA" else "stat_bunit"] = unit
    if not unit:
        metadata["assumed_units"].append(name)
        return
    expected = _FLUX_UNIT if name == "DATA" else _FLUX_UNIT**2
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", ".*contains multiple slashes", u.UnitsWarning)
            scale = u.Unit(unit).to(expected)
    except ValueError as exc:
        raise ValueError(f"Incompatible {name} BUNIT {unit!r}") from exc
    if not np.isclose(scale, 1., rtol=1e-12, atol=0.):
        raise ValueError(f"Incompatible {name} BUNIT scale {unit!r}")


def _wavelength(header):
    wcs = WCS(header)
    if wcs.wcs.spec != 2:
        raise ValueError("Expected wavelength on the third FITS axis")
    spectral = wcs.sub(["spectral"])
    if spectral.pixel_n_dim != 1 or not spectral.wcs.cunit[0].is_equivalent(u.AA):
        raise ValueError("Expected wavelength on the third FITS axis")
    native = spectral.all_pix2world(np.arange(header["NAXIS3"])[:, None], 0)[:, 0]
    wave = (native * spectral.wcs.cunit[0]).to(u.AA)
    if not np.all(np.isfinite(wave)) or not np.all(np.diff(wave.value) > 0):
        raise ValueError("Expected an increasing wavelength grid")
    return wave


def _coefficients(wave, row_block_size):
    """Evaluate the actual speclite operator on unit spectra, including interpolation."""
    response = filters.load_filter("bessell-R")
    chunk = max(64, min(512, row_block_size * 64))
    coeff = np.empty(len(wave))
    for start in range(0, len(wave), chunk):
        stop = min(start + chunk, len(wave))
        basis = np.zeros((stop - start, len(wave)))
        basis[np.arange(stop - start), np.arange(start, stop)] = 1.
        coeff[start:stop] = response.get_ab_maggies(basis * _FLUX_UNIT, wavelength=wave)
    if not np.all(np.isfinite(coeff)) or not np.any(coeff):
        raise ValueError("No finite Bessell-R filter support on this wavelength grid")
    return coeff


def _support_cube(stream, header, lo, hi):
    """Map ordinary FITS or decompress only the supported span into one buffer."""
    if (header.get("XTENSION") != "IMAGE" or header.get("BSCALE", 1) != 1
            or header.get("BZERO", 0) != 0 or "BLANK" in header):
        raise ValueError("Expected an unscaled DATA or STAT image")
    dtype = np.dtype(fits.BITPIX2DTYPE[header["BITPIX"]]).newbyteorder(">")
    shape = (hi - lo, header["NAXIS2"], header["NAXIS1"])
    offset = stream.tell() + lo * shape[1] * shape[2] * dtype.itemsize
    if not isinstance(stream, gzip.GzipFile):
        return np.memmap(stream, mode="r", dtype=dtype, offset=offset, shape=shape)
    stream.seek(offset)
    values = np.empty(shape, dtype=dtype)
    buf = memoryview(values).cast("B")
    step = 8 * 1024**2
    for start in range(0, len(buf), step):
        block = buf[start:start + step]
        if stream.readinto(block) != len(block):
            raise ValueError("Truncated compressed cube")
    return values


def _project(stream, header, coefficients, row_block_size, *, variance):
    """Reduce one extension at a time, retaining double precision support fractions."""
    idx = np.flatnonzero(coefficients)
    lo, hi = int(idx[0]), int(idx[-1]) + 1
    planes = slice(None) if hi - lo == idx.size else idx - lo
    cube = _support_cube(stream, header, lo, hi)
    _, ny, nx = cube.shape
    coeff = coefficients[idx]
    weight = np.abs(coeff)
    total = float(np.sum(weight))
    operator = coeff**2 if variance else coeff
    projected = np.empty((ny, nx))
    fraction = np.empty((ny, nx))
    strict = 0
    for start in range(0, ny, row_block_size):
        rows = slice(start, min(ny, start + row_block_size))
        block = cube[planes, rows, :]
        valid = np.isfinite(block)
        if variance:
            valid &= block >= 0
        strict += int(np.count_nonzero(np.all(valid, axis=0)))
        retained = np.einsum("z,zpn->pn", weight, valid.astype(np.float32), optimize=True)
        fraction[rows] = retained / total
        samples = np.where(valid, block, np.array(0., dtype=block.dtype)).reshape(idx.size, -1)
        projected[rows] = np.einsum("z,zp->p", operator, samples, optimize=True).reshape(-1, nx)
    return projected, fraction, strict


def _photometry(path, grid, shape, row_block_size, metadata):
    # Read the FITS headers in order. On gzip, seeking backwards for each row
    # block would decompress gigabytes repeatedly. DATA is released before STAT.
    compressed = path.suffix.lower() == ".gz"
    opener = gzip.open if compressed else open
    size = None if compressed else path.stat().st_size
    seen = set()
    variance = None
    with opener(path, "rb") as stream:
        while stream.peek(1):
            header = fits.Header.fromfile(stream)
            end = stream.tell() + header.data_size_padded
            if size is not None and end > size:
                raise ValueError("Truncated FITS extension")
            name = header.get("EXTNAME", "").upper()
            if name in {"DATA", "STAT"}:
                if name in seen:
                    raise ValueError(f"Duplicate {name} extension")
                seen.add(name)
                dims = tuple(header[f"NAXIS{i}"] for i in range(header["NAXIS"], 0, -1))
                if name == "DATA":
                    if len(dims) != 3 or dims[1:] != shape:
                        raise ValueError("DATA and spatial bin shape disagree")
                    check_grid(header, grid)
                    _check_unit(name, header, metadata)
                    wave = _wavelength(header)
                    coeff = _coefficients(wave, row_block_size)
                    flux, retained, strict = _project(stream, header, coeff, row_block_size, variance=False)
                    metadata.update(nwave_total=len(wave), nwave_support=int(np.count_nonzero(coeff)),
                                    strict_allfinite_pixels=strict, spectral_ctype=header["CTYPE3"],
                                    spectral_cunit=header.get("CUNIT3", ""))
                elif "DATA" not in seen:
                    raise ValueError("Expected DATA before STAT in the observed MUSE cube")
                elif dims != (len(wave), *shape):
                    metadata["stat_status"] = "shape_mismatch"
                else:
                    _check_unit(name, header, metadata)
                    if "CTYPE1" in header or "CTYPE2" in header:
                        check_grid(header, grid)
                    if "CTYPE3" in header and not np.allclose(
                            _wavelength(header).value, wave.value, atol=1e-10, rtol=0.):
                        raise ValueError("STAT and DATA wavelength grids differ")
                    metadata["stat_grid_assumed"] = any(f"CTYPE{i}" not in header for i in (1, 2, 3))
                    variance, stat_fraction, _ = _project(stream, header, coeff, row_block_size,
                                                          variance=True)
                    metadata.update(has_stat=True, stat_status="variance")
            if stream.seek(end) != end:
                raise ValueError("Truncated FITS extension")
    if "DATA" not in seen:
        raise ValueError("Missing DATA extension")

    good = retained >= _MIN_SUPPORT
    metadata["accepted_support_pixels"] = int(np.count_nonzero(good))
    flux_err = np.full(shape, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        maggies = np.where(good, flux / retained, np.nan)
        if variance is not None:
            # STAT eligibility is independent. The divisor is the DATA support.
            ok = good & (stat_fraction >= _MIN_SUPPORT)
            maggies_var = np.where(ok, variance / retained**2, np.nan)
            flux_err = _F0 * np.sqrt(np.where(maggies_var >= 0, maggies_var, np.nan))
        mag = np.where(maggies > 0, -2.5 * np.log10(maggies), np.nan).astype(np.float32)
    return _F0 * maggies, flux_err, np.isfinite(mag)


def _bin_photometry(bins, flux, flux_err, phot_valid, metadata):
    member = phot_valid & np.isfinite(bins) & (bins >= 0)
    ids, inverse = np.unique(bins[member], return_inverse=True)
    values = flux[member]
    errors = flux_err[member]
    count = np.bincount(inverse)
    total = np.bincount(inverse, weights=values)
    mean = total / count

    # The frozen estimator uses the sample scatter of the mean and assigns
    # zero scatter to a singleton bin. Keep its order of floating-point operations.
    sum_sq = np.bincount(inverse, weights=values**2)
    sample_var = np.zeros(len(ids))
    multi = count > 1
    sample_var[multi] = (sum_sq[multi] - total[multi]**2 / count[multi]) / (count[multi] - 1)
    scatter = np.sqrt(np.where(sample_var >= 0, sample_var, 0.)) / np.sqrt(count)

    valid_err = np.isfinite(values) & np.isfinite(errors)
    nerr = np.bincount(inverse[valid_err], minlength=len(ids))
    variance = np.bincount(inverse[valid_err], weights=errors[valid_err]**2, minlength=len(ids))
    stat = np.divide(np.sqrt(variance), nerr, out=np.full(len(ids), np.nan), where=nerr > 0)
    use_stat = np.isfinite(stat) & (stat >= 0)
    mean_err = np.where(use_stat, stat, scatter)
    with np.errstate(divide="ignore", invalid="ignore"):
        mag = -2.5 * np.log10(mean / _F0)
        mag_err = np.where((mean > 0) & np.isfinite(mean_err),
                           (2.5 / np.log(10.)) * (mean_err / mean), np.nan)

    def image(values, *, flag=False):
        result = np.zeros(bins.shape, bool) if flag else np.full(bins.shape, np.nan, dtype=np.float32)
        result[member] = values[inverse]
        return result

    metadata.update(total_flux_uncorrected=float(np.nansum(np.where(phot_valid, flux, np.nan))),
                    phot_valid_pixels=int(phot_valid.sum()), bin_valid_pixels=int(member.sum()),
                    stat_pixels=int(valid_err.sum()), stat_bins=int(use_stat.sum()),
                    scatter_bins=int((~use_stat).sum()), singleton_bins=int((count == 1).sum()))
    return {"MAGNITUDE_R_UNCORRECTED": image(mag), "MAGNITUDE_R_UNCORRECTED_ERR": image(mag_err),
            "PHOT_VALID": phot_valid, "PHOT_BIN_VALID": member, "PHOT_USE_STAT": image(use_stat, flag=True)}


def compute_photometry(cube_path, bins, grid, *, row_block_size=16):
    """Measure observed Bessell-R AB magnitudes on the original spatial bins.

    Pass the path selected by io.inputs.observed_cube. PHOT_VALID also covers
    unbinned spaxels. PHOT_USE_STAT marks all contributing spaxels of a bin whose
    error used the finite STAT subset. The legacy 0.64 µm is the attenuation
    wavelength used in Mass.py, independent of speclite's response centroid.
    """
    bins = np.asarray(bins)
    validate_bins(bins)
    if not isinstance(row_block_size, (int, np.integer)) or row_block_size < 1:
        raise ValueError("row_block_size must be a positive integer")
    metadata = dict(filter="bessell-R", effective_um=.64, has_stat=False, stat_status="missing",
                    stat_bunit="", assumed_units=[], total_flux_unit="erg s-1 cm-2 Hz-1",
                    data_unit="1e-20 erg s-1 cm-2 Angstrom-1", stat_unit="1e-40 erg2 s-2 cm-4 Angstrom-2",
                    min_filter_support_fraction=_MIN_SUPPORT, row_block_size=int(row_block_size),
                    variance_model="independent spectral samples and spaxels",
                    scatter_fallback="sample standard error, zero for a singleton")
    measurements = _photometry(Path(cube_path), grid, bins.shape, int(row_block_size), metadata)
    return _bin_photometry(bins, *measurements, metadata), metadata
