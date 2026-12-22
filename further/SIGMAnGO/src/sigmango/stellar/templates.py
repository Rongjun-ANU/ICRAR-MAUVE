"""Reconstruct R light from the LIGHT-normalised nGIST E-MILES fit."""

from hashlib import sha256
from pathlib import Path
import re

from astropy.io import fits
import numpy as np
from scipy.interpolate import interp1d

from ..io.inputs import check_fit_header, require_file
from ..io.provenance import digest
from ..surveys.mauve import NGIST_VERSION


SSP = re.compile(r"[ME]ch1\.30Z([mp])([0-9.]+)T([0-9.]+)_iT[mp][0-9.]+(.*)\.fits$")
NGIST_REVISION = "038e9fa4839758e9dae53baeaf93a82bd75d8026"


def library_files(directory):
    paths = sorted(Path(directory).glob("[!.]*.fits"))
    if not paths:
        raise ValueError("Empty SSP library")
    return [require_file(p) for p in paths]


def manifest(directory):
    """Use the original filename, tab, digest and newline convention for the library."""
    hashes = {p.name: digest(p) for p in library_files(directory)}
    payload = "".join(f"{name}\t{value}\n" for name, value in hashes.items())
    return dict(name=directory.name, sha256=sha256(payload.encode()).hexdigest(), files=hashes)


def _identity(name):
    match = SSP.fullmatch(name)
    if match is None:
        raise ValueError(f"Unsupported Chabrier SSP identity {name}")
    sign, metal, age, token = match.groups()
    # The iT token is not the nGIST abundance coordinate.
    if "baseFe" in token:
        alpha = 0.
    else:
        label = re.search(r"E([mp])([0-9]+\.[0-9]+)", token)
        if label is None:
            raise ValueError(f"Missing abundance identity for {name}")
        alpha = float(label[2]) * (-1 if label[1] == "m" else 1)
    return round(float(age), 2), round(float(metal) * (-1 if sign == "m" else 1), 2), round(alpha, 2)


def load_library(directory, keys):
    """Order the spectra by the saved GRID rows, never the directory order."""
    if not keys or len(keys) != len(set(keys)):
        raise ValueError("Empty or duplicate SSP identities in GRID")
    library = {}
    for path in library_files(directory):
        key = _identity(path.name)
        if key in library:
            raise ValueError(f"Duplicate SSP identity {key}")
        library[key] = path
    if set(keys) != set(library):
        raise ValueError(f"GRID and library differ at {len(set(keys) ^ set(library))} SSP identities")
    return {key: library[key] for key in keys}


def read_fit(path, sfh, run_id, velscale):
    if not re.fullmatch(re.escape(run_id) + r"(?i:_sfh[-_]weights\.fits(?:\.gz)?)", path.name):
        raise ValueError("Selected SFH weights do not match CONFIG RUN_ID")
    if not np.isfinite(velscale) or velscale <= 0:
        raise ValueError("Invalid PREPARE_SPECTRA.VELSCALE")
    if sfh["NORM_TEMP"] != "LIGHT" or sfh["TEMPLATE_SET"] != "miles":
        raise ValueError("light_norm_to_r requires the LIGHT and miles settings")
    with fits.open(path, memmap=False) as hdus:
        weights, = [h for h in hdus if h.name == "WEIGHTS"]
        grid, = [h for h in hdus if h.name == "GRID"]
        for hdu in (hdus[0], weights, grid):
            header = hdu.header
            for key in ("METHOD", "LMIN", "LMAX", "MDEG", "NORM_TEMP", "TEMPLATE_SET",
                        "LIBRARY", "LSF_TEMP", "SPEC_EMICLEAN"):
                saved, expected = header.get(key), sfh[key]
                if key == "LIBRARY":
                    saved, expected = str(saved).rstrip("/"), str(expected).rstrip("/")
                if saved != expected or header.count(key) != 1:
                    raise ValueError(f"{hdu.name} {key} disagrees with CONFIG")
            if header.get("VELSCALE", velscale) != velscale or header.get("RUN_ID", run_id) != run_id:
                raise ValueError(f"Inconsistent VELSCALE or RUN_ID in {hdu.name}")
        w = np.asarray(weights.data["WEIGHTS"], dtype=np.float64)
        if w.ndim == 1 and len(grid.data) == 1:
            w = w[:, None]
        if w.ndim != 2 or w.shape[1] != len(grid.data) or not len(w):
            raise ValueError("SFH WEIGHTS and GRID dimensions disagree")
        coords = [grid.data[k] for k in ("LOGAGE", "METAL", "ALPHA")]
        if not np.isfinite(coords).all():
            raise ValueError("Nonfinite GRID identity")
        keys = [(round(10 ** float(a), 2), round(float(m), 2), round(float(alpha), 2))
                for a, m, alpha in zip(*coords, strict=True)]
        if len(keys) != len(set(keys)):
            raise ValueError("Duplicate GRID identity")
        return w, keys


def match_photometry(path, keys):
    """BaSTI Chabrier R luminosity proxy and mass-to-light ratio at each age and [M/H]."""
    rows = np.loadtxt(path, dtype=str, skiprows=2, usecols=(0, 1, 2, 3, 7, 22), ndmin=2)
    table = {}
    for imf, slope, metal, age, mag, ml in rows:
        if imf != "Ch" or float(slope) != 1.30:
            continue
        key = round(float(age), 2), round(float(metal), 2)
        if key in table:
            raise ValueError(f"Duplicate BaSTI R-band entry {key}")
        table[key] = float(ml), float(10. ** (-.4 * float(mag)))
    try:
        matched = np.asarray([table[age, metal] for age, metal, _ in keys])
    except KeyError as exc:
        raise ValueError(f"Missing BaSTI R-band entry {exc}") from exc
    if not np.isfinite(matched).all() or np.any(matched <= 0):
        raise ValueError("Invalid BaSTI R-band luminosity or M/L")
    return matched[:, 0].copy(), matched[:, 1].copy()


def resolution(data_path, template_path, redshift):
    """Preserve the nGIST getLSF floor test, including its second redshift division."""
    if not np.isfinite(redshift) or redshift <= -1:
        raise ValueError("Invalid data redshift")
    curves = []
    for path in (data_path, template_path):
        curve = np.loadtxt(path, ndmin=2)
        if (curve.shape[1] != 2 or len(curve) < 2 or not np.isfinite(curve).all()
                or np.any(np.diff(curve[:, 0]) <= 0) or np.any(curve[:, 1] <= 0)):
            raise ValueError(f"Invalid wavelength and FWHM table {path.name}")
        curves.append(curve)
    data = curves[0]
    data /= 1 + redshift
    data[data[:, 1] / (1 + redshift) < 2.51, 1] = 2.54 * (1 + redshift)
    return tuple(interp1d(x[:, 0], x[:, 1], kind="linear", fill_value="extrapolate") for x in curves)


def log_rebin(bounds, spectrum, velscale):
    """Integrate piecewise constant flux density over fixed-velocity pixel edges."""
    bounds = np.asarray(bounds, dtype=float)
    if (not np.isfinite(velscale) or velscale <= 0 or spectrum.size < 2
            or bounds.shape != (2,) or not np.isfinite(bounds).all() or bounds[1] <= bounds[0]):
        raise ValueError("Invalid linear grid or VELSCALE")
    step = (bounds[1] - bounds[0]) / (spectrum.size - 1)
    limits = bounds + np.array([-.5, .5]) * step
    if limits[0] <= 0:
        raise ValueError("Rebin requires a positive wavelength domain")
    edges = np.linspace(*limits, spectrum.size + 1)
    start, stop = np.log(limits)
    dlog = float(velscale) / 299792.458
    count = int((stop - start) / dlog)
    if count < 1:
        raise ValueError("No velocity pixels within the SSP limits")
    output = np.exp(start + dlog * np.arange(count + 1))
    index = ((output - limits[0]) / step).clip(0, spectrum.size - 1).astype(int)
    sums = np.add.reduceat(spectrum * step, index)[:-1]
    sums *= np.diff(index) > 0
    sums += np.diff((output - edges[index]) * spectrum[index])
    return sums / np.diff(output)


def _linear_grid(header):
    return float(header["CRVAL1"]), float(header["CDELT1"]), int(header["NAXIS1"])


def prepare(library, lmin, lmax, template_velscale, curves):
    """Measure the SSP means at the LIGHT division after smoothing and rebinning."""
    from ppxf.ppxf_util import gaussian_filter1d

    start, step, size = _linear_grid(fits.getheader(next(iter(library.values())), 0))
    end = start + step * (size - 1)
    if (not np.isfinite([start, step, end, lmin, lmax]).all() or step <= 0 or size < 2
            or not 0 < start <= lmin < lmax <= end):
        raise ValueError("Invalid SSP wavelength grid or fit limits")
    left = 150. if lmin - start > 150. else lmin - start - 5.
    right = 150. if end - lmax > 150. else end - lmax - 5.
    wave = np.arange(start, end + step, step)
    take = np.flatnonzero((wave > lmin - left) & (wave < lmax + right))
    if take.size < 2 or take[-1] >= size:
        raise ValueError("Insufficient SSP coverage for the padded crop")
    retained = wave[take]
    bounds = [float(retained[0]), float(retained[-1])]
    data, ssp = (curve(retained) for curve in curves)
    if not np.isfinite([data, ssp]).all() or np.any(ssp <= 0) or np.any(data < ssp):
        raise ValueError("Incompatible data and template resolution")
    sigma = np.sqrt(data**2 - ssp**2) / 2.355 / step
    means = np.empty(len(library), dtype=float)
    for i, path in enumerate(library.values()):
        with fits.open(path, memmap=True) as hdus:
            if _linear_grid(hdus[0].header) != (start, step, size):
                raise ValueError(f"Inconsistent SSP wavelength grid in {path.name}")
            flux = np.squeeze(np.asarray(hdus[0].data, dtype=float))
            if flux.shape != (size,) or not np.isfinite(flux[take]).all():
                raise ValueError(f"Invalid template spectrum {path.name}")
            spectrum = log_rebin(bounds, gaussian_filter1d(flux[take], sigma), template_velscale)
        means[i] = np.mean(spectrum)
        if not np.isfinite(spectrum).all() or not np.isfinite(means[i]) or means[i] <= 0:
            raise ValueError(f"Invalid prepared mean for {path.name}")
    return means, dict(prepared_range=bounds, template_count=len(library))


def light_to_r(weights, ml, luminosity, means):
    """Restore SSP normalisation before converting LIGHT coefficients to R fractions."""
    w, ml, luminosity, means = (np.asarray(x, dtype=float) for x in (weights, ml, luminosity, means))
    props = (ml, luminosity, means)
    if (w.ndim != 2 or not w.size or any(x.shape != (w.shape[1],) for x in props)
            or np.any(w < 0) or not np.isfinite(w).all()
            or any(not np.isfinite(x).all() or np.any(x <= 0) for x in props)):
        raise ValueError("Invalid weights or SSP properties")
    q = w * (luminosity / means)[None, :]
    total = q.sum(axis=1)
    if not np.isfinite(total).all() or np.any(total <= 0):
        raise ValueError("Empty or nonfinite R-light contributions")
    fractions = q / total[:, None]
    ratio = np.sum(fractions * ml[None, :], axis=1)
    low = np.min(np.where(w > 0, ml[None, :], np.inf), axis=1)
    high = np.max(np.where(w > 0, ml[None, :], -np.inf), axis=1)
    if (not np.allclose(fractions.sum(axis=1), 1., rtol=0, atol=1e-12)
            or not np.allclose(ratio, np.sum(q * ml[None, :], axis=1) / total, rtol=1e-12, atol=0)
            or np.any(ratio < low * (1 - 1e-12)) or np.any(ratio > high * (1 + 1e-12))):
        raise ValueError("Inconsistent R-light fractions or M/L outside contributing range")
    return ratio, fractions


def _mc_ratio(inputs, sfh, shape, ids, ml, luminosity, means):
    """Convert each nGIST MC_ITER_i independently using the central fit's SSP grid."""
    path = inputs.get("sfh_weights_mc")
    count = sfh.get("MC_PPXF", 0)
    if path is None or count < 2:
        return None, {}
    central = fits.getheader(inputs["sfh_weights"], 0)
    with fits.open(path, mode="readonly", memmap=True) as hdus:
        header = hdus[0].header
        check_fit_header(header, sfh, path)
        for key in ("NAGES", "NMETAL", "NALPHA", "RUN_ID", "VELSCALE"):
            if key in central and key in header and central[key] != header[key]:
                raise ValueError(f"MC {key} differs from the central SFH fit")
        if [h.name for h in hdus[1:]] != [f"MC_ITER_{i}" for i in range(count)]:
            raise ValueError("MC_ITER sequence disagrees with SFH.MC_PPXF")
        draws = np.full((count, shape[0]), np.nan)
        for i, hdu in enumerate(hdus[1:]):
            if not isinstance(hdu, fits.BinTableHDU) or hdu.columns.names != ["WEIGHTS_MC"]:
                raise ValueError(f"Expected a WEIGHTS_MC table in {hdu.name}")
            weights = np.asarray(hdu.data["WEIGHTS_MC"], dtype=float)
            if weights.ndim == 1 and shape[1] == 1:
                weights = weights[:, None]
            if weights.shape != shape:
                raise ValueError(f"{hdu.name} dimensions disagree with the central SFH fit")
            usable = (np.isfinite(weights).all(axis=1) & (weights >= 0).all(axis=1)
                      & (weights > 0).any(axis=1))
            if usable.any():
                draws[i, usable], _ = light_to_r(weights[usable], ml, luminosity, means)
    # Follow the nGIST percentile convention on M/L itself. A failed draw
    # in one bin does not invalidate the realisation in the other bins.
    n = np.isfinite(draws).sum(axis=0)
    bins = np.unique(ids)
    eligible = bins[n[bins] >= 2]
    metadata = dict(usable_per_bin=n.tolist(), iterations=count, used=0)
    if not eligible.size:
        return None, metadata
    low, high = np.nanpercentile(draws[:, eligible], [16, 84], axis=0)
    errors = np.full(shape[0], np.nan)
    errors[eligible] = (high - low) / 2.
    metadata.update(used=int(np.isfinite(draws[:, eligible]).any(axis=1).sum()),
                    estimator="(P84 - P16) / 2")
    return errors, metadata


def mass_to_light(inputs, config, bins):
    general, sfh = config["GENERAL"], config["SFH"]
    velocity = float(config["PREPARE_SPECTRA"]["VELSCALE"])
    redshift = float(general["REDSHIFT"])
    w, keys = read_fit(inputs["sfh_weights"], sfh, general["RUN_ID"], velocity)
    valid = np.isfinite(bins) & (bins >= 0)
    ids = bins[valid].astype(int)
    if not valid.any() or ids.max() >= len(w):
        raise ValueError("Spatial BINID outside SFH weight rows")
    library = load_library(inputs["templates"], keys)
    ml, luminosity = match_photometry(inputs["photometry"], keys)
    curves = resolution(inputs["lsf_data"], inputs["lsf_temp"], redshift)
    means, info = prepare(library, sfh["LMIN"], sfh["LMAX"], velocity / 2, curves)
    ratio, fractions = light_to_r(w, ml, luminosity, means)
    # The reference rounds the lookup table to float32 before multiplication.
    mapped = np.full(bins.shape, np.nan, dtype=np.float32)
    mapped[valid] = ratio[ids]
    errors, mc = _mc_ratio(inputs, sfh, w.shape, ids, ml, luminosity, means)
    mapped_err = None
    if errors is not None:
        mapped_err = np.full(bins.shape, np.nan)
        mapped_err[valid] = errors[ids]
    info.update(galaxy_velscale=velocity, template_velscale=velocity / 2,
                redshift=redshift, lmin=sfh["LMIN"], lmax=sfh["LMAX"], mdeg=sfh["MDEG"],
                ngist_version=NGIST_VERSION, method=sfh["METHOD"], regul=sfh.get("REGUL"), fixed=sfh.get("FIXED"),
                spec_mask=sfh.get("SPEC_MASK"), mc=mc, mc_requested=sfh.get("MC_PPXF", 0),
                norm_temp=sfh["NORM_TEMP"], ngist_revision=NGIST_REVISION, weight_rows=len(w),
                max_fraction_residual=float(np.max(np.abs(fractions.sum(axis=1) - 1.))),
                grid=keys, prepared_means=means.tolist())
    return mapped, mapped_err, info
