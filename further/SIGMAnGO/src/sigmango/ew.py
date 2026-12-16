"""Bin-level Hα equivalent widths from a fitted continuum and optional R photometry."""

import csv
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.utils.exceptions import AstropyUserWarning
import numpy as np

from .geometry import align_image, check_grid
from .nebular.lines import FLUX_UNIT, bin_mean


C_KMS = 299792.458
WINDOW_VAC_A = (6557.6, 6571.6)
REFERENCE_VAC_A = 6564.608
R_REFERENCE_A = 6562.8


def _normal_id(name):
    return name.upper().replace(" ", "")


def _redshift(cube, path):
    """Use the explicit table selected by the input resolver, with no cwd search."""
    with Path(path).open(encoding="utf-8") as stream:
        csv_format = "," in stream.readline()
        stream.seek(0)
        if csv_format:
            rows = csv.DictReader(stream)
            keys = {key.strip().lower(): key for key in rows.fieldnames or []}
            galaxy = next((v for k, v in keys.items() if k in {"galaxy", "galaxy_id", "id", "target"}), None)
            z = next((v for k, v in keys.items() if k in {"redshift", "selected_redshift", "z"}), None)
            if not galaxy or not z:
                raise ValueError("Expected galaxy and redshift columns")
            table = {_normal_id(row[galaxy].strip()): float(row[z]) for row in rows if row[galaxy].strip()}
        else:
            parts = (s.split() for s in stream if not s.lstrip().startswith("#"))
            table = {_normal_id(row[0]): float(row[1]) for row in parts if len(row) >= 2}

    key = _normal_id(cube)
    ids = ["NGC4567", "NGC4568"] if key == "NGC4567_8" and key not in table else [key]
    for galaxy in ids:
        if galaxy not in table:
            raise KeyError(f"Missing redshift for {galaxy}")
        if not np.isfinite(table[galaxy]) or table[galaxy] <= -1:
            raise ValueError(f"Invalid redshift for {galaxy}")
    return (table[key] if key in table else float(np.mean([table[g] for g in ids]))), ids


def _cgs_factor(unit):
    """Legacy line and per-Angstrom continuum BUNIT scale, including PHANGS."""
    normalized = unit.lower().replace(" ", "")
    return 1e-20 if any(s in normalized for s in ("1e-20", "10^-20", "10**-20", "10**(-20)")) else 1.


def _gas(path, bins, grid):
    with fits.open(path, mode="readonly", memmap=False) as hdus:
        def read(suffix, default):
            for stem in ("HA6562", "HA6563", "HALPHA6563", "HALPHA"):
                key = f"{stem}_{suffix}"
                if key in hdus:
                    hdu = hdus[key]
                    data = align_image(hdu.data, hdu.header, bins.shape, grid)
                    return np.asarray(data, dtype=float), key, hdu.header.get("BUNIT", default)
            raise KeyError(f"No observed H-alpha {suffix} image in {Path(path).name}")

        flux, flux_name, flux_unit = read("FLUX", FLUX_UNIT)
        vel, vel_name, vel_unit = read("VEL", "km/s")
    in_mps = vel_unit.strip().lower().replace(" ", "") in {"m/s", "ms-1", "meter/second"}
    factor = .001 if in_mps else 1.
    # The driver bins native flux but converts velocities to km/s before averaging.
    observed = bin_mean(flux, bins, preserve_missing=False)
    velocity = bin_mean(vel * factor, bins, preserve_missing=False)
    info = dict(flux_extension=flux_name, flux_bunit=flux_unit, flux_to_cgs=_cgs_factor(flux_unit),
                velocity_extension=vel_name, velocity_bunit=vel_unit, velocity_to_kms=factor)
    return observed, velocity, info


def _bin_redshifts(z, velocity):
    """Add binned gas velocity to the relativistic systemic velocity in km/s."""
    systemic = C_KMS * (((1. + z)**2 - 1.) / ((1. + z)**2 + 1.))
    valid = np.isfinite(velocity)
    result = np.full(velocity.shape, z)
    beta = (systemic + velocity[valid]) / C_KMS
    if np.any(np.abs(beta) >= 1.):
        raise ValueError("H-alpha plus systemic velocity must have magnitude below c")
    result[valid] = np.sqrt((1. + beta) / (1. - beta)) - 1.
    return result, systemic


def _air(vacuum):
    """Peck & Reeder conversion used in proxy_EWHa.py, wavelengths in Angstrom."""
    sigma = 1. / (vacuum * 1e-4)
    n_minus_one = 1e-8 * (8060.51 + 2480990. / (132.274 - sigma**2)
                          + 17455.7 / (39.32957 - sigma**2))
    return vacuum / (1. + n_minus_one)


def _wavelengths(header, shape):
    axis = next((i for i in range(1, 4) if any(
        s in str(header.get(f"CTYPE{i}", "")).upper() for s in ("AWAV", "WAVE", "LAMB", "FREQ", "VELO")
    )), 3)
    ctype = str(header.get(f"CTYPE{axis}", ""))
    unit = str(header.get(f"CUNIT{axis}", ""))
    normalized = unit.strip().lower().replace("angstroms", "angstrom")
    factors = {1.: ("", "a", "aa", "angstrom", "ang", "angs"),
               10.: ("nm", "nanometer", "nanometers"),
               1e4: ("um", "micron", "microns", "micrometer", "micrometers"),
               1e10: ("m", "meter", "meters")}
    factor = next((f for f, names in factors.items() if normalized in names), None)
    if factor is None or any(s in ctype.upper() for s in ("FREQ", "VELO")):
        raise ValueError(f"Unsupported continuum wavelength unit or axis {unit!r}, {ctype!r}")
    start = float(header[f"CRVAL{axis}"])
    origin = float(header.get(f"CRPIX{axis}", 1.))
    step = float(header.get(f"CDELT{axis}", header.get(f"CD{axis}_{axis}", np.nan)))
    if not np.isfinite([start, origin, step]).all() or not step:
        raise ValueError("Missing or invalid continuum wavelength grid")
    pixels = np.arange(shape[3 - axis], dtype=float) + 1.
    return (start + (pixels - origin) * step) * factor, dict(
        spectral_fits_axis=axis, spectral_ctype=ctype, spectral_cunit=unit,
        wavelength_to_angstrom=factor, window_is_air="AWAV" in ctype.upper())


def _continuum(hdu, grid, inside, groups, bin_z):
    """Stream intersecting planes and preserve the driver's summation order."""
    header = hdu.header
    wave, info = _wavelengths(header, hdu.shape)
    axis = 3 - info["spectral_fits_axis"]
    if hdu.shape[:axis] + hdu.shape[axis+1:] != inside.shape:
        raise ValueError("Continuum and spatial binning shape mismatch")
    # WCSLIB cannot parse every legacy wavelength alias (AA, microns, ...).
    # Give the sky check a FITS spelling while retaining the original in info.
    celestial_header = header.copy()
    units = {1.: "Angstrom", 10.: "nm", 1e4: "um", 1e10: "m"}
    celestial_header[f"CUNIT{info['spectral_fits_axis']}"] = units[info["wavelength_to_angstrom"]]
    check_grid(celestial_header, grid)
    low, high = WINDOW_VAC_A
    ref = REFERENCE_VAC_A
    if info["window_is_air"]:
        low, high, ref = _air(low), _air(high), _air(ref)
    factor = 1. + bin_z
    lower, upper, centre = low * factor, high * factor, ref * factor
    planes = np.flatnonzero((wave >= lower.min()) & (wave <= upper.max()))
    if not planes.size:
        raise ValueError("No continuum planes intersect the bin-dependent H-alpha window")

    unit = header.get("BUNIT", "")
    scale = _cgs_factor(unit)
    counts = np.zeros(len(bin_z), dtype=np.int64)
    sums = np.zeros(len(bin_z), dtype=float)
    pixel_factor = factor[groups]
    key = [slice(None)] * 3
    for i in planes:
        selected = (wave[i] >= lower) & (wave[i] <= upper)
        if not selected.any():
            continue
        key[axis] = int(i)
        plane = hdu.section[tuple(key)]
        rest = np.asarray(plane[inside], dtype=float) * scale * pixel_factor
        valid = selected[groups] & np.isfinite(rest)
        codes = groups[valid]
        counts += np.bincount(codes, minlength=len(counts))
        sums += np.bincount(codes, weights=rest[valid], minlength=len(counts))

    means = np.divide(sums, counts, out=np.full_like(sums, np.nan), where=counts > 0)
    mean = np.full(inside.shape, np.nan)
    mean[inside] = means[groups]
    maximum = int(counts.max())
    count = np.zeros(inside.shape, dtype=np.int32 if maximum <= np.iinfo(np.int32).max else np.int64)
    count[inside] = counts[groups]
    info.update(bunit=unit, continuum_to_cgs=scale,
                rest_low_a=low, rest_high_a=high, rest_ref_a=ref,
                z_min=float(bin_z.min()), z_max=float(bin_z.max()),
                nbin_z=len(bin_z), npixel_z=len(groups), nwave_total=len(wave), nwave_window=len(planes),
                count_dtype=count.dtype.name, max_count=maximum, legacy_int16_overflow=maximum > 32767,
                bins_without_samples=int((counts == 0).sum()), bins_zero_continuum=int((means == 0).sum()))
    for name, edges in (("low", lower), ("high", upper), ("ref", centre)):
        info[f"observed_{name}_min_a"] = float(edges.min())
        info[f"observed_{name}_max_a"] = float(edges.max())
    return mean, count, info


def _ratio(flux, continuum):
    good = np.isfinite(flux) & np.isfinite(continuum) & (continuum > 0.)
    return np.divide(flux, continuum, out=np.full_like(flux, np.nan), where=good)


def compute_ew(*, cube, gas_path, continuum_path, redshift_path, bins, grid, magnitude_r=None):
    """Return EW images and JSON metadata on the native spatial BINID grid.

    OBS_HA6562_FLUX stays in its native units. The proxy divides the observed
    line flux in cgs by the mean rest-frame continuum per Angstrom. Supplying
    the regular MAGNITUDE_R_UNCORRECTED map adds the separate R-based estimate.
    """
    z, ids = _redshift(cube, redshift_path)
    observed, velocity, meta = _gas(gas_path, bins, grid)
    inside = np.isfinite(bins) & (bins >= 0)
    # Dense labels keep the accumulator proportional to the actual number of bins.
    _, first, groups = np.unique(bins[inside], return_index=True, return_inverse=True)
    speed = velocity[inside][first]
    shifts, systemic = _bin_redshifts(z, speed)
    meta.update(redshift=z, redshift_ids=ids, systemic_velocity_kms=systemic,
                fallback_velocity_bins=int((~np.isfinite(speed)).sum()), legacy_r=magnitude_r is not None)
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("error", message="File may have been truncated", category=AstropyUserWarning)
            with fits.open(continuum_path, mode="readonly", memmap=False) as hdus:
                for index, hdu in enumerate(hdus):
                    if hdu.is_image and hdu.header["NAXIS"] == 3:
                        mean, count, info = _continuum(hdu, grid, inside, groups, shifts)
                        info["source"] = hdu.name or f"HDU{index}"
                        break
                else:
                    raise KeyError("No 3D continuum image")
    except (AstropyUserWarning, EOFError) as exc:
        if isinstance(exc, AstropyUserWarning) and not str(exc).startswith("File may have been truncated"):
            raise
        raise ValueError("Continuum cube truncated") from exc
    meta.update(info)
    cgs = observed * meta["flux_to_cgs"]
    images = dict(OBS_HA6562_FLUX=observed, CONT_HA_MEAN=mean, CONT_HA_NPIX=count)
    if magnitude_r is not None:
        magnitude = np.asarray(magnitude_r, dtype=float)
        if magnitude.shape != bins.shape:
            raise ValueError("MAGNITUDE_R_UNCORRECTED and spatial binning shape mismatch")
        r = bin_mean(10 ** ((22.5 - magnitude) / 2.5), bins, preserve_missing=False)
        r_cont = r * 3.631e-29 * 2.99792458e18 / (R_REFERENCE_A**2)
        images.update(OBS_R_FLUX=r, CONT_HA_RBAND=r_cont)
        meta.update(r_reference_a=R_REFERENCE_A, nanomaggy_to_fnu=3.631e-29)
    images["PROXY_EWHA"] = _ratio(cgs, mean)
    if magnitude_r is not None:
        images["PSEUDO_EWHA"] = _ratio(cgs, r_cont)
    return images, meta
