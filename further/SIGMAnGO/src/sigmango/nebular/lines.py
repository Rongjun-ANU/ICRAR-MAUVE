"""Numerical bin support and native MAUVE gas measurements."""

from dataclasses import dataclass

from astropy import units as u
from astropy.io import fits
import numpy as np

from ..coverage import LineCoverage
from ..geometry import align_image
from ..regions import footprint


FLUX_UNIT = "1e-20 erg s-1 cm-2"


def validate_bins(bins):
    values = np.asarray(bins)
    if values.ndim != 2 or np.isinf(values).any():
        raise ValueError("Invalid spatial bin grid")
    finite = values[np.isfinite(values)]
    if (np.any(finite != np.floor(finite)) or np.any(finite >= 2**53)
            or not np.any(finite >= 0)):
        raise ValueError("Expected integer-valued bin IDs including a nonnegative bin")


def bin_mean(values, bins, *, preserve_missing):
    """Average finite samples before the spatial exclusion, keeping sparse bin labels."""
    validate_bins(bins)
    values = np.asarray(values, dtype=float)
    if values.shape != bins.shape:
        raise ValueError("Measurement and bin shapes disagree")
    inside = np.isfinite(bins) & (bins >= 0)
    ids, inverse = np.unique(bins[inside], return_inverse=True)
    samples = values[inside]
    usable = np.isfinite(samples)
    count = np.bincount(inverse[usable], minlength=len(ids))
    total = np.bincount(inverse[usable], weights=samples[usable], minlength=len(ids))
    means = np.divide(total, count, out=np.full(len(ids), np.nan), where=count > 0)
    out = np.full(bins.shape, np.nan)
    out[inside] = means[inverse]
    if preserve_missing:
        out[~np.isfinite(values)] = np.nan
    return out


def spatial_bins(path):
    with fits.open(path, mode="readonly", memmap=False) as hdus:
        image, = [h for h in hdus if h.name.upper() == "BINID"]
        bins = np.asarray(image.data, dtype=float)
        validate_bins(bins)
        return bins, image.header.copy()


def spatial_keep(path, bins, grid):
    with fits.open(path, mode="readonly", memmap=False) as hdus:
        images = [h for h in hdus[1:] if h.is_image and h.header.get("NAXIS") == 2]
        if images:
            image, = images
            column = align_image(image.data, image.header, bins.shape, grid).ravel()
        else:
            table, = [h for h in hdus if h.name.upper() == "MASKFILE"]
            column = table.data["MASK"]
        return footprint(bins, column)["KEEP"]


@dataclass
class GasInputs:
    raw: dict
    gas_ids: np.ndarray
    velocity: np.ndarray
    coverage: LineCoverage
    assumed_units: list[str]
    header: fits.Header
    native_classes: dict


def read_gas(path, config, bins, grid, keep):
    """Gas BIN_ID is a separate input. The original spatial BINID sets the means."""
    coverage = LineCoverage.from_fits(path, config)
    coverage.require_bpt()
    if keep.shape != bins.shape or keep.dtype != bool:
        raise ValueError("Expected an aligned Boolean keep mask")
    assumed = []
    with fits.open(path, mode="readonly", memmap=False) as hdus:
        images = {}
        for hdu in hdus[1:]:
            name = hdu.name.upper()
            if name.startswith("SIII9069_"):
                name = "SIII9068_" + name[len("SIII9069_"):]
            if name in images:
                raise ValueError(f"Duplicate gas image {name}")
            images[name] = hdu

        def aligned(name):
            hdu = images[name]
            return align_image(np.asarray(hdu.data, dtype=float), hdu.header, bins.shape, grid)

        def averaged(name, flux=True):
            values = aligned(name)
            if flux:
                unit = images[name].header.get("BUNIT", "").strip()
                if not unit:
                    assumed.append(name)
                else:
                    values = values * u.Unit(unit).to(u.Unit(FLUX_UNIT))
            return np.where(keep, bin_mean(values, bins, preserve_missing=True), np.nan)

        gas_ids = aligned("BIN_ID")
        validate_bins(gas_ids)
        velocity = averaged("V_STARS2", flux=False)
        raw = {k: (averaged(k + "_FLUX"), averaged(k + "_FLUX_ERR")) for k in coverage.lines}
        native = {name: aligned(name) for name in ("NII_HA_BPT", "SII_HA_BPT") if name in images}
        return GasInputs(raw, gas_ids, velocity, coverage, assumed, images["HA6562_FLUX"].header.copy(), native)
