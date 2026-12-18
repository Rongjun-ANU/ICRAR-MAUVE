"""Calzetti attenuation and the legacy first-order, independent-error propagation."""

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..regions import line_quality


def calzetti(wavelength_a, rv=4.05):
    w = np.asarray(wavelength_a, dtype=float) / 10000.
    if not np.all((w >= .12) & (w <= 2.2)):
        raise ValueError("Wavelength outside the Calzetti domain")
    k = np.empty_like(w)
    blue = w < .63
    k[blue] = 2.659 * (-2.156 + 1.509/w[blue] - .198/w[blue]**2 + .011/w[blue]**3) + rv
    k[~blue] = 2.659 * (-1.857 + 1.040/w[~blue]) + rv
    return k


def correct_resolved_lines(raw, velocity, settings=GasSettings()):
    """Use the BALMER selection for maps only. Assume zero attenuation on failure."""
    def good(key):
        return line_quality(*raw[key], cut=settings.cut, noise=settings.noise).good

    return _correct_lines(raw, velocity, settings, good("HA6562") & good("HB4861"))


def correct_lines(raw, velocity, settings=GasSettings()):
    """Correct an ungated decrement, including spectra summed over an aperture."""
    return _correct_lines(raw, velocity, settings, None)


def _correct_lines(raw, velocity, settings, balmer):
    ha, ea = raw["HA6562"]
    hb, eb = raw["HB4861"]
    k = {key: calzetti(WAVELENGTHS[key], settings.rv) for key in raw}
    dk = k["HB4861"] - k["HA6562"]
    floor = settings.intrinsic
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        if balmer is None:
            ratio = ha / hb
            ratio = np.where(~np.isfinite(ratio) & np.isfinite(velocity), floor, ratio)
        else:
            footprint = np.isfinite(velocity) | np.isfinite(ha) | np.isfinite(hb)
            fallback = footprint & ~balmer
            ratio = np.where(fallback, floor, np.nan)
            np.divide(ha, hb, out=ratio, where=balmer)
        ebv = 2.5 / dk * np.log10(np.maximum(ratio, floor) / floor)
        valid = (np.isfinite(ha) & np.isfinite(hb) & np.isfinite(ea) & np.isfinite(eb)
                 & (ha > 0) & (hb > 0) & (ea >= 0) & (eb >= 0))
        err = abs(2.5 / (dk * np.log(10.))) * np.sqrt((ea / ha)**2 + (eb / hb)**2)
        err = np.where(valid, err, np.nan)
        if balmer is not None:
            err = np.where(balmer, err, np.nan)
        corrected = {}
        for key, (flux, error) in raw.items():
            scale = 10**(.4 * k[key] * ebv)
            value = flux * scale
            dust = np.abs(value) * np.log(10.) * .4 * np.abs(k[key]) * err
            propagated = np.sqrt((error * scale)**2 + dust**2)
            if balmer is not None:
                propagated = np.where(fallback, error, propagated)
            corrected[key] = value, propagated
    return ebv, err, corrected
