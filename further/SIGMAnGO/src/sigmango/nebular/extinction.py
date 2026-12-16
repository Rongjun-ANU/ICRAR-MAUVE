"""Calzetti attenuation and the legacy first-order, independent-error propagation."""

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS


def calzetti(wavelength_a, rv=4.05):
    w = np.asarray(wavelength_a, dtype=float) / 10000.
    if not np.all((w >= .12) & (w <= 2.2)):
        raise ValueError("Wavelength outside the Calzetti domain")
    k = np.empty_like(w)
    blue = w < .63
    k[blue] = 2.659 * (-2.156 + 1.509/w[blue] - .198/w[blue]**2 + .011/w[blue]**3) + rv
    k[~blue] = 2.659 * (-1.857 + 1.040/w[~blue]) + rv
    return k


def correct_lines(raw, velocity, settings=GasSettings()):
    """Preserve the measured fluxes even when a Balmer error is unavailable."""
    ha, ea = raw["HA6562"]
    hb, eb = raw["HB4861"]
    k = {key: calzetti(WAVELENGTHS[key], settings.rv) for key in raw}
    dk = k["HB4861"] - k["HA6562"]
    floor = settings.intrinsic
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        ratio = ha / hb
        ratio = np.where(~np.isfinite(ratio) & np.isfinite(velocity), floor, ratio)
        ebv = 2.5 / dk * np.log10(np.maximum(ratio, floor) / floor)
        valid = (np.isfinite(ha) & np.isfinite(hb) & np.isfinite(ea) & np.isfinite(eb)
                 & (ha > 0) & (hb > 0) & (ea >= 0) & (eb >= 0))
        err = abs(2.5 / (dk * np.log(10.))) * np.sqrt((ea / ha)**2 + (eb / hb)**2)
        err = np.where(valid, err, np.nan)
        corrected = {}
        for key, (flux, error) in raw.items():
            scale = 10**(.4 * k[key] * ebv)
            value = flux * scale
            dust = np.abs(value) * np.log(10.) * .4 * np.abs(k[key]) * err
            corrected[key] = value, np.sqrt((error * scale)**2 + dust**2)
    return ebv, err, corrected
