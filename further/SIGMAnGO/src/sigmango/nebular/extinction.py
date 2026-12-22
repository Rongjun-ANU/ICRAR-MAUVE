"""Calzetti attenuation and uncertainty propagation from independent raw fits."""

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..regions import line_quality


FLOOR_DRAWS = 32768
FLOOR_SEED = 741


def calzetti(wavelength_a, rv=4.05):
    w = np.asarray(wavelength_a, dtype=float) / 10000.
    if not np.all((w >= .12) & (w <= 2.2)):
        raise ValueError("Wavelength outside the Calzetti domain")
    k = np.empty_like(w)
    blue = w < .63
    k[blue] = 2.659 * (-2.156 + 1.509/w[blue] - .198/w[blue]**2 + .011/w[blue]**3) + rv
    k[~blue] = 2.659 * (-1.857 + 1.040/w[~blue]) + rv
    return k


def _floor_errors(ha, ea, hb, eb, floor, ka, kb):
    """Propagate a measured zero through the clipped decrement in small batches."""
    # Repeated spaxels in the same fit must get the same result. Reuse the
    # standard normal pairs so the errors do not depend on order or batching.
    fits, index = np.unique(np.column_stack((ha, ea, hb, eb)), axis=0, return_inverse=True)
    za, zb = np.random.default_rng(FLOOR_SEED).standard_normal((2, FLOOR_DRAWS))
    errors = np.empty((2, len(fits)))
    dk = kb - ka
    for start in range(0, len(fits), 32):
        block = slice(start, start + 32)
        a, sa, b, sb = fits[block].T[:, :, None]
        aa, bb = a + sa*za, b + sb*zb
        # Hold the measured detection decision fixed. Reject a nonpositive
        # pair from both lines because it has no physical log decrement.
        ratio = np.where((aa > 0.) & (bb > 0.), np.maximum(aa / bb / floor, 1.), np.nan)
        for i, (sample, centre, k) in enumerate(((aa, a, ka), (bb, b, kb))):
            corrected = sample * ratio**(k / dk)
            low, high = np.nanpercentile(corrected, (16, 84), axis=1, overwrite_input=True)
            errors[i, block] = np.maximum(centre[:, 0] - low, high - centre[:, 0])
    return errors[:, index.ravel()]


def correct_resolved_lines(raw, velocity, settings=GasSettings(), *, balmer_covariance=True, floor_mc=True):
    """Use zero attenuation on failed detections. For catalogue reconstruction,
    floor_mc=False restores 0.20 and balmer_covariance=False restores both
    original Balmer errors from earlier files.
    """
    def good(key):
        return line_quality(*raw[key], cut=settings.cut, noise=settings.noise).good

    balmer = good("HA6562") & good("HB4861")
    return _correct_lines(raw, velocity, settings, balmer, balmer_covariance=balmer_covariance,
                          floor_mc=balmer_covariance and floor_mc)


def correct_lines(raw, velocity, settings=GasSettings()):
    """Correct an ungated decrement, including spectra summed over an aperture."""
    return _correct_lines(raw, velocity, settings, None, balmer_covariance=False, floor_mc=False)


def _correct_lines(raw, velocity, settings, balmer, *, balmer_covariance, floor_mc):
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
        if balmer_covariance:
            # Above the floor F_alpha / F_beta is fixed. Both log fluxes
            # respond to the raw log fluxes with coefficients k_beta/dk
            # and -k_alpha/dk. Include each measured error only once.
            active = balmer & valid & (ebv > 0.)
            fractional = np.hypot((k["HB4861"] / dk) * (ea[active] / ha[active]),
                                  (k["HA6562"] / dk) * (eb[active] / hb[active]))
        corrected = {}
        for key, (flux, error) in raw.items():
            scale = 10**(.4 * k[key] * ebv)
            value = flux * scale
            dust = np.abs(value) * np.log(10.) * .4 * np.abs(k[key]) * err
            propagated = np.sqrt((error * scale)**2 + dust**2)
            if balmer is not None:
                propagated = np.where(fallback, error, propagated)
            if balmer_covariance and key in ("HA6562", "HB4861"):
                propagated[active] = value[active] * fractional
            corrected[key] = value, propagated
        if floor_mc:
            zero = balmer & valid & (ebv == 0.)
            if zero.any():
                corrected["HA6562"][1][zero], corrected["HB4861"][1][zero] = _floor_errors(
                    ha[zero], ea[zero], hb[zero], eb[zero], floor, k["HA6562"], k["HB4861"])
    return ebv, err, corrected
