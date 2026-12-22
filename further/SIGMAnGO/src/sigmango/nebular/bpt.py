"""Shared Balmer-decrement terms for the three corrected BPT log ratios."""

from dataclasses import dataclass

import numpy as np

from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..regions import BPT_LINES, line_quality
from .extinction import FLOOR_DRAWS, FLOOR_SEED, calzetti


@dataclass(frozen=True)
class RatioErrors:
    """One-sigma offsets in dex, in row order over the active grid cells."""
    active: np.ndarray
    nii: np.ndarray
    sii: np.ndarray
    oiii: np.ndarray


def floor_errors(raw, ebv, settings=GasSettings()):
    """Propagate detected line fits together at the measured decrement floor.

    Keep the measured detection decisions fixed. A failed numerator leaves
    only its own error undefined. Balmer non-detections never enter the draw.
    """
    ha, hb, n, o, s1, s2 = BPT_LINES
    detected = {j: line_quality(*raw[j], cut=settings.cut, noise=settings.noise).detected
                for j in BPT_LINES}
    if any(v.shape != np.shape(ebv) for v in detected.values()):
        raise ValueError("Expected all BPT fits on the reddening grid")
    active = (ebv == 0.) & detected[ha] & detected[hb]
    if not active.any():
        return RatioErrors(active, np.empty(0), np.empty(0), np.empty(0))
    if np.any(raw[ha][0][active] / raw[hb][0][active] > settings.intrinsic):
        raise ValueError("Positive Balmer decrement excess at the BPT floor")
    k = {j: calzetti(WAVELENGTHS[j], settings.rv) for j in BPT_LINES}
    dk = k[hb] - k[ha]
    # Hα and Hβ come first, reproducing the paired draws in extinction.
    normals = np.random.default_rng(FLOOR_SEED).standard_normal((len(BPT_LINES), FLOOR_DRAWS))
    z = dict(zip(BPT_LINES, normals, strict=True))

    def propagate(numerator, denominator):
        selected = active.copy()
        for j in numerator:
            selected &= detected[j]
        result = np.full(np.count_nonzero(active), np.nan)
        if not selected.any():
            return result
        # Repeated spatial fits get the same draws, regardless of grid order.
        lines = (ha, hb, *numerator)
        data = np.column_stack([v[selected] for j in lines for v in raw[j]])
        fits, inverse = np.unique(data, axis=0, return_inverse=True)
        errors = np.empty(len(fits))
        for start in range(0, len(fits), 24):
            part = slice(start, start + 24)
            flux = {j: fits[part, 2*i, None] for i, j in enumerate(lines)}
            draw = {j: flux[j] + fits[part, 2*i+1, None]*z[j] for i, j in enumerate(lines)}
            valid = np.logical_and.reduce([draw[j] > 0. for j in lines])
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                decrement = np.maximum(draw[ha] / draw[hb] / settings.intrinsic, 1.)
                # Differential attenuation is applied to each component
                # before summing, with the same denominator in each draw.
                scaled = sum(draw[j] * decrement**((k[j] - k[denominator]) / dk) for j in numerator)
                samples = np.log10(scaled / draw[denominator])
            samples[~valid] = np.nan
            centre = np.log10(sum(flux[j] for j in numerator) / flux[denominator])[:, 0]
            lo, hi = np.nanpercentile(samples, (16, 84), axis=1, overwrite_input=True)
            errors[part] = np.maximum(centre - lo, hi - centre)
        result[selected[active]] = errors[inverse.ravel()]
        return result

    return RatioErrors(active, propagate((n,), ha), propagate((s1, s2), ha), propagate((o,), hb))


def _difference(total, part):
    """Absorb rounding in squared uncertainties, but reject inconsistent variance."""
    delta = total - part
    tolerance = 64 * np.finfo(float).eps * np.maximum(total, part)
    if np.any(delta < -tolerance):
        raise ValueError("Inconsistent corrected BPT variance")
    return np.maximum(delta, 0.)


def positive_errors(corrected, ebv, rv, *, raw=None, ebv_error=None):
    """Use raw fit errors at build time or recover them from native float64 maps.

    Detection and BPT stability are separate decisions. In particular, a
    missing sulphur line must not invalidate the nitrogen diagram.
    """
    if (raw is None) == (ebv_error is None):
        raise ValueError("Supply either raw line pairs or the saved reddening error")
    active = np.isfinite(ebv) & (ebv > 0.)
    if not active.any():
        return None
    ha, hb, n, o, s1, s2 = BPT_LINES
    k = {j: calzetti(WAVELENGTHS[j], rv) for j in BPT_LINES}
    dk = k[hb] - k[ha]
    # Variances of raw fractional Balmer errors and of the metal fit
    # errors scaled to corrected flux units, before adding the dust term.
    metals = (n, o, s1, s2)
    flux = {j: corrected[j][0][active] for j in metals}
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if raw is not None:
            va, vb = ((raw[j][1][active] / raw[j][0][active])**2 for j in (ha, hb))
            excess = ebv[active]
            fit = {j: (raw[j][1][active] * 10**(.4*k[j]*excess))**2 for j in metals}
        else:
            # V = va + vb from the decrement. W = qb² va + qa² vb
            # from the common fractional error of the corrected pair.
            dust = .4 * np.log(10.) * ebv_error[active]
            total = (dk * dust)**2
            qa, qb = k[ha] / dk, k[hb] / dk
            alpha, beta = (corrected[j][1][active] / corrected[j][0][active] for j in (ha, hb))
            if not np.allclose(alpha, beta, rtol=1.e-12, atol=0., equal_nan=True):
                raise ValueError("Inconsistent shared Balmer error for BPT")
            shared = alpha**2
            va = _difference(shared, qa**2 * total) / (qb**2 - qa**2)
            vb = _difference(qb**2 * total, shared) / (qb**2 - qa**2)
            fit = {j: _difference(corrected[j][1][active]**2, (flux[j]*k[j]*dust)**2)
                   for j in metals}

        def error(value, variance, coefficient, denominator):
            q = (coefficient - k[denominator]) / dk
            # Combine the reddening response and direct denominator
            # response to each raw Balmer flux before squaring.
            a = q - (denominator == ha)
            b = -q - (denominator == hb)
            return np.sqrt(variance / value**2 + a**2 * va + b**2 * vb) / np.log(10.)

        sulphur = flux[s1] + flux[s2]
        ks = (k[s1]*flux[s1] + k[s2]*flux[s2]) / sulphur
        return RatioErrors(active, error(flux[n], fit[n], k[n], ha),
                           error(sulphur, fit[s1] + fit[s2], ks, ha),
                           error(flux[o], fit[o], k[o], hb))
