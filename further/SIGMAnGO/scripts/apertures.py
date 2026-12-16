"""Spatial selections for summed spectra. Inputs remain on the shared cube grid."""

import numpy as np

from sigmango.config import GasSettings
from sigmango.models.inputs import LINE_NAMES, input_mask
from sigmango.nebular.extinction import correct_lines
from . import catalogue_schema as cat
from . import catalogue_tables as ct
from .integrated import Spectrum, _finite, _fit, summed_spectrum


def spectrum(raw, selected, *, names=LINE_NAMES, common=False, settings=GasSettings()):
    """Reduce the selected raw pixels. Use compressed row order for the model driver."""
    if selected.ndim != 2 or selected.dtype != bool or (common and tuple(names) != LINE_NAMES):
        raise ValueError("Expected a Boolean grid and the native model order for common support")
    if not {"HA6562", "HB4861"} <= set(names) or not set(names) <= raw.keys():
        raise ValueError("Missing Balmer pair or native line")
    if any(x.shape != selected.shape for k in names for x in raw[k]):
        raise ValueError("Different line and aperture grids")
    if not common and tuple(names) == LINE_NAMES:
        pairs = {k: tuple(np.where(selected, x, np.nan) for x in raw[k]) for k in names}
        return summed_spectrum(pairs, settings)
    used = input_mask(raw, selected) if common else np.zeros_like(selected)
    sums, masks = {}, {}
    for k in names:
        f, e = raw[k]
        if common:
            fm = em = used
            total = f[used].sum(dtype=float)
            error = np.sqrt((e[used]**2).sum(dtype=float))
        else:
            fm = selected & np.isfinite(f)
            em = selected & np.isfinite(e)
            used |= fm
            total = np.nansum(np.where(fm, f, np.nan), dtype=float)
            error = np.sqrt(np.nansum(np.where(em, e, np.nan)**2, dtype=float))
        masks[k] = fm, em
        sums[k] = (_finite(total) if fm.any() else None, _finite(error) if em.any() else None)
    missing = dict.fromkeys(names, (None, None))
    if not used.any():
        return Spectrum(sums, missing, masks, used, "empty")
    if common and any(v is None or v <= 0 for pair in sums.values() for v in pair):
        return Spectrum(sums, missing, masks, used, "invalid_raw")
    ha, hb = sums["HA6562"][0], sums["HB4861"][0]
    if ha is None or hb is None or min(ha, hb) <= 0.:
        return Spectrum(sums, missing, masks, used, "invalid_balmer")
    pairs = {k: tuple(np.asarray(v, float) for v in pair) for k, pair in sums.items()}
    ebv, err, corrected = correct_lines(pairs, np.asarray(np.nan), settings)
    corrected = {k: tuple(_finite(x) for x in pair) for k, pair in corrected.items()}
    if (not np.isfinite(ebv) or any(sums[k][0] is not None and corrected[k][0] is None for k in sums)
            or (common and any(v is None or v <= 0 for pair in corrected.values() for v in pair))):
        return Spectrum(sums, missing, masks, used, "invalid_corrected")
    return Spectrum(sums, corrected, masks, used, "ready", max(ha/hb, settings.intrinsic),
                    float(ebv), _finite(err))


def vectors(pairs):
    return np.asarray([pairs[k] for k in LINE_NAMES], float).T


def ratios(spec):
    """Independent analytical propagation for log N2, S2, R3 using the raw sums."""
    f, e = vectors(spec.raw)
    if not np.isfinite([f, e]).all() or min(*f, *e) <= 0:
        raise ValueError("Missing or nonpositive JY22 inputs")
    b, o, a, n, s1, s2 = f
    db, do, da, dn, d1, d2 = e
    s = s1 + s2
    common = (da/a)**2
    cov = np.diag([common + (dn/n)**2, common + (d1**2 + d2**2)/s**2, (do/o)**2 + (db/b)**2])
    cov[0, 1] = cov[1, 0] = common
    return np.log10([n/a, s/a, o/b]), cov / np.log(10.)**2


def repetition(spec, bins, area):
    """Compare the legacy error with perfect within-bin correlation as a sensitivity test."""
    ids = bins[spec.used]
    if not np.isfinite(ids).all() or (ids < 0).any():
        raise ValueError("A model input is missing its spatial BINID")
    _, count = np.unique(ids, return_counts=True)
    formal = {k: v[1] for k, v in spec.raw.items()}
    # A sensitivity estimate is exact here only for identical copies of a bin.
    return dict(pixels=len(ids), bins=len(count), area_kpc2=len(ids)*area,
                max_copies=int(count.max(initial=0)), formal_error=formal,
                repeated_pixels=len(ids)-len(count))


def model_audit(raw, spec, bins, area):
    record = repetition(spec, bins, area)
    ids = bins[spec.used]
    _, inverse = np.unique(ids, return_inverse=True)
    errors = {}
    for k in LINE_NAMES:
        # Sum sigmas within a bin, then add the independent bin variances.
        sigma = np.bincount(inverse, weights=raw[k][1][spec.used])
        errors[k] = float(np.sqrt(np.sum(sigma**2))) if len(sigma) else None
    return dict(record, correlated_error=errors)


def m13(spec):
    """MZR notebook selection. All four flux sums must be positive."""
    if spec.state != "ready":
        return _fit(None, status=spec.state)
    values = [spec.corrected[k][0] for k in LINE_NAMES[:4]]
    if any(x is None or x <= 0 for x in values):
        return _fit(None, status="no_flux" if None in values else "invalid_raw")
    b, o, a, n = values
    index = float(np.log10((o/b)/(n/a)))
    return _fit(8.533 - .214 * index if -1.1 <= index <= 1.7 else None,
                status="out_of_range", o3n2=index)


def register(d, alias, component, segment, region, support, bins, selected, spec, source, settings):
    key = cat.aperture(d, alias, component, region, support, bins, selected, spec.used, segment=segment)
    footprint = ct.coverage(d["apertures"][key], bins, selected, spec.masks)
    dust = dict(state=spec.state, law=settings.law, rv=settings.rv, intrinsic=settings.intrinsic,
                ebv=spec.ebv, ebv_error=spec.ebv_error)
    values = {k: (*v, *spec.corrected[k]) for k, v in spec.raw.items()}
    return key, dict(coverage=footprint, measurements=values, source=source, correction=dust)
