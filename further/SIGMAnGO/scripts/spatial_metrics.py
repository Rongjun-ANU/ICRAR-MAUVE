"""Pixel and spatial BINID summaries, with independent coverage and selection tests."""

import numpy as np
from scipy.ndimage import binary_erosion

from .compare_products import compare_image

PERCENTILES = (0, 5, 25, 50, 75, 95, 100)


def percent(n, d):
    return 100. * int(n) / int(d) if d else None


def incidence(selected, bins, domain):
    """Count each BINID once within this selection. Percentages use pixels."""
    if (selected.dtype != bool or domain.dtype != bool or selected.shape != bins.shape
            or domain.shape != bins.shape or (selected & ~domain).any()):
        raise ValueError("Expected a Boolean subset of the stated domain")
    ids = bins[selected]
    valid = ids[np.isfinite(ids) & (ids >= 0)]
    return dict(pixels=int(ids.size), bins=int(np.unique(valid).size), percent=percent(ids.size, domain.sum()))


def boundaries(bins, keep):
    """Use four neighbours. Frame edges have an exterior neighbour."""
    if (keep.shape != bins.shape or keep.dtype != bool or bins.ndim != 2
            or np.any(keep & (~np.isfinite(bins) | (bins < 0)))):
        raise ValueError("Expected a valid spatial bin footprint")
    internal = np.zeros_like(keep)
    for a, b in ((np.s_[1:, :], np.s_[:-1, :]), (np.s_[:, 1:], np.s_[:, :-1])):
        change = keep[a] & keep[b] & (bins[a] != bins[b])
        internal[a] |= change
        internal[b] |= change
    return keep & ~binary_erosion(keep), internal


def low_sn(signal, error):
    usable = np.isfinite(signal) & np.isfinite(error) & (error > 0.)
    with np.errstate(invalid="ignore", divide="ignore"):
        return usable & (signal / error < 3.), ~usable


def zones(bins, footprint, low, unknown, regions=None):
    outside, internal = boundaries(bins, footprint)
    result = dict(grid=np.ones_like(footprint), footprint=footprint, exterior=~footprint,
                  perimeter=outside, bin_edge=internal, low_sn=footprint & low, sn_unknown=footprint & unknown)
    if regions:
        for name in ("HII", "SF"):
            select = regions[name]
            result[name] = select
            result[name + "_edge"] = select & ~binary_erosion(select)
        result["overlap"] = regions["HII"] & regions["SF"]
    return result


def distribution(values):
    """Quantiles include finite zeroes, omit non-finite values and retain both signs of infinity."""
    a = np.asarray(values)
    finite = a[np.isfinite(a)]
    q = np.percentile(finite.astype(float), PERCENTILES).tolist() if finite.size else None
    return dict(pixels=int(a.size), finite=int(finite.size), nan=int(np.isnan(a).sum()),
                pos_inf=int(np.isposinf(a).sum()), neg_inf=int(np.isneginf(a).sum()),
                zero=int((finite == 0).sum()), finite_percent=percent(finite.size, a.size), quantiles=q)


def confusion(reference, candidate):
    """Return the nonempty cells of a signed-code confusion table."""
    if (reference.shape != candidate.shape or reference.dtype.kind not in "biu"
            or candidate.dtype.kind not in "biu"):
        raise ValueError("Expected paired integer or Boolean codes")
    table = {}
    for label in np.unique(reference):
        other, n = np.unique(candidate[reference == label], return_counts=True)
        table[str(int(label))] = {str(int(k)): int(v) for k, v in zip(other, n, strict=True)}
    return table


def zone_counts(changed, bins, areas):
    return {k: dict(pixels=int(mask.sum()), different=incidence(mask & changed, bins, mask))
            for k, mask in areas.items()}


def paired(a, b, bins, areas):
    """Candidate minus reference. Keep the exact D08 predicate even for a zero numerical delta."""
    metrics = compare_image(a, b)
    if a.shape != bins.shape:
        raise ValueError("Different spatial shape")
    good_a, good_b = np.isfinite(a), np.isfinite(b)
    joint = good_a & good_b
    zero = (a == 0) & (b == 0) & (np.signbit(a) != np.signbit(b))
    changed = ((a != b) & ~(np.isnan(a) & np.isnan(b))) | zero
    if metrics["different"] != int(changed.sum()):
        raise ValueError("Mismatch with D08")
    delta = np.subtract(b, a, out=np.full(a.shape, np.nan), dtype=float, where=joint)
    nonzero = joint & changed & (a != 0)
    with np.errstate(over="ignore"):
        fractional = np.abs(delta[nonzero] / a[nonzero])
    result = dict(comparison=metrics, reference=distribution(a), candidate=distribution(b),
                  finite_gained=int((~good_a & good_b).sum()), finite_lost=int((good_a & ~good_b).sum()),
                  signed_zero=int(zero.sum()), zones=zone_counts(changed, bins, areas),
                  finite_changed=int((joint & changed).sum()),
                  finite_changed_percent=percent((joint & changed).sum(), joint.sum()),
                  delta=distribution(delta[joint & changed]), fractional_abs=distribution(fractional))
    if a.dtype.kind in "biu" and np.unique(a).size <= 128:
        result["confusion"] = confusion(a, b)
    if (changed & joint).any():
        y, x = np.unravel_index(np.nanargmax(np.where(changed, np.abs(delta), np.nan)), a.shape)
        result["largest_yx"] = [int(y), int(x)]
    return result, changed, delta


def model_states(get):
    """Require explicit input/validity codes. pyqz has no analogue of the NB reliability flags."""
    def finite(*fields):
        return np.logical_and.reduce([np.isfinite(get(key)) for key in fields])

    pq, nb, jy = (get(k + "_VALID") for k in ("PYQZ", "NB", "JY22"))
    for v in (pq, nb, jy):
        if v.dtype.kind != "i" or not np.isin(v, (-99, 0, 1)).all():
            raise ValueError("Unexpected signed validity code")
    pyqz_valid = (pq == 1) & finite("O_H_PYQZ", "LOG_Q_PYQZ")
    pressure = get("LOG_PK_NEBULABAYES_CI68_LOW")
    results = dict(pyqz_recorded=pq != -99, pyqz_valid=pyqz_valid,
                   pyqz_off_grid=(pq != -99) & (get("PYQZ_FLAG") == 8),
                   NB_recorded=nb != -99, NB_valid=(nb == 1) & finite(
                       "O_H_NEBULABAYES", "LOG_U_NEBULABAYES", "LOG_PK_NEBULABAYES"),
                   NB_open_pressure=(nb != -99) & np.isneginf(pressure),
                   JY22_recorded=jy != -99, JY22_valid=(jy == 1) & finite("O_H_JY22", "LOG_U_JY22"))
    for name, field in (("OH", "O_H"), ("LOGU", "LOG_U"), ("LOGPK", "LOG_PK")):
        results["NB_" + name] = ((nb == 1) & (get("NB_" + name + "_RELIABLE") == 1)
                                  & finite(field + "_NEBULABAYES"))
    results["NB_all"] = results["NB_OH"] & results["NB_LOGU"] & results["NB_LOGPK"]
    flag = get("JY22_FLAG")
    results["JY22_fit_ok"] = results["JY22_valid"] & (get("JY22_FIT_OK") == 1)
    results["JY22_fit_ok_interior"] = results["JY22_fit_ok"] & (flag >= 0) & ((flag & 3) == 0)
    return results


def model_counts(states, bins, domain):
    out = {}
    for k, value in states.items():
        recorded = states[k.split("_")[0] + "_recorded"] & domain
        selected = value & domain
        if (selected & ~recorded).any():
            raise ValueError(f"Selected a missing model code in {k}")
        item = incidence(selected, bins, domain)
        item.update(recorded_pixels=int(recorded.sum()), percent_of_recorded=percent(selected.sum(), recorded.sum()))
        out[k] = item
    return out
