"""Two-diagram MAUVE selections, preserving the v7.6.8 legacy QC comparisons."""

from dataclasses import dataclass

import numpy as np


BPT_LINES = ("HA6562", "HB4861", "NII6583", "OIII5006", "SII6716", "SII6730")
BPT_POSITIONS = ("CENTRE", "LEFT", "RIGHT", "DOWN", "UP", "STABLE")
BPT_CODES = tuple(f"{line}_BPT_{pos}" for line in ("NII", "SII") for pos in BPT_POSITIONS)
BPT_MASKS = ("BPT_CASES", "NII_BPT_PAIR")


@dataclass(frozen=True)
class LineQuality:
    good: np.ndarray
    bad: np.ndarray
    detected: np.ndarray
    failed: np.ndarray
    unusable: np.ndarray


@dataclass(frozen=True)
class Regions:
    masks: dict[str, np.ndarray]
    classes: dict[str, np.ndarray]
    quality: dict[str, LineQuality]
    ha_sfr_input: np.ndarray
    diagnostics: dict[str, np.ndarray]


def footprint(bins, mask_column):
    """Return the two survey footprints separately, retaining bin zero."""
    bins, mask = np.asarray(bins), np.asarray(mask_column)
    if (bins.ndim != 2 or mask.shape != (bins.size,) or not np.isin(mask, (0, 1)).all()):
        raise ValueError("Expected a binary MASKFILE row per pixel of the 2D grid")
    ids = bins[np.isfinite(bins)]
    if np.any(ids != np.floor(ids)) or np.isinf(bins).any():
        raise ValueError("Invalid spatial BINID")
    return {"KEEP": mask.reshape(bins.shape, order="C") == 0,
            "VALID_BIN": np.isfinite(bins) & (bins >= 0)}


def _pair(values, shape):
    flux, error = (np.asarray(x, dtype=np.float64) for x in values)
    if flux.ndim != 2 or flux.shape != shape or error.shape != shape:
        raise ValueError("Expected fluxes and errors on one 2D grid")
    return flux, error


def line_quality(flux, error, *, cut=3., noise=20.):
    """Raw comparisons used in BPT cases and stricter line-detection states.

    A NaN can satisfy neither comparison. Positive flux over zero error can
    satisfy the old S/N cut, yet has no usable uncertainty for detection.
    """
    flux, error = _pair((flux, error), np.shape(flux))
    if not (np.isfinite(cut) and cut >= 0 and np.isfinite(noise) and noise >= 0):
        raise ValueError("Invalid detection thresholds")
    with np.errstate(divide="ignore", invalid="ignore"):
        sn = flux / error
        good = (sn >= cut) & (flux >= noise)
        bad = (sn < cut) | (flux < noise)
    usable = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    return LineQuality(good, bad, usable & good, usable & ~good, ~usable)


def _log_ratio(numerator, denominator):
    a, da = numerator
    b, db = denominator
    return np.log10(a / b), (1 / np.log(10.)) * np.sqrt((da / a)**2 + (db / b)**2)


def _nii(x, y):
    k03 = 0.61 / (x - 0.05) + 1.30
    k01 = 0.61 / (x - 0.47) + 1.19
    return np.select([(x < 0.05) & (y < k03) & (y < k01),
                      (x < 0.47) & (y >= k03) & (y < k01),
                      (x >= 0.47) | (y >= k01)], [1, 2, 3], default=0)


def _sii(x, y):
    k01 = 0.72 / (x - 0.32) + 1.30
    k06 = 1.89 * x + 0.76
    other = ((x < 0.32) & (y >= k01)) | (x >= 0.32)
    return np.select([(x < 0.32) & (y < k01), other & (y < k06), other & (y >= k06)],
                     [1, 2, 3], default=0)


def _diagram(classifier, horizontal, vertical, detected, name, diagnostics):
    """Return centre, common offset class, grouped stability and independent BPT codes."""
    x, dx = horizontal
    y, dy = vertical
    centre = classifier(x, y)
    offsets = np.stack([classifier(x - dx, y), classifier(x + dx, y),
                        classifier(x, y - dy), classifier(x, y + dy)])
    stable = np.where((offsets == offsets[0]).all(axis=0), offsets[0], 0)
    # Keep geometry before the independent detection and finite-error tests.
    for pos, values in zip(BPT_POSITIONS, (centre, *offsets, stable), strict=True):
        diagnostics[f"{name}_BPT_{pos}"] = values.astype(np.int16)
    pair = ((offsets == 1) | (offsets == 2)).all(axis=0)
    valid = detected & np.isfinite([x, dx, y, dy]).all(axis=0)
    code = np.where(valid, np.where(stable == centre, centre, 0), -1).astype(np.int16)
    return centre, stable, pair, code


def scheme1_domain(cases, nii_centre, nii_stable, nii_pair, sii_centre, sii_stable):
    """Scheme 1 requires the Balmer case gate and a class at both centres."""
    return (cases & (nii_pair | (nii_stable == 3)) & (nii_centre > 0)
            & (sii_stable > 0) & (sii_centre > 0))


def scheme2_domain(nii_centre, nii_stable, nii_pair, sii_stable):
    """The scheme 2 classified domain can include Balmer non-detections."""
    nii_sf = (nii_centre == 1) | (nii_centre == 2)
    return ((nii_pair & nii_sf) | (nii_stable == 3)) & (sii_stable > 0)


def sfr_upper(sfr_ha, hii):
    """Flag every finite Hα SFR outside scheme 2 HII for upper-limit treatment."""
    return np.isfinite(sfr_ha) & ~hii


def _bpt_axes(corr, ratio_errors, floor_errors, detected):
    """Unmasked geometry used by the two region schemes, including weak lines."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        doublet = (corr["SII6716"][0] + corr["SII6730"][0],
                   np.sqrt(corr["SII6716"][1]**2 + corr["SII6730"][1]**2))
        y = _log_ratio(corr["OIII5006"], corr["HB4861"])
        xn = _log_ratio(corr["NII6583"], corr["HA6562"])
        xs = _log_ratio(doublet, corr["HA6562"])
        if ratio_errors is not None:
            use = ratio_errors.active
            xn[1][use] = ratio_errors.nii
            xs[1][use] = ratio_errors.sii
            y[1][use] = ratio_errors.oiii
        if floor_errors is not None:
            if detected is None:
                raise ValueError("BPT floor errors require individual line detections")
            use = floor_errors.active
            ha, hb, n, o, s1, s2 = (detected[j] for j in BPT_LINES)
            if use.shape != ha.shape or np.any(use & ~(ha & hb)):
                raise ValueError("Invalid Balmer detections for BPT floor errors")
            if ratio_errors is not None and np.any(use & ratio_errors.active):
                raise ValueError("Overlapping positive and zero reddening BPT selections")
            # A weak line can still enter HII or HII+COMP. Preserve the
            # historical offset for an axis without a detected measurement.
            for axis, err, required in ((xn, floor_errors.nii, n[use]),
                                        (xs, floor_errors.sii, s1[use] & s2[use]),
                                        (y, floor_errors.oiii, o[use])):
                if (err.shape != required.shape or not np.array_equal(np.isnan(err), ~required)
                        or not np.isfinite(err[required]).all() or np.any(err < 0.)):
                    raise ValueError("Inconsistent BPT floor errors and line detections")
                axis[1][use] = np.where(required, err, axis[1][use])
    return xn, xs, y


def measured_bpt_ratios(corrected, detected, *, ratio_errors=None, floor_errors=None):
    """Return log ratio and error in dex for NII/Hα, SII/Hα and OIII/Hβ.

    A missing line masks only the corresponding numerical measurement.
    Do not use these detection-selected values for the region geometry.
    """
    shape = detected["HA6562"].shape
    corr = {key: _pair(corrected[key], shape) for key in BPT_LINES}
    axes = _bpt_axes(corr, ratio_errors, floor_errors, detected)
    ha, hb, n, o, s1, s2 = (detected[j] for j in BPT_LINES)

    def measured(axis, use):
        value, error = axis
        valid = use & np.isfinite(value) & np.isfinite(error)
        return np.where(valid, value, np.nan), np.where(valid, error, np.nan)

    return measured(axes[0], ha & n), measured(axes[1], ha & s1 & s2), measured(axes[2], hb & o)


def bpt_selections(corrected, good, bad, *, ratio_errors=None, floor_errors=None, detected=None):
    """Shared BPT calculation for measured lines and saved, full-precision pairs."""
    shape = good["HA6562"].shape
    corr = {key: _pair(corrected[key], shape) for key in BPT_LINES}
    balmer = good["HA6562"] & good["HB4861"]
    # The four legacy cases explicitly test good and bad for NII and OIII.
    # For SII the two alternatives exhaust all pixels, even missing samples.
    cases = balmer & (good["NII6583"] | bad["NII6583"]) & (good["OIII5006"] | bad["OIII5006"])
    diagnostics = {"BPT_CASES": cases}
    for errors in (ratio_errors, floor_errors):
        if errors is not None and (errors.active.shape != shape or np.any(errors.active & ~balmer)):
            raise ValueError("BPT ratio errors require a matching Balmer selection")
    # Earlier schemas test GOOD, which can include zero fit errors.
    gates = good if detected is None else detected
    ha, hb, n2, o3, s1, s2 = (gates[key] for key in BPT_LINES)
    xn, xs, y = _bpt_axes(corr, ratio_errors, floor_errors, detected)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        n, ns, pair, nii = _diagram(_nii, xn, y, ha & hb & n2 & o3, "NII", diagnostics)
        s, ss, _, sii = _diagram(_sii, xs, y, ha & hb & s1 & s2 & o3, "SII", diagnostics)
    diagnostics["NII_BPT_PAIR"] = pair

    nii_sf = (n == 1) | (n == 2)
    classified1 = scheme1_domain(cases, n, ns, pair, s, ss)
    sf = classified1 & nii_sf & (s == 1)
    # Scheme 2 uses offset stability directly for the classified domain.
    # Only its HII subset requires the Balmer and non-Balmer case gate.
    classified2 = scheme2_domain(n, ns, pair, ss)
    hii = cases & pair & (n == 1) & (ss == 1)
    masks = dict(BALMER=balmer, SF=sf, HII=hii, NONSF=classified1 & ~sf,
                 NONHII=classified2 & ~hii, UNCLASSIFIED1=balmer & ~classified1,
                 UNCLASSIFIED2=balmer & ~classified2)
    return masks, {"NII_BPT": nii, "SII_BPT": sii}, diagnostics


def select_regions(raw, corrected, *, cut=3., noise=20., ratio_errors=None, floor_errors=None):
    """Classify aligned line pairs after spatial bin collapse and footprint masking.

    Both inputs map each BPT line to (flux, uncertainty). Pass the diagnostic
    corrected lines before any Hα substitution. Only BPTMODE=both is supported.
    """
    shape = np.shape(raw["HA6562"][0])
    raw = {key: _pair(raw[key], shape) for key in BPT_LINES}
    qc = {key: line_quality(*pair, cut=cut, noise=noise) for key, pair in raw.items()}
    good = {key: flags.good for key, flags in qc.items()}
    bad = {key: flags.bad for key, flags in qc.items()}
    detected = None if floor_errors is None else {key: flags.detected for key, flags in qc.items()}
    masks, classes, diagnostics = bpt_selections(corrected, good, bad, ratio_errors=ratio_errors,
                                               floor_errors=floor_errors, detected=detected)
    balmer = masks["BALMER"]
    use = np.where(balmer, np.asarray(corrected["HA6562"][0], dtype=np.float64),
                   np.maximum(noise, raw["HA6562"][0]))
    masks.update(UPPER=bad["HA6562"] | (good["HA6562"] & bad["HB4861"]),
                 SUBSTITUTED=~balmer & np.isfinite(use))
    return Regions(masks, classes, qc, use, diagnostics)


def surface_density(sfr_ha, *, area_kpc2, inclination_factor):
    """Convert per-pixel SFR to linear surface density in M_sun/yr/kpc²."""
    if not (np.isfinite(area_kpc2) and area_kpc2 > 0 and 0 < inclination_factor <= 1):
        raise ValueError("Invalid SFR geometry")
    return np.asarray(sfr_ha, dtype=np.float64) / area_kpc2 * inclination_factor
