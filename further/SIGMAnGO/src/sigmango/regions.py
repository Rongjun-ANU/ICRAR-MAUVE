"""Two-diagram MAUVE selections, preserving the v7.6.8 legacy QC comparisons."""

from dataclasses import dataclass

import numpy as np


BPT_LINES = ("HA6562", "HB4861", "NII6583", "OIII5006", "SII6716", "SII6730")
BPT_POSITIONS = ("CENTRE", "LEFT", "RIGHT", "DOWN", "UP", "STABLE")
BPT_CODES = tuple(f"{line}_BPT_{pos}" for line in ("NII", "SII") for pos in BPT_POSITIONS)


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


def select_regions(raw, corrected, *, cut=3., noise=20.):
    """Classify aligned line pairs after spatial bin collapse and footprint masking.

    Both inputs map each BPT line to (flux, uncertainty). Pass the diagnostic
    corrected lines before any Hα substitution. Only BPTMODE=both is supported.
    """
    shape = np.shape(raw["HA6562"][0])
    raw = {key: _pair(raw[key], shape) for key in BPT_LINES}
    corr = {key: _pair(corrected[key], shape) for key in BPT_LINES}
    qc = {key: line_quality(*pair, cut=cut, noise=noise) for key, pair in raw.items()}
    ha, hb, n2, o3, s1, s2 = (qc[key] for key in BPT_LINES)
    balmer = ha.good & hb.good
    # The four legacy cases explicitly test good and bad for NII and OIII.
    # For SII the two alternatives exhaust all pixels, even missing samples.
    cases = balmer & (n2.good | n2.bad) & (o3.good | o3.bad)
    diagnostics = {"BPT_CASES": cases}
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        doublet = (corr["SII6716"][0] + corr["SII6730"][0],
                   np.sqrt(corr["SII6716"][1]**2 + corr["SII6730"][1]**2))
        y = _log_ratio(corr["OIII5006"], corr["HB4861"])
        n, ns, pair, nii = _diagram(_nii, _log_ratio(corr["NII6583"], corr["HA6562"]),
                                    y, balmer & n2.good & o3.good, "NII", diagnostics)
        s, ss, _, sii = _diagram(_sii, _log_ratio(doublet, corr["HA6562"]),
                                y, balmer & s1.good & s2.good & o3.good, "SII", diagnostics)
    diagnostics["NII_BPT_PAIR"] = pair

    nii_sf = (n == 1) | (n == 2)
    classified1 = cases & (pair | (ns == 3)) & (n > 0) & (ss > 0) & (s > 0)
    sf = classified1 & nii_sf & (s == 1)
    # Scheme 2 uses offset stability directly for the classified domain.
    # Only its HII subset requires the Balmer and non-Balmer case gate.
    classified2 = ((pair & nii_sf) | (ns == 3)) & (ss > 0)
    hii = cases & pair & (n == 1) & (ss == 1)
    use = np.where(balmer, corr["HA6562"][0], np.maximum(noise, raw["HA6562"][0]))
    masks = dict(BALMER=balmer, SF=sf, HII=hii, NONSF=classified1 & ~sf,
                 NONHII=classified2 & ~hii, UNCLASSIFIED1=balmer & ~classified1,
                 UNCLASSIFIED2=balmer & ~classified2, UPPER=ha.bad | (ha.good & hb.bad),
                 SUBSTITUTED=~balmer & np.isfinite(use))
    return Regions(masks, {"NII_BPT": nii, "SII_BPT": sii}, qc, use, diagnostics)


def surface_density(sfr_ha, *, area_kpc2, inclination_factor):
    """Convert per-pixel SFR to linear surface density in M_sun/yr/kpc²."""
    if not (np.isfinite(area_kpc2) and area_kpc2 > 0 and 0 < inclination_factor <= 1):
        raise ValueError("Invalid SFR geometry")
    return np.asarray(sfr_ha, dtype=np.float64) / area_kpc2 * inclination_factor
