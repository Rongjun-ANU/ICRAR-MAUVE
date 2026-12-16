"""Recover IC3392 pixel selections from the inputs used by the frozen gas driver."""

import numpy as np

from .reference_pairs import mean_per_bin


BPT_LINES = ("HA6562", "HB4861", "NII6583", "OIII5006", "SII6716", "SII6730")


def binned_values(bins, values, keep):
    # SFR+Z.py collapse_named_maps_to_spatial_bins leaves missing pixels missing.
    # The spatial exclusion is applied after averaging each raw map.
    averaged = mean_per_bin(bins, values)
    return np.where(keep & np.isfinite(values), averaged, np.nan)


def line_states(flux, error, cut, noise):
    # apply_QC and line_detection_mask use different gates on invalid inputs.
    usable = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        sn = flux / error
        good = (sn >= cut) & (flux >= noise)
        bad = (sn < cut) | (flux < noise)
    return dict(good=good, bad=bad, detected=usable & good, failed=usable & ~good,
                unusable=~usable)


def log_ratio(a, b, da, db):
    return np.log10(a / b), 1 / np.log(10) * np.sqrt((da / a)**2 + (db / b)**2)


def n2_classes(x, y):
    k03 = 0.61 / (x - 0.05) + 1.30
    k01 = 0.61 / (x - 0.47) + 1.19
    return ((y < k03) & (y < k01) & (x < 0.05),
            (y >= k03) & (y < k01) & (x < 0.47),
            (y >= k01) | (x >= 0.47))


def s2_classes(x, y):
    k01 = 0.72 / (x - 0.32) + 1.30
    k06 = 1.89 * x + 0.76
    other = ((y >= k01) & (x < 0.32)) | (x >= 0.32)
    return (y < k01) & (x < 0.32), other & (y < k06), other & (y >= k06)


def diagram(classify, x, dx, y, dy, full):
    """Test the centre and four axis offsets. Exact classes require full detections."""
    centre = classify(x, y)
    offsets = np.array([classify(x - dx, y), classify(x + dx, y),
                        classify(x, y - dy), classify(x, y + dy)])
    stable = offsets.all(axis=0)
    valid = full & np.isfinite(x) & np.isfinite(dx) & np.isfinite(y) & np.isfinite(dy)
    codes = np.where(valid, 0, -1).astype(np.int16)
    for i, group in enumerate(centre):
        codes[valid & group & stable[i]] = i + 1
    return centre, offsets, stable, codes


def regions(states, flux, error):
    """Replay both choices of choose_BPT('both') without using regional map support."""
    good = {k: v["good"] for k, v in states.items()}
    bad = {k: v["bad"] for k, v in states.items()}
    balmer = good["HA6562"] & good["HB4861"]
    o3 = good["OIII5006"]
    n2 = good["NII6583"]
    s2 = good["SII6716"] & good["SII6730"]
    ha, hb = flux["HA6562"], flux["HB4861"]
    with np.errstate(divide="ignore", invalid="ignore"):
        x, dx = log_ratio(flux["NII6583"], ha, error["NII6583"], error["HA6562"])
        sx, dsx = log_ratio(flux["SII6716"] + flux["SII6730"], ha,
                            np.sqrt(error["SII6716"]**2 + error["SII6730"]**2), error["HA6562"])
        y, dy = log_ratio(flux["OIII5006"], hb, error["OIII5006"], error["HB4861"])
        n, offsets, ns, nii = diagram(n2_classes, x, dx, y, dy, balmer & n2 & o3)
        s, _, ss, sii = diagram(s2_classes, sx, dsx, y, dy, balmer & s2 & o3)

    # In the four detection cases, S2 uses the complement of the doublet
    # detection. N2 and O3 require explicit good or bad comparisons.
    s_cases = balmer & (o3 | bad["OIII5006"])
    n_cases = s_cases & (n2 | bad["NII6583"])
    stable_pair = (offsets[:, 0] | offsets[:, 1]).all(axis=0)
    n_class1 = stable_pair | ns[2]
    s_class = ss.any(axis=0)
    sf = n_cases & n_class1 & (n[0] | n[1]) & s_class & s[0]
    classified1 = n_cases & n_class1 & (n[0] | n[1] | n[2]) & s_class & (s[0] | s[1] | s[2])
    hii = n_cases & stable_pair & n[0] & ss[0]
    # SFR+Z.py uses the classification-2 stability masks directly for this pair.
    classified2 = ((stable_pair & (n[0] | n[1])) | ns[2]) & s_class
    masks = dict(BALMER=balmer, HII=hii, SF=sf, NONHII=classified2 & ~hii,
                 NONSF=classified1 & ~sf, UNCLASSIFIED1=balmer & ~classified1,
                 UNCLASSIFIED2=balmer & ~classified2,
                 UPPER=bad["HA6562"] | (good["HA6562"] & bad["HB4861"]))
    return masks, dict(NII_BPT=nii, SII_BPT=sii)
