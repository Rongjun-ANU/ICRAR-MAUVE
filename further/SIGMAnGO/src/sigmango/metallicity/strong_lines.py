"""Seven optical strong-line diagnostics in the units 12 + log10(O/H).

Retain the numerical result outside each calibration's legacy acceptance
window. Apply that window and the desired region only when making a view.
"""

import numpy as np


RANGES = {"O3N2_M13": (-1.1, 1.7), "N2_M13": (-1.6, -.2),
          "O3N2_PP04": (None, 1.9), "N2_PP04": (-2.5, -.3)}


def in_range(x, low, high):
    good = np.isfinite(x) & (x <= high)
    if low is not None:
        good &= x >= low
    return good


def _n06(ratio):
    """Solve each distinct ratio once using the original first-real-root convention."""
    finite = np.isfinite(ratio)
    result = np.full(ratio.shape, np.nan)
    levels, inverse = np.unique(ratio[finite], return_inverse=True)
    solutions = np.full(len(levels), np.nan)
    for i, level in enumerate(levels):
        roots = np.roots([.17963, .58181, .74100, -.25214 - level])
        real = roots[np.isreal(roots)].real
        if real.size:
            solutions[i] = real[0] + 8.69
    result[finite] = solutions[inverse]
    return result


def _pg16(n, s, o, hb):
    n2 = 1.34 * n / hb
    s2 = s / hb
    r3 = 1.33 * o / hb
    x, y, z = np.log10(r3 / s2), np.log10(n2), np.log10(s2)
    out = np.full(y.shape, np.nan)
    for select, coeffs in ((y >= -.6, (8.424, .030, .751, -.349, .182, .508)),
                           (y < -.6, (8.072, .789, .726, 1.069, -.170, .022))):
        a, b, c, d, e, f = coeffs
        out[select] = (a + b * x[select] + c * y[select]
                       + (d + e * x[select] + f * y[select]) * z[select])
    # The original literal comparisons include +/- infinity, unlike the
    # finite branch selections. In particular a zero Hb can give +inf.
    infinity = np.isposinf(y).astype(np.int16) - np.isneginf(y).astype(np.int16)
    return out, np.isfinite(y) & (y >= -.6), np.isfinite(y) & (y < -.6), infinity


def abundances(corrected):
    """Return full maps and separate branch, diagnostic range and validity images."""
    n, ha, hb, o, s1, s2 = (corrected[k][0] for k in
                             ("NII6583", "HA6562", "HB4861", "OIII5006", "SII6716", "SII6730"))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        n2 = np.log10(n / ha)
        o3n2 = np.log10((o / hb) / (n / ha))
        n2s2 = np.log10(n / (s1 + s2))
        y = n2s2 + .264 * n2
        pg, upper, lower, infinity = _pg16(n, s1 + s2, o, hb)
        values = dict(D16=8.77 + y + .45 * (y + .3)**5, PG16=pg, N2S2_N06=_n06(n2s2),
                      O3N2_M13=8.533 - .214 * o3n2, N2_M13=8.743 + .462 * n2,
                      O3N2_PP04=8.73 - .32 * o3n2,
                      N2_PP04=9.37 + 2.03 * n2 + 1.26 * n2**2 + .32 * n2**3)
    maps = {}
    positive = np.isfinite(n) & np.isfinite(ha) & (n > 0) & (ha > 0)
    masks = dict(PG16_UPPER=upper, PG16_LOWER=lower, PG16_LOG_INF=infinity)
    for name, result in values.items():
        key = "O_H_" + name
        maps[key] = np.where(np.isfinite(result), result, np.nan)
        if name == "N2S2_N06":
            eligible = positive & np.isfinite(s1) & np.isfinite(s2) & (s1 > 0) & (s2 > 0)
            masks[name + "_INPUT_OK"] = eligible
            valid = eligible & np.isfinite(result)
        else:
            valid = in_range(result, 7.63, 9.23)
            if name in RANGES:
                use_o = name.startswith("O3")
                ratio_ok = in_range(o3n2 if use_o else n2, *RANGES[name])
                masks[name + "_IN_RANGE"] = ratio_ok
                eligible = positive & ratio_ok
                if use_o:
                    eligible &= np.isfinite(o) & np.isfinite(hb) & (o > 0) & (hb > 0)
                masks[name + "_INPUT_OK"] = eligible
                valid &= eligible
        masks[key + "_VALID"] = valid
    return maps, masks
