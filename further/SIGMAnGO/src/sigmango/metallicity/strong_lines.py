"""Seven optical strong-line diagnostics in the units 12 + log10(O/H).

Keep the numerical solutions for internal calculations. The resolved FITS
writer applies each diagnostic's acceptance test before storing the map.
"""

import numpy as np


# Marino et al. (2013), equations 2 and 4. Limits apply to the log indices.
M13_RANGES = {"O3N2_M13": (-1.1, 1.7), "N2_M13": (-1.6, -.2)}
# Pettini & Pagel (2004), equations 3 and 2 (cubic N2).
PP04_RANGES = {"O3N2_PP04": (-1., 1.9), "N2_PP04": (-2.5, -.3)}
RANGES = {**M13_RANGES, **PP04_RANGES}
# Resolved reporting policy, independent of the earlier per-method defaults.
FINAL_RANGE = (7.63, 9.23)
LEGACY_RANGE = (7.63, 9.23)
# SIGMAnGO adopts the approximate D16 Fig. 3 grid for the fifth-order fit.
D16_RANGE = (7.76, 9.24)
# Approximate T_e span of the S-calibration sample in PG16 Fig. 3b1.
PG16_SCAL_RANGE = (7.12, 8.72)
# Nagao et al. (2006), section 3 and Table 5. Both abundance limits are open.
N06_RANGE = (7.05, 9.25)
N06_COEFFICIENTS = (-.25214, .74100, .58181, .17963)
ABUNDANCE_KEYS = tuple("O_H_" + name for name in ("D16", "PG16_SCAL", "N2S2_N06", *RANGES))
QUALITY_KEYS = frozenset({
    "PG16_UPPER", "PG16_LOWER", "PG16_LOG_INF", "N2S2_N06_INPUT_OK",
    *(key + "_VALID" for key in ABUNDANCE_KEYS),
    *(name + suffix for name in RANGES for suffix in ("_INPUT_OK", "_IN_RANGE")),
})


def in_range(x, low, high, *, strict=False):
    good = np.isfinite(x) & ((x < high) if strict else (x <= high))
    if low is not None:
        good &= (x > low) if strict else (x >= low)
    return good


def restore_root_endpoints(values):
    """Remove inversion roundoff at an inclusive reporting limit, in place."""
    for endpoint in FINAL_RANGE:
        values[np.isclose(values, endpoint, rtol=0., atol=1.e-14)] = endpoint


def _n06(ratio):
    """Solve each distinct ratio once using the original first-real-root convention."""
    finite = np.isfinite(ratio)
    result = np.full(ratio.shape, np.nan)
    levels, inverse = np.unique(ratio[finite], return_inverse=True)
    solutions = np.full(len(levels), np.nan)
    c0, c1, c2, c3 = N06_COEFFICIENTS
    for i, level in enumerate(levels):
        roots = np.roots([c3, c2, c1, c0 - level])
        real = roots[np.isreal(roots)].real
        if real.size:
            solutions[i] = real[0] + 8.69
    result[finite] = solutions[inverse]
    return result


def _n06_log_ratio(abundance):
    x = abundance - 8.69
    c0, c1, c2, c3 = N06_COEFFICIENTS
    return c0 + c1 * x + c2 * x**2 + c3 * x**3


def _pg16_scal(y, s, o, hb):
    s2 = s / hb
    r3 = 1.33 * o / hb
    x, z = np.log10(r3 / s2), np.log10(s2)
    out = np.full(y.shape, np.nan)
    for select, coeffs in ((y >= -.6, (8.424, .030, .751, -.349, .182, .508)),
                           (y < -.6, (8.072, .789, .726, 1.069, -.170, .022))):
        a, b, c, d, e, f = coeffs
        out[select] = (a + b * x[select] + c * y[select]
                       + (d + e * x[select] + f * y[select]) * z[select])
    return out


def _indices(fluxes):
    n, ha, hb, o = (fluxes[k] for k in ("NII6583", "HA6562", "HB4861", "OIII5006"))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return np.log10(n / ha), np.log10((o / hb) / (n / ha)), np.log10(1.34 * n / hb)


def _d16(n2s2, n2):
    y = n2s2 + .264 * n2
    return 8.77 + y + .45 * (y + .3)**5


def unmasked_d16(fluxes):
    """Reproduce the pre-selection input to the original spatial C20 solver."""
    n = fluxes["NII6583"]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        n2s2 = np.log10(n / (fluxes["SII6716"] + fluxes["SII6730"]))
        result = _d16(n2s2, np.log10(n / fluxes["HA6562"]))
    return np.where(np.isfinite(result), result, np.nan)


def abundances(corrected, *, legacy_m13=False, legacy_pp04=False, apply_final_cut=True):
    """Return full maps and separate branch, diagnostic range and validity images."""
    fluxes = {k: pair[0] for k, pair in corrected.items()}
    n2, o3n2, pg_n2 = _indices(fluxes)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        s = fluxes["SII6716"] + fluxes["SII6730"]
        n2s2 = np.log10(fluxes["NII6583"] / s)
        pg = _pg16_scal(pg_n2, s, fluxes["OIII5006"], fluxes["HB4861"])
        values = dict(D16=_d16(n2s2, n2), PG16_SCAL=pg, N2S2_N06=_n06(n2s2),
                      O3N2_M13=8.533 - .214 * o3n2, N2_M13=8.743 + .462 * n2,
                      O3N2_PP04=8.73 - .32 * o3n2,
                      N2_PP04=9.37 + 2.03 * n2 + 1.26 * n2**2 + .32 * n2**3)
    maps = {"O_H_" + k: np.where(np.isfinite(v), v, np.nan) for k, v in values.items()}
    if apply_final_cut:
        restore_root_endpoints(maps["O_H_N2S2_N06"])
    return maps, _quality(fluxes, maps, n2, o3n2, pg_n2, D16_RANGE, PG16_SCAL_RANGE,
                          legacy_m13=legacy_m13, legacy_pp04=legacy_pp04, apply_final_cut=apply_final_cut)


def recover_quality(fluxes, maps, *, d16_range=D16_RANGE, pg16_range=PG16_SCAL_RANGE,
                    legacy_n06=False, legacy_m13=False, legacy_pp04=False, apply_final_cut=True):
    """Recover all 19 checks from corrected fluxes and the seven accepted maps."""
    return _quality(fluxes, maps, *_indices(fluxes), d16_range, pg16_range,
                    legacy_n06=legacy_n06, legacy_m13=legacy_m13, legacy_pp04=legacy_pp04,
                    apply_final_cut=apply_final_cut)


def _quality(fluxes, maps, n2, o3n2, pg_n2, d16_range, pg16_range, *, apply_final_cut,
             legacy_n06=False, legacy_m13=False, legacy_pp04=False):
    n, ha, hb, o, s1, s2 = (fluxes[k] for k in
                             ("NII6583", "HA6562", "HB4861", "OIII5006", "SII6716", "SII6730"))
    nitrogen = np.isfinite(n) & (n > 0)
    positive = nitrogen & np.isfinite(ha) & (ha > 0)
    # The original branch comparisons include infinities, e.g. for zero Hβ.
    masks = dict(PG16_UPPER=np.isfinite(pg_n2) & (pg_n2 >= -.6),
                 PG16_LOWER=np.isfinite(pg_n2) & (pg_n2 < -.6),
                 PG16_LOG_INF=np.isposinf(pg_n2).astype(np.int16) - np.isneginf(pg_n2).astype(np.int16))
    intervals = {"D16": d16_range, "PG16_SCAL": pg16_range}
    for key in ABUNDANCE_KEYS:
        name, result = key.removeprefix("O_H_"), maps[key]
        if name == "N2S2_N06":
            sulphur = np.isfinite(s1) & np.isfinite(s2) & (s1 > 0) & (s2 > 0)
            eligible = (positive if legacy_n06 else nitrogen) & sulphur
            masks[name + "_INPUT_OK"] = eligible
            valid = eligible & np.isfinite(result)
            if not legacy_n06:
                low, high = N06_RANGE
                valid &= (result > low) & (result < high)
                # The cubic is increasing. Check the same endpoints in ratio space
                # because numerical inversion can move an exact limit just inside.
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    log_ratio = np.log10(n / (s1 + s2))
                valid &= (log_ratio > _n06_log_ratio(low)) & (log_ratio < _n06_log_ratio(high))
        elif name in RANGES:
            use_o = name.startswith("O3")
            legacy = legacy_m13 if name in M13_RANGES else legacy_pp04
            low, high = RANGES[name]
            if legacy and name == "O3N2_PP04":
                low = None
            ratio_ok = in_range(o3n2 if use_o else n2, low, high, strict=not legacy)
            if name == "N2_PP04" and not legacy:
                # log10(10**-0.3) can round just inside the open upper limit.
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    ratio_ok &= n / ha < 10.**high
            masks[name + "_IN_RANGE"] = ratio_ok
            eligible = positive & ratio_ok
            if use_o:
                eligible &= np.isfinite(o) & np.isfinite(hb) & (o > 0) & (hb > 0)
            masks[name + "_INPUT_OK"] = eligible
            # M13 and PP04 define their domains in the measured indices.
            valid = eligible & (in_range(result, *LEGACY_RANGE) if legacy else np.isfinite(result))
        else:
            valid = in_range(result, *intervals[name])
        # Keep the flux, index and branch checks independent of the final cut.
        masks[key + "_VALID"] = valid & in_range(result, *FINAL_RANGE) if apply_final_cut else valid
    return masks
