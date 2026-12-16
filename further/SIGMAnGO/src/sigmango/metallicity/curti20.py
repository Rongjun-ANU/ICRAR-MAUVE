"""Curti et al. (2020), MNRAS 491, 944. MAUVE branch and combination rules.

The two O3S2 denominator conventions are explicit so that the original
SFR+Z calculation can be checked separately. No BPT selection enters a fit.
"""

from dataclasses import dataclass

import numpy as np

from .strong_lines import in_range


# Ascending powers in x = 12 + log10(O/H) - 8.69, then the adopted scatter in dex.
CALIBRATIONS = {
    "O3N2": ((.281, -4.765, -2.268), .09),
    "O3S2": ((.191, -4.292, -2.538, .053, .332), .11),
    "RS32": ((-.054, -2.546, -1.970, .082, .222), .08),
    "R3": ((-.277, -3.549, -3.593, -.981), .07),
    "N2": ((-.489, 1.513, -2.554, -5.293, -2.867), .10),
    "S2": ((-.442, -.360, -6.271, -8.339, -3.559), .06),
}
METHODS = tuple(CALIBRATIONS)
X_RANGE = (-.7, .3)
ZERO = 8.69
O3S2_BALMER = "HA6562"


def recipe():
    return dict(id="MAUVE-C20-HA-1", reference="10.1093/mnras/stz2910",
                methods=list(METHODS), o3s2_denominator=O3S2_BALMER, zero=ZERO,
                coefficients={k: list(c) for k, (c, _) in CALIBRATIONS.items()},
                scatter_dex={k: s for k, (_, s) in CALIBRATIONS.items()},
                x_range=list(X_RANGE), prior="D16 within [7.63, 9.23], otherwise 8.69",
                errors="independent corrected line errors, no covariance",
                combination="inverse variance, formal error plus weighted RMS in quadrature")


def _roots(coefficients, y):
    """Match the original root order, including the nearly-real fallback."""
    c0, c1, c2, *higher = coefficients
    if not higher:
        disc = c1**2 - 4 * c2 * (c0 - y)
        if disc < 0:
            return np.empty(0)
        real = np.array([(-c1 + np.sqrt(disc)) / (2*c2), (-c1 - np.sqrt(disc)) / (2*c2)])
    else:
        roots = np.roots([*reversed(coefficients[1:]), c0 - y])
        imag = np.abs(roots.imag)
        real = roots.real[imag <= 1.e-8]
        if not real.size and imag.size and np.min(imag) <= 1.e-6:
            real = roots.real[[np.argmin(imag)]]
    return real[in_range(real, *X_RANGE)]


def solve(name, y, d16):
    """Solve each distinct log ratio once, then select a branch per spaxel."""
    coeffs, _ = CALIBRATIONS[name]
    y = np.asarray(y, float)
    prior = np.asarray(d16, float)
    if prior.ndim and prior.shape != y.shape:
        raise ValueError("D16 prior and C20 ratio shapes differ")
    target = np.where(in_range(prior, 7.63, 9.23), prior - ZERO, 0.)
    valid = np.isfinite(y)
    levels, inverse = np.unique(y[valid], return_inverse=True)
    candidates = np.full((levels.size, len(coeffs)-1), np.inf)
    for row, level in zip(candidates, levels):
        allowed = _roots(coeffs, level)
        row[:len(allowed)] = allowed
    count = np.full(y.shape, -1, np.int16)
    count[valid] = np.isfinite(candidates).sum(axis=1)[inverse]
    # Equal distances use the solver's first root, as in SFR+Z.
    distances = candidates[inverse] - np.broadcast_to(target, y.shape)[valid, None]
    selected = candidates[inverse, np.argmin(np.abs(distances), axis=1)]
    x = np.full(y.shape, np.nan)
    x[valid] = np.where(np.isfinite(selected), selected, np.nan)
    return x, count


@dataclass(frozen=True)
class Combination:
    value: np.ndarray
    error: np.ndarray
    formal: np.ndarray
    scatter: np.ndarray
    fractions: np.ndarray
    count: np.ndarray
    dominant: np.ndarray


def combine(values, errors):
    """First axis follows METHODS. A missing contributor has weight zero."""
    values, errors = np.asarray(values, float), np.asarray(errors, float)
    if values.shape != errors.shape or not values.ndim or not values.shape[0]:
        raise ValueError("Expected matching C20 values and errors along a method axis")
    good = np.isfinite(values) & np.isfinite(errors) & (errors > 0.)
    weights = np.divide(1., errors**2, out=np.zeros_like(errors), where=good)
    total = weights.sum(axis=0)
    valid = total > 0.
    count = good.sum(axis=0).astype(np.int16)
    dominant = np.where(valid, np.argmax(weights, axis=0), -1).astype(np.int16)
    fractions = np.divide(weights, total, out=np.zeros_like(weights), where=valid)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = np.sum(np.where(good, values * weights, 0.), axis=0) / total
        formal = np.where(valid, np.sqrt(1. / total), np.nan)
        residuals = np.where(good, values - mean, 0.)
        rms = np.sqrt(np.sum(weights * residuals**2, axis=0) / total)
        scatter = np.where(count == 1, 0., rms)
        error = np.sqrt(formal**2 + scatter**2)
    return Combination(mean, error, formal, scatter, fractions, count, dominant)


def _ratios(lines, balmer):
    """Yield the log ratio, its error and the required individual lines."""
    ha, hb, o, n, s1, s2 = ("HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730")
    if balmer not in (ha, hb):
        raise ValueError("Unknown Balmer line for the O3S2 sulphur ratio")
    sulphur = (lines[s1][0] + lines[s2][0], np.sqrt(lines[s1][1]**2 + lines[s2][1]**2))

    def ratio(pair, denominator):
        a, da = pair
        b, db = lines[denominator]
        return a / b, np.sqrt((da / a)**2 + (db / b)**2)

    k = 1. / np.log(10.)
    r, dr = ratio(lines[o], hb)
    t, dt = ratio(lines[n], ha)
    s, ds = ratio(sulphur, ha)
    u, du = (s, ds) if balmer == ha else ratio(sulphur, hb)
    yield "O3N2", np.log10(r / t), np.sqrt((k*dr)**2 + (k*dt)**2), (o, hb, n, ha)
    yield "O3S2", np.log10(r / u), np.sqrt((k*dr)**2 + (k*du)**2), (o, hb, s1, s2, balmer)
    # RS32 adds linear ratios, so propagate the two absolute errors before taking log10.
    absolute = np.sqrt((np.abs(r)*dr)**2 + (np.abs(s)*ds)**2)
    yield "RS32", np.log10(r + s), k * (absolute / (r + s)), (o, hb, s1, s2, ha)
    yield "R3", np.log10(r), k*dr, (o, hb)
    yield "N2", np.log10(t), k*dt, (n, ha)
    yield "S2", np.log10(s), ds / np.log(10.), (s1, s2, ha)


def _slope(coeffs, x):
    slope = coeffs[1] + 2*coeffs[2]*x
    if len(coeffs) >= 4:
        slope += 3*coeffs[3]*x**2
    if len(coeffs) == 5:
        slope += 4*coeffs[4]*x**3
    return np.abs(slope)


def _uncertainty(x, dy, coeffs, floor, strict, valid):
    """Preserve scalar powers and the operation order of the reference solver.

    A vector power can round differently from a NumPy scalar power. Reuse a
    calculation only when both the selected root and input error coincide.
    """
    pairs = np.column_stack((x[valid], dy[valid]))
    unique, inverse = np.unique(pairs, return_inverse=True, axis=0)
    sigma = np.full(len(unique), np.nan)
    invertible = np.zeros(len(unique), bool)
    for i, (root, error) in enumerate(unique):
        slope = _slope(coeffs, root)
        if slope > 0:
            invertible[i] = True
            propagated = (1. / slope) * error if strict else error / slope
            sigma[i] = np.sqrt(propagated**2 + floor**2)
    result = np.full(x.shape, np.nan)
    result[valid] = np.where(np.isfinite(sigma), sigma, np.nan)[inverse]
    if not strict:
        selected = np.zeros_like(valid)
        selected[valid] = invertible[inverse]
        valid = selected
    return result, valid


def calculate(corrected, d16, *, o3s2_balmer=O3S2_BALMER):
    """Calculate full numerical maps, legacy acceptance, and combination diagnostics."""
    shape = np.shape(corrected["HA6562"][0])
    lines = {k: tuple(np.asarray(a, float) for a in corrected[k])
             for k in ("HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730")}
    if len(shape) != 2 or any(a.shape != shape for pair in lines.values() for a in pair):
        raise ValueError("Expected all C20 fluxes and errors on one 2D grid")
    images = {}
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        for name, y, dy, required in _ratios(lines, o3s2_balmer):
            coeffs, floor = CALIBRATIONS[name]
            strict = name in ("R3", "N2", "S2")
            usable = np.ones(shape, bool)
            errors_ok = np.ones(shape, bool)
            for key in required:
                f, e = lines[key]
                usable &= np.isfinite(f) & (f > 0)
                errors_ok &= np.isfinite(e)
                if strict:
                    errors_ok &= e > 0
            # In the native H-alpha recipe these two methods have identical
            # input requirements. Their roots and acceptances remain separate.
            shared = o3s2_balmer == "HA6562" and name in ("O3S2", "RS32")
            if not shared or name == "O3S2":
                label = "O3S2_RS32" if shared else name
                images[f"C20_{label}_INPUT_OK"] = usable & errors_ok
            x, count = solve(name, np.where(usable, y, np.nan), d16)
            sigma, valid = _uncertainty(x, dy, coeffs, floor, strict, np.isfinite(x) & errors_ok)
            base = f"O_H_{name}_C20"
            images[base] = x + ZERO
            images[base + "_VALID"] = valid
            images[base + "_ERR"] = sigma
            images[f"C20_{name}_NROOT"] = count

    keys = ["O_H_" + k + "_C20" for k in METHODS]
    combined = combine([images[k] for k in keys], [images[k + "_ERR"] for k in keys])
    images.update(O_H_COMBINED_C20=combined.value, O_H_COMBINED_C20_ERR=combined.error,
                  O_H_COMBINED_C20_VALID=np.isfinite(combined.value),
                  COMBINED_C20_METHOD=combined.dominant, COMBINED_C20_NMETHOD=combined.count,
                  COMBINED_C20_FORMAL_ERR=combined.formal, COMBINED_C20_SCATTER=combined.scatter)
    for name, weight in zip(METHODS, combined.fractions, strict=True):
        images["C20_" + name + "_WEIGHT"] = weight
    return images
