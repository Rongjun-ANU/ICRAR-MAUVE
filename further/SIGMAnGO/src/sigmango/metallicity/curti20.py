"""Curti et al. (2020), MNRAS 491, 944, section 2.3 and tables 1 and 2.

solve and calculate return all mathematical solutions. report_individual applies
the individual branch rules. joint_draws fits preselected log-ratio draws
and summarize_joint applies the median boundary rule. joint_and_weighted_images
assembles the seven combined maps with separate contributor counts.
The v1 paths reproduce the existing scalar products. No BPT selection enters a fit.
"""

from dataclasses import dataclass

import numpy as np

from .strong_lines import FINAL_RANGE, in_range, restore_root_endpoints
from ..config import GasSettings
from ..coverage import WAVELENGTHS
from ..nebular.extinction import calzetti
from ..regions import BPT_LINES, line_quality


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
ABUNDANCE_KEYS = tuple(f"O_H_{method}_C20" for method in METHODS)
Z_RANGE = (7.6, 8.9)
ZERO = 8.69  # Origin of the published polynomials.
X_RANGE = (-1.09, .21)
LEGACY_X_RANGE = (-.7, .3)
O3S2_BALMER = "HA6562"
# Table 2 log-ratio RMS for the Table 3 combinations available without blue [O II].
LOG_RATIO_RMS = {"R3": .09, "N2": .16, "S2": .11, "O3N2": .21, "O3S2": .17}
R3_MAX_LOG_RATIO = .5
S2_MIN_DELTA_CHI2 = 2. * np.log(10.)
S2_MAX_CHI2 = 4.


@dataclass(frozen=True)
class Solutions:
    """Distinct 12+log10(O/H) candidates in increasing order on the first axis.

    Count is -1 for an unavailable log ratio, 0 for no in-range solution.
    Unused entries are NaN. Ordering conveys no preference.
    """

    abundances: np.ndarray
    count: np.ndarray


def _turns(polynomial):
    lo, hi = X_RANGE
    return sorted(r.real for r in polynomial.deriv().roots() if np.isreal(r) and lo < r.real < hi)


def _invert_segment(polynomial, a, b, levels):
    """Return Z for in-range log ratios on one monotonic x interval."""
    ya, yb = polynomial(a), polynomial(b)
    at_a = np.isclose(levels, ya, rtol=0., atol=1.e-14)
    at_b = np.isclose(levels, yb, rtol=0., atol=1.e-14)
    interior = ~(at_a | at_b)
    targets = levels[interior]
    z = np.empty_like(levels)
    if targets.size:
        left, right = np.full(targets.shape, a), np.full(targets.shape, b)
        for _ in range(54):
            mid = (left + right) / 2.
            move_left = (polynomial(mid) < targets) == (ya < yb)
            left = np.where(move_left, mid, left)
            right = np.where(move_left, right, mid)
        z[interior] = ZERO + (left + right) / 2.
    z[at_a] = Z_RANGE[0] if a == X_RANGE[0] else ZERO + a
    z[at_b] = Z_RANGE[1] if b == X_RANGE[1] else ZERO + b
    return z


def solve(name, log_ratio):
    """Invert a single diagnostic on the published interval without a prior."""
    y = np.asarray(log_ratio, float)
    finite = np.isfinite(y)
    levels, inverse = np.unique(y[finite], return_inverse=True)
    polynomial = np.polynomial.Polynomial(CALIBRATIONS[name][0])
    lo, hi = X_RANGE
    bounds = [lo, *_turns(polynomial), hi]
    # Each of the six calibrations has at most one turning point in range.
    roots = np.full((2, levels.size), np.nan)
    counts = np.zeros(levels.size, np.int16)
    for i, (a, b) in enumerate(zip(bounds, bounds[1:])):
        ya, yb = polynomial(a), polynomial(b)
        # A ratio evaluated at a boundary can differ by roundoff after taking
        # the logarithm. Count a shared turning point only on the first piece.
        at_a = np.isclose(levels, ya, rtol=0., atol=1.e-14)
        at_b = np.isclose(levels, yb, rtol=0., atol=1.e-14)
        use = ((min(ya, yb) < levels) & (levels < max(ya, yb))) | at_a | at_b
        if i:
            use &= ~at_a
        if not use.any():
            continue
        roots[counts[use], use] = _invert_segment(polynomial, a, b, levels[use])
        counts[use] += 1
    abundances = np.full((2, *y.shape), np.nan)
    abundances[:, finite] = roots[:, inverse]
    count = np.full(y.shape, -1, np.int16)
    count[finite] = counts[inverse]
    return Solutions(abundances, count)


def recipe_v1():
    """Provenance for the existing scalar MAUVE-C20-HA-1 products only."""
    return dict(id="MAUVE-C20-HA-1", reference="10.1093/mnras/stz2910",
                methods=list(METHODS), o3s2_denominator=O3S2_BALMER, zero=ZERO,
                coefficients={k: list(c) for k, (c, _) in CALIBRATIONS.items()},
                scatter_dex={k: s for k, (_, s) in CALIBRATIONS.items()},
                x_range=list(LEGACY_X_RANGE), prior="D16 within [7.63, 9.23], otherwise 8.69",
                errors="independent corrected line errors, no covariance",
                combination="inverse-variance mean, sqrt(1/sum(weights)) and weighted RMS in quadrature")


def _roots_v1(coefficients, y):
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
    return real[in_range(real, *LEGACY_X_RANGE)]


def _solve_v1(name, y, d16):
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
        allowed = _roots_v1(coeffs, level)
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
    inverse_variance_error: np.ndarray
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
        inverse_variance_error = np.where(valid, np.sqrt(1. / total), np.nan)
        residuals = np.where(good, values - mean, 0.)
        rms = np.sqrt(np.sum(weights * residuals**2, axis=0) / total)
        scatter = np.where(count == 1, 0., rms)
        error = np.sqrt(inverse_variance_error**2 + scatter**2)
    return Combination(mean, error, inverse_variance_error, scatter, fractions, count, dominant)


def combined_images(images):
    """Use the six full-precision pairs in calibration order, before regional cuts."""
    combined = combine([images[k] for k in ABUNDANCE_KEYS], [images[k + "_ERR"] for k in ABUNDANCE_KEYS])
    result = dict(O_H_COMBINED_C20=combined.value, O_H_COMBINED_C20_ERR=combined.error,
                  O_H_COMBINED_C20_VALID=np.isfinite(combined.value),
                  COMBINED_C20_METHOD=combined.dominant, COMBINED_C20_NMETHOD=combined.count,
                  COMBINED_C20_IVAR_ERR=combined.inverse_variance_error, COMBINED_C20_SCATTER=combined.scatter)
    for name, weight in zip(METHODS, combined.fractions, strict=True):
        result[f"C20_{name}_WEIGHT"] = weight
    return result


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


def _inputs(corrected, o3s2_balmer):
    """Share the corrected line ratios and input checks across both recipes."""
    shape = np.shape(corrected["HA6562"][0])
    lines = {k: tuple(np.asarray(a, float) for a in corrected[k]) for k in BPT_LINES}
    if (len(shape) != 2 or any(len(pair) != 2 for pair in lines.values())
            or any(a.shape != shape for pair in lines.values() for a in pair)):
        raise ValueError("Expected all C20 fluxes and errors on one 2D grid")
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        for name, y, dy, required in _ratios(lines, o3s2_balmer):
            strict = name in ("R3", "N2", "S2")
            usable = np.ones(shape, bool)
            errors_ok = np.ones(shape, bool)
            for key in required:
                f, e = lines[key]
                usable &= np.isfinite(f) & (f > 0)
                errors_ok &= np.isfinite(e)
                if strict:
                    errors_ok &= e > 0
            yield name, np.where(usable, y, np.nan), dy, strict, usable, errors_ok, required


def calculate(corrected):
    """Return each diagnostic's candidate abundances from the corrected lines.

    Count roots from the measured line ratio alone. Decisions about missing
    errors, confidence intervals, scalar maps and joint fits are separate.
    """
    return {name: solve(name, y) for name, y, *_ in _inputs(corrected, O3S2_BALMER)}


@dataclass(frozen=True)
class Individual:
    """Keep all roots and, for S2, the lower and upper branch minima."""

    solutions: Solutions
    value: np.ndarray
    error: np.ndarray
    branch_chi2: np.ndarray | None = None


def _ratio_errors(raw, corrected, balmer, settings):
    """Log-ratio errors and Cov(log S2, log R3) from independent raw line errors.

    Differentiate the resolved attenuation correction on its active piece.
    Treat the detection gate and a zero decrement correction as fixed.
    """
    ha, hb, o, n, s1, s2 = "HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730"
    k = {key: calzetti(WAVELENGTHS[key], settings.rv) for key in BPT_LINES}
    dk = k[hb] - k[ha]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        sigma = {}
        for key in BPT_LINES:
            flux, error = raw[key]
            valid = np.isfinite(flux) & (flux > 0.) & np.isfinite(error) & (error > 0.)
            sigma[key] = np.where(valid, (error / flux) / np.log(10.), np.nan)
        decrement = raw[ha][0] / raw[hb][0]
        active = balmer & (decrement > settings.intrinsic)
        # A supplied BALMER detection needs its actual observed decrement.
        # A missing raw pair cannot establish that the floor applies.
        missing = balmer & ~(np.isfinite(decrement) & (decrement > 0.))

        def balmer_terms(numerator_k, denominator):
            # Signed contributions from the same two raw measurements,
            # including the direct denominator before forming any variances.
            q = (numerator_k - k[denominator]) / dk
            a = np.where(active, q * sigma[ha], 0.)
            b = np.where(active, -q * sigma[hb], 0.)
            a[missing] = b[missing] = np.nan
            if denominator == ha:
                a -= sigma[ha]
            else:
                b -= sigma[hb]
            return a, b

        # A log derivative of a sum uses the *corrected* fractional fluxes.
        sulphur = corrected[s1][0] + corrected[s2][0]
        w1, w2 = corrected[s1][0] / sulphur, corrected[s2][0] / sulphur
        ra, rb = balmer_terms(k[o], hb)
        na, nb = balmer_terms(k[n], ha)
        sa, sb = balmer_terms(w1*k[s1] + w2*k[s2], ha)
        vr = sigma[o]**2 + ra**2 + rb**2
        vn = sigma[n]**2 + na**2 + nb**2
        vs = (w1*sigma[s1])**2 + (w2*sigma[s2])**2 + sa**2 + sb**2
        cov_rn = ra*na + rb*nb
        cov_rs = ra*sa + rb*sb
        r = corrected[o][0] / corrected[hb][0]
        s = sulphur / corrected[ha][0]
        wr, ws = r / (r+s), s / (r+s)
        errors = dict(O3N2=np.sqrt(vr + vn - 2*cov_rn),
                      O3S2=np.sqrt(vr + vs - 2*cov_rs),
                      RS32=np.sqrt(wr**2*vr + ws**2*vs + 2*wr*ws*cov_rs),
                      R3=np.sqrt(vr), N2=np.sqrt(vn), S2=np.sqrt(vs))
    return errors, cov_rs


def _s2_minima(s, ds, r, dr, covariance):
    """Global minima on both closed S2 branches for aligned log ratios."""
    samples, inverse = np.unique(np.column_stack((s, ds, r, dr, covariance)), axis=0, return_inverse=True)
    s, ds, r, dr, covariance = samples.T
    se, re = np.hypot(ds, LOG_RATIO_RMS["S2"]), np.hypot(dr, LOG_RATIO_RMS["R3"])
    # Only the measurement errors share the Balmer correction. The two
    # calibration RMS terms enter the diagonal of the total covariance.
    rho = (covariance / se) / re
    norm = 1. / (1. - rho**2)
    ps, pr = (np.polynomial.Polynomial(CALIBRATIONS[k][0]) for k in ("S2", "R3"))
    left, right = X_RANGE
    turn, = _turns(ps)

    def score(x):
        u, v = (ps(x) - s) / se, (pr(x) - r) / re
        return u**2 + norm * (v - rho*u)**2

    # The two closed intervals share the turnover. Either minimum may
    # occur at a boundary or at any real zero of the score derivative.
    at_turn = score(turn)
    lower = np.minimum(score(left), at_turn)
    upper = np.minimum(score(right), at_turn)
    # Coefficients in ascending powers of x of (1/2) d(chi²)/dx.
    # Build all rows at once and solve once per distinct spectrum.
    grad = np.zeros((len(samples), 2 * ps.degree()))
    cross = -(rho / se) / re * norm
    for p, observed, slope, weight in (
            (ps, s, ps.deriv(), norm / se**2), (pr, r, pr.deriv(), norm / re**2),
            (ps, s, pr.deriv(), cross), (pr, r, ps.deriv(), cross)):
        product = (p * slope).coef
        grad[:, :len(product)] += weight[:, None] * product
        grad[:, :len(slope.coef)] -= (observed * weight)[:, None] * slope.coef
    stationary = np.full((grad.shape[1] - 1, len(samples)), np.nan)
    for i, coefficients in enumerate(grad):
        roots = np.polynomial.polynomial.polyroots(coefficients)
        real = roots.real[np.isreal(roots)]
        stationary[:len(real), i] = real
    for x in stationary:
        inside = (left <= x) & (x <= right)
        q = score(np.where(inside, x, turn))
        lower = np.where(inside & (x <= turn), np.minimum(lower, q), lower)
        upper = np.where(inside & (x >= turn), np.minimum(upper, q), upper)
    return np.stack((lower, upper))[:, inverse]


def _s2_winners(chi2):
    """Require both an adequate absolute fit and a 10-to-1 peak likelihood ratio."""
    return ((chi2 <= S2_MAX_CHI2) & (chi2[::-1] - chi2 >= S2_MIN_DELTA_CHI2)
            & np.isfinite(chi2).all(axis=0))


def _excursion_error(name, y, dy, value):
    """Symmetric error about the selected root, including abundance scatter once."""
    coefficients, scatter = CALIBRATIONS[name]
    p = np.polynomial.Polynomial(coefficients)
    bounds = [X_RANGE[0], *_turns(p), X_RANGE[1]]
    excursion = np.full_like(value, np.nan)
    for a, b in zip(bounds, bounds[1:]):
        zlo = Z_RANGE[0] if a == X_RANGE[0] else ZERO + a
        zhi = Z_RANGE[1] if b == X_RANGE[1] else ZERO + b
        chosen = (value >= zlo) & (value <= zhi)
        if not chosen.any():
            continue
        # Intersect the measurement interval with the reachable ratios.
        # Never clip an invalid central measurement into the calibration.
        ymin, ymax = sorted((p(a), p(b)))
        if name == "R3":
            ymax = min(ymax, R3_MAX_LOG_RATIO)
        centre, sigma = y[chosen], dy[chosen]
        edges = np.stack((np.maximum(centre - sigma, ymin), np.minimum(centre + sigma, ymax)))
        levels, inverse = np.unique(edges, return_inverse=True)
        limits = _invert_segment(p, a, b, levels)[inverse.reshape(edges.shape)]
        distance = np.max(np.abs(limits - value[chosen]), axis=0)
        # At a shared turnover both segments touch the same unique root.
        excursion[chosen] = np.fmax(excursion[chosen], distance)
    return np.hypot(excursion, scatter)


def _report_individual(corrected, masks, methods, raw, settings):
    first = next((corrected[k] for k in BPT_LINES if k in corrected), None)
    if first is None:
        raise ValueError("Expected at least one corrected C20 line pair")
    shape = np.shape(first[0])
    if len(shape) != 2:
        raise ValueError("Expected C20 images on a 2D grid")
    missing = np.broadcast_to(np.nan, shape)

    def aligned(pairs):
        result = {}
        for key in BPT_LINES:
            pair = tuple(np.asarray(a, float) for a in pairs.get(key, (missing, missing)))
            if len(pair) != 2 or any(a.shape != shape for a in pair):
                raise ValueError(f"Expected aligned C20 flux and error for {key}")
            result[key] = pair
        return result

    lines, raw = aligned(corrected), aligned(raw)
    balmer = masks.get("BALMER")
    if balmer is None:
        good = [line_quality(*raw[k], cut=settings.cut, noise=settings.noise).good
                for k in ("HA6562", "HB4861")]
        balmer = good[0] & good[1]
    if balmer.dtype != bool or balmer.shape != shape:
        raise ValueError("Expected aligned Boolean BALMER mask")
    errors, cov_rs = _ratio_errors(raw, lines, balmer, settings)
    ratios = {}
    for name, y, _, _, usable, _, required in _inputs(lines, O3S2_BALMER):
        if name not in methods and name != "R3":
            continue
        dy = errors[name]
        ok = usable & np.isfinite(y) & np.isfinite(dy) & (dy > 0.)
        for key in required:
            detected = masks.get(key + "_DETECTED")
            if detected is None:
                ok[:] = False
            elif detected.dtype != bool or detected.shape != shape:
                raise ValueError(f"Expected aligned Boolean detection mask for {key}")
            else:
                ok &= detected
        # The plateau exclusion applies to R3 itself and its use in S2.
        # Other calibrations containing [O III] have their own domains.
        if name == "R3":
            ok &= y <= R3_MAX_LOG_RATIO
        ratios[name] = y, dy, ok

    reports = {}
    for name in methods:
        y, dy, ok = ratios[name]
        solutions = solve(name, y)
        value = np.where(ok & (solutions.count == 1), solutions.abundances[0], np.nan)
        two = ok & (solutions.count == 2)
        chi2 = None
        if name == "O3N2":
            value[two] = solutions.abundances[1, two]
        elif name == "N2":
            value[two] = solutions.abundances[0, two]
        elif name == "S2":
            r, dr, r3_ok = ratios["R3"]
            use = two & r3_ok & np.isfinite(cov_rs)
            chi2 = np.full_like(solutions.abundances, np.nan)
            if use.any():
                chi2[:, use] = _s2_minima(y[use], dy[use], r[use], dr[use], cov_rs[use])
                for win, root in zip(_s2_winners(chi2), solutions.abundances, strict=True):
                    value[win] = root[win]
        # Select on the full calibration first. Never switch branches to pass
        # the reporting cut, or truncate the uncertainty at that cut.
        restore_root_endpoints(value)
        value[~in_range(value, *FINAL_RANGE)] = np.nan
        reports[name] = Individual(solutions, value, _excursion_error(name, y, dy, value), chi2)
    return reports


def report_individual(corrected, masks, *, raw, settings=GasSettings()):
    """Return six resolved Individual results in METHODS order.

    Pass matching corrected and raw (flux, error) images, detection masks
    and the settings used for the correction. Use corrected fluxes for
    ratios and independent raw errors for the full propagation.
    """
    return _report_individual(corrected, masks, METHODS, raw, settings)


def report_n2_s2(corrected, masks, *, raw, settings=GasSettings()):
    """Return just the N2 and S2 entries of report_individual."""
    return _report_individual(corrected, masks, ("N2", "S2"), raw, settings)


def joint_draws(methods, log_ratio_draws, measurement_covariance, *, rng):
    """Return one best-fitting Z per Monte Carlo realisation of a single spectrum.

    Columns follow methods. Each row already includes a raw flux draw and
    its shared reddening correction. Supply the nominal measurement covariance
    in dex² in the same order, excluding calibration scatter. Use an independent
    NumPy generator for the calibration residuals. Nonfinite rows return NaN.
    """
    methods = tuple(methods)
    n = len(methods)
    if n < 2 or len(set(methods)) != n or any(k not in LOG_RATIO_RMS for k in methods):
        raise ValueError("Expected distinct joint C20 diagnostics")
    y = np.asarray(log_ratio_draws, dtype=float)
    if y.ndim != 2 or y.shape[1] != n:
        raise ValueError("Expected one log-ratio column per diagnostic")
    cov = np.asarray(measurement_covariance, dtype=float)
    if (cov.shape != (n, n) or not np.all(np.isfinite(cov))
            or not np.allclose(cov, cov.T, rtol=1.e-12, atol=1.e-15)
            or np.linalg.eigvalsh(cov).min() < -1.e-14):
        raise ValueError("Expected a symmetric positive semidefinite measurement covariance")

    rms = np.array([LOG_RATIO_RMS[k] for k in methods])
    precision = np.linalg.inv(cov + np.diag(rms**2))
    # Shifting the observed log ratio down by the residual shifts the
    # entire forward curve up by the same amount, for every trial Z.
    shifted = y - rng.normal(size=y.shape) * rms
    valid = np.isfinite(shifted).all(axis=1)
    result = np.full(len(y), np.nan)
    if not valid.any():
        return result
    targets = shifted[valid]

    # Half the derivative of chi² is p'(x)ᵀ W p(x) - p'(x)ᵀ W targets.
    # The leading coefficient is shared by all draws, so only the last
    # column of the polynomial companion matrix changes between them.
    poly = np.polynomial.polynomial
    coefficients = [CALIBRATIONS[k][0] for k in methods]
    degree = max(map(len, coefficients)) - 1
    p = np.zeros((degree + 1, n))
    for i, co in enumerate(coefficients):
        p[:len(co), i] = co
    slope = np.einsum("ki,ij->kj", poly.polyder(p), precision)
    fixed = sum(np.convolve(a, b) for a, b in zip(slope.T, p.T, strict=True))
    companion = poly.polycompanion(fixed)
    matrices = np.broadcast_to(companion, (len(targets), *companion.shape)).copy()
    matrices[:, :degree, -1] += np.einsum("ni,ki->nk", targets, slope) / fixed[-1]
    roots = np.linalg.eigvals(matrices)
    lo, hi = X_RANGE
    inside = (np.abs(roots.imag) < 1.e-8) & (roots.real >= lo) & (roots.real <= hi)
    # Check both calibration boundaries and all interior extrema, including
    # competing branches. An out-of-range root adds no new candidate.
    x = np.column_stack((np.full(len(targets), lo), np.full(len(targets), hi),
                         np.where(inside, roots.real, lo)))
    residual = np.moveaxis(poly.polyval(x, p), 0, -1) - targets[:, None, :]
    chi2 = np.einsum("nki,ij,nkj->nk", residual, precision, residual)
    result[valid] = ZERO + x[np.arange(len(targets)), chi2.argmin(axis=1)]
    return result


@dataclass(frozen=True)
class JointSummary:
    """Raw percentiles and endpoint counts alongside the reported value and error."""

    p16: float
    median: float
    p84: float
    n_valid: int
    n_lower: int
    n_upper: int

    @property
    def value(self) -> float:
        """Check the interior median against the final cut, leaving tails intact."""
        lo, hi = Z_RANGE
        return self.median if lo < self.median < hi and in_range(self.median, *FINAL_RANGE) else np.nan

    @property
    def raw_error(self) -> float:
        """Larger excursion in dex. The draws already include calibration scatter."""
        return max(self.median - self.p16, self.p84 - self.median)

    @property
    def error(self) -> float:
        """Apply the same reporting decision to both members of the pair."""
        return self.raw_error if np.isfinite(self.value) else np.nan


def summarize_joint(draws) -> JointSummary:
    """Include all finite joint_draws in percentiles before checking the median."""
    z = np.asarray(draws, dtype=float)
    if z.ndim != 1:
        raise ValueError("Expected one vector of joint abundance draws")
    z = z[np.isfinite(z)]
    if not z.size:
        return JointSummary(np.nan, np.nan, np.nan, 0, 0, 0)
    lo, hi = Z_RANGE
    if np.any((z < lo) | (z > hi)):
        raise ValueError("Joint abundance draws outside the C20 calibration range")
    p16, median, p84 = np.percentile(z, (16, 50, 84), method="linear")
    return JointSummary(float(p16), float(median), float(p84), z.size,
                        np.count_nonzero(z == lo), np.count_nonzero(z == hi))


def joint_images(fit_value, fit_error, *, used, individual):
    """Assemble the joint maps after choosing the final diagnostics per pixel.

    Supply the reported multi-ratio fit and a Boolean mask per diagnostic
    actually used, including any explicit single-diagnostic replacements.
    For those replacements copy the pair from report_individual. A failed
    multi-ratio fit never selects a replacement just because it failed.
    """
    value = np.array(fit_value, dtype=float, copy=True)
    error = np.array(fit_error, dtype=float, copy=True)
    if value.ndim != 2 or error.shape != value.shape:
        raise ValueError("Expected aligned joint C20 value and error images")
    count = np.zeros(value.shape, dtype=np.int16)
    for name, mask in used.items():
        if (name not in LOG_RATIO_RMS or not isinstance(mask, np.ndarray)
                or mask.shape != value.shape or mask.dtype != bool):
            raise ValueError(f"Expected an aligned Boolean joint diagnostic mask for {name}")
        count += mask

    lo, hi = Z_RANGE
    valid = ((count >= 2) & (value > lo) & (value < hi)
             & np.isfinite(error) & (error >= 0.))
    for name, mask in used.items():
        single = (count == 1) & mask
        if not single.any():
            continue
        source = individual[name]
        if source.value.shape != value.shape or source.error.shape != value.shape:
            raise ValueError(f"Expected aligned individual C20 images for {name}")
        value[single] = source.value[single]
        error[single] = source.error[single]
        valid[single] = ((value[single] >= lo) & (value[single] <= hi)
                         & np.isfinite(error[single]) & (error[single] > 0.))

    valid &= in_range(value, *FINAL_RANGE)
    value[~valid] = error[~valid] = np.nan
    count[~valid] = 0
    return dict(O_H_COMBINED_C20=value, O_H_COMBINED_C20_ERR=error,
                COMBINED_C20_NMETHOD=count)


def joint_and_weighted_images(fit_value, fit_error, *, used, individual):
    """Build the seven revised C20 maps from final ratio masks and six reports.

    Only the joint estimator uses the supplied ratio masks. The weighted
    mean uses all accepted individual pairs, including composite diagnostics.
    """
    images = joint_images(fit_value, fit_error, used=used, individual=individual)
    shape = images["O_H_COMBINED_C20"].shape
    reports = [individual[name] for name in METHODS]
    if any(r.value.shape != shape or r.error.shape != shape for r in reports):
        raise ValueError("Expected all six individual C20 pairs on the joint grid")
    values = [np.where(in_range(r.value, *FINAL_RANGE), r.value, np.nan) for r in reports]
    weighted = combine(values, [r.error for r in reports])
    # Positive weights keep the mean inside the accepted interval up to roundoff.
    restore_root_endpoints(weighted.value)
    images.update(O_H_COMBINED_C20_WEIGHTED=weighted.value,
                  O_H_COMBINED_C20_WEIGHTED_ERR=weighted.error,
                  COMBINED_C20_WEIGHTED_NMETHOD=weighted.count,
                  COMBINED_C20_WEIGHTED_SCATTER=weighted.scatter)
    return images


def individual_v1(corrected, d16, *, o3s2_balmer=O3S2_BALMER, quality_only=False):
    """Evaluate the original individual recipe, optionally retaining only its checks."""
    images = {}
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        for name, y, dy, strict, usable, errors_ok, _ in _inputs(corrected, o3s2_balmer):
            coeffs, floor = CALIBRATIONS[name]
            # In the native H-alpha recipe these two methods have identical
            # input requirements. Their roots and acceptances remain separate.
            shared = o3s2_balmer == "HA6562" and name in ("O3S2", "RS32")
            if not shared or name == "O3S2":
                label = "O3S2_RS32" if shared else name
                images[f"C20_{label}_INPUT_OK"] = usable & errors_ok
            x, count = _solve_v1(name, y, d16)
            sigma, valid = _uncertainty(x, dy, coeffs, floor, strict, np.isfinite(x) & errors_ok)
            base = f"O_H_{name}_C20"
            if not quality_only:
                images[base] = x + ZERO
            images[base + "_VALID"] = valid
            if not quality_only:
                images[base + "_ERR"] = sigma
            images[f"C20_{name}_NROOT"] = count
    return images


def calculate_v1(corrected, d16, *, o3s2_balmer=O3S2_BALMER):
    """Reproduce the earlier scalar FITS and catalogue recipes."""
    images = individual_v1(corrected, d16, o3s2_balmer=o3s2_balmer)
    images.update(combined_images(images))
    return images
