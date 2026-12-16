"""Density, temperature and oxygen branches evaluated before region cuts.

Supply aligned raw and corrected line pairs and a measured [S II] density
pair. The numerical maps retain weak inputs. VALID records the legacy raw
detection and calibration selections independently of HII and SF.
"""

from functools import cache
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

from ..coverage import NII_LINES, OII_RED, OIII_PAIR, REQUIRED
from ..io.inputs import CHECKOUT, SII_LOOKUP, require_file
from ..io.provenance import digest
from ..regions import line_quality


LOOKUP_SHA = "fff0c3c4a3c6fb1ad6683f5d985b914625ab6812124260674229c07204433ef8"
OII_WAVES = (7318.92, 7319.99, 7329.67, 7330.73)
OII_EXPRESSION = "I(5,2)+I(4,2)+I(5,3)+I(4,3)"
LEGACY_OII = "L(7318)+L(7319)+L(7329)+L(7330)"
SOLVER_FLAGS = tuple(name + "_SOLVER_FLAG" for name in
                     ("NE_SII", "TE_NII", "TE_SIII_BR24", "O_PLUS", "O_DPLUS_NII_OII7325", "O_DPLUS_BR24"))
NO_INPUT = -99


def _quadrature(*terms):
    # As in the archive, omit nonfinite error terms, with NaN for no terms.
    valid = np.zeros_like(terms[0], dtype=bool)
    total = np.zeros_like(terms[0], dtype=float)
    for term in terms:
        finite = np.isfinite(term)
        total += np.where(finite, term**2, 0.)
        valid |= finite
    return np.where(valid, np.sqrt(total), np.nan)


def _sum(pairs, lines):
    if len(lines) == 1:
        return pairs[lines[0]]
    flux, errors = zip(*(pairs[k] for k in lines), strict=True)
    return sum(flux), _quadrature(*errors)


def _ratio(numerator, denominator, scale=1.):
    a, da = numerator
    b, db = denominator
    with np.errstate(divide="ignore", invalid="ignore"):
        r = a / b
        error = np.abs(r) * np.sqrt((da / a)**2 + (db / b)**2)
    valid = (a > 0) & (b > 0) & np.isfinite(r)
    return np.where(valid, scale * r, np.nan), np.where(valid, scale * error, np.nan)


def _grid(path):
    """Use the pinned 10,000 K row, without a cache writer or interpolating in T."""
    data = require_file(path).read_bytes()
    if sha256(data).hexdigest() != LOOKUP_SHA:
        raise ValueError("Unexpected [S II] emissivity lookup")
    with np.load(BytesIO(data), allow_pickle=False) as table:
        row, = np.flatnonzero(table["temperature_grid"] == 10000.)
        return table["density_grid"], table["ratio_grid_2d"][row]


def derive_density(corrected, detected, velocity, atom, grid):
    """Invert every positive ratio. Only the historical filled map uses detections."""
    numerator, denominator = corrected["SII6716"], corrected["SII6730"]
    shape = np.shape(velocity)
    if (len(shape) != 2 or detected.dtype != bool or detected.shape != shape
            or any(np.shape(x) != shape for x in (*numerator, *denominator))):
        raise ValueError("Expected aligned [S II] pairs, detections and V_STARS2")
    ratio, error = _ratio(numerator, denominator)
    densities, ratios = grid
    order = np.argsort(ratios)
    x, y = ratios[order], densities[order]

    @cache
    def exact(value):
        try:
            return float(atom.getTemDen(value, tem=10000., wave1=6716, wave2=6731)), False
        except Exception:
            # The original method keeps a finite interpolant on scalar failure.
            return np.nan, True

    def invert(values):
        valid = np.isfinite(values) & (values > 0)
        result = np.interp(np.where(valid, values, np.nan), x, y, left=np.nan, right=20.)
        result[valid & (values >= x[-1])] = 20.
        attempt = valid & (~np.isfinite(result) | (result >= 1.e4))
        failed = np.zeros_like(attempt)
        raised = np.zeros_like(attempt)
        if attempt.any():
            distinct, back = np.unique(values[attempt], return_inverse=True)
            solutions, exceptions = zip(*(exact(v) for v in distinct), strict=True)
            solved = np.asarray(solutions)[back.ravel()]
            raised[attempt] = np.asarray(exceptions)[back.ravel()]
            ok = np.isfinite(solved) & (solved > 0)
            failed[attempt] = ~ok
            result[attempt] = np.where(ok, solved, result[attempt])
        return result, attempt, failed, raised

    ne, attempt, failed, raised = invert(ratio)
    fixed = (ratio >= atom.getLowDensRatio(wave1=6716, wave2=6731)) | (ne < 20.)
    ne[fixed] = 20.
    floor = (ratio >= x[-1]) & ~fixed
    low, _, low_failed, low_raised = invert(np.maximum(ratio - error, 1.e-30))
    high, _, high_failed, high_raised = invert(ratio + error)
    replace_low = ~np.isfinite(low) | (low < 20.)
    replace_high = ~np.isfinite(high) | (high < 20.)
    low[replace_low], high[replace_high] = 20., 20.
    # Retain the driver's endpoint convention even if the central solve failed.
    available = np.isfinite(ratio)
    # A failed exact call can retain a finite interpolant. Track replacement
    # independently of that failure, including a missing ratio uncertainty.
    flag = np.zeros(shape, np.int16)
    for bit, condition in ((1, raised), (2, low_raised), (4, high_raised),
                           (8, low_failed), (16, high_failed), (32, replace_low), (64, replace_high)):
        flag[condition] |= bit
    flag[~available | (ratio <= 0)] = NO_INPUT
    uncertainty = np.where(available, 0.5 * np.abs(high - low), np.nan)
    uncertainty[fixed] = 0.
    footprint = np.isfinite(velocity)
    filled = footprint & ~(detected & np.isfinite(ne))
    return dict(NE_SII=ne, NE_SII_ERR=uncertainty, SII_DENSITY_VALID=detected, NE_SII_SOLVER_FLAG=flag,
                NE_SII_ALL=np.where(footprint, np.where(filled, 20., ne), np.nan),
                NE_SII_FILLED=filled, NE_SII_FLOOR=floor, NE_SII_FIXED20=fixed,
                NE_SII_EXACT_HIDEN=attempt, NE_SII_EXACT_FAILED=failed,
                NE_SII_ERR_FALLBACK=available & (replace_low | replace_high),
                NE_SII_ERR_MISSING=available & ~np.isfinite(error))


def _solve(fn, *values, flag, endpoint=False):
    """Submit each distinct positive input tuple once, retaining per-pixel support."""
    valid = np.logical_and.reduce([np.isfinite(x) & (x > 0) for x in values])
    if not endpoint:
        flag[~valid] = NO_INPUT
    result = np.full(valid.shape, np.nan)
    if not valid.any():
        return result
    rows, index = np.unique(np.column_stack([x[valid] for x in values]), axis=0, return_inverse=True)
    try:
        output = np.asarray(fn(*rows.T), dtype=float).reshape(len(rows))
    except Exception:
        # PyNeb's vector routines can fail on isolated points. As in the
        # original driver, retry separately. Never suppress a broken solver.
        output = np.full(len(rows), np.nan)
        flag[valid] |= 128 if endpoint else 1
        failed = np.zeros(len(rows), bool)
        for i, row in enumerate(rows):
            try:
                output[i] = fn(*row)
            except Exception:
                failed[i] = True
        if failed.all():
            raise
        flag[valid] |= failed[index.ravel()].astype(np.int16) * (256 if endpoint else 2)
    result[valid] = output[index.ravel()]
    return result


def _temperature(t):
    return np.where(np.isfinite(t) & (t >= 1000.) & (t <= 30000.), t, np.nan)


def _propagate(fn, pairs, floors, *, flag, temperature=False):
    values = [v for v, _ in pairs]
    central = _solve(fn, *values, flag=flag)
    flag[(flag >= 0) & (~np.isfinite(central) | (central <= 0))] |= 4
    if temperature:
        flag[np.isfinite(central) & (central > 0) & ((central < 1000.) | (central > 30000.))] |= 8
        central = _temperature(central)
    valid = np.isfinite(central) & (central > 0)
    differences = []
    for i, ((x, dx), floor) in enumerate(zip(pairs, floors, strict=True)):
        args = values.copy()
        ok = valid & np.isfinite(dx)
        flag[valid & ~ok] |= 16
        args[i] = np.where(ok, np.maximum(x - dx, floor), np.nan)
        low = _solve(fn, *args, flag=flag, endpoint=True)
        args[i] = np.where(ok, x + dx, np.nan)
        high = _solve(fn, *args, flag=flag, endpoint=True)
        flag[ok & ~np.isfinite(low)] |= 32
        flag[ok & ~np.isfinite(high)] |= 64
        differences.append(0.5 * np.abs(high - low))
    return central, _quadrature(*differences)


def _inferred(pair, slope, intercept, coefficient_error, scatter):
    t, dt = pair
    value = _temperature(slope * t + intercept)
    error = np.sqrt((slope * dt)**2 + (coefficient_error * t)**2
                    + (coefficient_error * 1.e4)**2 + scatter**2)
    return value, np.where(np.isfinite(value), error, np.nan)


def derive_temperatures(coverage, raw, corrected, density, *, cut=3., noise=20., atom_factory=None,
                        legacy_oii=False, diagnostics=None):
    """Derive only covered pathways. No region selection enters the calculation."""
    shape = np.shape(density[0])

    def pair(key, data):
        values = tuple(np.asarray(x, dtype=float) for x in data)
        if len(shape) != 2 or len(values) != 2 or any(x.shape != shape for x in values):
            raise ValueError(f"Expected aligned value and error images for {key}")
        return values

    density = pair("NE_SII", density)
    needed = {line for method, lines in REQUIRED.items() if method != "NE_SII"
              and coverage.supports(method) for line in lines}
    def inputs(data):
        if "SIII9068" in needed and "SIII9069" in data:
            if "SIII9068" in data:
                raise ValueError("Ambiguous gas line SIII9068")
            data = {**data, "SIII9068": data["SIII9069"]}
        return {k: pair(k, data[k]) for k in needed}

    raw, corrected = inputs(raw), inputs(corrected)
    result = {}

    @cache
    def atom(element, stage):
        if atom_factory is None:
            from pyneb import Atom
            return Atom(element, stage)
        return atom_factory(element, stage)

    @cache
    def detected(*lines):
        mask = line_quality(*_sum(raw, lines), cut=cut, noise=noise).detected
        if diagnostics is not None and len(lines) > 1:
            label = {NII_LINES[1:]: "NII6548_6583", OIII_PAIR: "OIII4959_5007", OII_RED: "OII7325"}[lines]
            diagnostics[label + "_DETECTED"] = mask
        return mask

    @cache
    def common():
        return (detected("HB4861") & detected("HA6562") & detected("SII6716")
                & detected("SII6730") & np.isfinite(density[0]))

    def save(name, values):
        result[name], result[name + "_ERR"] = values
        return values

    def solver_flag(name):
        flag = np.zeros(shape, np.int16)
        if diagnostics is not None:
            diagnostics[name + "_SOLVER_FLAG"] = flag
        return flag

    def measure(key, element, stage, ratio, expression):
        def solve(r, n):
            return atom(element, stage).getTemDen(r, den=n, to_eval=expression)
        return save(key, _propagate(solve, (ratio, density), (1.e-30, 20.),
                                    flag=solver_flag(key), temperature=True))

    def nitrogen():
        ratio = _ratio(corrected["NII5754"], _sum(corrected, NII_LINES[1:]))
        te = measure("TE_NII", "N", 2, ratio, "L(5755)/(L(6548)+L(6584))")
        result["NII_TE_VALID"] = common() & detected("NII5754") & detected(*NII_LINES[1:])
        return te

    def sulphur():
        denominator = tuple(3.5 * x for x in corrected["SIII9068"])
        te = measure("TE_SIII_BR24", "S", 3, _ratio(corrected["SIII6312"], denominator),
                     "L(6312)/(L(9069)+2.5*L(9069))")
        result["SIII_TE_VALID"] = common() & detected("SIII6312") & detected("SIII9068")
        return te

    temperatures = coverage.evaluate({"TE_NII": nitrogen, "TE_SIII_BR24": sulphur})
    if temperatures and diagnostics is not None:
        diagnostics["COMMON_TE"] = common()

    def k25():
        t, dt = temperatures["TE_NII"]
        in_range = (t >= 8000.) & (t <= 13000.)
        if diagnostics is not None:
            diagnostics["NII_K25_IN_RANGE"] = in_range
        result["NII_K25_VALID"] = result["NII_TE_VALID"] & in_range
        z = -1.19 * (t / 1.e4) + 9.68
        err = np.sqrt((1.19 * dt / 1.e4)**2 + (0.14 * (t / 1.e4))**2 + 0.15**2)
        save("O_H_NII_K25", (z, err))

    @cache
    def ionic_ratio(lines):
        return _ratio(_sum(corrected, lines), corrected["HB4861"], 100.)

    def ion(name, stage, lines, te, expression):
        def solve(r, t, n):
            return atom("O", stage).getIonAbundance(int_ratio=r, tem=t, den=n, to_eval=expression, Hbeta=100.)
        return _propagate(solve, (ionic_ratio(lines), te, density), (1.e-30, 1000., 20.),
                          flag=solver_flag(name))

    @cache
    def oxygen_plus():
        # Integer nGIST names alias two pairs of nearest wavelengths in PyNeb.
        return ion("O_PLUS", 2, OII_RED, temperatures["TE_NII"], LEGACY_OII if legacy_oii else OII_EXPRESSION)

    def oxygen(*, direct):
        gate = result["NII_TE_VALID"] & detected(*OII_RED) & detected(*OIII_PAIR)
        if direct:
            gate &= result["SIII_TE_VALID"]
            ts = temperatures["TE_SIII_BR24"]
            label, method, chain = "BR24", "BR24_DIRECT", "BR24"
        else:
            ts = _inferred(temperatures["TE_NII"], 1.22, -2000., 0.01, 724.)
            label, method, chain = "NII_OII7325", "NII_OII7325", "NII_CHAIN"
        result[method + "_VALID"] = gate
        to = save("TE_OIII_" + chain, _inferred(ts, 0.80, 2000., 0.02, 1270.))
        a, da = save("O_PLUS_" + label, oxygen_plus())
        key = "O_DPLUS_" + label
        b, db = save(key, ion(key, 3, OIII_PAIR, to, "L(4959)+L(5007)"))
        total = a + b
        valid = np.isfinite(total) & (total > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = 12. + np.log10(total)
            error = np.sqrt(da**2 + db**2) / (np.log(10.) * total)
        save("O_H_" + method, (np.where(valid, z, np.nan),
                               np.where(valid & np.isfinite(error), error, np.nan)))

    coverage.evaluate({"NII_K25": k25, "NII_OII7325": lambda: oxygen(direct=False),
                       "BR24_DIRECT": lambda: oxygen(direct=True)})
    return result


def calculate(coverage, raw, corrected, velocity, *, cut=3., noise=20., lookup=CHECKOUT / SII_LOOKUP):
    """Build native plasma images and record only the atomic data actually used."""
    import pyneb as pn

    if not coverage.supports("NE_SII"):
        raise ValueError("Missing [S II] density inputs")
    recipe = dict(pyneb=pn.__version__, atoms={}, temperature_k=10000., floor_cm3=20.,
                  exact_threshold_cm3=1.e4, lookup=lookup.name, lookup_sha256=LOOKUP_SHA)

    @cache
    def create(element, stage):
        atom = pn.Atom(element, stage)
        ion = element + str(stage)
        levels = element.lower() + "_" + "i" * stage + "_levels.dat"
        files = (Path(atom.atomPath) / atom.atomFile, Path(atom.collPath) / atom.collFile,
                 Path(pn.__file__).parent / "atomic_data/levels" / levels)
        recipe["atoms"][ion] = {path.name: digest(path) for path in files}
        if ion == "O2":
            transitions = [tuple(atom.getTransition(w)) for w in OII_WAVES]
            if transitions != [(5, 2), (4, 2), (5, 3), (4, 3)]:
                raise ValueError("Unexpected [O II] red multiplet transitions")
            recipe.update(oii_expression=OII_EXPRESSION, oii_wavelengths=list(OII_WAVES))
        if element == "O" and "hbeta" not in recipe:
            name = pn.atomicData.getDataFile("H1", "rec")
            recipe["hbeta"] = {name: digest(Path(pn.atomicData.getDirForFile(name)) / name)}
        return atom

    sii = create("S", 2)
    grid = _grid(lookup)
    recipe.update(low_density_ratio=float(sii.getLowDensRatio(wave1=6716, wave2=6731)),
                  lookup_max_ratio=float(grid[1].max()))
    detected = [line_quality(*raw[k], cut=cut, noise=noise).detected for k in ("SII6716", "SII6730")]
    images = derive_density(corrected, detected[0] & detected[1], velocity, sii, grid)
    density = images["NE_SII"], images["NE_SII_ERR"]
    images.update(derive_temperatures(coverage, raw, corrected, density, cut=cut, noise=noise,
                                      atom_factory=create, diagnostics=images))
    return images, recipe
