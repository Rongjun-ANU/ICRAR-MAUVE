"""Integrated strong lines for D10. The inputs are spatial-bin means after masking."""

from dataclasses import dataclass

import numpy as np

from sigmango.config import GasSettings
from sigmango.metallicity import curti20, strong_lines as optical
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.extinction import correct_lines

from . import catalogue_tables as ct


@dataclass
class Spectrum:
    raw: dict
    corrected: dict
    masks: dict
    used: np.ndarray
    state: str
    decrement: float | None = None
    ebv: float | None = None
    ebv_error: float | None = None


def _finite(x):
    return float(x) if x is not None and np.isfinite(x) else None


def summed_spectrum(raw, settings=GasSettings()):
    """Use the full 2D reduction order, with an independent footprint for each sum."""
    if not set(LINE_NAMES) <= raw.keys():
        raise ValueError("Missing native line for the six-line total")
    shape = np.shape(raw[LINE_NAMES[0]][0])
    used = np.zeros(shape, bool)
    sums, masks = {}, {}
    for name in LINE_NAMES:
        f, e = (np.asarray(x, dtype=np.float64) for x in raw[name])
        if len(shape) != 2 or f.shape != shape or e.shape != shape or np.isinf(f).any() or np.isinf(e).any():
            raise ValueError(f"Expected aligned finite or NaN inputs for {name}")
        fm, em = np.isfinite(f), np.isfinite(e)
        masks[name] = fm, em
        used |= fm
        # Avoid giving np.nansum's empty zero the status of a measurement.
        sums[name] = (_finite(np.nansum(f)) if fm.any() else None,
                      _finite(np.sqrt(np.nansum(e**2))) if em.any() else None)
    absent = dict.fromkeys(LINE_NAMES, (None, None))
    if not used.any():
        return Spectrum(sums, absent, masks, used, "empty")
    ha, hb = sums["HA6562"][0], sums["HB4861"][0]
    if ha is None or hb is None or min(ha, hb) <= 0:
        return Spectrum(sums, absent, masks, used, "invalid_balmer")
    # No velocity substitution. A legitimate decrement below the floor still
    # carries an uncertainty derived from the measured Balmer pair.
    pairs = {k: tuple(np.float64(np.nan if v is None else v) for v in pair) for k, pair in sums.items()}
    ebv, err, corr = correct_lines(pairs, np.asarray(np.nan), settings)
    decrement = _finite(max(ha / hb, settings.intrinsic))
    corrected = {k: tuple(_finite(x) for x in pair) for k, pair in corr.items()}
    if (decrement is None or not np.isfinite(ebv)
            or any(sums[k][0] is not None and corrected[k][0] is None for k in sums)):
        return Spectrum(sums, absent, masks, used, "invalid_corrected", decrement)
    return Spectrum(sums, corrected, masks, used, "ready", decrement, float(ebv), _finite(err))


def _fit(value, *, status=None, **diagnostics):
    value = _finite(value)
    if value is None:
        diagnostics["status"] = status or "no_solution"
    return dict(values=dict(o_h=value), diagnostics=diagnostics)


def _classical(lines):
    # Reproduce the original aperture recipe, including its M13 and PP04 indices.
    maps, flags = optical.abundances(lines, legacy_m13=True, legacy_pp04=True, apply_final_cut=False)
    results = {}
    for key, result in maps.items():
        tag = key.removeprefix("O_H_")
        # The integrated catalogue uses the method ID PG16 for the S calibration.
        method = "PG16" if tag == "PG16_SCAL" else tag.replace("_", "-")
        needed = ct.SPEC["strong_lines"][method]
        missing = [k for k in needed if not np.isfinite(lines[k][0].item())]
        signs = [k for k in LINE_NAMES if k in needed and lines[k][0].item() <= 0]
        status = "no_flux" if missing else "no_solution"
        value = result.item()
        # Totals omit resolved abundance windows and detection thresholds.
        # Only N06 requires positive N and S. The summed Balmer pair passed earlier.
        if tag == "N2S2_N06" and not flags[tag + "_INPUT_OK"].item():
            value = None
        if tag in optical.RANGES and not flags[tag + "_IN_RANGE"].item():
            if np.isfinite(value):
                status = "out_of_range"
            value = None
        results[method] = _fit(value, status=status, nonpositive=signs)
    return results


def _curti(lines, d16):
    # All allowed roots lie at 7.99–8.99. Projecting a finite prior to the
    # enclosing 7.63–9.23 interval preserves its nearest root, including for
    # the priors which the spatial solver would otherwise replace with 8.69.
    target = np.clip(d16, 7.63, 9.23) if d16 is not None else curti20.ZERO
    images = curti20.calculate_v1(lines, target, o3s2_balmer="HB4861")
    results = {}
    for tag in curti20.METHODS:
        name = tag + "-C20"
        key = "O_H_" + tag + "_C20"
        valid = images[key + "_VALID"].item()
        value = images[key].item() if valid else None
        error = _finite(images[key + "_ERR"].item()) if valid else None
        required = list(ct.SPEC["strong_lines"][name])
        if tag not in ("N2", "S2"):
            required.append("HB4861")
        if tag not in ("O3S2", "R3"):
            required.append("HA6562")
        reason = "no_solution"
        if any(not np.isfinite(lines[k][0].item()) for k in required):
            reason = "no_flux"
        elif any(not np.isfinite(lines[k][1].item()) for k in required):
            reason = "no_error"
        item = _fit(value, status=reason, n_roots=images["C20_" + tag + "_NROOT"].item(), prior_d16=d16,
                    input_ok=images["C20_" + tag + "_INPUT_OK"].item())
        item["values"]["o_h_err"] = error
        results[name] = item
    combined = _fit(images["O_H_COMBINED_C20"].item(), formal_error=_finite(images["COMBINED_C20_IVAR_ERR"].item()),
                    scatter=_finite(images["COMBINED_C20_SCATTER"].item()))
    combined["values"].update(o_h_err=_finite(images["O_H_COMBINED_C20_ERR"].item()),
                              n_methods=images["COMBINED_C20_NMETHOD"].item(),
                              dominant=images["COMBINED_C20_METHOD"].item())
    results["Combined-C20"] = combined
    return results


def strong_lines(spec):
    """Return all 14 original total diagnostics, including explicit failed results."""
    if spec.state != "ready":
        results = {}
        for name in [*ct.SPEC["strong_lines"], "Combined-C20"]:
            results[name] = _fit(None, status=spec.state)
            if name.endswith("-C20"):
                results[name]["values"]["o_h_err"] = None
        empty = spec.state == "empty"
        results["Combined-C20"]["values"].update(n_methods=None if empty else 0, dominant=None if empty else -1)
        return results
    lines = {key: tuple(np.array([[x]], float) for x in pair) for key, pair in spec.corrected.items()}
    results = _classical(lines)
    results.update(_curti(lines, results["D16"]["values"]["o_h"]))
    return results
