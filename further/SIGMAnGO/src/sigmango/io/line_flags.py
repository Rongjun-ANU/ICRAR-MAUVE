"""Native per-line detection images and the original raw comparisons."""

import numpy as np

from ..coverage import WAVELENGTHS
from .development import LINE_STATES


FLAGS = frozenset(f"{line}_FLAG" for line in WAVELENGTHS)
MASKS = frozenset(f"{line}_{state.upper()}" for line in WAVELENGTHS for state in LINE_STATES)
EXCEPTIONS = "line_comparison_exceptions"


def detection_flag(detected, unusable):
    """One pre-correction detection image, also for views of earlier files."""
    flag = detected.astype(np.float32)
    flag[unusable] = np.nan
    return flag


def encode(images, lines):
    """Write only 0, 1 and NaN. Preserve raw comparisons at unusable pixels."""
    flags, exceptions = {}, {}
    for line in lines:
        names = [f"{line}_{state.upper()}" for state in LINE_STATES]
        if any(k not in images or images[k].dtype != bool for k in names):
            raise ValueError(f"Missing or non-Boolean line masks for {line}")
        good, bad = images[line + "_GOOD"], images[line + "_BAD"]
        detected, failed = images[line + "_DETECTED"], images[line + "_FAILED"]
        unusable = images[line + "_UNUSABLE"]
        if (unusable.ndim != 2 or any(images[k].shape != unusable.shape for k in names)
                or np.any(good & bad) or not np.array_equal(detected, good & ~unusable)
                or not np.array_equal(failed, bad & ~unusable)
                or not np.array_equal(detected | failed, ~unusable)):
            raise ValueError(f"Inconsistent line masks for {line}")
        flags[line + "_FLAG"] = detection_flag(detected, unusable)
        # A zero error can pass GOOD. Missing errors can still leave F below
        # the flux floor. Only these overlaps need extra information.
        for suffix, state in (("_GOOD", good), ("_BAD", bad)):
            positions = np.flatnonzero(unusable & state)
            if positions.size:
                exceptions[line + suffix] = positions.tolist()
    return flags, exceptions


def decode(images, lines, exceptions):
    """Recover all five Boolean selections without reapplying cuts to corrected fluxes."""
    masks = {}
    if not isinstance(exceptions, dict) or set(exceptions) - {
            line + suffix for line in lines for suffix in ("_GOOD", "_BAD")}:
        raise ValueError("Unexpected raw line comparison exceptions")
    for line in lines:
        flag = images[line + "_FLAG"]
        if flag.ndim != 2 or flag.dtype.name != "float32":
            raise ValueError(f"Invalid line flag type for {line}")
        detected, failed, unusable = flag == 1, flag == 0, np.isnan(flag)
        if not (detected | failed | unusable).all():
            raise ValueError(f"Invalid line flag value for {line}")
        masks[line + "_DETECTED"] = detected
        masks[line + "_FAILED"] = failed
        masks[line + "_UNUSABLE"] = unusable
        for suffix, state in (("_GOOD", detected), ("_BAD", failed)):
            name = line + suffix
            if name in exceptions:
                indices = np.asarray(exceptions[name])
                if (indices.ndim != 1 or indices.dtype.kind != "i" or np.any(indices < 0)
                        or np.any(indices >= flag.size) or np.any(np.diff(indices) <= 0)
                        or not unusable.flat[indices].all()):
                    raise ValueError(f"Invalid raw line comparison positions for {name}")
                state = state.copy()
                state.flat[indices] = True
            masks[name] = state
        if np.any(masks[line + "_GOOD"] & masks[line + "_BAD"]):
            raise ValueError(f"Conflicting raw line comparisons for {line}")
    for values in masks.values():
        values.flags.writeable = False
    return masks
