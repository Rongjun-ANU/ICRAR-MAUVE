"""Sparse BPT offsets in the gas manifest, ordered by detected pixels per axis."""

import numpy as np

from ..nebular.bpt import RatioErrors
from ..regions import BPT_LINES


KEY = "bpt_floor_errors_dex"
AXES = ("nii", "sii", "oiii")


def encode(errors):
    """Save only measured float64 widths. The line flags supply their positions."""
    payload = {}
    for name in AXES:
        values = getattr(errors, name)
        if (values.shape != (np.count_nonzero(errors.active),) or np.isinf(values).any()
                or np.any(values < 0.)):
            raise ValueError(f"Invalid BPT floor errors for {name}")
        payload[name] = values[np.isfinite(values)].tolist()
    return payload


def decode(metadata, ebv, detected):
    """Restore NaNs by applying each numerator's own raw detection mask."""
    payload = metadata.get(KEY) if isinstance(metadata, dict) else None
    if not isinstance(payload, dict) or set(payload) != set(AXES):
        raise ValueError(f"Expected three BPT error lists in {KEY}")
    ha, hb, n, o, s1, s2 = (detected[j] for j in BPT_LINES)
    active = (ebv == 0.) & ha & hb

    def restore(name, selected):
        saved = payload[name]
        if (not isinstance(saved, list) or len(saved) != np.count_nonzero(selected)
                or any(type(x) not in (float, int) for x in saved)):
            raise ValueError(f"Invalid BPT floor error list for {name}")
        try:
            values = np.asarray(saved, dtype=np.float64)
        except OverflowError as exc:
            raise ValueError(f"Invalid BPT floor errors for {name}") from exc
        if not np.isfinite(values).all() or np.any(values < 0.):
            raise ValueError(f"Invalid BPT floor errors for {name}")
        full = np.full(selected.shape, np.nan)
        full[selected] = values
        return full

    return RatioErrors(active, restore("nii", n[active]), restore("sii", s1[active] & s2[active]),
                       restore("oiii", o[active]))
