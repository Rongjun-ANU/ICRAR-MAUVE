"""Use the same validated line and BPT decisions in fresh and archive builds."""

import numpy as np

from ..io.development import gas_layers
from .bpt import floor_errors, positive_errors


def classify(bins, keep, raw, corrected, settings, *, ebv):
    """Return the selections and classes, SFR-only input and sampled BPT errors."""
    if keep.shape != bins.shape or keep.dtype != bool:
        raise ValueError("Expected an aligned Boolean keep mask")
    errors = positive_errors(corrected, ebv, settings.rv, raw=raw)
    zero = floor_errors(raw, ebv, settings)
    layers, chosen = gas_layers(bins, (~keep).astype(np.uint8).ravel(), raw, corrected,
                                cut=settings.cut, noise=settings.noise, include_classes=True,
                                ratio_errors=errors, floor_errors=zero)
    return layers, chosen, zero
