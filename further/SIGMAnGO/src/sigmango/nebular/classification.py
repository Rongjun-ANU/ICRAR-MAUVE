"""Use the same validated line and BPT decisions in fresh and archive builds."""

import numpy as np

from ..io.development import gas_layers


def classify(bins, keep, raw, corrected, settings):
    """Return independent selections, signed diagnostic codes and the SFR-only input."""
    if keep.shape != bins.shape or keep.dtype != bool:
        raise ValueError("Expected an aligned Boolean keep mask")
    return gas_layers(bins, (~keep).astype(np.uint8).ravel(), raw, corrected,
                      cut=settings.cut, noise=settings.noise, include_classes=True)
