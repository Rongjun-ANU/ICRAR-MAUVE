"""The mixed component and the two member selections are disjoint by spaxel."""

import numpy as np
import pytest

from scripts.check_pair_c20 import apertures


def test_mixed_boundary_and_disjoint_components():
    labels = np.array([[1., 0., 2., 0., np.nan]])
    bins = np.array([[1, 1, 8, 9, -1]])
    members, total, crossing = apertures(labels, bins)
    assert members == {"NGC4567": 1, "NGC4568": 2, "mixed": 0}
    assert (total, crossing) == (3, 1)
    with pytest.raises(ValueError, match="both galaxies"):
        apertures(labels, np.array([[1, 1, 1, 9, -1]]))
    with pytest.raises(ValueError, match="footprint"):
        apertures(labels, np.array([[1, 1, 3, 9, 11]]))
    with pytest.raises(ValueError, match="labels"):
        apertures(labels + 1, bins)
