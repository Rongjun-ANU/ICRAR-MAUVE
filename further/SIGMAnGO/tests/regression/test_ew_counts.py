"""Independent counts must come from the spectral samples, including missing data."""

import numpy as np
import pytest

from scripts.check_ew_counts import recount, verify_counts


def test_windows_are_inclusive_with_distinct_velocities_and_missing_samples():
    # The first two pixels share a bin. The third has a redshifted window.
    bins = np.array([[0., 0., 42., -1., np.nan]])
    vel = np.array([[0., np.nan, 60., 0., 0.]])
    wave = np.arange(6559., 6566.)
    cube = np.ones((7, 1, 5))
    cube[1, 0, 0] = np.nan
    cube[2, 0, 1] = np.inf
    cube[3, 0, 2] = np.nan
    image, rows = recount(cube, wave, bins, vel, 0., [6560., 6562.])
    np.testing.assert_array_equal(image, [[4, 4, 1, 0, 0]])
    assert rows['bin_id'].tolist() == [0, 42]
    assert rows['pixels'].tolist() == [2, 1]
    assert rows['planes'].tolist() == [3, 2]
    assert rows['missing'].tolist() == [2, 1]


def test_multiple_wraps_and_positive_aliases():
    counts = np.array([[0, 32767, 32768, 35629, 65536, 65537, 131073]], dtype='i8')
    old = np.array([[0, 32767, -32768, -29907, 0, 1, 1]], dtype='i2')
    result = verify_counts(counts, old, counts.astype('i4'))
    assert result['exceeds_legacy_range'] == 5
    assert result['legacy_negative'] == 2
    assert result['wrapped_match']['status'] == 'exact'
    for damaged in (old.copy(), counts.copy()):
        damaged[0, 3] += 1
        with pytest.raises(ValueError, match='count'):
            if damaged.dtype.itemsize == 2:
                verify_counts(counts, damaged, counts)
            else:
                verify_counts(counts, old, damaged)
