"""Keep detection decisions separate from the original raw comparisons."""

import json

import numpy as np
import pytest

from sigmango.io import line_flags
from sigmango.regions import line_quality


def test_detection_thresholds_and_missing_comparisons_round_trip():
    flux = np.array([[20., 30., 29., 0., -1.], [np.nan, 21., 21., 19., np.inf]])
    error = np.array([[1., 10., 10., 2., 2.], [1., 0., -1., np.nan, 1.]])
    qc = line_quality(flux, error)
    images = {"HA6562_" + k.upper(): v for k, v in vars(qc).items()}
    flags, exceptions = line_flags.encode(images, ["HA6562"])
    assert set(flags) == {"HA6562_FLAG"}
    assert flags["HA6562_FLAG"].dtype == np.float32
    np.testing.assert_equal(flags["HA6562_FLAG"], [[1, 1, 0, 0, 0], [np.nan] * 5])
    assert exceptions == {"HA6562_GOOD": [6, 9], "HA6562_BAD": [7, 8]}
    restored = line_flags.decode(flags, ["HA6562"], json.loads(json.dumps(exceptions)))
    assert restored.keys() == images.keys()
    for key, original in images.items():
        np.testing.assert_equal(restored[key], original)
    images["HA6562_FAILED"][0, 0] = True
    with pytest.raises(ValueError, match="Inconsistent line masks"):
        line_flags.encode(images, ["HA6562"])


@pytest.mark.parametrize("value", [-1., 2., 4., 5., np.inf])
def test_reject_non_detection_codes(value):
    with pytest.raises(ValueError, match="flag value"):
        line_flags.decode({"HA6562_FLAG": np.array([[value]], np.float32)}, ["HA6562"], {})


@pytest.mark.parametrize("exceptions", [
    {"HA6562_BAD": [0]}, {"HA6562_GOOD": [-1]}, {"HA6562_GOOD": [2]},
    {"HA6562_GOOD": [1], "HA6562_BAD": [1]}, {"OIII5006_BAD": [1]},
])
def test_reject_inconsistent_comparison_exceptions(exceptions):
    with pytest.raises(ValueError, match="raw line comparison"):
        line_flags.decode({"HA6562_FLAG": np.array([[1., np.nan]], np.float32)}, ["HA6562"], exceptions)
