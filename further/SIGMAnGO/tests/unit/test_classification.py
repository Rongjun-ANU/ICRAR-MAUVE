import numpy as np

from sigmango.config import GasSettings
from sigmango.nebular.classification import classify
from sigmango.regions import BPT_LINES


def test_failure_substitution_is_local_to_sfr():
    bins = np.arange(6).reshape(1, -1)
    raw = {line: (np.full(bins.shape, v), np.ones_like(bins, float))
           for line, v in zip(BPT_LINES, [500., 200., 50., 75., 50., 50.], strict=True)}
    # Keep the last measured [S II] pair just at the H II boundary.
    raw["SII6716"][0][0, 5] = 350.
    raw["SII6716"][1][0, 5] = 3.
    corrected = {line: (v.copy(), e.copy()) for line, (v, e) in raw.items()}
    raw["HA6562"][0][0, 1:4] = [10., 30., np.nan]
    raw["HB4861"][0][0, 2] = 10.
    raw["NII6583"][0][0, 4] = 10.
    layers, chosen, _ = classify(bins, np.ones_like(bins, bool), raw, corrected, GasSettings(),
                                 ebv=np.zeros_like(bins))
    np.testing.assert_equal(chosen, [[500., 20., 30., np.nan, 500., 500.]])
    np.testing.assert_equal(layers["SUBSTITUTED"], [[0, 1, 1, 0, 0, 0]])
    assert layers["SF"][0, 0] and layers["HII"][0, 0]
    assert layers["NII_BPT"][0, 4] == -1 and layers["NII6583_BAD"][0, 4]
    assert layers["SII_BPT"][0, 5] == 0 and layers["UNCLASSIFIED1"][0, 5]
    np.testing.assert_equal(corrected["HA6562"][0], 500.)
    np.testing.assert_equal(raw["HA6562"][0][0, 1:4], [10., 30., np.nan])
