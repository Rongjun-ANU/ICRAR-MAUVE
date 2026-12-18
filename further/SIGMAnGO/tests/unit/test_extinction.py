import numpy as np

from sigmango.config import GasSettings
from sigmango.nebular.extinction import calzetti, correct_lines, correct_resolved_lines
from sigmango.regions import BPT_LINES, select_regions


def test_resolved_balmer_fallback_and_sfr():
    # Detected, low decrement, faint Hb, noisy Hb, faint Ha, missing error,
    # both missing inside/outside the footprint, and exact detection limits.
    ha = np.array([[100, 50, 100, 100, 10, 100, np.nan, np.nan, 90.]])
    hb = np.array([[25, 25, 10, 25, 2, 25, np.nan, np.nan, 20.]])
    velocity = np.ones_like(ha)
    velocity[0, 7] = np.nan
    raw = {k: (np.ones_like(ha), np.ones_like(ha)) for k in BPT_LINES}
    raw["HA6562"] = ha, np.array([[1, 1, 1, 1, 1, 1, np.nan, np.nan, 30.]])
    raw["HB4861"] = hb, np.array([[1, 1, 1, 10, 1, np.nan, np.nan, np.nan, 1.]])
    ebv, err, lines = correct_resolved_lines(raw, velocity)
    regions = select_regions(raw, lines)
    passed = regions.masks["BALMER"]
    np.testing.assert_equal(passed, [[True, True, False, False, False, False, False, False, True]])
    old, sigma, corrected = correct_lines(raw, velocity)
    np.testing.assert_equal(ebv[passed], old[passed])
    np.testing.assert_equal(err[passed], sigma[passed])
    assert ebv[0, 0] > 0 and ebv[0, 1] == 0 and err[0, 1] > 0
    assert np.isnan(ebv[0, 7]) and np.isnan(err[~passed]).all()
    assert (ebv[0, 2:7] == 0).all()
    for key in raw:
        for i in (0, 1):
            np.testing.assert_equal(lines[key][i][0, 2:7], raw[key][i][0, 2:7])
            np.testing.assert_equal(lines[key][i][passed], corrected[key][i][passed])
    np.testing.assert_equal(regions.ha_sfr_input, select_regions(raw, corrected).ha_sfr_input)
    assert regions.ha_sfr_input[0, 4] == 20
    relaxed, _, _ = correct_resolved_lines(raw, velocity, GasSettings(cut=2, noise=10))
    assert (relaxed[0, 2:4] > 0).all()


def test_decrement_floor_and_uncertainties():
    ha = np.array([[2., 2.86, 4., np.nan, np.nan, 2., -1., 4.]])
    hb = np.array([[1., 1., 1., 1., 1., 0., 1., 1.]])
    velocity = np.array([[1., 1., 1., 1., np.nan, 1., 1., 1.]])
    ae = np.full_like(ha, .1)
    ae[0, -1] = -1.
    raw = {"HA6562": (ha, ae), "HB4861": (hb, np.full_like(ha, .03)),
           "OI6300": (np.full_like(ha, 10.), np.ones_like(ha))}
    ebv, err, lines = correct_lines(raw, velocity)
    np.testing.assert_equal(ebv[0, [0, 1, 3, 5, 6]], 0)
    assert np.isnan(ebv[0, 4]) and np.isnan(err[0, 3:]).all()
    assert np.all(err[0, :2] > 0)
    k = 2.659 * (-1.857 + 1.04 / .63) + 4.05
    assert calzetti(6300) == k
    dk = calzetti(4861) - calzetti(6562)
    expected = 2.5 * np.log10(4. / 2.86) / dk
    sigma = 2.5 * np.hypot(.025, .03) / (dk * np.log(10))
    scale = 10 ** (.4 * k * expected)
    value, error = lines["OI6300"]
    np.testing.assert_allclose([ebv[0, 2], err[0, 2], value[0, 2], error[0, 2]],
                               [expected, sigma, 10 * scale, scale * np.hypot(1., 4 * np.log(10) * k * sigma)])
    assert np.isnan(lines["HA6562"][0][0, 3]) and np.isnan(error[0, 4])
    assert np.isfinite(value[0, -1]) and np.isnan(error[0, -1])
    assert set(raw) == set(lines)
