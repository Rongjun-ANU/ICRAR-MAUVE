import numpy as np

from sigmango.nebular.extinction import calzetti, correct_lines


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
