import numpy as np
import pytest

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
            if i == 0 or key not in ("HA6562", "HB4861"):
                np.testing.assert_equal(lines[key][i][passed], corrected[key][i][passed])
    np.testing.assert_equal(regions.ha_sfr_input, select_regions(raw, corrected).ha_sfr_input)
    assert regions.ha_sfr_input[0, 4] == 20
    relaxed, _, _ = correct_resolved_lines(raw, velocity, GasSettings(cut=2, noise=10))
    assert (relaxed[0, 2:4] > 0).all()


@pytest.mark.parametrize("settings", [GasSettings(), GasSettings(rv=3.8, intrinsic=3.1)])
def test_corrected_balmer_errors_from_raw_perturbations(settings):
    # Include a zero fit error on one of the two raw measurements.
    raw = {"HA6562": (np.array([[400., 660., 385.]]), np.array([[3., 0., 4.]])),
           "HB4861": (np.array([[100., 115., 99.]]), np.array([[6., 2., 0.]])),
           "OIII5006": (np.array([[85., -3., 0.]]), np.array([[4., 2., 1.]]))}
    velocity = np.ones((1, 3))
    ebv, error, lines = correct_resolved_lines(raw, velocity, settings)
    assert (ebv > 0.).all()
    # The original catalogue and integrated recipe agree on detected lines.
    archive = correct_resolved_lines(raw, velocity, settings, balmer_covariance=False)
    summed = correct_lines(raw, velocity, settings)
    np.testing.assert_equal(archive, summed)
    np.testing.assert_equal((ebv, error), summed[:2])
    for name in raw:
        np.testing.assert_equal(lines[name][0], summed[2][name][0])
    np.testing.assert_equal(lines["OIII5006"], summed[2]["OIII5006"])
    ha, ea = lines["HA6562"]
    hb, eb = lines["HB4861"]
    np.testing.assert_allclose(ha / hb, settings.intrinsic, rtol=1.e-14)
    np.testing.assert_allclose(ea / ha, eb / hb, rtol=1.e-14)
    assert ea[0, 0] > summed[2]["HA6562"][1][0, 0]
    assert eb[0, 0] < summed[2]["HB4861"][1][0, 0]
    # Differentiate the actual map values, perturbing each raw line once.
    variance = dict.fromkeys(raw, 0.)
    for name, (flux, sigma) in raw.items():
        plus, minus = (correct_resolved_lines({**raw, name: (flux + step*sigma, sigma)},
                                              velocity, settings)[2] for step in (1.e-4, -1.e-4))
        for k in raw:
            variance[k] += ((plus[k][0] - minus[k][0]) / 2.e-4)**2
    for k in raw:
        np.testing.assert_allclose(lines[k][1], np.sqrt(variance[k]), rtol=1.e-8)


@pytest.mark.parametrize("settings", [GasSettings(), GasSettings(rv=3.8, intrinsic=3.1)])
def test_resolved_floor_draws_use_measured_flux_and_one_shared_decrement(settings):
    # Below, exactly at and above the floor, then the exact detection
    # limits and a fit with both errors zero. Keep the selection fixed.
    floor = settings.intrinsic
    a = np.array([[200., floor*100., 420., 54., 200.]])
    b = np.array([[100., 100., 100., 20., 100.]])
    ea = np.array([[2., 3., 3., 18., 0.]])
    eb = np.array([[3., 7., 3., 20./3., 0.]])
    raw = {"HA6562": (a, ea), "HB4861": (b, eb), "NII6583": (b, ea)}
    vel = np.ones_like(a)
    E, dE, lines = correct_resolved_lines(raw, vel, settings)
    old_E, old_dE, old = correct_resolved_lines(raw, vel, settings, floor_mc=False)
    legacy = correct_resolved_lines(raw, vel, settings, balmer_covariance=False)
    np.testing.assert_equal(legacy, correct_lines(raw, vel, settings))
    np.testing.assert_equal((E, dE), (old_E, old_dE))
    np.testing.assert_equal(E > 0., [[False, False, True, False, False]])
    np.testing.assert_equal(lines["NII6583"], old["NII6583"])
    normals = np.random.default_rng(741).standard_normal((2, 32768))
    ka, kb = calzetti([6562, 4861], settings.rv)
    for i in np.flatnonzero(E == 0.):
        aa, bb = a[0, i] + ea[0, i]*normals[0], b[0, i] + eb[0, i]*normals[1]
        keep = (aa > 0.) & (bb > 0.)
        if i == 3:
            assert not keep.all()
        excess = 2.5 / (kb - ka) * np.log10(np.maximum(aa[keep] / bb[keep], floor) / floor)
        for key, draw, k in (("HA6562", aa, ka), ("HB4861", bb, kb)):
            flux, sigma = lines[key]
            centre = raw[key][0][0, i]
            assert flux[0, i] == centre
            low, median, high = np.percentile(draw[keep] * 10**(.4 * k * excess), [16, 50, 84])
            assert sigma[0, i] == pytest.approx(max(centre - low, high - centre), rel=1.e-12)
            if i == 1:
                assert sigma[0, i] != pytest.approx(max(median - low, high - median))
            assert sigma[0, 2] == old[key][1][0, 2]
            assert old[key][1][0, i] == legacy[2][key][1][0, i]


def test_floor_draws_repeat_across_bins_shapes_and_order():
    def errors(a):
        raw = {"HA6562": (a, .03*a), "HB4861": (np.full_like(a, 100.), np.full_like(a, 7.))}
        result = correct_resolved_lines(raw, np.ones_like(a))[2]
        return np.stack([result[k][1] for k in raw])

    a = np.arange(200., 280.).reshape(8, 10)
    first = errors(a)
    repeated = np.concatenate([a[::-1], a])
    np.testing.assert_equal(errors(repeated), np.concatenate([first[:, ::-1], first], axis=1))
    np.testing.assert_equal(errors(a[:1]), first[:, :1])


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
