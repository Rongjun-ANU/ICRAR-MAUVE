"""Propagation and recovery of the three native BPT axis uncertainties."""

import json

import numpy as np
import pytest

from sigmango.config import GasSettings
from sigmango.coverage import WAVELENGTHS
from sigmango.io import bpt_errors
from sigmango.nebular.bpt import RatioErrors, floor_errors, positive_errors
from sigmango.nebular.classification import classify
from sigmango.nebular.extinction import calzetti, correct_resolved_lines
from sigmango.regions import BPT_LINES, bpt_selections, measured_bpt_ratios, select_regions


def measured():
    # Unequal sulphur weights, a zero component, one zero error, a clipped
    # detection, and a non-detection. All appear on the same grid.
    raw = {k: (np.full((2, 3), f), np.full((2, 3), 1. + i))
           for i, (k, f) in enumerate(zip(BPT_LINES, (500., 150., 231., 75., 50., 80.), strict=True))}
    raw["SII6716"][0][0] = [90., 0., 50.]
    raw["SII6730"][0][0] = [25., 70., 60.]
    raw["HA6562"][1][0, 2] = 0.
    raw["HB4861"][0][1] = [200., 10., 110.]
    return raw


@pytest.mark.parametrize("settings", [GasSettings(), GasSettings(rv=3.8, intrinsic=3.1)])
def test_bpt_raw_jacobian_and_native_reconstruction(settings):
    raw = measured()
    v = np.ones((2, 3))
    ebv, err, c = correct_resolved_lines(raw, v, settings)
    calc = positive_errors(c, ebv, settings.rv, raw=raw)
    saved = positive_errors(c, ebv, settings.rv, ebv_error=err)
    active = calc.active
    np.testing.assert_equal(active, [[1, 1, 1], [0, 0, 1]])
    # Perturb each independent raw measurement and re-evaluate the actual
    # attenuation, corrected doublet sum and the three logarithms.
    def ratios(meas):
        selected = {k: (f[active][None, :], e[active][None, :]) for k, (f, e) in meas.items()}
        corrected = correct_resolved_lines(selected, v[active][None, :], settings)[2]
        a, b, n, o, s, t = (corrected[k][0][0] for k in BPT_LINES)
        return np.log10(np.stack((n / a, (s + t) / a, o / b)))

    steps = []
    for name, (f, e) in raw.items():
        plus = ratios({**raw, name: (f + 1.e-4*e, e)})
        minus = ratios({**raw, name: (f - 1.e-4*e, e)})
        steps.append((plus - minus) / 2.e-4)
    expected = np.linalg.norm(steps, axis=0)
    for i, key in enumerate(("nii", "sii", "oiii")):
        np.testing.assert_allclose(getattr(calc, key), expected[i], rtol=1.e-8, atol=1.e-11)
        np.testing.assert_allclose(getattr(saved, key), getattr(calc, key), atol=1.e-14, rtol=1.e-13)
    current = select_regions(raw, c, ratio_errors=calc)
    restored = select_regions(raw, c, ratio_errors=saved)
    old = select_regions(raw, c)
    for group in ("masks", "classes", "diagnostics"):
        for k, values in getattr(current, group).items():
            np.testing.assert_equal(values, getattr(restored, group)[k])
            np.testing.assert_equal(values[~active], getattr(old, group)[k][~active])
    for name in ("NII_BPT_CENTRE", "SII_BPT_CENTRE"):
        np.testing.assert_equal(current.diagnostics[name], old.diagnostics[name])


def test_independent_diagrams_and_consistency_checks():
    raw = measured()
    v = np.ones((2, 3))
    raw["SII6716"][0][0, 0] = np.nan
    raw["NII6583"][0][0, 1] = np.nan
    raw["SII6716"][0][0, 1] = 60.
    raw["OIII5006"][1][0, 2] = np.nan
    ebv, err, c = correct_resolved_lines(raw, v)
    layers, _, _ = classify(v, v.astype(bool), raw, c, GasSettings(), ebv=ebv)
    assert layers["NII_BPT"][0, 0] >= 0 and layers["SII_BPT"][0, 0] == -1
    assert layers["NII_BPT"][0, 1] == -1 and layers["SII_BPT"][0, 1] >= 0
    assert layers["NII_BPT"][0, 2] == layers["SII_BPT"][0, 2] == -1
    restored = select_regions(raw, c, ratio_errors=positive_errors(c, ebv, 4.05, ebv_error=err),
                              floor_errors=floor_errors(raw, ebv))
    for k, values in {**restored.classes, **restored.diagnostics}.items():
        np.testing.assert_equal(layers[k], values)
    with pytest.raises(ValueError, match="variance"):
        positive_errors(c, ebv, 4.05, ebv_error=2*err)
    c["HB4861"][1][0, 0] *= 2
    with pytest.raises(ValueError, match="shared Balmer"):
        positive_errors(c, ebv, 4.05, ebv_error=err)


@pytest.mark.parametrize("settings", [GasSettings(), GasSettings(rv=3.8, intrinsic=3.1)])
def test_floor_offsets_against_drawn_corrected_fluxes(settings):
    raw = {j: (np.array([[f, f]]), np.array([[e, e]]))
           for j, f, e in zip(BPT_LINES, (286., 100., 72., 60., 20., 61.),
                              (11., 7., 8., 20., 6., 3.), strict=True)}
    ebv, _, corrected = correct_resolved_lines(raw, np.ones((1, 2)), settings)
    errors = floor_errors(raw, ebv, settings)
    assert errors.active.all()
    # Reference calculation corrects all lines in flux space. Keep the
    # measured line cuts fixed even for draws below the detection threshold.
    noise = np.random.default_rng(741).standard_normal((6, 32768))
    draws = {j: f[0, 0] + e[0, 0]*z for (j, (f, e)), z in zip(raw.items(), noise, strict=True)}
    ha, hb, n, o, s, t = BPT_LINES
    ks = {j: calzetti(WAVELENGTHS[j], settings.rv) for j in BPT_LINES}
    floor = np.maximum(draws[ha] / draws[hb], settings.intrinsic)
    excess = 2.5 * np.log10(floor / settings.intrinsic) / (ks[hb] - ks[ha])
    assert (excess > 0).any() and (excess == 0).any() and (draws[o] <= 0.).any()
    f = {j: draw * 10**(.4 * ks[j] * excess) for j, draw in draws.items()}
    for num, den, actual in (((n,), ha, errors.nii), ((s, t), ha, errors.sii), ((o,), hb, errors.oiii)):
        ok = np.logical_and.reduce([draws[j] > 0. for j in (ha, hb, *num)])
        log = np.log10(sum(f[j][ok] for j in num) / f[den][ok])
        centre = np.log10(sum(corrected[j][0][0, 0] for j in num) / corrected[den][0][0, 0])
        lo, hi = np.percentile(log, (16, 84))
        np.testing.assert_allclose(actual, max(centre - lo, hi - centre), atol=1.e-14, rtol=0.)
        assert actual[0] == actual[1]


def test_incomplete_floor_axes_and_weak_line_geometry():
    raw = {j: (np.full((1, 8), v), np.ones((1, 8)))
           for j, v in zip(BPT_LINES, (280., 100., 44., 40., 32., 37.), strict=True)}
    ha, hb, n, o, s, t = BPT_LINES
    raw[s][0][0, 1] = 15.
    raw[n][0][0, 2] = np.nan
    raw[o][0][0, 3] = 10.
    raw[hb][0][0, 4] = 10.
    raw[ha][0][0, 5] = 360.
    raw[n][1][0, 6] = 0.
    raw[hb][1][0, 7] = 0.
    ebv, _, c = correct_resolved_lines(raw, np.ones((1, 8)))
    pos = positive_errors(c, ebv, 4.05, raw=raw)
    zero = floor_errors(raw, ebv)
    np.testing.assert_equal(zero.active, [[1, 1, 1, 1, 0, 0, 1, 0]])
    m = select_regions(raw, c, ratio_errors=pos, floor_errors=zero)
    det = {j: q.detected for j, q in m.quality.items()}
    xn, xs, y = measured_bpt_ratios(c, det, ratio_errors=pos, floor_errors=zero)
    for axis, missing in ((xn, [2, 6]), (xs, [1]), (y, [3, 4, 7])):
        for values in axis:
            np.testing.assert_equal(np.flatnonzero(np.isnan(values)), missing)
    np.testing.assert_equal(np.flatnonzero(m.classes["NII_BPT"] == -1), [2, 3, 4, 6, 7])
    np.testing.assert_equal(np.flatnonzero(m.classes["SII_BPT"] == -1), [1, 3, 4, 7])
    assert m.masks["HII"][0, 3] and m.masks["SF"][0, 3]
    assert m.quality[n].good[0, 6] and not det[n][0, 6]
    # Rebuilding the internal diagrams retains the weak-line classifications.
    good = {j: q.good for j, q in m.quality.items()}
    bad = {j: q.bad for j, q in m.quality.items()}
    reopened = bpt_selections(c, good, bad, ratio_errors=pos, floor_errors=zero, detected=det)
    for group, expected in zip(reopened, (m.masks, m.classes, m.diagnostics), strict=True):
        for name, values in group.items():
            np.testing.assert_equal(values, expected[name])
    zero.nii[0] = np.nan
    with pytest.raises(ValueError, match="Inconsistent BPT floor errors"):
        select_regions(raw, c, ratio_errors=pos, floor_errors=zero)


def test_no_detected_floor_does_not_draw_or_reclassify_non_detections():
    raw = measured()
    raw["HB4861"][0][1, 0] = 10.
    ebv, _, c = correct_resolved_lines(raw, np.ones((2, 3)))
    empty = floor_errors(raw, ebv)
    assert not empty.active.any() and not any(x.size for x in (empty.nii, empty.sii, empty.oiii))
    m = select_regions(raw, c, floor_errors=empty)
    assert m.classes["NII_BPT"][1, 0] == m.classes["SII_BPT"][1, 0] == -1
    with pytest.raises(ValueError, match="reddening grid"):
        floor_errors(raw, ebv[0])
    with pytest.raises(ValueError, match="Positive Balmer"):
        floor_errors(raw, np.zeros_like(ebv))


def test_sparse_offsets_use_each_detected_axis_in_row_order():
    # Positive reddening and the assumed zero must not consume list entries.
    ebv = np.array([[0., .1, 0.], [0., 0., 0.]], order="F")
    detected = {name: np.ones_like(ebv, dtype=bool) for name in BPT_LINES}
    detected["HB4861"][1, 0] = False
    detected["NII6583"][0, 2] = False
    detected["OIII5006"][1, 1] = False
    detected["SII6716"][0, 0] = False
    detected["SII6730"][1, 2] = False
    active = (ebv == 0.) & detected["HB4861"]
    fine = np.nextafter(.125, 1.)
    original = RatioErrors(active, np.array([fine, np.nan, .2, .3]),
                           np.array([np.nan, .4, .5, np.nan]), np.array([.6, .7, np.nan, .8]))
    payload = bpt_errors.encode(original)
    assert payload == {"nii": [fine, .2, .3], "sii": [.4, .5], "oiii": [.6, .7, .8]}
    metadata = json.loads(json.dumps({bpt_errors.KEY: payload}, allow_nan=False, sort_keys=True))
    recovered = bpt_errors.decode(metadata, ebv, detected)
    for key in ("active", "nii", "sii", "oiii"):
        np.testing.assert_equal(getattr(recovered, key), getattr(original, key))
    for missing in (None, {}, {bpt_errors.KEY: {"nii": []}}, {bpt_errors.KEY: dict(payload, other=[])}):
        with pytest.raises(ValueError, match="three BPT error lists"):
            bpt_errors.decode(missing, ebv, detected)
    for wrong in ([], [1., 2., 3.], [True, .2], [.1, ".2"], [.1, None], [-1., .1],
                  [np.nan, .2], [np.inf, .2], [10**500, .2], [[.1], [.2]]):
        with pytest.raises(ValueError, match="BPT floor error"):
            bpt_errors.decode({bpt_errors.KEY: dict(payload, sii=wrong)}, ebv, detected)
