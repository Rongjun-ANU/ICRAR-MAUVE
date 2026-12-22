"""Integrated strong-line checks on already binned and spatially masked maps."""

import numpy as np
import pytest

from scripts import catalogue_tables as ct, integrated as it
from sigmango.metallicity import curti20
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.extinction import correct_lines


def maps(*pixels):
    return {line: (np.array([values], float), np.ones((1, len(pixels))))
            for line, values in zip(LINE_NAMES, zip(*pixels, strict=True), strict=True)}


def test_summed_spectrum_keeps_decrement_below_resolved_flux_cut():
    raw = maps((5, 20, 50, 10, 10, 10), (5, 20, 50, 10, 10, 10))
    spec = it.summed_spectrum(raw)
    assert spec.state == "ready" and spec.decrement == 10.
    assert spec.ebv == pytest.approx(1.06876114)
    assert spec.ebv_error > 0
    assert spec.corrected["HA6562"][0] == pytest.approx(2642.82200135)


def test_one_balmer_correction_after_summing():
    raw = maps((100, 200, 286, 30, 32, 31), (100, 50, 800, 280, 90, 60))
    spec = it.summed_spectrum(raw)
    assert spec.state == "ready" and spec.raw["HA6562"] == (1086., np.sqrt(2.))
    assert spec.decrement == 1086 / 200
    oh = it.strong_lines(spec)["O3N2-M13"]["values"]["o_h"]
    assert oh == pytest.approx(8.401364725533115, abs=2.e-14)
    _, _, separate = correct_lines(raw, np.full((1, 2), np.nan))
    b, o, a, n = [separate[k][0].sum() for k in LINE_NAMES[:4]]
    alternate = 8.533 - .214 * np.log10((o/b) / (n/a))
    assert alternate == pytest.approx(8.500011868147164, abs=2.e-14)
    assert abs(oh - alternate) > .09
    assert not np.isclose(a, spec.corrected["HA6562"][0])


def test_per_line_not_common_support_and_quadrature():
    raw = maps((100, np.nan, 286, 30, 32, 31), (np.nan, 50, 800, 280, 90, 60))
    raw["OIII5006"][1][:] = [[3., 4.]]
    spec = it.summed_spectrum(raw)
    assert spec.raw["HB4861"] == (100., np.sqrt(2.))
    assert spec.raw["OIII5006"] == (50., 5.)
    assert spec.raw["HA6562"] == (1086., np.sqrt(2.))
    f, e = spec.masks["OIII5006"]
    assert f.tolist() == [[False, True]] and e.all()
    assert spec.used.all() and spec.state == "ready"


def test_floor_and_raw_errors_survive_correction():
    spec = it.summed_spectrum(maps((100, 110, 210, 50, 30, 20)))
    assert spec.decrement == 2.86 and spec.ebv == 0. and spec.ebv_error > 0.
    assert spec.raw["HB4861"] == (100., 1.)
    assert spec.corrected["HB4861"][0] == 100.
    assert spec.corrected["HB4861"][1] > 1.


@pytest.mark.parametrize("ha", [np.nan, 0., -1.])
def test_invalid_balmer_never_creates_unreddened_abundance(ha):
    spec = it.summed_spectrum(maps((100, 100, ha, 50, 30, 20)))
    assert spec.state == "invalid_balmer" and spec.ebv is None
    assert (spec.raw["HA6562"][0] is None) == np.isnan(ha)
    results = it.strong_lines(spec)
    assert len(results) == 14
    assert all(r["values"]["o_h"] is None for r in results.values())
    assert results["Combined-C20"]["values"]["dominant"] == -1


def test_outside_spatial_range_retains_integrated_prior():
    spec = it.summed_spectrum(maps((100, 70, 286, 6, 35, 35)))
    results = it.strong_lines(spec)
    assert results["D16"]["values"]["o_h"] == pytest.approx(6.092842141610644, abs=2.e-14)
    assert results["N2S2-N06"]["values"]["o_h"] < 7.05
    assert results["PG16"]["values"]["o_h"] is not None
    assert set(results) == set(ct.SPEC["strong_lines"]) | {"Combined-C20"}
    assert results["S2-C20"]["values"]["o_h"] == pytest.approx(8.45147553504529, abs=2.e-14)
    assert results["N2-M13"]["values"]["o_h"] is None
    assert results["N2-M13"]["diagnostics"]["status"] == "out_of_range"


@pytest.mark.parametrize("index", [-1.6, -.2])
def test_original_aperture_m13_keeps_inclusive_limits(index):
    fits = it.strong_lines(it.summed_spectrum(maps((1., 1., 1., 10.**index, .5, .5))))
    assert fits["N2-M13"]["values"]["o_h"] == pytest.approx(8.743 + .462 * index)


def test_original_aperture_pp04_keeps_its_index_domains():
    fits = it.strong_lines(it.summed_spectrum(maps((1., 10.**-3.7, 1., 10.**-2.5, .5, .5))))
    assert fits["N2-PP04"]["values"]["o_h"] == pytest.approx(7.17)
    assert fits["O3N2-PP04"]["values"]["o_h"] == pytest.approx(8.73 + .32 * 1.2)


def test_legacy_denominator_and_combination():
    spec = it.summed_spectrum(maps((100, 70, 286, 80, 32, 31)))
    fits = it.strong_lines(spec)
    z = fits["O3S2-C20"]["values"]["o_h"]
    assert np.polynomial.polynomial.polyval(z - 8.69, curti20.CALIBRATIONS["O3S2"][0]) == pytest.approx(
        np.log10(70 / 63), abs=1.e-13)
    combo = fits["Combined-C20"]["values"]
    c20 = [fits[k + "-C20"]["values"] for k in curti20.METHODS]
    weights = [1 / r["o_h_err"]**2 if r["o_h_err"] else 0. for r in c20]
    assert combo["n_methods"] == np.count_nonzero(weights)
    assert combo["dominant"] == np.argmax(weights)
    mean = sum(w*r["o_h"] for w,r in zip(weights, c20) if w) / sum(weights)
    scatter = sum(w*(r["o_h"]-mean)**2 for w,r in zip(weights, c20) if w) / sum(weights)
    assert combo["o_h"] == pytest.approx(mean, abs=2.e-14)
    assert combo["o_h_err"] == pytest.approx(np.sqrt(1/sum(weights)+scatter), abs=2.e-14)


def test_absent_error_and_measured_zero_are_different():
    raw = maps((100, 70, 286, 80, 32, 31))
    raw["OIII5006"][1][:] = np.nan
    spec = it.summed_spectrum(raw)
    assert spec.raw["OIII5006"] == (70., None)
    assert spec.corrected["OIII5006"] == (70., None)
    fits = it.strong_lines(spec)
    assert fits["O3N2-M13"]["values"]["o_h"] is not None
    assert fits["O3N2-C20"]["diagnostics"]["status"] == "no_error"
    raw["OIII5006"][1][:] = 0.
    spec = it.summed_spectrum(raw)
    assert spec.raw["OIII5006"] == (70., 0.) and spec.corrected["OIII5006"][1] > 0.


def test_no_spatial_abundance_cut_or_hidden_line_detection():
    fits = it.strong_lines(it.summed_spectrum(maps((100, -80, 286, -70, 30, 25))))
    assert fits["O3N2-M13"]["values"]["o_h"] is not None
    assert fits["O3N2-M13"]["diagnostics"]["nonpositive"] == ["OIII5006", "NII6583"]
    assert fits["O3N2-C20"]["values"]["o_h"] is None
    assert fits["N2S2-N06"]["values"]["o_h"] is None


def test_bad_input_grid_or_missing_line_is_rejected():
    raw = maps((100, 70, 286, 80, 32, 31))
    raw["SII6716"] = (np.ones((2, 1)), np.ones((2, 1)))
    with pytest.raises(ValueError):
        it.summed_spectrum(raw)
    del raw["SII6716"]
    with pytest.raises(ValueError):
        it.summed_spectrum(raw)
