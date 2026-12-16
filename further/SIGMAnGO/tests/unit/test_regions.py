"""Legacy two-diagram semantics on small, fully controlled grids."""

import numpy as np
import pytest

from sigmango.regions import footprint, line_quality, select_regions, surface_density


def images(how_many=1):
    fluxes = {"HA6562": 500., "HB4861": 150., "NII6583": 50., "OIII5006": 75.,
              "SII6716": 50., "SII6730": 50.}
    def build():
        return {k: (np.full((1, how_many), v), np.ones((1, how_many))) for k, v in fluxes.items()}
    return build(), build()


def test_thresholds_and_incomplete_comparisons():
    raw = np.array([[np.nextafter(20., 0), 20., np.nextafter(20., 21),
                     np.nextafter(30., 0), 30., np.nextafter(30., 31),
                     np.nan, 21., 18., 21., 21., np.inf, 21.]])
    error = np.array([[1., 1., 1., 10., 10., 10., 1., np.nan, np.nan, 0., -1., 1., np.inf]])
    qc = line_quality(raw, error, cut=3, noise=20)
    np.testing.assert_equal(qc.good, [[0,1,1,0,1,1,0,0,0,1,0,1,0]])
    np.testing.assert_equal(qc.bad, [[1,0,0,1,0,0,0,0,1,0,1,0,1]])
    np.testing.assert_equal(qc.detected, [[0,1,1,0,1,1,0,0,0,0,0,0,0]])
    np.testing.assert_equal(qc.failed, [[1,0,0,1,0,0,0,0,0,0,0,0,0]])
    np.testing.assert_equal(qc.unusable, [[0]*6 + [1]*7])
    assert not np.any(qc.good & qc.bad)


def test_upper_substitution_and_nonhii_are_independent():
    raw, corrected = images(7)
    raw["HA6562"][0][0] = [10, 35, 45, 120, np.nan, 60, 100]
    raw["HB4861"][0][0] = [50, 10, np.nan, 80, 70, 90, 30]
    raw["HA6562"][1][0, 5] = np.nan
    corrected["HA6562"][0][0, 6] = np.nan
    result = select_regions(raw, corrected)
    s = result.masks
    np.testing.assert_equal(s["BALMER"], [[0,0,0,1,0,0,1]])
    np.testing.assert_equal(s["UPPER"], [[1,1,0,0,0,0,0]])
    np.testing.assert_equal(s["SUBSTITUTED"], [[1,1,1,0,0,1,0]])
    np.testing.assert_equal(result.ha_sfr_input, [[20.,35.,45.,500.,np.nan,60.,np.nan]])
    assert (s["NONHII"] & s["UPPER"]).sum() == 2
    assert not np.any(s["NONSF"] & s["UPPER"])
    assert not np.any(s["UNCLASSIFIED2"] & s["UPPER"])
    assert corrected["HA6562"][0][0, 0] == 500.


def test_central_classes_offsets_and_different_region_definitions():
    raw, corrected = images(6)
    corrected["NII6583"][0][0] = [50, 250, 500, 500*10**-0.5, 250, np.nan]
    corrected["OIII5006"][0][0] = [75, 75, 150, 150*10**0.19, 150*10**0.4, 75]
    corrected["OIII5006"][1][0, 3:5] = 20.
    result = select_regions(raw, corrected)
    assert result.classes["NII_BPT"].dtype == np.int16
    np.testing.assert_equal(result.classes["NII_BPT"], [[1, 2, 3, 0, 0, -1]])
    states = result.diagnostics
    # The fifth centre (x = log10(0.5), y = 0.4) lies just above K01.
    np.testing.assert_equal(states["NII_BPT_CENTRE"], [[1, 2, 3, 1, 3, 0]])
    np.testing.assert_equal(states["NII_BPT_STABLE"], [[1, 2, 3, 0, 0, 0]])
    np.testing.assert_equal(states["NII_BPT_PAIR"], [[1, 1, 0, 1, 0, 0]])
    assert states["NII_BPT_UP"][0, 3] == 2 and states["NII_BPT_DOWN"][0, 3] == 1
    for direction in ("LEFT", "RIGHT", "UP", "DOWN", "CENTRE", "STABLE"):
        assert states["NII_BPT_" + direction].dtype == np.int16
        assert (states["SII_BPT_" + direction] == 1).all()
    np.testing.assert_equal(result.classes["SII_BPT"], [[1, 1, 1, 1, 1, 1]])
    np.testing.assert_equal(result.masks["HII"], [[1,0,0,1,0,0]])
    np.testing.assert_equal(result.masks["SF"], [[1,1,0,1,0,0]])
    np.testing.assert_equal(result.masks["NONHII"], [[0,1,1,0,0,0]])
    np.testing.assert_equal(result.masks["NONSF"], [[0,0,1,0,0,0]])
    np.testing.assert_equal(result.masks["UNCLASSIFIED1"], [[0,0,0,0,1,1]])
    np.testing.assert_equal(result.masks["UNCLASSIFIED2"], [[0,0,0,0,1,1]])


def test_non_balmer_failures_and_missing_values():
    raw, corrected = images(6)
    raw["OIII5006"][0][0, :2] = [1, np.nan]
    raw["NII6583"][0][0, 2:4] = [1, np.nan]
    raw["SII6716"][0][0, 4:] = [1, np.nan]
    result = select_regions(raw, corrected)
    masks = result.masks
    np.testing.assert_equal(result.classes["NII_BPT"], [[-1,-1,-1,-1,1,1]])
    np.testing.assert_equal(result.diagnostics["BPT_CASES"], [[1,0,1,0,1,1]])
    assert (result.diagnostics["NII_BPT_CENTRE"] == 1).all()
    np.testing.assert_equal(result.classes["SII_BPT"], [[-1,-1,1,1,-1,-1]])
    np.testing.assert_equal(masks["HII"], [[1,0,1,0,1,1]])
    np.testing.assert_equal(masks["SF"], masks["HII"])
    np.testing.assert_equal(masks["UNCLASSIFIED1"], [[0,1,0,1,0,0]])
    np.testing.assert_equal(masks["NONHII"], masks["UNCLASSIFIED1"])
    assert not masks["UNCLASSIFIED2"].any()


def test_sii_codes_depend_on_corrected_ratios():
    raw, corrected = images(2)
    corrected["SII6716"][0][:] = 200.
    corrected["SII6730"][0][:] = 300.
    corrected["OIII5006"][0][0] = [150., 1500.]
    np.testing.assert_equal(select_regions(raw, corrected).classes["SII_BPT"], [[2, 3]])


def test_row_major_footprint_and_signed_bin_ids():
    bins = np.array([[0., -1., 1.], [np.nan, 1., 2.]])
    flags = np.array([0, 1, 1, 1, 0, 0])
    masks = footprint(bins, flags)
    np.testing.assert_equal(masks["KEEP"], [[1,0,0], [0,1,1]])
    np.testing.assert_equal(masks["VALID_BIN"], [[1,0,1], [0,1,1]])
    for wrong in [flags[:-1], flags.reshape(3, 2), flags + 1, flags * np.nan]:
        with pytest.raises(ValueError):
            footprint(bins, wrong)
    with pytest.raises(ValueError):
        footprint(bins + 0.5, flags)


def test_reject_broadcasting_and_unsupported_input():
    raw, corrected = images(2)
    raw["NII6583"] = (np.ones((2,1)), np.ones((2,1)))
    with pytest.raises(ValueError, match="grid"):
        select_regions(raw, corrected)
    raw, corrected = images(2)
    corrected.pop("SII6730")
    with pytest.raises(KeyError, match="SII6730"):
        select_regions(raw, corrected)
    with pytest.raises(ValueError):
        line_quality(*raw["HA6562"], cut=np.nan, noise=20)


def test_linear_density_uses_projected_area_then_applied_inclination():
    sfr = np.array([[1., 0., np.nan, -1., np.inf]])
    result = surface_density(sfr, area_kpc2=0.25, inclination_factor=0.4)
    np.testing.assert_equal(result, [[1.6, 0., np.nan, -1.6, np.inf]])
    assert sfr[0, 0] == 1
    for area, factor in [(0., 1.), (-1., 1.), (np.inf, 1.), (1., 0.), (1., 1.01), (1., np.nan)]:
        with pytest.raises(ValueError):
            surface_density(sfr, area_kpc2=area, inclination_factor=factor)
