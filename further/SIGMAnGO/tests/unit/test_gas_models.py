"""Independent summation and sparse regional selection for the gas build."""

import json

import numpy as np

from sigmango.config import GasSettings
from sigmango.models import gas, jy22
from sigmango.models.inputs import BinInputs, BinSpectra, LINE_NAMES, ModelInputs
from sigmango.nebular.extinction import correct_lines


def sample():
    spectra = BinSpectra(np.array([0, 9]), np.array([[1., 2., 3., 4., 5., 6.],
                                                     [2., 1., 9., 3., 2., 1.]]),
                         np.array([[1., .2, .3, .4, .5, .6], [1., .1, .9, .3, .2, .1]]),
                         np.array([2, 1]))
    return BinInputs(spectra, np.array([[0, 0, -1, 1]]), np.array([2, 1]))


def test_only_sf_preserves_aperture_index_and_sums_before_correction():
    source = sample()
    masks = dict(HII=np.array([[False, False, True, False]]), SF=np.ones((1, 4), bool))
    records, batches = gas._apertures(source, masks, GasSettings())
    assert records["HII"] == dict(status="empty", bins=0, pixels=0, models={})
    assert (records["SF"]["bins"], records["SF"]["pixels"]) == (2, 3)
    flux, error = source.spectra.fluxes, source.spectra.errors
    summed = np.array([2 * flux[0] + flux[1], np.sqrt(2 * error[0]**2 + error[1]**2)])
    np.testing.assert_allclose(records["SF"]["raw"], summed)
    _, _, corrected = correct_lines(dict(zip(LINE_NAMES, summed.T, strict=True)), np.asarray(np.nan))
    np.testing.assert_allclose(records["SF"]["corrected"], np.array(list(corrected.values())).T)
    for batch in batches.values():
        np.testing.assert_equal(batch.bin_ids, [1])
        np.testing.assert_equal(batch.pixel_counts, [3])
    gas._integrated(records, "jy22", jy22, batches["raw"], {})
    assert set(records["SF"]["models"]["jy22"]["results"]) == set(jy22.IMAGES)
    assert records["HII"]["models"] == {}
    json.dumps(records, allow_nan=False)


def test_empty_inputs_return_signed_fills_and_no_aperture_fits():
    source = sample()
    empty = BinInputs(source.spectra.take(slice(0, 0)), np.full_like(source.rows, -1), np.array([], int))
    masks = {region: np.ones_like(empty.rows, bool) for region in ("HII", "SF")}
    maps, models, regions = gas.calculate(ModelInputs(empty, empty), masks, GasSettings(), jy22.GRID_PATH)
    exception = maps.pop("PYQZ_EXCEPTION")
    assert len(maps) == 45 and exception.dtype == bool and not exception.any()
    assert all(info["bins"] == info["valid"] == 0 for info in models.values())
    assert all(v["status"] == "empty" and v["models"] == {} for v in regions.values())
    for image in maps.values():
        if image.dtype.kind == "i":
            assert (image == -99).all()
        else:
            assert np.isnan(image).all()
    json.dumps([models, regions], allow_nan=False)


def test_exception_uses_bin_id_and_reordered_spatial_rows():
    source = sample()
    reordered = BinInputs(source.spectra, source.rows, np.array([0, 1])).historical_first()
    np.testing.assert_equal(gas.pyqz_exceptions(reordered, [(0, "failed")]), [[1, 1, 0, 0]])
    np.testing.assert_equal(gas.pyqz_exceptions(reordered, [(9, "failed")]), [[0, 0, 0, 1]])


def test_corrected_overflow_preserves_usable_raw_aperture():
    source = sample()
    flux = source.spectra.fluxes.copy()
    flux[1, 0] = 1.e-220
    spectrum = BinSpectra(source.spectra.bin_ids, flux, source.spectra.errors, source.spectra.pixel_counts)
    raw = BinInputs(spectrum, source.rows, source.legacy_counts)
    masks = dict(HII=source.rows == 1, SF=source.rows == 0)
    records, batches = gas._apertures(raw, masks, GasSettings())
    assert records["HII"]["status"] == "invalid corrected"
    assert "corrected" not in records["HII"]
    np.testing.assert_equal(batches["raw"].bin_ids, [0, 1])
    np.testing.assert_equal(batches["corrected"].bin_ids, [1])
    json.dumps(records, allow_nan=False)


def test_strict_json_distinguishes_open_limits_from_missing_values():
    values = [gas._number(x) for x in (-np.inf, np.nan, np.inf, np.int16(-99), np.float64(0.))]
    assert json.loads(json.dumps(values, allow_nan=False)) == ["-inf", None, "+inf", -99, 0.]
