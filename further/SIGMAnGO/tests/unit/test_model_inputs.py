"""The six line columns, spatial bins and historical order are separate contracts."""

import numpy as np
import pytest

from sigmango.models.inputs import LINE_NAMES, input_mask, prepare_inputs


def example():
    # Bin 8 crosses the historical boundary. Its last pixel is masked.
    bins = np.array([[8, 1, 8, 0, 2], [4, 8, 2, -1, np.nan]], dtype=float)
    keeper = np.ones_like(bins, dtype=bool)
    keeper[1, 1] = False
    base = np.nan_to_num(bins, nan=7.) + 2.
    raw = {k: (base + i, (base + i) / 10.) for i, k in enumerate(LINE_NAMES)}
    corrected = {k: (v * 2., e * 3.) for k, (v, e) in raw.items()}
    layers = dict(KEEP=keeper, VALID_BIN=bins >= 0, HII=bins == 4, SF=bins == 4)
    layers["HII"][0, 2] = True
    return bins, raw, corrected, layers


def prepare(bins, raw, corrected, masks):
    for key, data in (("MODEL_CORR_INPUT_OK", corrected), ("MODEL_RAW_INPUT_OK", raw)):
        masks[key] = input_mask(data, masks["KEEP"] & masks["VALID_BIN"])
    return prepare_inputs(bins, raw, corrected, masks)


def test_line_order_and_sorted_unique_bins_are_independent_of_region():
    assert LINE_NAMES == ("HB4861", "OIII5006", "HA6562", "NII6583", "SII6716", "SII6730")
    inputs = prepare(*example())
    batch = inputs.corrected
    assert inputs.for_method("nebulabayes") is batch
    assert inputs.for_method("jy22") is inputs.raw
    with pytest.raises(ValueError):
        inputs.for_method("unknown")
    np.testing.assert_equal(batch.spectra.bin_ids, [0, 1, 2, 4, 8])
    np.testing.assert_equal(batch.spectra.fluxes[0], [4, 6, 8, 10, 12, 14])
    np.testing.assert_equal(inputs.raw.spectra.fluxes[0], [2, 3, 4, 5, 6, 7])
    np.testing.assert_equal(batch.spectra.pixel_counts, [1, 1, 2, 1, 2])
    np.testing.assert_equal(batch.legacy_counts, [0, 0, 0, 1, 1])
    np.testing.assert_equal(batch.legacy().pixel_counts, [1, 1])
    assert not batch.spectra.fluxes.flags.writeable


def test_pyqz_preserves_original_random_sequence_and_maps_back_to_eligible_pixels():
    inputs = prepare(*example())
    old = inputs.corrected.legacy()
    ordered = inputs.for_method("pyqz")
    np.testing.assert_equal(ordered.spectra.bin_ids, [4, 8, 0, 1, 2])
    np.testing.assert_equal(old.bin_ids, [4, 8])
    np.testing.assert_equal(ordered.spectra.errors[:2], old.errors)
    for order in (inputs.corrected, ordered):
        ids = order.spectra.bin_ids
        flags = np.where(ids == 8, 91234, 0).astype(np.int32)
        # Failed inference at bin 1 must remain distinct from no attempt.
        result = order.broadcast(dict(flag=flags, valid=(ids != 1).astype(np.int16),
                                      z=np.where(ids == 1, np.nan, ids.astype(float))))
        assert result["flag"].dtype == np.int32
        np.testing.assert_equal(result["flag"], [[91234, 0, 91234, 0, 0], [0, -99, 0, -99, -99]])
        np.testing.assert_equal(result["valid"], [[1, 0, 1, 1, 1], [1, -99, 1, -99, -99]])
        np.testing.assert_equal(result["z"], [[8, np.nan, 8, 0, 2], [4, np.nan, 2, np.nan, np.nan]])
    def simulate(spectra):
        rng = np.random.RandomState(20260823)
        return [rng.normal(row, err, (800, 6)) for row, err in zip(spectra.fluxes, spectra.errors, strict=True)]
    np.testing.assert_equal(simulate(old), simulate(ordered.spectra)[:2])
    with pytest.raises(ValueError, match="shape"):
        ordered.broadcast(dict(flag=np.ones(3, np.int32)))


@pytest.mark.parametrize("bad", [np.nan, np.inf, 0., -1.])
@pytest.mark.parametrize("part", [0, 1])
def test_partial_pixel_loss_and_distinct_raw_and_corrected_eligibility(bad, part):
    bins, raw, corrected, layers = example()
    raw["HB4861"][part][0, 0] = bad
    corrected["NII6583"][part][0, 2] = bad
    batch = prepare(bins, raw, corrected, layers)
    assert batch.raw.legacy_counts[-1] == 1
    assert batch.corrected.legacy_counts[-1] == 0
    for block, x in ((batch.raw, 0), (batch.corrected, 2)):
        assert block.spectra.pixel_counts[-1] == 1
        saved = block.broadcast(dict(q=np.ones(5)))["q"]
        assert np.isnan(saved[0, x]) and saved[0, 2-x] == 1.
    assert not layers["MODEL_RAW_INPUT_OK"][1, 1]


@pytest.mark.parametrize("part", [0, 1])
def test_reject_inconsistent_spectrum_even_outside_hii_and_sf(part):
    bins, raw, corrected, layers = example()
    raw["HA6562"][part][0, 4] += 1.
    with pytest.raises(ValueError, match="HA6562.*BINID 2"):
        prepare(bins, raw, corrected, layers)


def test_empty_selection_empty_legacy_and_invalid_grids():
    bins, raw, corrected, masks = example()
    masks["HII"][:] = masks["SF"][:] = False
    raw["SII6730"][1][:] = np.nan
    inputs = prepare(bins, raw, corrected, masks)
    assert inputs.raw.spectra.fluxes.shape == (0, 6)
    assert inputs.corrected.legacy().errors.shape == (0, 6)
    np.testing.assert_equal(inputs.for_method("pyqz").spectra.bin_ids, [0, 1, 2, 4, 8])
    images = inputs.raw.broadcast(dict(q=np.zeros(0), flag=np.zeros(0, np.int32)))
    assert np.isnan(images["q"]).all() and (images["flag"] == -99).all()
    masks["MODEL_RAW_INPUT_OK"][0, 0] = True
    with pytest.raises(ValueError, match="MODEL_RAW_INPUT_OK"):
        prepare_inputs(bins, raw, corrected, masks)
    bins[0, 0] = 1.1
    with pytest.raises(ValueError, match="integer"):
        prepare(bins, raw, corrected, masks)


def test_noncontiguous_large_ids_and_shape_errors():
    bins, raw, corrected, layers = example()
    bins[bins == 8] = 2**34
    inputs = prepare(bins, raw, corrected, layers)
    assert inputs.raw.spectra.bin_ids[-1] == 2**34
    raw["NII6583"] = (bins.T, bins)
    with pytest.raises(ValueError, match="NII6583"):
        prepare(bins, raw, corrected, layers)
    del raw["NII6583"]
    with pytest.raises(KeyError, match="NII6583"):
        prepare(bins, raw, corrected, layers)


def test_region_changes_cannot_change_canonical_measurements_or_inputs():
    bins, raw, corrected, masks = example()
    before = prepare(bins, raw, corrected, masks)
    masks["SF"][:] = True
    after = prepare(bins, raw, corrected, masks)
    for a, b in ((before.raw, after.raw), (before.corrected, after.corrected)):
        np.testing.assert_equal(a.rows, b.rows)
        for key in ("bin_ids", "fluxes", "errors", "pixel_counts"):
            np.testing.assert_equal(getattr(a.spectra, key), getattr(b.spectra, key))
        assert b.summary()["legacy_bins"] == b.summary()["bins"]
        assert b.summary()["shared_bins"] == 0
        assert a.summary()["shared_bins"] == 1
        assert a.summary()["new_pixels"] == 5
    assert after.for_method("pyqz") is after.corrected
    with pytest.raises(ValueError, match="signed"):
        after.raw.broadcast(dict(valid=np.ones(5, np.uint16)))
    masks["KEEP"] = masks["KEEP"].astype(np.uint8)
    with pytest.raises(ValueError, match="KEEP"):
        prepare_inputs(bins, raw, corrected, masks)
