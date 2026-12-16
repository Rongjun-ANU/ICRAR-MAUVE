"""Exercise the pinned Ke01 calculations on synthetic 7000 gas products."""

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from scripts.consumer_rules import NOTEBOOKS, PAIR_SEG
from scripts.consumer_trace import notebook_cells


@pytest.fixture(scope="module")
def cells():
    name, checksum = NOTEBOOKS["ke"]
    notebook = Path(__file__).resolve().parents[3] / name
    if not notebook.is_file():
        pytest.skip("Local Ke01 notebook unavailable")
    return notebook_cells(notebook, checksum)


def synthetic(folder, cube):
    gas = folder / f"{cube}_gas_bin_maps_further.fits"
    mask = folder / f"{cube}_mask.fits"
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                            CRVAL1=125., CRVAL2=14., CDELT1=-1/3600., CDELT2=1/3600.))
    # Bin 1 has two equally close partners. Bins 4 and 7 each have one.
    ids = np.tile([0., 1., 2., -1., 4., 5., -1., 7., 8., -1., 10.], (3, 1))
    primary = fits.PrimaryHDU()
    primary.header.update(CUT_SN=4., NOISE=25., DIST_MPC=17.)
    hdus = [primary, fits.ImageHDU(ids, header=grid, name="BIN_ID")]
    corrected = {
        "HA6562": 100., "HB4861": 100.,
        "NII6583": [10., 80., 15., 0., 90., 20., 0., 100., 25., 0., 25.],
        "OIII5006": [25., 400., 40., 0., 500., 60., 0., 600., 80., 0., 70.],
        "SII6716": [6., 25., 9., 0., 30., 10., 0., 35., 11., 0., 11.],
        "SII6730": [6., 25., 9., 0., 30., 10., 0., 35., 11., 0., 11.],
    }
    for line, values in corrected.items():
        errors = np.broadcast_to([[5.], [6.], [7.]], ids.shape).copy()
        errors[1, 0] = 1000.  # removed by the spatial mask
        if line == "SII6730":
            errors[:, -1] = 100.  # raw detection fails despite positive corrected flux
        for suffix, image in (("_FLUX", 30.), ("_FLUX_ERR", errors), ("_FLUX_CORR", values)):
            hdus.append(fits.ImageHDU(np.broadcast_to(image, ids.shape).copy(),
                                      header=grid, name=line + suffix))
    fits.HDUList(hdus).writeto(gas)
    excluded = np.zeros_like(ids, dtype="i2")
    excluded[1, 0] = 1
    table = fits.BinTableHDU.from_columns(
        [fits.Column(name="MASK", format="I", array=excluded.ravel())], name="MASKFILE")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(mask)
    paths = dict(gas=gas, mask=mask)
    if cube == "NGC4567_8":
        labels = np.where(ids < 6, 1, 2).astype("i2")
        labels[1, 0] = 2   # masked spaxel cannot change ownership of bin 0
        labels[1, -1] = 1  # mixed bin 10 must disappear
        paths["segmentation"] = folder / PAIR_SEG
        fits.PrimaryHDU(labels, header=grid).writeto(paths["segmentation"])
    return paths


def test_modified_source_rejected_before_execution(tmp_path):
    from scripts.ke01_check import run_ke01

    marker = tmp_path / "unexpected"
    with pytest.raises(ValueError, match="Ke01"):
        run_ke01({4: f"open({str(marker)!r}, 'w').close()"}, {})
    assert not marker.exists()


@pytest.mark.parametrize("cube", ["IC3392", "NGC4567_8"])
def test_ke01_corrected_ratios_masked_errors_and_shared_weights(cells, tmp_path, cube):
    from scripts.ke01_check import run_ke01

    paths = synthetic(tmp_path, cube)
    before = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    result = run_ke01(cells, paths)
    assert before == {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    assert all(isinstance(a, np.ndarray) and a.dtype.kind in "bifu" for a in result.values())
    pair = cube == "NGC4567_8"
    bins = [0, 1, 2, 4, 5, 7, 8] + ([] if pair else [10])
    np.testing.assert_array_equal(result["bin_id"], bins)
    np.testing.assert_array_equal(result["npix"], [2] + [3] * (len(bins) - 1))
    np.testing.assert_array_equal(result["bin_component"], [1]*5 + [2]*2 if pair else [0]*8)
    assert result["good_pixels"].sum() == 23
    assert result["selected_pixels"].sum() == (20 if pair else 23)
    np.testing.assert_array_equal(result["pixel_id"], np.flatnonzero(result["selected_pixels"]))
    assert 11 not in result["pixel_id"]
    np.testing.assert_array_equal(np.unique(result["pixel_bin_id"]), bins)
    np.testing.assert_array_equal(result["HA6562_error"], np.full(len(bins), 6.))
    np.testing.assert_array_equal(result["HA6562_sn"], np.full(len(bins), 5.))
    np.testing.assert_array_equal(result["N2"][:2], np.log10([.1, .8]))
    np.testing.assert_array_equal(result["S2"][:2], np.log10([.12, .5]))
    np.testing.assert_array_equal(result["O3"][:2], np.log10([.25, 4.]))
    if not pair:
        assert not result["SII6730_detected"][-1] and np.isnan(result["S2"][-1])
        assert np.isfinite(result["O3"][-1])
    components = [1, 1, 1, 2] if pair else [0] * 4
    np.testing.assert_array_equal(result["strict_pairs"],
                                  np.column_stack([components, [3]*4, [1, 1, 4, 7], [0, 2, 5, 8]]))
    assert len(result["mutual_pairs"]) == 8
    assert result["n_galaxies"].item() == (2 if pair else 1)
    assert result["n_spaxels"].item() == 9
    weights = [1.5, 1.5, 3., 3.]
    np.testing.assert_array_equal(result["spaxel_weights"], weights)
    selected = np.arange(33).reshape(3, 11)
    np.testing.assert_array_equal(result["anchor_pixel_id"], selected[:, [1, 4, 7]].ravel())
    refs = selected[:, [0, 2, 5, 8]].ravel()
    np.testing.assert_array_equal(result["reference_pixel_id"], refs[refs != 11])
    assert result["anchor_pixels"].sum() == result["spaxel_weights"].sum()
    assert not np.any(result["reference_pixels"] & ~result["selected_pixels"])
    x, y = np.log10([.8, .8, .9, 1.]), np.log10([.1, .15, .2, .25])
    cov = np.cov(x, y, aweights=weights)
    assert result["pooled_N2_correlation"].item() == cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])
    fit = np.polyval(np.polyfit(x, y, 1, w=np.sqrt(weights)), np.linspace(x.min(), x.max(), 300))
    np.testing.assert_array_equal(result["pooled_N2_linear_fit"], fit)


def test_change_in_raw_error_changes_strict_support(cells, tmp_path):
    from scripts.ke01_check import run_ke01

    paths = synthetic(tmp_path, "IC3392")
    with fits.open(paths["gas"], mode="update") as hdus:
        hdus["SII6730_FLUX_ERR"].data[:, 4] = 90.
    observed = run_ke01(cells, paths)
    assert observed["n_spaxels"].item() == 6
    assert not np.any(observed["strict_pairs"][:, 2] == 4)


def test_pair_must_use_aligned_primary_segmentation(cells, tmp_path):
    from scripts.ke01_check import run_ke01

    paths = synthetic(tmp_path, "NGC4567_8")
    with fits.open(paths["segmentation"], mode="update") as hdus:
        hdus[0].header["CRPIX1"] += 1.
    with pytest.raises(ValueError, match="align"):
        run_ke01(cells, paths)
