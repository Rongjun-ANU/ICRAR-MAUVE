"""Synthetic MUSE cubes for the variance-based Bessell-R estimator."""

import gzip
import json

from astropy import units as u
from astropy.io import fits
import numpy as np
import pytest
from speclite import filters

from sigmango.io.inputs import Layout, observed_cube
from sigmango.surveys.mauve import Run


WAVE = np.arange(4700., 9501., 50.)
FLUX = "10**-20 Angstrom-1 cm-2 erg s-1"
VAR = "10**-40 Angstrom-2 cm-4 erg2 s-2"
PHANGS = "10**(-20)angstrom**(-1).cm**(-2).erg.s**(-1)"
PHANGS_VAR = "10**(-40)angstrom**(-2).cm**(-4).erg**2.s**(-2)"
UNIT = 1e-20 * u.erg / (u.s * u.cm**2 * u.AA)
MAG = "MAGNITUDE_R_UNCORRECTED"


def cube(path, data, stat=None, *, bunit=FLUX, stat_bunit=VAR, nm=False, stat_cards=None):
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CUNIT1="deg", CUNIT2="deg",
                            CRPIX1=1., CRPIX2=1., CRVAL1=107., CRVAL2=3.,
                            CDELT1=-.0001, CDELT2=.0001))
    header = grid.copy()
    header.update(CTYPE3="AWAV", CUNIT3="nm" if nm else "Angstrom",
                  CRVAL3=475. if nm else 4750., CRPIX3=2., CDELT3=5. if nm else 50.)
    flux = fits.ImageHDU(data, header=header, name="DATA")
    if bunit is not None:
        flux.header["BUNIT"] = bunit
    hdus = [fits.PrimaryHDU(), flux]
    if stat is not None:
        variance = fits.ImageHDU(stat, header=header, name="STAT")
        variance.header.update(stat_cards or {})
        if stat_bunit is not None:
            variance.header["BUNIT"] = stat_bunit
        hdus.append(variance)
    fits.HDUList(hdus).writeto(path)
    return grid


def flat(levels):
    a = np.asarray(levels, dtype=np.float32)
    return np.broadcast_to(a, (len(WAVE), *a.shape)).copy()


def coefficients():
    # Independent full matrix. Production evaluates the same operator in chunks.
    response = filters.load_filter("bessell-R")
    return response.get_ab_maggies(np.eye(WAVE.size) * UNIT, wavelength=WAVE * u.AA)


@pytest.mark.parametrize("name", ["NGC4254", "NGC4321", "NGC4535"])
@pytest.mark.parametrize("fixed_suffix", [".fits.gz", ".fits"])
def test_phangs_fixed_precedes_native_and_supports_either_compression(tmp_path, name, fixed_suffix):
    from sigmango.stellar.photometry import compute_photometry

    layout = Layout.from_workspace(Run(name, "7000"), tmp_path)
    layout.cubes.mkdir(parents=True)
    native_suffix = ".fits.gz" if fixed_suffix == ".fits" else ".fits"
    stem = name + "_PHANGS_DATACUBE_native"
    native = layout.cubes / (stem + native_suffix)
    fixed = layout.cubes / (stem + "_fixed" + fixed_suffix)
    grid = cube(native, flat([[2.]]), bunit=PHANGS, nm=True)
    assert observed_cube(layout, []) == native
    cube(fixed, flat([[3.]]), flat([[4.]]), bunit=PHANGS, stat_bunit=PHANGS_VAR, nm=True)
    notes = []
    chosen = observed_cube(layout, notes)
    assert chosen == fixed and fixed.name in notes[0] and native.name in notes[0]
    images, meta = compute_photometry(chosen, np.zeros((1, 1)), grid)
    assert images[MAG].item() == np.float32(-2.5 * np.log10(3 * coefficients().sum()))
    assert meta["bunit"] == PHANGS and meta["stat_bunit"] == PHANGS_VAR
    assert meta["has_stat"] and images["PHOT_USE_STAT"].item()
    assert str(tmp_path) not in json.dumps(meta, allow_nan=False)


@pytest.mark.parametrize("stat_status", ["missing", "shape_mismatch"])
def test_missing_or_misaligned_stat_is_an_error(tmp_path, stat_status):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "stat.fits.gz"
    data = flat([[1., 3.]])
    grid = cube(path, data, None if stat_status == "missing" else data[:, :, :1])
    with pytest.raises(ValueError, match="STAT"):
        compute_photometry(path, np.zeros((1, 2)), grid)


def test_valid_flux_without_usable_stat_keeps_photometry_and_has_no_error(tmp_path):
    from sigmango.stellar.photometry import compute_photometry

    layout = Layout.from_workspace(Run("IC3392", "8900"), tmp_path)
    layout.cubes.mkdir(parents=True)
    path = layout.cubes / "IC3392_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits.gz"
    data = flat([[2., 6., 12., 4.], [0., -2., np.nan, np.inf]])
    stat = np.full_like(data, np.nan)
    grid = cube(path, data, stat)
    bins = np.array([[1001., 1001., -1., 9.], [1001., 4., np.nan, 9.]])
    images, meta = compute_photometry(observed_cube(layout, []), bins, grid, row_block_size=1)
    assert set(images) == {MAG, MAG + "_ERR", "PHOT_VALID", "PHOT_BIN_VALID", "PHOT_USE_STAT"}
    for name, array in images.items():
        assert array.shape == bins.shape
        assert array.dtype == (np.float32 if name.startswith("MAG") else bool)
    np.testing.assert_equal(images["PHOT_VALID"], [[1, 1, 1, 1], [0, 0, 0, 0]])
    np.testing.assert_equal(images["PHOT_BIN_VALID"], [[1, 1, 0, 1], [0, 0, 0, 0]])
    assert not images["PHOT_USE_STAT"].any()
    expected = np.float32(-2.5 * np.log10(4. * coefficients().sum()))
    nan = np.nan
    np.testing.assert_equal(images[MAG], [[expected, expected, nan, expected], [nan] * 4])
    assert np.isnan(images[MAG + "_ERR"]).all()
    assert meta["has_stat"] and meta["missing_stat_bins"] == 2
    assert meta["total_flux_uncorrected"] == pytest.approx(
        24. * coefficients().sum() * 3631e-23, rel=1e-13, abs=0.)
    assert meta["total_flux_unit"] == "erg s-1 cm-2 Hz-1"
    assert meta["filter"] == "bessell-R" and meta["effective_um"] == .64


def test_stat_preference_is_per_bin_with_its_own_count_and_zero_is_valid(tmp_path):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "test.fits"
    data = flat([[2., 4., 6., 3., 9., 5.]])
    stat = flat([[4., 5., -1., np.nan, np.inf, 0.]])
    grid = cube(path, data, stat)
    bins = np.array([[0., 0., 0., 4., 4., 5.]])
    images, meta = compute_photometry(path, bins, grid)
    np.testing.assert_equal(images["PHOT_USE_STAT"], [[1, 1, 1, 0, 0, 1]])
    c = coefficients()
    from_stat = np.float32(2.5 / np.log(10.) * np.sqrt((4. + 5.) * (c**2).sum()) / 2. / (4. * c.sum()))
    np.testing.assert_equal(images[MAG + "_ERR"], [[from_stat] * 3 + [np.nan] * 2 + [0.]])
    assert meta["stat_pixels"] == 3 and meta["stat_bins"] == 2 and meta["missing_stat_bins"] == 1


def test_ao_gap_renormalizes_flux_and_variance_by_retained_flux_support(tmp_path):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "gap.fits.gz"
    data, stat = flat([[3., 2., 5., 2.]]), flat([[9., 4., 1., 1.]])
    data[:, 0, 0] = np.arange(WAVE.size)
    data[(WAVE >= 5850) & (WAVE <= 5950), 0, 0] = np.nan
    stat[WAVE == 6100, 0, 0] = -1.
    data[(WAVE >= 5950) & (WAVE <= 6250), 0, 1] = np.nan
    stat[(WAVE >= 5950) & (WAVE <= 6250), 0, 2] = np.nan
    data[WAVE < 5100, 0, 3] = np.nan
    grid = cube(path, data, stat)
    images, meta = compute_photometry(path, np.arange(4.).reshape(1, 4), grid)
    c = coefficients()
    support = c[np.isfinite(data[:, 0, 0])].sum() / c.sum()
    assert .90 < support < 1.
    maggies = np.nansum(c * data[:, 0, 0]) / support
    var = np.sum(c**2 * np.maximum(stat[:, 0, 0], 0.)) / support**2
    assert images[MAG][0, 0] == np.float32(-2.5 * np.log10(maggies))
    assert images[MAG + "_ERR"][0, 0] == np.float32(2.5 / np.log(10.) * np.sqrt(var) / maggies)
    assert np.isnan(images[MAG][0, 1]) and np.isnan(images[MAG + "_ERR"][0, 2])
    np.testing.assert_equal(images["PHOT_VALID"], [[1, 0, 1, 1]])
    np.testing.assert_equal(images["PHOT_USE_STAT"], [[1, 0, 0, 1]])
    assert meta["strict_allfinite_pixels"] == 2 and meta["accepted_support_pixels"] == 3
    assert meta["min_filter_support_fraction"] == .90


def test_absent_units_record_the_frozen_assumptions_and_empty_bins_stay_empty(tmp_path):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "no-units.fits"
    grid = cube(path, flat([[np.nan]]), flat([[1.]]), bunit=None, stat_bunit=None)
    images, meta = compute_photometry(path, np.array([[1.]]), grid)
    assert meta["assumed_units"] == ["DATA", "STAT"]
    assert meta["total_flux_uncorrected"] == 0.
    assert np.isnan(images[MAG]).all() and np.isnan(images[MAG + "_ERR"]).all()
    assert not images["PHOT_VALID"].any() and not images["PHOT_USE_STAT"].any()
    json.dumps(meta, allow_nan=False)


def test_gzip_stream_never_rewinds_between_blocks_or_extensions(tmp_path, monkeypatch):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "sequential.fits.gz"
    data = flat(np.ones((19, 3)))
    grid = cube(path, data, data)
    original = gzip.GzipFile.seek

    def require_forward(stream, offset, whence=0):
        before = original(stream, 0, 1)
        position = original(stream, offset, whence)
        assert position >= before
        return position

    monkeypatch.setattr(gzip.GzipFile, "seek", require_forward)
    images, _ = compute_photometry(path, np.zeros(data.shape[1:]), grid, row_block_size=2)
    assert images["PHOT_USE_STAT"].all()


def test_wavelength_on_a_spatial_axis_cannot_be_used_as_the_leading_cube_dimension(tmp_path):
    from sigmango.stellar.photometry import compute_photometry

    grid = cube(tmp_path / "source.fits", flat([[1.]]))
    hdu = fits.ImageHDU(flat([[1.]]), name="DATA")
    for key, value in grid.items():
        hdu.header[key[:-1] + str(int(key[-1]) + 1)] = value
    hdu.header.update(CTYPE1="WAVE", CUNIT1="Angstrom", CRPIX1=1., CRVAL1=4700., CDELT1=50.)
    path = tmp_path / "swapped.fits"
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
    with pytest.raises(ValueError, match="third FITS axis"):
        compute_photometry(path, np.array([[1.]]), grid)


@pytest.mark.parametrize("suffix", [".fits", ".fits.gz"])
def test_reject_truncated_fits_even_after_last_filter_plane(tmp_path, suffix):
    from sigmango.stellar.photometry import compute_photometry

    complete = tmp_path / "full.fits"
    data = flat([[1.]])
    grid = cube(complete, data, data)
    broken = tmp_path / ("short" + suffix)
    payload = complete.read_bytes()[:-1]
    broken.write_bytes(gzip.compress(payload) if suffix.endswith("gz") else payload)
    with pytest.raises(ValueError, match="Truncated"):
        compute_photometry(broken, np.array([[1.]]), grid)


@pytest.mark.parametrize("case, message", [
    ("bunit", "BUNIT"), ("scale", "BUNIT"), ("stat_bunit", "BUNIT"),
    ("sky", "celestial"), ("stat_sky", "celestial"),
    ("stat_wave", "wavelength"), ("shape", "shape"), ("range", "[Ww]avelength"),
])
def test_refuse_inconsistent_physical_inputs(tmp_path, case, message):
    from sigmango.stellar.photometry import compute_photometry

    path = tmp_path / "bad.fits"
    data = flat([[2.]])[:40 if case == "range" else None]
    stat_cards = {"stat_sky": {"CRVAL1": 42.}, "stat_wave": {"CRVAL3": 4800.}}.get(case)
    bunit = {"bunit": "Jy", "scale": "1e-17 erg s-1 cm-2 Angstrom-1"}.get(case, FLUX)
    grid = cube(path, data, data, bunit=bunit,
                stat_bunit=FLUX if case == "stat_bunit" else VAR, stat_cards=stat_cards)
    if case == "sky":
        grid["CRVAL2"] += .1
    with pytest.raises(ValueError, match=message):
        compute_photometry(path, np.zeros((1, 2) if case == "shape" else (1, 1)), grid)
