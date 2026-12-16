"""Small gas images and spectra for the two independent EW estimators."""

import json

from astropy.io import fits
import numpy as np
import pytest


def inputs(folder, *, bins, flux, velocity, spectrum, start=6564., step=1.,
           ctype="WAVE", unit="Angstrom", z=0., velocity_unit="km/s", line="HA6562",
           flux_unit="erg s-1 cm-2", continuum_unit="erg s-1 cm-2 Angstrom-1",
           compressed=False, cd=False):
    suffix = ".fits.gz" if compressed else ".fits"
    gas = folder / ("gas" + suffix)
    cont = folder / ("continuum" + suffix)
    table = folder / "new_redshifts"
    table.write_text(f"# systemic redshift\nIC3392 {z}\n")
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CUNIT1="deg", CUNIT2="deg",
                            CRPIX1=1., CRPIX2=1., CRVAL1=107., CRVAL2=3.,
                            CDELT1=-.0001, CDELT2=.0001))
    if cd:
        grid["CD1_1"] = grid.pop("CDELT1")
        grid["CD2_2"] = grid.pop("CDELT2")
    observed = fits.ImageHDU(np.array(flux, dtype=float), header=grid, name=line + "_FLUX")
    observed.header["BUNIT"] = flux_unit
    speed = fits.ImageHDU(np.array(velocity, dtype=float), header=grid, name=line + "_VEL")
    speed.header["BUNIT"] = velocity_unit
    corrected = fits.ImageHDU(observed.data * 100., header=grid, name="HA6562_FLUX_CORR")
    fits.HDUList([fits.PrimaryHDU(), corrected, observed, speed]).writeto(gas)
    data = fits.ImageHDU(np.array(spectrum, dtype=float), header=grid, name="DATA")
    data.header.update(CTYPE3=ctype, CUNIT3=unit, CRVAL3=start, CDELT3=step, CRPIX3=1.,
                       BUNIT=continuum_unit)
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.ones((1, 1))), data]).writeto(cont)
    return dict(cube="IC3392", gas_path=gas, continuum_path=cont, redshift_path=table,
                bins=np.array(bins, dtype=float), grid=grid)


def test_flat_rest_window_is_inclusive_and_does_not_require_stellar_maps(tmp_path):
    from sigmango.ew import compute_ew

    spectrum = np.full((15, 2, 3), 2.)
    spectrum[1, 0, 0] = np.nan
    spectrum[2, 0, 1] = np.inf
    case = inputs(tmp_path, bins=[[0, 0, 5], [18, -1, np.nan]],
                  flux=[[6., np.nan, 8.], [-4., 9., 11.]], velocity=np.zeros((2, 3)),
                  spectrum=spectrum, start=6557.6)
    images, meta = compute_ew(**case)
    assert set(images) == {"OBS_HA6562_FLUX", "CONT_HA_MEAN", "CONT_HA_NPIX", "PROXY_EWHA"}
    np.testing.assert_equal(images["OBS_HA6562_FLUX"], [[6., 6., 8.], [-4., np.nan, np.nan]])
    np.testing.assert_equal(images["CONT_HA_MEAN"], [[2., 2., 2.], [2., np.nan, np.nan]])
    np.testing.assert_equal(images["CONT_HA_NPIX"], [[28, 28, 15], [15, 0, 0]])
    assert images["CONT_HA_NPIX"].dtype == np.int32
    np.testing.assert_equal(images["PROXY_EWHA"], [[3., 3., 4.], [-2., np.nan, np.nan]])
    assert meta["redshift"] == 0. and meta["source"] == "DATA"
    assert not meta["window_is_air"]
    assert (meta["rest_low_a"], meta["rest_high_a"]) == (6557.6, 6571.6)
    assert meta["nwave_window"] == 15 and meta["nbin_z"] == 3
    assert not meta["legacy_int16_overflow"]
    json.dumps(meta, allow_nan=False)


def test_r_band_converts_magnitudes_before_binning_and_does_not_change_proxy(tmp_path):
    from sigmango.ew import compute_ew

    case = inputs(tmp_path, bins=[[0., 0., 9.]], flux=[[100., 50., np.nan]],
                  velocity=[[np.nan, 0., np.nan]], spectrum=[[[2., 4., 11.]]],
                  line="HALPHA6563", flux_unit="10^-20 erg s-1 cm-2",
                  continuum_unit="10**(-20)angstrom**(-1).cm**(-2).erg.s**(-1)",
                  compressed=True)
    base, _ = compute_ew(**case)
    images, meta = compute_ew(**case, magnitude_r=np.array([[22.5, 20., np.nan]]))
    assert set(images) == set(base) | {"OBS_R_FLUX", "CONT_HA_RBAND", "PSEUDO_EWHA"}
    for name, values in base.items():
        np.testing.assert_equal(images[name], values)
    np.testing.assert_equal(images["OBS_R_FLUX"], [[5.5, 5.5, np.nan]])
    cont = 5.5 * 3.631e-29 * 2.99792458e18 / (6562.8 ** 2)
    assert images["CONT_HA_RBAND"][0, 0] == cont
    assert images["PSEUDO_EWHA"][0, 0] == 75. * 1e-20 / cont
    assert images["PROXY_EWHA"][0, 0] == 75. * 1e-20 / ((2. * 1e-20 + 4. * 1e-20) / 2.)
    assert meta["flux_extension"] == "HALPHA6563_FLUX"
    assert meta["velocity_extension"] == "HALPHA6563_VEL"
    assert meta["flux_to_cgs"] == meta["continuum_to_cgs"] == 1e-20
    with pytest.raises(ValueError, match="MAGNITUDE_R_UNCORRECTED"):
        compute_ew(**case, magnitude_r=np.ones((2, 3)))


def test_explicit_redshift_prefers_combined_id_then_requires_both_members(tmp_path):
    from sigmango.ew import compute_ew

    case = inputs(tmp_path, bins=[[0.]], flux=[[3.]], velocity=[[np.nan]], spectrum=[[[1.]]])
    case["cube"] = "ngc 4567_8"
    table = tmp_path / "new_redshifts.txt"
    case["redshift_path"] = table
    table.write_text("Galaxy_ID,selected_redshift\nNGC 4567,0.0002\nNGC4568,0.0004\nNGC4567_8,0.0001\n")
    assert compute_ew(**case)[1]["redshift"] == .0001
    table.write_text("NGC4567 0.0002\nNGC4568 0.0004\n")
    _, meta = compute_ew(**case)
    assert meta["redshift"] == np.mean([.0002, .0004])
    assert meta["redshift_ids"] == ["NGC4567", "NGC4568"]
    table.write_text("NGC4567 0.0002\n")
    with pytest.raises(KeyError, match="NGC4568"):
        compute_ew(**case)
    for value in ("nan", "-1", "inf"):
        table.write_text(f"NGC4567_8 {value}\n")
        with pytest.raises(ValueError, match="redshift"):
            compute_ew(**case)


def test_bin_velocities_shift_the_window_and_scale_rest_flux(tmp_path):
    from sigmango.ew import compute_ew

    wave = np.arange(6550., 6600.)
    levels = np.arange(1., len(wave)+1.)
    spectrum = np.broadcast_to(levels[:, None, None], (len(wave), 1, 3))
    case = inputs(tmp_path, bins=[[2., 2., 9.]], flux=[[1., 3., 2.]],
                  velocity=[[50000., 150000., np.nan]], velocity_unit="m/s",
                  spectrum=spectrum, start=wave[0], z=.001)
    images, meta = compute_ew(**case)
    c = 299792.458
    v = c * ((1.001**2 - 1) / (1.001**2 + 1))
    beta = (v + 100.) / c
    local = np.sqrt((1. + beta) / (1. - beta))
    expected = []
    for factor in (local, local, 1.001):
        match = levels[(wave >= 6557.6 * factor) & (wave <= 6571.6 * factor)]
        expected.append(np.mean(match * factor))
    np.testing.assert_allclose(images["CONT_HA_MEAN"], [expected], rtol=1e-15)
    assert expected[0] > expected[2]
    assert meta["velocity_to_kms"] == .001 and meta["fallback_velocity_bins"] == 1
    assert meta["z_max"] == local - 1 and meta["z_min"] == .001


def test_descending_air_axis_in_nm_uses_the_air_window(tmp_path):
    from sigmango.ew import compute_ew

    spectrum = np.arange(22., dtype=float).reshape(-1, 1, 1)
    case = inputs(tmp_path, bins=[[0.]], flux=[[3.]], velocity=[[0.]], spectrum=spectrum,
                  start=657.4, step=-.1, ctype="AWAV", unit="nm")
    images, meta = compute_ew(**case)
    assert meta["window_is_air"] and meta["wavelength_to_angstrom"] == 10.
    assert 6555.7 < meta["rest_low_a"] < 6555.9 and 6569.7 < meta["rest_high_a"] < 6569.9
    # Samples at 6569, 6568, ... 6556 Angstrom.
    assert images["CONT_HA_NPIX"].item() == 14
    assert images["CONT_HA_MEAN"].item() == np.mean(np.arange(5., 19.))


@pytest.mark.parametrize("unit, factor", [("AA", 1.), ("nanometers", 10.), ("micron", 1e4)])
def test_legacy_spectral_unit_spellings_do_not_break_celestial_check(tmp_path, unit, factor):
    from sigmango.ew import compute_ew

    case = inputs(tmp_path, bins=[[0.]], flux=[[4.]], velocity=[[0.]], spectrum=[[[2.]]],
                  start=6564. / factor, step=1. / factor, unit=unit)
    images, meta = compute_ew(**case)
    assert images["PROXY_EWHA"].item() == 2.
    assert meta["spectral_cunit"] == unit and meta["wavelength_to_angstrom"] == factor


def test_unnamed_continuum_with_wavelength_on_first_fits_axis(tmp_path):
    from sigmango.ew import compute_ew

    spectrum = np.arange(80., dtype=float).reshape(40, 1, 2)
    case = inputs(tmp_path, bins=[[1., 3.]], flux=[[3., 8.]], velocity=[[0., 0.]],
                  spectrum=spectrum, cd=True)
    hdu = fits.ImageHDU(np.moveaxis(spectrum, 0, -1))
    for key, value in case["grid"].items():
        hdu.header[key.replace(key[-1], str(int(key[-1]) + 1))] = value
    hdu.header.update(CTYPE1="WAVE", CUNIT1="Angstrom", CRVAL1=6550., CRPIX1=2., CD1_1=1.)
    case["continuum_path"] = tmp_path / "axis1.fits"
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(case["continuum_path"])
    images, meta = compute_ew(**case)
    assert meta["source"] == "HDU1" and meta["spectral_fits_axis"] == 1
    np.testing.assert_equal(images["CONT_HA_MEAN"], spectrum[9:23].mean(axis=0))


def test_nonpositive_continuum_is_measured_and_missing_samples_are_excluded(tmp_path):
    from sigmango.ew import compute_ew

    case = inputs(tmp_path, bins=[[0., 1., 2., 3.]], flux=[[8., 8., 8., 8.]],
                  velocity=[[0., 0., 0., 1500.]], spectrum=[[[0., np.nan, -1., 7.]]])
    images, _ = compute_ew(**case)
    np.testing.assert_equal(images["CONT_HA_NPIX"], [[1, 0, 1, 0]])
    np.testing.assert_equal(images["CONT_HA_MEAN"], [[0., np.nan, -1., np.nan]])
    assert np.isnan(images["PROXY_EWHA"]).all()


def test_counts_cannot_wrap_at_signed_int16_limit(tmp_path):
    from sigmango.ew import compute_ew

    a = np.ones((128, 256))
    case = inputs(tmp_path, bins=np.zeros_like(a), flux=a, velocity=a, spectrum=a[None])
    images, meta = compute_ew(**case)
    assert np.all(images["CONT_HA_NPIX"] == 32768)
    assert meta["count_dtype"] == "int32" and meta["legacy_int16_overflow"]


@pytest.mark.parametrize("case_name", ["outside", "shape", "truncated", "grid", "unit", "superluminal"])
def test_invalid_continuum_fails_explicitly(tmp_path, case_name):
    from sigmango.ew import compute_ew

    case = inputs(tmp_path, bins=[[0.]], flux=[[2.]], velocity=[[3.e5 if case_name == "superluminal" else 0.]],
                  spectrum=np.ones((1000 if case_name == "truncated" else 40,
                                    2 if case_name == "shape" else 1, 1)),
                  start=4500. if case_name == "outside" else 6560.,
                  unit="Hz" if case_name == "unit" else "Angstrom")
    if case_name == "truncated":
        path = case["continuum_path"]
        with path.open("r+b") as handle:
            handle.truncate(path.stat().st_size - 2880)
    if case_name == "grid":
        with fits.open(case["continuum_path"], mode="update") as hdus:
            hdus["DATA"].header["CRPIX1"] += .5
    reason = dict(outside="window", shape="shape", truncated="truncated", grid="celestial",
                  unit="wavelength unit", superluminal="velocity")
    with pytest.raises(ValueError, match=reason[case_name]):
        compute_ew(**case)
