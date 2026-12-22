"""A direct check of the units, propagation, and per-pixel mass support."""

from astropy.io import fits
import numpy as np
import pytest

from sigmango.config import StellarSettings
from sigmango.stellar.mass import calculate_mass, read_attenuation


def sky(scale=1.):
    return fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                            CRVAL1=131., CRVAL2=4., CDELT1=-scale/3600, CDELT2=1/3600))


def photometry():
    mag = np.array([[20., 20., 19., 19., np.nan, np.nan]], np.float32)
    err = np.array([[.1, .1, .1, np.nan, np.nan, np.nan]], np.float32)
    return dict(MAGNITUDE_R_UNCORRECTED=mag, MAGNITUDE_R_UNCORRECTED_ERR=err,
                PHOT_VALID=np.array([[1,1,1,1,1,0]], bool), PHOT_BIN_VALID=np.isfinite(mag),
                PHOT_USE_STAT=np.array([[1,0,1,0,0,0]], bool))


def test_attenuation_alignment_and_error_aliases(tmp_path):
    p = tmp_path / "SFH_maps.fits"
    image = fits.ImageHDU(np.zeros((1, 6)), header=sky(), name="EBV")
    fits.HDUList([fits.PrimaryHDU(), image]).writeto(p)
    ebv, err, name = read_attenuation(p, (1, 6), sky())
    assert ebv.dtype == np.float32 and np.isnan(err).all() and name is None
    with pytest.raises(ValueError):
        read_attenuation(p, (1, 6), sky(2.))
    with fits.open(p, mode="append") as hdus:
        hdus.append(fits.ImageHDU(np.full((1, 6), .1), header=sky(), name="EBV_STD"))
    ebv, err, name = read_attenuation(p, (1, 6), sky())
    assert name == "EBV_STD" and err.dtype == np.float32
    with fits.open(p, mode="append") as hdus:
        hdus.append(fits.ImageHDU(np.zeros((1, 6)), header=sky(), name="EBV_ERR"))
    with pytest.raises(ValueError):
        read_attenuation(p, (1, 6), sky())


@pytest.mark.parametrize("inc,scale,factor", [(0., 2., 1.), (90., .2, .2), (None, 1., 1.)])
def test_mass_and_uncertainty(inc, scale, factor):
    data = photometry()
    ebv = np.array([[0., .1, np.nan, .1, 0., 0.]], np.float32)
    err = np.array([[np.nan, .03, .01, .03, np.nan, .03]], np.float32)
    ml = np.array([[2., 2., 1., 2., np.nan, 2.]], np.float32)
    images, meta = calculate_mass(data, ml, ebv, err, sky(scale), StellarSettings(inclination_deg=inc))
    k = 2.659 * (-1.857 + 1.040 / .64) + 4.05
    corrected = 20. - k * float(ebv[0, 1])
    delta = np.hypot(float(data["MAGNITUDE_R_UNCORRECTED_ERR"][0, 1]), k * float(err[0, 1]))
    luminosity = 10**(-.4 * (corrected - 5*np.log10(16.5e5) - 4.61))
    area = (16500. * np.pi / (180. * 3600.))**2 * scale
    flux = 10**(.4 * (22.5 - corrected))
    expected = dict(MAGNITUDE_R=corrected, MAGNITUDE_R_ERR=delta, FLUX_R_CORR=flux,
                    FLUX_R_CORR_ERR=flux*np.log(10)*.4*delta, L_R=luminosity,
                    L_R_ERR=luminosity*np.log(10)*.4*delta, LOGMSTAR=np.log10(2.*luminosity),
                    LOGMSTAR_ERR=.4*delta, LOGMASS_SURFACE_DENSITY=np.log10(2.*luminosity*factor/area),
                    LOGMASS_SURFACE_DENSITY_ERR=.4*delta)
    for key, ref in expected.items():
        np.testing.assert_allclose(images[key][0, 1], ref, rtol=1.e-13)
        assert np.isnan(images[key][0, [2,4,5]]).all()
    assert np.isfinite(images["ML_R"][0, 5])
    np.testing.assert_equal(images["STELLAR_EBV_ERR_USED"], [[0,1,0,1,0,0]])
    np.testing.assert_allclose(images["MAGNITUDE_R_ERR"][0, [0, 3]], [.1, k * .03])
    assert meta["geometry"]["area_kpc2"] == pytest.approx(area)
    assert meta["geometry"]["inclination_factor"] == pytest.approx(factor)
    totals = meta["integrated"]
    assert totals["mass_spaxels"] == 3
    assert totals["log_mstar"] == pytest.approx(np.log10(np.nansum(10**images["LOGMSTAR"])))
    assert totals["ml_r"] == pytest.approx(2.)
    np.testing.assert_equal(data["MAGNITUDE_R_UNCORRECTED"][0, 1], 20.)


def test_no_supported_pixels_is_an_absent_integral():
    a = np.full((1,6), np.nan, np.float32)
    _, meta = calculate_mass(photometry(), a, a, a, sky(), StellarSettings())
    assert meta["integrated"]["log_mstar"] is None
    assert meta["integrated"]["mass_spaxels"] == 0
    for kwargs in (dict(distance_mpc=0), dict(inclination_deg=92), dict(q0=0.), dict(row_block_size=-2)):
        with pytest.raises(ValueError):
            StellarSettings(**kwargs)


def test_available_mc_and_ebv_terms_enter_both_mass_errors_independently():
    data = photometry()
    ml = np.full((1, 6), 2., dtype=np.float32)
    ml_err = np.array([[np.nan, .4, 0., .2, .4, np.nan]])
    ebv = np.zeros_like(ml)
    ebv_err = np.array([[np.nan, .03, np.nan, np.nan, np.nan, np.nan]])
    args = (data, ml, ebv, ebv_err, sky(), StellarSettings())
    base, _ = calculate_mass(*args)
    images, _ = calculate_mass(*args, ml_err=ml_err)
    mag = np.hypot(.1, .03 * 3.433112)
    expected = [[.04, np.hypot(.4 * mag, .4 / (2 * np.log(10.))), .04, .2 / (2 * np.log(10.)),
                 np.nan, np.nan]]
    for k in ("LOGMSTAR_ERR", "LOGMASS_SURFACE_DENSITY_ERR"):
        np.testing.assert_allclose(images[k], expected)
    for k in ("L_R_ERR", "MAGNITUDE_R_ERR", "FLUX_R_CORR_ERR", "LOGMSTAR"):
        np.testing.assert_equal(images[k], base[k])
    with pytest.raises(ValueError, match="M/L"):
        calculate_mass(*args, ml_err=-ml_err)
