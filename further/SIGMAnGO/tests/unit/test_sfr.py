import numpy as np
import pytest
from astropy.io import fits

from sigmango.config import GasSettings
from sigmango.nebular.sfr import calculate_sfr


@pytest.mark.parametrize("width,inc,factor", [(1., None, 1.), (2., 0., 1.), (.2, 90., .2)])
def test_sfr_geometry(width, inc, factor):
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=2., CRPIX2=1.,
                            CRVAL1=131., CRVAL2=4., CDELT1=-width / 3600, CDELT2=1/3600))
    values = np.array([[np.nan, 0., 1e5]])
    images, meta = calculate_sfr(values, grid, GasSettings(inclination_deg=inc))
    area = (16500. * np.pi / (180. * 3600.))**2 * width
    lum = 1e-15 * 4 * np.pi * (16.5 * 3.085677581491367e24)**2
    sfr = 5.3e-42 * (.63 / .67) * lum
    density = sfr * factor / area
    np.testing.assert_allclose([meta["area_kpc2"], meta["inclination_factor"]], [area, factor])
    for key, expected in zip(("L_HA", "SFR_HA", "SIGMA_SFR", "LOG_SIGMA_SFR"),
                             (lum, sfr, density, np.log10(density)), strict=True):
        assert np.isnan(images[key][0, 0])
        np.testing.assert_allclose(images[key][0, 2], expected)
    assert np.isneginf(images["LOG_SIGMA_SFR"][0, 1])
