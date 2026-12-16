from astropy.io import fits
import numpy as np
import pytest


def test_checked_edge_padding_preserves_pixel_origin():
    from sigmango.geometry import align_image, check_grid
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=2., CRPIX2=1.,
                            CRVAL1=131., CRVAL2=4., CDELT1=-.0001, CDELT2=.0001))
    small = np.arange(4).reshape(2, 2)
    with pytest.raises(ValueError):
        align_image(small, grid, (3, 3), grid)
    padded = align_image(small, grid, (3, 3), grid, allow_edge=True)
    np.testing.assert_equal(padded[:2, :2], small)
    assert np.isnan(padded[2]).all() and np.isnan(padded[:, 2]).all()
    with pytest.raises(ValueError):
        align_image(small, grid, (1, 2), grid, allow_edge=True)
    with pytest.raises(ValueError):
        align_image(small, grid, (2, 4), grid, allow_edge=True)
    for key, value in (("CRPIX1", 3.), ("CRVAL2", 4.00001), ("CDELT1", .0001),
                       ("RADESYS", "FK5"), ("CTYPE2", "DEC--SIN")):
        other = grid.copy()
        other[key] = value
        if key == "CTYPE2":
            other["CTYPE1"] = "RA---SIN"
        with pytest.raises(ValueError):
            check_grid(other, grid)
    with pytest.raises(ValueError):
        check_grid(fits.Header(), grid)
    extra = grid.copy()
    extra.update(CTYPE3="WAVE", CUNIT3="Angstrom", CRPIX3=1., CRVAL3=4800., CDELT3=1.25)
    check_grid(extra, grid)
    cd = grid.copy()
    cd["CD1_1"] = cd.pop("CDELT1")
    cd["CD2_2"] = cd.pop("CDELT2")
    check_grid(cd, grid)
    cd["CD1_2"] = .00002
    with pytest.raises(ValueError):
        check_grid(cd, grid)
