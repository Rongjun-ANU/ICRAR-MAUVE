import numpy as np
import pytest
from astropy.io import fits


def test_two_bins_with_gaps_and_missing_samples():
    from sigmango.nebular.lines import bin_mean

    bins = np.array([[0, 0, 1234567890, 1234567890, -1, np.nan]])
    values = np.array([[10., np.nan, np.nan, np.nan, 42., 19.]])
    np.testing.assert_equal(bin_mean(values, bins, preserve_missing=True),
                            [[10., np.nan, np.nan, np.nan, np.nan, np.nan]])
    np.testing.assert_equal(bin_mean(values, bins, preserve_missing=False),
                            [[10., 10., np.nan, np.nan, np.nan, np.nan]])
    with pytest.raises(ValueError):
        bin_mean(values.T, bins, preserve_missing=True)
    for bad in (np.array([[np.nan, -1]]), np.array([[1.5, 0]]), np.array([[np.inf, 0]])):
        with pytest.raises(ValueError):
            bin_mean(values[:, :2], bad, preserve_missing=True)


def test_input_pairing_and_order_of_masking(tmp_path):
    from sigmango.nebular.lines import read_gas
    from sigmango.regions import BPT_LINES

    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                            CRVAL1=130., CRVAL2=1., CDELT1=-.0001, CDELT2=.0001))
    def image(key, values):
        return fits.ImageHDU(np.array([values], dtype=float), header=grid, name=key)
    hdus = [fits.PrimaryHDU(), image("BIN_ID", [5, 6, 7]), image("V_STARS2", [2, 4, 6])]
    for line in (*BPT_LINES, "OII7318"):
        hdus.extend((image(line.lower() + "_flux", [10, 20, 30]),
                     image(line + "_FLUX_ERR", [2, 4, 3])))
    hdus.append(image("NII5754_FLUX", [10, 2, 6]))  # orphaned optional line
    path = tmp_path / "gas.fits.gz"
    fits.HDUList(hdus).writeto(path)
    bins = np.array([[0., 0., 12.]])
    keep = np.array([[True, False, True]])
    product = read_gas(path, {"GAS": {"LMIN": 4800, "LMAX": 7000}}, bins, grid, keep)
    assert set(product.raw) == set(BPT_LINES)
    np.testing.assert_equal(product.gas_ids, [[5., 6., 7.]])
    np.testing.assert_equal(product.raw["HA6562"][0], [[15., np.nan, 30.]])
    np.testing.assert_equal(product.raw["HA6562"][1], [[3., np.nan, 3.]])
    np.testing.assert_equal(product.velocity, [[3., np.nan, 6.]])
    assert product.coverage.reason("NII5754") == "missing error"
    assert product.coverage.reason("OII7318") == "outside wavelength range"
