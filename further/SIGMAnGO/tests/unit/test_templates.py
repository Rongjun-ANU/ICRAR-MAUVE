"""LIGHT normalisation, grid identity and the numerical preparation of SSPs."""

from astropy.io import fits
import numpy as np
import pytest

from sigmango.stellar.templates import (
    light_to_r, load_library, log_rebin, match_photometry, prepare, read_fit, resolution,
)


def test_light_fractions_and_rescaling():
    w = np.array([[1., 2., 0.], [0., 0., 9.]])
    ml, fractions = light_to_r(w, [1., 10., 80.], [2., 1., 1.], [8., 2., 1.])
    np.testing.assert_allclose(fractions, [[.2, .8, 0.], [0., 0., 1.]])
    np.testing.assert_allclose(ml, [8.2, 80.])
    other, f = light_to_r(w * [[20.], [.4]], [1., 10., 80.], [4., 4., 6.], [16., 8., 6.])
    np.testing.assert_allclose(ml, other)
    np.testing.assert_allclose(f, fractions)
    for invalid in ([[0., 0.]], [[1., -1.]], [[1., np.nan]], [[1.]]):
        with pytest.raises(ValueError):
            light_to_r(invalid, [2., 4.], [1., 2.], [5., 8.])
    for invalid in (0., np.nan, -1.):
        with pytest.raises(ValueError):
            light_to_r([[1.]], [1.], [1.], [invalid])


def _template(path, scale=1., start=4400.):
    fits.PrimaryHDU(np.linspace(1., 4., 1001) * scale,
                    header=fits.Header(dict(CRVAL1=start, CDELT1=1.))).writeto(path)


def test_ssp_order_duplicate_incomplete_grid_and_inconsistent_wavelengths(tmp_path):
    a = tmp_path / "Ech1.30Zm0.25T01.0000_iTp0.00_baseFe.fits"
    b = tmp_path / "Ech1.30Zp0.00T03.0000_iTp0.00_baseFe.fits"
    _template(a)
    keys = [(3., 0., 0.), (1., -.25, 0.)]
    with pytest.raises(ValueError, match="GRID"):
        load_library(tmp_path, keys)
    _template(b, 2.)
    mapping = load_library(tmp_path, keys)
    assert list(mapping.values()) == [b, a]
    with pytest.raises(ValueError, match="duplicate|Duplicate"):
        load_library(tmp_path, [keys[0], keys[0]])
    extra = tmp_path / a.name.replace("Ech", "Mch")
    _template(extra)
    with pytest.raises(ValueError, match="duplicate|Duplicate"):
        load_library(tmp_path, keys)
    extra.unlink()
    d, t = (tmp_path / f for f in ("lsf_d", "lsf_t"))
    d.write_text("4000 3\n8000 3\n")
    t.write_text("4000 2.51\n8000 2.51\n")
    means, metadata = prepare(mapping, 4700., 5100., 20.5, resolution(d, t, 0.))
    assert metadata["prepared_range"] == [4551., 5249.]
    np.testing.assert_equal(means[0], 2. * means[1])
    b.unlink()
    _template(b, start=4401.)
    with pytest.raises(ValueError, match="grid"):
        prepare(mapping, 4700., 5100., 20.5, resolution(d, t, 0.))
    b.unlink()
    _template(b)
    t.write_text("4000 4\n8000 4\n")
    with pytest.raises(ValueError, match="resolution"):
        prepare(mapping, 4700., 5100., 20.5, resolution(d, t, 0.))


def test_lsf_floor_and_rebin(tmp_path):
    data, template = tmp_path / "data", tmp_path / "temp"
    data.write_text("4500 2.6\n5500 4\n")
    template.write_text("4000 2.51\n8000 2.51\n")
    curve, _ = resolution(data, template, .02)
    assert curve(4500 / 1.02) == 2.54 * 1.02
    assert curve(5500 / 1.02) == 4. / 1.02
    data.write_text("4500 3\n4500 3\n")
    with pytest.raises(ValueError):
        resolution(data, template, 0.)
    spectrum = np.full(201, 4.)
    result = log_rebin([4700., 4900.], spectrum, 20.5)
    np.testing.assert_allclose(result, 4.)
    assert len(result) == int(np.log(4900.5 / 4699.5) / (20.5 / 299792.458))
    with pytest.raises(ValueError):
        log_rebin([4700., 4900.], spectrum, -1.)


def test_basti_match_uses_age_and_metal_and_rejects_collisions(tmp_path):
    path = tmp_path / "photometry"
    row = " ".join(["Ch", "1.30", "-0.252", "1", "0", "0", "0", "5"] + ["0"] * 14 + ["13"])
    path.write_text("first\nsecond\n" + row + "\n")
    ml, light = match_photometry(path, [(1., -.25, 0.)])
    np.testing.assert_equal(ml, [13.])
    np.testing.assert_equal(light, [.01])
    with pytest.raises(ValueError):
        match_photometry(path, [(1., .25, 0.)])
    path.write_text("first\nsecond\n" + row + "\n" + row)
    with pytest.raises(ValueError):
        match_photometry(path, [(1., -.25, 0.)])


def test_grid_metadata_and_bad_weights(tmp_path):
    sfh = dict(LMIN=4800, LMAX=7000, MDEG=12, METHOD="ppxf", LIBRARY="miles/", LSF_TEMP="lsf",
               SPEC_EMICLEAN=False, NORM_TEMP="LIGHT", TEMPLATE_SET="miles")
    path = tmp_path / "IC3392_sfh_weights.fits"
    grid = fits.BinTableHDU.from_columns([
        fits.Column(name=k, format="D", array=v) for k, v in
        (("LOGAGE", [0., 1.]), ("METAL", [0., -.25]), ("ALPHA", [0., 0.]))], name="GRID")
    weights = fits.BinTableHDU.from_columns([fits.Column(name="WEIGHTS", format="2D", array=[[.6,.4]])],
                                           name="WEIGHTS")
    primary = fits.PrimaryHDU()
    for hdu in (primary, weights, grid):
        for k, value in sfh.items():
            hdu.header[("HIERARCH " if len(k) > 8 else "") + k] = value
    fits.HDUList([primary, weights, grid]).writeto(path)
    values, keys = read_fit(path, sfh, "IC3392", 41.)
    assert keys == [(1., 0., 0.), (10., -.25, 0.)]
    np.testing.assert_equal(values, [[.6, .4]])
    for field, value in (("MDEG", 16), ("LMAX", 8900), ("NORM_TEMP", "MASS")):
        with pytest.raises(ValueError):
            read_fit(path, {**sfh, field: value}, "IC3392", 41.)
    with pytest.raises(ValueError):
        read_fit(path, sfh, "IC3392_SFH16", 41.)
    with fits.open(path, mode="update") as hdus:
        hdus[2].header["VELSCALE"] = 42.
    with pytest.raises(ValueError, match="VELSCALE"):
        read_fit(path, sfh, "IC3392", 41.)
    with fits.open(path, mode="update") as hdus:
        hdus[2].header["VELSCALE"] = 41.
        hdus[1].header["LMIN"] = 5000
    with pytest.raises(ValueError, match="LMIN"):
        read_fit(path, sfh, "IC3392", 41.)


def test_mc_converts_each_weight_vector_and_tracks_validity_per_bin(tmp_path):
    from sigmango.stellar.templates import _mc_ratio

    sfh = dict(LMIN=4800, LMAX=7000, MDEG=12, METHOD="ppxf", LIBRARY="miles/", LSF_TEMP="lsf",
               SPEC_EMICLEAN=False, NORM_TEMP="LIGHT", TEMPLATE_SET="miles", MC_PPXF=3)
    inputs = {"sfh_weights": tmp_path / "IC3392_sfh_weights.fits",
              "sfh_weights_mc": tmp_path / "IC3392_sfh_weights_mc.fits"}
    head = fits.Header({("HIERARCH " if len(k) > 8 else "") + k: v for k, v in sfh.items()})
    fits.PrimaryHDU(header=head).writeto(inputs["sfh_weights"])
    hdus = [fits.PrimaryHDU(header=head)]
    samples = [[[1., 0.], [0., 1.]], [[.5, .5], [0., 0.]], [[.5, .5], [-1., 2.]]]
    for n, rows in enumerate(samples):
        col = fits.Column(name="WEIGHTS_MC", format="2D", array=rows)
        hdus.append(fits.BinTableHDU.from_columns([col], name=f"MC_ITER_{n}"))
    fits.HDUList(hdus).writeto(inputs["sfh_weights_mc"])
    # Only the first bin has enough draws. Its middle weight vector
    # converts to R-light fractions of 1/4 and 3/4.
    args = ((2, 2), np.array([1, 0, 0]), np.array([1., 5.]), np.array([1., 6.]), np.array([1., 2.]))
    sigma, meta = _mc_ratio(inputs, sfh, *args)
    np.testing.assert_allclose(sigma, [1.02, np.nan])
    assert meta["usable_per_bin"] == [3, 1] and meta["used"] == 3
