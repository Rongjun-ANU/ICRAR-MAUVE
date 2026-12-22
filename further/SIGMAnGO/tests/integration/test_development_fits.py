"""Round trip the development format, including selections on a shared fit flag."""

from dataclasses import replace

import numpy as np
import pytest
from astropy.io import fits
from sigmango.coverage import LineCoverage

from sigmango.io.development import development_layout
from sigmango.io.schema import load_schema


def layout_for(family, keys):
    schema = load_schema()
    fields = schema.layouts["7000", family]
    subset = {k: fields[k] for k in keys}
    coverage = LineCoverage.from_names(fields, 4800, 7000) if family == "gas" else None
    return development_layout(replace(schema, layouts={("7000", family): subset}), "7000", family,
                              coverage=coverage)


@pytest.fixture
def example(tmp_path):
    # Shared, HII only, SF only and neither. The fourth has a real unselected SFR.
    nan = np.nan
    values = {
        "HA6562_FLUX_CORR": [10., -0., 30., 40.],
        "HA6562_FLUX_CORR_HII": [10., -0., nan, nan],
        "HA6562_FLUX_CORR_SF": [10., nan, 30., nan],
        "HALPHA_SFR_CORR": [1., 2., 3., 4.],
        "HALPHA_SFR_CORR_HII": [2., 4., nan, nan],
        "HALPHA_SFR_CORR_SF": [2., nan, 6., nan],
        "O_H_D16_HII": [8.1, 8.2, nan, nan],
        "O_H_D16_SF": [8.1, nan, 8.3, nan],
        "O_H_PG16_HII": [8.4, 8.5, nan, nan],
        "O_H_PG16_SF": [8.4, nan, 8.6, nan],
        "NII_BPT": [1, 1, 2, -1], "SII_BPT": [1, 1, 1, 0],
        "PYQZ_FLAG_HII": [91537, 0, -99, -99],
        "PYQZ_FLAG_SF": [91537, -99, 8, -99],
        "NB_VALID_HII": [1, 0, -99, -99], "NB_VALID_SF": [1, -99, -99, -99],
        "NII_K25_VALID_HII": [1, 1, 0, 0], "NII_K25_VALID_SF": [1, 0, 0, 0],
    }
    layout = layout_for("gas", ("PRIMARY", *values))
    header = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=2., CRPIX2=1.,
                              CRVAL1=123., CRVAL2=14., CDELT1=-.0001, CDELT2=.0001))
    src, out = tmp_path / "old.fits", tmp_path / "new.fits"
    with fits.HDUList([fits.PrimaryHDU()]) as hdus:
        hdus[0].header["ORIGIN"] = "legacy"
        for key, data in values.items():
            spec = layout.legacy[key]
            hdu = fits.ImageHDU(np.array([data], dtype=spec.dtype), header=header, name=key)
            hdu.header["BUNIT"] = spec.unit
            hdus.append(hdu)
        hdus.writeto(src, checksum=True)
    masks = {k: np.ones((1, 4), dtype=bool) for k in layout.masks}
    masks["HII"] = np.array([[1, 1, 0, 0]], dtype=bool)
    masks["SF"] = np.array([[1, 0, 1, 0]], dtype=bool)
    extra = {"SIGMA_SFR": np.array([[2., 4., 6., 8.]]), "HA_SFR_INPUT": np.array([[10., 20., 30., 40.]])}
    return src, out, layout, masks, extra


def test_one_flag_and_one_measurement_per_quantity(example):
    from scripts.check_development import write_preview, verify_preview

    src, out, layout, masks, extra = example
    original = src.read_bytes()
    write_preview(*example)
    verify_preview(*example)
    assert src.read_bytes() == original
    with fits.open(out) as hdus:
        assert tuple(h.name for h in hdus) == layout.order
        assert hdus[0].header["ORIGIN"] == "legacy"
        assert hdus[0].data is None
        assert hdus["HII"].header["CRPIX1"] == 2
        assert hdus["HII"].data.dtype == np.uint8
        assert not any(h.name.endswith(("_SF", "_HII")) for h in hdus)
        np.testing.assert_equal(hdus["NII_BPT"].data, [[1, 1, 2, -1]])
        np.testing.assert_equal(hdus["PYQZ_FLAG"].data, [[91537, 0, 8, -99]])
        assert hdus["PYQZ_FLAG"].data.dtype.name == "int32"
        assert hdus["PYQZ_FLAG"].header["SIGMCOV"] == "HII_OR_SF"
        np.testing.assert_equal(hdus["NB_VALID"].data, [[1, 0, -99, -99]])
        np.testing.assert_equal(hdus["NII_K25_VALID"].data, [[1, 1, 0, 0]])
        np.testing.assert_equal(hdus["O_H_D16"].data, [[8.1, 8.2, 8.3, np.nan]])
        np.testing.assert_equal(hdus["O_H_PG16_SCAL"].data, [[8.4, 8.5, 8.6, np.nan]])
        assert "O_H_PG16" not in hdus
        assert np.signbit(hdus["HA6562_FLUX_CORR"].data[0, 1])
        np.testing.assert_equal(hdus["SFR_HA"].data, [[1., 2., 3., 4.]])
        np.testing.assert_equal(hdus["SIGMA_SFR"].data, [[2., 4., 6., 8.]])
        assert hdus["SFR_HA"].header["BUNIT"] == "M_sun/yr"
        assert hdus["SIGMA_SFR"].header["BUNIT"] == "M_sun/yr/kpc2"
    with pytest.raises(FileExistsError):
        write_preview(*example)


@pytest.mark.parametrize("edit", ["missing", "extra", "wrong_type", "shape", "override", "no_density",
                                  "precision", "conflict", "unit"])
def test_reject_incomplete_or_inconsistent_sources(example, edit):
    from scripts.check_development import write_preview

    src, out, layout, masks, extra = example
    if edit == "missing":
        masks.pop("SF")
    elif edit == "extra":
        masks["EXTRA"] = masks["SF"]
    elif edit == "wrong_type":
        masks["SF"] = masks["SF"].astype(float)
    elif edit == "shape":
        masks["SF"] = masks["SF"].T
    elif edit == "override":
        masks["PYQZ_FLAG"] = masks["SF"]
    elif edit == "no_density":
        extra.pop("SIGMA_SFR")
    elif edit == "precision":
        extra["SIGMA_SFR"] = extra["SIGMA_SFR"].astype("f4")
    else:
        with fits.open(src, mode="update") as hdus:
            if edit == "conflict":
                hdus["PYQZ_FLAG_HII"].data[0, 0] = 0
            else:
                hdus["HALPHA_SFR_CORR_SF"].header["BUNIT"] = "M_sun/yr"
    with pytest.raises(ValueError):
        write_preview(*example)
    assert not out.exists()


@pytest.mark.parametrize("family", ["stellar", "ewha"])
def test_other_products_use_empty_primary_and_single_named_image(tmp_path, family):
    from scripts.check_development import write_preview, verify_preview

    src, out = tmp_path / "other.fits", tmp_path / "new.fits"
    data = np.array([[3.]])
    if family == "stellar":
        keys = ("PRIMARY", "FLUX_R_CORR")
        hdus = [fits.PrimaryHDU(), fits.ImageHDU(data)]
        hdus[1].header["EXTNAME"] = "FLUX_R_corr"
    else:
        keys = ("OBS_HA6562_FLUX", "CONT_HA_NPIX")
        hdus = [fits.PrimaryHDU(data), fits.ImageHDU(np.array([[5]], dtype="i2"), name=keys[1])]
        hdus[0].header["EXTNAME"] = keys[0]
    layout = layout_for(family, keys)
    for k, hdu in zip(keys, hdus, strict=True):
        if hdu.data is not None:
            hdu.data = hdu.data.astype(layout.legacy[k].dtype)
            hdu.header["BUNIT"] = layout.legacy[k].unit
    fits.HDUList(hdus).writeto(src, checksum=True)
    write_preview(src, out, layout, {}, {})
    verify_preview(src, out, layout, {}, {})
    with fits.open(out) as result:
        assert result[0].data is None and "BUNIT" not in result[0].header
        assert tuple(h.name for h in result) == layout.order
        np.testing.assert_equal(result[-1].data, data)


@pytest.mark.parametrize("name", ["HII", "PYQZ_FLAG", "O_H_D16", "SFR_HA", "SIGMA_SFR", "NII_BPT"])
def test_detect_corruption_of_stored_values(example, name):
    from scripts.check_development import write_preview, verify_preview

    src, out, *_ = example
    write_preview(*example)
    with fits.open(out) as hdus:
        image = hdus[name]
        offset = image.fileinfo()["datLoc"] + 2 * image.data.dtype.itemsize - 1
    with out.open("r+b") as stream:
        stream.seek(offset)
        value = stream.read(1)[0]
        stream.seek(offset)
        stream.write(bytes([value ^ 1]))
    with pytest.raises(ValueError, match=name):
        verify_preview(*example)
