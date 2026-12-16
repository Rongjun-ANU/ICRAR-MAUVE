"""Standalone regional exports from small, in-memory images."""

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS


@pytest.fixture
def subset():
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CUNIT1="deg",
                            CUNIT2="deg", CRVAL1=134., CRVAL2=15., CRPIX1=2., CRPIX2=1.,
                            CD1_1=-5.e-5, CD1_2=2.e-6, CD2_1=2.e-6, CD2_2=5.e-5,
                            RADESYS="FK5", EQUINOX=2000.))
    grid["HISTORY"] = "/private/processing/log"
    grid["OBJECT"] = "private cube"
    grid["WCSNAME"] = "private map"
    grid["CNAME1"] = "private coordinate"
    grid["CRVAL1"] = (134., "private comment")
    mask = np.array([[True, True, False], [False, True, False]])
    return dict(
        region="HII", mask=mask, grid=grid,
        bin_ids=np.array([[0., 2., 2.], [88., 4., np.nan]]),
        fields={"PYQZ_FLAG": np.array([[91234, -99, 4], [5, -1, 6]], dtype=">i4"),
                "NII_K25_VALID": np.array([[1, 0, 0], [1, 0, 1]], dtype="i2"),
                "HA6562_FLUX_CORR": np.array([[3., 5., 11.], [9., -0., 7.]], dtype=">f8"),
                "HA6562_FLUX_ERR_CORR": np.array([[.1, np.nan, .3], [.4, .5, .6]], dtype="f4")},
        units={"PYQZ_FLAG": "1", "NII_K25_VALID": "1", "HA6562_FLUX_CORR": "1e-20 erg s-1 cm-2",
               "HA6562_FLUX_ERR_CORR": "1e-20 erg s-1 cm-2", "UNREQUESTED": "private"},
        fills={"PYQZ_FLAG": -99, "NII_K25_VALID": 0},
    )


def test_only_requested_fields_keep_their_grid_codes_and_independent_support(tmp_path, subset):
    from sigmango.io.export import export_region

    fields = subset["fields"]
    before = {key: data.copy() for key, data in fields.items()}
    path = tmp_path / "subset.fits"
    assert export_region(path, **subset) == path
    assert b"private" not in path.read_bytes()
    with fits.open(path) as hdus:
        hdus.verify("exception")
        assert [h.name for h in hdus] == ["PRIMARY", "HII", "BINID", *fields]
        assert hdus[0].data is None and hdus[0].header["REGION"] == "HII"
        assert all(h.verify_checksum() == h.verify_datasum() == 1 for h in hdus)
        assert hdus["HII"].header["MASKTRUE"] == 1
        np.testing.assert_array_equal(hdus["HII"].data, subset["mask"])
        np.testing.assert_equal(hdus["BINID"].data, [[0., 2., np.nan], [np.nan, 4., np.nan]])
        points = [[0., 0.], [1., .5], [2., 1.]]
        sky = WCS(subset["grid"]).all_pix2world(points, 0)
        for hdu in hdus[1:]:
            assert hdu.shape == (2, 3)
            np.testing.assert_allclose(WCS(hdu.header).all_pix2world(points, 0), sky, rtol=0, atol=1e-12)
        for name, original in before.items():
            assert hdus[name].header["BUNIT"] == subset["units"][name]
            assert hdus[name].data.dtype.name == original.dtype.name
            np.testing.assert_equal(fields[name], original)
            np.testing.assert_equal(hdus[name].data[subset["mask"]], original[subset["mask"]])
            outside = hdus[name].data[~subset["mask"]]
            if name in subset["fills"]:
                assert "BLANK" not in hdus[name].header
                assert hdus[name].header["OUTFILL"] == subset["fills"][name]
                assert np.all(outside == subset["fills"][name])
            else:
                assert np.isnan(outside).all()
        assert np.signbit(hdus["HA6562_FLUX_CORR"].data[1, 1])


def test_boolean_field_and_integer_zero_bin_remain_distinct_from_unselected(tmp_path, subset):
    from sigmango.io.export import export_region

    subset.update(region="SF", fields={"DETECTED": subset["mask"].copy()}, units={"DETECTED": "1"},
                  bin_ids=np.array([[0, 2, 2], [88, 4, -1]], dtype="i4"))
    subset.pop("fills")
    subset["fields"]["DETECTED"][0, 0] = False
    path = export_region(tmp_path / "sf.fits", **subset)
    with fits.open(path) as hdus:
        assert hdus["DETECTED"].data.dtype.name == "uint8"
        assert hdus["DETECTED"].header["MASKTRUE"] == 1
        np.testing.assert_equal(hdus["DETECTED"].data, [[0, 1, 0], [0, 1, 0]])
        np.testing.assert_equal(hdus["BINID"].data, [[0, 2, -1], [-1, 4, -1]])
        assert hdus["BINID"].header["OUTFILL"] == -1


def test_empty_region_preserves_grid_and_masks_all_science_in_gzip(tmp_path, subset):
    from sigmango.io.export import export_region

    subset["mask"][:] = False
    subset.update(region="upper", fields={"SIGMA_SFR": subset["fields"]["HA6562_FLUX_CORR"]},
                  units={"SIGMA_SFR": "M_sun/yr/kpc2"})
    subset.pop("fills")
    path = export_region(tmp_path / "empty" / "region.fits.gz", **subset)
    assert path.read_bytes()[:2] == b"\x1f\x8b"
    with fits.open(path) as hdus:
        assert [h.name for h in hdus] == ["PRIMARY", "UPPER", "BINID", "SIGMA_SFR"]
        assert not hdus["UPPER"].data.any()
        assert np.isnan(hdus["BINID"].data).all()
        assert np.isnan(hdus["SIGMA_SFR"].data).all()
        assert hdus["SIGMA_SFR"].header["BUNIT"] == "M_sun/yr/kpc2"


@pytest.mark.parametrize("problem", [
    "no_fields", "no_unit", "unit_path", "region_path", "reserved", "duplicate", "colliding",
    "no_fill", "fractional_fill", "overflow", "wrong_shape", "numeric_mask", "empty_mask",
    "bad_bins", "infinite_bin", "fractional_bin", "wcs_size", "masked_array", "wcs_path",
])
def test_invalid_exports_never_create_a_file(tmp_path, subset, problem):
    from sigmango.io.export import export_region

    data = subset["fields"]
    if problem == "no_fields":
        data.clear()
    if problem == "no_unit":
        del subset["units"]["NII_K25_VALID"]
    if problem == "unit_path":
        subset["units"]["HA6562_FLUX_CORR"] = "/private/raw/cube"
    if problem == "region_path":
        subset["region"] = "HII/private"
    if problem in ("reserved", "duplicate", "colliding"):
        name = {"reserved": "BINID", "duplicate": "ha6562_flux_corr", "colliding": "HII"}[problem]
        data[name] = data["HA6562_FLUX_CORR"]
        subset["units"][name] = "1"
    if problem == "no_fill":
        subset.pop("fills")
    if problem == "fractional_fill":
        subset["fills"]["PYQZ_FLAG"] = -1.5
    if problem == "overflow":
        subset["fills"]["NII_K25_VALID"] = 91234
    if problem == "wrong_shape":
        data["HA6562_FLUX_CORR"] = data["HA6562_FLUX_CORR"].T
    if problem == "numeric_mask":
        subset["mask"] = subset["mask"].astype("u1")
    if problem == "empty_mask":
        subset["mask"] = np.empty((0, 3), dtype=bool)
    if problem == "bad_bins":
        subset["bin_ids"] = subset["bin_ids"].T
    if problem == "infinite_bin":
        subset["bin_ids"][0, 0] = np.inf
    if problem == "fractional_bin":
        subset["bin_ids"][0, 0] = 1.5
    if problem == "wcs_size":
        subset["grid"].update(NAXIS=2, NAXIS1=2, NAXIS2=3)
    if problem == "wcs_path":
        subset["grid"]["RADESYS"] = "/private/grid"
    if problem == "masked_array":
        data["HA6562_FLUX_CORR"] = np.ma.masked_array(data["HA6562_FLUX_CORR"], mask=True)
    path = tmp_path / "invalid.fits"
    with pytest.raises(ValueError):
        export_region(path, **subset)
    assert not path.exists()


@pytest.mark.parametrize("previous", [b"", b"existing file"])
def test_existing_destinations_are_immutable(tmp_path, subset, previous):
    from sigmango.io.export import export_region

    path = tmp_path / "subset.fits"
    path.write_bytes(previous)
    with pytest.raises(FileExistsError):
        export_region(path, **subset)
    assert path.read_bytes() == previous


def test_no_redirects_through_symlink(tmp_path, subset):
    from sigmango.io.export import export_region

    target = tmp_path / "existing.fits"
    link = tmp_path / "delivery.fits"
    try:
        link.symlink_to(target)
    except (OSError, NotImplementedError):
        pytest.skip("Symlinks unavailable on this scratch filesystem")
    with pytest.raises(ValueError, match="linked"):
        export_region(link, **subset)
    assert link.is_symlink() and not target.exists()


def test_partial_write_does_not_publish_an_export(tmp_path, subset, monkeypatch):
    from sigmango.io.export import export_region

    def interrupted(self, path, **kwargs):
        path.write_bytes(b"incomplete FITS")
        raise InterruptedError

    monkeypatch.setattr(fits.HDUList, "writeto", interrupted)
    with pytest.raises(InterruptedError):
        export_region(tmp_path / "result.fits", **subset)
    assert not list(tmp_path.iterdir())


def test_file_created_during_staging_cannot_be_overwritten(tmp_path, subset, monkeypatch):
    from sigmango.io.export import export_region

    final = tmp_path / "after.fits"
    original = fits.HDUList.writeto

    def competing_writer(self, path, **kwargs):
        original(self, path, **kwargs)
        final.write_bytes(b"other writer")

    monkeypatch.setattr(fits.HDUList, "writeto", competing_writer)
    with pytest.raises(FileExistsError):
        export_region(final, **subset)
    assert final.read_bytes() == b"other writer"
    assert list(tmp_path.iterdir()) == [final]


def test_reopen_rejects_damaged_data_before_publication(tmp_path, subset, monkeypatch):
    from sigmango.io.export import export_region

    original = fits.HDUList.writeto

    def damaged(self, path, **kwargs):
        original(self, path, **kwargs)
        with path.open("r+b") as stream:
            stream.seek(-2880, 2)
            stream.write(b"\xff")

    monkeypatch.setattr(fits.HDUList, "writeto", damaged)
    with pytest.raises(ValueError, match="checksum"):
        export_region(tmp_path / "bad.fits", **subset)
    assert not list(tmp_path.iterdir())
