"""Exercise both MAUVE bands through the same public reader."""

import json
import os
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pytest


def test_refuses_incomplete_or_incompatible_build(tmp_path):
    from sigmango import Galaxy

    with pytest.raises(FileNotFoundError, match="manifest"):
        Galaxy.from_directory(tmp_path, "IC3392", band=7000)
    for profile, status in [("ARCHIVE-1", "pending"), ("UNKNOWN", "complete")]:
        (tmp_path / "manifest.json").write_text(json.dumps(dict(profile=profile, status=status)))
        with pytest.raises(ValueError, match="build"):
            Galaxy.from_directory(tmp_path, "IC3392", band=7000)


def test_private_destination_is_exclusive(tmp_path):
    from scripts.build_products import build

    (tmp_path / "work/builds/test").mkdir(parents=True)
    with pytest.raises(FileExistsError):
        build(tmp_path, "unused", "test")
    with pytest.raises(ValueError):
        build(tmp_path, "unused", "../products")


@pytest.fixture(scope="module")
def inputs():
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    build = os.getenv("SIGMANGO_P4_BUILD")
    if not (root and build):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_P4_BUILD for the archive comparison")
    from scripts.hdu_inventory import inputs
    return Path(root), build, inputs(Path(root), "IC3392-20261214-v1")["files"]


@pytest.mark.parametrize("band", [7000, 8900])
def test_public_maps_and_every_retained_view(inputs, band, tmp_path):
    from sigmango import Galaxy
    from sigmango.galaxy import UnavailableMethodError
    from sigmango.io.development import development_layout
    from sigmango.io.schema import load_schema
    from scripts.check_views import mismatch

    root, build, files = inputs
    galaxy = Galaxy("IC3392", band=band, workspace=root, build=build)
    assert galaxy.provenance["build"] == build
    assert galaxy.mask["hii"].dtype == bool
    assert galaxy.flag["PYQZ_FLAG"].dtype.name == "int32"
    assert not galaxy.gas["O_H_D16"].flags.writeable
    assert ("O_H_NII_OII7325" in galaxy.gas) == (band == 8900)
    assert ("NII_OII7325_VALID" in galaxy.flag) == (band == 8900)
    assert "O_H_NII_K25" in galaxy.gas
    assert "O_H_BR24_DIRECT" not in galaxy.gas
    with pytest.raises(UnavailableMethodError, match="SIII9068"):
        galaxy.gas["O_H_BR24_DIRECT"]
    with pytest.raises(UnavailableMethodError, match="SIII9068"):
        galaxy.legacy("BR24_DIRECT_VALID_SF")
    with pytest.raises(KeyError):
        galaxy.gas["NO_SUCH_METHOD"]
    if band == 7000:
        with pytest.raises(UnavailableMethodError, match="OII7318"):
            galaxy.legacy("O_H_NII_OII7325_HII_ERR")
    schema = load_schema()
    count = 0
    for family, role in (("gas", "gas_reference"), ("stellar", "mass_reference"), ("ewha", "ew_reference")):
        layout = development_layout(schema, str(band), family)
        with fits.open(root / files[f"{band}.{role}"]["path"]) as old:
            for key in layout.targets:
                assert not mismatch(galaxy.legacy(key.lower(), family=family), old[key].data), key
                count += bool(layout.legacy[key].selection)
            if family == "gas":
                assert not mismatch(galaxy.legacy("BIN_ID"), old["BIN_ID"].data)
            if family == "stellar":
                assert not mismatch(galaxy.bins, old["BINID"].data)
    assert count == (203 if band == 7000 else 237)
    ids, counts = np.unique(galaxy.bins[galaxy.mask["VALID_BIN"]], return_counts=True)
    np.testing.assert_equal(galaxy.bin_table["BINID"], ids)
    np.testing.assert_equal(galaxy.bin_table["NPIX"], counts)

    offline = Galaxy.from_directory(root / "work/builds" / build, "IC3392", band=band)
    np.testing.assert_equal(offline.ewha["proxy_ewha"], galaxy.ewha["PROXY_EWHA"])
    with pytest.raises(FileNotFoundError, match="spatial_binning"):
        _ = offline.bins
    # The named former EW primary (ICRS) and the HII mask (FK5) are
    # independently readable but must not be exported on a single WCS.
    with pytest.raises(ValueError, match="celestial grids"):
        galaxy.export(tmp_path / "wrong.fits", region="HII", fields=["OBS_HA6562_FLUX"])
    assert not (tmp_path / "wrong.fits").exists()
    product = galaxy.export(tmp_path / "subset.fits", region="HII",
                            fields=["O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "PYQZ_FLAG", "SFR_HA"])
    with fits.open(product) as hdus, fits.open(root / files[f"{band}.gas_reference"]["path"]) as old:
        assert [h.name for h in hdus] == ["PRIMARY", "HII", "BINID", "O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR",
                                         "PYQZ_FLAG", "SFR_HA"]
        for key in ("O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "PYQZ_FLAG"):
            original = old[development_layout(schema, str(band), "gas").sources[key][0].name]
            assert not mismatch(hdus[key].data, original.data)
            assert hdus[key].header["BUNIT"] == original.header["BUNIT"]
        assert hdus["SFR_HA"].header["BUNIT"] == "M_sun/yr"
        y, x = np.array(hdus["HII"].data.shape) - 1
        points = np.array([[0,0], [0,y], [x,0], [x,y], [x/2,y/2]])
        np.testing.assert_allclose(WCS(hdus["O_H_COMBINED_C20"].header).all_pix2world(points, 0),
                                   WCS(old["O_H_COMBINED_C20_HII"].header).all_pix2world(points, 0),
                                   rtol=0, atol=1e-9)


def test_refit_uses_regular_gas_and_own_stars(inputs):
    from sigmango import Galaxy

    root, build, files = inputs
    refit = Galaxy("IC3392", band=7000, workspace=root, build=build, stellar_variant="SFH16")
    with fits.open(root / files["7000_SFH16.mass_reference"]["path"]) as old:
        np.testing.assert_equal(refit.stellar["LOGMSTAR"], old["LOGMSTAR"].data)
        np.testing.assert_equal(refit.bins, old["BINID"].data)
    with fits.open(root / files["7000.gas_reference"]["path"]) as old:
        np.testing.assert_equal(refit.gas["SFR_HA"], old["HALPHA_SFR_CORR"].data)
