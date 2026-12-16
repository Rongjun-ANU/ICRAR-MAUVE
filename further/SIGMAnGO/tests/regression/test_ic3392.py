"""Opt in with SIGMANGO_REGRESSION_ROOT set to the private IC3392 workspace."""

from dataclasses import replace
import os
import json
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from sigmango import Layout, Run
from sigmango.io.schema import load_schema


def test_independent_legacy_extraction(tmp_path):
    from sigmango.io.legacy import read_legacy, targets
    from sigmango.regions import BPT_LINES

    schema = load_schema()
    keys = ["HALPHA_LUMINOSITY_CORR", "HALPHA_SFR_CORR", "LOGSFR_SURFACE_DENSITY", "NII_BPT", "SII_BPT"]
    for line in BPT_LINES:
        keys.extend([line + "_FLUX_CORR", line + "_FLUX_ERR_CORR"])
    keys += list(targets(schema, "7000"))
    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=169., CRVAL2=3.,
                            CDELT1=-.001, CDELT2=.001, CRPIX1=1., CRPIX2=1.))
    hdus = fits.HDUList([fits.PrimaryHDU()])
    for i, name in enumerate(reversed(keys)):
        f = schema.resolve("7000", "gas", name)
        hdu = fits.ImageHDU(np.full((2, 2), i, dtype=f.dtype), name=name, header=grid)
        hdu.header["BUNIT"] = f.unit
        hdus.append(hdu)
    path = tmp_path / "old.fits.gz"
    hdus.writeto(path)
    base, withheld, _, _ = read_legacy(path, schema, "7000")
    assert len(withheld) == 17
    assert not set(base) & set(withheld)
    assert not np.array_equal(base["HA6562_FLUX_CORR"], withheld["HA6562_FLUX_CORR_HII"])
    assert "LOGSFR_SURFACE_DENSITY_UPPER" in withheld and "HALPHA_SFR_CORR_UPPER" not in withheld
    hdus["HALPHA_SFR_CORR_SF"].header["BUNIT"] = "M_sun/yr"
    hdus.writeto(tmp_path / "wrong.fits")
    with pytest.raises(ValueError, match="HALPHA_SFR_CORR_SF"):
        read_legacy(tmp_path / "wrong.fits", schema, "7000")


def test_missing_configuration_stops_before_publishing(tmp_path):
    from scripts.build_halpha import build

    layout = Layout.from_workspace(Run("IC3392", "7000"), tmp_path)
    with pytest.raises((ValueError, FileNotFoundError)):
        build(layout, "trial-01")
    assert not layout.work.exists()


@pytest.mark.skipif(not os.getenv("SIGMANGO_REGRESSION_ROOT"), reason="private IC3392 data required")
def test_real_ic3392_7000(tmp_path):
    from scripts.build_halpha import build
    from sigmango.io.reader import open_build

    root = Path(os.environ["SIGMANGO_REGRESSION_ROOT"])
    layout = replace(Layout.from_workspace(Run("IC3392", "7000"), root), work=tmp_path)
    path = build(layout, "private-test")
    report = json.loads((path.parent / "comparison.json").read_text())
    product = open_build(path.parent, load_schema())
    assert len(report["fields"]) == 17
    assert report["coordinates_checked"] > 6 and report["max_shift_arcsec"] == 0.
    assert all(v["different"] == 0 for v in report["fields"].values())
    assert report["fields"]["LOGSFR_SURFACE_DENSITY_UPPER"]["finite"] > 0
    assert report["selections"]["HII"] > 0 and report["selections"]["SF"] > 0
    assert (np.isfinite(product.images["SFR_HA"]) &
            ~(product.images["HII"] | product.images["SF"])).any()
    assert path.parent.is_relative_to(tmp_path) and not layout.release_dir.joinpath(path.name).exists()
