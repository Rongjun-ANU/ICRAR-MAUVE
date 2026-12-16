"""Two 7000 fits share the native bin grid, with different CONFIGs, weights and dust."""

import json
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest
import yaml

from sigmango import Layout, Run, build_run, read_fresh
from sigmango.cli import main


@pytest.fixture
def fits_pair(tmp_path):
    resources = tmp_path / "resources"
    library = resources / "EMILES"
    library.mkdir(parents=True)
    (resources / "MAUVE_Inclination.dat").write_text("IC3392 45\n")
    (resources / "lsf_d").write_text("4000 3\n9000 3\n")
    (resources / "lsf_t").write_text("4000 2.51\n9000 2.51\n")
    phot = ["header", "separator"]
    for age, ml in [(1, 2), (10, 4)]:
        phot.append(" ".join(["Ch", "1.3", "0", str(age)] + ["1"] * 18 + [str(ml)]))
        path = library / f"Ech1.30Zp0.00T{age:02}.0000_iTp0.00_baseFe.fits"
        fits.PrimaryHDU(np.ones(2801), header=fits.Header(dict(CRVAL1=4500., CDELT1=1.))).writeto(path)
    (resources / "BaSTI+Chabrier.dat").write_text("\n".join(phot) + "\n")
    sky = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                           CRVAL1=131., CRVAL2=4., CDELT1=-.0001, CDELT2=.0001))
    spectral = sky.copy()
    spectral.update(CTYPE3="AWAV", CUNIT3="Angstrom", CRVAL3=4700., CRPIX3=1., CDELT3=50.,
                    BUNIT="1e-20 erg s-1 cm-2 Angstrom-1")
    data = fits.ImageHDU(np.ones((97, 1, 3)), header=spectral, name="DATA")
    cubes = tmp_path / "cubes/v3tk"
    cubes.mkdir(parents=True)
    fits.HDUList([fits.PrimaryHDU(), data]).writeto(cubes / "IC3392_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits.gz")
    layouts = []
    for variant, mdeg, dust in (("regular", 12, 0.), ("SFH16", 16, .1)):
        run = Run("IC3392", "7000", variant)
        layout = Layout.from_workspace(run, tmp_path, resources)
        folder = layout.ngist / run.folder
        folder.mkdir(parents=True)
        sfh = dict(LMIN=4800, LMAX=7000, MDEG=mdeg, METHOD="ppxf", LIBRARY="EMILES/", LSF_TEMP="lsf_t",
                   SPEC_EMICLEAN=False, NORM_TEMP="LIGHT", TEMPLATE_SET="miles")
        conf = dict(GENERAL=dict(RUN_ID=run.run_id, LSF_DATA="lsf_d", REDSHIFT=.001),
                    SFH=sfh, PREPARE_SPECTRA=dict(VELSCALE=41))
        (folder / "CONFIG").write_text(yaml.safe_dump(conf))
        if variant == "regular":
            bins = fits.ImageHDU(np.array([[0,0,-1]]), header=sky, name="BINID")
            fits.HDUList([fits.PrimaryHDU(), bins]).writeto(folder / "IC3392_spatial_binning_maps.fits")
        else:
            (folder / "LOGFILE").write_text("synthetic refit")
        ebv = fits.ImageHDU(np.full((1,3), dust), header=sky, name="EBV")
        fits.HDUList([fits.PrimaryHDU(), ebv]).writeto(folder / (run.run_id + "_sfh_maps.fits"))
        grid = fits.BinTableHDU.from_columns([
            fits.Column(name=k, format="D", array=v) for k, v in
            (("LOGAGE", [0., 1.]), ("METAL", [0., 0.]), ("ALPHA", [0., 0.]))], name="GRID")
        coeff = [1., 0.] if variant == "regular" else [0., 1.]
        weights = fits.BinTableHDU.from_columns([fits.Column(name="WEIGHTS", format="2D", array=[coeff])],
                                               name="WEIGHTS")
        hdus = fits.HDUList([fits.PrimaryHDU(), weights, grid])
        for hdu in hdus:
            for k, value in sfh.items():
                hdu.header[("HIERARCH " if len(k) > 8 else "") + k] = value
        hdus.writeto(folder / (run.run_id + "_sfh-weights.fits.gz"))
        layouts.append(layout)
    return layouts


def test_variant_selection_and_standalone_mass(fits_pair, tmp_path, capsys):
    products = []
    for layout, ratio in zip(fits_pair, [2., 4.], strict=True):
        args = ["build", "IC3392", "--band", "7000", "--build", "test", "--module", "stellar",
                "--workspace", str(tmp_path), "--resources", str(layout.resources)]
        with pytest.raises(SystemExit):
            main(args)
        assert main(args + ["--variant", layout.run.variant]) == 0
        path = Path(capsys.readouterr().out.strip())
        doc = json.loads(path.read_text())
        assert set(doc["products"]) == {"stellar"}
        p = read_fresh(path, "stellar")
        products.append(p)
        np.testing.assert_equal(p.images["ML_R"], [[ratio, ratio, np.nan]])
        assert p.metadata["integrated"]["mass_spaxels"] == 2
        assert p.metadata["integrated"]["photometry_spaxels"] == 3
        assert len(p.provenance["inputs"]["templates"]["files"]) == 2
        assert not p.masks["STELLAR_EBV_ERR_USED"].any()
        assert not layout.release.exists()
        with fits.open(path.parent / doc["products"]["stellar"]["path"]) as h:
            assert h[0].header["VARIANT"] == layout.run.variant
            assert h[0].header["MLMODE"] == "light_norm_to_r"
            assert h["L_R"].header["BUNIT"] == "Lsol_R"
            assert h["LOGMSTAR"].header["PHYSUNIT"] == "Msol"
            assert [x.name for x in h[1:1+len(p.masks)]] == list(p.masks)
            assert len(h) == 1 + len(p.masks) + 13
    first, second = products
    assert first.provenance["inputs"]["config"] == second.provenance["inputs"]["binning_config"]
    assert first.provenance["inputs"]["config"] != second.provenance["inputs"]["config"]
    assert first.provenance["inputs"]["spatial_binning"] == second.provenance["inputs"]["spatial_binning"]
    assert second.metadata["integrated"]["log_mstar"] > first.metadata["integrated"]["log_mstar"]


def test_swapped_configs_aborted_before_output(fits_pair):
    left, right = [layout.ngist / layout.run.folder / "CONFIG" for layout in fits_pair]
    a, b = left.read_bytes(), right.read_bytes()
    left.write_bytes(b)
    right.write_bytes(a)
    for layout in fits_pair:
        with pytest.raises(ValueError, match="RUN_ID"):
            build_run(layout, "swapped", ["stellar"])
        assert not layout.work.exists()
