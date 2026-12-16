"""Calculate a three-pixel Hα equivalent width in a new directory."""

from pathlib import Path
import sys

from astropy.io import fits
import numpy as np
import yaml

from sigmango import Layout, Run, build_run, read_fresh


def run_example(root):
    root = Path(root).absolute()
    root.mkdir(exist_ok=False)
    layout = Layout.from_workspace(Run("IC0000", "7000"), root, root / "resources")
    layout.resources.mkdir()
    (layout.resources / "new_redshifts.txt").write_text("IC0000 0\n")
    folder = layout.ngist / layout.run.folder
    folder.mkdir(parents=True)
    band = dict(LMIN=4800, LMAX=7000)
    config = dict(GENERAL=dict(RUN_ID="IC0000"), SFH=dict(MDEG=12, **band),
                  GAS=band.copy(), CONT=band.copy())
    (folder / "CONFIG").write_text(yaml.safe_dump(config))
    sky = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                           CRVAL1=0., CRVAL2=0., CDELT1=-.0001, CDELT2=.0001))

    def write(suffix, *images):
        fits.HDUList([fits.PrimaryHDU(), *images]).writeto(folder / f"IC0000_{suffix}.fits")

    def image(key, row, unit):
        hdu = fits.ImageHDU(np.array([row], float), header=sky, name=key)
        hdu.header["BUNIT"] = unit
        return hdu

    write("spatial_binning_maps", image("BINID", [0, 0, 5], "1"))
    write("gas_BIN_maps", image("HA6562_FLUX", [2, 6, 10], "1e-20 erg s-1 cm-2"),
          image("HA6562_VEL", [0, 0, 0], "km/s"))
    cube = fits.ImageHDU(np.full((15, 1, 3), 2.), header=sky, name="DATA")
    cube.header.update(CTYPE3="WAVE", CUNIT3="Angstrom", CRPIX3=1., CRVAL3=6557.6, CDELT3=1.,
                       BUNIT="1e-20 erg s-1 cm-2 Angstrom-1")
    write("CONTcube", cube)
    manifest = build_run(layout, "demo", ["ewha"])
    images = read_fresh(manifest, "ewha").images
    np.testing.assert_equal(images["OBS_HA6562_FLUX"], [[4., 4., 10.]])
    np.testing.assert_allclose(images["PROXY_EWHA"], [[2., 2., 5.]], rtol=1e-14)
    # Each member of bin zero carries the full two-pixel sample count.
    np.testing.assert_equal(images["CONT_HA_NPIX"], [[30, 30, 15]])
    np.testing.assert_allclose(images["CONT_HA_MEAN"], [[2e-20] * 3], rtol=1e-14, atol=0.)
    return manifest


if __name__ == "__main__":
    print(run_example(sys.argv[1] if len(sys.argv) > 1 else "synthetic"))
