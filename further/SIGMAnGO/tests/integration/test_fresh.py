"""Build each stage from native inputs with no precomputed maps."""

import json
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest
import yaml

from sigmango import Layout, Run, build_run, read_fresh
from sigmango.cli import main
from sigmango.io.inputs import CHECKOUT, JY22_GRID, SII_LOOKUP
from sigmango.models import jy22, nebulabayes, pyqz
from sigmango.regions import BPT_LINES


@pytest.fixture
def native(tmp_path):
    layout = Layout.from_workspace(Run("IC3392", "7000"), tmp_path, tmp_path / "resources")
    folder = layout.ngist / "IC3392"
    folder.mkdir(parents=True)
    layout.resources.mkdir()
    spec = dict(LMIN=4800, LMAX=7000)
    config = dict(GENERAL=dict(RUN_ID="IC3392"), SFH=dict(MDEG=12, **spec), GAS=spec, CONT=spec)
    (folder / "CONFIG").write_text(yaml.safe_dump(config))
    (layout.resources / "new_redshifts.txt").write_text("IC3392 0\n")
    (layout.resources / "MAUVE_Inclination.dat").write_text("IC3392 68\n")
    (layout.resources / SII_LOOKUP).write_bytes((CHECKOUT / SII_LOOKUP).read_bytes())
    (layout.resources / JY22_GRID).parent.mkdir(parents=True)
    (layout.resources / JY22_GRID).write_bytes((CHECKOUT / JY22_GRID).read_bytes())
    sky = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                           CRVAL1=131., CRVAL2=4., CDELT1=-.0001, CDELT2=.0001))

    def image(key, row):
        return fits.ImageHDU(np.array([row], float), header=sky, name=key)

    def write(name, images):
        fits.HDUList([fits.PrimaryHDU(), *images]).writeto(folder / ("IC3392_" + name))

    write("spatial_binning_maps.fits", [image("BINID", [0, 5, 6])])
    write("mask.fits", [image("MASK", [0, 0, 1])])
    gas = [image("BIN_ID", [1, 2, 3]), image("V_STARS2", [5, 6, 7]), image("HA6562_VEL", [0]*3),
           image("NII_HA_BPT", [0]*3), image("SII_HA_BPT", [0]*3)]
    # Keep the detected bin inside the pyqz diagnostic grid.
    for key, f in zip((*BPT_LINES, "OII7318"), (500., 150., 100., 75., 50., 50., 40.), strict=True):
        gas.extend([image(key + "_FLUX", [f, f / 100, f]), image(key + "_FLUX_ERR", [1.]*3)])
    write("gas_BIN_maps.fits.gz", gas)
    cube = fits.ImageHDU(np.full((15, 1, 3), 2.), header=sky, name="DATA")
    cube.header.update(CTYPE3="WAVE", CUNIT3="Angstrom", CRPIX3=1., CRVAL3=6557.6, CDELT3=1.,
                       BUNIT="1e-20 erg s-1 cm-2 Angstrom-1")
    write("CONTcube.fits", [cube])
    return layout


def test_independent_gas_and_checksums(native):
    (native.resources / "new_redshifts.txt").unlink()
    manifest = build_run(native, "trial", ["gas"])
    info = json.loads(manifest.read_text())
    assert info["status"] == "complete" and set(info["products"]) == {"gas"}
    assert set(info["provenance"]["inputs"]) == {
        "config", "spatial_binning", "gas_bin", "inclination", "mask", "sii_lookup", "jy22_grid"}
    assert info["provenance"]["inputs"]["jy22_grid"]["sha256"] == jy22.GRID_SHA256
    assert info["provenance"]["settings"]["gas"]["inclination_deg"] == 68
    assert not native.release.exists()
    gas = read_fresh(manifest, "gas")
    assert set(gas.masks) >= {"NII6583_GOOD", "SF", "HII", "O_H_D16_VALID", "MODEL_RAW_INPUT_OK"}
    assert gas.masks["HII"].dtype == bool
    models = gas.metadata["model_inputs"]
    assert models["lines"] == ["HB4861", "OIII5006", "HA6562", "NII6583", "SII6716", "SII6730"]
    assert models["bin_source"] == "spatial_binning.BINID"
    for method, key in (("corrected", "MODEL_CORR_INPUT_OK"), ("raw", "MODEL_RAW_INPUT_OK")):
        assert models[method]["pixels"] == models[method]["bins"] == 2
        assert models[method]["legacy_bins"] == 1
        assert models[method]["new_bins"] == 1
        np.testing.assert_equal(gas.masks[key], [[True, True, False]])
    assert models["corrected"]["sha256"]["fluxes"] != models["raw"]["sha256"]["fluxes"]
    for method, driver in (("pyqz", pyqz), ("nebulabayes", nebulabayes), ("jy22", jy22)):
        assert gas.metadata["models"][method]["recipe"] == driver.recipe()
        assert gas.metadata["models"][method]["bins"] == 2
        for field in driver.IMAGES.values():
            assert field in gas.images and field + "_HII" not in gas.images and field + "_SF" not in gas.images
            if gas.images[field].dtype.kind == "i":
                assert gas.images[field][0, 2] == -99
                assert gas.view(field, "HII").dtype.kind == "i"
                assert gas.view(field, "HII")[0, 1] == -99
            else:
                assert np.isnan(gas.images[field][0, 2])
                assert np.isnan(gas.view(field, "SF")[0, 1])
        assert gas.images[driver.IMAGES["valid"]][0, 1] in (0, 1)
        assert set(gas.metadata["integrated"]["HII"]["models"][method]["results"]) == set(driver.IMAGES)
    assert "SFR_HA_HII" not in gas.images
    assert not any("OII7318" in k or "SIII9068" in k for k in gas.images)
    assert not gas.masks["HII"][0, 1] and not gas.masks["SF"][0, 1]
    assert np.isfinite(gas.images["O_H_D16"][0, 1])
    assert np.isnan(gas.view("O_H_D16", "HII")[0, 1])
    assert gas.metadata["plasma"]["atoms"].keys() == {"S2"}
    assert "TE_NII" not in gas.images
    assert np.isfinite(gas.images["NE_SII"][0, 1])
    assert np.isnan(gas.view("NE_SII")[0, 1])
    assert gas.masks["NE_SII_FILLED"][0, 1]
    assert gas.images["NE_SII_ALL"][0, 1] == gas.view("NE_SII_ALL")[0, 1] == 20.
    assert gas.metadata["c20"]["methods"] == ["O3N2", "O3S2", "RS32", "R3", "N2", "S2"]
    valid = gas.masks["O_H_COMBINED_C20_VALID"]
    assert valid[0, 1] and not valid[0, 2]
    for name in gas.metadata["c20"]["methods"] + ["COMBINED"]:
        key = f"O_H_{name}_C20"
        assert key in gas.images and key + "_ERR" in gas.images
        assert key + "_VALID" in gas.masks and not gas.masks[key + "_VALID"][0, 2]
        for code in ("HII", "SF"):
            assert key + "_" + code not in gas.images
            assert np.isnan(gas.view(key, code)[0, 1])
            assert np.isnan(gas.view(key + "_ERR", code)[0, 1])
    assert np.isfinite(gas.images["O_H_COMBINED_C20"][0, 1])
    assert gas.images["COMBINED_C20_METHOD"][0, 2] == -1
    assert gas.images["COMBINED_C20_NMETHOD"][0, 2] == 0
    assert np.isnan(gas.images["SFR_HA"][0, 2])
    assert gas.images["HA_SFR_INPUT"][0, 1] == 20.
    assert gas.images["HA6562_FLUX_CORR"][0, 1] == 5.
    assert gas.images["HA6562_FLUX_ERR_CORR"][0, 1] == 1.
    np.testing.assert_equal(gas.images["GAS_E_BV_BD"][0, 1:], [0., np.nan])
    assert np.isnan(gas.images["GAS_E_BV_BD_ERR"][0, 1:]).all()
    with pytest.raises(ValueError, match="exists"):
        build_run(native, "trial", ["gas"])
    with pytest.raises(ValueError):
        build_run(native, "oops", ["stellar"])
    with pytest.raises(ValueError):
        build_run(native, "oops", ["gas", "ewha"])
    assert not native.build_dir("oops").exists()
    path = manifest.parent / "IC3392_gas.fits"
    with fits.open(path) as hdus:
        assert hdus[0].header["EBVND"] == 0.
        assert hdus[1].name == "KEEP"
        assert hdus.index_of("O_H_D16_VALID") < hdus.index_of("GAS_E_BV_BD")
        assert hdus["NII_BPT"].data.dtype.name == "int16"
        for name in ("NII_BPT_CENTRE", "SII_BPT_DOWN", "NE_SII_SOLVER_FLAG", "PG16_LOG_INF"):
            assert hdus[name].header["SECTION"] == "quality" and hdus[name].header["BITPIX"] == 16
            assert gas.view(name, "HII")[0, 1] == -99
        assert hdus["NE_SII_SOLVER_FLAG"].header["MISSCODE"] == -99
        assert hdus["PG16_LOG_INF"].header["SCALE"] == "code"
        assert hdus["PYQZ_EXCEPTION"].header["MASKTRUE"] == 1
        assert "TE_NII_SOLVER_FLAG" not in hdus and "O_PLUS_SOLVER_FLAG" not in hdus
        assert hdus["LOG_SIGMA_SFR"].header["SCALE"] == "log10"
        assert hdus["SFR_HA"].header["PHYSUNIT"] == "M_sun/yr"
        assert hdus[0].header["O3S2DEN"] == gas.metadata["c20"]["o3s2_denominator"]
        assert hdus[0].header["NETEMP"] == 10000.
        assert hdus["NE_SII"].header["BUNIT"] == "cm-3"
        assert hdus["NE_SII_FILLED"].header["SECTION"] == "quality"
        assert hdus[0].header["JY22SHA"] == jy22.GRID_SHA256
        assert hdus[0].header["PYQZSEED"] == pyqz.SEED
        assert hdus[0].header["NBGRERR"] == nebulabayes.GRID["grid_error"]
        assert hdus["PYQZ_FLAG"].header["BITPIX"] == 32
        assert hdus["NB_LOGPK_RELIABLE"].header["SECTION"] == "quality"
        assert hdus["JY22_FIT_OK"].header["MISSCODE"] == -99
        for key in ("C20_N2_NROOT", "O_H_R3_C20_VALID", "COMBINED_C20_METHOD", "COMBINED_C20_NMETHOD"):
            assert hdus.index_of(key) < hdus.index_of("GAS_E_BV_BD")
            assert hdus[key].header["SECTION"] == "quality"
        assert hdus["O_H_O3S2_C20"].header["SCALE"] == "12+log10"
        assert hdus["O_H_COMBINED_C20_ERR"].header["PHYSUNIT"] == "dex"
        assert hdus["COMBINED_C20_FORMAL_ERR"].header["BUNIT"] == "dex"
        assert hdus["C20_RS32_WEIGHT"].header["BUNIT"] == "1"
    with path.open("ab") as stream:
        stream.write(b"x")
    with pytest.raises(ValueError, match="digest"):
        read_fresh(manifest, "gas")


def test_lookup_digest_is_required_for_gas_only(native):
    (native.resources / SII_LOOKUP).write_bytes(b"changed")
    with pytest.raises(ValueError, match="emissivity lookup"):
        build_run(native, "broken", ["gas"])


def test_grid_identity_checked_before_fitting(native):
    (native.resources / JY22_GRID).write_bytes(b"changed")
    with pytest.raises(ValueError, match="JY22 grid checksum"):
        build_run(native, "broken", ["gas"])
    assert not native.build_dir("broken").exists()


def test_ew_cli_has_no_mass_or_gas_processing(native, tmp_path, capsys):
    (native.resources / JY22_GRID).unlink()
    (native.resources / SII_LOOKUP).unlink()
    (native.resources / "MAUVE_Inclination.dat").unlink()
    args = ["build", "IC3392", "--band", "7000", "--module", "ewha", "--workspace", str(tmp_path),
            "--resources", str(native.resources), "--build", "solo"]
    assert main(args) == 0
    manifest = Path(capsys.readouterr().out.strip())
    result = read_fresh(manifest, "ewha")
    assert list(result.images) == ["CONT_HA_NPIX", "OBS_HA6562_FLUX", "CONT_HA_MEAN", "PROXY_EWHA"]
    assert result.images["CONT_HA_NPIX"].dtype.name == "int32"
    np.testing.assert_allclose(result.images["PROXY_EWHA"], [[250., 2.5, 250.]])
    with pytest.raises(SystemExit):
        main(args + ["--variant", "SFH16"])
    with pytest.raises(SystemExit):
        main(args + ["--module", "ewha"])


def test_ambiguous_input_or_truncated_cube_never_creates_manifest(native):
    folder = native.ngist / "IC3392"
    other = folder / "IC3392_gas_bin_maps.fits"
    other.write_bytes(b"duplicate")
    with pytest.raises(ValueError, match="gas_bin"):
        build_run(native, "trial", ["gas"])
    other.unlink()
    (folder / "IC3392_CONTcube.fits").write_bytes(b"broken")
    with pytest.raises((ValueError, OSError)):
        build_run(native, "trial", ["gas", "ewha"])
    assert not native.build_dir("trial").exists()
