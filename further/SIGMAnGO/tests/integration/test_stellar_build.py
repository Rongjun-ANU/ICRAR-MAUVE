"""Two 7000 fits share the native bin grid, with different CONFIGs, weights and dust."""

import json
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest
import yaml

from sigmango import Layout, Run, __version__, build_run, plan_run, read_fresh
from sigmango.cli import main
from sigmango.io.provenance import digest, fingerprint


ORDER = ["PRIMARY", "FLUX_R_CORR", "FLUX_R_CORR_ERR", "ML_R", "LOG_MSTAR", "LOG_MSTAR_ERR",
         "LOG_SIGMA_MSTAR", "LOG_SIGMA_MSTAR_ERR", "MAG_R_OBS", "MAG_R_OBS_ERR", "MAG_R_CORR",
         "MAG_R_CORR_ERR", "L_R", "L_R_ERR"]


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
    spectral["BUNIT"] = "1e-40 erg2 s-2 cm-4 Angstrom-2"
    stat = fits.ImageHDU(np.ones_like(data.data), header=spectral, name="STAT")
    fits.HDUList([fits.PrimaryHDU(), data, stat]).writeto(cubes / "IC3392_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits.gz")
    layouts = []
    for variant, mdeg, dust in (("regular", 12, 0.), ("SFH16", 16, .1)):
        run = Run("IC3392", "7000", variant)
        layout = Layout.from_workspace(run, tmp_path, resources)
        folder = layout.ngist / run.folder
        folder.mkdir(parents=True)
        sfh = dict(LMIN=4800, LMAX=7000, MDEG=mdeg, METHOD="ppxf", LIBRARY="EMILES/", LSF_TEMP="lsf_t",
                   SPEC_EMICLEAN=False, NORM_TEMP="LIGHT", TEMPLATE_SET="miles", REGUL=1e-5,
                   FIXED=True, SPEC_MASK="specMask_KIN_narrow10", MC_PPXF=0)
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
        assert not p.masks
        assert list(p.images) == ORDER[1:]
        np.testing.assert_equal(p.view("LOGMSTAR"), p.images["LOG_MSTAR"])
        np.testing.assert_equal(p.view("MAGNITUDE_R_UNCORRECTED"), p.images["MAG_R_OBS"])
        info = doc["products"]["stellar"]
        assert info["schema"] == "0.2" and not info["masks"] and not info["quality"]
        assert info["provsha"] == fingerprint(doc["provenance"])
        assert info["metasha"] == fingerprint({k: v for k, v in info.items() if k != "metasha"})
        assert not layout.release.exists()
        with fits.open(path.parent / doc["products"]["stellar"]["path"]) as h:
            assert h[0].header["VARIANT"] == layout.run.variant
            assert h[0].header["MLMODE"] == "light_norm_to_r"
            assert h["L_R"].header["BUNIT"] == "Lsol_R"
            assert h["LOG_MSTAR"].header["PHYSUNIT"] == "Msol"
            assert h["MAG_R_OBS_ERR"].header["BUNIT"] == "mag"
            assert [x.name for x in h] == ORDER
            assert all(x.verify_checksum() and x.verify_datasum() for x in h)
            head = h[0].header
            assert not set(head) & {"PROFILE", "BUILD", "PROVSHA", "METASHA", "MLNMC"}
            expected = dict(SIGMVER=__version__, NGISTVER="7.6.8", MODULE="stellar", RUN_ID=layout.run.run_id,
                            SCHEMAV="0.2", DATE=p.provenance["created_utc"][:19], CUBEID="IC3392", RUN="7000",
                            SFHMETH="ppxf", FIXKIN=True, REGUL=1e-5, SFHMASK="specMask_KIN_narrow10",
                            IMF="Chabrier", NORMTEMP="LIGHT", MLNORM="NGIST_PREPARED", SSPLIB="EMILES",
                            MLTABLE="BaSTI+Chabrier.dat", FILTER="bessell-R", MAGSYS="AB", MSUN_R=4.61,
                            RMINCOV=.90, RPHOT="BIN_MEAN", DUSTLAW="Calzetti", R_V=4.05, ATTWAVE=.64,
                            K_R=pytest.approx(3.433112), DIST_MPC=16.5, INCLDEG=45., Q0=.2, EBVERR="ABSENT",
                            MLERR="ABSENT", LMIN=4800, LMAX=7000, VELSCALE=41.)
            for key, value in expected.items():
                assert head[key] == value, key
            np.testing.assert_allclose(p.images["LOG_MSTAR_ERR"], .4 * p.images["MAG_R_CORR_ERR"])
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


def set_mc(layout, samples, *, write=True, wrong_degree=False):
    """nGIST 7.6.8 writes one WEIGHTS_MC binary table per draw."""
    folder = layout.ngist / layout.run.folder
    config = yaml.safe_load((folder / "CONFIG").read_text())
    config["SFH"]["MC_PPXF"] = len(samples)
    (folder / "CONFIG").write_text(yaml.safe_dump(config))
    weights = folder / (layout.run.run_id + "_sfh-weights.fits.gz")
    with fits.open(weights, memmap=False) as source:
        central = fits.HDUList([h.copy() for h in source])
    for hdu in central:
        hdu.header["MC_PPXF"] = len(samples)
    central.writeto(weights, overwrite=True)
    if not write:
        return
    hdus = [central[0].copy()]
    if wrong_degree:
        hdus[0].header["MDEG"] = 99
    for i, draw in enumerate(samples):
        col = fits.Column(name="WEIGHTS_MC", format=f"{len(draw)}D", array=[draw])
        hdus.append(fits.BinTableHDU.from_columns([col], name=f"MC_ITER_{i}"))
    fits.HDUList(hdus).writeto(folder / (layout.run.run_id + "_sfh-weights_mc.fits.gz"))


@pytest.mark.parametrize("variant", [0, 1])
def test_mc_uses_each_refit_and_propagates_only_into_mass_errors(fits_pair, variant):
    layout = fits_pair[variant]
    baseline = read_fresh(build_run(layout, "central", ["stellar"]), "stellar")
    set_mc(layout, [[1., 0.], [.5, .5], [0., 1.], [np.nan, np.nan], [0., 0.]])
    path = build_run(layout, "sample", ["stellar"])
    doc = json.loads(path.read_text())
    assert doc["provenance"]["inputs"]["sfh_weights_mc"]["name"].startswith(layout.run.run_id + "_sfh-")
    p = read_fresh(path, "stellar")
    with fits.open(path.parent / doc["products"]["stellar"]["path"]) as h:
        assert [x.name for x in h] == ORDER[:4] + ["ML_R_ERR"] + ORDER[4:]
        assert h[0].header["MLERR"] == "MC" and h[0].header["MLNMC"] == 3
        assert h["ML_R_ERR"].header["BUNIT"] == h["ML_R"].header["BUNIT"] == "Msol/Lsol_R"
    # The fixture gives the three usable realisations M/L of 2, 3 and 4.
    np.testing.assert_allclose(p.images["ML_R_ERR"], [[.68, .68, np.nan]], rtol=1e-13)
    assert p.metadata["templates"]["mc"]["usable_per_bin"] == [3]
    for key in baseline.images:
        if key in ("LOG_MSTAR_ERR", "LOG_SIGMA_MSTAR_ERR"):
            expected = np.hypot(baseline.images[key], .68 / (np.log(10.) * p.images["ML_R"]))
            np.testing.assert_allclose(p.images[key], expected, rtol=1e-13)
        else:
            np.testing.assert_equal(p.images[key], baseline.images[key])


@pytest.mark.parametrize("write", [True, False])
def test_mc_missing_or_too_few_valid_draws_omits_error(fits_pair, write):
    layout = fits_pair[0]
    set_mc(layout, [[1., 0.], [0., 0.]], write=write)
    plan = plan_run(layout, "mc", ["stellar"])
    assert plan.ready and ("sfh_weights_mc" in plan.inputs) == write
    path = build_run(layout, "mc", ["stellar"])
    p = read_fresh(path, "stellar")
    assert list(p.images) == ORDER[1:]
    head = fits.getheader(path.parent / "IC3392_stellar.fits")
    assert head["MLERR"] == "ABSENT" and "MLNMC" not in head


@pytest.mark.parametrize("mismatch", ["config", "shape"])
def test_reject_mismatched_mc_file(fits_pair, mismatch):
    layout = fits_pair[0]
    draw = [1., 0., 0.] if mismatch == "shape" else [1., 0.]
    set_mc(layout, [draw, draw], wrong_degree=mismatch == "config")
    with pytest.raises(ValueError, match="MDEG|dimensions"):
        build_run(layout, "mc", ["stellar"])
    assert not layout.build_dir("mc").exists()


def test_projected_geometry_without_inclination(fits_pair):
    layout = fits_pair[0]
    (layout.resources / "MAUVE_Inclination.dat").write_text("NGC4321 32\n")
    path = build_run(layout, "projected", ["stellar"])
    assert read_fresh(path, "stellar").metadata["projected_only"]
    head = fits.getheader(path.parent / "IC3392_stellar.fits")
    assert "INCLDEG" in head and head["INCLDEG"] is None and head["INCLFACT"] == 1.


def test_wrong_mc_iteration_and_ambiguous_match(fits_pair):
    layout = fits_pair[0]
    set_mc(layout, [[1., 0.], [0., 1.]])
    folder = layout.ngist / layout.run.folder
    mc = folder / "IC3392_sfh-weights_mc.fits.gz"
    with fits.open(mc) as hdus:
        bad = fits.HDUList([h.copy() for h in hdus])
    bad[-1].name = "MC_ITER_2"
    bad.writeto(mc, overwrite=True)
    with pytest.raises(ValueError, match="MC_ITER"):
        build_run(layout, "mcorder", ["stellar"])
    (folder / "IC3392_sfh_weights_mc.fits.gz").write_bytes(mc.read_bytes())
    plan = plan_run(layout, "multiple", ["stellar"])
    assert not plan.ready and "ambiguous" in str(plan.issues)


@pytest.mark.parametrize("field", ["provenance", "metadata", "header", "order"])
def test_reject_damaged_stellar_manifest_or_rewritten_fits(fits_pair, field):
    path = build_run(fits_pair[0], "integrity", ["stellar"])
    doc = json.loads(path.read_text())
    info = doc["products"]["stellar"]
    if field == "provenance":
        doc["provenance"]["build"] = "different"
    elif field == "metadata":
        info["metadata"]["integrated"]["log_mstar"] += 1
    else:
        file = path.parent / info["path"]
        with fits.open(file, memmap=False) as h:
            changed = fits.HDUList([u.copy() for u in h])
        if field == "header":
            changed[0].header["MDEG"] = 99
        else:
            changed[1], changed[2] = changed[2], changed[1]
            info["order"] = [u.name for u in changed[1:]]
        changed.writeto(file, overwrite=True, checksum=True)
        info["sha256"] = digest(file)
        info["metasha"] = fingerprint({k: v for k, v in info.items() if k != "metasha"})
    path.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="stellar"):
        read_fresh(path, "stellar")
