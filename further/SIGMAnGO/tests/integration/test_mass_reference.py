"""Synthetic P0.7 mass reference cases. Do not invoke the science driver."""

import hashlib

import numpy as np
import pytest
from astropy.io import fits


def mass(path, values, *, script="a", unit="Msol/Lsol_R", shift=0.0):
    ml = fits.ImageHDU(np.array([values], dtype=">f8"), name="ML_R")
    ml.header.update(BUNIT=unit, CRPIX1=1.0 + shift, MLMODE="light_norm_to_r")
    ml.header.add_history("ML_R config_sha256=" + "f" * 64)
    ml.header.add_history("ML_R mass_script_sha256=" + script * 64)
    ml.header.add_history("ML_R astropy_version=7.0.2")
    fits.HDUList([fits.PrimaryHDU(), ml]).writeto(path)
    return path


def test_numeric_and_history_changes_are_independent(tmp_path):
    from scripts.check_mass_reference import compare_mass

    a = mass(tmp_path / "a.fits", [1., np.nan, np.inf, -np.inf])
    b = mass(tmp_path / "b.fits", [1., np.nan, np.inf, -np.inf], script="b")
    result = compare_mass(a, b)
    assert result["exact_arrays"] and result["matching_headers"]
    assert result["provenance_changes"] == {"mass_script_sha256": ["a" * 64, "b" * 64]}
    assert result["hdus"][1]["status"] == "exact"
    c = mass(tmp_path / "c.fits", [np.nextafter(1., 2.), -np.inf, -np.inf, np.nan])
    row = compare_mass(a, c)["hdus"][1]
    assert row["status"] == "different" and row["different_finite"] == 1
    assert row["different_support"] == 3 and row["first_yx"] == [0, 0]
    assert row["max_abs"] == np.spacing(1.)


def test_reference_coverage_units_and_coordinates(tmp_path):
    from scripts.check_mass_reference import compare_mass

    a = mass(tmp_path / "a.fits", [np.nan])
    b = mass(tmp_path / "b.fits", [np.nan], unit="other", shift=1.)
    result = compare_mass(a, b)
    assert not result["matching_headers"]
    assert set(result["hdus"][1]["changed_cards"]) == {"BUNIT", "CRPIX1"}
    assert result["hdus"][1]["status"] == "no_finite"
    assert not result["exact_arrays"]
    c = mass(tmp_path / "c.fits", [0., -0.])
    with pytest.raises(ValueError, match="shape"):
        compare_mass(a, c)
    d = mass(tmp_path / "d.fits", [0., 0.])
    assert compare_mass(c, d)["hdus"][1]["different_finite"] == 1


@pytest.mark.parametrize("stem", ["spatial_binning_maps", "SPATIAL_BINNING_maps"])
def test_refit_uses_original_binning_and_own_fit_in_fresh_directory(tmp_path, stem):
    from scripts.check_mass_reference import stage_trial

    root = tmp_path / "input"
    root.mkdir()
    files, inputs = {}, {}
    for role, name in (("spatial_binning", f"IC3392_{stem}.fits"),
                       ("sfh_maps", "IC3392_SFH16_sfh_maps.fits"),
                       ("sfh_weights", "IC3392_SFH16_sfh_weights.fits"), ("config", "CONFIG")):
        payload = role.encode()
        (root / name).write_bytes(payload)
        owner = "7000" if role == "spatial_binning" else "7000_SFH16"
        inputs[role] = owner + "." + role
        files[inputs[role]] = dict(path=name, sha256=hashlib.sha256(payload).hexdigest())
    pair = dict(run="7000", variant="SFH16", inputs=inputs)
    trial = tmp_path / "trial"
    result = stage_trial(root, files, pair, trial)
    assert result.name == f"IC3392_SFH16_{stem}_further.fits"
    assert not result.exists()
    for role, key in inputs.items():
        name = files[key]["path"]
        if role == "spatial_binning":
            name = f"IC3392_SFH16_{stem}.fits"
        assert (result.parent / name).read_bytes() == role.encode()
    with pytest.raises(FileExistsError):
        stage_trial(root, files, pair, trial)
    (root / "CONFIG").write_text("changed")
    with pytest.raises(ValueError, match="SHA-256"):
        stage_trial(root, files, pair, tmp_path / "new")


def test_trial_requires_new_scratch_and_verified_cube(tmp_path):
    from scripts.check_mass_reference import prepare_output, verified_cube

    root = tmp_path / "workspace"
    root.mkdir()
    with pytest.raises(ValueError, match="outside"):
        prepare_output(root, root / "input")
    trial = prepare_output(root, tmp_path / "trial")
    with pytest.raises(FileExistsError):
        prepare_output(root, trial)
    original = root / "cube.fits.gz"
    original.write_bytes(b"protected")
    entry = dict(path=original.name, sha256=hashlib.sha256(b"protected").hexdigest())
    assert verified_cube(root, entry, None) == original
    copy = trial / original.name
    copy.write_bytes(b"other")
    with pytest.raises(ValueError, match="SHA-256"):
        verified_cube(root, entry, copy)
    copy.write_bytes(b"protected")
    assert verified_cube(root, entry, copy) == copy
    copy.with_suffix("").write_bytes(b"interloper")
    with pytest.raises(ValueError, match="competing"):
        verified_cube(root, entry, copy)


def test_replay_uses_archived_magnitudes_and_mass_to_light_ratio(tmp_path):
    from scripts.check_mass_reference import replay_final

    def image(name, value):
        return fits.ImageHDU(np.array([[value, np.nan]]), name=name)

    bins = image("BINID", 1.)
    bins.header.update(CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
                       CDELT1=-.2 / 3600, CDELT2=.2 / 3600)
    actual = 10 ** (-.4 * (22.5 - 5 * np.log10(16.5e5) - 4.61)) * 2.
    archive, fresh = tmp_path / "archive.fits", tmp_path / "fresh.fits"
    for path, mag, flux in ((archive, 22.5, np.nextafter(1., 2.)), (fresh, 20., 1.)):
        fits.HDUList([
            fits.PrimaryHDU(), bins, image("MAGNITUDE_R", mag), image("MAGNITUDE_R_ERR", .25),
            image("ML_R", 2.), image("FLUX_R_corr", flux),
            image("FLUX_R_corr_ERR", np.log(10.) / 2.5 * .25),
            image("LOGMSTAR", np.log10(actual)), image("LOGMASS_SURFACE_DENSITY", 0.),
            image("LOGMASS_SURFACE_DENSITY_ERR", np.nan)
        ]).writeto(path)
    replay = replay_final(archive, fresh, inclination_deg=0.)
    assert replay["FLUX_R_corr"]["archive"]["max_steps"] == 1
    for name in ("FLUX_R_corr", "FLUX_R_corr_ERR", "LOGMSTAR"):
        assert replay[name]["fresh"]["max_steps"] == 0
    assert replay["LOGMASS_SURFACE_DENSITY"]["fresh"]["different_finite"] == 1
    assert replay["LOGMASS_SURFACE_DENSITY_ERR"]["fresh"]["different_support"] == 1
    assert replay["LOGMASS_SURFACE_DENSITY_ERR"]["fresh"]["max_steps"] is None
