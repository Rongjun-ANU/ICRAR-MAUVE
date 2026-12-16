"""Exercise production FITS I/O on overlapping, disjoint and excluded pixels."""

import json

import numpy as np
import pytest
from astropy.io import fits

from sigmango import Layout, Run
from sigmango.io.schema import load_schema


@pytest.fixture(scope="module")
def schema():
    return load_schema()


@pytest.fixture
def sample(tmp_path, schema):
    from sigmango.io.legacy import HalphaProduct

    run = Run("IC3392", "7000")
    layout = Layout.from_workspace(run, tmp_path)
    grid = fits.Header(dict(WCSAXES=2, CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=2., CRPIX2=1.,
                            CRVAL1=123., CRVAL2=14., CDELT1=-.0001, CDELT2=.0001,
                            CUNIT1="deg", CUNIT2="deg"))
    # shared, HII-only, SF-only, ambiguous, upper and excluded
    values = np.array([[1., 2., 3.], [4., 5., np.nan]])
    data = {k: np.zeros(values.shape, dtype=bool) for k in schema.masks}
    data.update(KEEP=np.isfinite(values), VALID_BIN=np.isfinite(values),
                BALMER=values <= 4., HII=values <= 2., SF=np.isin(values, (1., 3.)),
                UNCLASSIFIED1=values == 4., UNCLASSIFIED2=values == 4.,
                UPPER=values == 5., SUBSTITUTED=values == 5.,
                NII_BPT=np.array([[1, 1, 2], [0, -1, -1]], dtype="i2"),
                SII_BPT=np.array([[1, 1, 1], [0, -1, -1]], dtype="i2"),
                HA6562_FLUX_CORR=values * 10,
                HA6562_FLUX_ERR_CORR=np.array([[1., 2., np.nan], [4., 5., np.nan]]),
                HA_SFR_INPUT=values * 10, L_HA=values * 1e41,
                SFR_HA=values, SIGMA_SFR=values * 2, LOG_SIGMA_SFR=np.log10(values * 2))
    record = dict(schema_version=schema.version, software_version="0.1.dev", source_sha256="a"*64,
                  recipe_sha256="b"*64, input_sha256={"gas_bin": "c"*64, "config": "e"*64},
                  resource_sha256={"inclination": "d"*64}, resource_versions={"inclination": "1"},
                  cube=run.cube, run=run.band, product="gas", build="trial-01",
                  created_utc="2026-12-14T00:00:00Z", seed=0, dust_law="calzetti", imf="Chabrier",
                  calibrations=["Calzetti2007"], flags_version="1",
                  geometry=dict(area_kpc2=.25, inclination_factor=.5, distance_mpc=16.5))
    trial = HalphaProduct(data, grid, record)
    targets = {}
    for field in schema.layouts[run.band, "gas"].values():
        if field.action == "View" and field.target in data:
            targets[field.name] = np.where(data[field.selection], data[field.target], np.nan)
    return layout, trial, targets


def test_swapped_masks_cannot_match_withheld_targets(sample, schema):
    from scripts.compare_products import check_targets

    layout, trial, targets = sample
    maps = trial.images
    maps["HII"], maps["SF"] = maps["SF"], maps["HII"]
    with pytest.raises(ValueError, match="HA6562_FLUX_CORR_HII"):
        check_targets(trial, targets, trial.grid, schema)


def test_compare_fk5_in_native_frame_without_precessing_equal_coordinates(sample):
    from scripts.compare_products import sky_check

    _, product, _ = sample
    hdr = product.grid
    hdr["RADESYS"] = "FK5"
    hdr["EQUINOX"] = 2000.
    hdr["CRVAL1"] = 187.18130372552
    hdr["CRVAL2"] = 14.999457700201
    assert sky_check(hdr, hdr.copy(), (438, 437))["max_shift_arcsec"] == 0
    other = hdr.copy()
    other["EQUINOX"] = 1950.
    with pytest.raises(ValueError):
        sky_check(hdr, other, (438, 437))


def test_publish_reopen_and_reconstruct(sample, schema):
    from scripts.compare_products import check_targets
    from sigmango.io.reader import open_build
    from sigmango.io.writer import write_trial

    layout, trial, targets = sample
    verify = lambda p: check_targets(p, targets, trial.grid, schema)
    path = write_trial(layout, trial, schema, verify)
    assert path == layout.build_dir("trial-01") / "IC3392_gas.fits"
    assert not layout.release_dir.exists()
    report = json.loads((path.parent / "comparison.json").read_text())
    assert report["fields"]["HA6562_FLUX_CORR_SF"]["different"] == 0
    assert report["fields"]["HA6562_FLUX_ERR_CORR_SF"]["finite"] == 1
    assert report["max_shift_arcsec"] == 0
    assert report["fits_bytes"] == path.stat().st_size
    result = open_build(path.parent, schema)
    assert result.provenance == trial.provenance
    assert result.images["HII"].dtype == bool
    np.testing.assert_equal(result.images["NII_BPT"], trial.images["NII_BPT"])
    with fits.open(path) as hdus:
        assert len(hdus) == 21 and hdus[0].data is None
        assert [h.name for h in hdus[6:8]] == ["HII", "SF"]
        assert all(h.verify_checksum() == h.verify_datasum() == 1 for h in hdus)
        assert not any(h.name.endswith(("_SF", "_HII")) for h in hdus)
        assert hdus["SIGMA_SFR"].header["BUNIT"] == "M_sun/yr/kpc2"
    for name, expected in targets.items():
        np.testing.assert_equal(result.legacy_view(name, schema), expected)
    np.testing.assert_equal(result.legacy_view("HALPHA_SFR_CORR_HII", schema)[0], [2., 4., np.nan])
    with pytest.raises(FileExistsError):
        write_trial(layout, trial, schema, verify)
    with path.open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(ValueError, match="digest|hash|size"):
        open_build(path.parent, schema)


def test_interruption_preserves_the_last_verified_build(sample, schema):
    from sigmango.io.writer import write_trial
    from sigmango.io.reader import open_build
    from scripts.compare_products import check_targets

    layout, trial, expected = sample
    first = write_trial(layout, trial, schema, lambda p: check_targets(p, expected, trial.grid, schema))
    previous = {p.name: p.read_bytes() for p in first.parent.iterdir()}
    trial.provenance["build"] = "trial-02"

    def interrupted(_):
        raise InterruptedError

    with pytest.raises(InterruptedError):
        write_trial(layout, trial, schema, interrupted)
    assert not layout.build_dir("trial-02").exists()
    assert previous == {p.name: p.read_bytes() for p in first.parent.iterdir()}
    assert open_build(first.parent, schema).provenance["build"] == "trial-01"


@pytest.mark.parametrize("case", ["flux", "uncertainty", "mask", "schema", "unit", "coordinates",
                                   "interrupted", "identity", "geometry", "linked"])
def test_rejected_build_never_looks_complete(sample, schema, case, tmp_path):
    from scripts.compare_products import check_targets
    from sigmango.io.writer import write_trial
    from sigmango.io.reader import open_build

    layout, trial, targets = sample
    expected_grid = trial.grid.copy()
    if case == "flux":
        trial.images["HA6562_FLUX_CORR"][0, 0] += 1
    if case == "uncertainty":
        trial.images["HA6562_FLUX_ERR_CORR"][0, 2] = 3
    if case == "mask":
        trial.images["SF"][0, 0] = False
    if case == "schema":
        trial.images["HII"] = trial.images["HII"].astype(float)
    if case == "identity":
        trial.provenance["cube"] = "IC9999"
    if case == "geometry":
        trial.provenance["geometry"]["area_kpc2"] = .125
    if case == "coordinates":
        trial.grid["CRPIX2"] += 1
    if case == "linked":
        layout.work.symlink_to(tmp_path, target_is_directory=True)

    def verify(p):
        if case == "interrupted":
            raise InterruptedError("test interruption before completion")
        return check_targets(p, targets, expected_grid, schema)

    if case == "unit":
        # Explicitly try to use the per-pixel SFR as a density.
        trial.images["SIGMA_SFR"] = trial.images["SFR_HA"]
    with pytest.raises((ValueError, InterruptedError)):
        write_trial(layout, trial, schema, verify)
    if case != "linked":
        out = layout.build_dir("trial-01")
        assert not out.exists()
        with pytest.raises(FileNotFoundError):
            open_build(out, schema)


@pytest.mark.parametrize("corrupt", ["unit", "checksum", "name", "wcs", "provenance", "mask", "code"])
def test_reject_corrupted_fits_even_with_fresh_checksum(sample, schema, tmp_path, corrupt):
    from sigmango.io.writer import write_trial
    from sigmango.io.reader import read_trial
    from scripts.compare_products import check_targets

    layout, trial, targets = sample
    original = write_trial(layout, trial, schema, lambda p: check_targets(p, targets, trial.grid, schema))
    copy = tmp_path / "corrupt.fits"
    with fits.open(original, memmap=False) as hdus:
        if corrupt == "unit":
            hdus["SIGMA_SFR"].header["BUNIT"] = "M_sun/yr"
        elif corrupt == "wcs":
            hdus["HII"].header["CRPIX1"] += 1
        elif corrupt == "name":
            hdus[-1].name = "HII"
        elif corrupt == "provenance":
            hdus[0].header["CUBEID"] = "IC1234"
        elif corrupt == "mask":
            hdus["SF"].data[0, 0] = 255
        elif corrupt == "code":
            hdus["SII_BPT"].data[0, 0] = -99
        else:
            for h in hdus:
                del h.header["CHECKSUM"]
                del h.header["DATASUM"]
        hdus.writeto(copy, checksum=corrupt != "checksum")
    with pytest.raises(ValueError):
        read_trial(copy, schema)
