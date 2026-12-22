"""Build each stage from native inputs with no precomputed maps."""

import json
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest
import yaml

from sigmango import Layout, Run, build_run, read_fresh
from sigmango.cli import main
from sigmango.io import line_flags
from sigmango.io.development import development_layout
from sigmango.io.fresh import (FreshProduct, _gas_aliases, reconstruct_bpt_diagnostics, reconstruct_combined_c20,
                               reconstruct_individual_c20, reconstruct_model_masks,
                               reconstruct_strong_lines, write_product)
from sigmango.io.inputs import CHECKOUT, JY22_GRID, SII_LOOKUP
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import load_schema
from sigmango.metallicity import curti20, strong_lines
from sigmango.models import jy22, nebulabayes, pyqz
from sigmango.nebular.bpt import floor_errors
from sigmango.pipeline import _gas_layout
from sigmango.regions import BPT_CODES, BPT_LINES, BPT_MASKS, select_regions
from scripts.check_curti20 import original_recipe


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


@pytest.mark.parametrize("band,nlines", [("7000", 12), ("8900", 16)])
def test_reddening_then_adjacent_corrected_pairs_before_abundances(band, nlines):
    archive = development_layout(load_schema(), band, "gas")
    layout = _gas_layout(archive)
    assert archive.measurements[:2] == ("GAS_E_BV_BD", "GAS_E_BV_BD_ERR")
    assert layout.measurements[:2] == ("GAS_E_BV", "GAS_E_BV_ERR")
    lines = layout.coverage.lines
    assert len(lines) == nlines
    suffixes = ("_FLUX_CORR", "_FLUX_ERR_CORR")
    block = slice(2, 2 + 2*nlines)
    assert archive.measurements[block] == tuple(k + s for s in suffixes for k in lines)
    assert layout.measurements[block] == tuple(k + s for k in lines for s in suffixes)
    assert layout.measurements[block.stop] == "L_HA"
    assert block.stop < layout.measurements.index("O_H_D16")
    for old, new in zip(archive.measurements[:2], layout.measurements[:2]):
        assert layout.targets[old] == new and layout.sources[new] == archive.sources[old]
        assert old not in layout.order


@pytest.mark.parametrize("version", ["0.1", "0.2", "0.3", "0.4", "0.5", "0.6"])
def test_earlier_gas_mask_names(tmp_path, version):
    """Earlier files still expose their stored regions and both scheme 1 names."""
    record = dict(schema="0.1", run=dict(cube="IC3392", band="7000"))
    path = tmp_path / "IC3392_gas.fits"
    scheme1 = "SF" if version in ("0.1", "0.2") else "HII+COMP"
    names = ["BALMER", "HII", scheme1]
    if scheme1 == "SF":
        names.extend(["NONHII", "NONSF"])
    if version in ("0.1", "0.2", "0.3"):
        names.extend(["UNCLASSIFIED1", "UNCLASSIFIED2"])
    has_upper = version in ("0.5", "0.6")
    names.extend(["SFR_UPPER"] if has_upper else ["UPPER", "SUBSTITUTED"])
    if version != "0.6":
        names.extend(["MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK"])
    statuses = ["NB_VALID", "PYQZ_VALID", "JY22_VALID"] if version == "0.6" else []
    if statuses:
        names.extend(BPT_MASKS)
    if version == "0.1":
        names = ["KEEP", "VALID_BIN", *names]
    names.append("O_H_PG16_VALID")
    quality = names + statuses
    order = quality + ["GAS_E_BV_BD", "GAS_E_BV_BD_ERR"] + (["SFR_HA"] if has_upper else [])
    order.extend(["COMBINED_C20_FORMAL_ERR", "O_H_PG16"])
    info = dict(path=path.name, metadata={}, order=order, masks=names, quality=quality)
    if version != "0.1":
        info["schema"] = version
    header = fits.Header(dict(PROFILE="FRESH-1", MODULE="gas", SCHEMAV=version,
                              PROVSHA=fingerprint(record), METASHA=fingerprint(info)))
    sky = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=1., CRPIX2=1.,
                           CRVAL1=131., CRVAL2=4., CDELT1=-.0001, CDELT2=.0001))
    images = [fits.ImageHDU(np.array([[1, 0]], dtype=np.uint8), header=sky, name=k) for k in names]
    for key in statuses:
        hdu = fits.ImageHDU(np.array([[0, -99]], dtype=np.int16), header=sky, name=key)
        hdu.header["MISSCODE"] = -99
        images.append(hdu)
    images.append(fits.ImageHDU(np.array([[0., .32]]), header=sky, name="GAS_E_BV_BD"))
    images.append(fits.ImageHDU(np.array([[.02, np.nan]]), header=sky, name="GAS_E_BV_BD_ERR"))
    if has_upper:
        images[names.index("SFR_UPPER")].data[:] = [[0, 1]]
        images.append(fits.ImageHDU(np.array([[1., 2.]]), header=sky, name="SFR_HA"))
    images.append(fits.ImageHDU(np.array([[.1, np.nan]]), header=sky, name="COMBINED_C20_FORMAL_ERR"))
    images.append(fits.ImageHDU(np.array([[8.9, np.nan]]), header=sky, name="O_H_PG16"))
    fits.HDUList([fits.PrimaryHDU(header=header), *images]).writeto(path, checksum=True)
    info["sha256"] = digest(path)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(dict(profile="FRESH-1", status="complete", provenance=record,
                                        products=dict(gas=info))))
    gas = read_fresh(manifest, "gas")
    assert list(gas.masks) == names[:-1] + ["O_H_PG16_SCAL_VALID"] and gas.schema == version
    np.testing.assert_equal(gas.view("O_H_PG16_SCAL"), [[8.9, np.nan]])
    np.testing.assert_equal(gas.view("GAS_E_BV"), [[0., .32]])
    np.testing.assert_equal(gas.view("GAS_E_BV_ERR"), [[.02, np.nan]])
    for retired in ("O_H_PG16", "O_H_PG16_VALID", "GAS_E_BV_BD", "GAS_E_BV_BD_ERR"):
        assert retired not in gas.images and retired not in gas.masks
        with pytest.raises(KeyError):
            gas.view(retired)
    assert gas.image_name("HII+COMP") == scheme1
    assert gas.images["COMBINED_C20_IVAR_ERR"] is gas.images["COMBINED_C20_FORMAL_ERR"]
    np.testing.assert_equal(gas.view("COMBINED_C20_IVAR_ERR"), [[.1, np.nan]])
    assert gas.masks["HII+COMP"] is gas.images["SF"]
    if version == "0.6":
        np.testing.assert_equal(gas.masks["MODEL_CORR_INPUT_OK"], [[True, False]])
        np.testing.assert_equal(gas.masks["BPT_CASES"], [[True, False]])
    np.testing.assert_equal(gas.view("BALMER", "HII+COMP"), gas.view("BALMER", "SF"))
    for name in ("UNCLASSIFIED1", "UNCLASSIFIED2", "UPPER", "SUBSTITUTED",
                 "MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK"):
        if name in names:
            np.testing.assert_equal(gas.view("BALMER", name), gas.masks[name])


def test_model_status_support_includes_failures_and_separates_inputs(tmp_path):
    images = dict(NB_VALID=np.array([[0, 1, -99]], np.int16),
                  PYQZ_VALID=np.array([[1, 0, -99]], np.int16),
                  PYQZ_FLAG=np.array([[0, -99, -99]], np.int32),
                  JY22_VALID=np.array([[-99, 0, 1]], np.int16))
    masks = reconstruct_model_masks(images)
    np.testing.assert_equal(masks["MODEL_CORR_INPUT_OK"], [[True, True, False]])
    np.testing.assert_equal(masks["MODEL_RAW_INPUT_OK"], [[False, True, True]])
    with pytest.raises(ValueError, match="disagree"):
        reconstruct_model_masks(dict(images, PYQZ_VALID=images["JY22_VALID"]))
    for bad in (np.array([[0, -1, 1]]), np.array([[0., 1., -99.]]), np.array([[1, 0, 1]], np.uint8)):
        with pytest.raises(ValueError, match="Invalid signed model status"):
            reconstruct_model_masks(dict(images, JY22_VALID=bad))
    # A different selection with the same count must fail before writing.
    path = tmp_path / "wrong.fits"
    for name in masks:
        wrong = {**images, **masks, "SF": masks[name], name: masks[name][:, ::-1]}
        with pytest.raises(ValueError, match=f"does not reproduce {name}"):
            write_product(path, "gas", wrong, {}, None, None, {})
    assert not path.exists()


def test_sfr_upper_includes_unclassified_and_differs_from_balmer_fallback():
    # HII, composite, unclassified, failed Hα, missing Hβ, missing SFR.
    masks = {key: np.array([values], bool) for key, values in {
        "HII": [1, 0, 0, 0, 0, 0], "HII+COMP": [1, 1, 0, 0, 0, 0],
        "BALMER": [1, 1, 1, 0, 0, 0], "HA6562_BAD": [0, 0, 0, 1, 0, 0],
        "HA6562_GOOD": [1, 1, 1, 0, 1, 0], "HB4861_BAD": [0, 0, 0, 1, 0, 0],
    }.items()}
    images = {**masks, "SFR_HA": np.array([[5., 4., 3., 2., 1., np.nan]]),
              "HA6562_FLUX_CORR": np.array([[100., 80., 60., 10., 45., np.nan]])}
    gas = FreshProduct(images, masks, fits.Header(), {"settings": {"gas": {"noise": 20.}}}, {})
    np.testing.assert_equal(gas.view("SFR_UPPER"), [[0, 1, 1, 1, 1, 0]])
    np.testing.assert_equal(gas.view("UPPER"), [[0, 0, 0, 1, 0, 0]])
    np.testing.assert_equal(gas.view("SUBSTITUTED"), [[0, 0, 0, 1, 1, 0]])
    np.testing.assert_equal(gas.view("HA_SFR_INPUT"), [[100., 80., 60., 20., 45., np.nan]])


def test_reconstructed_gas_regions_are_independent():
    # Undefined raw comparison, unstable sulphur, Balmer failure, stable AGN.
    masks = {key: np.array([values], bool) for key, values in {
        "BALMER": [1, 1, 0, 1], "BPT_CASES": [0, 1, 0, 1], "NII_BPT_PAIR": [1, 1, 1, 0],
        "HII": [0, 0, 0, 0], "HII+COMP": [0, 0, 0, 0],
    }.items()}
    codes = {key: np.array([values], np.int16) for key, values in {
        "NII_BPT_CENTRE": [1, 1, 1, 3], "NII_BPT_STABLE": [1, 1, 1, 3],
        "SII_BPT_CENTRE": [1, 1, 1, 2], "SII_BPT_STABLE": [1, 0, 1, 2],
    }.items()}
    gas = FreshProduct({**masks, **codes, "SIGMA_SFR": np.ones((1, 4))}, masks, fits.Header(), {}, {})
    for name, expected in {"UNCLASSIFIED1": [1, 1, 0, 0], "UNCLASSIFIED2": [0, 1, 0, 0],
                           "NONSF": [0, 0, 0, 1], "NONHII": [1, 0, 1, 1]}.items():
        np.testing.assert_equal(np.isfinite(gas.view("SIGMA_SFR", name)), [expected])


def test_bpt_recovery_preserves_crossings_and_undefined_comparisons():
    # A boundary crossing, an undefined raw comparison, and a failed raw comparison.
    flux = (500., 150., 50., 75., 50., 50.)
    raw = {k: (np.full((1, 3), f), np.ones((1, 3))) for k, f in zip(BPT_LINES, flux, strict=True)}
    corrected = {k: (f.copy(), err.copy()) for k, (f, err) in raw.items()}
    corrected["NII6583"][0][0, 0] = 500 * 10**-0.5
    corrected["OIII5006"][0][0, 0] = 150 * 10**0.19
    corrected["OIII5006"][1][0, 0] = 20.
    raw["OIII5006"][0][0, 1:] = [np.nan, 1.]
    reg = select_regions(raw, corrected)
    masks = {"HII": reg.masks["HII"], "HII+COMP": reg.masks["SF"], "BALMER": reg.masks["BALMER"]}
    images = reg.classes.copy()
    for line, qc in reg.quality.items():
        masks[line + "_GOOD"], masks[line + "_BAD"] = qc.good, qc.bad
        images[line + "_FLUX_CORR"], images[line + "_FLUX_ERR_CORR"] = corrected[line]
    diag = reconstruct_bpt_diagnostics(images, masks, version="0.21")
    assert set(diag) == {*BPT_CODES, *BPT_MASKS}
    for key, value in reg.diagnostics.items():
        np.testing.assert_equal(diag[key], value)
        assert not diag[key].flags.writeable
    np.testing.assert_equal(images["NII_BPT"], [[0, -1, -1]])
    np.testing.assert_equal(diag["NII_BPT_PAIR"], [[1, 1, 1]])
    np.testing.assert_equal(diag["BPT_CASES"], [[1, 0, 1]])
    np.testing.assert_equal(masks["HII"], [[1, 0, 1]])
    with pytest.raises(ValueError, match="BPT class NII_BPT"):
        reconstruct_bpt_diagnostics(dict(images, NII_BPT=diag["NII_BPT_CENTRE"]), masks, version="0.21")
    with pytest.raises(ValueError, match="BPT selection HII"):
        reconstruct_bpt_diagnostics(images, dict(masks, HII=~masks["HII"]), version="0.21")
    del masks["OIII5006_BAD"]
    with pytest.raises(ValueError, match="Missing BPT input OIII5006_BAD"):
        reconstruct_bpt_diagnostics(images, masks, version="0.21")


def test_line_flag_view_from_earlier_masks():
    masks = {"HA6562_DETECTED": np.array([[True, False, False]]),
             "HA6562_UNUSABLE": np.array([[False, False, True]])}
    gas = FreshProduct(masks, masks, fits.Header(), {}, {}, schema="0.7")
    np.testing.assert_equal(gas.view("ha6562_flag"), [[1., 0., np.nan]])
    assert "HA6562_FLAG" not in gas.images
    with pytest.raises(KeyError):
        gas.view("OII7318_FLAG")


def test_combined_c20_recovery_checks_the_stored_maps_and_all_inputs():
    methods = ("O3N2", "O3S2", "RS32", "R3", "N2", "S2")
    images = {f"O_H_{m}_C20{s}": np.full((1, 3), np.nan) for m in methods for s in ("", "_ERR")}
    images.update(O_H_O3N2_C20=np.array([[8., 8., 8.]]), O_H_O3N2_C20_ERR=np.array([[.5, .5, 0.]]),
                  O_H_N2_C20=np.array([[9., 9., np.nan]]), O_H_N2_C20_ERR=np.array([[.5, np.nan, .5]]),
                  O_H_COMBINED_C20=np.array([[8.5, 8., np.nan]]),
                  O_H_COMBINED_C20_ERR=np.array([[np.sqrt(.375), .5, np.nan]]),
                  COMBINED_C20_SCATTER=np.array([[.5, 0., np.nan]]),
                  COMBINED_C20_NMETHOD=np.array([[2, 1, 0]], np.int16))
    recovered = reconstruct_combined_c20(images)
    assert len(recovered) == 9 and all(not v.flags.writeable for v in recovered.values())
    np.testing.assert_equal(recovered["COMBINED_C20_METHOD"], [[0, 0, -1]])
    np.testing.assert_equal(recovered["O_H_COMBINED_C20_VALID"], [[True, True, False]])
    np.testing.assert_equal(recovered["C20_O3N2_WEIGHT"], [[.5, 1., 0.]])
    np.testing.assert_allclose(recovered["COMBINED_C20_IVAR_ERR"], [[1/np.sqrt(8), .5, np.nan]])
    for key in ("O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "COMBINED_C20_SCATTER", "COMBINED_C20_NMETHOD"):
        with pytest.raises(ValueError, match=key):
            reconstruct_combined_c20({**images, key: images[key] + 1})
    with pytest.raises(ValueError, match="O_H_N2_C20_ERR"):
        reconstruct_combined_c20(dict(images, O_H_N2_C20_ERR=images["O_H_N2_C20_ERR"].astype("f4")))
    del images["O_H_S2_C20"]
    with pytest.raises(ValueError, match="O_H_S2_C20"):
        reconstruct_combined_c20(images)


def test_individual_c20_recovery_preserves_v1_masks_and_checks_inputs():
    images = {key + suffix: np.full((1, 3), v, float)
              for key, value in zip(BPT_LINES, (500., 150., 100., 75., 50., 50.), strict=True)
              for suffix, v in (("_FLUX_CORR", value), ("_FLUX_ERR_CORR", 1.))}
    images["O_H_D16"] = np.array([[8.1, 8.8, np.nan]])
    images["NII6583_FLUX_ERR_CORR"][0, 1] = 0.
    images["NII6583_FLUX_CORR"][0, 2] = np.nan
    recovered = reconstruct_individual_c20(images)
    assert len(recovered) == 17
    np.testing.assert_equal(recovered["C20_N2_INPUT_OK"], [[True, False, False]])
    np.testing.assert_equal(recovered["O_H_N2_C20_VALID"], [[True, False, False]])
    roots = recovered["C20_N2_NROOT"]
    assert roots.dtype == np.int16 and roots[0, 0] == roots[0, 1] > 0 and roots[0, 2] == -1
    assert not any(a.flags.writeable for a in recovered.values())
    with pytest.raises(ValueError, match="O_H_D16"):
        reconstruct_individual_c20(dict(images, O_H_D16=images["O_H_D16"].astype("f4")))
    del images["SII6716_FLUX_ERR_CORR"]
    with pytest.raises(ValueError, match="SII6716_FLUX_ERR_CORR"):
        reconstruct_individual_c20(images)


@pytest.mark.parametrize("nii,accepted_before", [(.23, False), (2.864, True)])
def test_strong_line_intervals_and_original_c20_prior(native, nii, accepted_before):
    # Second bin D16 is about 7.71 or 9.235, on opposite sides of the changed cuts.
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    changed["NII6583_FLUX"].data[0, 1] = nii
    changed.writeto(path, overwrite=True)
    manifest = build_run(native, "trial", ["gas"])
    gas = read_fresh(manifest, "gas")
    corrected = {k: (gas.images[k + "_FLUX_CORR"], gas.images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    full, checks = strong_lines.abundances(corrected)
    original = full["O_H_D16"][0, 1]
    low, high = (9.23, 9.24) if accepted_before else (7.63, 7.76)
    assert low < original < high
    assert not checks["O_H_D16_VALID"][0, 1]
    assert np.isnan(gas.images["O_H_D16"][0, 1])
    _, previous = strong_lines.abundances(corrected, apply_final_cut=False)
    old_images = dict(gas.images)
    for key, z in full.items():
        old_images[key] = np.where(previous[key + "_VALID"], z, np.nan)
    old_flags = reconstruct_strong_lines(old_images, version="0.16")
    assert bool(old_flags["O_H_D16_VALID"][0, 1]) == accepted_before
    with pytest.raises(ValueError, match="Unmasked rejected"):
        reconstruct_strong_lines(old_images)
    n06 = full["O_H_N2S2_N06"][0, 1]
    assert checks["N2S2_N06_INPUT_OK"][0, 1]
    assert np.isnan(gas.view("O_H_N2S2_N06")[0, 1])
    if nii == .23:
        assert 7.05 < n06 < 7.63 and old_images["O_H_N2S2_N06"][0, 1] == n06
    else:
        assert n06 > 9.25 and np.isnan(gas.view("O_H_N2S2_N06")[0, 1])
        prior = dict(gas.images, O_H_N2S2_N06=full["O_H_N2S2_N06"])
        assert reconstruct_strong_lines(prior, version="0.13")["O_H_N2S2_N06_VALID"][0, 1]
        with pytest.raises(ValueError, match="Unmasked rejected.*O_H_N2S2_N06"):
            reconstruct_strong_lines(prior)
    np.testing.assert_equal(strong_lines.unmasked_d16({k: v[0] for k, v in corrected.items()}),
                            full["O_H_D16"])
    assert len(full) == 7 and len(checks) == 19
    assert checks.keys() == strong_lines.QUALITY_KEYS
    for key, values in full.items():
        expected = np.where(checks[key + "_VALID"], values, np.nan)
        np.testing.assert_equal(gas.images[key], expected)
        np.testing.assert_equal(gas.view(key, legacy=False), expected)
    for key, values in checks.items():
        np.testing.assert_equal(gas.images[key], values)
        assert not gas.images[key].flags.writeable
        assert (key in gas.masks) == (values.dtype == bool)
    for key, values in curti20.calculate_v1(corrected, full["O_H_D16"]).items():
        np.testing.assert_equal(gas.images[key], values)
    replay = original_recipe(gas)
    for key, values in curti20.calculate_v1(corrected, full["O_H_D16"], o3s2_balmer="HB4861").items():
        np.testing.assert_equal(replay.images[key], values)
    if not accepted_before:
        # An erroneous replay using the masked D16 map would switch S2 roots.
        wrong = curti20.calculate_v1(corrected, gas.images["O_H_D16"], o3s2_balmer="HB4861")
        assert replay.images["O_H_S2_C20"][0, 1] < 8.5 < wrong["O_H_S2_C20"][0, 1]
    # The old D16 comparison must also reproduce the PG16 selection of 0.11 and 0.12.
    pg = full["O_H_PG16_SCAL"]
    old_pg = np.where((pg >= 7.63) & (pg <= 9.23), pg, np.nan)
    if not accepted_before:
        assert 7.12 < pg[0, 1] < 7.63 and np.isnan(old_pg[0, 1])
        assert old_images["O_H_PG16_SCAL"][0, 1] == pg[0, 1]
        assert np.isnan(gas.view("O_H_PG16_SCAL")[0, 1])
        with pytest.raises(ValueError, match="Unmasked rejected.*O_H_PG16_SCAL"):
            reconstruct_strong_lines(old_images, version="0.12")
    uncut = dict(gas.images, O_H_D16=full["O_H_D16"], O_H_PG16_SCAL=old_pg,
                 O_H_N2S2_N06=full["O_H_N2S2_N06"])
    allowed, rejected = ("0.12", "0.11") if accepted_before else ("0.11", "0.12")
    assert reconstruct_strong_lines(uncut, version=allowed)["O_H_D16_VALID"][0, 1]
    with pytest.raises(ValueError, match="Unmasked rejected.*O_H_D16"):
        reconstruct_strong_lines(uncut, version=rejected)
    with pytest.raises(ValueError, match="NII6583_FLUX_CORR"):
        reconstruct_strong_lines(dict(gas.images, NII6583_FLUX_CORR=corrected["NII6583"][0].astype("f4")))


def test_resolved_n06_retains_finite_solution_without_ha(native):
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    changed["HA6562_FLUX"].data[0, 1] = np.nan
    changed.writeto(path, overwrite=True)
    gas = read_fresh(build_run(native, "trial", ["gas"]), "gas")
    assert np.isnan(gas.images["HA6562_FLUX_CORR"][0, 1])
    assert gas.masks["N2S2_N06_INPUT_OK"][0, 1] and gas.masks["O_H_N2S2_N06_VALID"][0, 1]
    # The undetected Balmer pair leaves NII = 1 and SII = 0.5 + 0.5.
    assert gas.images["NII6583_FLUX_CORR"][0, 1] == 1.
    assert gas.view("O_H_N2S2_N06")[0, 1] == pytest.approx(8.965571489158263, abs=1.e-13)
    assert np.isnan(gas.view("O_H_N2_M13")[0, 1])
    with pytest.raises(ValueError, match="Unmasked rejected.*O_H_N2S2_N06"):
        reconstruct_strong_lines(gas.images, version="0.13")


def test_resolved_m13_masks_exact_endpoints_and_reconstructs_both_versions(native):
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    n = 10.**-1.6
    for k, v in dict(HA6562=1., HB4861=1., NII6583=n, OIII5006=n * 10.**1.7).items():
        changed[k + "_FLUX"].data[0, 1] = v
    changed.writeto(path, overwrite=True)
    gas = read_fresh(build_run(native, "trial", ["gas"]), "gas")
    previous = dict(gas.images)
    for method, z in (("N2_M13", 8.743 - .462 * 1.6), ("O3N2_M13", 8.533 - .214 * 1.7)):
        key = "O_H_" + method
        assert np.isnan(gas.view(key, legacy=False)[0, 1])
        previous[key] = gas.images[key].copy()
        previous[key][0, 1] = z
    old = reconstruct_strong_lines(previous, version="0.14")
    for method in ("N2_M13", "O3N2_M13"):
        for name in (method + "_IN_RANGE", method + "_INPUT_OK", "O_H_" + method + "_VALID"):
            assert old[name][0, 1] and not gas.masks[name][0, 1]
    with pytest.raises(ValueError, match="Unmasked rejected.*M13"):
        reconstruct_strong_lines(previous)


def test_resolved_pp04_separates_final_n2_cut_from_o3n2_extrapolation(native):
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    for k, v in dict(HA6562=1., HB4861=1., NII6583=10.**-2.4, OIII5006=10.**-3.6).items():
        changed[k + "_FLUX"].data[0, 1] = v
    changed.writeto(path, overwrite=True)
    gas = read_fresh(build_run(native, "trial", ["gas"]), "gas")
    assert np.isnan(gas.view("O_H_N2_PP04")[0, 1])
    assert np.isnan(gas.view("O_H_O3N2_PP04", legacy=False)[0, 1])
    for index, accepted in (("N2", True), ("O3N2", False)):
        for key in (index + "_PP04_IN_RANGE", index + "_PP04_INPUT_OK"):
            assert bool(gas.masks[key][0, 1]) == accepted
        assert not gas.masks[f"O_H_{index}_PP04_VALID"][0, 1]
    before = dict(gas.images)
    before["O_H_N2_PP04"] = before["O_H_N2_PP04"].copy()
    before["O_H_N2_PP04"][0, 1] = 7.33192
    assert reconstruct_strong_lines(before, version="0.16")["O_H_N2_PP04_VALID"][0, 1]
    with pytest.raises(ValueError, match="Unmasked rejected.*N2_PP04"):
        reconstruct_strong_lines(before)
    prior = dict(gas.images)
    for key, value in (("O_H_N2_PP04", np.nan), ("O_H_O3N2_PP04", 8.73 + .32 * 1.2)):
        prior[key] = gas.images[key].copy()
        prior[key][0, 1] = value
    old = reconstruct_strong_lines(prior, version="0.15")
    assert old["N2_PP04_INPUT_OK"][0, 1] and not old["O_H_N2_PP04_VALID"][0, 1]
    assert old["O_H_O3N2_PP04_VALID"][0, 1]
    with pytest.raises(ValueError, match="Unmasked rejected.*O3N2_PP04"):
        reconstruct_strong_lines(prior)
    with pytest.raises(ValueError, match="Unmasked rejected.*N2_PP04"):
        reconstruct_strong_lines(before, version="0.15")


def test_bpt_shared_reddening_changes_stability_and_reopens(native):
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    changed["NII6583_FLUX"].data[0, 0] = 231.
    changed.writeto(path, overwrite=True)
    gas = read_fresh(build_run(native, "trial", ["gas"]), "gas")
    assert gas.images["NII_BPT"][0, 0] == 1
    assert gas.images["NII_BPT_CENTRE"][0, 0] == 1
    assert gas.masks["HII"][0, 0]
    with pytest.raises(ValueError, match="BPT class NII_BPT"):
        reconstruct_bpt_diagnostics(gas.images, gas.masks, version="0.21")
    with pytest.raises(ValueError, match="GAS_E_BV_ERR"):
        reconstruct_bpt_diagnostics(dict(gas.images, GAS_E_BV_ERR=gas.images["GAS_E_BV_ERR"].astype("f4")),
                                    gas.masks)


def test_detected_balmer_floor_in_fits(native, monkeypatch):
    path = native.ngist / "IC3392" / "IC3392_gas_BIN_maps.fits.gz"
    with fits.open(path, memmap=False) as data:
        changed = fits.HDUList([hdu.copy() for hdu in data])
    changed["HA6562_FLUX"].data[0, 0] = 429.
    changed["NII6583_FLUX"].data[0, 0] = 197.
    raw = {j: tuple(changed[j+suffix].data[:, :1].copy() for suffix in ("_FLUX", "_FLUX_ERR"))
           for j in BPT_LINES}
    expected = floor_errors(raw, np.zeros((1, 1)))
    changed.writeto(path, overwrite=True)
    manifest = build_run(native, "trial", ["gas"])
    gas = read_fresh(manifest, "gas")
    assert gas.masks["BALMER"][0, 0] and gas.images["GAS_E_BV"][0, 0] == 0.
    assert gas.images["GAS_E_BV_ERR"][0, 0] > 0.
    za, zb = np.random.default_rng(741).standard_normal((2, 32768))
    ratio = np.maximum((429. + za) / (150. + zb) / 2.86, 1.)
    for key, f, z, q in (("HA6562", 429., za, 2.615855520977032), ("HB4861", 150., zb, 3.615855520977032)):
        assert gas.images[key + "_FLUX_CORR"][0, 0] == f
        lo, hi = np.percentile((f + z) * ratio**q, (16, 84))
        assert gas.images[key + "_FLUX_ERR_CORR"][0, 0] == pytest.approx(max(f - lo, hi - f))
        assert gas.images[key + "_FLUX_ERR_CORR"][0, 1] == 1.
    info = json.loads(manifest.read_text())
    product = info["products"]["gas"]
    saved = product["metadata"]["bpt_floor_errors_dex"]
    assert saved == {name: getattr(expected, name).tolist() for name in ("nii", "sii", "oiii")}
    assert {k for k in product["order"] if "BPT" in k} == {"NII_BPT", "SII_BPT"}
    assert gas.images["NII_BPT"][0, 0] == 1
    # This point was unstable when both corrected errors entered separately.
    with pytest.raises(ValueError, match="BPT class NII_BPT"):
        reconstruct_bpt_diagnostics(gas.images, gas.masks, version="0.22")
    with monkeypatch.context() as patch:
        patch.setattr(np.random, "default_rng", lambda *a, **kw: pytest.fail("Unexpected new draws"))
        axes = read_fresh(manifest, "gas").bpt_ratios()
    for name, (value, width) in axes.items():
        assert width[0, 0] == saved[name][0]
        assert np.isnan(value[0, 1:]).all() and np.isnan(width[0, 1:]).all()
    # The gas metadata hash binds the list values to this particular product.
    saved["nii"][0] += .001
    manifest.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="identity, provenance"):
        read_fresh(manifest, "gas")
    saved["nii"][0] = expected.nii[0].item()
    path = manifest.parent / product["path"]
    with fits.open(path, mode="update", memmap=False) as hdus:
        hdus[0].header["BDSEED"] += 1
        hdus[0].add_checksum()
    product["sha256"] = digest(path)
    manifest.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="Balmer floor sampling"):
        read_fresh(manifest, "gas")


def test_independent_gas_and_checksums(native, capsys):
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
    internal = {"KEEP", "VALID_BIN", "NONHII", "NONSF", "UNCLASSIFIED1", "UNCLASSIFIED2",
                "UPPER", "SUBSTITUTED", "HA_SFR_INPUT", "MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK",
                "NII_HA_BPT", "SII_HA_BPT", *BPT_CODES, *BPT_MASKS, *line_flags.MASKS}
    c20_internal = {"COMBINED_C20_METHOD", "O_H_COMBINED_C20_VALID", "COMBINED_C20_IVAR_ERR",
                    *(f"C20_{m}_WEIGHT" for m in gas.metadata["c20"]["methods"])}
    internal.update(c20_internal, {"COMBINED_C20_FORMAL_ERR"})
    methods = gas.metadata["c20"]["methods"]
    individual = {*(f"C20_{m}_NROOT" for m in methods),
                  *(f"O_H_{m}_C20_VALID" for m in methods),
                  *(f"C20_{m}_INPUT_OK" for m in ("O3N2", "O3S2_RS32", "R3", "N2", "S2"))}
    assert len(individual) == 17
    internal.update(individual)
    internal.update(strong_lines.QUALITY_KEYS)
    product = info["products"]["gas"]
    assert product["schema"] == gas.schema == "0.23"
    assert gas.metadata["bpt_floor_errors_dex"] == {"nii": [], "sii": [], "oiii": []}
    start = len(product["quality"])
    assert product["order"][start:start + 2] == ["GAS_E_BV", "GAS_E_BV_ERR"]
    lines = product["metadata"]["coverage"]["lines"]
    pairs = [k + s for k in lines for s in ("_FLUX_CORR", "_FLUX_ERR_CORR")]
    block = slice(start + 2, start + 2 + len(pairs))
    assert product["order"][block] == pairs
    assert product["order"].count("O_H_PG16_SCAL") == 1
    assert "O_H_PG16_SCAL_VALID" not in product["order"]
    np.testing.assert_equal(gas.masks["O_H_PG16_SCAL_VALID"], np.isfinite(gas.view("O_H_PG16_SCAL")))
    for retired in ("O_H_PG16", "O_H_PG16_VALID", "GAS_E_BV_BD", "GAS_E_BV_BD_ERR"):
        assert retired not in product["order"] and retired not in gas.aliases
        assert retired not in gas.images and retired not in gas.masks
        with pytest.raises(KeyError):
            gas.view(retired)
    assert line_flags.EXCEPTIONS not in gas.metadata
    expected = {k + "_FLAG" for k in BPT_LINES}
    assert expected == set(product["quality"]) & line_flags.FLAGS
    assert line_flags.FLAGS.isdisjoint(product["masks"])
    for line in BPT_LINES:
        name = line + "_FLAG"
        np.testing.assert_equal(gas.view(name), [[1., 0., np.nan]])
        np.testing.assert_equal(gas.view(name, "HII"), [[1., np.nan, np.nan]])
        for suffix, row in {"GOOD": [1, 0, 0], "BAD": [0, 1, 0], "DETECTED": [1, 0, 0],
                            "FAILED": [0, 1, 0], "UNUSABLE": [0, 0, 1]}.items():
            key = line + "_" + suffix
            assert gas.masks[key] is gas.images[key] and not gas.masks[key].flags.writeable
            np.testing.assert_equal(gas.view(key), [row])
    assert {k for k in gas.images if "BPT" in k} == {"NII_BPT", "SII_BPT"}
    for key in (*BPT_CODES, *BPT_MASKS):
        assert key in gas.images and not gas.images[key].flags.writeable
        assert (key in gas.masks) == (key in BPT_MASKS)
        np.testing.assert_equal(gas.view(key), gas.images[key])
    for key in ("NII_HA_BPT", "SII_HA_BPT"):
        assert key not in gas.images
    for names in (product["order"], product["quality"], product["masks"], gas.images, gas.masks):
        assert internal.isdisjoint(names)
        assert "SF" not in set(names) and "HII+COMP" in set(names)
    for images in (gas.images, gas.masks):
        assert "SF" in images and images.get("SF") is images["SF"] is images["HII+COMP"]
    assert gas.image_name("sf") == "HII+COMP"
    np.testing.assert_equal(gas.view("SF"), gas.masks["HII+COMP"])
    np.testing.assert_equal(gas.view("O_H_D16", "sf"), gas.view("O_H_D16", "hii+comp"))
    for name in ("NONSF", "NONHII"):
        assert name not in gas.masks
        np.testing.assert_equal(gas.view("HII+COMP" if name == "NONSF" else "HII", name), False)
    assert "SF" in gas.metadata["integrated"]
    assert main(["validate", str(manifest), "--module", "gas"]) == 0
    assert json.loads(capsys.readouterr().out)["schema"] == "0.23"
    np.testing.assert_equal(gas.masks["BALMER"], [[True, False, False]])
    assert set(gas.masks) >= {"HII+COMP", "HII"}
    np.testing.assert_equal(gas.masks["O_H_D16_VALID"], np.isfinite(gas.images["O_H_D16"]))
    assert gas.masks["HII"].dtype == bool
    models = gas.metadata["model_inputs"]
    assert models["lines"] == ["HB4861", "OIII5006", "HA6562", "NII6583", "SII6716", "SII6730"]
    assert models["bin_source"] == "spatial_binning.BINID"
    for method, key in (("corrected", "MODEL_CORR_INPUT_OK"), ("raw", "MODEL_RAW_INPUT_OK")):
        assert models[method]["pixels"] == models[method]["bins"] == 2
        assert models[method]["legacy_bins"] == 1
        assert models[method]["new_bins"] == 1
        assert gas.masks.get(key) is gas.images[key] is gas.masks[key]
        assert gas.masks[key].dtype == bool and not gas.masks[key].flags.writeable
        np.testing.assert_equal(gas.masks[key], [[True, True, False]])
        np.testing.assert_equal(gas.view(key), gas.masks[key])
        np.testing.assert_equal(gas.view("SFR_HA", key), np.where(gas.masks[key], gas.images["SFR_HA"], np.nan))
    for status in ("NB_VALID", "PYQZ_VALID", "JY22_VALID"):
        key = "MODEL_RAW_INPUT_OK" if status == "JY22_VALID" else "MODEL_CORR_INPUT_OK"
        np.testing.assert_equal(gas.masks[key], gas.images[status] != -99)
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
    assert "sqrt(1/sum(weights))" in gas.metadata["c20"]["combination"]
    corrected = {k: (gas.images[k + "_FLUX_CORR"], gas.images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    reference = curti20.calculate_v1(corrected, gas.images["O_H_D16"])
    for key in individual:
        assert key in gas.images and not gas.images[key].flags.writeable
        assert (key in gas.masks) == (reference[key].dtype == bool)
        np.testing.assert_equal(gas.images[key], reference[key])
        np.testing.assert_equal(gas.view(key), reference[key])
    valid = gas.masks["O_H_COMBINED_C20_VALID"]
    assert valid[0, 1] and not valid[0, 2]
    assert {"O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "COMBINED_C20_SCATTER",
            "COMBINED_C20_NMETHOD"} <= set(gas.images)
    for key in c20_internal:
        assert key in gas.images and not gas.images[key].flags.writeable
        np.testing.assert_equal(gas.view(key), gas.images[key])
    ivar = gas.images["COMBINED_C20_IVAR_ERR"]
    assert gas.images.get("COMBINED_C20_FORMAL_ERR") is ivar
    np.testing.assert_equal(gas.view("COMBINED_C20_FORMAL_ERR"), ivar)
    np.testing.assert_equal(gas.view("O_H_COMBINED_C20", "O_H_COMBINED_C20_VALID"), gas.images["O_H_COMBINED_C20"])
    np.testing.assert_allclose(gas.images["O_H_COMBINED_C20_ERR"], np.hypot(ivar, gas.images["COMBINED_C20_SCATTER"]))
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
    assert gas.view("HA_SFR_INPUT")[0, 1] == 20.
    np.testing.assert_equal(gas.masks["SFR_UPPER"], [[False, True, False]])
    np.testing.assert_equal(gas.view("SFR_HA", "SFR_UPPER"), [[np.nan, gas.images["SFR_HA"][0, 1], np.nan]])
    assert gas.images["HA6562_FLUX_CORR"][0, 1] == 5.
    assert gas.images["HA6562_FLUX_ERR_CORR"][0, 1] == 1.
    np.testing.assert_equal(gas.images["GAS_E_BV"][0, 1:], [0., np.nan])
    assert np.isnan(gas.images["GAS_E_BV_ERR"][0, 1:]).all()
    assert gas.images["GAS_E_BV"][0, 0] > 0 and gas.images["GAS_E_BV_ERR"][0, 0] > 0
    for key in ("HA6562", "HB4861"):
        relative = gas.images[key + "_FLUX_ERR_CORR"][0, 0] / gas.images[key + "_FLUX_CORR"][0, 0]
        np.testing.assert_allclose(relative, np.hypot(3.615855520977032 / 500., 2.615855520977032 / 150.))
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
        for code in ("NII_BPT", "SII_BPT"):
            assert "shared decrement" in str(hdus[code].header["COMMENT"])
        assert hdus[0].header["BDNMC"] == 32768 and hdus[0].header["BDSEED"] == 741
        for key in ("HA6562_FLUX_ERR_CORR", "HB4861_FLUX_ERR_CORR"):
            assert "share a fractional error" in str(hdus[key].header["COMMENT"])
            assert "max(F-P16,P84-F)" in str(hdus[key].header["COMMENT"])
        for name in (0, *strong_lines.ABUNDANCE_KEYS, *curti20.ABUNDANCE_KEYS, "O_H_COMBINED_C20"):
            header = hdus[name].header
            assert (header["SLZMIN"], header["SLZMAX"]) == (7.63, 9.23)
            assert "Inclusive" in header.comments["SLZMIN"]
        assert "SLZMIN" not in hdus["O_H_COMBINED_C20_ERR"].header
        assert "SLZMAX" not in hdus["NE_SII"].header
        assert hdus[0].header["SCHEMAV"] == product["schema"]
        assert internal.isdisjoint(h.name for h in hdus)
        for key in expected:
            hdu = hdus[key]
            assert hdu.header["BITPIX"] == -32 and hdu.header["SECTION"] == "quality"
            assert hdu.header["CUT_SN"] == 3 and hdu.header["NOISE"] == 20
            assert "MASKTRUE" not in hdu.header and "NaN" in str(hdu.header["COMMENT"])
            np.testing.assert_equal(hdu.data, [[1., 0., np.nan]])
        assert [h.name for h in hdus[1:6]] == ["BALMER", "NII_BPT", "SII_BPT", "HII", "HII+COMP"]
        assert hdus[6].name == "SFR_UPPER" and hdus[6].header["MASKTRUE"] == 1
        assert "upper limit" in str(hdus[6].header["COMMENT"])
        np.testing.assert_equal(hdus[6].data, [[0, 1, 0]])
        assert "SF" not in hdus
        assert hdus["HII+COMP"].header["MASKTRUE"] == 1
        assert "Scheme 1" in str(hdus["HII+COMP"].header["COMMENT"])
        np.testing.assert_equal(hdus["HII+COMP"].data, gas.masks["SF"])
        assert hdus["O_H_D16"].header["D16MIN"] == 7.76
        assert hdus["O_H_D16"].header["D16MAX"] == 9.24
        assert hdus["O_H_PG16_SCAL"].header["PG16MIN"] == 7.12
        assert hdus["O_H_PG16_SCAL"].header["PG16MAX"] == 8.72
        assert hdus["O_H_N2S2_N06"].header["N06MIN"] == 7.05
        assert hdus["O_H_N2S2_N06"].header["N06MAX"] == 9.25
        assert "Exclusive" in hdus["O_H_N2S2_N06"].header.comments["N06MIN"]
        for index, limits in (("N2", (-1.6, -.2)), ("O3N2", (-1.1, 1.7))):
            header = hdus[f"O_H_{index}_M13"].header
            assert (header["M13MIN"], header["M13MAX"]) == limits
            assert "Exclusive" in header.comments["M13MIN"] and index in header.comments["M13MAX"]
            assert "M13MIN" not in hdus[f"O_H_{index}_PP04"].header
        assert "sensitivity decreases near -0.4" in str(hdus["O_H_N2_M13"].header["COMMENT"])
        for index, limits in (("N2", (-2.5, -.3)), ("O3N2", (-1., 1.9))):
            header = hdus[f"O_H_{index}_PP04"].header
            assert (header["PP04MIN"], header["PP04MAX"]) == limits
            assert "Exclusive" in header.comments["PP04MIN"] and index in header.comments["PP04MAX"]
            assert "PP04MIN" not in hdus[f"O_H_{index}_M13"].header
        assert "cubic N2" in str(hdus["O_H_N2_PP04"].header["COMMENT"])
        assert "O_H_PG16" not in hdus
        for name in strong_lines.ABUNDANCE_KEYS:
            assert "NaN for missing or rejected" in str(hdus[name].header["COMMENT"])
            np.testing.assert_equal(np.isfinite(hdus[name].data), gas.masks[name + "_VALID"])
        assert hdus["NII_BPT"].data.dtype.name == "int16"
        for name in ("NII_BPT_CENTRE", "SII_BPT_DOWN"):
            assert name not in hdus and gas.view(name, "HII")[0, 1] == -99
        for name in ("NE_SII_SOLVER_FLAG", "PG16_LOG_INF"):
            assert gas.view(name, "HII")[0, 1] == -99
        assert hdus["NE_SII_SOLVER_FLAG"].header["SECTION"] == "quality"
        assert hdus["NE_SII_SOLVER_FLAG"].header["BITPIX"] == 16
        assert hdus["NE_SII_SOLVER_FLAG"].header["MISSCODE"] == -99
        assert gas.images["PG16_LOG_INF"].dtype == np.int16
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
        assert hdus.index_of("COMBINED_C20_NMETHOD") < hdus.index_of("GAS_E_BV")
        assert hdus.index_of("GAS_E_BV_ERR") < hdus.index_of("HB4861_FLUX_CORR") < hdus.index_of("O_H_D16")
        for line in lines:
            assert hdus.index_of(line + "_FLUX_ERR_CORR") == hdus.index_of(line + "_FLUX_CORR") + 1
        assert "GAS_E_BV_BD" not in hdus and "GAS_E_BV_BD_ERR" not in hdus
        for key in ("GAS_E_BV", "GAS_E_BV_ERR"):
            assert hdus[key].header["BUNIT"] == "mag" and hdus[key].header["BITPIX"] == -64
            np.testing.assert_equal(hdus[key].data, gas.view(key))
        assert "2.86" in str(hdus["GAS_E_BV"].header["COMMENT"])
        assert hdus["COMBINED_C20_NMETHOD"].header["SECTION"] == "quality"
        for m in methods:
            for suffix in ("", "_ERR"):
                key = f"O_H_{m}_C20{suffix}"
                np.testing.assert_equal(hdus[key].data, reference[key])
        assert hdus["O_H_O3S2_C20"].header["SCALE"] == "12+log10"
        assert hdus["O_H_COMBINED_C20_ERR"].header["PHYSUNIT"] == "dex"
        assert "1/sum(w)" in str(hdus["O_H_COMBINED_C20_ERR"].header["COMMENT"])
        assert hdus["COMBINED_C20_SCATTER"].header["BUNIT"] == "dex"
        assert "Weighted RMS" in str(hdus["COMBINED_C20_SCATTER"].header["COMMENT"])
    # A one-model comparison has no status for the other selection.
    partial = {k: gas.images[k] for k in ("HII", "SF", "SFR_HA", "MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK",
                                         "NII_BPT", "SII_BPT", "BALMER", "GAS_E_BV", "GAS_E_BV_ERR")}
    partial.update({k: gas.images[k] for k in gas.images if k.startswith(BPT_LINES) and k not in line_flags.FLAGS})
    partial.update({k: gas.masks[k] for k in line_flags.MASKS if k in gas.masks})
    layout = _gas_layout(development_layout(load_schema(), "7000", "gas"))
    assert internal.isdisjoint(layout.order) and internal.isdisjoint(layout.masks)
    metadata = {k: v for k, v in gas.metadata.items() if k != "models"}
    for status, kept in (("PYQZ_VALID", "MODEL_RAW_INPUT_OK"), ("JY22_VALID", "MODEL_CORR_INPUT_OK")):
        filename = path.with_name(status + ".fits")
        subset = {**partial, status: gas.images[status]}
        with pytest.raises(ValueError, match="Missing model status"):
            write_product(filename, "gas", subset, gas.metadata, gas.grid, layout, gas.provenance)
        detail = write_product(filename, "gas", subset, metadata, gas.grid, layout, gas.provenance)
        assert set(detail["masks"]) & {"MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK"} == {kept}
    # Preserve raw cuts in both exceptional cases, with only NaNs in the flag.
    unusual = dict(partial, OIII5006_UNUSABLE=np.ones((1, 3), bool),
                   OIII5006_DETECTED=np.zeros((1, 3), bool), OIII5006_FAILED=np.zeros((1, 3), bool),
                   NII_BPT=np.full((1, 3), -1, np.int16), SII_BPT=np.full((1, 3), -1, np.int16))
    target = path.with_name("exceptional.fits")
    detail = write_product(target, "gas", unusual, metadata, gas.grid, layout, gas.provenance)
    assert detail["metadata"][line_flags.EXCEPTIONS] == {"OIII5006_GOOD": [0], "OIII5006_BAD": [1]}
    assert np.isnan(fits.getdata(target, "OIII5006_FLAG")).all()
    assert line_flags.EXCEPTIONS not in metadata
    for wrong in (["GAS_E_BV_BD", "GAS_E_BV_BD_ERR"], ["GAS_E_BV_ERR", "GAS_E_BV"]):
        product["order"][start:start + 2] = wrong
        manifest.write_text(json.dumps(info))
        with pytest.raises(ValueError, match="first gas measurements"):
            read_fresh(manifest, "gas")
    product["order"][start:start + 2] = ["GAS_E_BV", "GAS_E_BV_ERR"]
    # Schema 0.18 stored the same fields in two separate blocks.
    product["order"][block] = pairs[::2] + pairs[1::2]
    _gas_aliases(dict(product, schema="0.18"))
    manifest.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="adjacent corrected flux"):
        read_fresh(manifest, "gas")
    product["order"][block] = pairs
    for field, invalid in (("order", "SF"), ("masks", "NONHII"), ("quality", "NONSF"),
                           ("order", "PG16_LOG_INF"), ("quality", "O_H_D16_VALID"),
                           ("order", "O_H_PG16"), ("masks", "O_H_PG16_VALID"),
                           ("quality", "O_H_PG16_SCAL_VALID"),
                           ("masks", "N2_PP04_IN_RANGE"), ("order", "N2S2_N06_INPUT_OK"),
                           ("order", "C20_N2_NROOT"), ("masks", "C20_O3S2_RS32_INPUT_OK"),
                           ("quality", "O_H_R3_C20_VALID"),
                           ("quality", "COMBINED_C20_METHOD"), ("masks", "O_H_COMBINED_C20_VALID"),
                           ("order", "C20_N2_WEIGHT"), ("order", "COMBINED_C20_FORMAL_ERR"),
                           ("order", "COMBINED_C20_IVAR_ERR"),
                           ("order", "HA6562_GOOD"), ("masks", "HB4861_BAD"), ("quality", "SII6716_DETECTED"),
                           ("order", "NII_HA_BPT"), ("quality", "SII_BPT_STABLE"), ("masks", "BPT_CASES"),
                           ("masks", "MODEL_CORR_INPUT_OK"), ("order", "MODEL_RAW_INPUT_OK"),
                           ("masks", "UNCLASSIFIED1"), ("order", "UNCLASSIFIED2"),
                           ("quality", "UPPER"), ("masks", "SUBSTITUTED"), ("order", "HA_SFR_INPUT")):
        product[field].append(invalid)
        manifest.write_text(json.dumps(info))
        with pytest.raises(ValueError, match="gas mask inventory"):
            read_fresh(manifest, "gas")
        product[field].pop()
    product["quality"].remove("HA6562_FLAG")
    manifest.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="line flag inventory"):
        read_fresh(manifest, "gas")
    product["quality"].insert(product["order"].index("HA6562_FLAG"), "HA6562_FLAG")
    manifest.write_text(json.dumps(info))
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
