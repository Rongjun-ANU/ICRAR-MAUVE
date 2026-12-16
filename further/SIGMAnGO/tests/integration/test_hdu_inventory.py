"""HDU inventory checks on generated pixels, independent of the private reference."""

import hashlib

import numpy as np
import pytest
from astropy.io import fits

from scripts.hdu_inventory import scan_file


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.mark.parametrize("suffix", [".fits", ".fits.gz"])
def test_scan_storage_and_pixels(tmp_path, suffix):
    path = tmp_path / ("sample" + suffix)
    first = fits.PrimaryHDU(np.array([[1., np.nan, np.inf], [-np.inf, 0., 2.]], dtype="f4"))
    first.header.update(EXTNAME="HAlpha", CTYPE1="RA---TAN", BUNIT="Jy", CUSTOM="driver")
    scaled = fits.ImageHDU(np.array([[0, 1, -77]], dtype=np.int16))
    scaled.header.update(EXTNAME="Flag", BSCALE=2., BZERO=-1., BLANK=-77)
    flags = fits.ImageHDU(np.array([[-99, 91234, 91234]], dtype=np.int32))
    flags.header.update(EXTNAME="FLAG", EXTVER=2)
    repeat = fits.ImageHDU(flags.data.copy())
    repeat.header.update(EXTNAME="FLAG", EXTVER=2)
    table = fits.BinTableHDU.from_columns([
        fits.Column(name="MASK", format="I", array=[0, 1]),
        fits.Column(name="V", format="2D", unit="km/s", array=[[1., np.nan], [3., 4.]]),
    ])
    fits.HDUList([first, scaled, flags, repeat, table]).writeto(path)
    report = scan_file(path, "sample", checksum(path))
    rows = report["hdus"]
    assert [r["index"] for r in rows] == list(range(5))
    assert [r["extname"] for r in rows] == ["HAlpha", "Flag", "FLAG", "FLAG", None]
    assert [r["extver"] for r in rows] == [None, None, 2, 2, None]
    assert [r["occurrence"] for r in rows] == [1, 1, 1, 2, 1]
    assert rows[0]["shape"] == "2x3" and rows[0]["bitpix"] == -32
    assert [rows[0][k] for k in ("finite", "nan", "posinf", "neginf", "blanks")] == [3, 1, 1, 1, 0]
    assert rows[0]["bunit"] == "Jy" and rows[0]["wcs_sha256"] and not rows[1]["wcs_sha256"]
    assert fits.Header.fromstring(report["headers"][0])["CUSTOM"] == "driver"
    assert rows[1]["finite"] == 2 and rows[1]["blanks"] == 1
    assert (rows[1]["bscale"], rows[1]["bzero"], rows[1]["blank"]) == (2, -1, -77)
    assert rows[2]["data_sha256"] == rows[3]["data_sha256"]
    assert rows[4]["finite"] is None
    assert [(c["column"], c["tform"], c["tunit"], c["finite"]) for c in report["columns"]] == [
        ("MASK", "I", None, 2), ("V", "2D", "km/s", 3)]
    hist = {(c["index"], c["column"], c["value"]): c["count"] for c in report["codes"]}
    assert hist[1, "", -1] == hist[1, "", 1] == 1
    assert hist[2, "", -99] == 1 and hist[2, "", 91234] == 2
    assert hist[4, "MASK", 0] == hist[4, "MASK", 1] == 1


def test_empty_primary_and_input_integrity(tmp_path):
    path = tmp_path / "example.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.ones((5, 7)))]).writeto(path)
    rows = scan_file(path, "example", checksum(path))["hdus"]
    assert rows[0]["elements"] == 0 and rows[0]["finite"] is None
    assert rows[1]["finite"] == rows[1]["elements"] == 35
    with pytest.raises(ValueError, match="SHA-256"):
        scan_file(path, "example", "0" * 64)
    path.write_bytes(path.read_bytes()[:-1])
    with pytest.raises(ValueError, match="Truncated"):
        scan_file(path, "example", checksum(path))


def test_detection_states_and_binning():
    from scripts.reference_support import binned_values, line_states

    bins = np.array([[0., 0., 0., 1., -1.]])
    original = np.array([[np.nan, 10., 30., 40., 50.]])
    keep = np.array([[True, True, False, True, True]])
    # Average before applying MASK. A missing input stays missing within a valid bin.
    actual = binned_values(bins, original, keep)
    np.testing.assert_equal(actual, [[np.nan, 20., np.nan, 40., np.nan]])
    flux = np.array([19.99, 20., 20.01, 29.99, 30., 30.01, np.nan, 21., 25.])
    err = np.array([1., 1., 1., 10., 10., 10., 1., np.nan, 0.])
    state = line_states(flux, err, 3, 20)
    np.testing.assert_equal(state["detected"], [0, 1, 1, 0, 1, 1, 0, 0, 0])
    np.testing.assert_equal(state["failed"], [1, 0, 0, 1, 0, 0, 0, 0, 0])
    np.testing.assert_equal(state["unusable"], [0, 0, 0, 0, 0, 0, 1, 1, 1])
    # The historical BPT comparisons use direct division, unlike the strict line gate.
    np.testing.assert_equal(state["good"], [0, 1, 1, 0, 1, 1, 0, 0, 1])
    np.testing.assert_equal(state["bad"], [1, 0, 0, 1, 0, 0, 0, 0, 0])


def test_selections_are_independent_of_regional_maps():
    from scripts.reference_support import line_states, regions

    levels = dict(HA6562=1000., HB4861=350., OIII5006=70., NII6583=50.,
                  SII6716=60., SII6730=60.)
    flux = {k: np.full(6, v) for k, v in levels.items()}
    error = {k: np.ones(6) for k in levels}
    flux["NII6583"][1] = 600.  # N2 composite, S2 HII
    flux["NII6583"][2] = 15.   # Below threshold, but stable ratios
    flux["HB4861"][3] = 10.
    flux["HB4861"][4] = np.nan
    error["OIII5006"][5] = 300.
    states = {k: line_states(v, error[k], 3, 20) for k, v in flux.items()}
    selected, exact = regions(states, flux, error)
    np.testing.assert_equal(selected["HII"], [1, 0, 1, 0, 0, 0])
    np.testing.assert_equal(selected["SF"], [1, 1, 1, 0, 0, 0])
    np.testing.assert_equal(selected["UPPER"], [0, 0, 0, 1, 0, 0])
    np.testing.assert_equal(selected["UNCLASSIFIED1"], [0, 0, 0, 0, 0, 1])
    np.testing.assert_equal(exact["NII_BPT"], [1, 2, -1, -1, -1, -1])
    np.testing.assert_equal(exact["SII_BPT"], [1, 1, 1, -1, -1, -1])


def test_field_matching_tracks_insertions_versions_and_units(tmp_path):
    from scripts.hdu_inventory import compare

    def read(name, extra, version, unit):
        path = tmp_path / (name + ".fits")
        field = fits.ImageHDU(np.ones((1, 2)), name="FLUX")
        field.header["BUNIT"] = unit
        other = fits.ImageHDU(np.full((1, 2), np.nan), name="FLUX", ver=version)
        fits.HDUList([fits.PrimaryHDU(), *extra, field, other]).writeto(path)
        return scan_file(path, name, checksum(path))["hdus"]

    left = read("short", [], 2, "Jy")
    right = read("long", [fits.ImageHDU(np.zeros((1, 2)), name="NEW")], 3, "mJy")
    rows = list(compare(left, right))
    assert len(rows) == 5
    common = next(r for r in rows if r["left_index"] == 1)
    assert common["right_index"] == 2 and common["same_bytes"]
    assert common["changed"] == ["bunit"]
    assert [(r["name"], r["version"]) for r in rows if r["side"] == "left"] == [("FLUX", 2)]
    assert {(r["name"], r["version"]) for r in rows if r["side"] == "right"} == {
        ("NEW", 1), ("FLUX", 3)}
    assert rows[0]["same_bytes"] is None


def test_support_counts_and_line_selection(tmp_path):
    from scripts.hdu_inventory import map_support

    path = tmp_path / "lines.fits"
    names = ["HA6562_FLUX_CORR", "HA6562_FLUX_CORR_HII", "HA6562_FLUX_CORR_SF"]
    arrays = [[1., 2., np.nan, 1.], [1., np.nan, np.nan, np.nan], [1., np.nan, np.nan, 1.]]
    fits.HDUList([fits.PrimaryHDU()] + [
        fits.ImageHDU(np.array([v]), name=k) for k, v in zip(names, arrays)]).writeto(path)
    rows = scan_file(path, "7000.gas_reference", checksum(path))["hdus"]
    masks = dict(HII=np.array([[1, 0, 1, 0]], bool), SF=np.array([[1, 1, 1, 0]], bool))
    packed = {("7000.gas_reference", i): np.packbits(np.isfinite(a))
              for i, a in enumerate(arrays, 1)}
    counts, checks = map_support(rows, packed, masks)
    assert counts[0]["HII_finite"] == 1 and counts[0]["SF_finite"] == 2
    assert checks[0]["missing"] == checks[0]["extra"] == 0
    assert checks[1]["missing"] == checks[1]["extra"] == 1
    with pytest.raises(ValueError, match="shape"):
        map_support(rows, packed, {"HII": masks["HII"].T})


def test_ngist_float_classes_and_coordinate_checks(tmp_path):
    path = tmp_path / "codes.fits"
    a = fits.PrimaryHDU(np.array([[0., np.nan], [1., 2.]]))
    a.header.update(EXTNAME="NII_HA_BPT", CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
                    CRVAL1=17., CRVAL2=5., CDELT1=-0.1, CDELT2=0.1, CRPIX1=1., CRPIX2=1.)
    a.writeto(path)
    report = scan_file(path, "ngist", checksum(path))
    assert [r["value"] for r in report["codes"]] == [0, 1, 2]
    from scripts.hdu_inventory import check_grids

    assert check_grids({"ngist": report})[0]["radesys"] is None
    b = fits.PrimaryHDU(a.data, a.header)
    b.header["CRPIX1"] = 2.
    other = tmp_path / "shifted.fits"
    b.writeto(other)
    with pytest.raises(ValueError, match="grid"):
        check_grids({"ngist": report, "shift": scan_file(other, "shift", checksum(other))})


def test_branch_report_and_changed_pair_record(tmp_path):
    """Exercise the record chain, including the SFH16 exception and a deliberately bad code."""
    import csv
    import json

    import yaml

    from scripts.hdu_inventory import inputs, scan, summarise, write_report
    from scripts.inventory import expected_slots
    from scripts.reference_pairs import build_pairs, verified_file

    def image(name, value):
        hdu = fits.ImageHDU(np.full((2, 2), value), name=name)
        hdu.header.update(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRVAL1=10., CRVAL2=1.,
                          CDELT1=-0.1, CDELT2=0.1, CRPIX1=1., CRPIX2=1.)
        return hdu

    cube = "DEMO"
    records = []
    for slot in expected_slots(cube):
        path = tmp_path / slot.directory / slot.default_name
        path.parent.mkdir(parents=True, exist_ok=True)
        hdus = [fits.PrimaryHDU()]
        if slot.role in ("mass_reference", "spatial_binning"):
            hdus.append(image("BINID", 0.))
        if slot.role == "mask":
            hdus.append(fits.BinTableHDU.from_columns([
                fits.Column(name="MASK", format="I", array=[0, 0, 0, 0])], name="MASKFILE"))
        if slot.role in ("gas_bin", "gas_reference"):
            lines = dict(HA6562=1000., HB4861=350., NII6583=50., OIII5006=70.,
                         SII6716=60., SII6730=60.)
            if slot.run == "8900":
                lines["OII7318"] = 15.
            for line, value in lines.items():
                hdus.extend([image(line + "_FLUX", value), image(line + "_FLUX_ERR", 1.)])
            if slot.role == "gas_reference":
                hdus[0].header.update(BPTMODE="both", CUT_SN=3, NOISE=20)
                for line, value in lines.items():
                    for field, level in (("_FLUX_CORR", value), ("_FLUX_ERR_CORR", 1.)):
                        for suffix in ("", "_HII", "_SF"):
                            hdus.append(image(line + field + suffix, level))
                hdus.extend([image("NII_BPT", 1), image("SII_BPT", 1)])
                hdus[-1].data[0, 1] = -1
        if slot.role in ("run_log", "config"):
            # These slots are identified from records only and are never opened.
            size, sha, count = 12, "0" * 64, None
        else:
            fits.HDUList(hdus).writeto(path)
            size, sha, count = path.stat().st_size, checksum(path), len(hdus)
        records.append(dict(cube=cube, run=slot.run, variant=slot.variant, role=slot.role,
                            path=path.relative_to(tmp_path).as_posix(), status="ok", keyword="",
                            bytes=size, sha256=sha, hdus=count))

    ref = tmp_path / "references"
    inv, pairs = ref / "inventory/test", ref / "pairings/test"
    inv.mkdir(parents=True)
    pairs.mkdir(parents=True)
    manifest = inv / "manifest.json"
    manifest.write_text(json.dumps(dict(files=records, cube=cube)))
    (inv / "SHA256SUMS").write_text(f"{checksum(manifest)}  manifest.json\n")
    graph = build_pairs(cube, records)
    graph["records"] = {"references/inventory/test": checksum(inv / "SHA256SUMS")}
    pair = pairs / "pairings.yaml"
    pair.write_text(yaml.safe_dump(graph))
    (pairs / "SHA256SUMS").write_text(f"{checksum(pair)}  pairings.yaml\n")

    refdata = inputs(tmp_path, "test")
    docs, tables = summarise(tmp_path, refdata, *scan(tmp_path, refdata))
    assert docs["summary"]["runs"]["7000"]["class_disagreements"] == {"NII_BPT": 0, "SII_BPT": 1}
    assert len(tables["line_support"]) == 52
    assert len(tables["gas_difference"]) == 8
    assert sum(r["origin"] == "nGIST" for r in tables["gas_difference"]) == 2
    assert {r["file_id"] for r in tables["support"] if "SFH16" in r["file_id"]} == {
        "7000_SFH16.mass_reference"}
    out = ref / "hdus/test"
    write_report(out, docs, tables)
    with verified_file(out, "hdus.csv").open() as f:
        assert len(list(csv.DictReader(f))) == sum(r["hdus"] or 0 for r in records)
    with pytest.raises(FileExistsError):
        write_report(out, docs, tables)
    pair.write_text(pair.read_text() + "\n")
    with pytest.raises(ValueError, match="Unverified"):
        inputs(tmp_path, "test")


def test_legacy_nonhii_and_upper_can_overlap():
    from scripts.reference_support import line_states, regions

    # Weak H-beta, with ratios and propagated offsets in the HII part of both diagrams.
    levels = dict(HA6562=50., HB4861=15., OIII5006=3., NII6583=2.,
                  SII6716=3., SII6730=3.)
    flux = {k: np.array([v]) for k, v in levels.items()}
    error = {k: np.array([0.1]) for k in levels}
    states = {k: line_states(v, error[k], 3, 20) for k, v in flux.items()}
    selected, exact = regions(states, flux, error)
    assert selected["UPPER"][0] and selected["NONHII"][0]
    assert not selected["NONSF"][0] and not selected["HII"][0]
    assert exact["NII_BPT"][0] == exact["SII_BPT"][0] == -1
