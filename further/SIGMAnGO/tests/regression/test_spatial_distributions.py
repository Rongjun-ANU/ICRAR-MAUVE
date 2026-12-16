"""P7.3 synthetic checks and opt-in validation of the saved private report."""

from collections import Counter
import os
from pathlib import Path

import numpy as np
import pytest


def test_four_neighbours_distinguish_frame_edges_and_bin_zero():
    from scripts.spatial_metrics import boundaries

    bins = np.array([[0., 0., 0., 9., np.nan]] * 5)
    keep = np.isfinite(bins)
    edge, internal = boundaries(bins, keep)
    np.testing.assert_equal(edge[2], [True, False, False, True, False])
    np.testing.assert_equal(internal[2], [False, False, True, True, False])
    assert not np.any(edge & ~keep)
    assert edge[0, 1] and edge[-1, 1]
    with pytest.raises(ValueError):
        boundaries(bins, ~keep)


def test_low_signal_keeps_bad_errors_separate_from_threshold():
    from scripts.spatial_metrics import low_sn

    signal = np.array([[1., 0., 3., np.nextafter(3., 0), -1., np.nan]])
    error = np.array([[0., 1., 1., 1., 1., 1.]])
    low, unknown = low_sn(signal, error)
    np.testing.assert_equal(low, [[False, True, False, True, True, False]])
    np.testing.assert_equal(unknown, [[True, False, False, False, False, True]])


def test_signed_code_confusion_keeps_unknown_unclassified_and_fill_distinct():
    from scripts.spatial_metrics import confusion

    a = np.array([[-99, -1, 0, 0, 91234]], dtype=np.int32)
    b = np.array([[-99, 0, 0, -1, 91234]], dtype=np.int32)
    c = confusion(a, b)
    assert c["-99"] == {"-99": 1}
    assert c["-1"] == {"0": 1}
    assert c["0"] == {"0": 1, "-1": 1}
    assert c["91234"] == {"91234": 1}


def test_fractional_residuals_exclude_reference_zero_and_keep_the_exact_decision():
    from scripts.spatial_metrics import paired

    a = np.array([[0., 1.e36, np.nan, -2., -6.]])
    b = np.array([[1., np.nextafter(1.e36, np.inf), 1., -1., -6.]])
    item, *_ = paired(a, b, np.zeros_like(a), {})
    assert item["fractional_abs"]["finite"] == 2
    assert item["fractional_abs"]["quantiles"][-1] == .5
    assert item["comparison"]["different"] == 4
    assert item["finite_changed"] == 3
    assert item["finite_gained"] == 1


def test_mismatch_distinguishes_lost_pixels_signed_zero_and_infinity():
    from scripts.spatial_metrics import paired

    a = np.array([[1., 0., np.nan, np.inf, -np.inf, 6., np.nan]])
    b = np.array([[1., -0., 5., -np.inf, -np.inf, np.nan, np.nan]])
    zone = np.array([[True, True, False, True, False, False, False]])
    bins = np.array([[1., 1., 3., 9., 10., 4., np.nan]])
    r, changed, signed = paired(a, b, bins, {"edge": zone})
    assert r["comparison"]["coverage_changes"] == 3
    assert r["comparison"]["different"] == 4
    assert r["signed_zero"] == 1
    assert r["reference"]["neg_inf"] == 1 and r["candidate"]["neg_inf"] == 2
    assert r["finite_gained"] == r["finite_lost"] == 1
    assert r["zones"]["edge"]["different"]["pixels"] == 2
    assert r["zones"]["edge"]["different"]["bins"] == 2
    assert r["zones"]["edge"]["different"]["percent"] == pytest.approx(200 / 3)
    assert changed.sum() == 4 and np.isnan(signed[0, 3])
    blank = np.full(bins.shape, np.nan)
    other, _, _ = paired(blank, blank, bins, {"absent": ~np.ones_like(zone)})
    assert other["comparison"]["status"] == "no_coverage"
    assert other["zones"]["absent"]["different"]["percent"] is None
    assert other["reference"]["quantiles"] is None


def test_reliability_requires_validity_finiteness_and_correct_method_gate():
    from scripts.spatial_metrics import model_states

    a = np.array([[-99, 0, 1, 1, 1]], dtype=np.int16)
    f = np.array([[np.nan, np.nan, 8., 9., np.nan]])
    yes = np.array([[-99, 0, 1, 1, 1]], dtype=np.int16)
    d = dict(NB_VALID=a, NB_OH_RELIABLE=yes, NB_LOGU_RELIABLE=yes,
             NB_LOGPK_RELIABLE=np.array([[-99, 0, 0, 1, 1]], dtype=np.int16),
             O_H_NEBULABAYES=f, LOG_U_NEBULABAYES=f, LOG_PK_NEBULABAYES=f,
             LOG_PK_NEBULABAYES_CI68_LOW=np.array([[np.nan, np.nan, -np.inf, 7., 7.]]),
             PYQZ_VALID=a, PYQZ_FLAG=np.array([[-99, 8, 91234, 0, 0]], dtype=np.int32),
             O_H_PYQZ=f, LOG_Q_PYQZ=f,
             JY22_VALID=a, JY22_FIT_OK=yes, O_H_JY22=f, LOG_U_JY22=f,
             JY22_FLAG=np.array([[-99, 16, 1, 0, 0]], dtype=np.int16))
    states = model_states(d.__getitem__)
    assert states["NB_all"].sum() == 1
    assert states["NB_OH"].sum() == 2
    assert states["NB_open_pressure"].sum() == 1
    assert states["pyqz_valid"].sum() == 2
    assert states["pyqz_off_grid"].sum() == 1
    assert states["JY22_fit_ok"].sum() == 2
    assert states["JY22_fit_ok_interior"].sum() == 1
    assert all(not v[0, 0] for v in states.values())


def test_family_union_counts_a_pixel_once_and_uses_only_its_representative_units():
    from scripts.distribution_maps import Families

    bins = np.array([[0., 0., 4., 7.]])
    whole = np.ones_like(bins, bool)
    family = Families(bins, {"footprint": whole})
    for name, signed, unit in (("first", [1e6, 0., 0., 0.], "K"), ("second", [2., 2., 0., 0.], "dex")):
        values = np.array([signed])
        family.add("example", name, unit, values != 0, values)
    result = family.records()["example"]
    assert result["zones"]["footprint"]["different"]["pixels"] == 2
    assert result["zones"]["footprint"]["different"]["bins"] == 1
    assert result["representative"] == "second" and result["unit"] == "dex"


def test_pair_and_archive_keep_distinct_counters():
    from scripts.spatial_metrics import incidence

    bins = np.array([[0., 0., 4., np.nan]])
    hii = np.array([[1, 1, 0, 0]], bool)
    sf = np.array([[1, 1, 1, 0]], bool)
    assert incidence(hii, bins, sf) == dict(pixels=2, bins=1, percent=pytest.approx(200 / 3))
    assert incidence(sf, bins, sf)["bins"] == 2
    with pytest.raises(ValueError):
        incidence(sf, bins, hii)


def test_balmer_error_gate_uses_binned_flux_and_permits_zero_error():
    from scripts.distribution_gaps import balmer_causes

    ha = np.array([[0., 1., 1., 1., 1., np.nan]])
    hb = np.array([[0., 0., 3., 2., 9., 1.]])
    errors = np.array([[1., 1., 0., -1., np.nan, 0.]])
    states = balmer_causes(ha, hb, errors, errors)
    np.testing.assert_equal(states["invalid"], [[True, True, False, True, True, True]])
    np.testing.assert_equal(states["both_nonpositive"], [[True, False, False, False, False, False]])
    np.testing.assert_equal(states["hb_only_nonpositive"], [[False, True, False, False, False, False]])
    assert states["invalid_error"].sum() == 2 and states["invalid_flux"].sum() == 1


def test_unrecorded_pyqz_and_code_8_are_not_other_failures():
    from scripts.distribution_gaps import other_failures

    flags = np.array([[-99, 8, 1234, 91234]], dtype=np.int32)
    validity = np.array([[-99, 0, 0, 1]], dtype=np.int16)
    bins = np.array([[0., 2., 3., 4.]])
    hits = other_failures(validity, flags, bins)
    assert hits == [{"code": 1234, "bin": 3, "pixels": 1}]


def test_distinguish_recipe_changes_from_like_for_like_differences():
    from scripts.check_distributions import check_families

    diff = {"comparison": {"different": 8}, "family": "C20"}
    recipe = {"comparison": {"different": 3}, "family": "Recipe change · C20"}
    a = dict(fields={"field": diff}, recipe={"field": recipe},
             families={"C20": {"members": ["field"]}, "Recipe change · C20": {"members": ["field"]}})
    check_families(a)
    del a["families"]["C20"]
    with pytest.raises(ValueError, match="family"):
        check_families(a)


def test_phangs_layout_uses_one_fixed_observation_and_original_binning():
    from scripts.check_phangs_inputs import expected

    paths = expected("NGC4321")
    assert len(paths) == 32
    shared, = [k for k, v in paths.items() if v.role == "observed_cube"]
    assert shared.as_posix() == "cubes/v3tk/NGC4321_PHANGS_DATACUBE_native_fixed.fits"
    assert len([s for s in paths.values() if s.role == "spatial_binning"]) == 2
    assert all(s.variant != "SFH16" for s in paths.values() if s.role in ("continuum", "gas_bin"))
    assert len([s for s in paths.values() if s.role == "mass_reference"]) == 3
    with pytest.raises(ValueError):
        expected("NGC4567_8")


def test_phangs_data_and_variance_need_explicit_units_and_matching_wavelengths(tmp_path):
    from astropy.io import fits
    from scripts.check_phangs_inputs import observation

    grid = fits.Header(dict(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CUNIT1="deg", CUNIT2="deg",
                            CDELT1=-.0001, CDELT2=.0001, CRVAL1=107., CRVAL2=3., CRPIX1=1., CRPIX2=1.))
    header = grid.copy()
    header.update(CTYPE3="AWAV", CUNIT3="Angstrom", CRVAL3=4750., CRPIX3=1., CDELT3=1.25)
    units = ("10**-20 Angstrom-1 cm-2 erg s-1", "10**-40 Angstrom-2 cm-4 erg2 s-2")
    for i, (variance, origin, message) in enumerate(((units[1], 4750., None), ("", 4750., "Missing"),
                                                    (units[0], 4750., "BUNIT"), (units[1], 4749., "wavelength"))):
        path = tmp_path / f"phangs{i}.fits"
        data, stat = (fits.ImageHDU(np.ones((2, 2, 3)), header=header, name=n) for n in ("DATA", "STAT"))
        data.header["BUNIT"] = units[0]
        stat.header.update(BUNIT=variance, CRVAL3=origin)
        fits.HDUList([fits.PrimaryHDU(), data, stat]).writeto(path)
        if message:
            with pytest.raises(ValueError, match=message):
                observation(path, (2, 3), grid)
        else:
            result = observation(path, (2, 3), grid)
            assert result["shape"] == [2, 2, 3] and not result["stat_grid_assumed"]
            assert result["angstrom"] == pytest.approx([4750., 4751.25])


def test_incomplete_or_modified_receipt_cannot_validate(tmp_path):
    from scripts.distribution_inputs import check_receipt, outputs

    table = tmp_path / "survey.csv"
    table.write_text("original")
    with pytest.raises(FileNotFoundError):
        check_receipt(tmp_path, (table.name,))
    (tmp_path / "SHA256SUMS").write_text(outputs(tmp_path, (table.name,)))
    check_receipt(tmp_path, (table.name,))
    table.write_text("modified")
    with pytest.raises(ValueError, match="receipt"):
        check_receipt(tmp_path, (table.name,))


def test_ngc4321_transfer_records_inputs_and_empty_line_separately():
    import json
    from scripts.check_phangs_inputs import expected
    from scripts.distribution_inputs import outputs
    from scripts.inventory import transfer_records
    from sigmango.io.provenance import digest

    folder = os.environ.get("SIGMANGO_NGC4321_TRANSFER")
    if not folder:
        pytest.skip("Set SIGMANGO_NGC4321_TRANSFER for the separate PHANGS input receipt")
    folder = Path(folder)
    receipt = folder / "CHECKS.sha256"
    assert digest(receipt) == "20c273443d2df6e349b372af98b5e51cc043ef38bbb58b2cf9dde901814261cb"
    assert receipt.read_text() == outputs(folder, ("manifest.json", "SHA256SUMS", "readiness.json", "overlap.json"))
    files, hashes = transfer_records(folder)
    assert files.keys() == expected("NGC4321").keys()
    assert Counter(row["role"] for row in files.values()) == dict(observed=1, ngist=24, legacy=7)
    for path, row in files.items():
        assert row["bytes"] == (folder.parent.parent / path).stat().st_size == row["pawsey_bytes"]
        assert row["readback"] == row["sha256"]
    result = json.loads((folder / "readiness.json").read_text())
    assert result["transfer_hashes"] == hashes and result["bytes"] == 79618982425
    assert len(result["fits"]) == 26
    assert all(not i["conflicts"] for i in result["fits"].values())
    runs = result["runs"]
    assert runs["7000"]["binning"] == runs["7000_SFH16"]["binning"]
    assert [runs[k]["fit"] for k in ("7000", "7000_SFH16", "8900")] == [12, 16, 23]
    assert runs["7000_SFH16"]["modules"] == ["stellar"]
    for band, n in (("7000", 971600), ("8900", 970180)):
        info = runs[band]
        assert info["modules"] == ["ewha", "gas", "stellar"]
        assert info["observation"]["shape"] == [3761, 999, 1231]
        assert not info["observation"]["assumed_units"] and not info["observation"]["stat_grid_assumed"]
        assert info["support"]["HA6562"]["finite_pair"] == n
        assert info["support"]["NII5754"]["finite_pair"] == 0
        assert ("OII7330" in info["support"]) == (band == "8900")
        assert "SIII9068" not in info["support"]


@pytest.fixture(scope="module")
def spatial():
    from scripts.check_distributions import verify
    from sigmango.io.provenance import digest

    folder = os.environ.get("SIGMANGO_P73_REPORT")
    if not folder:
        pytest.skip("Set SIGMANGO_P73_REPORT for the dated private spatial comparison")
    assert digest(Path(folder) / "SHA256SUMS") == "6488ff534c4fe63ce43ae9c90cfc2984c2faa1f326933b43683f0ce820e89110"
    data = verify(Path(folder))
    for source, sha in data["files"].items():
        if Path(source).suffix == ".py":
            assert digest(Path(source)) == sha
    return data


def test_unchanged_support_and_signed_codes_include_the_reconstructed_masks(spatial):
    fields = [f for r in spatial["paired"].values() for f in r["fields"].values()]
    assert len(spatial["paired"]) == 7
    assert Counter(f["reference_origin"] for f in fields) == {"P4 mask": 166, "archive": 573}
    assert Counter(f["comparison"]["status"] for f in fields) == dict(exact=317, different=418, no_coverage=4)
    assert all(f["comparison"]["coverage_changes"] == f["signed_zero"] == 0 for f in fields)
    assert all(f["comparison"]["dtype"] == "float64" for f in fields if f["comparison"]["different"])
    assert all(f["zones"]["exterior"]["different"]["pixels"] == 0 for f in fields)
    flags = [v["confusion"] for v in fields if "confusion" in v]
    assert len(flags) == 226
    for table in flags:
        assert all(list(outputs) == [code] for code, outputs in table.items())
        assert sum(sum(row.values()) for row in table.values()) == 438 * 437
    empty = [k for k, v in spatial["paired"]["8900.gas"]["fields"].items()
             if v["comparison"]["status"] == "no_coverage"]
    assert len(empty) == 4 and all("K25" in k for k in empty)


def test_current_oxygen_recipe_and_c20_stay_outside_historical_counts(spatial):
    assert spatial["totals"]["recipe"] == dict(exact=42, different=24)
    assert spatial["totals"]["families"] == 35
    short, long = (spatial["paired"][k + ".gas"] for k in ("7000", "8900"))
    assert not any("OII7325" in k for k in short["recipe"])
    assert not any("BR24" in k for k in long["recipe"])
    for r, added in (("HII", 18), ("SF", 29)):
        field = "O_H_O3S2_C20_" + r
        assert long["recipe"][field]["finite_gained"] == added
        assert long["fields"][field]["finite_gained"] == 0
        oxygen = long["recipe"]["O_H_NII_OII7325_" + r]
        assert oxygen["finite_changed"] == 11
        assert oxygen["zones"]["grid"]["different"]["bins"] == 1
        assert oxygen["comparison"]["max_abs"] == pytest.approx(.10098, abs=.00001)
    for item, denominator, count in ((short, 9627, 3339), (long, 10591, 3728)):
        f = item["families"]["Corrected line fluxes"]
        assert f["zones"]["low_sn"]["pixels"] == 0
        assert f["zones"]["low_sn"]["different"]["percent"] is None
        assert f["zones"]["hb_low"]["pixels"] == denominator
        assert f["zones"]["hb_low"]["different"]["pixels"] == count
        assert f["zones"]["perimeter"]["different"]["pixels"] > 0
        assert all(item["fields"][name]["fractional_abs"]["quantiles"][-1] < 7.e-16 for name in f["members"])


def test_gap_accounting_is_per_grid_with_only_one_pair(spatial):
    report = spatial["totals"]
    assert (report["cubes"], report["pixels"], report["bins"]) == (39, 14906067, 684162)
    assert "NGC4567_8" in spatial["survey"]
    assert not {"NGC4567", "NGC4568"} & spatial["survey"].keys()
    assert spatial["survey"]["NGC4567_8"]["shape"] == [1059, 971]
    for key, n, pixels, bins in (("negative", 20, 469216, 108), ("missing", 34, 386312, 9933)):
        assert (report[key]["cubes"], report[key]["footprint"]["pixels"],
                report[key]["footprint"]["bins"]) == (n, pixels, bins)
        assert report[key]["exterior"]["pixels"] == 0
    assert sum(v["negative_with_proxy"] for v in spatial["survey"].values()) == 469216
    assert report["missing"]["low_sn"]["pixels"] == 74147
    for name in ("raw_stored", "corrected"):
        assert {c for c, v in spatial["survey"].items() if not v["fluxes"]["NII5754"][name]["flux"]["finite"]} == {
            "NGC4254", "NGC4321", "NGC4535"}
        for key, count in (("OI6300", 9), ("OI6363", 9), ("SIII6312", 8)):
            assert sum(not v["fluxes"][key][name]["flux"]["finite"] for v in spatial["survey"].values()) == count
    for cube, row in spatial["survey"].items():
        n = row["footprint"]["pixels"]
        assert all(sum(v["pixels"] for v in t.values()) == n for t in row["classes"].values())
        trace = spatial["gaps"][cube]
        assert not any(trace["disagreements"].values())
        assert not trace["causes"]["invalid_flux"]["pixels"] and not trace["causes"]["invalid_error"]["pixels"]
        for line in ("HA6562", "HB4861"):
            entry = row["fluxes"][line]
            assert entry["raw_stored"]["finite_pair"] == n
            assert entry["corrected"]["missing_error_given_flux"] == trace["causes"]["invalid"]["pixels"]


def test_spatial_model_quality_has_separate_selection_and_recorded_denominators(spatial):
    t = spatial["totals"]
    for r, n, p, nb, jy in (("HII", 4052334, 3703893, 2854567, 981187),
                           ("SF", 5216206, 4863373, 4016421, 982141)):
        assert t[r]["pixels"] == n
        assert t[r]["pyqz_valid"]["pixels"] == p
        assert t[r]["pyqz_recorded"]["pixels"] == p + t[r]["pyqz_off_grid"]["pixels"] + 30
        assert spatial["gaps"]["NGC4254"]["other_pyqz"][r] == [dict(code=1234, bin=33424, pixels=30)]
        assert t[r]["NB_all"]["pixels"] == nb < t[r]["NB_valid"]["pixels"]
        assert t[r]["JY22_fit_ok"]["pixels"] == jy < t[r]["JY22_valid"]["pixels"]
        assert t["missing"][r]["pixels"] == 0 and t["negative"][r]["pixels"] == 30050
        native = spatial["paired"]["7000.gas"]
        inherited = spatial["survey"]["IC3392"]
        assert native["models"][r] == inherited["models"][r]
        assert native["selections"][r] == inherited["selections"][r]
        assert native["classes"] == inherited["classes"]
