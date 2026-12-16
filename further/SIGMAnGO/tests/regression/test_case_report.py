"""Independent assertions for the reviewed December P7.2 snapshot."""

from collections import Counter
import os
from pathlib import Path

import pytest

from scripts import check_cases, run_matrix
from scripts.matrix_inputs import P5B, P525
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest


@pytest.fixture(scope="module")
def report():
    path = os.environ.get("SIGMANGO_P72_REPORT")
    if not path:
        pytest.skip("Set SIGMANGO_P72_REPORT to check the private P7.2 run")
    return check_cases.verify(Path(path))


def test_evidence_and_receipt(report, tmp_path):
    assert len(report["synthetic"]) == 98
    for test in check_cases.TESTS:
        assert any(k.startswith(test) for k in report["synthetic"])
    for name, sha in report["files"].items():
        path = Path(name)
        if path.is_relative_to(CHECKOUT) or path.name == "SHA256SUMS":
            assert digest(path) == sha
    folder = tmp_path / "copy"
    assert check_cases.save(report, folder) == report
    with pytest.raises(FileExistsError):
        check_cases.save(report, folder)
    with (folder / "summary.md").open("a") as stream:
        stream.write("extra")
    with pytest.raises(ValueError, match="receipt"):
        check_cases.verify(folder)


def test_each_replayed_archive_field_and_each_control(report):
    matrix = run_matrix.verify(Path(report["workspace"]) / "work" / report["matrix"])
    assert matrix["summary"] == report["survey"]
    counts, checks = Counter(), Counter()
    for row in matrix["rows"]:
        if row["cube"] != "IC3392":
            continue
        fit = row["band"] + ("_SFH16" if row["variant"] == "SFH16" else "")
        item = report["IC3392"][fit + "." + row["module"]]
        assert item["build"] == (P5B if row["module"] == "stellar" else P525)
        assert item["archive"] == row["inherited"]["sha256"]
        assert item["product"] == row["native"]["sha256"]
        assert item["sky"]["max_shift_arcsec"] == 0
        control = row["native"]["control"]
        assert control["checks"] == item["controls"]
        for group in item["controls"].values():
            checks.update(group["counts"])
        fields = item["comparisons"]
        historical = control["archive_comparison"]
        assert Counter(v["status"] for v in fields.values()) == historical["counts"]
        assert sorted(k for k, v in fields.items() if not v["finite"]) == historical["empty"]
        for key, actual in fields.items():
            assert not actual["coverage_changes"]
            counts[actual["status"]] += 1
            if actual["different"]:
                saved = historical["differences"][key]
                assert {k: actual[k] for k in saved} == saved
                assert actual["dtype"].startswith("float")
    assert counts == {"exact": 317, "different": 418, "no_coverage": 4}
    assert checks == {"exact": 871, "no_coverage": 6}


def test_detection_calibration_and_distinct_apertures(report):
    a, b = (report["IC3392"][band + ".gas"] for band in ("7000", "8900"))
    assert a["temperature"]["all"]["calibrated"] == {"pixels": 14, "bins": 2}
    t = b["temperature"]["all"]
    assert t["eligible"] == {"pixels": 458, "bins": 121}
    assert t["finite"] == t["above"] == {"pixels": 269, "bins": 67}
    assert not t["calibrated"]["bins"]
    assert not a["red_lines"] and len(b["red_lines"]) == 4
    for r in ("HII", "SF"):
        assert b["red_oxygen"][r] == {"pixels": 11, "bins": 1}
        for item in (a, b):
            assert "SIII9068" not in item["inventory"]["fluxes"] + item["inventory"]["errors"]
            methods = item["integrated"][r]["methods"]
            assert "BR24_DIRECT" not in methods and "TE_SIII_BR24" not in methods
            assert methods["TE_NII"][0]["values"]["te_nii"] > 13000.
            assert methods["NII_K25"][0]["values"]["o_h"] is None
            assert len(methods.get("NII_OII7325", [])) == (2 if item is b else 0)
            common = item["integrated"][r]["raw_model_support"]
            assert item["regions"][r]["pixels"] - common["pixels"] == (57 if item is a else 0)
            assert common["bins"] <= item["regions"][r]["bins"]


def test_ew_count_failure_does_not_change_flux_support(report):
    archive = report["inherited"]
    counts = archive["ew_counts"]
    assert len(counts) == 39
    bad = [item for item in counts.values() if item["pixels"]]
    assert len(bad) == 20 and sum(v["bins"] for v in bad) == 108
    assert sum(v["pixels"] for v in bad) == 469216
    for item in counts.values():
        assert item["dtype"] == "int16"
        assert item["primary_frame"] == "ICRS" and item["grid_frame"] == "FK5"
        assert item["primary_array_only"]["status"] == item["proxy"]["status"] == "exact"
        assert item["pixels"] == item["negative_with_finite_proxy"]
        assert sum(v["pixels"] for v in item["affected"]) == item["pixels"]
    assert counts["NGC4698"]["affected"] == [dict(bin_id=14007, pixels=3239, stored=-29907)]
    assert counts["NGC4698"]["continuum"] == "missing"
    for cube, row in archive["phangs"].items():
        assert row["bunit"] == "untested"
        assert row["mass_log"] == row["regular_log"] == cube + "_PHANGS_DATACUBE_native_fixed.fits.gz"
    for r in ("HII", "SF"):
        flag = archive["phangs"]["NGC4254"]["quality"]["PYQZ_FLAG_" + r]
        assert flag["code91234"] == 23 and flag["minus99"] > 0


def test_one_pair_grid_and_pilot_only(report):
    p = report["inherited"]["pair"]
    assert p["partition"]["shape"] == [1059, 971] and not p["partition"]["overlaps"]
    assert p["geometry"]["inclination_factor"] == 1.
    assert len(p["apertures"]) == 15 and p["valid_pixels"] == 511083
    assert p["redshifts"] == {"NGC4567": .007495, "NGC4568": .007446}
    assert len(p["quality"]) >= 8
    assert sum(len(fields) for fields in p["sums"].values()) == 30
    for region in p["sums"].values():
        for field in region.values():
            parts = [field[k] for k in ("NGC4567", "NGC4568", "mixed", "outside")]
            assert sum(a["n"] for a in parts) == field["whole"]["n"]
            assert sum(a["value"] or 0. for a in parts) == pytest.approx(field["whole"]["value"], rel=1.e-12)
    stages = report["NGC4501"]["stages"]
    sample = stages["extract"]
    assert sample["unique_bins"] == 69393 and sample["eligible_bins"] == 68378
    assert len(set(sample["sample_ids"])) == 64
    assert stages["full"]["fit_ok"] == stages["first"]["fit_ok"] + stages["resume"]["fit_ok"] == 3
    assert len(report["NGC4501"]["fields"]) == 20
    for s in stages.values():
        assert s["peak_rss_bytes"] > 0 and s["wall_s"] >= s["elapsed_s"] > 0
    assert "gas_bin" in report["inherited"]["missing"]["NGC4501"]["workspace"]
