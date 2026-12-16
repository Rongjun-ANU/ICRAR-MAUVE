"""P7 discovery, evidence isolation, receipt integrity and opt-in saved survey checks."""

from collections import Counter
from dataclasses import asdict
import json
import os
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest
import yaml

from scripts import matrix_evidence as evidence
from scripts import matrix_inputs as inputs
from scripts import matrix_products as products
from scripts import run_matrix as matrix
from sigmango import Run
from sigmango.coverage import WAVELENGTHS
from sigmango.io.provenance import digest


def write(path, data="file"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def test_union_includes_new_or_partial_cubes_but_never_pair_members(tmp_path):
    branch = tmp_path / "v3tk_v7.6.8_7000"
    for name in ("NGC4567_8", "NGC4567_8_SFH16", "NGC4568", "mass_logs", "IC1234_SFH16", ".staging"):
        (branch / name).mkdir(parents=True)
    (tmp_path / "v3tk_v7.6.8/NGC8888").mkdir(parents=True)
    cubes, excluded = inputs.discover({"local": tmp_path}, ["IC1111", "NGC4567", "NGC4568"])
    assert set(cubes) == {"IC1111", "IC1234", "NGC4567_8", "NGC8888"}
    assert len(excluded) == 1 and "shared" in excluded[0]["reason"]
    keys = list(inputs.combinations(cubes))
    assert len(keys) == len(set(keys)) == len(cubes) * 7
    assert all(r.variant == "regular" or (r.band, m) == ("7000", "stellar") for r, m in keys)


def test_only_complete_spatial_profiles_are_candidates(tmp_path):
    run = Run("NGC4567_8", "7000")
    def store(name, doc):
        write(tmp_path/"builds"/name/run.product_branch/run.folder/"manifest.json", json.dumps(doc))

    store("P6", {"origin": "inherited 7000", "inputs": {"gas": "old"}})
    for name, status, band in (("fresh", "complete", "7000"), ("partial", "incomplete", "7000"),
                               ("wrong", "complete", "8900")):
        store(name, dict(status=status, profile="FRESH-1", provenance=dict(build=name, run=dict(asdict(run), band=band)),
                         products={"gas": {"path": run.cube + "_gas.fits"}}))
    store("P3", {"profile": "HALPHA-1"})
    candidates, omitted = inputs.scan_builds(tmp_path, inputs.Files())
    assert candidates == {(run, "gas", "FRESH-1"): ["fresh"]}
    assert len(omitted["source record"]) == len(omitted["HALPHA-1"]) == 1
    assert sum(len(v) for k, v in omitted.items() if k.startswith("invalid")) == 2


@pytest.mark.parametrize("module,profile,wanted", [
    ("stellar", "FRESH-1", inputs.P5B), ("gas", "FRESH-1", inputs.P525),
    ("ewha", "FRESH-1", inputs.P525), ("gas", "ARCHIVE-1", inputs.P4),
])
def test_no_fallback_to_an_older_build(module, profile, wanted):
    run = Run("IC3392", "7000")
    assert inputs.select_build(run, module, profile, ["old", wanted]) == wanted
    with pytest.raises(ValueError, match="absent"):
        inputs.select_build(run, module, profile, ["old"])
    with pytest.raises(ValueError, match="Multiple"):
        inputs.select_build(Run("NGC9999", "7000"), module, profile, ["a", "b"])


def test_case_compression_duplicate_and_conflicting_reference(tmp_path):
    run = Run("IC123", "7000")
    roots = {k: tmp_path / k for k in ("survey", "reference")}
    rel = Path(run.branch) / run.folder / "IC123_gas_BIN_maps_further.fits.gz"
    write(roots["survey"] / rel)
    write(roots["reference"] / rel)
    copies, issues = inputs.inherited(run, "gas", roots, inputs.Files())
    assert not issues and len(copies) == 2
    write(roots["reference"] / rel, "changed")
    assert "identity" in inputs.inherited(run, "gas", roots, inputs.Files())[1]
    write(roots["survey"] / rel.with_suffix(""))
    assert "ambiguous" in inputs.inherited(run, "gas", roots, inputs.Files())[1]["survey"]


@pytest.mark.parametrize("fault", ["name", "type", "unit", "shape", "truncated"])
def test_check_ew_primary_and_reject_damage(tmp_path, fault):
    path = tmp_path / "IC111_ew.fits"
    run = Run("IC111", "7000")
    schema, order = inputs.contract()
    hdus = []
    for i, name in enumerate(order["7000", "ewha"]):
        field = schema.resolve("7000", "ewha", name)
        cls = fits.ImageHDU if i else fits.PrimaryHDU
        hdus.append(cls(np.ones((3, 4), dtype=field.dtype), header=fits.Header(dict(EXTNAME=name, BUNIT=field.unit))))
    fits.HDUList(hdus).writeto(path)
    assert inputs.legacy_headers(path, run, "ewha") == {"hdus": 7, "shape": [3, 4]}
    if fault == "name":
        hdus[-1].name = hdus[1].name
    if fault == "unit":
        hdus[0].header["BUNIT"] = "wrong"
    if fault == "type":
        hdus[1].data = hdus[1].data.astype("f4")
    if fault == "shape":
        hdus[1].data = hdus[1].data[:2]
    fits.HDUList(hdus).writeto(path, overwrite=True)
    if fault == "truncated":
        path.write_bytes(path.read_bytes()[:-100])
    with pytest.raises(inputs.ERRORS):
        inputs.legacy_headers(path, run, "ewha")


@pytest.mark.parametrize("band,missing,oxygen", [
    ("7000", None, False), ("8900", "OII7329_FLUX_ERR", False), ("8900", None, True),
])
def test_require_real_line_error_and_wavelength_limits(tmp_path, band, missing, oxygen):
    run = Run("IC123", band)
    config = write(tmp_path/"CONFIG", yaml.safe_dump(dict(GENERAL=dict(RUN_ID=run.cube),
                   SFH=dict(LMAX=int(band), MDEG=12 if band == "7000" else 23),
                   GAS=dict(LMIN=4800, LMAX=int(band)))))
    path = tmp_path/"gas.fits"
    hdus = [fits.PrimaryHDU()]
    for line in WAVELENGTHS:
        for suffix in ("_FLUX", "_FLUX_ERR"):
            if line + suffix != missing:
                hdus.append(fits.ImageHDU(np.zeros((2, 2)), name=line+suffix))
    fits.HDUList(hdus).writeto(path)
    states = inputs.spectral(path, config, run, inputs.Files())["methods"]
    assert bool(states["NII_OII7325"]) != oxygen
    assert states["BR24_DIRECT"]["SIII9068"] == "outside wavelength range"
    assert not states["TE_NII"]


def test_archive_proxy_never_fills_a_native_gap(tmp_path):
    root, project = tmp_path/"private", tmp_path/"survey"
    run = Run("NGC4698", "7000")
    folder = project / run.branch / run.folder
    write(folder/"NGC4698_gas_bin_maps_further.fits")
    write(folder/"NGC4698_mask.fits")
    write(folder.parent/"NGC4698_SFH16/CONFIG")
    for module in ("gas", "ewha"):
        row = products.product_row(root, project, run, module, "FRESH-1", {}, [], inputs.Files(), {})
        assert row["input"]["state"] in ("incomplete", "missing")
        assert {"gas_bin", "config"} <= set(row["plans"]["survey"]["missing"])
        assert all(row[k]["state"] == "untested" for k in matrix.AXES[1:])


def test_missing_configuration_leaves_template_filenames_unresolved(tmp_path):
    root, project = tmp_path/"private", tmp_path/"survey"
    run = Run("NGC1234", "7000")
    opts = inputs.native_inputs(root, project, run, "stellar")
    for plan in opts.values():
        assert "config" in plan["missing"] and "templates" not in plan["missing"]
        assert set(plan["unresolved"]) == {"lsf_data", "lsf_temp", "templates"}
    write(project/run.branch/run.folder/"CONFIG", "GENERAL: {RUN_ID: NGC1234}\n")
    row = products.product_row(root, project, run, "stellar", "FRESH-1", {}, [], inputs.Files(), {})
    assert row["input"]["state"] == "invalid"
    assert row["plans"]["survey"]["invalid"] == ["config"]


def test_p4_gas_replay_needs_the_regular_mass_reference(tmp_path):
    run = Run("NGC888", "7000")
    path = write(tmp_path / "NGC888_gas_bin_maps_further.fits")
    archive = dict(input=products.check("complete", "archive"), copies={"survey": {"path": str(path)}})
    plans = {"survey": {"paths": dict.fromkeys(("config", "gas_bin", "mask", "spatial_binning"))}}
    assert products.conversion_inputs(archive, run, "gas", plans)["state"] == "incomplete"
    write(tmp_path / "NGC888_spatial_binning_maps_further.fits")
    assert products.conversion_inputs(archive, run, "gas", plans)["state"] == "complete"


def test_hash_changes_fail_closed(tmp_path):
    path = write(tmp_path/"report.json", "{}")
    receipt = write(tmp_path/"SHA256SUMS", digest(path) + "  report.json\n")
    files = inputs.Files()
    assert evidence.receipt(tmp_path, digest(receipt), files) == {"report": {}}
    path.write_text('{"changed":true}')
    with pytest.raises(ValueError, match="changed during"):
        files.finish()
    with pytest.raises(ValueError, match="Changed report"):
        evidence.receipt(tmp_path, digest(receipt), inputs.Files())
    with pytest.raises(ValueError, match="Changed receipt"):
        evidence.receipt(tmp_path, "0"*64, inputs.Files())


def test_no_coverage_and_differences_are_never_a_numerical_pass():
    assert evidence.outcome({}) == "untested"
    empty = evidence.results({"O_H": dict(status="no_coverage", finite=0, different=0)})
    ok = evidence.results({"flag": dict(status="exact", finite=2, different=0)})
    fail = evidence.results({"flag": dict(status="different", finite=2, different=1)})
    assert evidence.outcome({"regional": empty}) == "no_coverage"
    assert evidence.outcome({"regional": empty, "signed": ok}) == "partial"
    assert evidence.outcome({"regional": empty, "signed": fail}) == "fail"
    assert evidence.outcome({"signed": ok}) == "pass"


def tiny():
    rows = []
    for run, m in inputs.combinations(["IC100"]):
        rows.append(dict(cube=run.cube, band=run.band, variant=run.variant, module=m,
                         cases=matrix.cases(run, m), integrated={},
                         **{k: products.blank("fixture") for k in matrix.ORIGINS}))
    doc = dict(profile=matrix.PROFILE, as_of="2026-12-15", inventory={"IC100": []}, evidence_issues={}, rows=rows)
    doc["summary"] = matrix.summarize(doc)
    return doc


def test_d10_alias_cannot_promote_a_spatial_check():
    row = tiny()["rows"][0]
    row["inherited"]["sha256"] = "a"
    before = json.dumps([row[k] for k in matrix.ORIGINS])
    link = dict(alias="A", build="P6", product_sha256="a", manifest_sha256="b", models=[])
    for origin in ("inherited", "native"):
        matrix.link_catalogue(row, origin, link)
    assert row["integrated"]["inherited"]["matched"]
    assert not row["integrated"]["native"]["matched"]
    assert json.dumps([row[k] for k in matrix.ORIGINS]) == before


def test_refuse_overwrite_or_missing_row_and_reopen_receipt(tmp_path):
    doc = tiny()
    target = tmp_path/"private"
    assert matrix.save(doc, target) == doc
    with pytest.raises(FileExistsError):
        matrix.save(doc, target)
    with pytest.raises(ValueError, match="protected"):
        matrix.check_destination(tmp_path, tmp_path/"project", tmp_path/"products/release")
    doc["rows"][0] = doc["rows"][1]
    with pytest.raises(ValueError, match="duplicate"):
        matrix.summarize(doc)
    (target/"matrix.csv").write_text("changed")
    with pytest.raises(ValueError, match="receipt"):
        matrix.verify(target)


@pytest.fixture(scope="module")
def saved():
    report = os.environ.get("SIGMANGO_P7_REPORT")
    if not report:
        pytest.skip("Set SIGMANGO_P7_REPORT for the saved local matrix")
    doc = matrix.verify(Path(report))
    assert not doc["evidence_issues"] and doc["receipts"] == evidence.RECEIPTS
    return doc, {tuple(r[k] for k in matrix.KEY): r for r in doc["rows"]}


def test_saved_inputs_and_product_identities(saved):
    doc, rows = saved
    assert len(rows) == 7 * len(doc["inventory"])
    assert all(digest(Path(p)) == sha for p, sha in doc["files"].items()
               if p.endswith((".py", ".yaml", ".csv", "SHA256SUMS", "manifest.json")))
    assert not any(r[o][g]["state"] in ("invalid", "fail")
                   for r in rows.values() for o in matrix.ORIGINS for g in matrix.AXES)
    assert all(r[o]["scientific"]["state"] != "pass" for r in rows.values() for o in matrix.ORIGINS)
    assert len(doc["omitted_manifests"]["source record"]) == 2 * doc["catalogue"]["sizes"]["archive_cubes"]
    for key, row in rows.items():
        run = Run(*key[:3])
        for origin in ("native", "conversion"):
            if not row[origin]["candidates"]:
                assert row[origin]["schema"]["state"] == "untested"
        if key[0] != "IC3392":
            continue
        assert row["conversion"]["build"] == inputs.P4
        native = row["native"]
        assert native["build"] == (inputs.P5B if key[3] == "stellar" else inputs.P525)
        assert native["input"]["state"] == "complete" and native["schema"]["state"] == "pass"
        assert native["consumer"]["state"] == "untested"
        partial = run.band == "8900" and row["module"] == "gas"
        assert native["numerical"]["state"] == ("partial" if partial else "pass")
        assert row["conversion"]["numerical"]["state"] == native["numerical"]["state"]
        assert row["conversion"]["consumer"]["state"] == "pass"
        assert row["conversion"]["source"]["sha256"] == row["inherited"]["sha256"]
        assert row["integrated"]["native"]["matched"]
        assert run.folder == Path(native["manifest"]).parent.name


def test_saved_pair_and_coverage(saved):
    doc, rows = saved
    cube = inputs.PAIR["cube"]
    assert not set(doc["inventory"]).intersection(inputs.PAIR["members"])
    assert sum(k[0] == cube for k in rows) == 7
    pair = rows[cube, "7000", "regular", "gas"]
    assert pair["inherited"]["layout"]["shape"] == doc["catalogue"]["pair_partition"]["shape"]
    assert set(pair["integrated"]["inherited"]["galaxies"]) == set(inputs.PAIR["members"])
    assert doc["catalogue"]["pair_sums"] == 30
    assert rows[cube, "8900", "regular", "gas"]["inherited"]["input"]["state"] == "missing"
    assert rows[cube, "7000", "regular", "stellar"]["regular_log"]["line"] > 0
    for band, n in (("7000", 156), ("8900", 181)):
        gas = rows["IC3392", band, "regular", "gas"]
        assert gas["native"]["layout"]["quality"] == n
        assert gas["native"]["control"]["original_masks"] == 146
        for origin in matrix.ORIGINS:
            methods = gas[origin]["coverage"]["methods"]
            assert bool(methods["NII_OII7325"]) == (band == "7000")
            assert methods["BR24_DIRECT"] and methods["TE_SIII_BR24"]
        assert gas["conversion"]["regional_views"] == (203 if band == "7000" else 237)
        assert set(gas["native"]["layout"]["selected"]) == {"HII", "SF"}


def test_saved_catalogue_linkage_and_exceptions(saved):
    doc, rows = saved
    cat = doc["catalogue"]
    assert cat["archive_inputs_matched"] == 8 * cat["sizes"]["archive_cubes"]
    assert doc["summary"]["links"] == {"inherited": 2 * cat["sizes"]["archive_cubes"], "native": 7}
    assert doc["summary"]["integrated_models"] == dict(apertures=86, pyqz_recovered=80,
        pyqz_off_grid=4, open_lower_pressure=33, jy22_fit_failed=86)
    seen = Counter()
    for row in rows.values():
        for info in row["integrated"].values():
            assert info["matched"]
            for m in info["models"]:
                if m["pyqz_off_grid"]:
                    seen[row["cube"], m["region"]] += 1
    assert seen == {(c, r): 1 for c in ("NGC4294", "NGC4396") for r in ("HII", "SF")}


def test_saved_storage_and_calculation_residuals_are_separate(saved):
    _, rows = saved
    counts, archive, controls = Counter(), Counter(), Counter()
    for key, row in rows.items():
        if key[0] != "IC3392":
            continue
        counts.update(row["conversion"]["checks"]["counts"])
        result = row["native"]["control"]
        archive.update(result["archive_comparison"]["counts"])
        for check in result["checks"].values():
            controls.update(check["counts"])
            assert all("K25" in name for name in check["empty"])
        assert all(not field["coverage_changes"] for field in result["archive_comparison"]["differences"].values())
    assert counts == {"exact": 569, "no_coverage": 4}
    assert controls == {"exact": 871, "no_coverage": 6}
    assert archive == {"exact": 317, "different": 418, "no_coverage": 4}
