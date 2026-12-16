"""Check the D10 detail projections against the saved parent and P5.25 spectra."""

import json
import os
from pathlib import Path
import shutil

import numpy as np
import pytest

from scripts import catalogue_schema as cat
from scripts import catalogue_tables as ct
from scripts import check_catalogue_tables as check
from sigmango.config import GasSettings
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.extinction import correct_lines


def test_existing_destination_is_protected(tmp_path):
    with pytest.raises(FileExistsError):
        check.rehearse(tmp_path / "absent", tmp_path)


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    if not (env := os.getenv("SIGMANGO_REGRESSION_ROOT")):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT to check D10 against the saved IC3392 records")
    root = Path(env)
    output = tmp_path_factory.mktemp("payload") / "saved"
    check.rehearse(root, output)
    return root / "work", output


def test_lossless_projection_and_unchanged_display(sample):
    work, output = sample
    table, d, lines, results = ct.read_tables(output)
    parent = work / check.PARENT
    for name in ("integrated.dat", "integrated.json"):
        assert digest(output / name) == digest(parent / name)
    assert len(table.colnames) == 19 and len(table) == 5
    assert list(table["galaxy"][-2:]) == ["NGC4567", "NGC4568"]
    assert table["logMstar"].mask[-2:].all() and table["OH_M13"].mask.all()
    assert len(lines) == 24 and len(results) == 153
    assert len(set(lines["spectrum_id"])) == 4
    restored = ct.decode(results)
    assert len(restored) == 27 and sum(map(len, restored.values())) == 213
    assert fingerprint(restored) == fingerprint({k: rec["values"] for k, rec in d["results"].items()})
    assert results["code"].dtype == np.int32 and results["code"].count() == 44
    assert results["value"].dtype == np.float64
    assert np.isneginf(results["lower"].compressed()).sum() == 4
    for obs in table:
        for field in cat.FIELDS:
            link = cat.resolve(d, obs, field)
            if link["value"] is None:
                assert np.ma.is_masked(obs[field])
            else:
                assert restored[link["result_id"]][link["quantity"]] == link["value"]


def test_spectrum_and_model_flags(sample):
    work, output = sample
    _, d, lines, results = ct.read_tables(output)
    for sid, spec in lines.meta["spectra"].items():
        block = lines[lines["spectrum_id"] == sid]
        assert list(block["line"]) == list(LINE_NAMES)
        ap = d["apertures"][spec["aperture_id"]]
        assert np.all(block["n_flux"] == ap["n_spax"]) and np.all(block["n_error"] == ap["n_spax"])
        assert np.all(block["n_bin"] == ap["n_bin"])
        assert set(block["flux_sha256"]) == set(block["error_sha256"]) == {ap["used_sha256"]}
        models = results[results["aperture_id"] == spec["aperture_id"]]
        assert set(models["spectrum_id"]) == {sid}
        assert set(models["method_id"]) == {"pyqz", "nebulabayes", "jy22"}
        jy, = set(models[models["method_id"] == "jy22"]["result_id"])
        match = cat.measurement(d, jy, "o_h")
        record = json.loads((work / match["manifest"]).read_text())
        raw = record["products"]["gas"]["metadata"]["integrated"][ap["region"]]
        for kind in ("raw", "corrected"):
            np.testing.assert_array_equal(raw[kind], [block[kind], block[kind + "_error"]])
        settings = GasSettings(**record["provenance"]["settings"]["gas"])
        sums = {row["line"]: (row["raw"], row["raw_error"]) for row in block}
        ebv, err, corrected = correct_lines(sums, np.asarray(np.nan), settings)
        np.testing.assert_array_equal(block["ebv"], ebv)
        np.testing.assert_array_equal(block["ebv_error"], err)
        np.testing.assert_array_equal([corrected[line] for line in LINE_NAMES],
                                      np.array([block["corrected"], block["corrected_error"]]).T)
        extra = results.meta["jy22"][jy]
        assert extra["ratios"] == raw["models"]["jy22"]["ratios"]
        assert extra["covariance"] == raw["models"]["jy22"]["covariance"]
        assert extra["covariance"][0][1] > 0
        assert match["result"]["values"]["fit_ok"] == 0 and match["result"]["values"]["valid"] == 1
        assert np.all(models[models["method_id"] == "jy22"]["input"] == "raw")
        flags = models[models["quantity"] == "flag"]
        assert dict(zip(flags["method_id"], flags["code"])) == {"pyqz": 13, "nebulabayes": 12, "jy22": 32}


@pytest.mark.parametrize("filename", ["lines.ecsv", "results.ecsv", "integrated.json", "integrated.dat"])
def test_read_rejects_changed_file(sample, tmp_path, filename):
    _, folder = sample
    other = tmp_path / "copy"
    shutil.copytree(folder, other, ignore=shutil.ignore_patterns("._*"))
    with (other / filename).open("a") as stream:
        stream.write("\n")
    with pytest.raises(ValueError):
        ct.read_tables(other)


def test_covariance_and_open_bounds_have_distinct_semantics(sample):
    _, output = sample
    _, d, lines, results = ct.read_tables(output)
    extras = results.meta["jy22"]
    key = next(iter(extras))
    spec = extras[key]
    spec["covariance"][0][1] = 0.
    with pytest.raises(ValueError):
        ct.result_table(d, lines, jy22=extras)
    with pytest.raises(ValueError):
        ct.result_table(d, lines, jy22={})
