"""Reference pairing rules tested without any MAUVE files or processing logs."""

import csv
import hashlib
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import fits

from scripts.inventory import expected_slots
from scripts.reference_pairs import (
    build_pairs, check_ew_sources, check_weights, config_digest, gas_evidence,
    mean_per_bin, processing_records, record_status, write_pairs,
)


@pytest.fixture
def rows():
    result = []
    for slot in expected_slots("DEMO_1"):
        path = (slot.directory / slot.default_name).as_posix()
        result.append(dict(cube="DEMO_1", run=slot.run, variant=slot.variant,
                           role=slot.role, keyword="", path=path, status="ok",
                           sha256=hashlib.sha256(path.encode()).hexdigest(), bytes=128))
    return result


def row(rows, run, role, variant="regular"):
    return next(r for r in rows if (r["run"], r["role"], r["variant"]) == (run, role, variant))


def test_exact_branches_and_shared_inputs(rows):
    graph = build_pairs("DEMO_1", rows)
    pairs = {p["id"]: p for p in graph["pairs"]}
    assert len(pairs) == 7 == len({p["target"] for p in pairs.values()})
    assert len([f for f in graph["files"].values() if f["role"] == "observed_cube"]) == 1
    assert list(k for k in pairs if k.startswith("7000_SFH16.")) == ["7000_SFH16.mass"]
    refit = pairs["7000_SFH16.mass"]
    assert refit["run_record"] == "7000_SFH16.run_log"
    assert refit["inputs"] == {
        "observed_cube": "shared.observed_cube", "spatial_binning": "7000.spatial_binning",
        "config": "7000_SFH16.config", "sfh_maps": "7000_SFH16.sfh_maps",
        "sfh_weights": "7000_SFH16.sfh_weights",
    }
    for run in ("7000", "8900"):
        mass, gas, ew = [pairs[run + "." + k] for k in ("mass", "gas", "ew")]
        assert mass["inputs"]["observed_cube"] == "shared.observed_cube"
        assert gas["inputs"] == dict(gas_bin=run+".gas_bin", mass_reference=mass["target"],
                                     mask=run+".mask")
        assert ew["inputs"] == dict(mass_reference=mass["target"], gas_reference=gas["target"],
                                    continuum=run+".continuum")
    assert graph == build_pairs("DEMO_1", list(reversed(rows)))


@pytest.mark.parametrize("role", ["mass_reference", "gas_reference", "continuum", "config"])
def test_swapped_regular_sources_fail_even_with_same_basename(rows, role):
    one, two = (row(rows, r, role) for r in ("7000", "8900"))
    assert Path(one["path"]).name == Path(two["path"]).name
    one["path"], two["path"] = two["path"], one["path"]
    with pytest.raises(ValueError):
        build_pairs("DEMO_1", rows)


@pytest.mark.parametrize("role", ["sfh_weights", "sfh_maps", "config", "mass_reference"])
def test_refit_cannot_borrow_regular_files(rows, role):
    row(rows, "7000", role, "SFH16")["path"] = row(rows, "7000", role)["path"]
    with pytest.raises(ValueError):
        build_pairs("DEMO_1", rows)


@pytest.mark.parametrize("fault", ["missing", "ambiguous", "duplicate", "different_cube", "keyword"])
def test_incomplete_selection_fails(rows, fault):
    item = row(rows, "7000", "gas_bin")
    if fault == "missing":
        rows.remove(item)
    elif fault == "duplicate":
        rows.append(item.copy())
    elif fault == "different_cube":
        item["cube"] = "DEMO_2"
    elif fault == "keyword":
        item["keyword"] = "rerun"
    else:
        item["status"] = fault
    with pytest.raises(ValueError):
        build_pairs("DEMO_1", rows)


def test_wrong_weights_and_wrapped_config_hash():
    cfg = dict(METHOD="ppxf", LMIN=4800, LMAX=7000, MDEG=16, NORM_TEMP="LIGHT",
               TEMPLATE_SET="miles", LIBRARY="sample/", LSF_TEMP="lsf_MILES")
    check_weights(cfg, {**cfg, "LIBRARY": "sample"})
    with pytest.raises(ValueError, match="MDEG"):
        check_weights(cfg, {**cfg, "MDEG": 12})
    h = fits.Header()
    h.add_history("ML_R config_sha256=" + "a"*51)
    h.add_history("b"*13)
    assert config_digest(h) == "a"*51 + "b"*13
    h.add_history("ML_R config_sha256=" + "d"*51)
    h.add_history("b"*13)
    with pytest.raises(ValueError):
        config_digest(h)


def test_ew_rejects_raw_gas_or_refit_photometry():
    files = {"BINFILE": "mass.fits", "GASFILE": "gas_further.fits", "CNTFILE": "cont.fits"}
    header = dict(files, GALAXY="DEMO_1", ZFILE="new_redshifts", RSRC="magnitude_r_uncorrected",
                  HA_SRC="HA6562_FLUX", VELSRC="HA6562_VEL", CNTSRC="DATA", BINMODE=True)
    check_ew_sources(header, "DEMO_1", files)
    for key, wrong in [("GASFILE", "raw.fits"), ("BINFILE", "mass_SFH16.fits"),
                       ("RSRC", "FLUX_R_corr")]:
        with pytest.raises(ValueError, match=key):
            check_ew_sources({**header, key: wrong}, "DEMO_1", files)


def test_finite_bin_means_preserve_invalid_footprint():
    bins = np.array([[0, 0, -1], [1, 1, np.nan]])
    values = np.array([[1, 3, 100], [4, np.nan, 5]])
    result = mean_per_bin(bins, values)
    np.testing.assert_equal(result, [[2, 2, np.nan], [4, 4, np.nan]])
    with pytest.raises(ValueError):
        mean_per_bin(np.array([[0.25, 1]]), np.array([[2, 4]]))


def test_processing_record_status_uses_presence_only(tmp_path):
    path = tmp_path / "candidate.log"
    assert record_status(None) == "not_checked"
    assert record_status(path) == "absent"
    path.touch()
    assert record_status(path) == "empty"
    path.write_bytes(b"\xff\xfe")
    assert record_status(path) == "present_unverified"


def test_graph_and_processing_records_read_back(tmp_path, rows):
    graph = build_pairs("DEMO_1", rows)
    candidate = tmp_path / "v3tk_v7.6.8_7000/mass_logs/DEMO_1.log"
    candidate.parent.mkdir(parents=True)
    candidate.write_bytes(b"opaque")
    logs = processing_records(graph, tmp_path, tmp_path)
    assert [r["pair"] for r in logs if r["legacy"] == "present_unverified"] == ["7000.mass"]
    assert {r["external"] for r in logs} == {"absent"}
    out = tmp_path / "out"
    write_pairs(graph, logs, out)
    assert yaml.safe_load((out / "pairings.yaml").read_text()) == graph
    with (out / "dependencies.csv").open() as f:
        edges = list(csv.DictReader(f))
    assert len(edges) == 27 and len({r["input_id"] for r in edges}) == 22
    with (out / "processing_records.csv").open() as f:
        assert list(csv.DictReader(f)) == logs
    for line in (out / "SHA256SUMS").read_text().splitlines():
        expected, path = line.split("  ")
        assert hashlib.sha256((out / path).read_bytes()).hexdigest() == expected
    with pytest.raises(FileExistsError):
        write_pairs(graph, logs, out)


def test_gas_uses_bin_maps_and_inherited_measurements(tmp_path):
    inputs = {role: tmp_path / (role + ".fits") for role in ("mass_reference", "gas_bin", "mask")}
    target = tmp_path / "gas_reference.fits"
    data = np.arange(6, dtype=float).reshape(2, 3)
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(data, name="BINID")]).writeto(inputs["mass_reference"])
    mask = fits.Column(name="MASK", format="J", array=np.zeros(data.size))
    table = fits.BinTableHDU.from_columns([mask], name="MASKFILE")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(inputs["mask"])
    keys = ("BIN_ID", "HA6562_FLUX", "HA6562_FLUX_ERR", "HA6562_VEL")
    gas = fits.HDUList([fits.PrimaryHDU()] + [fits.ImageHDU(data.copy(), name=k) for k in keys])
    gas.writeto(inputs["gas_bin"])
    gas.writeto(target)
    assert gas_evidence(inputs, target)["copied_fields_equal"] == list(keys)
    gas["HA6562_VEL"].data[0, 0] += 1
    gas.writeto(target, overwrite=True)
    with pytest.raises(ValueError, match="HA6562_VEL"):
        gas_evidence(inputs, target)
