"""Dependency tracing is tested without private products, notebooks or log values."""

import hashlib
import json

import pytest
from astropy.io import fits

from scripts.consumer_trace import Catalogue, notebook_cells
from scripts.consumer_rules import rules_for


def test_code_pinning_ignores_outputs_but_keeps_cell_positions(tmp_path):
    path = tmp_path / "demo.ipynb"
    cells = [{"cell_type": "markdown", "source": "demo"},
             {"cell_type": "code", "source": ["def example():\n", "    return 1\n"]}]
    sha = hashlib.sha256(json.dumps({"2": "".join(cells[1]["source"])}, sort_keys=True).encode()).hexdigest()
    for output in ([], [{"text": "unrelated output"}]):
        cells[1]["outputs"] = output
        path.write_text(json.dumps(dict(cells=cells)))
        assert notebook_cells(path, sha)[2].startswith("def example")
    cells[1]["source"][1] = "    return 2\n"
    path.write_text(json.dumps(dict(cells=cells)))
    with pytest.raises(ValueError, match="review"):
        notebook_cells(path, sha)


def entry(file, i, name, sha="a", **extra):
    return dict(file_id=file, index=i, extname=name, data_sha256=sha, kind="IMAGE",
                shape="2x3", bitpix=-64, bzero="", bscale="", blank="", **extra)


def test_header_primary_alias_table_and_duplicate_detection():
    f = "7000.gas_reference"
    rows = [entry(f, 0, ""), entry(f, 1, "Ha6563_FLUX"), entry(f, 2, "MASKFILE")]
    hdr = fits.Header({"CUT_SN": 3}).tostring()
    catalog = Catalogue(rows, {f: [hdr] * 3}, [dict(file_id=f, index=2, column="MASK")])
    assert catalog.resolve(f, "#0", "card", "CUT_SN")["value"] == 3
    assert catalog.resolve(f, "#0", "card", "NOISE", "20")["status"] == "default"
    assert catalog.resolve(f, "HA6562_FLUX|HA6563_FLUX")["extname"] == "Ha6563_FLUX"
    assert catalog.resolve(f, "MASKFILE|#1", "column", "MASK")["index"] == 2
    with pytest.raises(ValueError, match="column"):
        catalog.resolve(f, "MASKFILE", "column", "OTHER")
    with pytest.raises(ValueError, match="absent"):
        catalog.resolve(f, "SFR")
    rows.append(entry(f, 3, "HA6563_FLUX"))
    with pytest.raises(ValueError, match="ambiguous"):
        Catalogue(rows, {f: [hdr]*4}, []).resolve(f, "HA6563_FLUX")


def test_copy_identity_includes_matching_run_and_storage():
    rows = [entry("7000.gas_reference", 1, "BIN_ID"),
            entry("8900.gas_bin", 1, "BIN_ID"),
            entry("7000.gas_bin", 1, "BIN_ID", "b"),
            entry("7000_SFH16.mass_reference", 1, "BINID"),
            entry("7000.spatial_binning", 1, "BINID")]
    cat = Catalogue(rows, {}, [])
    assert cat.origin(rows[0]) == ("7000.gas_bin", "different")
    assert cat.origin(rows[3]) == ("7000.spatial_binning", "identical")
    rows[-1]["bzero"] = "1"
    assert cat.origin(rows[3])[1] == "different"
    assert Catalogue(rows[:2], {}, []).origin(rows[0]) == ("7000.gas_bin", "copy_only")


def test_run_assignments_and_exceptions():
    rules = list(rules_for({"7000": ["HA6562"], "8900": ["HA6562", "OII7330"]}))
    def fields(consumer, route):
        return {(r["file_id"], r["selector"]) for r in rules
                if r["consumer"] == consumer and r["route"] == route}
    for consumer in ("paper", "rs"):
        assert ("7000_SFH16.mass_reference", "LOGMASS_SURFACE_DENSITY") in fields(consumer, "mixed")
        assert ("7000.gas_reference", "BIN_ID") in fields(consumer, "mixed")
    assert ("8900.sfh_maps", "SNR_POSTFIT") in fields("rs", "8900")
    assert ("7000_SFH16.sfh_maps", "SNR_POSTFIT") in fields("mz", "mixed")
    assert ("7000.gas_reference", "OIII5006_FLUX_CORR") in fields("ke", "7000")
    assert ("8900.gas_bin", "OII7330_FLUX_ERR") in fields("gas", "8900")
    assert not any("OII7330" in x for _, x in fields("gas", "7000"))
    assert ("7000.spatial_binning", "#1") in fields("mass", "7000_SFH16")
    assert ("7000.mass_reference", "BINID|#1") in fields("ew", "7000")
    assert all(not r["file_id"].startswith("7000_SFH16.gas") for r in rules)


def test_copied_payloads_cannot_establish_header_equivalence():
    from scripts.consumer_trace import trace_hdus

    cat = Catalogue([entry("7000.gas_bin", 1, "BIN_ID", bunit="1", wcs_sha256="1", extver=""),
                     entry("7000.gas_reference", 1, "BIN_ID", bunit="", wcs_sha256="2", extver="")],
                    {}, [])
    cat.dependencies = lambda: [dict(file_id="7000.gas_reference", index=1,
                                     consumer="paper", access="image")]
    refs = {"files": {"7000.gas_reference": {"path": "gas.fits"}}}
    edges, fields = trace_hdus(cat, refs)
    assert edges[0]["origin"] == "identical"
    assert fields[1]["same_unit"] is False and fields[1]["same_wcs"] is False


def test_log_contract_reads_only_source_literals():
    from scripts.consumer_trace import log_contract

    cells = {2: 'LOG_PREFIX = "abundance prefix"\nraise AssertionError("must not execute")',
             21: 'mass_log_pattern = "mass pattern"\nsfr_log_pattern = "sfr pattern"'}
    fields = log_contract(cells)
    assert [r["match"] for r in fields] == ["abundance prefix", "mass pattern", "sfr pattern"]
    assert all("{cube}" in r["path"] for r in fields)
    with pytest.raises(ValueError, match="LOG_PREFIX"):
        log_contract({**cells, 2: "LOG_PREFIX = make_prefix()"})


def test_report_stays_private_and_cannot_overwrite(tmp_path):
    from scripts.consumer_trace import output_directory, write_trace

    workspace = tmp_path / "data"
    with pytest.raises(ValueError):
        output_directory(workspace, workspace / "ngist" / "bad")
    out = workspace / "references" / "consumers" / "demo"
    assert output_directory(workspace, out) == out
    write_trace(out, {"scope": "test"}, {"dependencies": [{"file_id": "a"}]})
    assert "dependencies.csv" in (out / "SHA256SUMS").read_text()
    with pytest.raises(FileExistsError):
        write_trace(out, {}, {})
