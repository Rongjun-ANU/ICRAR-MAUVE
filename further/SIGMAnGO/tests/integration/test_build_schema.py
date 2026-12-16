"""Use a tiny inventory to exercise the same reconciliation as the IC3392 report."""

import csv
from dataclasses import replace

import pytest

from scripts.build_schema import dictionary, migration, render_csv
from sigmango.io.schema import SCHEMA_PATH, load_schema


@pytest.fixture(scope="module")
def schema():
    return load_schema()


@pytest.fixture
def example(schema):
    gas = schema.layouts["7000", "gas"]
    names = ("PRIMARY", "BIN_ID", "HA6562_FLUX_CORR", "HA6562_FLUX_CORR_HII")
    mini = replace(schema, layouts={("7000", "gas"): {k: gas[k] for k in names}})
    rows, coverage = [], []
    for i, name in enumerate(names):
        f = gas[name]
        key = dict(file_id="7000.gas_reference", index=str(i), extname=name if i else "", extver="")
        rows.append(dict(**key, kind=f.kind, dtype=f.dtype, bunit=f.unit, occurrence="1",
                         version="1", naxis="2" if i else "0", shape="1x2" if i else "",
                         bscale="", bzero="", blank="", wcs_sha256="a"*64 if i else "",
                         data_sha256="b"*64 if i else ""))
        origin = "augmented_header" if i == 0 else ("identical" if i == 1 else "derived")
        coverage.append(dict(**key, readers="paper", origin=origin,
                             upstream_file="7000.gas_bin" if i <= 1 else "",
                             upstream_index="1" if i == 1 else "", same_wcs="True", same_unit="True"))
    rows.append(dict(rows[1], file_id="7000.gas_bin"))
    return mini, rows, coverage


def test_pair_inventory_and_consumers(example):
    rows = migration(*example)
    assert [row["action"] for row in rows] == ["Keep", "Reference", "Keep", "View"]
    assert rows[0]["extname"] == "" and rows[0]["extver"] == "1"
    assert rows[1]["upstream_index"] == "1" and rows[1]["consumer"] == "paper"
    assert rows[-1]["target"] == "HA6562_FLUX_CORR"
    assert rows[-1]["selection"] == "HII"
    assert render_csv(rows) == render_csv(migration(example[0], example[1][::-1], example[2][::-1]))


@pytest.mark.parametrize("change,reason", [
    ("unit", "bunit"), ("type", "dtype"), ("kind", "kind"), ("scale", "bscale"),
    ("version", "version"), ("duplicate", "duplicate"), ("name", "unknown"),
    ("missing", "missing"), ("extra", "unexpected"), ("wrong_origin", "origin"),
    ("missing_consumer", "coverage"), ("extra_consumer", "coverage"),
    ("wrong_parent", "upstream"), ("payload", "data_sha256"), ("wcs", "wcs_sha256"),
    ("wrong_name", "coverage"), ("case_duplicate", "duplicate"), ("primary", "primary"),
])
def test_reject_incomplete_or_mislabelled_inventory(example, change, reason):
    schema, rows, coverage = example
    if change == "unit":
        rows[2]["bunit"] = "1"
    elif change == "type":
        rows[2]["dtype"] = "float32"
    elif change == "kind":
        rows[1]["kind"] = "BINTABLE"
    elif change == "scale":
        rows[2]["bscale"] = "2"
    elif change == "version":
        rows[2]["extver"] = rows[2]["version"] = coverage[2]["extver"] = "2"
    elif change == "duplicate":
        rows.append(rows[1].copy())
    elif change == "case_duplicate":
        rows[3]["extname"] = coverage[3]["extname"] = rows[2]["extname"].lower()
    elif change == "name":
        rows[2]["extname"] = coverage[2]["extname"] = "HA_MYSTERY"
    elif change == "missing":
        rows.pop(2)
    elif change == "extra":
        rows.append(dict(rows[1], file_id="9000.gas_reference"))
    elif change == "missing_consumer":
        coverage.pop()
    elif change == "extra_consumer":
        coverage.append(dict(coverage[1], index="79"))
    elif change == "wrong_origin":
        coverage[1]["origin"] = "derived"
    elif change == "wrong_parent":
        coverage[1]["upstream_file"] = "8900.gas_bin"
    elif change == "payload":
        rows[-1]["data_sha256"] = "c"*64
    elif change == "wcs":
        rows[-1]["wcs_sha256"] = "d"*64
    elif change == "wrong_name":
        coverage[1]["extname"] = "BINID"
    elif change == "primary":
        rows[0]["extname"] = coverage[0]["extname"] = "PRIMARY"
    with pytest.raises(ValueError, match=reason):
        migration(schema, rows, coverage)


def test_checked_in_dictionary_and_crosswalk(schema):
    with SCHEMA_PATH.with_name("legacy_hdus.csv").open(encoding="utf8") as handle:
        rows = list(csv.DictReader(handle))
    expected = {(run, product, key) for (run, product), fields in schema.layouts.items() for key in fields}
    for row in rows:
        run, product, name = row["run"], row["product"], row["extname"]
        expected.remove((run, product, name.upper() or "PRIMARY"))
        field = schema.resolve(run, product, name, int(row["extver"]))
        for key in ("unit", "dtype", "physical_unit", "scale", "action", "selection", "target",
                    "kind", "fill", "validity", "requires", "domain", "uncertainty", "definition"):
            assert row[key] == getattr(field, key)
        assert row["legacy_version"] == schema.legacy_version
        assert row["decision"] and row["test_id"] and row["status"]
        if row["physical_unit"] == "undeclared":
            assert row["action"] == "Reference" and row["status"] == "native unit undeclared"
        if row["action"] == "View" and row["domain"] == "spatial bin":
            assert name == f"{field.target}_{field.selection}"
    assert not expected
    doc = SCHEMA_PATH.parents[1] / "docs/data-dictionary.md"
    assert doc.read_text(encoding="utf8") == dictionary(schema, rows)
