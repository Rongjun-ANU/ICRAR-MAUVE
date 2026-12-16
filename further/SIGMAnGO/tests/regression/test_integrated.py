"""Verify integrated strong lines against the pinned total block and private catalogue."""

import os
from pathlib import Path

import numpy as np
import pytest

from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from scripts import catalogue_schema as cat
from scripts import catalogue_tables as ct
from scripts import check_integrated as check
from scripts import integrated as it
from scripts import strong_line_reference as ref


@pytest.mark.parametrize("pixel", [
    (100, 70, 286, 6, 35, 35), (100, 70, 286, 80, 32, 31),
    (100, 10, 301, 1, 3, 7), (100, 10, 215, 40, 12, 12),
    (100, 150, 480, 300, 40, 50), (100, 200, 577, 250, 2, 5),
])
def test_pinned_original_total(pixel):
    raw = {k: (np.array([[v]], float), np.ones((1, 1))) for k, v in zip(LINE_NAMES, pixel, strict=True)}
    spec = it.summed_spectrum(raw)
    proof = ref.compare(raw, spec, it.strong_lines(spec))
    assert proof["finite"] + proof["missing"] == 14
    assert proof["max_abundance_delta"] < 1.e-13


def test_reject_substituted_value_and_missing_log_method():
    raw = {k: (np.array([[v]], float), np.ones((1, 1)))
           for k, v in zip(LINE_NAMES, (100, 70, 286, 80, 32, 31), strict=True)}
    spec = it.summed_spectrum(raw)
    fits = it.strong_lines(spec)
    fits["D16"]["values"]["o_h"] += .001
    with pytest.raises(ValueError):
        ref.compare(raw, spec, fits)
    with pytest.raises(ValueError):
        ref.compare_log("", fits)


def test_existing_destination_is_protected(tmp_path):
    with pytest.raises(FileExistsError):
        check.rehearse(tmp_path / "absent", tmp_path)


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    if not (env := os.getenv("SIGMANGO_REGRESSION_ROOT")):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT for the P6.4 example")
    root = Path(env)
    out = tmp_path_factory.mktemp("total") / "saved"
    report = check.rehearse(root, out)
    return root / "work", out, report


def test_display_and_parent_integrity(sample):
    work, out, report = sample
    old, parent, before, _ = ct.read_tables(work / check.PARENT)
    display, d, lines, results = ct.read_tables(out)
    assert display.colnames == old.colnames and len(display) == len(old) == 5
    for col in display.colnames:
        if col == "OH_M13":
            continue
        np.testing.assert_array_equal(np.ma.getmaskarray(display[col]), np.ma.getmaskarray(old[col]))
        use = ~np.ma.getmaskarray(old[col])
        np.testing.assert_array_equal(display[col][use], old[col][use])
    assert list(display["galaxy"][-2:]) == ["NGC4567", "NGC4568"]
    assert display["OH_M13"].mask.tolist() == [False, False, False, True, True]
    assert len(lines) == len(before) + 12 and len(results) == 185
    assert len(d["results"]) == 55 and len(d["apertures"]) == 21
    assert report["scalars"] == 259
    for key in ("runs", "galaxies", "inputs"):
        assert d[key] == parent[key]
    for key in ("apertures", "recipes", "results"):
        assert {k: d[key][k] for k in parent[key]} == parent[key]
    for sid, entry in before.meta["spectra"].items():
        assert entry == lines.meta["spectra"][sid]
    assert fingerprint(ct.decode(results)) == fingerprint({k: v["values"] for k, v in d["results"].items()})
    assert all(digest(check.CHECKOUT / path) == sha for path, sha in report["sources"].items())


def test_links_recipe_and_legacy_log(sample):
    work, out, report = sample
    display, d, lines, results = ct.read_tables(out)
    links = [cat.resolve(d, row, "OH_M13") for row in display[:3]]
    assert links[0]["result_id"] == links[1]["result_id"] != links[2]["result_id"]
    for row, link in zip(display[:3], links, strict=True):
        ap = link["aperture"]
        assert ap["region"] == "total" and ap["support"] == "per_line"
        assert ap["n_selected"] == np.prod(ap["shape"])
        assert link["recipe"]["name"] == "M13-1"
        assert digest(work / link["manifest"]) == link["run"]["manifest_sha256"]
        assert row["OH_M13"] == round(link["value"], 4) and row["OH_M13"] != link["value"]
        aid = link["result"]["aperture_id"]
        block = results[results["aperture_id"] == aid]
        assert len(set(block["method_id"])) == 14 and set(block["input"]) == {"corrected"}
        sid, = set(block["spectrum_id"])
        assert list(lines["line"][lines["spectrum_id"] == sid]) == list(LINE_NAMES)
        combo, = set(block["result_id"][block["method_id"] == "Combined-C20"])
        rec = d["results"][combo]
        recipe = d["recipes"][rec["recipe_id"]]
        assert recipe["settings"]["c20"]["o3s2_denominator"] == "HB4861"
        weights = rec["diagnostics"]["weights"]
        assert len(weights) == rec["values"]["n_methods"] > 1
        for k, w in weights.items():
            part = d["results"][k]
            assert part["aperture_id"] == aid and w == pytest.approx(1/part["values"]["o_h_err"]**2)
    assert report["comparisons"]["G7000"]["log"]["finite"] == 14
    assert report["comparisons"]["G8900"]["log"] is None
    assert links[0]["value"] == pytest.approx(8.526985977142182, abs=1.e-13)


@pytest.mark.parametrize("state", ["partial", "invalid_balmer", "empty"])
def test_total_missing_values_survive_detail_tables(state):
    from sigmango.config import GasSettings

    raw = {k: (np.array([[v, v]], float), np.ones((1, 2)))
           for k, v in zip(LINE_NAMES, (100, 70, 286, 80, 32, 31), strict=True)}
    if state == "partial":
        raw["OIII5006"][0][0, 0] = np.nan
        raw["NII6583"][1][:] = np.nan
    elif state == "invalid_balmer":
        raw["HA6562"][0][:] = 0.
    else:
        for flux, error in raw.values():
            flux[:] = error[:] = np.nan
    d = dict(runs={"G": dict(cube="IC3392", role="gas", run_id=fingerprint("run"))},
             results={}, apertures={}, recipes={})
    source = dict(native_sha256=fingerprint("native"), location="fixture", available=list(LINE_NAMES))
    spec = it.summed_spectrum(raw)
    aid, record = check.add_total(d, "G", np.array([[0., 0.]]), GasSettings(),
                                  source, spec, it.strong_lines(spec))
    lines = ct.line_table(d, {aid: record})
    results = ct.result_table(d, lines)
    assert ct.decode(results) == {k: r["values"] for k, r in d["results"].items()}
    if state == "partial":
        o, = lines[lines["line"] == "OIII5006"]
        assert (o["n_flux"], o["n_error"], o["n_both"], o["n_error_bin"]) == (1, 2, 1, 1)
        assert o["error_state"] == "partial"
        n, = lines[lines["line"] == "NII6583"]
        assert np.ma.is_masked(n["raw_error"]) and np.ma.is_masked(n["corrected_error"])
        assert set(results["state"][results["method_id"] == "N2-C20"]) == {"no_error"}
    else:
        assert set(lines["correction_state"]) == {state}
        assert results["value"].count() == 0
        assert set(results["state"][results["quantity"] == "o_h"]) == {state}


def test_branch_and_range_controls_against_frozen_scalar_calculation():
    """Exercise both D16 extremes, range rejections and failed C20 inversions."""
    rng = np.random.default_rng(64)
    finite = missing = 0
    for _ in range(256):
        values = 10.**rng.uniform(-.9, 3.2, 6)
        values[0], values[2] = 100., rng.uniform(180., 680.)
        raw = {k: (np.array([[v]]), np.array([[rng.uniform(.001, 3.)]]))
               for k, v in zip(LINE_NAMES, values, strict=True)}
        spec = it.summed_spectrum(raw)
        proof = ref.compare(raw, spec, it.strong_lines(spec))
        finite += proof["finite"]
        missing += proof["missing"]
    assert (finite, missing) == (2412, 1172)
