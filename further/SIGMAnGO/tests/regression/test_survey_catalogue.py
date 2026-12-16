"""Read the saved local P6 catalogue and check independent integrated controls."""

from collections import Counter
import json
import os
from pathlib import Path
from textwrap import dedent

import numpy as np
import pytest

from sigmango.io.inputs import CHECKOUT, SII_LOOKUP
from sigmango.io.provenance import digest
from scripts import build_catalogue as build
from scripts import catalogue_schema as cat
from scripts import catalogue_tables as ct
from scripts import survey_catalogue as survey
from scripts import strong_line_reference as ref
from scripts.check_mzr_catalogue import NAME


@pytest.fixture(scope="module")
def saved():
    root = os.environ.get("SIGMANGO_REGRESSION_ROOT")
    if not root:
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT for the private P6 catalogue")
    work = Path(root) / "work"
    folder = work / "builds" / survey.BUILD
    report = json.loads((folder / "report.json").read_text())
    table, d, lines, results = ct.read_tables(folder)
    return work, folder, report, table, d, lines, results


def test_run_and_source_resolution(saved):
    work, folder, report, table, d, lines, results = saved
    props, sources = survey.properties()
    assert (props, sources) == (d["galaxies"], d["inputs"])
    assert report["manifests"] == build.manifests(work, folder, d)
    assert report["mzr"]["index_sha256"] == digest(folder / "integrated.json")
    assert all(d["producer"][k] == x for k, x in build.provenance().items())
    assert report["sizes"] == dict(galaxies=len(props), archive_cubes=len(d["archive"]), runs=len(d["runs"]),
                                    rows=len(table), apertures=len(d["apertures"]), spectra=len(lines.meta["spectra"]),
                                    lines=len(lines), groups=len(d["results"]), results=len(results))
    _, parent = cat.read(work / build.PARENT)
    assert all(parent["results"][k] == d["results"][k] for k in parent["results"])
    inherited = set()
    for row in table:
        galaxy = row["galaxy"]
        if str(row["gas_run"]).startswith("A"):
            assert galaxy not in inherited
            inherited.add(galaxy)
            assert d["runs"][row["stellar_run"]]["variant"] == "SFH16"
            assert np.ma.is_masked(row["ew_run"])
        for name in cat.FIELDS:
            detail = cat.resolve(d, row, name)
            assert detail["manifest"] in report["manifests"]
            assert detail["aperture"]["component"] == galaxy
            assert detail["run"]["cube"] == row["cube"]
        for name in cat.PROPS:
            assert cat.resolve(d, row, name)["value"] == props[galaxy][name]
    assert inherited == props.keys()
    assert len(table) == len(props) + 3 and len(table.colnames) == 19
    assert len(list(folder.rglob("*.fits*"))) == 0


def test_shared_cube_independent_apertures_and_extensive_sums(saved):
    _, _, report, table, d, _, _ = saved
    pair = table[table["cube"] == survey.PAIR]
    assert set(pair["galaxy"]) == cat.PAIR["members"].keys()
    assert len(set(pair["gas_run"])) == len(set(pair["stellar_run"])) == 1
    assert len(set(pair["z"])) == 2
    assert all(len({cat.resolve(d, row, field)["result_id"] for row in pair}) == 2 for field in cat.FIELDS)
    build.verify_pair(d, report["archive"])
    audit = report["archive"][survey.PAIR]
    part = audit["partition"]
    assert part["sha256"] == digest(CHECKOUT.parent / cat.PAIR["filename"]) == cat.PAIR["sha256"]
    assert part["overlaps"] == part["cross_member_bins"] == 0
    assert sum(part["pixels"].values()) == np.prod(part["shape"])
    assert min(part["pixels"].values()) > 0
    for area in audit["additivity"].values():
        for field in area.values():
            contributors = [v for k, v in field.items() if k != "whole"]
            assert sum(v["n"] for v in contributors) == field["whole"]["n"]
            assert sum(v["value"] or 0. for v in contributors) == pytest.approx(field["whole"]["value"], rel=1.e-12)
    for name in cat.PAIR["members"]:
        for region in ("total", "SF", "HII"):
            values = audit[name][region]["legacy"]
            assert values["O3N2-M13"]["o_h"] != audit["whole"][region]["legacy"]["O3N2-M13"]["o_h"]
        for row in pair:
            if row["galaxy"] == name:
                assert cat.resolve(d, row, "logMstar")["value"] == audit[name]["stellar"]["log_mstar"]
    for ap in d["apertures"].values():
        if ap["segment"]:
            assert ap["component"] in {*cat.PAIR["members"], "mixed", "outside"}
            assert ap["segment"]["hdu"] == 0


def test_coverage_states_and_model_quality(saved):
    _, _, report, _, d, lines, results = saved
    runs = {r["run_id"]: r for r in d["runs"].values()}
    ids = set()
    for aid, a in d["apertures"].items():
        r = runs[a["run_id"]]
        assert a["area_kpc2"] == a["n_spax"] * r["area_kpc2"]
        if a["support"] == "common6":
            ids.add(aid)
            q = lines[lines["aperture_id"] == aid]
            assert len(q) == 6 and set(q["n_both"]) == {a["n_spax"]}
    counts = Counter()
    for result in d["results"].values():
        aid, method, values = (result[k] for k in ("aperture_id", "method_id", "values"))
        ap = d["apertures"][aid]
        if not ap["n_spax"]:
            assert all(v is None for v in values.values())
        assert method != "BR24_DIRECT"
        if method == "NII_OII7325":
            assert ap["run_id"] == d["runs"]["G8900"]["run_id"]
        if method in ("pyqz", "nebulabayes", "jy22"):
            counts[aid] += 1
            if method == "jy22":
                assert values["valid"] == 1 and values["fit_ok"] == 0
            if method == "pyqz" and values["flag"] == 8:
                assert values["o_h"] is None and result["diagnostics"]["status"] == "off_grid"
    assert counts == {k: 3 for k in ids}
    assert "empty" in results["state"] and "off_grid" in results["state"]
    assert len(ids) == 2 * (len(d["archive"]) + 2) + 4
    for run in report["native"].values():
        for a in run.values():
            assert a["pixels"] > a["bins"] and a["max_covariance_delta"] < 1.e-20
            assert a["correlated_error"]["HA6562"] > a["formal_error"]["HA6562"]


def test_archive_and_notebook_checks(saved):
    _, _, report, _, d, _, _ = saved
    n = len(d["archive"])
    counts = report["logs"]["counts"]
    assert counts["model_and_heading_fields"] == 49 * n * 2
    assert counts["strong_finite"] + counts["strong_missing"] == 14 * n * 3
    assert counts["luminosity"] == 2*n and counts["sfr_pairs"] == 3*n
    assert counts["stellar"] == 4*n and counts["plasma_methods"] == 6*n
    assert report["logs"]["max_abs_strong_dex"] <= 1.e-13
    mzr = report["mzr"]
    assert mzr["notebook_sha256"] == digest(CHECKOUT.parent / NAME)
    assert mzr["strict"]["statuses"] == {"OK": len(d["galaxies"])}
    assert all(abs(v["log_precision_delta"]) < 1.e-12 for v in mzr["fits"].values())
    assert 0 < mzr["differences"]["logged_galaxies.log_sfr"]["max_abs"] <= .005
    assert mzr["differences"]["logged_galaxies.log_mstar"]["max_abs"] == 0
    for key in ("galaxies", "snr_abundances"):
        assert mzr["differences"][key+".oxygen_abundance"]["max_abs"] < 1.e-12


def test_native_integrated_plasma_against_original_scalars(saved):
    """Evaluate the pinned scalar functions at the saved sums, including the 8900-only oxygen branch."""
    import pyneb

    _, _, _, _, d, lines, _ = saved
    path = CHECKOUT / "SFR+Z.py"
    assert digest(path) == ref.DRIVER
    original = path.read_text().splitlines(keepends=True)
    with np.load(CHECKOUT / SII_LOOKUP, allow_pickle=False) as table:
        grid = table["density_grid"], table["selected_ratio_grid"]
    atom = pyneb.Atom("S", 2)
    scope = dict(np=np, cut=3., noise=20., PYNEB_S2=atom, PYNEB_N2=pyneb.Atom("N", 2),
                 PYNEB_O2=pyneb.Atom("O", 2), PYNEB_O3=pyneb.Atom("O", 3),
                 load_or_create_sii_density_lookup=lambda *args, **kwargs: grid, R_int=2.86,
                 sii_low_density_ratio=atom.getLowDensRatio(wave1=6716, wave2=6731))
    exec(ref._blocks()[0], scope)
    for first, last in ((1624, 1721), (1885, 2106), (4890, 5273)):
        exec(dedent("".join(original[first-1:last])), scope)

    controls = {
        "NE_SII": ("compute_integrated_density", "ne_sii"),
        "TE_NII": ("compute_integrated_nii_te", "te_nii"),
        "NII_K25": ("compute_integrated_k25", "o_h"),
        "NII_OII7325": ("compute_integrated_oxygen", "o_h"),
    }
    checked = Counter()
    for result in d["results"].values():
        method, aid = result["method_id"], result["aperture_id"]
        if method not in controls or d["apertures"][aid]["run_id"] not in {
                d["runs"][a]["run_id"] for a in ("G7000", "G8900")}:
            continue
        function, key = controls[method]
        spectrum = lines[lines["aperture_id"] == aid]
        scope["INTEGRATED_TE_LINE_K"] = {row["line"]: float(row["k_lambda"]) for row in spectrum}
        for row in spectrum:
            for suffix, field in (("_FLUX", "raw"), ("_FLUX_ERR", "raw_error")):
                scope[row["line"]+suffix] = np.asarray([[row[field]]], float)
            scope["k_"+row["line"]] = row["k_lambda"]
        params = {"use_measured_siii": False} if method == "NII_OII7325" else {}
        if d["recipes"][result["recipe_id"]]["name"] == "MAUVE-OII-4-1":
            start = next(i for i, s in enumerate(original) if s.startswith("    def compute_integrated_oxygen("))
            end = next(i for i, s in enumerate(original) if s.startswith("    def compute_integrated_k25("))
            source = dedent("".join(original[start:end]))
            corrected = source.replace("L(7318)+L(7319)+L(7329)+L(7330)",
                                       "L(7318.92)+L(7319.99)+L(7329.67)+L(7330.73)")
            assert corrected != source
            exec(corrected, scope)
            expected = scope[function](np.ones((1, 1), bool), **params)
            exec(source, scope)
        else:
            expected = scope[function](np.ones((1, 1), bool), **params)
        for field, attribute in ((key, "value"), (key+"_err", "err")):
            got = result["values"][field]
            if np.isfinite(expected[attribute]):
                assert got == pytest.approx(expected[attribute], rel=1.e-13, abs=0.)
            else:
                assert got is None
        checked[method] += 1
    assert checked == {k: 4 for k in controls}
