"""D10 catalogue keys, with no dependency on the MAUVE archive."""

from copy import deepcopy

import numpy as np
import pytest
from astropy.table import Table

from scripts import catalogue_schema as cat
from sigmango.io.provenance import fingerprint

PAIR = "NGC4567_8"
BINS = np.array([[0., 0., 1.], [2., 2., np.nan]])
LABELS = np.array([[1., 1., 0.], [2., 2., np.nan]])
SEGMENT = (LABELS, fingerprint("primary"))
PROPS = dict(z=-.000052, wiki_logMstar=10., wiki_logSFR=0., wiki_logMHI=9., wiki_logMH2=None,
             wiki_DMS=-.5, wiki_vel=-16, wiki_class=2.)
FILES = {name: fingerprint(name) for name in ("mauve_master_wiki.fits", "mauve_master_wiki_newclass.fits",
                                              "new_redshifts")}


@pytest.fixture(autouse=True)
def synthetic_segmentation(monkeypatch):
    monkeypatch.setitem(cat.PAIR, "sha256", SEGMENT[1])


def manifest(cube=PAIR, band="7000", variant="regular", build="trial", keyword=""):
    run = dict(cube=cube, band=band, variant=variant, keyword=keyword)
    inputs = {k: {"sha256": fingerprint(k)} for k in ("config", "spatial_binning", "mask")}
    if variant == "SFH16":
        inputs["binning_config"] = inputs.pop("config")
        inputs["config"] = {"sha256": fingerprint("refit")}
        del inputs["mask"]
    products = {family: dict(sha256=fingerprint([family, run]), metadata={
        "geometry": {"area_kpc2": .001, "inclination_factor": 1.0}, "projected_only": True})
                for family in ("stellar", "gas", "ewha")}
    settings = {k: {"inclination_deg": None} for k in products}
    return dict(profile="FRESH-1", status="complete", products=products,
                provenance=dict(run=run, build=build, inputs=inputs, settings=settings))


def register(d, alias, role, doc):
    cat.register_run(d, alias, role, doc, fingerprint(doc))


def pair():
    d = cat.create(FILES, {"NGC4567": PROPS, "NGC4568": dict(PROPS, z=.007446)})
    register(d, "S7", "stellar", manifest())
    register(d, "G7", "gas", manifest(build="new"))
    register(d, "E7", "ewha", manifest(build="new"))
    for galaxy, label in (("NGC4567", 1), ("NGC4568", 2)):
        sel = LABELS == label
        ap = cat.aperture(d, "S7", galaxy, "total", "mass", BINS, sel, sel, segment=SEGMENT)
        cat.result(d, ap, "stellar", "R-1", {"log_mstar": 9.123456789012345 + label},
                   source="LOGMSTAR")
        for region in ("total", "HII", "SF"):
            ap = cat.aperture(d, "G7", galaxy, region, "rate", BINS, sel, sel, segment=SEGMENT)
            cat.result(d, ap, "halpha", "HA-1", {"log_sfr": -.31234567890123}, source="SFR_HA")
        cat.observe(d, galaxy, "7000", "S7", "G7", "E7")
    return d


def test_reordered_preview_and_exact_resolution(tmp_path):
    d = pair()
    cat.write(d, tmp_path)
    table, saved = cat.read(tmp_path)
    assert saved == d
    assert list(table["galaxy"]) == ["NGC4567", "NGC4568"]
    assert set(table["cube"]) == {PAIR}
    assert table["logMstar"][0] == 10.1235
    assert table["OH_M13"].mask.all() and table["wiki_logMH2"].mask.all()
    assert table["wiki_logSFR"][0] == 0.0
    assert "sha256" not in " ".join(table.colnames)
    cat.validate(saved, table[::-1])
    match = cat.resolve(saved, table[0], "logMstar")
    assert match["value"] == 10.123456789012345
    assert match["run"]["build"] == "trial"
    assert match["aperture"]["segment"] == dict(label=1, hdu=0, sha256=SEGMENT[1])
    assert match["aperture"]["n_bin"] == 1 and match["aperture"]["n_spax"] == 2
    assert cat.resolve(saved, table[1], "z")["value"] == .007446
    assert cat.resolve(saved, table[0], "wiki_logMstar")["sources"] == {
        k: v for k, v in FILES.items() if k.endswith(".fits")}
    assert cat.resolve(saved, table[1], "OH_M13")["value"] is None
    with pytest.raises(FileExistsError):
        cat.write(d, tmp_path)


def test_unavailable_products_never_use_wiki_or_cube_as_substitute(tmp_path):
    d = cat.create(FILES, {"NGC4567": PROPS, "NGC4568": PROPS})
    for galaxy in d["galaxies"]:
        cat.observe(d, galaxy, "7000", None, None, None)
    cat.write(d, tmp_path)
    table, saved = cat.read(tmp_path)
    assert table["logMstar"].mask.all() and np.all(table["wiki_logMstar"] == 10.)
    assert cat.resolve(saved, table[0], "logMstar")["reason"] == "no run"
    with pytest.raises(ValueError):
        cat.observe(d, PAIR, "7000", None, None, None)


def test_only_physical_component_results_reach_cells():
    d = pair()
    select = np.isfinite(LABELS)
    whole = cat.aperture(d, "S7", "whole", "total", "mass", BINS, select, select)
    outside = cat.result(d, whole, "stellar", "R-1", {"log_mstar": 10.123456789012345}, source="LOGMSTAR")
    cat.validate(d)
    a, b = list(d["observations"].values())
    for wrong in (b["links"]["logMstar"], outside, "dangling", a["links"]["logSFR"]):
        corrupt = deepcopy(d)
        next(iter(corrupt["observations"].values()))["links"]["logMstar"] = wrong
        with pytest.raises(ValueError):
            cat.validate(corrupt)
    a["links"]["logSFR_SF"] = a["links"]["logSFR_HII"]
    with pytest.raises(ValueError):
        cat.validate(d)


def test_distinct_fit_identity_and_shared_gas():
    d = pair()
    register(d, "S16", "stellar", manifest(variant="SFH16"))
    assert d["runs"]["S16"]["mask_sha256"] is None
    cat.observe(d, "NGC4567", "7000", "S16", "G7", "E7")
    reg, _, refit = d["observations"].values()
    assert reg["links"]["logSFR"] == refit["links"]["logSFR"]
    assert not refit["links"]["logMstar"]
    with pytest.raises(ValueError):
        cat.observe(d, "NGC4567", "7000", "S16", "G7", "E7")
    with pytest.raises(ValueError):
        register(d, "bad", "gas", manifest(variant="SFH16"))
    register(d, "G89", "gas", manifest(band="8900"))
    with pytest.raises(ValueError):
        cat.observe(d, "NGC4567", "7000", "S16", "G89", None)
    bad = manifest()
    bad["provenance"]["inputs"]["spatial_binning"]["sha256"] = fingerprint("other")
    register(d, "bad", "gas", bad)
    with pytest.raises(ValueError):
        cat.observe(d, "NGC4567", "7000", "S16", "bad", None)


def test_footprint_identity_and_missing_inclination():
    d = pair()
    assert d["runs"]["G7"]["inclination"] == {"mode": "projected", "degrees": None, "factor": 1.0}
    sel = LABELS == 1
    def make(use):
        return cat.aperture(d, "G7", "NGC4567", "HII", "common6", BINS, sel, use, segment=SEGMENT)
    one, other = make(sel & (np.indices(BINS.shape)[1] == 0)), make(sel & (np.indices(BINS.shape)[1] == 1))
    assert one != other
    assert d["apertures"][one]["n_selected"] == 2
    assert d["apertures"][one]["n_spax"] == d["apertures"][one]["n_bin"] == 1
    with pytest.raises(ValueError):
        make(LABELS == 2)
    with pytest.raises(ValueError):
        cat.aperture(d, "G7", "NGC4568", "SF", "common6", BINS, sel, sel, segment=SEGMENT)
    with pytest.raises(ValueError):
        cat.aperture(d, "G7", "NGC4567", "SF", "common6", BINS, sel, sel)
    with pytest.raises(ValueError):
        cat.aperture(d, "G7", PAIR, "SF", "common6", BINS, sel, sel)


def test_duplicate_result_and_distinct_recipes():
    d = pair()
    ref = next(iter(d["observations"].values()))["links"]["logMstar"]
    ap = d["results"][ref]["aperture_id"]
    with pytest.raises(ValueError):
        cat.result(d, ap, "stellar", "R-1", {"log_mstar": 11.}, source="LOGMSTAR")
    alternate = cat.result(d, ap, "stellar", "R-test", {"log_mstar": 10.123456789012345}, source="LOGMSTAR")
    assert alternate != ref
    cat.validate(d)
    next(iter(d["observations"].values()))["links"]["logMstar"] = alternate
    with pytest.raises(ValueError):
        cat.validate(d)


def test_reject_substitutions_and_corruption(tmp_path):
    d = pair()
    cat.write(d, tmp_path)
    table, _ = cat.read(tmp_path)
    table["logMstar"][0] = 10.
    with pytest.raises(ValueError):
        cat.validate(d, table)
    d["runs"]["G7"]["manifest_sha256"] = fingerprint("different build")
    with pytest.raises(ValueError):
        cat.validate(d)
    p = tmp_path / "integrated.json"
    p.write_text(p.read_text() + " ")
    with pytest.raises(ValueError):
        cat.read(tmp_path)


def test_column_alignment_and_hidden_result_resolution(tmp_path):
    d = pair()
    sel = LABELS == 1
    ap = cat.aperture(d, "G7", "NGC4567", "SF", "common6", BINS, sel, sel, segment=SEGMENT)
    key = cat.result(d, ap, "nebulabayes", "NB-1", {"log_pk_ci68_low": "-inf", "flag": 12},
                     source="products.gas.metadata.integrated.SF.models.nebulabayes.results")
    cat.write(d, tmp_path)
    table, saved = cat.read(tmp_path)
    lines = [s for s in (tmp_path / "integrated.dat").read_text().splitlines() if not s.startswith("#")]
    assert len({s.index("7000") for s in lines[1:]} | {lines[0].index("band")}) == 1
    assert all(s[lines[0].index("logMstar"):].startswith(str(v))
               for s, v in zip(lines[1:], table["logMstar"], strict=True))
    full = cat.measurement(saved, key, "log_pk_ci68_low")
    assert full["value"] == "-inf"
    assert full["manifest"] == "builds/new/v3tk_v7.6.8_7000_SIGMAnGO/NGC4567_8/manifest.json"
    assert full["aperture"]["component"] == table["galaxy"][0]


def test_m13_link_rejects_a_second_compatible_calculation():
    d = pair()
    sel = LABELS == 1
    ap = cat.aperture(d, "G7", "NGC4567", "total", "per_line", BINS, sel, sel, segment=SEGMENT)
    d["observations"].clear()
    # Rehearse two recipe versions and competing parameters within one version.
    for recipe in ("M13-1", "M13-test"):
        cat.result(d, ap, "O3N2-M13", recipe, {"o_h": 8.633333333333333}, source="summed lines")
    cat.observe(d, "NGC4567", "7000", "S7", "G7", "E7")
    table = cat.validate(d)
    assert cat.resolve(d, table[0], "OH_M13")["value"] == 8.633333333333333
    cat.result(d, ap, "O3N2-M13", "M13-1", {"o_h": 8.633333333333333},
               source="summed lines", settings={"changed": True})
    with pytest.raises(ValueError, match="Ambiguous"):
        cat.validate(d)


def test_inconsistent_build_aperture_or_diagnosis_is_rejected():
    d = pair()
    assert d["runs"]["G7"]["mask_sha256"] == fingerprint("mask")
    refit = manifest(variant="SFH16")
    refit["provenance"]["inputs"]["binning_config"]["sha256"] = fingerprint("different")
    register(d, "F", "stellar", refit)
    with pytest.raises(ValueError):
        cat.observe(d, "NGC4567", "7000", "F", "G7", "E7")
    with pytest.raises(ValueError):
        register(d, "alias", "gas", manifest(build="new"))
    with pytest.raises(ValueError):
        register(d, "failed", "gas", dict(manifest(), status="failed"))
    with pytest.raises(ValueError):
        cat.aperture(d, "G7", "NGC4567", "total", "rate", BINS, LABELS == 1, LABELS == 1,
                     segment=(LABELS, fingerprint("wrong segmentation")))
    ap = next(iter(d["apertures"].values()))
    ap["n_spax"] += 1
    with pytest.raises(ValueError):
        cat.validate(d)


def test_reject_invalid_or_unsupported_inputs_and_empty_measurement():
    d = pair()
    empty = np.zeros(BINS.shape, dtype=bool)
    ap = cat.aperture(d, "G7", "NGC4567", "HII", "oxygen", BINS, LABELS == 1, empty, segment=SEGMENT)
    with pytest.raises(ValueError):
        cat.result(d, ap, "NII_OII7325", "red-1", {"o_h": None}, source="red OII")
    ap = cat.aperture(d, "G7", "NGC4567", "HII", "rate", BINS, LABELS == 1, empty, segment=SEGMENT)
    with pytest.raises(ValueError):
        cat.result(d, ap, "halpha", "HA-1", {"sfr": 0.}, source="SFR_HA")
    with pytest.raises(ValueError):
        cat.result(d, ap, "halpha", "HA-1", {"sfr": float("nan")}, source="SFR_HA")
    cat.result(d, ap, "halpha", "HA-1", {"sfr": None}, source="SFR_HA", diagnostics={"status": "empty"})
    cat.validate(d)


def test_methods_have_compatible_roles_and_apertures():
    d = pair()
    obs = next(iter(d["observations"].values()))
    ap = d["results"][obs["links"]["logSFR"]]["aperture_id"]
    for method in ("stellar", "jy22", "typo", "O3N2-M13"):
        with pytest.raises(ValueError):
            cat.result(d, ap, method, "1", {"bad": 1.}, source="SFR_HA")
    assert d["runs"]["G7"]["mask_applied"] is True
    assert d["runs"]["S7"]["mask_applied"] is False


def test_pair_mass_estimate_is_detail_only_and_needs_both_sources():
    d = pair()
    register(d, "S16", "stellar", manifest(variant="SFH16"))
    sel = LABELS == 1
    ap = cat.aperture(d, "S16", "NGC4567", "total", "mass", BINS, sel, sel, segment=SEGMENT)
    for bad in ("LOGMSTAR", {"regular_log_sha256": fingerprint("mass log")}):
        with pytest.raises(ValueError):
            cat.result(d, ap, "mass_proxy", "scaled-1", {"log_mstar": 9.5}, source=bad)
    source = dict(regular_log_sha256=fingerprint("mass log"), line=188, map="LOGMSTAR")
    key = cat.result(d, ap, "mass_proxy", "scaled-1", {"log_mstar": 9.5}, source=source)
    k = cat.observe(d, "NGC4567", "7000", "S16", "G7", "E7")
    cat.validate(d)
    assert d["observations"][k]["links"]["logMstar"] is None
    assert cat.measurement(d, key, "log_mstar")["run"]["variant"] == "SFH16"


def test_duplicate_rows_swapped_roles_and_missing_columns():
    d = pair()
    t = cat.validate(d)
    with pytest.raises(ValueError):
        cat.validate(d, t[[0, 0]])
    with pytest.raises(ValueError):
        cat.observe(d, "NGC4568", "7000", "S7", "G7", "G7")
    with pytest.raises(ValueError):
        cat.validate(d, t["cube", "galaxy"])


def test_tampered_measurement_order_cannot_match_by_equal_value():
    d = pair()
    row = next(iter(d["observations"].values()))
    ref = row["links"]["logMstar"]
    ap = d["results"][ref]["aperture_id"]
    register(d, "S16", "stellar", manifest(variant="SFH16"))
    sel = LABELS == 1
    ap2 = cat.aperture(d, "S16", "NGC4567", "total", "mass", BINS, sel, sel, segment=SEGMENT)
    ref2 = cat.result(d, ap2, "stellar", "R-1", d["results"][ref]["values"], source="LOGMSTAR")
    assert ap2 != ap
    row["links"]["logMstar"] = ref2
    with pytest.raises(ValueError):
        cat.validate(d)
