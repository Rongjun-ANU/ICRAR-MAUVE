"""Exercise MZR reader selection without access to the private archive."""

import json

import numpy as np
import pytest
from astropy.table import Table

from scripts import catalogue_schema as cat
from scripts import check_mzr_catalogue as mz
from sigmango.io.provenance import fingerprint


@pytest.fixture
def archive():
    """One single, both components and unrelated non-archive observations."""
    d = cat.create({k: fingerprint(k) for k in cat.WIKIS}, {})
    d["archive"] = {}
    rows, lines = [], []
    labels = np.array([[1., 1., 2., 2.]])
    bins = np.array([[0., 0., 1., 1.]])
    for i, galaxy in enumerate(("IC3392", *mz.PAIR)):
        member = galaxy in mz.PAIR
        cube = cat.PAIR["cube"] if member else galaxy
        d["galaxies"][galaxy] = dict(wiki_logMstar=9.123456 + i, wiki_logSFR=-.22222 + i, wiki_class=1)
        d["archive"][cube] = dict(regular_mass=dict(value=10.321, sha256=fingerprint(cube), line=13))
        stellar, gas = "AS" + cube, "AG" + cube
        for alias, role, variant in ((stellar, "stellar", "SFH16"), (gas, "gas", "regular")):
            d["runs"][alias] = dict(cube=cube, role=role, variant=variant, run_id=fingerprint(alias),
                                    band="7000", keyword="", build="test", bins_sha256=fingerprint(cube),
                                    binning_config_sha256=fingerprint(cube))
        sel = labels == mz.PAIR[galaxy] if member else np.ones_like(labels, bool)
        seg = (labels, cat.PAIR["sha256"]) if member else None
        mass = cat.aperture(d, stellar, galaxy, "total", "mass", bins, sel, sel, segment=seg)
        cat.result(d, mass, "stellar", "R-1", dict(log_mstar=8.), source="direct")
        if member:
            cat.result(d, mass, "mass_proxy", "scaled-1", dict(log_mstar=9.55 + i / 10),
                       source=dict(map="LOGMSTAR", regular_log_sha256=fingerprint(cube), line=13))
        rate = cat.aperture(d, gas, galaxy, "total", "rate", bins, sel, sel, segment=seg)
        cat.result(d, rate, "halpha", "HA-1", dict(log_sfr=-.314567 + i), source="map")
        used = sel & np.array([[True, False, True, False]])
        for support, recipe in (("per_line", "M13-1"), ("strict_snr", "M13-SNR25-1")):
            ap = cat.aperture(d, gas, galaxy, "total", support, bins, sel, used, segment=seg)
            cat.result(d, ap, "O3N2-M13", recipe, dict(o_h=8.533), source="quartet")
            for name, raw in zip(mz.QUARTET, (1., 1., 2., 2.), strict=True):
                lines.append(dict(aperture_id=ap, line=name, raw=raw, corrected=raw, ebv=0.))
        obs = cat.observe(d, galaxy, "7000", stellar, gas, None)
        rows.append({k: d["observations"][obs][k] for k in cat.KEY})
    rows.extend([dict(rows[0], band="8900"), dict(rows[0], gas_run="G7")])
    table = Table(rows=rows[::-1], masked=True)
    table["ew_run"].mask = True
    return table, d, Table(rows=lines[::-1])


def test_match_member_and_recipe_before_reading_values(archive):
    rows = mz._records(*archive)
    assert rows.keys() == {"IC3392", "NGC4567", "NGC4568"}
    assert rows["IC3392"]["log_mstar"] == 10.321
    assert rows["IC3392"]["wiki"][0] == 9.123456
    assert rows["NGC4567"]["log_mstar"] == 9.55 + .1
    assert rows["NGC4568"]["log_mstar"] == 9.55 + .2
    assert rows["NGC4567"]["selection"] != rows["NGC4568"]["selection"]
    assert rows["NGC4567"]["strict"]["snr_spaxels"] == 2
    assert rows["NGC4567"]["pair"]["balmer_decrement"] == 2.86
    assert rows["NGC4567"]["pair"]["o3n2"] == 0.
    assert rows["NGC4567"]["pair"]["ebv_gas"] == 0.


def test_reject_duplicates_wrong_proxy_and_unrelated_strict_results(archive):
    table, d, lines = archive
    with pytest.raises(ValueError, match="Duplicate archive"):
        mz._records([*table, table[-1]], d, lines)
    with pytest.raises(ValueError, match="missing pair member"):
        mz._records(table[3:], d, lines)
    ref = d["archive"][cat.PAIR["cube"]]["regular_mass"]
    ref["line"] = 14
    with pytest.raises(ValueError, match="normalisation"):
        mz._records(*archive)
    ref["line"] = 13
    for recipe in d["recipes"].values():
        if recipe["name"] == "M13-SNR25-1":
            recipe["name"] = "different-threshold"
    with pytest.raises(ValueError, match="strict_snr"):
        mz._records(*archive)


def test_distinguish_missing_and_uncalibrated_spectra():
    raw = dict(zip(mz.QUARTET, (1., 100., 2., 2.), strict=True))
    lines = {"id": {k: dict(raw=x, corrected=x, ebv=0.) for k, x in raw.items()}}
    result = dict(aperture_id="id", values=dict(o_h=None))
    assert mz._spectrum(lines, result, selected=0)["status"].startswith("No spaxels")
    assert mz._spectrum(lines, result, selected=1)["status"] == "Outside O3N2 calibration"
    lines["id"]["OIII5006"]["raw"] = np.ma.masked
    assert mz._spectrum(lines, result, selected=1)["status"] == "Invalid total-region flux sum"


def test_verify_live_wiki_segmentation_and_both_logs(monkeypatch):
    wiki, segment = cat.WIKIS[1], cat.PAIR["filename"]
    regular = dict(path="v3tk_v7.6.8_7000/mass_logs/IC3392.log", sha256=fingerprint("mass"))
    gas = dict(path="v3tk_v7.6.8_7000/sfr_logs/IC3392.log", sha256=fingerprint("gas"))
    meta = dict(inputs=dict(regular_log=regular, sfr_log=gas), regular_mass=dict(regular))
    index = dict(inputs={wiki: fingerprint(wiki)}, archive=dict(IC3392=meta))
    live = {wiki: fingerprint(wiki), segment: cat.PAIR["sha256"],
            regular["path"]: regular["sha256"], gas["path"]: gas["sha256"]}
    monkeypatch.setattr(mz, "digest", lambda path: live[path.relative_to(mz.CHECKOUT.parent).as_posix()])
    assert mz._verify_sources(index) == fingerprint(live)
    for name, sha in live.items():
        live[name] = fingerprint("changed")
        with pytest.raises(ValueError, match="Changed notebook input"):
            mz._verify_sources(index)
        live[name] = sha
    meta["regular_mass"]["path"] = gas["path"]
    with pytest.raises(ValueError, match="Unexpected regular_log"):
        mz._verify_sources(index)


@pytest.mark.skipif(not (mz.CHECKOUT.parent / mz.NAME).is_file(), reason="Local MAUVE notebook unavailable")
def test_replay_pinned_cells_and_detect_scientific_changes(archive):
    cells = mz._switch(mz.notebook_cells(mz.CHECKOUT.parent / mz.NAME, mz.PIN))
    rows = mz._records(*archive)
    # Use a displayed-precision control so the switched cells require no local logs or FITS files.
    legacy = mz._execute(cells, rows, displayed=True)
    legacy.update(use_mass_proxy=True, selection={g: r["selection"] for g, r in rows.items()})
    current = mz._execute(cells, rows)
    displayed = mz._execute(cells, rows, displayed=True)
    report = mz._compare(legacy, current, displayed, rows)
    json.dumps(report, allow_nan=False)
    assert report["membership"]["snr_mzr"]["n"] == 3
    assert report["differences"]["logged_galaxies.log_sfr"]["max_abs"] == pytest.approx(.004567)
    assert report["differences"]["logged_galaxies.log_sfr_log_precision"]["max_abs"] == 0
    assert report["differences"]["logged_galaxies.log_sfr_pair"]["max_abs"] == 0
    assert report["fits"]["pre_peak_slope_logged"]["delta"] != 0
    legacy["selection"]["NGC4567"] = rows["NGC4568"]["selection"]
    with pytest.raises(ValueError, match="SNR_POSTFIT selections"):
        mz._compare(legacy, current, displayed, rows)
    legacy["selection"]["NGC4567"] = rows["NGC4567"]["selection"]
    current["snr_abundances"].at["NGC4567", "o3n2"] = np.nan
    with pytest.raises(ValueError, match="finite support"):
        mz._compare(legacy, current, displayed, rows)
    current["snr_mzr"] = current["snr_mzr"].iloc[1:]
    with pytest.raises(ValueError, match="membership"):
        mz._compare(legacy, current, displayed, rows)
