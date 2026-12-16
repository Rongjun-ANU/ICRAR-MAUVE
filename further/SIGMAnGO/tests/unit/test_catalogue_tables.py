"""D10-1 table semantics, independent of the saved survey products."""

import numpy as np
import pytest

from scripts import catalogue_schema as cat
from scripts import catalogue_tables as ct
from sigmango.io.provenance import fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.models.jy22 import ratios_and_covariance


BINS = np.array([[0., 0., 1.], [2., np.nan, 3.]])
SELECT = np.isfinite(BINS)


def mask(*indices):
    return np.isin(np.arange(BINS.size).reshape(BINS.shape), indices)


def aperture(support="per_line", used=SELECT):
    doc = {"runs": {"G": {"run_id": fingerprint("gas"), "cube": "IC3392", "role": "gas",
                           "manifest_sha256": fingerprint("manifest"), "band": "7000"}},
           "apertures": {}, "recipes": {}, "results": {}}
    key = cat.aperture(doc, "G", "IC3392", "HII", support, BINS, SELECT, used)
    return doc, key


def test_independent_flux_error_and_bin_support():
    d, a = aperture(used=mask(0, 1, 2))
    footprints = {"HA6562": (mask(0, 1), mask(1, 2, 5)), "HB4861": (mask(2), mask())}
    out = ct.coverage(d["apertures"][a], BINS, SELECT, footprints)
    assert out["HA6562"]["n_flux"] == 2 and out["HA6562"]["n_bin"] == 1
    assert out["HA6562"]["n_error"] == 3 and out["HA6562"]["n_error_bin"] == 3
    assert out["HA6562"]["n_both"] == 1
    assert out["HA6562"]["flux_sha256"] != out["HA6562"]["error_sha256"]
    assert out["HB4861"]["n_error"] == 0
    for f, e in ((mask(0, 3), mask()), (mask(0, 1), mask(4)), (mask(0, 1), SELECT.astype(int))):
        with pytest.raises(ValueError):
            ct.coverage(d["apertures"][a], BINS, SELECT, dict(footprints, HA6562=(f, e)))


def test_common6_uses_exactly_the_contributing_footprint():
    d, a = aperture("common6")
    masks = dict.fromkeys(LINE_NAMES, (SELECT, SELECT))
    actual = ct.coverage(d["apertures"][a], BINS, SELECT, masks)
    assert all(item == ct.common_coverage(d["apertures"][a]) for item in actual.values())
    with pytest.raises(ValueError):
        ct.coverage(d["apertures"][a], BINS, SELECT, dict(masks, HA6562=(SELECT, mask(0))))
    with pytest.raises(ValueError):
        ct.coverage(d["apertures"][a], BINS, SELECT, {"HA6562": (SELECT, SELECT)})


def test_non_detection_zero_partial_error_and_missing_correction():
    d, a = aperture(used=mask(0, 1))
    masks = {"HA6562": (mask(0, 1), mask(0, 5)), "HB4861": (mask(), mask()),
             "NII6583": (mask(1), mask())}
    cov = ct.coverage(d["apertures"][a], BINS, SELECT, masks)
    row = ct.line_values("HA6562", cov["HA6562"], (0., .12, None, None), "invalid_balmer")
    assert row["raw"] == 0 and row["raw_error"] == .12
    assert row["error_state"] == "partial" and row["corrected"] is None
    assert ct.line_values("HB4861", cov["HB4861"], (None,)*4, "invalid_balmer")["state"] == "no_flux"
    assert ct.line_values("NII6583", cov["NII6583"], (2., None, None, None),
                          "invalid_balmer")["error_state"] == "absent"
    for key, values in (("HB4861", (0., None, None, None)), ("NII6583", (2., 0., None, None)),
                        ("HA6562", (1., .1, 1., None)), ("HA6562", (1., -1., None, None)),
                        ("HA6562", (np.nan, .2, None, None))):
        with pytest.raises(ValueError):
            ct.line_values(key, cov[key], values, "invalid_balmer")


def test_method_and_unit_registry_covers_every_d10_method():
    assert set(ct.METHODS) == set(cat.METHODS)
    row, = ct.fields("O3N2-M13", {"o_h": 8.63}, {})
    assert row["unit"] == "O/H" and row["scale"] == "12+log10"
    assert row["uncertainty"] == "none" and row["error"] is None
    for name, unit in (("sfr", "M_sun/yr"), ("luminosity", "erg/s"), ("log_sfr", "M_sun/yr")):
        item, = ct.fields("halpha", {name: 0.}, {})
        assert item["unit"] == unit and item["value"] == 0.
        assert item["scale"] == ("log10" if name == "log_sfr" else "linear")
    for name in ("O3S2-C20", "Combined-C20", "NII_K25", "BR24_DIRECT"):
        r, = ct.fields(name, {"o_h": 8.3, "o_h_err": .03}, {})
        assert r["error"] == .03 and r["error_unit"] == "dex"
    with pytest.raises(ValueError):
        ct.fields("stellar", {"bad_unit": 0.}, {})


def test_signed_flags_intervals_and_failure_semantics():
    row, = ct.fields("pyqz", {"flag": 91234}, {})
    assert row["code"] == 91234 and row["value"] is None
    row, = ct.fields("pyqz", {"log_q": 7., "log_q_err": 0.}, {})
    assert row["uncertainty"] == "contour_061" and row["error"] == 0.
    entries = ct.fields("nebulabayes", {"log_pk": 4.7, "log_pk_ci68_low": "-inf",
                                        "log_pk_ci68_high": 5.3, "log_pk_reliable": 0}, {})
    assert entries[0]["lower"] == -np.inf and entries[0]["upper"] == 5.3
    assert entries[1]["code"] == 0
    # A posterior mean can lie outside a collapsed percentile interval.
    row, = ct.fields("jy22", {"log_u": -3., "log_u_16": -2., "log_u_84": -2.}, {})
    assert row["lower"] == row["upper"] == -2. and row["value"] == -3.
    for method, bad in (("pyqz", {"flag": 1.5}), ("pyqz", {"flag": 2**31}),
                        ("nebulabayes", {"log_pk": 5., "log_pk_ci68_low": "+inf", "log_pk_ci68_high": 7.}),
                        ("jy22", {"o_h": 8.4, "o_h_16": 9., "o_h_84": 8.}),
                        ("jy22", {"o_h": 8.4, "o_h_16": "-inf", "o_h_84": 8.}),
                        ("jy22", {"fit_ok": 2}), ("pyqz", {"o_h_err": .2}),
                        ("pyqz", {"o_h": 8., "o_h_err": -.1})):
        with pytest.raises(ValueError):
            ct.fields(method, bad, {})


def test_missing_uncertainty_is_not_zero_or_a_missing_value():
    row, = ct.fields("NE_SII", {"ne_sii": 20., "ne_sii_err": None}, {})
    assert row["state"] == "measured" and row["error_state"] == "missing"
    row, = ct.fields("NE_SII", {"ne_sii": 20., "ne_sii_err": 0.}, {})
    assert row["error"] == 0. and row["error_state"] == "finite"
    for state in ("empty", "invalid_raw", "invalid_corrected", "out_of_range", "no_solution"):
        row, = ct.fields("NII_K25", {"o_h": None, "o_h_err": None}, {"status": state})
        assert row["state"] == state and row["value"] is None
    row, = ct.fields("pyqz", {"o_h": None, "o_h_err": None}, {"failure": "exception"})
    assert row["state"] == "solver_failure"
    row, = ct.fields("nebulabayes", {"n_localmax": -99}, {})
    assert row["code"] == -99 and row["state"] == "not_evaluated"


def subset():
    d, a = aperture(used=mask(0, 1, 2))
    masks = {"HA6562": (mask(0, 1), mask(0, 1)), "HB4861": (mask(2), mask(2)),
             "OIII5006": (mask(1), mask()), "NII6583": (mask(2), mask(2))}
    cov = ct.coverage(d["apertures"][a], BINS, SELECT, masks)
    data = {"HA6562": (2., .1, 2., .11), "HB4861": (1., .1, 1., .12),
            "OIII5006": (1., None, 1., None), "NII6583": (.3, .01, .3, .02)}
    source = dict(native_sha256=fingerprint("input"), location="test", available=list(masks))
    correction = dict(state="ready", law="Calzetti", rv=4.05, intrinsic=2.86, ebv=0., ebv_error=.1)
    cat.result(d, a, "O3N2-M13", "M13-1", {"o_h": 8.43}, source="synthetic")
    return d, {a: dict(coverage=cov, measurements=data, source=source, correction=correction)}


def test_line_table_partial_support_and_join(tmp_path):
    d, spectra = subset()
    lines = ct.line_table(d, spectra)
    results = ct.result_table(d, lines)
    assert len(lines) == 4 and len(results) == 1
    assert results[0]["spectrum_id"] == lines[0]["spectrum_id"]
    assert results["input"][0] == "corrected"
    assert np.ma.is_masked(lines["raw_error"][2])
    assert lines[0]["raw"] == 2. and lines[0]["ebv"] == 0.
    assert ct.decode(results) == {key: r["values"] for key, r in d["results"].items()}
    for name, table in (("lines", lines), ("results", results)):
        path = tmp_path / (name + ".ecsv")
        ct.save_table(table, path)
        with pytest.raises(FileExistsError):
            ct.save_table(table, path)


def test_unsupported_method_cannot_borrow_another_spectrum():
    d, spectra = subset()
    a, = spectra
    cat.result(d, a, "D16", "test", {"o_h": 8.4}, source="test")
    with pytest.raises(ValueError):
        ct.result_table(d, ct.line_table(d, spectra))
    with pytest.raises(ValueError):
        ct.fields("mass_proxy", {"magnitude_r": 10.}, {})
    names = set(spectra[a]["measurements"])
    ct._check_lines("Combined-C20", names, {"n_methods": 3, "dominant": 4})
    for count, dominant in ((4, 0), (1, 5)):
        with pytest.raises(ValueError):
            ct._check_lines("Combined-C20", names, {"n_methods": count, "dominant": dominant})
    with pytest.raises(ValueError):
        ct._check_lines("BR24_DIRECT", set(LINE_NAMES), {})


def test_failed_input_propagates_to_missing_measurement(tmp_path):
    d, spectra = subset()
    entry, = spectra.values()
    entry["correction"].update(state="invalid_balmer", ebv=None, ebv_error=None)
    for key, (f, e, _, _) in entry["measurements"].items():
        entry["measurements"][key] = (f, e, None, None)
    lines = ct.line_table(d, spectra)
    with pytest.raises(ValueError):
        ct.result_table(d, lines)
    fit, = d["results"].values()
    fit["values"]["o_h"] = None
    saved = ct.save_table(ct.result_table(d, lines), tmp_path / "missing.ecsv")
    assert saved["state"][0] == "invalid_balmer"
    assert np.ma.is_masked(saved["value"][0]) and saved["code"].count() == 0


def test_wrong_line_support_units_or_orphan_link():
    d, spectra = subset()
    one, = spectra.values()
    one["source"]["available"].remove("OIII5006")
    with pytest.raises(ValueError):
        ct.line_table(d, spectra)
    one["source"]["available"].append("OIII5006")
    lines = ct.line_table(d, spectra)
    with pytest.raises(ValueError):
        ct.result_table(d, lines[:0])
    with pytest.raises(ValueError):
        ct.result_table(d, lines[[0, 0, 2, 3]])
    one["correction"]["ebv"] = -.1
    with pytest.raises(ValueError):
        ct.line_table(d, spectra)


def test_mixed_support_and_interval_code_roundtrip(tmp_path):
    d, a = aperture("common6")
    raw = (3., .1, None, None)
    spectra = {a: dict(coverage=dict.fromkeys(LINE_NAMES, ct.common_coverage(d["apertures"][a])),
                       measurements=dict.fromkeys(LINE_NAMES, raw),
                       source=dict(native_sha256=fingerprint("test"), available=list(LINE_NAMES), location="test"),
                       correction=dict(state="invalid_corrected", law="Calzetti", rv=4.05,
                                       intrinsic=2.86, ebv=None, ebv_error=None))}
    key = cat.result(d, a, "jy22", "test", {"log_u": -2., "log_u_16": -2., "log_u_84": -2.,
                                            "flag": 32, "fit_ok": 0, "valid": 1}, source="test")
    lines = ct.line_table(d, spectra)
    ratios, cov = ratios_and_covariance([3.] * 6, [.1] * 6)
    extras = {key: dict(ratios=ratios.tolist(), covariance=cov.tolist(), order=["N2", "S2", "R3"],
                        unit="dex", covariance_unit="dex2")}
    results = ct.result_table(d, lines, jy22=extras)
    assert set(results["input"]) == {"raw"}
    assert set(results["code"].compressed()) == {0, 1, 32}
    assert ct.decode(results) == {key: r["values"] for key, r in d["results"].items()}
    with pytest.raises(ValueError):
        ct.decode(results[[0, 0]])
    cat.result(d, a, "pyqz", "test", {"log_q": 7., "log_q_err": .1}, source="test")
    with pytest.raises(ValueError):
        ct.result_table(d, lines, jy22=extras)


@pytest.mark.parametrize("change", ["units", "hash", "count", "wavelength", "ebv", "mask"])
def test_reject_changed_line_definition(change):
    d, spectra = subset()
    lines = ct.line_table(d, spectra)
    if change == "units":
        lines["raw"].unit = "erg/s"
    elif change == "hash":
        lines["flux_sha256"][0] = fingerprint("substituted")
    elif change == "count":
        lines["n_bin"][0] += 1
    elif change == "wavelength":
        lines["wavelength"][0] += 1.
    elif change == "ebv":
        lines["ebv"][0] += .01
    else:
        lines["raw_error"].mask[0] = True
    with pytest.raises(ValueError):
        ct.result_table(d, lines)


def test_missing_balmer_uncertainty_and_zero_error_are_distinct():
    d, spectra = subset()
    rec, = spectra.values()
    rec["correction"]["ebv_error"] = None
    with pytest.raises(ValueError):
        ct.line_table(d, spectra)
    rec["correction"]["ebv_error"] = 0.0
    lines = ct.line_table(d, spectra)
    assert lines["ebv_error"].count() == 4


def test_negative_zero_and_missing_bounds_persist(tmp_path):
    d, _ = aperture()
    rows = ct.fields("jy22", {"log_u": -0., "log_u_16": None, "log_u_84": 0.}, {})
    assert rows[0]["error_state"] == "partial"
    with pytest.raises(ValueError):
        ct.fields("pyqz", {"log_q": 7.1}, {})
    with pytest.raises(ValueError):
        ct.fields("jy22", {"log_u": float("inf"), "log_u_16": None, "log_u_84": None}, {})
    lines = ct.line_table(d, {})
    restored = ct.save_table(lines, tmp_path / "empty.ecsv")
    assert len(restored) == 0
    assert np.signbit(rows[0]["value"]) and not np.signbit(rows[0]["upper"])
