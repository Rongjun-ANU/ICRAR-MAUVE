"""Per-line and common model apertures on the original, shared pixel grid."""

import numpy as np
import pytest

from scripts import apertures as ap
from sigmango.models.inputs import LINE_NAMES
from sigmango.models.jy22 import ratios_and_covariance


def sample():
    values = (3., 2., 12., 7., 4., 3.)
    return {k: (np.full((1, 4), v), np.full((1, 4), .25)) for k, v in zip(LINE_NAMES, values, strict=True)}


def test_common_raw_positive_intersection_and_jy22_covariance():
    raw = sample()
    raw["OIII5006"][1][0, 0] = 0.
    raw["NII6583"][0][0, 1] = -1.
    raw["HB4861"][0][0, 2] = np.nan
    selected = np.ones((1, 4), bool)
    spec = ap.spectrum(raw, selected, common=True)
    assert spec.used.tolist() == [[False, False, False, True]]
    f, e = ap.vectors(spec.raw)
    assert list(f) == [3., 2., 12., 7., 4., 3.]
    assert spec.corrected["HA6562"][0] > spec.raw["HA6562"][0]
    ratios, cov = ap.ratios(spec)
    expected, matrix = ratios_and_covariance(f, e)
    np.testing.assert_allclose(ratios, expected, atol=0, rtol=1e-14)
    np.testing.assert_allclose(cov, matrix, atol=0, rtol=1e-14)
    assert cov[0, 1] > 0 and cov[1, 2] == 0 and cov[2, 0] == 0
    assert selected.all() and raw["NII6583"][0][0, 1] == -1.


def test_repetition_pixel_weights_and_projected_area():
    raw = sample()
    bins = np.array([[0, 0, 0, 9]])
    spec = ap.spectrum(raw, np.ones(bins.shape, bool), common=True)
    assert spec.raw["HB4861"] == (12., .5)
    audit = ap.model_audit(raw, spec, bins, .25)
    assert (audit["pixels"], audit["bins"], audit["area_kpc2"]) == (4, 2, 1.)
    assert audit["max_copies"] == 3
    assert audit["correlated_error"]["HB4861"] == pytest.approx(.25 * np.sqrt(10))
    assert audit["formal_error"]["HB4861"] == .5


def test_distinct_overlap_error_empty_zero_and_bad_denominator():
    raw = sample()
    raw["HB4861"][0][0, :2] = np.nan
    raw["HB4861"][1][0, 2:] = np.nan
    all_pixels = np.ones((1, 4), bool)
    per = ap.spectrum(raw, all_pixels)
    assert per.raw["HB4861"][0] == 6. and per.raw["HB4861"][1] == pytest.approx(.25*np.sqrt(2))
    assert per.ebv > 0
    spec = ap.spectrum(raw, all_pixels, common=True)
    assert spec.state == "empty" and spec.raw["HB4861"] == (None, None)
    assert ap.spectrum(raw, ~all_pixels).state == "empty"
    raw["HB4861"][0][:] = 0.
    bad = ap.spectrum(raw, all_pixels)
    assert bad.raw["HB4861"][0] == 0. and bad.state == "invalid_balmer"
    with pytest.raises(ValueError):
        ap.ratios(bad)


def test_strict_m13_requires_individual_positive_fluxes_and_valid_diagnostic():
    raw = sample()
    selected = np.ones((1, 4), bool)
    assert ap.m13(ap.spectrum(raw, selected))["values"]["o_h"] is not None
    raw["NII6583"][0][:] = -7.
    raw["OIII5006"][0][:] = -2.
    assert ap.m13(ap.spectrum(raw, selected))["values"]["o_h"] is None
    raw["NII6583"][0][:] = .0001
    raw["OIII5006"][0][:] = 200.
    assert ap.m13(ap.spectrum(raw, selected))["diagnostics"]["status"] == "out_of_range"


def test_shape_and_mask_type():
    for bad in (np.ones((4, 1), bool), np.ones((1, 4), int)):
        with pytest.raises(ValueError):
            ap.spectrum(sample(), bad)


def test_member_partition_never_relabels_shared_maps():
    from scripts.survey_catalogue import partition
    labels = np.array([[1., 0., 2., np.nan]])
    untouched = labels.copy()
    masks = partition(labels)
    np.testing.assert_array_equal(labels, untouched)
    assert set(masks) == {"NGC4567", "NGC4568", "mixed", "outside"}
    assert np.all(sum(masks.values()) == 1)
    with pytest.raises(ValueError):
        partition(np.array([[1., 2., 3.]]))


def test_wiki_join_by_name_and_explicit_conflicts(tmp_path):
    from astropy.table import Table
    from scripts.survey_catalogue import properties
    from scripts.catalogue_schema import WIKIS
    names = ["NGC4567", "NGC4568"]
    table = Table(dict(Galaxy=names, logMstar=[10., 9.], logSFR=[1., 2.], logMHI=[3., 4.],
                       logMH2=[4., 5.], DMS=[.1, .2], vel=[100, 200]))
    table.write(tmp_path / WIKIS[0])
    table["class"] = [1., 2.]
    table[::-1].write(tmp_path / WIKIS[1])
    z = tmp_path / "new_redshifts"
    z.write_text("NGC4568 0.002\nNGC4567 -0.001\n")
    rows, _ = properties(tmp_path, z)
    assert rows["NGC4567"]["z"] == -.001 and rows["NGC4568"]["wiki_class"] == 2.
    for text in ("NGC4567 0.1\n", "NGC4567 0.1\nNGC4567 0.2\n", "NGC4568 nan\nNGC4567 0.0\n"):
        z.write_text(text)
        with pytest.raises(ValueError):
            properties(tmp_path, z)
    z.write_text("NGC4568 0.002\nNGC4567 -0.001\n")
    table["logSFR"][0] = .5
    table.write(tmp_path / WIKIS[1], overwrite=True)
    with pytest.raises(ValueError):
        properties(tmp_path, z)


def test_linear_zero_rate_and_empty_aperture_have_distinct_states():
    from scripts import catalogue_schema as cat
    from scripts import catalogue_tables as ct
    from scripts.survey_catalogue import rate
    from sigmango.io.provenance import fingerprint

    bins = np.array([[0., 1.]])
    data = dict(rates=np.array([[0., np.nan]]), lum=np.array([[0., np.nan]]))
    run = dict(role="gas", run_id=fingerprint("test"), cube="IC3392")
    d = cat.create({}, {})
    d["archive"] = {"IC3392": dict(gas_header={})}
    d["runs"]["A"] = run
    for index, state in ((0, "zero_rate"), (1, "empty")):
        selected = bins == index
        got = rate(d, "A", "IC3392", None, "total", bins, selected, data, np.zeros_like(selected))
        assert got["log_sfr"] is None
        assert got["sfr"] == (0. if index == 0 else None)
        item = list(d["results"].values())[-1]
        fields = {r["quantity"]: r for r in ct.fields("halpha", item["values"], item["diagnostics"])}
        assert fields["log_sfr"]["state"] == state
        assert fields["sfr"]["state"] == ("measured" if index == 0 else "empty")


def test_header_uncertainty_sign_and_model_flags():
    from scripts.catalogue_validation import _log_numbers

    line = "    JY22 gas O/H=8.50000+/-0.00001; log(P/k)=4.00000 [-inf, 5.00000]; chi2_min=1.21e+03; flag=-99"
    assert _log_numbers(line) == ["8.50000", "0.00001", "4.00000", "-inf", "5.00000", "1.21e+03", "-99"]


def test_existing_survey_build_protected(tmp_path, monkeypatch):
    from scripts import build_catalogue as build
    import sys

    folder = tmp_path / "work" / "builds" / build.survey.BUILD
    folder.mkdir(parents=True)
    marker = folder / "integrated.dat"
    marker.write_text("retain")
    monkeypatch.setattr(sys, "argv", ["build_catalogue", "--workspace", str(tmp_path), "--scratch", str(tmp_path)])
    with pytest.raises(FileExistsError):
        build.main()
    assert marker.read_text() == "retain"
