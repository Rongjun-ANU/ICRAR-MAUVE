import numpy as np
import pytest

from sigmango.metallicity import strong_lines
from sigmango.metallicity.strong_lines import abundances, in_range, recover_quality


def evaluate(n=.3, o=.6, a=3., b=1., s=.15, *, apply_final_cut=True):
    lines = dict(HB4861=b, HA6562=a, OIII5006=o, NII6583=n, SII6716=s, SII6730=s)
    return abundances({k: (np.array([[v]], dtype=float), None) for k, v in lines.items()},
                      apply_final_cut=apply_final_cut)


def test_references_and_pg_branches():
    values, masks = evaluate()
    expected = dict(D16=8.50600002720978, PG16_SCAL=8.386697916711466, O3N2_M13=8.3664756324179,
                    O3N2_PP04=8.480991599877235, N2_M13=8.281, N2_PP04=8.28)
    for key, value in expected.items():
        np.testing.assert_allclose(values["O_H_" + key], value, rtol=1e-14)
        assert masks["O_H_" + key + "_VALID"].item()
    x = values["O_H_N2S2_N06"].item() - 8.69
    assert abs(.17963*x**3 + .58181*x**2 + .741*x - .25214) < 1.e-14
    assert masks["PG16_UPPER"].item()
    for log_n, upper in ((-.6, True), (-.6001, False)):
        values, masks = evaluate(n=10**log_n / 1.34, s=.5, o=1/1.33)
        assert masks["PG16_UPPER"].item() == upper
        assert masks["PG16_LOWER"].item() != upper
        ref = 8.424 + .751*log_n if upper else 8.072 + .726*log_n
        np.testing.assert_allclose(values["O_H_PG16_SCAL"], ref)
    for method in ("D16", "PG16_SCAL"):
        for n in (1e-6, 1e3):
            values, masks = evaluate(n=n)
            assert np.isfinite(values["O_H_" + method]).all()
            assert not masks["O_H_" + method + "_VALID"].any()


def test_final_cut_follows_calibration_checks_and_keeps_both_endpoints():
    z = np.array([np.nextafter(7.63, -np.inf), 7.63, 8.5, 9.23, np.nextafter(9.23, np.inf), np.nan])
    fluxes = {k: np.full_like(z, f) for k, f in
              dict(HB4861=1., HA6562=3., OIII5006=.6, NII6583=.3, SII6716=.15, SII6730=.15).items()}
    maps = {key: z for key in strong_lines.ABUNDANCE_KEYS}
    before = recover_quality(fluxes, maps, apply_final_cut=False)
    after = recover_quality(fluxes, maps)
    window = np.array([False, True, True, True, False, False])
    for key, flag in before.items():
        np.testing.assert_equal(after[key], flag & window if key.endswith("_VALID") else flag)
    np.testing.assert_equal(after["O_H_D16_VALID"], [False, False, True, True, False, False])
    np.testing.assert_equal(after["O_H_PG16_SCAL_VALID"], [False, True, True, False, False, False])
    np.testing.assert_equal(after["O_H_N2S2_N06_VALID"], window)


@pytest.mark.parametrize("log_ratio,limit,sign", [(-.59782048808, 7.63, -1), (.34594105432, 9.23, 1)])
def test_n06_inclusive_final_endpoints_after_inversion(log_ratio, limit, sign):
    for step in (-1.e-9, 0., 1.e-9):
        values, flags = evaluate(n=10.**(log_ratio + step * sign), s=.5)
        assert flags["N2S2_N06_INPUT_OK"].item()
        assert flags["O_H_N2S2_N06_VALID"].item() == (step <= 0)
        if step == 0.:
            assert values["O_H_N2S2_N06"].item() == limit


def test_d16_inclusive_limits_do_not_change_pg16_or_the_old_cut():
    z = np.array([7.63, np.nextafter(7.76, -np.inf), 7.76, 9.23, 9.24,
                  np.nextafter(9.24, np.inf), np.nan])
    lines = {k: (np.full_like(z, f), None) for k, f in
             dict(HB4861=1., HA6562=3., OIII5006=.6, NII6583=.3, SII6716=.15, SII6730=.15).items()}
    maps, _ = abundances(lines)
    maps.update(O_H_D16=z, O_H_PG16_SCAL=z)
    fluxes = {k: pair[0] for k, pair in lines.items()}
    new = recover_quality(fluxes, maps, apply_final_cut=False)
    old = recover_quality(fluxes, maps, d16_range=(7.63, 9.23), apply_final_cut=False)
    np.testing.assert_equal(new["O_H_D16_VALID"], [False, False, True, True, True, False, False])
    np.testing.assert_equal(old["O_H_D16_VALID"], [True, True, True, True, False, False, False])
    np.testing.assert_equal(new["O_H_PG16_SCAL_VALID"], [True, True, True, False, False, False, False])
    for key in old.keys() - {"O_H_D16_VALID"}:
        np.testing.assert_equal(new[key], old[key])


def test_pg16_scal_inclusive_limits_and_previous_schema():
    z = np.array([np.nextafter(7.12, -np.inf), 7.12, 7.63, 8.72,
                  np.nextafter(8.72, np.inf), 9.23, np.nan])
    fluxes = {k: np.full_like(z, f) for k, f in
              dict(HB4861=1., HA6562=3., OIII5006=.6, NII6583=.3, SII6716=.15, SII6730=.15).items()}
    maps, _ = abundances({k: (f, None) for k, f in fluxes.items()})
    maps["O_H_PG16_SCAL"] = z
    new = recover_quality(fluxes, maps, apply_final_cut=False)
    old = recover_quality(fluxes, maps, pg16_range=(7.63, 9.23), apply_final_cut=False)
    np.testing.assert_equal(new["O_H_PG16_SCAL_VALID"], [False, True, True, True, False, False, False])
    np.testing.assert_equal(old["O_H_PG16_SCAL_VALID"], [False, False, True, True, True, True, False])
    for key in old.keys() - {"O_H_PG16_SCAL_VALID"}:
        np.testing.assert_equal(new[key], old[key])


@pytest.mark.parametrize("method,lower,upper", [("N2_M13", -1.6, -.2), ("O3N2_M13", -1.1, 1.7)])
def test_m13_open_indices_and_previous_schema(method, lower, upper):
    edges = np.array([np.nextafter(lower, -np.inf), lower, np.nextafter(lower, np.inf),
                      np.nextafter(upper, -np.inf), upper, np.nextafter(upper, np.inf), np.nan])
    np.testing.assert_equal(in_range(edges, lower, upper, strict=True),
                            [False, False, True, True, False, False, False])
    indices = np.array([lower - 1.e-9, lower, lower + 1.e-9, -.4, -.3, upper - 1.e-9, upper, upper + 1.e-9])
    fluxes = {k: np.ones_like(indices) for k in ("NII6583", "SII6716", "SII6730", "HA6562", "HB4861", "OIII5006")}
    fluxes["NII6583" if method == "N2_M13" else "OIII5006"] = 10.**indices
    maps, current = abundances({k: (f, None) for k, f in fluxes.items()})
    prior = recover_quality(fluxes, maps, legacy_m13=True)
    assert np.isfinite(maps["O_H_" + method]).all()
    for key in (method + "_IN_RANGE", method + "_INPUT_OK", "O_H_" + method + "_VALID"):
        np.testing.assert_equal(current[key], [False, False, True, True, True, True, False, False])
        np.testing.assert_equal(prior[key], [False, True, True, True, True, True, True, False])


def test_no_narrower_kewley_window_on_n2_or_o3n2():
    # Valid N2 above 8.53 and O3N2 above 8.93 on the PP04 scale.
    values, flags = evaluate(n=10.**-.5, a=1., o=10.**-1.3)
    for method, limit in (("N2_PP04", 8.53), ("O3N2_PP04", 8.93)):
        assert values["O_H_" + method].item() > limit
        assert flags["O_H_" + method + "_VALID"].item()


def test_m13_and_pp04_independent_of_legacy_abundance_limits(monkeypatch):
    monkeypatch.setattr(strong_lines, "LEGACY_RANGE", (9., 10.))
    _, flags = evaluate()
    for index in ("N2", "O3N2"):
        assert flags[f"O_H_{index}_M13_VALID"].item()
        assert flags[f"O_H_{index}_PP04_VALID"].item()
    for line in ({"o": np.nan}, {"b": 0.}):
        _, flags = evaluate(**line)
        assert flags["O_H_N2_M13_VALID"].item()
        assert not flags["O_H_O3N2_M13_VALID"].item()
        assert flags["O_H_N2_PP04_VALID"].item()
        assert not flags["O_H_O3N2_PP04_VALID"].item()


@pytest.mark.parametrize("method,lower,upper", [("N2_PP04", -2.5, -.3), ("O3N2_PP04", -1., 1.9)])
def test_pp04_open_indices_and_prior_abundance_cut(method, lower, upper):
    indices = np.array([lower - 1.e-9, lower, lower + 1.e-9, lower + .1, upper - 1.e-9, upper, upper + 1.e-9])
    fluxes = {k: np.ones_like(indices) for k in ("NII6583", "SII6716", "SII6730", "HA6562", "HB4861", "OIII5006")}
    fluxes["NII6583" if method == "N2_PP04" else "OIII5006"] = 10.**indices
    maps, current = abundances({k: (f, None) for k, f in fluxes.items()})
    old = recover_quality(fluxes, maps, legacy_pp04=True)
    key = "O_H_" + method
    assert np.isfinite(maps[key]).all()
    for field in (method + "_IN_RANGE", method + "_INPUT_OK"):
        np.testing.assert_equal(current[field], [False, False, True, True, True, False, False])
    uncut = recover_quality(fluxes, maps, apply_final_cut=False)
    np.testing.assert_equal(uncut[key + "_VALID"], current[method + "_INPUT_OK"])
    if method == "N2_PP04":
        np.testing.assert_equal(current[key + "_VALID"], [False, False, False, False, True, False, False])
        assert maps[key][3] == pytest.approx(7.33192, abs=1.e-13)
        np.testing.assert_equal(old[method + "_IN_RANGE"], [False, True, True, True, True, True, False])
        np.testing.assert_equal(old[key + "_VALID"], [False, False, False, False, True, True, False])
    else:
        assert maps[key][1] == pytest.approx(9.05)
        np.testing.assert_equal(current[key + "_VALID"], current[method + "_INPUT_OK"])
        np.testing.assert_equal(old[key + "_VALID"], [True, True, True, True, True, True, False])
    assert np.array_equal(old[method + "_IN_RANGE"], old[method + "_INPUT_OK"])


@pytest.mark.parametrize("ha", [np.nan, 0., -1.])
def test_n06_uses_only_nitrogen_and_sulphur(ha):
    good, _ = evaluate()
    values, masks = evaluate(a=ha)
    np.testing.assert_equal(values["O_H_N2S2_N06"], good["O_H_N2S2_N06"])
    assert masks["N2S2_N06_INPUT_OK"].item() and masks["O_H_N2S2_N06_VALID"].item()
    assert not masks["N2_M13_INPUT_OK"].item()


def test_n06_positive_finite_lines_are_individually_required():
    for key in ("NII6583", "SII6716", "SII6730"):
        fluxes = {k: np.ones(4) for k in ("NII6583", "SII6716", "SII6730", "HA6562", "HB4861", "OIII5006")}
        fluxes[key] = np.array([0., -1., np.nan, np.inf])
        _, flags = abundances({k: (f, None) for k, f in fluxes.items()})
        assert not flags["N2S2_N06_INPUT_OK"].any() and not flags["O_H_N2S2_N06_VALID"].any()
    values, masks = evaluate(s=0.)
    for key in ("O_H_D16", "O_H_PG16_SCAL", "O_H_N2S2_N06"):
        assert np.isnan(values[key]).all() and not masks[key + "_VALID"].any()


def test_n06_open_bounds_and_previous_schema():
    z = np.array([np.nextafter(7.05, -np.inf), 7.05, np.nextafter(7.05, np.inf),
                  np.nextafter(9.25, -np.inf), 9.25, np.nextafter(9.25, np.inf), np.nan, 8.5])
    fluxes = {k: np.ones_like(z) for k in ("NII6583", "SII6716", "SII6730", "HA6562", "HB4861", "OIII5006")}
    fluxes["HA6562"][-1] = np.nan
    maps, _ = abundances({k: (f, None) for k, f in fluxes.items()})
    maps["O_H_N2S2_N06"] = z
    new = recover_quality(fluxes, maps, apply_final_cut=False)
    old = recover_quality(fluxes, maps, legacy_n06=True, apply_final_cut=False)
    assert new["N2S2_N06_INPUT_OK"].all() and not old["N2S2_N06_INPUT_OK"][-1]
    np.testing.assert_equal(new["O_H_N2S2_N06_VALID"], [False, False, True, True, False, False, False, True])
    np.testing.assert_equal(old["O_H_N2S2_N06_VALID"], [True]*6 + [False, False])
    for key in old.keys() - {"N2S2_N06_INPUT_OK", "O_H_N2S2_N06_VALID"}:
        np.testing.assert_equal(new[key], old[key])


@pytest.mark.parametrize("log_ratio,accepted", [
    (-.69488169472, False), (-.69488169472 + 1.e-10, True),
    (.37682151808, False), (.37682151808 - 1.e-10, True),
    (-1., False), (1., False), (np.log10(.25), True),
])
def test_n06_cubic_endpoints_and_low_ratio_warning(log_ratio, accepted):
    # The exact log ratios at 7.05 and 9.25 follow from N06 Table 5.
    values, flags = evaluate(n=10.**log_ratio, s=.5, apply_final_cut=False)
    assert np.isfinite(values["O_H_N2S2_N06"]).all()
    assert flags["N2S2_N06_INPUT_OK"].item()
    assert flags["O_H_N2S2_N06_VALID"].item() == accepted


@pytest.mark.parametrize("n,b,code", [(.3, 0., 1), (0., 1., -1), (0., 0., 0), (np.nan, 1., 0)])
def test_pg16_infinite_log_ratio_retains_original_branch_but_no_abundance(n, b, code):
    values, masks = evaluate(n=n, b=b)
    assert masks["PG16_LOG_INF"].dtype == np.int16
    assert masks["PG16_LOG_INF"].item() == code
    assert not masks["PG16_UPPER"].item() and not masks["PG16_LOWER"].item()
    assert not masks["O_H_PG16_SCAL_VALID"].item() and np.isnan(values["O_H_PG16_SCAL"]).item()


def test_missing_and_negative_inputs_remain_distinct_from_range_checks():
    _, masks = evaluate(o=1.e-5)
    assert not masks["O3N2_PP04_INPUT_OK"].item()
    assert not masks["O_H_O3N2_PP04_VALID"].item()
    _, masks = evaluate(a=-3., n=-.3)
    assert masks["N2_M13_IN_RANGE"].item() and not masks["N2_M13_INPUT_OK"].item()
    assert masks["N2_PP04_IN_RANGE"].item() and not masks["N2_PP04_INPUT_OK"].item()
    assert not masks["PG16_LOWER"].item() and not masks["PG16_UPPER"].item()
