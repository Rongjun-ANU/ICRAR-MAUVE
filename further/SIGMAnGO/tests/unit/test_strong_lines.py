import numpy as np
import pytest

from sigmango.metallicity.strong_lines import abundances, in_range


def evaluate(n=.3, o=.6, a=3., b=1., s=.15):
    lines = dict(HB4861=b, HA6562=a, OIII5006=o, NII6583=n, SII6716=s, SII6730=s)
    return abundances({k: (np.array([[v]], dtype=float), None) for k, v in lines.items()})


def test_references_and_pg_branches():
    values, masks = evaluate()
    expected = dict(D16=8.50600002720978, PG16=8.386697916711466, O3N2_M13=8.3664756324179,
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
        np.testing.assert_allclose(values["O_H_PG16"], ref)
    for method in ("D16", "PG16"):
        for n in (1e-6, 1e3):
            values, masks = evaluate(n=n)
            assert np.isfinite(values["O_H_" + method]).all()
            assert not masks["O_H_" + method + "_VALID"].any()


@pytest.mark.parametrize("method,lower,upper", [("N2_M13", -1.6, -.2), ("N2_PP04", -2.5, -.3),
                                               ("O3N2_M13", -1.1, 1.7), ("O3N2_PP04", None, 1.9)])
def test_ranges_are_inclusive_and_separate_from_math(method, lower, upper):
    edge = [-100. if lower is None else lower, upper]
    np.testing.assert_equal(in_range(np.array(edge), lower, upper), [True, True])
    for x in ([upper + .01] if lower is None else [lower - .01, upper + .01]):
        values, masks = evaluate(n=3*10**x) if method.startswith("N2") else evaluate(o=.1*10**x)
        assert not masks["O_H_" + method + "_VALID"].item()
        assert np.isfinite(values["O_H_" + method]).all()


def test_n06_positive_ha_is_a_legacy_selection_and_has_no_abundance_cut():
    good, masks = evaluate(n=1e-6)
    assert good["O_H_N2S2_N06"].item() < 7.63
    assert masks["O_H_N2S2_N06_VALID"].item()
    values, masks = evaluate(n=1e-6, a=np.nan)
    np.testing.assert_equal(values["O_H_N2S2_N06"], good["O_H_N2S2_N06"])
    assert not masks["O_H_N2S2_N06_VALID"].any()
    assert not masks["N2S2_N06_INPUT_OK"].any()
    values, masks = evaluate(s=0.)
    for key in ("O_H_D16", "O_H_PG16", "O_H_N2S2_N06"):
        assert np.isnan(values[key]).all() and not masks[key + "_VALID"].any()


@pytest.mark.parametrize("n,b,code", [(.3, 0., 1), (0., 1., -1), (0., 0., 0), (np.nan, 1., 0)])
def test_pg16_infinite_log_ratio_retains_original_branch_but_no_abundance(n, b, code):
    values, masks = evaluate(n=n, b=b)
    assert masks["PG16_LOG_INF"].dtype == np.int16
    assert masks["PG16_LOG_INF"].item() == code
    assert not masks["PG16_UPPER"].item() and not masks["PG16_LOWER"].item()
    assert not masks["O_H_PG16_VALID"].item() and np.isnan(values["O_H_PG16"]).item()


def test_pp04_input_precedes_abundance_cut():
    _, masks = evaluate(o=1.e-5)
    assert masks["O3N2_PP04_INPUT_OK"].item()
    assert not masks["O_H_O3N2_PP04_VALID"].item()
    _, masks = evaluate(a=-3., n=-.3)
    assert masks["N2_M13_IN_RANGE"].item() and not masks["N2_M13_INPUT_OK"].item()
    assert not masks["PG16_LOWER"].item() and not masks["PG16_UPPER"].item()
