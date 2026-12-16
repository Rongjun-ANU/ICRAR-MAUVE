"""The solver sees only complete measurements. Region and S/N are independent."""

import numpy as np
import pytest

from sigmango.coverage import LineCoverage, NII_OXYGEN, OII_RED, SIII_LINES


def synthetic(upper, missing=()):
    lines = [k for k in NII_OXYGEN + SIII_LINES if k not in missing]
    names = [k+s for k in lines for s in ("_FLUX", "_FLUX_ERR")]
    coverage = LineCoverage.from_names(names, 4800, upper)
    pairs = {k: (np.array([[100., 100., 100.]]), np.ones((1, 3))) for k in coverage.lines}
    if "NII5754" in pairs:
        pairs["NII5754"][0][0, 1:] = [2., np.nan]
    density = (np.full((1, 3), 40.), np.ones((1, 3)))
    return coverage, pairs, density


class Atom:
    def __init__(self, element, stage):
        self.name = element + str(stage)

    def getTemDen(self, ratio, *, den, to_eval):
        assert self.name in ("N2", "S3")
        return 10000. + 1000. * ratio + den

    def getIonAbundance(self, *, int_ratio, tem, den, to_eval, Hbeta):
        assert self.name in ("O2", "O3") and Hbeta == 100.
        return int_ratio / (tem * 100.)


@pytest.mark.parametrize("band,missing,atoms", [
    (7000, (), {"N2"}), (8900, (), {"N2", "O2", "O3"}),
    (9300, (), {"N2", "S3", "O2", "O3"}), (9300, ("OII7319",), {"N2", "S3"}),
    (8900, ("NII5754",), set()), (9300, ("NII6548",), {"S3"}),
])
def test_actual_solver_dispatch(band, missing, atoms):
    from sigmango.metallicity.direct_method import derive_temperatures

    coverage, pairs, density = synthetic(band, missing)
    created = []
    def make(element, stage):
        atom = Atom(element, stage)
        created.append(atom.name)
        return atom

    diagnostics = {}
    result = derive_temperatures(coverage, pairs, pairs, density, atom_factory=make, diagnostics=diagnostics)
    for name, needed in (("TE_NII", "N2" in atoms), ("TE_SIII_BR24", "S3" in atoms),
                         ("O_PLUS", "O2" in atoms), ("O_DPLUS_NII_OII7325", "O3" in atoms),
                         ("O_DPLUS_BR24", len(atoms) == 4)):
        assert (name + "_SOLVER_FLAG" in diagnostics) == needed
    assert ("NII_K25_IN_RANGE" in diagnostics) == ("N2" in atoms)
    assert set(created) == atoms and len(created) == len(atoms)
    assert ("TE_NII" in result) == ("N2" in atoms)
    assert ("TE_SIII_BR24" in result) == ("S3" in atoms)
    assert ("O_H_BR24_DIRECT" in result) == (len(atoms) == 4)
    assert ("O_H_NII_OII7325_ERR" in result) == ("O2" in atoms)
    if "N2" in atoms:
        assert result["TE_NII"][0, 0] == 10540.
        assert np.isfinite(result["TE_NII_ERR"][0, 0])
        np.testing.assert_equal(result["NII_K25_VALID"], [[True, False, False]])
        np.testing.assert_equal(diagnostics["NII_K25_IN_RANGE"], [[True, True, False]])
        np.testing.assert_equal(diagnostics["TE_NII_SOLVER_FLAG"], [[0, 0, -99]])
        assert np.isfinite(result["O_H_NII_K25"][0, 1])
        assert np.isnan(result["O_H_NII_K25"][0, 2])
        np.testing.assert_allclose(result["O_H_NII_K25"][0, 0], 9.68 - 1.19 * 1.054)
    if "O2" in atoms:
        assert np.isfinite(result["O_H_NII_OII7325"][0, 1])
        assert not result["NII_OII7325_VALID"][0, 1]
    if len(atoms) == 4:
        assert result["BR24_DIRECT_VALID"][0, 0]
        assert np.isfinite(result["O_H_BR24_DIRECT_ERR"][0, 0])


def test_available_weak_inputs_preserve_the_method_without_widening_its_gate():
    from sigmango.metallicity.direct_method import derive_temperatures

    coverage, pairs, density = synthetic(8900)
    for line in OII_RED:
        pairs[line][0][:] = np.nan
    result = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Atom)
    assert np.isnan(result["O_H_NII_OII7325"]).all()
    assert not result["NII_OII7325_VALID"].any()
    assert "BR24_DIRECT_VALID" not in result
    assert "TE_SIII_BR24" not in result
    assert "NII_K25_VALID" in result
    pairs["OII7318"] = (np.ones((3, 1)), np.ones((3, 1)))
    with pytest.raises(ValueError, match="OII7318"):
        derive_temperatures(coverage, pairs, pairs, density, atom_factory=Atom)


def test_calibration_boundaries_and_solver_failure_are_distinct():
    from sigmango.metallicity.direct_method import derive_temperatures

    class Limits(Atom):
        def getTemDen(self, ratio, *, den, to_eval):
            return 7000. + ratio * 2000.

    coverage, pairs, density = synthetic(7000)
    pairs["NII5754"][0][:] = [100., 600., 610.]
    result = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Limits)
    np.testing.assert_equal(result["TE_NII"], [[8000., 13000., 13100.]])
    np.testing.assert_equal(result["NII_K25_VALID"], [[True, True, False]])
    assert np.isfinite(result["O_H_NII_K25"]).all()

    class Broken(Atom):
        def getTemDen(self, *args, **kwargs):
            raise RuntimeError("solver failed")

    with pytest.raises(RuntimeError, match="solver failed"):
        derive_temperatures(coverage, pairs, pairs, density, atom_factory=Broken)


def test_retry_partial_exception_temperature_rejection_and_error_support():
    from sigmango.metallicity.direct_method import derive_temperatures

    class Partial(Atom):
        def getTemDen(self, ratio, *, den, to_eval):
            if np.ndim(ratio) or ratio < .1:
                raise ValueError("vector or individual failure")
            return 10000. if ratio < .7 else 31000.

    coverage, pairs, density = synthetic(7000)
    pairs["NII5754"][0][0, 2] = 150.
    density[1][0, 0] = np.nan
    states = {}
    values = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Partial, diagnostics=states)
    np.testing.assert_equal(values["TE_NII"], [[10000., np.nan, np.nan]])
    np.testing.assert_equal(states["TE_NII_SOLVER_FLAG"], [[1 | 16 | 128, 1 | 2 | 4, 1 | 8]])


def test_perturbed_exception_retains_central_value_and_other_error_terms():
    from sigmango.metallicity.direct_method import derive_temperatures

    class Endpoint(Atom):
        def getTemDen(self, ratio, *, den, to_eval):
            if np.any(den > 50):
                raise ValueError("one failing high-density perturbation")
            return 9000. + ratio

    coverage, pairs, density = synthetic(7000)
    density[1][0, 0] = 20.
    states = {}
    images = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Endpoint, diagnostics=states)
    np.testing.assert_equal(states["TE_NII_SOLVER_FLAG"], [[64 | 128 | 256, 128, -99]])
    assert np.isfinite(images["TE_NII"][0, :2]).all()
    assert (images["TE_NII_ERR"][0, :2] > 0).all()


def test_9069_alias_reaches_the_supported_branch():
    from sigmango.metallicity.direct_method import derive_temperatures

    coverage, pairs, density = synthetic(9300)
    pairs["SIII9069"] = pairs.pop("SIII9068")
    result = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Atom)
    assert result["BR24_DIRECT_VALID"][0, 0]
    pairs["SIII9068"] = pairs["SIII9069"]
    with pytest.raises(ValueError, match="SIII9068"):
        derive_temperatures(coverage, pairs, pairs, density, atom_factory=Atom)


def test_pyneb_measured_sulphur_branch_with_longer_synthetic_spectrum():
    pytest.importorskip("pyneb")
    from sigmango.metallicity.direct_method import derive_temperatures

    coverage, _, _ = synthetic(9300)
    flux = dict(HB4861=20000, HA6562=60000, NII5754=80, NII6548=1500, NII6583=4500,
                SII6716=2400, SII6730=2100, SIII6312=60, SIII9068=1200, OIII4958=4500,
                OIII5006=13500, OII7318=50, OII7319=40, OII7329=45, OII7330=50)
    pairs = {k: (np.array([[float(v)]]), np.ones((1, 1))) for k, v in flux.items()}
    density = (np.array([[100.]]), np.array([[10.]]))
    result = derive_temperatures(coverage, pairs, pairs, density)
    assert result["BR24_DIRECT_VALID"].item()
    assert np.isfinite(result["O_H_BR24_DIRECT_ERR"]).all()
    assert result["TE_OIII_BR24"].item() != result["TE_OIII_NII_CHAIN"].item()
    expected = 12. + np.log10(result["O_PLUS_BR24"] + result["O_DPLUS_BR24"])
    np.testing.assert_equal(result["O_H_BR24_DIRECT"], expected)


def test_density_inversion_distinguishes_floor_limit_fill_and_failed_attempts():
    from sigmango.metallicity.direct_method import derive_density

    class Sulphur:
        def getLowDensRatio(self, *, wave1, wave2):
            assert (wave1, wave2) == (6716, 6731)
            return 1.5

        def getTemDen(self, ratio, *, tem, wave1, wave2):
            assert tem == 10000 and np.ndim(ratio) == 0
            if ratio == .5:
                return 22000.
            if ratio == .6:
                raise ValueError("individual failure")
            return np.nan

    # The mock lookup is descending. Test both a failed exact replacement of
    # a finite interpolant and a below-grid ratio with no solution.
    grid = np.array([20., 1000., 10000., 20000.]), np.array([1.4, 1., .6, .5])
    ratio = np.array([[1.41, 1.5, 1., .6, .5, .3, np.nan, 1.]])
    corrected = {"SII6716": (ratio, np.full_like(ratio, .1)),
                 "SII6730": (np.ones_like(ratio), np.zeros_like(ratio))}
    valid = np.array([[1, 1, 0, 1, 1, 1, 0, 1]], bool)
    v = np.zeros_like(ratio)
    v[0, -1] = np.nan
    result = derive_density(corrected, valid, v, Sulphur(), grid)
    np.testing.assert_equal(result["NE_SII"], [[20., 20., 1000., 10000., 22000., np.nan, np.nan, 1000.]])
    np.testing.assert_equal(result["NE_SII_ALL"], [[20., 20., 20., 10000., 22000., 20., 20., np.nan]])
    for flag, indices in [("FIXED20", [1]), ("FLOOR", [0]), ("FILLED", [2, 5, 6]),
                          ("EXACT_HIDEN", [3, 4, 5]), ("EXACT_FAILED", [3, 5])]:
        assert np.flatnonzero(result["NE_SII_" + flag]).tolist() == indices
    assert result["NE_SII_ERR"][0, 0] > 0.
    assert result["NE_SII_ERR"][0, 1] == 0.
    assert result["NE_SII_ERR"][0, 4] == (10000. - 20.) / 2.
    assert result["NE_SII_ERR_FALLBACK"][0, 4]
    flags = result["NE_SII_SOLVER_FLAG"][0]
    assert flags[3] & 1 and not flags[5] & 1 and flags[6] == -99
    assert flags[4] == 4 | 8 | 16 | 32
    assert flags[5] == 8 | 16 | 32 | 64
    assert result["NE_SII_ERR"][0, 5] == 0.
    assert np.isnan(result["NE_SII_ERR"][0, 6])
    with pytest.raises(ValueError, match="aligned"):
        derive_density(corrected, valid[:, :1], v, Sulphur(), grid)


def test_weak_doublet_survives_and_temperature_uses_the_unfilled_density():
    from sigmango.metallicity.direct_method import calculate

    coverage, pairs, _ = synthetic(8900)
    pairs["SII6716"][0][0] = [100., 1., np.nan]
    pairs["SII6730"][0][0] = [100., 1., 100.]
    for key in ("SII6716", "SII6730"):
        pairs[key][1][0, 1] = .01  # equal fractional errors
    pairs["NII5754"][0][0] = [2., 2., 2.]
    for line in OII_RED:
        pairs[line][0][:] = 10.  # sum detected despite weak individual lines
    images, recipe = calculate(coverage, pairs, pairs, np.zeros((1, 3)))
    assert recipe["atoms"].keys() == {"N2", "S2", "O2", "O3"}
    np.testing.assert_equal(images["SII_DENSITY_VALID"], [[True, False, False]])
    np.testing.assert_equal(images["OII7325_DETECTED"], [[True, True, True]])
    assert not images["NII_TE_VALID"].any()
    for key in ("NE_SII", "NE_SII_ERR", "TE_NII", "TE_NII_ERR", "O_H_NII_OII7325"):
        a, b, c = images[key][0]
        assert np.isfinite(a) and a == b and np.isnan(c), key
    assert images["NE_SII"][0, 1] != images["NE_SII_ALL"][0, 1] == 20.
    assert images["NE_SII_ALL"][0, 2] == 20.


def test_red_oxygen_uses_each_fitted_transition_once():
    import pyneb as pn
    from sigmango.metallicity.direct_method import OII_EXPRESSION, OII_WAVES

    atom = pn.Atom("O", 2)
    assert len({atom.getTransition(wave) for wave in OII_WAVES}) == 4
    recombination = pn.RecAtom("H", 1)
    for t, n in ((8000., 20.), (12000., 1700.)):
        hbeta = recombination.getEmissivity(t, n, wave=4861)
        emissivity = sum(atom.getEmissivity(t, n, wave=w) for w in OII_WAVES)
        actual = atom.getIonAbundance(1., t, n, to_eval=OII_EXPRESSION, Hbeta=100.)
        np.testing.assert_allclose(actual, hbeta / emissivity / 100., rtol=1.e-12)


def test_regional_views_apply_legacy_cuts_to_values_errors_and_boolean_flags():
    from sigmango.io.fresh import FreshProduct
    from sigmango.metallicity.direct_method import derive_temperatures

    coverage, pairs, density = synthetic(8900)
    images = derive_temperatures(coverage, pairs, pairs, density, atom_factory=Atom)
    masks = {k: v for k, v in images.items() if v.dtype == bool}
    masks.update(HII=np.array([[True, True, False]]), SF=np.array([[False, True, True]]))
    product = FreshProduct(images, masks, None, {}, {})
    for base in ("TE_NII", "O_H_NII_K25", "TE_OIII_NII_CHAIN", "O_PLUS_NII_OII7325",
                 "O_DPLUS_NII_OII7325", "O_H_NII_OII7325"):
        for key in (base, base + "_ERR"):
            np.testing.assert_equal(np.isfinite(product.view(key, "HII")), [[True, False, False]])
            assert np.isnan(product.view(key, "SF")).all()
            assert np.isfinite(product.view(key, "SF", legacy=False)[0, 1])
    for key in ("NII_TE_VALID", "NII_K25_VALID", "NII_OII7325_VALID"):
        assert product.view(key, "SF").dtype == bool
        assert not product.view(key, "SF").any()


def test_missing_uncertainty_carries_legacy_substitution_warning():
    from sigmango.metallicity.direct_method import calculate

    coverage, raw, _ = synthetic(7000, missing=("NII5754",))
    corrected = {k: (value.copy(), error.copy()) for k, (value, error) in raw.items()}
    corrected["SII6716"][1][0, 0] = np.nan
    images, _ = calculate(coverage, raw, corrected, np.zeros((1, 3)))
    assert images["SII_DENSITY_VALID"].all()
    assert not images["NE_SII_FIXED20"].any()
    assert images["NE_SII_ERR"][0, 0] == 0.
    assert images["NE_SII_ERR"][0, 1] > 0.
    for key in ("NE_SII_ERR_MISSING", "NE_SII_ERR_FALLBACK"):
        np.testing.assert_equal(images[key], [[True, False, False]])
