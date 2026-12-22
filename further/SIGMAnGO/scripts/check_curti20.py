"""Check full C20 maps, alternative Balmer denominators and method contributions."""

from dataclasses import replace

import numpy as np

from sigmango.io.fresh import original_c20_prior
from sigmango.metallicity import curti20
from sigmango.regions import BPT_LINES


def original_recipe(gas):
    """Recompute the legacy Hβ denominator on the freshly measured lines only."""
    lines = {k: (gas.images[k + "_FLUX_CORR"], gas.images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    old = curti20.calculate_v1(lines, original_c20_prior(gas.images, gas.schema), o3s2_balmer="HB4861")
    # The original comparison driver records the historical field name.
    old["COMBINED_C20_FORMAL_ERR"] = old["COMBINED_C20_IVAR_ERR"]
    masks = {k: v for k, v in old.items() if v.dtype == bool}
    return replace(gas, images=old, masks={**gas.masks, **masks}, metadata={"o3s2_denominator": "HB4861"})


def _difference(before, after, selection):
    old = selection & np.isfinite(before)
    new = selection & np.isfinite(after)
    shared = old & new
    if not shared.any():
        raise ValueError("Expected overlapping IC3392 C20 support")
    difference = after[shared] - before[shared]
    return dict(legacy=int(old.sum()), published=int(new.sum()), shared=int(shared.sum()),
                gained=int((new & ~old).sum()), lost=int((old & ~new).sum()),
                changed=int(np.count_nonzero(difference)), median_delta=float(np.median(difference)),
                max_abs_delta=float(np.max(np.abs(difference))),
                median_published=float(np.median(after[shared])), median_legacy=float(np.median(before[shared])))


def impact(legacy, gas):
    """Paired spaxel differences in dex on the overlap. Count changed support separately."""
    masks = {"all": np.ones_like(gas.masks["HII"]), "HII": gas.masks["HII"], "SF": gas.masks["SF"]}
    result = {}
    for method in ("O3S2", "COMBINED"):
        key = f"O_H_{method}_C20"
        before, after = [np.where(g.masks[key + "_VALID"], g.images[key], np.nan) for g in (legacy, gas)]
        result[method] = {k: _difference(before, after, v) for k, v in masks.items()}
    result["changed_dominant"] = int((gas.images["COMBINED_C20_METHOD"] !=
                                      legacy.images["COMBINED_C20_METHOD"]).sum())
    return result


def diagnostics(gas, bins):
    """Check the forward equations independently of the inverse solver and regional cuts."""
    m = gas.images
    recipe = gas.metadata["c20"]
    expected = curti20.recipe_v1()
    earlier = dict(expected, combination="inverse variance, formal error plus weighted RMS in quadrature")
    if recipe not in (expected, earlier) or recipe["o3s2_denominator"] != "HA6562":
        raise ValueError("Unexpected C20 calibration")
    ha, hb, n, o, s1, s2 = [m[k + "_FLUX_CORR"] for k in
                             ("HA6562", "HB4861", "NII6583", "OIII5006", "SII6716", "SII6730")]
    with np.errstate(invalid="ignore", divide="ignore"):
        r, t, s = o / hb, n / ha, (s1 + s2) / ha
        ratios = dict(O3N2=r/t, O3S2=r/s, RS32=r+s, R3=r, N2=t, S2=s)
    methods = {}
    for method, ratio in ratios.items():
        key = "O_H_" + method + "_C20"
        finite = np.isfinite(m[key])
        roots = m[f"C20_{method}_NROOT"]
        x = m[key][finite] - 8.69
        y = np.polynomial.polynomial.polyval(x, recipe["coefficients"][method])
        residual = np.abs(y - np.log10(ratio[finite]))
        if (not finite.any() or not np.array_equal(roots > 0, finite)
                or not np.isfinite(residual).all() or residual.max() > 1.e-12
                or x.min() < -.7 - 1.e-14 or x.max() > .3 + 1.e-14):
            raise ValueError(f"Invalid C20 solution for {method}")
        methods[method] = dict(finite=int(finite.sum()), untested=int((roots < 0).sum()),
                               no_root=int((roots == 0).sum()), multiple=int((roots > 1).sum()),
                               max_forward_residual=float(residual.max()))
    weights = np.stack([m[f"C20_{k}_WEIGHT"] for k in ratios])
    nmethod = m["COMBINED_C20_NMETHOD"]
    good = nmethod > 0
    mean = m["O_H_COMBINED_C20"]
    values = np.stack([m[f"O_H_{k}_C20"] for k in ratios])
    used = weights > 0
    np.testing.assert_equal(good, gas.masks["O_H_COMBINED_C20_VALID"])
    np.testing.assert_equal(nmethod, used.sum(axis=0))
    np.testing.assert_equal(m["COMBINED_C20_METHOD"], np.where(good, weights.argmax(axis=0), -1))
    np.testing.assert_allclose(weights.sum(axis=0), good.astype(float), rtol=0, atol=1.e-14)
    np.testing.assert_allclose(mean[good], np.sum(np.where(used, values, 0.) * weights, axis=0)[good],
                               rtol=0, atol=1.e-14)
    np.testing.assert_allclose(m["O_H_COMBINED_C20_ERR"],
                               np.hypot(m["COMBINED_C20_SCATTER"], m["COMBINED_C20_IVAR_ERR"]),
                               rtol=1.e-14, atol=0)
    counts = {str(i): int((nmethod == i).sum()) for i in range(7)}
    return dict(methods=methods, counts=counts, supported_bins=int(np.unique(bins[good]).size),
                spaxels=int(good.sum()), outside_regions=int((good & ~gas.masks["HII"] & ~gas.masks["SF"]).sum()))
