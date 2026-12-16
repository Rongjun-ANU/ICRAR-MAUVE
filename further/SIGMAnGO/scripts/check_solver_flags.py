"""Independent PyNeb checks on the original IC3392 inputs to each inversion.

Use the previously verified corrected lines, densities and temperatures. Group
identical records including all uncertainties before making any perturbation.
Any unexpected vector exception fails this reference calculation. Synthetic
tests exercise the native fallback when only some scalar calls succeed.
"""

import numpy as np

from sigmango.io.inputs import CHECKOUT, SII_LOOKUP
from sigmango.io.provenance import digest


def _reduce(columns):
    # Preserve signs of zeros and NaNs. The maps repeat spectra across a bin.
    values = np.column_stack([v.ravel() for v in columns])
    keys = np.ascontiguousarray(values).view(np.dtype((np.void, values.strides[0]))).ravel()
    _, first, inverse = np.unique(keys, return_index=True, return_inverse=True)
    return values[first].T, inverse.reshape(columns[0].shape)


def _flux(images, lines):
    if isinstance(lines, str):
        return images[lines + "_FLUX_CORR"], images[lines + "_FLUX_ERR_CORR"]
    flux = sum(images[k + "_FLUX_CORR"] for k in lines)
    errors = np.stack([images[k + "_FLUX_ERR_CORR"] for k in lines])
    finite = np.isfinite(errors)
    variance = np.where(finite, errors**2, 0.).sum(axis=0)
    return flux, np.where(finite.any(axis=0), np.sqrt(variance), np.nan)


def _ratio(images, numerator, denominator, scale=1.):
    top, sigma = _flux(images, numerator)
    bottom, error = _flux(images, denominator)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = top / bottom
        spread = np.sqrt((sigma / top)**2 + (error / bottom)**2)
        good = (top > 0) & (bottom > 0) & np.isfinite(ratio)
        return np.where(good, scale * ratio, np.nan), np.where(good, scale * (ratio * spread), np.nan)


def _density(atom, images):
    (ratio, sigma), index = _reduce(_ratio(images, "SII6716", "SII6730"))
    with np.load(CHECKOUT / SII_LOOKUP, allow_pickle=False) as table:
        grid = table["selected_ratio_grid"]
        order = grid.argsort()
        density = table["density_grid"][order]
    flags = np.zeros(ratio.size, np.int16)
    available = np.isfinite(ratio) & (ratio > 0)
    for j, values in enumerate((ratio, np.maximum(ratio - sigma, 1.e-30), ratio + sigma)):
        interp = np.interp(values, grid[order], density, left=np.nan, right=20.)
        solve = available & (values > 0) & np.isfinite(values) & (~np.isfinite(interp) | (interp >= 1.e4))
        for i in np.flatnonzero(solve):
            try:
                value = atom.getTemDen(values[i], tem=10000., wave1=6716, wave2=6731)
            except Exception:
                flags[i] |= 1 << j
                value = np.nan
            if np.isfinite(value) and value > 0:
                interp[i] = value
            elif j:
                flags[i] |= 8 if j == 1 else 16
        if j:
            replaced = ~np.isfinite(values) | (values <= 0) | ~np.isfinite(interp) | (interp < 20.)
            flags[replaced] |= 32 if j == 1 else 64
    flags[~available] = -99
    return flags[index]


def _plasma(inputs, floors, solve, *, temperature=False):
    rows, index = _reduce([item for measurement in inputs for item in measurement])
    values, errors = rows[::2], rows[1::2]
    valid = (np.isfinite(values) & (values > 0)).all(axis=0)
    flags = np.full(valid.shape, -99, np.int16)
    central = np.full(valid.shape, np.nan)
    if valid.any():
        central[valid] = solve(*values[:, valid])
    flags[valid] = 0
    flags[valid & (~np.isfinite(central) | (central <= 0))] = 4
    if temperature:
        flags[(flags == 0) & ((central < 1000.) | (central > 30000.))] = 8
    good = flags == 0
    flags[good & ~np.isfinite(errors).all(axis=0)] |= 16
    for i, floor in enumerate(floors):
        for sign, bit in ((-1, 32), (1, 64)):
            sample = values.copy()
            sample[i] += sign * errors[i]
            if sign < 0:
                sample[i] = np.maximum(floor, sample[i])
            requested = good & np.isfinite(errors[i])
            allowed = requested & np.isfinite(sample[i]) & (sample[i] > 0)
            endpoint = np.full(valid.shape, np.nan)
            if allowed.any():
                endpoint[allowed] = solve(*sample[:, allowed])
            flags[requested & ~np.isfinite(endpoint)] |= bit
    return flags[index]


def reference(product):
    """Replay supported solvers on the independently verified pre-P5.25 data."""
    import pyneb as pn

    images = product.images
    recipe = product.metadata["plasma"]
    if digest(CHECKOUT / SII_LOOKUP) != recipe["lookup_sha256"] or recipe["pyneb"] != pn.__version__:
        raise ValueError("Unexpected PyNeb version or lookup")
    ne = images["NE_SII"], images["NE_SII_ERR"]
    nitrogen = pn.Atom("N", 2)

    def temperature(ratio, density):
        return nitrogen.getTemDen(ratio, den=density, to_eval="L(5755)/(L(6548)+L(6584))")

    nii = _ratio(images, "NII5754", ("NII6548", "NII6583"))
    result = {"NE_SII_SOLVER_FLAG": _density(pn.Atom("S", 2), images),
              "TE_NII_SOLVER_FLAG": _plasma((nii, ne), (1.e-30, 20.), temperature, temperature=True)}
    if "O_H_NII_OII7325" in images:
        for key, stage, lines, name, expr in (
            ("O_PLUS", 2, ("OII7318", "OII7319", "OII7329", "OII7330"), "TE_NII",
             "L(7318.92)+L(7319.99)+L(7329.67)+L(7330.73)"),
            ("O_DPLUS_NII_OII7325", 3, ("OIII4958", "OIII5006"), "TE_OIII_NII_CHAIN", "L(4959)+L(5007)"),
        ):
            atom = pn.Atom("O", stage)
            def ion(ratio, temp, density):
                return atom.getIonAbundance(int_ratio=ratio, tem=temp, den=density, to_eval=expr, Hbeta=100.)
            inputs = _ratio(images, lines, "HB4861", 100.), (images[name], images[name + "_ERR"]), ne
            result[key + "_SOLVER_FLAG"] = _plasma(inputs, (1.e-30, 1000., 20.), ion)
    return result
