"""Independent checks of the JY22 interpolation, error propagation and discrete posterior."""

import numpy as np
from astropy.io import fits

from sigmango.models._jy22_grid import GRID_PATH


def check_surface(grid):
    """Bilinear interpolation and conservative ratio ranges for every intersecting cell."""
    with fits.open(GRID_PATH, memmap=False) as hdus:
        data = hdus[1].data
        order = np.lexsort((data["log_U"], data["log_Z_Zsun"]))
        cols = ("log_N2_NII6584_Halpha", "log_S2_SII6717_6731_Halpha", "log_R3_OIII5007_Hbeta")
        table = np.stack([data[k][order] for k in cols], axis=1).reshape(40, 40, 3)
        z, u = np.unique(data["log_Z_Zsun"]), np.unique(data["log_U"])
    axes = np.linspace(z.min(), z.max(), 200), np.linspace(-4., -.5, 200)
    np.testing.assert_array_equal(grid.oh_pre, axes[0] + 8.69)
    np.testing.assert_array_equal(grid.log_u, axes[1])
    targets = np.meshgrid(*axes, indexing="ij")
    indices, weights = [], []
    for axis, values in zip((z, u), targets, strict=True):
        i = np.clip(np.searchsorted(axis, values) - 1, 0, len(axis)-2)
        indices.append(i)
        weights.append(((values-axis[i]) / (axis[i+1]-axis[i]))[..., None])
    i, j = indices
    a, b = weights
    left = (1-b)*table[i, j] + b*table[i, j+1]
    right = (1-b)*table[i+1, j] + b*table[i+1, j+1]
    surface = (1-a)*left + a*right
    np.testing.assert_allclose(grid.ratios, surface, rtol=0., atol=1.e-13)
    # Include the full upper cell that straddles -0.5. Its range is a superset.
    cells = np.stack([table[k:k+len(z)-1, l:l+len(u)-1] for k in (0, 1) for l in (0, 1)])
    cells = cells[:, :, (u[:-1] < -.5) & (u[1:] > -4.)].reshape(4, -1, 3)
    return cells.min(axis=0), cells.max(axis=0), float(np.max(np.abs(grid.ratios - surface)))


def _analytic(spectra):
    hb, o, ha, n, s1, s2 = spectra.fluxes.T
    e_b, e_o, e_a, e_n, e_1, e_2 = spectra.errors.T
    ratio = np.column_stack((n/ha, (s1+s2)/ha, o/hb))
    values = np.log(ratio) / np.log(10.)
    covariance = np.zeros((len(hb), 3, 3))
    covariance[:, :2, :2] = ((e_a/ha)**2)[:, None, None]
    covariance[:, 0, 0] += (e_n/n)**2
    covariance[:, 1, 1] += (e_1**2+e_2**2) / (s1+s2)**2
    covariance[:, 2, 2] = (e_o/o)**2 + (e_b/hb)**2
    return values, covariance / np.log(10.)**2


def _summary(axis, mass):
    keep = mass > 0.
    values = axis[keep]
    cum = np.cumsum(mass[keep])
    bounds = []
    for prob in (.16, .84):
        q = prob*cum[-1]
        i = np.searchsorted(cum, q)
        if i == 0:
            bounds.append(values[0])
        else:
            fraction = (q-cum[i-1]) / (cum[i]-cum[i-1])
            bounds.append(values[i-1] + fraction*(values[i]-values[i-1]))
    edge = (mass.max()-max(mass[0], mass[-1]) <= 1.e-15 + mass.max()*1.e-12
            or bounds[0]-axis[0] <= 1.e-12 or axis[-1]-bounds[1] <= 1.e-12)
    return np.array([np.average(axis, weights=mass), *bounds]), bool(edge)


def _posterior(grid, obs, cov):
    # Direct inverse of the correlated N2/S2 block. R3 is independent.
    a, b, c = cov[0, 0], cov[0, 1], cov[1, 1]
    x, y, r = (obs - grid.ratios).transpose(2, 0, 1)
    chi = (c*x*x - 2*b*x*y + a*y*y)/(a*c - b*b) + r*r/cov[2, 2]
    best = np.unravel_index(chi.argmin(), chi.shape)
    residual = obs - grid.ratios[best]
    minimum = chi[best]
    with np.errstate(under="ignore"):
        weights = np.exp((minimum-chi)/2)
    z, z_edge = _summary(grid.oh_pre, weights.sum(axis=1))
    u, u_edge = _summary(grid.log_u, weights.sum(axis=0))
    flag = int(z_edge) + 2*int(u_edge) + 32*int(minimum > 25.)
    checks = dict(chi2_min=minimum, flag=flag, valid=1, fit_ok=int(minimum <= 25.),
                  resid_n2=residual[0], resid_s2=residual[1], resid_r3=residual[2],
                  resid_norm=np.sqrt(residual @ residual))
    for key, values in (("o_h", z-.22), ("o_h_pre", z), ("log_u", u)):
        for suffix, v in zip(("", "_16", "_84"), values, strict=True):
            checks[key + suffix] = v
    return checks, int(np.count_nonzero(weights))


def verify(spectra, fit, grid, cells):
    values, cov = _analytic(spectra)
    np.testing.assert_allclose(fit.ratios, values, rtol=1.e-13, atol=1.e-15)
    np.testing.assert_allclose(fit.covariances, cov, rtol=1.e-13, atol=0.)
    low, high, interpolation_error = cells
    lower, rows, nodes = [], [], []
    for obs, c in zip(values, cov, strict=True):
        # Each bilinear prediction lies inside its four corner extrema. For each
        # coordinate i, chi-square is at least residual_i**2 / covariance_ii.
        gap = np.maximum(0., np.maximum(low-obs, obs-high))
        lower.append(np.min(np.max(gap**2 / np.diag(c), axis=1)))
        row, count = _posterior(grid, obs, c)
        rows.append(row)
        nodes.append(count)
    if rows[0].keys() != fit.results.keys():
        raise ValueError("Unexpected JY22 result columns")
    errors = {}
    for field, actual in fit.results.items():
        computed = np.array([row[field] for row in rows], dtype=actual.dtype)
        if actual.dtype.kind == "i":
            np.testing.assert_array_equal(actual, computed)
        else:
            np.testing.assert_allclose(actual, computed, rtol=1.e-10, atol=1.e-11, equal_nan=False, err_msg=field)
            errors[field] = float(np.max(np.abs(actual-computed)))
    lower = np.asarray(lower)
    if np.any(lower > fit.results["chi2_min"] + 1.e-8):
        raise ValueError("Source-cell bound exceeds the sampled minimum")
    report = dict(spectra=len(rows), cells=len(low), interpolation_max_abs=interpolation_error,
                  ratios_max_abs=float(np.max(np.abs(fit.ratios-values))),
                  covariance_max_abs=float(np.max(np.abs(fit.covariances-cov))),
                  results_max_abs=errors, lower_bound_above_25=int((lower > 25).sum()),
                  one_nonzero_weight=nodes.count(1))
    return report, lower, np.asarray(nodes)
