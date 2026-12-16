"""Replay a failed integrated pyqz contour on the original local KDE mesh."""

import numpy as np

from .pyqz import DIAGNOSTIC, DRAWS, FLAG_LEVEL, GRID, LOG_C, QUANTITIES


def _interpolate(runtime, data):
    from scipy.stats import truncnorm

    # Draw in native order. Both ratios share the same [S II] realisation.
    sampled = np.empty((DRAWS + 1, 3))
    for index, (value, error) in enumerate(data.reshape(3, 2)):
        sampled[0, index] = value
        sampled[1:, index] = truncnorm(-value / error, np.inf, loc=value, scale=error).rvs(DRAWS)
    ratios = [np.log10(sampled[:, j] / sampled[:, 1]) for j in (0, 2)]
    coeffs = runtime.pyqzm.diagnostics[DIAGNOSTIC]["coeffs"]
    points = np.column_stack([
        np.asarray(runtime.interp_qz(q, ratios, DIAGNOSTIC, coeffs=coeffs, **GRID), dtype=float).ravel()
        for q in QUANTITIES
    ])
    if points.shape != (DRAWS + 1, 2):
        raise ValueError("Unexpected pyqz interpolation shape")
    if not np.all(np.isfinite(points[0])):
        raise ValueError("Central diagnostic ratios are outside the pyqz grid")
    keep = np.all(np.isfinite(points[1:]), axis=1)
    if keep.sum() < 3:
        raise ValueError("Fewer than three joint draws inside the grid")
    offgrid = np.round(100. * np.count_nonzero(~keep) / DRAWS, 1)
    return points[0], points[1:][keep], offgrid


def _contour(metadata, estimates):
    import contourpy
    from matplotlib.path import Path
    from statsmodels.nonparametric.kernel_density import KDEMultivariate

    widths = 1.06 * np.std(estimates, axis=0) * len(estimates)**(-1. / 6.)
    if not np.all(np.isfinite(widths) & (widths > 0.)):
        raise ValueError("Nonpositive or nonfinite adaptive KDE bandwidth")
    axes = []
    for j, name in enumerate(QUANTITIES):
        minimum, maximum = metadata.QZs_lim[metadata.M_version][name]
        lower = max(float(minimum), float(np.min(estimates[:, j])) - 6. * float(widths[j]))
        upper = min(float(maximum), float(np.max(estimates[:, j])) + 6. * float(widths[j]))
        if not np.isfinite([lower, upper]).all() or upper <= lower:
            raise ValueError(f"No finite {name} interval")
        axes.append(np.linspace(lower, upper, 257))

    kernel = KDEMultivariate(data=[estimates[:, 0], estimates[:, 1]], var_type="cc", bw=widths)
    x, y = np.meshgrid(*axes, indexing="xy")
    density = np.asarray(kernel.pdf(np.vstack([x.ravel(), y.ravel()])), dtype=float).reshape(x.shape)
    peak = np.unravel_index(np.nanargmax(density), density.shape)
    if not np.isfinite(density[peak]) or density[peak] <= 0.:
        raise ValueError("Adaptive KDE has no positive peak")
    density /= density[peak]
    generator = contourpy.contour_generator(x=axes[0], y=axes[1], z=density, name="serial")
    lines = generator.lines(float(metadata.PDF_cont_level))
    enclosing = [v for v in lines if Path(v).contains_point((x[peak], y[peak]))]
    if len(enclosing) != 1:
        raise ValueError(f"Expected one contour enclosing the peak, found {len(enclosing)}")
    mean = np.mean(enclosing[0], axis=0)
    error = np.max(np.abs(enclosing[0] - mean), axis=0)
    if not np.all(np.isfinite(mean) & np.isfinite(error) & (error > 0.)):
        raise ValueError("Invalid adaptive contour estimates")
    return mean, error, len(lines)


def recover(runtime, data):
    """Require on-grid central ratios and a resolved contour around the KDE peak."""
    direct, estimates, offgrid = _interpolate(runtime, data)
    mean, error, n_contours = _contour(runtime.pyqzm, estimates)
    digits = "9" if n_contours > 1 else ""
    for j in range(2):
        # One diagnostic has zero direct scatter. Its comparison always fails
        # in the original rule (including 0/0), contributing digits 1 and 3.
        digits += str(2*j + 1)
        if abs(direct[j] - mean[j]) / error[j] > FLAG_LEVEL:
            digits += str(2*j + 2)
    return dict(log_q=mean[0], log_q_err=error[0], log_u=mean[0]-LOG_C, log_u_err=error[0],
                o_h=mean[1], o_h_err=error[1], flag=int(digits), valid=1, rs_offgrid=offgrid)
