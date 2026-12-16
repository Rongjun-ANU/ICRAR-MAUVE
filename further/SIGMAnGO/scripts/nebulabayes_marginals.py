"""Reconstruct IC3392 estimates from the package PDFs without using its result table."""

import numpy as np

from sigmango.models.compatibility import make_hii_model, model_runtime

from .check_model_inputs import exact


AXES = (("log U", "log_u", 2), ("log P/k", "log_pk", 4), ("12 + log O/H", "o_h", 1))
LINES = ("Hbeta", "OIII5007", "Halpha", "NII6583", "SII6716", "SII6731")


def _marginal(x, pdf):
    """Independent quadrature weights and a discrete, outward-rounded central interval."""
    dx = np.diff(x)
    weights = (np.r_[0., dx] + np.r_[dx, 0.]) * pdf
    mean = np.dot(weights, x) / weights.sum()
    peak = int(np.argmax(pdf))
    area = np.cumsum(dx * (pdf[1:] + pdf[:-1]))
    cdf = np.r_[0., area / area[-1]]
    left = np.searchsorted(cdf, .16, side="left") - 1
    right = np.searchsorted(cdf, .84, side="right")
    lo = x[left] if left > 0 else -np.inf
    hi = x[right] if right < len(x) - 1 else np.inf
    # Strict maxima, allowing a peak on either endpoint.
    peaks = np.sum((pdf > np.r_[-np.inf, pdf[:-1]]) & (pdf > np.r_[pdf[1:], -np.inf]))
    return mean, peak, lo, hi, int(peaks)


def _row(model, flux, error):
    ratios = flux / flux[0]
    sigma = ratios * np.sqrt((error / flux)**2 + (error[0] / flux[0])**2)
    posterior = model(ratios, sigma, list(LINES), norm_line="Hbeta", deredden=False,
                      likelihood_lines=None, prior="Uniform", verbosity="ERROR").Posterior
    row = dict(flag=0, n_localmax=0, valid=1)
    indices = []
    for param, stem, bit in AXES:
        axis = model.Interpd_grids.paramName2paramValueArr[param]
        density = posterior.marginalised_1D[param]
        mean, index, lo, hi, peaks = _marginal(axis, density)
        indices.append(index)
        row[stem] = mean
        row[stem + "_mode"] = axis[index]
        row[stem + "_ci68_low"] = lo
        row[stem + "_ci68_high"] = hi
        edge = index <= 2 or index >= len(axis) - 4
        closed = np.isfinite([lo, hi]).all()
        row[stem + "_reliable"] = int(closed and not edge and np.isfinite(mean))
        row["valid"] &= int(np.isfinite([mean, axis[index]]).all())
        row["n_localmax"] = max(row["n_localmax"], peaks)
        if edge:
            row["flag"] |= bit
        if not closed:
            row["flag"] |= 8

    # Sample the model at the three individual modes. No grid-error term in this diagnostic.
    grids = model.Interpd_grids.grids["Hbeta_norm"]
    prediction = np.array([grids[line][tuple(indices)] for line in LINES])
    ratio_errors = np.hypot(error / flux[0], ratios * (error[0] / flux[0]))
    row["chi2_red"] = np.sum(((ratios - prediction) / ratio_errors)**2) / (len(LINES) - 1 - len(AXES))
    return row


def verify(spectra, values, *, label):
    """Only quadrature summation and the regrouped chi-square permit roundoff."""
    with model_runtime("NebulaBayes") as runtime:
        model = make_hii_model(runtime, LINES, interpd_grid_shape=(40, 20, 160),
                               interp_order=1, grid_error=.10)
        rows = []
        for i, (f, e) in enumerate(zip(spectra.fluxes, spectra.errors, strict=True), 1):
            rows.append(_row(model, f, e))
            if i % 1000 == 0:
                print(label, i, "posterior checks", flush=True)
    if values.keys() != rows[0].keys():
        raise ValueError("Invalid NebulaBayes fields")
    errors = {}
    for key, saved in values.items():
        expected = np.asarray([row[key] for row in rows], dtype=saved.dtype)
        if key in {"o_h", "log_u", "log_pk", "chi2_red"}:
            np.testing.assert_allclose(saved, expected, atol=0, rtol=128*np.finfo(float).eps,
                                       equal_nan=False, err_msg=key)
            errors[key] = float(np.max(np.abs(expected - saved)))
        else:
            exact(key, expected, saved)
    return dict(spectra=len(rows), max_abs=errors, exact_fields=len(values) - len(errors))
