"""Localise differences between the archive and the pinned driver, without changing either."""

import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from .check_baseline import checked_path
from .compare_products import compare_image
from .reference_pairs import load_selection, mean_per_bin
from .reference_support import binned_values


def decimal_values(values, operation):
    """Round one high-precision elementary operation back to float64 at the same point."""
    if operation not in ("log10", "power10"):
        raise ValueError("Unknown operation")
    finite = np.isfinite(values)
    unique, index = np.unique(values[finite], return_inverse=True)
    result = values.copy()
    with localcontext() as ctx:
        ctx.prec = 70
        def evaluate(x):
            x = Decimal.from_float(float(x))
            return float(x.log10() if operation == "log10" else Decimal(10) ** x)
        result[finite] = np.asarray([evaluate(v) for v in unique])[index]
    return result


def step_count(left, right):
    """Maximum representable float64 steps within a sign, with identical coverage."""
    a, b = np.asarray(left, dtype="f8"), np.asarray(right, dtype="f8")
    if (a.shape != b.shape or not np.array_equal(np.isnan(a), np.isnan(b))
            or not np.array_equal(np.isinf(a), np.isinf(b))
            or np.any((np.signbit(a) != np.signbit(b)) & ~np.isnan(a))):
        raise ValueError("Changed signs or coverage")
    valid = np.isfinite(a)
    return int(np.abs(a[valid].view("i8") - b[valid].view("i8")).max(initial=0))


def check_run(root, graph, run):
    def read(role, names):
        path = checked_path(root, graph["files"][run + "." + role])
        with fits.open(path, do_not_scale_image_data=True) as hdus:
            return {key: hdus[key].data.copy() for key in names}

    mass = read("mass_reference", ["BINID", "MAGNITUDE_R_UNCORRECTED"])
    gas = read("gas_reference", ["HA6562_FLUX", "HB4861_FLUX", "HA6562_FLUX_ERR",
                                 "V_STARS2", "GAS_E_BV_BD", "GAS_E_BV_BD_ERR",
                                 "HA6562_FLUX_CORR", "HA6562_FLUX_ERR_CORR"])
    ew = read("ew_reference", ["OBS_R_FLUX", "CONT_HA_RBAND", "PSEUDO_EWHA", "OBS_HA6562_FLUX"])
    bins = mass["BINID"]
    with fits.open(checked_path(root, graph["files"][run + ".mask"])) as hdus:
        keep = hdus["MASKFILE"].data["MASK"].reshape(bins.shape) == 0
    ha, hb, err, vel = [binned_values(bins, gas[key], keep)
                        for key in ("HA6562_FLUX", "HB4861_FLUX", "HA6562_FLUX_ERR", "V_STARS2")]
    with np.errstate(invalid="ignore", divide="ignore"):
        bd = ha / hb
    bd[~np.isfinite(bd) & np.isfinite(vel)] = 2.86
    ratio = np.maximum(bd, 2.86) / 2.86
    # Preserve the operation order of SFR+Z.py and proxy_EWHa.py.
    x, y = np.array([.6562]), np.array([.4861])
    ka = (2.659 * (-1.857 + 1.040/x) + 4.05)[0]
    kb = (2.659 * (-2.156 + 1.509/y - .198/y**2 + .011/y**3) + 4.05)[0]
    coef = 2.5 / (kb - ka)
    magnitude = (22.5 - mass["MAGNITUDE_R_UNCORRECTED"]) / 2.5
    report = {}
    for method in ("numpy", "decimal"):
        log = np.log10(ratio) if method == "numpy" else decimal_values(ratio, "log10")
        ebv = coef * log
        exponent = .4 * ka * ebv
        scale = 10**exponent if method == "numpy" else decimal_values(exponent, "power10")
        term = np.abs(ha * scale) * np.log(10.) * .4 * np.abs(ka) * gas["GAS_E_BV_BD_ERR"]
        flux_err = np.sqrt((err * scale)**2 + term**2)
        nmgy = 10**magnitude if method == "numpy" else decimal_values(magnitude, "power10")
        r = mean_per_bin(bins, nmgy)
        cont = r * 3.631e-29 * 2.99792458e18 / (6562.8**2)
        pseudo = np.divide(ew["OBS_HA6562_FLUX"] * 1e-20, cont,
                           out=np.full_like(cont, np.nan), where=cont > 0)
        calculations = dict(GAS_E_BV_BD=ebv, HA6562_FLUX_CORR=ha * scale,
                            HA6562_FLUX_ERR_CORR=flux_err, OBS_R_FLUX=r,
                            CONT_HA_RBAND=cont, PSEUDO_EWHA=pseudo)
        report[method] = {}
        for name, values in calculations.items():
            original = gas[name] if name in gas else ew[name]
            report[method][name] = dict(compare_image(original, values),
                                        max_steps=step_count(original, values))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    graph, _ = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    print(json.dumps({band: check_run(root, graph, band) for band in ("7000", "8900")},
                     indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
