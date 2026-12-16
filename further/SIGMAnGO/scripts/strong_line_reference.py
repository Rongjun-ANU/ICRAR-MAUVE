"""Independent total-only control. Execute no driver I/O or other analysis blocks."""

import ast
from functools import lru_cache
from hashlib import sha256
import re

import numpy as np
from astropy.io import fits

from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.lines import bin_mean

from .check_baseline import DRIVER
from . import integrated

TOL = 1.e-13


@lru_cache(maxsize=1)
def _blocks():
    path = CHECKOUT / "SFR+Z.py"
    source = path.read_bytes()
    if sha256(source).hexdigest() != DRIVER:
        raise ValueError("Review changed SFR+Z.py before using the pinned line ranges")
    tree = ast.parse(source)

    def select(test):
        body = [node for node in tree.body if test(node)]
        return compile(ast.Module(body=body, type_ignores=[]), str(path), "exec")

    helpers = select(lambda n: (
        isinstance(n, ast.FunctionDef) and
        (n.lineno in (918, 1240, 1603, 1624, 2765) or 1386 <= n.lineno <= 1574 or 2305 <= n.lineno <= 2860)
    ) or (isinstance(n, ast.Assign) and
          (n.lineno in (1382, 1454, 1517) or 2134 <= n.lineno <= 2139 or 2142 <= n.lineno <= 2147)))
    sums = select(lambda n: 5850 <= n.lineno <= 5863)
    correction_and_fits = select(lambda n: 5865 <= n.lineno <= 6088)
    return helpers, sums, correction_and_fits


def original_maps(gas, bins, keep):
    """Reconstruct the original collapse independently of read_gas for the native control."""
    scope = dict(np=np)
    exec(_blocks()[0], scope)
    ids = np.where(np.isfinite(bins) & (bins >= 0), bins, -1).astype(int)
    raw = {}
    with fits.open(gas, mode="readonly") as hdus:
        for name in LINE_NAMES:
            pair = []
            for suffix in ("_FLUX", "_FLUX_ERR"):
                key = name + suffix
                values = scope["collapse_map_to_spatial_bins"](hdus[key].data, ids, key)
                pair.append(np.where(keep, values, np.nan))
            raw[name] = tuple(pair)
    return raw


def _difference(actual, expected, name, *, absolute=False):
    if actual is None and np.isnan(expected):
        return None
    if (actual is None or not np.isfinite(actual) or not np.isfinite(expected)
            or not np.isclose(actual, expected, atol=TOL if absolute else 0., rtol=0. if absolute else TOL)):
        raise ValueError(f"Different {name}: {actual} vs {expected}")
    return float(abs(actual - expected))


def _metrics(deltas):
    finite = [x for x in deltas if x is not None]
    return dict(finite=len(finite), missing=len(deltas)-len(finite), max_abundance_delta=max(finite, default=None))


def compare(raw, spec, results):
    """Check each scalar before the original driver overwrites its raw errors."""
    helpers, sums, fit = _blocks()
    scope = dict(np=np)
    exec(helpers, scope)
    for name in LINE_NAMES:
        scope["k_" + name] = scope["calzetti_k"](float(name[-4:])/1.e4)
        scope[name + "_FLUX"], scope[name + "_FLUX_ERR"] = raw[name]
    exec(sums, scope)
    for name in LINE_NAMES:
        for value, suffix in zip(spec.raw[name], ("_FLUX_total", "_FLUX_ERR_total"), strict=True):
            _difference(value, scope[name + suffix], name + suffix)
    with np.errstate(all="ignore"):
        exec(fit, scope)
    for name in LINE_NAMES:
        for value, suffix in zip(spec.corrected[name], ("_FLUX_corr_total", "_FLUX_ERR_total"), strict=True):
            _difference(value, scope[name + suffix], name + suffix)
    for value, key in ((spec.decrement, "BD_total"), (spec.ebv, "E_BV_BD_total"),
                       (spec.ebv_error, "E_BV_BD_total_ERR")):
        _difference(value, scope[key], key)

    deltas, errors = [], []
    for method, item in results.items():
        label = method.replace("-", "_").replace("Combined", "COMBINED")
        base = "O_H_" + label + "_total"
        v = item["values"]
        deltas.append(_difference(v["o_h"], scope[base], method, absolute=True))
        if method.endswith("-C20"):
            errors.append(_difference(v["o_h_err"], scope[base + "_ERR"], method + " error"))
    v = results["Combined-C20"]["values"]
    if (len(deltas) != 14 or len(errors) != 7 or v["n_methods"] != scope["O_H_COMBINED_C20_total_NMETHODS"]
            or v["dominant"] != scope["O_H_COMBINED_C20_total_METHOD"]):
        raise ValueError("Incomplete methods or different C20 diagnostics")
    return dict(**_metrics(deltas), errors=sum(x is not None for x in errors),
                max_error_delta=max((x for x in errors if x is not None), default=None))


def compare_log(text, results):
    """Compare the logged total block, keeping HII and SF out of this control."""
    pattern = r"^\[O/H\] (\S+): Total metallicity in total region:\s*([^\s]+)([^\n]*)$"
    entries = re.findall(pattern, text, re.MULTILINE)
    if len(entries) != 14 or {r[0] for r in entries} != set(results):
        raise ValueError("Expected a unique total block of 14 methods")
    deltas = []
    for method, scalar, suffix in entries:
        v = results[method]["values"]
        deltas.append(_difference(v["o_h"], float(scalar), method, absolute=True))
        if method == "Combined-C20":
            labels = ("O3N2", "O3S2", "RS32", "R3", "N2", "S2")
            main = "none" if v["dominant"] == -1 else labels[v["dominant"]]
            if suffix.strip() != f"(weighted {v['n_methods']} methods; dominant {main})":
                raise ValueError("Different logged C20 count or dominant index")
    return _metrics(deltas)


def archive_totals(branch):
    """Check the 7000 inherited inputs and log snapshot. Never export survey measurements."""
    comparisons, missing, inputs = {}, {}, {}
    for log in sorted((branch / "sfr_logs").glob("*.log")):
        cube = log.stem
        refit = cube + "_SFH16"
        gas = branch / cube / (cube + "_gas_bin_maps_further.fits")
        spatial = branch / refit / (refit + "_spatial_binning_maps_further.fits")
        mask = branch / cube / (cube + "_mask.fits")
        with fits.open(spatial) as f, fits.open(mask) as m, fits.open(gas) as g:
            bins = f["BINID"].data
            keep = m["MASKFILE"].data["MASK"].reshape(bins.shape) == 0
            if g[0].header["DUSTLAW"] != "calzetti":
                raise ValueError(f"Different archived dust law for {cube}")
            raw = {line: tuple(np.where(keep, bin_mean(g[line + suffix].data, bins,
                                                       preserve_missing=True), np.nan)
                               for suffix in ("_FLUX", "_FLUX_ERR")) for line in LINE_NAMES}
        spec = integrated.summed_spectrum(raw)
        results = integrated.strong_lines(spec)
        comparisons[cube] = compare_log(log.read_text(), results)
        for name, item in results.items():
            if item["values"]["o_h"] is None:
                missing[name] = missing.get(name, 0) + 1
        inputs[cube] = dict(log=digest(log), mask=digest(mask), spatial=digest(spatial), gas=digest(gas))
    if not comparisons:
        raise ValueError("No 7000 total logs")
    return dict(cubes=len(comparisons), finite=sum(r["finite"] for r in comparisons.values()),
                missing_by_method=missing, max_abundance_delta=max(r["max_abundance_delta"] for r in comparisons.values()),
                input_sha256=fingerprint(inputs))
