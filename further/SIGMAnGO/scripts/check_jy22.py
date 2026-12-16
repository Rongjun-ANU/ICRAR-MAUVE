"""Check IC3392 JY22 against the original pipeline and an independent posterior calculation."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import jy22
from sigmango.models.inputs import BinSpectra, LINE_NAMES
from sigmango.pipeline import sources

from . import jy22_diagnostics as audit, model_product_check as products
from .check_baseline import checked_path
from .check_model_compatibility import BASELINE, DEPENDENCIES_SHA256, inputs
from .check_model_inputs import check_inputs, exact, save_arrays
from .fresh_control import capture
from .model_batch import native_inputs
from .model_control import control_inputs, driver, reference
from .reference_pairs import load_selection


REGIONS = ("HII", "SF")


def grids(root, original):
    """Use the frozen driver settings and grid construction after reference() checks their hashes."""
    path = root / "references/runtime/20261214-v1/model_dependencies.json"
    if digest(path) != DEPENDENCIES_SHA256:
        raise ValueError("Changed model reference")
    expected = json.loads(path.read_text())["jy22"]["details"]
    ns = vars(original).copy()
    exec(driver(410, 421), ns)
    ns["JY22_GRID_PATH"] = CHECKOUT / ns["JY22_GRID_RELATIVE_PATH"]
    exec(driver(4127, 4144), ns)
    old = ns["JY22_GRID"]
    if (old.sha256 != expected["grid"]["sha256"] or old.sha256 != jy22.GRID_SHA256
            or ns["JY22_ERROR_INFLATION"] != 1. or original.JY22_DEPLETION_OFFSET_DEX != jy22.DEPLETION
            or original.JY22_EMPIRICAL_CHI2_MAX != jy22.CHI2_MAX):
        raise ValueError("Changed JY22 model or inference settings")
    native = jy22.load_grid()
    checks = {k: exact(k, ref, new) for k, ref, new in [
        ("oh_pre", old.o_h, native.oh_pre), ("log_u", old.log_u, native.log_u),
        ("ratios", old.model_ratios, native.ratios)]}
    return old, native, checks


def compare_fit(original, grid, control, fit):
    """Compare measurements before fitting as well as every field in the output."""
    ratios = original.build_jy22_ratio_spectra(control)
    checks = dict(bin_ids=exact("BINID", control.bin_ids, fit.bin_ids),
                  ratios=exact("N2 S2 R3", ratios.log_ratios, fit.ratios),
                  covariances=exact("covariance", ratios.covariances, fit.covariances))
    old = original.run_jy22_spectra(grid, ratios)
    if old.failures or fit.failures or old.results.keys() != fit.results.keys():
        raise ValueError(f"Unexpected IC3392 fields or failures: {old.failures[:2]}, {fit.failures[:2]}")
    checks["fields"] = {k: exact(k, old.results[k], v) for k, v in fit.results.items()}
    return checks, old.results


def aperture_spectra(layers, raw, ns, original):
    """Use one set of eligible pixels per region for all six observed lines."""
    records, summed, control = {}, [], []
    for region in REGIONS:
        old = original.integrate_line_maps(ns["model_raw_flux_maps"], ns["model_raw_error_maps"],
                                           ns["mask_" + region], binid_map=ns["gas_binid_map"])
        mask = layers[region] & (raw.rows >= 0)
        exact(region, old.valid_mask, mask)
        rows = raw.rows[mask]
        n_bins = len(np.unique(rows))
        if not len(rows) or (len(rows), n_bins) != (old.n_pixels, old.n_bins):
            raise ValueError(f"Unexpected {region} aperture")
        values = np.asarray([[raw.spectra.fluxes[rows, j].sum() for j in range(6)],
                             [np.sqrt(np.sum(raw.spectra.errors[rows, j]**2)) for j in range(6)]])
        original_values = np.array([[d[k] for k in LINE_NAMES] for d in (old.fluxes, old.errors)])
        exact("raw aperture sums", original_values, values)
        summed.append(values)
        control.append(original_values)
        records[region] = dict(pixels=len(rows), bins=n_bins, raw=values.tolist())

    def batch(cls, data):
        f, e = np.stack(data, axis=1)
        return cls(np.arange(len(data)), f, e, np.array([r["pixels"] for r in records.values()]))

    return records, batch(BinSpectra, summed), batch(original.BinSpectra, control)


def counts(values, selected):
    flag = values["flag"][selected]
    ok = values["fit_ok"][selected] == 1
    valid = values["valid"][selected] == 1
    codes, n = np.unique(flag, return_counts=True)
    return dict(bins=len(flag), valid=int(valid.sum()), fit_ok=int(ok.sum()),
                valid_poor=int((valid & ~ok).sum()), fit_ok_no_edge=int((ok & ((flag & 3) == 0)).sum()),
                oh_edge=int(np.count_nonzero(flag & 1)), log_u_edge=int(np.count_nonzero(flag & 2)),
                flags={str(k): int(v) for k, v in zip(codes, n, strict=True)})


def statistics(fit, layers):
    old = fit.batch.legacy_counts > 0
    result = dict(all=counts(fit.results, slice(None)), historical=counts(fit.results, old),
                  extra=counts(fit.results, ~old))
    for k in REGIONS:
        rows = fit.batch.rows[layers[k] & (fit.batch.rows >= 0)]
        result[k] = dict(**counts(fit.results, np.unique(rows)), pixels=len(rows),
                         pixels_fit_ok=int(np.sum(fit.results["fit_ok"][rows] == 1)))
    return result


def check(root, band, controls, scratch, folder):
    """Compare full and historical spatial selections and independent integrated fits."""
    record = fingerprint(sources())
    graph, original, _ = reference(root)
    bins, layers, models = native_inputs(root, band, graph)
    ns = control_inputs(root, band, controls, graph, original)
    input_checks, current = check_inputs(bins, layers, models, ns, original)
    inputs(root / "work" / BASELINE, band)  # Verify P5.18 inputs against the pinned receipt.
    saved = root / "work" / BASELINE / f"{band}-inputs.npz"
    with np.load(saved, allow_pickle=False) as data:
        for name in current:
            if name.startswith("raw_"):
                exact(name, data[name], current[name])
    old_grid, grid, grid_checks = grids(root, original)
    cells = audit.check_surface(grid)
    gate = "MODEL_RAW_INPUT_OK"
    full = original.extract_unique_bin_spectra(ns["gas_binid_map"], layers[gate],
                                               ns["model_raw_flux_maps"], ns["model_raw_error_maps"])
    fit = jy22.fit_spatial(models)
    spatial, target = compare_fit(original, old_grid, full, fit)
    spatial["statistics"] = statistics(fit, layers)
    spatial["audit"], lower, nodes = audit.verify(models.raw.spectra, fit, grid, cells)
    print(band, "checked spatial results", spatial["statistics"]["all"], flush=True)

    records, sums, control = aperture_spectra(layers, models.raw, ns, original)
    integrated = jy22.fit_integrated(sums)
    aperture_checks, _ = compare_fit(original, old_grid, control, integrated)
    aperture_checks["audit"], bounds, weights = audit.verify(sums, integrated, grid, cells)
    for i, region in enumerate(REGIONS):
        records[region].update(ratios=integrated.ratios[i].tolist(), covariance=integrated.covariances[i].tolist(),
                               chi2_lower_bound=float(bounds[i]), nonzero_weights=int(weights[i]),
                               results={k: v[i].item() for k, v in integrated.results.items()})
    print(band, "checked integrated spectra, chi-square bounds", bounds, flush=True)

    gas, layout, trial = products.trial_product(
        root, band, scratch, layers, fit.images(), method="jy22", recipe=jy22.recipe(),
        gate=gate, flags=set(jy22.INTEGERS.values()))
    archive = checked_path(root, graph["files"][band + ".gas_reference"])
    shared = original.broadcast_bin_results(ns["gas_binid_map"], fit.bin_ids, target,
                                             integer_fields=set(original.JY22_INTEGER_FIELDS))
    comparisons = products.views(archive, gas, layout, shared, jy22.IMAGES, ns,
                                 gate=gate, legacy_gate="model_raw_input_valid", method="jy22", lines=(3840, 3871))
    if record != fingerprint(sources()) or digest(jy22.GRID_PATH) != jy22.GRID_SHA256:
        raise ValueError("Changed native code or JY22 grid")
    identity = dict(band=band, source=record, script=digest(__file__), audit_script=digest(audit.__file__),
                    product_script=digest(products.__file__), recipe=jy22.recipe(), baseline=BASELINE,
                    reference=digest(archive), inputs=digest(saved), raw_batch=fingerprint(models.raw.summary()),
                    capture=digest(controls / f"{band}-gas.npz"))
    arrays = dict(bin_ids=fit.bin_ids, ratios=fit.ratios, covariances=fit.covariances, **fit.results,
                  chi2_lower_bound=lower, nonzero_weights=nodes,
                  evidence=np.asarray(json.dumps(identity, allow_nan=False)))
    checksum = save_arrays(folder / f"{band}-spatial.npz", arrays)
    report = dict(**identity, spatial_sha256=checksum, pixels=int(layers[gate].sum()),
                  input_checks=input_checks["raw"], grid=grid_checks, spatial=spatial, trial=trial,
                  comparisons=comparisons, integrated=records, aperture_checks=aperture_checks)
    with (folder / f"{band}-check.json").open("x") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    return report


def run(root, band, folder, *, controls=None):
    for suffix in ("spatial.npz", "check.json"):
        path = folder / f"{band}-{suffix}"
        if path.exists():
            raise FileExistsError(path)
    with TemporaryDirectory(prefix="check-jy22-") as td:
        scratch = Path(td)
        if controls is None:
            graph, recipe = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
            capture(root, graph, recipe, band, "gas", scratch)
            controls = scratch
        return check(root, band, controls, scratch, folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--folder", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.workspace, args.band, args.folder)
    print(args.band, "verified", len(result["spatial"]["fields"]), "fields and both apertures")
