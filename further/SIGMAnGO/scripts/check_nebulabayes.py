"""IC3392 verification of all NebulaBayes fields, signed limits and aperture fits."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from sigmango.io.provenance import digest, fingerprint
from sigmango.models import nebulabayes as nb
from sigmango.models.inputs import BinSpectra, LINE_NAMES
from sigmango.pipeline import sources

from . import model_product_check, nebulabayes_marginals, nebulabayes_spatial
from .check_baseline import checked_path
from .check_model_compatibility import BASELINE, legacy_hii, package_tree
from .check_model_inputs import exact
from .check_pyqz import _original_functions, _sums
from .fresh_control import capture
from .model_batch import native_inputs
from .model_control import control_inputs, reference
from .reference_pairs import load_selection


def read_batch(root, band, models, folder):
    control = folder / f"{band}-control.npz"
    target = nebulabayes_spatial.expected(root, band, models, control)
    batch = models.for_method("nebulabayes")
    with np.load(folder / f"{band}-spatial.npz", allow_pickle=False) as data:
        if (set(data.files) != {*nb.IMAGES, "evidence", "bin_ids"} or
                json.loads(data["evidence"].item()) != nebulabayes_spatial.evidence(band, models, control)):
            raise ValueError("Stale native NebulaBayes comparison")
        ids = data["bin_ids"]
        exact("native BINID", batch.spectra.bin_ids, ids)
        values = {k: data[k] for k in nb.IMAGES}
    checks = {k: exact(k, target[k], v) for k, v in values.items()}
    return nb.NebulaBayesFit(ids, values, (), batch), checks, target


def statistics(values):
    flags, counts = np.unique(values["flag"], return_counts=True)
    params = {}
    for key, (_, bit) in nb.PARAMETERS.items():
        lo, hi = values[key + "_ci68_low"], values[key + "_ci68_high"]
        if not np.all(lo <= hi) or np.isposinf(lo).any() or np.isneginf(hi).any():
            raise ValueError(f"Invalid IC3392 interval for {key}")
        params[key] = dict(reliable=int(np.sum(values[key + "_reliable"] == 1)),
                           lower_open=int(np.isneginf(lo).sum()), upper_open=int(np.isposinf(hi).sum()),
                           mode_in_edge_zone=int(np.count_nonzero(values["flag"] & bit)))
    reliable = np.logical_and.reduce([values[k + "_reliable"] == 1 for k in params])
    return dict(bins=len(reliable), valid=int(np.sum(values["valid"] == 1)),
                parameters=params, all_reliable=int(reliable.sum()),
                flags={str(k): int(v) for k, v in zip(flags, counts, strict=True)})


def _number(value):
    # Strict JSON has no number for an open limit. Keep direction distinct from a missing value.
    if np.isposinf(value):
        return "+inf"
    if np.isneginf(value):
        return "-inf"
    return value.item() if np.isfinite(value) else None


def integrated(root, layers, models, ns, original):
    correct, _ = _original_functions(original)
    reports, rows = {}, []
    for region in ("HII", "SF"):
        old = original.integrate_line_maps(ns["model_raw_flux_maps"], ns["model_raw_error_maps"],
                                           ns["mask_" + region], binid_map=ns["gas_binid_map"])
        n, bins, raw, corrected, dust = _sums(models.raw, layers[region])
        if (n, bins) != (old.n_pixels, old.n_bins):
            raise ValueError(f"Changed {region} aperture")
        exact(region, old.valid_mask, layers[region] & (models.raw.rows >= 0))
        exact("raw sums", [[d[k] for k in LINE_NAMES] for d in (old.fluxes, old.errors)], raw)
        target = correct(old)
        exact("integrated Balmer correction", [target["ebv"], target["ebv_error"]], dust)
        exact("corrected spectra", [target["fluxes"], target["errors"]], corrected)
        rows.append(corrected)
        reports[region] = dict(pixels=n, bins=bins, raw=raw.tolist(), corrected=corrected.tolist(),
                               ebv=float(dust[0]), ebv_error=float(dust[1]))

    spectra = BinSpectra(np.arange(len(rows)), np.array(rows)[:, 0], np.array(rows)[:, 1],
                         np.array([r["pixels"] for r in reports.values()]))
    with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
        original_run = pool.submit(legacy_hii, root, spectra)
        fit = nb.fit_integrated(spectra)
        target, failures = original_run.result()
    if failures or fit.failures or target.keys() != fit.results.keys():
        raise ValueError(f"Unexpected integrated failure: {failures}, {fit.failures}")
    pdf = nebulabayes_marginals.verify(spectra, fit.results, label="aperture")
    for i, record in enumerate(reports.values()):
        record["comparison"] = {k: exact(k, target[k][i:i+1], v[i:i+1]) for k, v in fit.results.items()}
        record["results"] = {k: _number(v[i]) for k, v in fit.results.items()}
    return reports, pdf


def check(root, band, folder, controls, scratch):
    graph, original, _ = reference(root)
    _, layers, models = native_inputs(root, band, graph)
    ns = control_inputs(root, band, controls, graph, original)
    fit, fields, target = read_batch(root, band, models, folder)
    code, installed = fingerprint(sources()), fingerprint(package_tree("NebulaBayes"))
    stats = statistics(fit.results)
    historical = fit.batch.legacy_counts > 0
    extras = statistics({k: col[~historical] for k, col in fit.results.items()})
    apertures, aperture_pdf = integrated(root, layers, models, ns, original)
    print(band, "integrated results", {k: v["results"] for k, v in apertures.items()}, flush=True)
    gate = "MODEL_CORR_INPUT_OK"
    flags = {"NB_FLAG", "NB_VALID", "NB_OH_RELIABLE", "NB_LOGU_RELIABLE", "NB_LOGPK_RELIABLE"}
    gas, layout, trial = model_product_check.trial_product(
        root, band, scratch, layers, fit.images(), method="nebulabayes", recipe=nb.recipe(),
        gate=gate, flags=flags)
    archive = checked_path(root, graph["files"][band + ".gas_reference"])
    shared = original.broadcast_bin_results(ns["gas_binid_map"], fit.bin_ids, target,
                                             integer_fields=set(original.NB_INTEGER_FIELDS))
    comparisons = model_product_check.views(
        archive, gas, layout, shared, nb.IMAGES, ns, gate=gate, legacy_gate="model_corrected_input_valid",
        method="nebulabayes", lines=(3805, 3837))
    print(band, "checked all temporary images and archived selections", flush=True)
    spatial_pdf = nebulabayes_marginals.verify(fit.batch.spectra, fit.results, label=band)
    if code != fingerprint(sources()) or installed != fingerprint(package_tree("NebulaBayes")):
        raise ValueError("Native source or package changed during the check")
    return dict(band=band, baseline=BASELINE, source=code, installed=installed, script=digest(__file__),
                pdf_script=digest(nebulabayes_marginals.__file__), product_script=digest(model_product_check.__file__),
                capture=digest(controls / f"{band}-gas.npz"), reference=digest(archive),
                spatial=digest(folder / f"{band}-spatial.npz"), control=digest(folder / f"{band}-control.npz"),
                pixels=int(layers[gate].sum()), historical=int(historical.sum()), extra=extras, **stats,
                fields=fields, comparisons=comparisons, trial=trial, lines=list(LINE_NAMES),
                integrated=apertures, spatial_pdf=spatial_pdf, integrated_pdf=aperture_pdf)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--folder", type=Path, required=True)
    args = parser.parse_args()
    output = args.folder / f"{args.band}-check.json"
    if output.exists():
        parser.error("Choose a new comparison directory")
    graph, recipe = load_selection(args.workspace, "IC3392-20261214-v1", "20261214-v1")
    with TemporaryDirectory(prefix="check-nebulabayes-") as tmp:
        scratch = Path(tmp)
        capture(args.workspace, graph, recipe, args.band, "gas", scratch)
        result = check(args.workspace, args.band, args.folder, scratch, scratch)
    with output.open("x") as stream:
        json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print(args.band, result["bins"], "bins, 19 fields and two integrated apertures checked")


if __name__ == "__main__":
    main()
