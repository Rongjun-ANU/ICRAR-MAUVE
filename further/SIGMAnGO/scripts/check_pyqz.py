"""Verify IC3392 native pyqz maps and a separate pair of integrated fits per band."""

import argparse
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import warnings

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.io.development import development_layout
from sigmango.io.fresh import GAS_INTERNAL_FIELDS, PROFILE, write_product
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import load_schema
from sigmango.models import pyqz
from sigmango.models.compatibility import model_runtime
from sigmango.models.inputs import BinSpectra, LINE_NAMES, NOT_EVALUATED
from sigmango.nebular.extinction import correct_lines
from sigmango.pipeline import _gas_layout, sources

from .check_baseline import MODELS, checked_path
from .check_model_compatibility import BASELINE, inputs, package_tree
from .check_model_inputs import exact
from .compare_products import compare_image
from .fresh_control import capture
from .model_batch import native_inputs
from .model_control import control_inputs, driver, reference
from .reference_pairs import load_selection


def _original_functions(original):
    """Run only after reference() has verified the exact driver and adapter hashes."""
    names = dict(np=np, re=re, GAS_LINE_BASES=original.MODEL_LINE_BASES,
                 MODEL_LINE_BASES=original.MODEL_LINE_BASES)
    for start, end in ((373, 373), (387, 400), (767, 785), (816, 827), (1240, 1252),
                       (1318, 1347), (1382, 1402), (1413, 1427), (3874, 3936)):
        exec(driver(start, end), names)
    settings = {k.removeprefix("PYQZ_").lower(): v for k, v in names.items() if k.startswith("PYQZ_")}
    return names["corrected_integrated_model_spectrum"], settings


def _sums(raw, selection):
    """P5.20A test fixture. Sum over pixels in the original single aperture."""
    rows = raw.rows[selection & (raw.rows >= 0)]
    if not len(rows):
        raise ValueError("Empty IC3392 verification aperture")
    spectra = raw.spectra
    sums = {}
    for j, name in enumerate(LINE_NAMES):
        value = np.sum(spectra.fluxes[rows, j])
        error = np.sqrt(np.sum(np.square(spectra.errors[rows, j])))
        sums[name] = value, error
    ebv, ebv_err, corrected = correct_lines(sums, np.asarray(np.nan))
    return (len(rows), len(np.unique(rows)), np.array(list(sums.values())).T,
            np.array(list(corrected.values())).T, np.asarray([ebv, ebv_err]))


def integrated_check(band, layers, models, ns, original, legacy):
    correct, settings = _original_functions(original)
    regions = ("HII", "SF")
    reports, records, expected, recovered = {}, [], [], []
    for i, region in enumerate(regions):
        old = original.integrate_line_maps(ns["model_raw_flux_maps"], ns["model_raw_error_maps"],
                                           ns["mask_" + region], binid_map=ns["gas_binid_map"])
        n_pixels, n_bins, raw, corrected, dust = _sums(models.raw, layers[region])
        if (n_pixels, n_bins) != (old.n_pixels, old.n_bins):
            raise ValueError(f"{band} {region} aperture counts changed")
        exact(region, old.valid_mask, layers[region] & (models.raw.rows >= 0))
        exact("raw sums", [[values[k] for k in LINE_NAMES] for values in (old.fluxes, old.errors)], raw)
        target = correct(old)
        exact("Balmer correction", [target["ebv"], target["ebv_error"]], dust)
        exact("corrected sums", [target["fluxes"], target["errors"]], corrected)

        spectrum = original.BinSpectra(np.array([i]), target["fluxes"][None, :],
                                       target["errors"][None, :], np.array([n_pixels]))
        fit = original.run_pyqz_spectra(legacy.load_pyqz_compat(), spectrum,
                                        adaptive_kde_fallback=True, **settings)
        if fit.failures:
            raise ValueError(f"Failed IC3392 reference fit for {region}: {fit.failures}")
        expected.append(fit.results)
        if fit.recoveries:
            recovered.append(i)
        records.append(corrected)
        reports[region] = dict(pixels=n_pixels, bins=n_bins, raw=raw.tolist(), corrected=corrected.tolist(),
                               ebv=float(dust[0]), ebv_error=float(dust[1]), recovered=bool(fit.recoveries))

    data = np.array(records)
    apertures = BinSpectra(np.arange(len(regions)), data[:, 0], data[:, 1],
                           np.array([reports[k]["pixels"] for k in regions]))
    state = np.random.get_state()
    # The native mesh can have a zero peak for a very narrow integrated PDF.
    # Keep those diagnostics with the result of the local replay.
    with warnings.catch_warnings(record=True) as diagnostics:
        warnings.simplefilter("always", RuntimeWarning)
        fit = pyqz.fit_integrated(apertures)
    if not all(np.array_equal(a, b) for a, b in zip(state, np.random.get_state(), strict=True)):
        raise ValueError("Integrated fits leaked random state")
    if fit.failures or [i for i, reason in fit.recoveries] != recovered:
        raise ValueError(f"Integrated failure or recovery mismatch: {fit.failures} {fit.recoveries}")
    for i, region in enumerate(regions):
        report = reports[region]
        report["recovery_reason"] = dict(fit.recoveries).get(i)
        report["comparison"] = {k: exact(k, expected[i][k], fit.results[k][i:i+1]) for k in MODELS}
        report["results"] = {k: a[i].item() if np.isfinite(a[i]) else None for k, a in fit.results.items()}
    messages = [f"{w.category.__name__}: {w.message}" for w in diagnostics]
    return reports, messages


def read_batch(root, band, models, path):
    """Validate a long-running fit before reusing it for the map checks."""
    folder = root / "work" / BASELINE
    control = inputs(folder, band)
    if models.corrected.summary() != control.summary():
        raise ValueError("Input mismatch")
    batch = models.for_method("pyqz")
    reference = folder / f"{band}-pyqz.npz"
    with np.load(path, allow_pickle=False) as native, np.load(reference, allow_pickle=False) as saved:
        proof = json.loads(native["evidence"].item())
        if (proof["sources"] != fingerprint(sources()) or proof["band"] != band
                or proof["script"] != digest(CHECKOUT / "scripts/pyqz_spatial.py")
                or proof["reference"] != digest(reference)
                or proof["inputs"] != fingerprint(models.summary())
                or proof["installed"] != fingerprint(package_tree("pyqz"))
                or proof["recipe"] != pyqz.recipe() or proof["failures"] or proof["recoveries"]):
            raise ValueError("Stale spatial pyqz comparison")
        if set(native.files) != {"bin_ids", "evidence", *MODELS}:
            raise ValueError("Unexpected spatial result fields")
        ids = native["bin_ids"]
        exact("BINID", saved["bin_ids"], ids)
        exact("native order", batch.spectra.bin_ids, ids)
        values = {key: native[key] for key in MODELS}
        comparisons = {key: exact(key, saved[key], col) for key, col in values.items()}
        control_maps = {key: saved[key] for key in MODELS}
    return pyqz.PyqzFit(ids, values, (), (), batch), comparisons, control_maps


def central_check(fit):
    """Interpolate the measured ratios directly, independently of the KDE draws."""
    f = fit.batch.spectra.fluxes
    sulphur = f[:, 4] + f[:, 5]
    ratios = [np.log10(f[:, j] / sulphur) for j in (3, 1)]
    with model_runtime("pyqz") as runtime:
        coeffs = runtime.pyqzm.diagnostics[pyqz.DIAGNOSTIC]["coeffs"]
        q, z = [np.asarray(runtime.interp_qz(key, ratios, pyqz.DIAGNOSTIC, coeffs=coeffs,
                                             **pyqz.GRID)).ravel() for key in pyqz.QUANTITIES]
    values = fit.results
    inside = np.isfinite(q) & np.isfinite(z)
    exact("off-grid centres", ~inside, values["flag"] == 8)
    # This equivalence holds on the two control runs. The solver can also
    # return a non-finite contour error for a centre inside the grid.
    exact("IC3392 finite solutions", inside, values["valid"] == 1)
    dq = np.abs(q[inside] - values["log_q"][inside]) / values["log_q_err"][inside]
    dz = np.abs(z[inside] - values["o_h"][inside]) / values["o_h_err"][inside]
    digits = np.asarray([str(code) for code in values["flag"][inside]])
    present = np.ones(len(digits), dtype=bool)
    for digit, expected in (("1", present), ("2", dq > 2.), ("3", present), ("4", dz > 2.)):
        exact("flag digit " + digit, expected, np.char.find(digits, digit) >= 0)
    percent = values["rs_offgrid"][inside]
    if not np.all((percent >= 0.) & (percent <= 100.)):
        raise ValueError("Invalid off-grid percentage")
    return dict(outside=int((~inside).sum()), maximum_percent=float(percent.max()),
                at_least_half_outside=int((percent >= 50.).sum()),
                q_disagreements=int((dq > 2.).sum()), oxygen_disagreements=int((dz > 2.).sum()))


def fits_check(root, band, maps, layers, scratch):
    """Trial the nine images alongside the retained P5.18 gas HDUs in scratch."""
    run = Run("IC3392", band)
    path = Layout.from_workspace(run, root).build_dir(BASELINE) / "manifest.json"
    receipt = json.loads((root / "work" / BASELINE / "models.json").read_text())
    if digest(path) != receipt["by_band"][band]["products"]["manifest"]:
        raise ValueError("Unexpected gas baseline")
    gas = read_fresh(path, "gas")
    for mask in ("HII", "SF", "MODEL_CORR_INPUT_OK"):
        exact(mask, gas.masks[mask], layers[mask])
    if maps.keys() & gas.images.keys():
        raise ValueError("Duplicate gas quantity")
    layout = _gas_layout(development_layout(load_schema(), band, "gas"))
    record = dict(gas.provenance, build="pyqz-roundtrip", sources=sources(), base_manifest=digest(path))
    metadata = dict(gas.metadata, pyqz=pyqz.recipe())
    output = scratch / f"{run.run_id}_gas.fits"
    info = write_product(output, "gas", {**gas.images, **maps}, metadata, gas.grid, layout, record)
    manifest = scratch / "manifest.json"
    with manifest.open("x") as stream:
        json.dump(dict(profile=PROFILE, status="complete", provenance=record, products={"gas": info}),
                  stream, allow_nan=False)
    reopened = read_fresh(manifest, "gas")
    for name, data in gas.images.items():
        internal = name in GAS_INTERNAL_FIELDS and name not in reopened.images
        exact(name, data, layers[name] if internal else reopened.images[name])
    quality = [name for name in info["quality"] if name in maps]
    if set(quality) != {"PYQZ_VALID", "PYQZ_FLAG"}:
        raise ValueError("Wrong pyqz flag placement")
    with fits.open(output, memmap=False) as hdus:
        for name in pyqz.IMAGES.values():
            spec = layout.sources[name][0]
            hdu = hdus[name]
            exact(name, maps[name], reopened.images[name])
            if (hdu.header["BUNIT"] != spec.unit or hdu.header["SCALE"] != spec.scale
                    or hdu.header["PHYSUNIT"] != spec.physical_unit
                    or hdu.header["SECTION"] != ("quality" if name in quality else "measurement")):
                raise ValueError(f"Unexpected pyqz FITS metadata for {name}")
    return reopened, dict(previous=len(gas.images), total=len(reopened.images), quality=quality,
                          fields={k: info["order"].index(k)+1 for k in maps})


def map_check(original, ns, fit, control_maps, gas, archive):
    """Compare all pixels, the original HII/SF selections and the archived FITS separately."""
    shared = original.broadcast_bin_results(ns["gas_binid_map"], fit.bin_ids, control_maps,
                                             integer_fields=set(original.PYQZ_INTEGER_FIELDS))
    eligible = gas.masks["MODEL_CORR_INPUT_OK"]
    full, selected, archived = {}, {}, {}
    context = dict(np=np, NOT_EVALUATED_FLAG=NOT_EVALUATED, MODEL_OUTPUT_MAPS={})
    exec(driver(3767, 3802), context)
    for key, name in pyqz.IMAGES.items():
        target = np.where(eligible, shared[key], NOT_EVALUATED if shared[key].dtype.kind == "i" else np.nan)
        full[name] = exact(name, target, gas.images[name])
    with fits.open(archive) as hdus:
        for region in ("HII", "SF"):
            mask = gas.masks[region]
            exact(region, ns["mask_" + region], mask)
            context["store_pyqz_region_maps"](region, mask, shared, ns["model_corrected_input_valid"])
            for field, template in MODELS.items():
                name = template.format(region)
                data = gas.images[pyqz.IMAGES[field]]
                values = np.where(mask, data, NOT_EVALUATED if data.dtype.kind == "i" else np.nan)
                selected[name] = exact(name, context["MODEL_OUTPUT_MAPS"][name], values)
                older = hdus[name].data
                if data.dtype.kind == "i":
                    limits = np.iinfo(older.dtype)
                    if values.min() < limits.min or values.max() > limits.max:
                        raise ValueError(f"Cannot represent {name} in archive precision")
                check = compare_image(older, values.astype(older.dtype))
                if check["coverage_changes"] or (data.dtype.kind == "i" and check["different"]):
                    raise ValueError(f"Changed archive support or flags in {name}")
                archived[name] = check
    return dict(full=full, selected=selected, archive=archived)


def check(root, band, spatial, controls, scratch):
    graph, original, legacy = reference(root)
    _, layers, models = native_inputs(root, band, graph)
    ns = control_inputs(root, band, controls, graph, original)
    fit, fields, control_maps = read_batch(root, band, models, spatial)
    centres = central_check(fit)
    gas, trial = fits_check(root, band, fit.images(), layers, scratch)
    archive = checked_path(root, graph["files"][band + ".gas_reference"])
    comparisons = map_check(original, ns, fit, control_maps, gas, archive)
    integrated, warnings_seen = integrated_check(band, layers, models, ns, original, legacy)
    flag, count = np.unique(fit.results["flag"], return_counts=True)
    valid = fit.results["valid"] == 1
    old = fit.batch.legacy_counts > 0
    return dict(band=band, baseline=BASELINE, source=fingerprint(sources()), script=digest(__file__),
                reference=digest(archive), spatial=digest(spatial), comparisons=comparisons,
                fields=fields, trial=trial, central=centres, integrated=integrated, integrated_warnings=warnings_seen,
                capture=digest(controls / f"{band}-gas.npz"), lines=list(LINE_NAMES),
                bins=len(valid), valid=int(valid.sum()),
                historical=int(old.sum()), extra_valid=int(valid[~old].sum()),
                pixels=int(np.count_nonzero(gas.masks["MODEL_CORR_INPUT_OK"])),
                flags={str(k): int(v) for k, v in zip(flag, count, strict=True)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--spatial", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output file")
    graph, recipe = load_selection(args.workspace, "IC3392-20261214-v1", "20261214-v1")
    with TemporaryDirectory(prefix="check-pyqz-") as tmp:
        folder = Path(tmp)
        capture(args.workspace, graph, recipe, args.band, "gas", folder)
        result = check(args.workspace, args.band, args.spatial, folder, folder)
    with args.output.open("x") as stream:
        json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print(args.band, result["bins"], "bins and both integrated spectra checked")


if __name__ == "__main__":
    main()
