"""Compare IC3392 spatial model inputs with the original selections and pyqz batches."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES, NOT_EVALUATED
from sigmango.pipeline import sources

from .check_baseline import MODELS, checked_path
from .compare_products import compare_image
from .fresh_control import capture
from .model_batch import expanded_run, native_inputs
from .model_control import control_inputs, legacy_run, reference
from .reference_pairs import load_selection

COLUMNS = ("bin_ids", "fluxes", "errors", "pixel_counts")
PREVIOUS = "P516-IC3392-20261214-v1"


def exact(label, reference, actual):
    comparison = compare_image(reference, actual)
    if comparison["different"]:
        raise ValueError(f"{label} differs: {comparison}")
    return comparison


def save_arrays(path, fields):
    with path.open("xb") as stream:
        np.savez_compressed(stream, **fields)
    with np.load(path, allow_pickle=False) as check:
        if set(check.files) != set(fields):
            raise ValueError("Incomplete model comparison file")
        for k, v in fields.items():
            np.testing.assert_array_equal(check[k], v, strict=True)
    return digest(path)


def check_inputs(bins, layers, models, ns, original):
    """Compare full and historical spectra and restore input columns at every pixel."""
    if tuple(original.MODEL_LINE_BASES) != LINE_NAMES or original.NOT_EVALUATED_FLAG != NOT_EVALUATED:
        raise ValueError("Changed line order or integer fill")
    grid = ns["gas_binid_map"]
    exact("spatial bins", grid.astype(float), np.where(bins >= 0, bins, -1.))
    for region in ("HII", "SF"):
        exact(region, ns["mask_" + region], layers[region])
    saved = dict(line_names=np.asarray(LINE_NAMES))
    checks = {}
    for name, batch, historical in (("corrected", models.corrected, ns["model_bin_spectra"]),
                                     ("raw", models.raw, ns["model_raw_bin_spectra"])):
        flux, error = (ns[f"model_{name}_{k}_maps"] for k in ("flux", "error"))
        selection = original.build_model_input_valid_mask(flux, error) & (grid >= 0)
        old_selection = ns[f"model_{name}_input_valid"] & (grid >= 0)
        full = original.extract_unique_bin_spectra(grid, selection, flux, error)
        comparisons = checks[name] = {}
        comparisons["full_mask"] = exact(name, selection, batch.rows >= 0)
        comparisons["legacy_mask"] = exact(name, old_selection, (batch.rows >= 0) & ns["model_region_union"])
        for domain, control, current in (("all", full, batch.spectra), ("legacy", historical, batch.legacy())):
            if not np.all(np.diff(current.bin_ids) > 0):
                raise ValueError("Unsorted or repeated model BINID")
            for col in COLUMNS:
                key = domain + "_" + col
                comparisons[key] = exact(key, getattr(control, col), getattr(current, col))
        for field in COLUMNS:
            saved[name + "_" + field] = getattr(batch.spectra, field)
        saved[name + "_legacy_counts"] = batch.legacy_counts
        saved[name + "_rows"] = batch.rows
        for part, images in (("fluxes", flux), ("errors", error)):
            for j, line in enumerate(LINE_NAMES):
                values = getattr(batch.spectra, part)[:, j]
                expected = np.where(selection, images[line], np.nan)
                comparisons[part + "_" + line] = exact(line, expected, batch.broadcast({line: values})[line])
    return checks, saved


def transformations(models, ns, original):
    """Check the actual deterministic adapter inputs for both six-line selections."""
    def ratios(spectra):
        return np.asarray([original.normalise_nebulabayes_to_hbeta(f, e)
                           for f, e in zip(spectra.fluxes, spectra.errors, strict=True)])

    corrected = models.for_method("nebulabayes")
    raw = models.for_method("jy22")
    nb = ratios(corrected.spectra)
    jy = original.build_jy22_ratio_spectra(raw.spectra)
    previous = original.build_jy22_ratio_spectra(ns["model_raw_bin_spectra"])
    if not (np.isfinite(nb).all() and np.all(nb[:, 0, 0] == 1.) and np.all(nb[:, 1] > 0.)
            and np.isfinite(jy.log_ratios).all() and np.isfinite(jy.covariances).all()
            and np.all(jy.covariances[:, 0, 1] > 0.) and np.all(jy.covariances[:, :2, 2] == 0.)):
        raise ValueError("Invalid IC3392 normalisation or raw ratio covariance")
    return dict(nb=exact("NB ratios and errors", ratios(ns["model_bin_spectra"]), nb[corrected.legacy_counts > 0]),
                jy22_ratios=exact("JY22 ratios", previous.log_ratios, jy.log_ratios[raw.legacy_counts > 0]),
                jy22_covariance=exact("JY22 covariance", previous.covariances, jy.covariances[raw.legacy_counts > 0]))


def check_pyqz(band, controls, models, ns, original):
    """Verify every original draw-dependent output, including signed failure states."""
    selected = models.corrected.legacy()
    batch = models.for_method("pyqz")
    n = selected.bin_ids.size
    ids = batch.spectra.bin_ids
    exact("historical prefix", selected.bin_ids, ids[:n])
    exact("additional bins", models.corrected.spectra.bin_ids[models.corrected.legacy_counts == 0], ids[n:])
    script = CHECKOUT / "scripts"
    with np.load(controls / f"{band}-pyqz.npz", allow_pickle=False) as old, \
            np.load(controls / f"{band}-expanded.npz", allow_pickle=False) as new:
        if (old["source"].item() != digest(script / "model_control.py")
                or old["control"].item() != digest(controls / f"{band}-gas.npz")
                or new["script"].item() != digest(script / "model_batch.py")
                or new["control"].item() != old["source"].item()
                or new["sources"].item() != fingerprint(sources())
                or new["input_hash"].item() != fingerprint(models.summary())):
            raise ValueError("Stale pyqz controls")
        for k in COLUMNS:
            exact(k, old[k], getattr(selected, k))
            exact(k, new[k], getattr(batch.spectra, k))
        failures = new["failed"]
        exact("exceptions", old["failed"], failures[np.isin(failures, selected.bin_ids)])
        fields = {k: new[k] for k in MODELS}
        comparisons = {k: exact(k, old[k], v[:n]) for k, v in fields.items()}
    if fields["flag"].dtype != np.int32 or np.any(fields["valid"] == NOT_EVALUATED):
        raise ValueError("Wrong flag width or unevaluated spectrum")
    images = batch.broadcast(fields)
    independent = original.broadcast_bin_results(ns["gas_binid_map"], ids, fields,
                                                  integer_fields=set(original.PYQZ_INTEGER_FIELDS))
    for key, values in independent.items():
        fill = np.nan if values.dtype.kind == "f" else NOT_EVALUATED
        expected = np.where(batch.rows >= 0, values, fill)
        exact(key, expected, images[key])
    moved = np.flatnonzero(np.searchsorted(models.corrected.spectra.bin_ids, selected.bin_ids) != np.arange(n))
    details = dict(seed=20260823, draws=800, processes=1, compared=comparisons,
                   historical_bins=int(n), extra_bins=int(ids.size - n), shifted_if_sorted=int(moved.size),
                   legacy_valid=int(np.sum(fields["valid"][:n] == 1)),
                   extra_valid=int(np.sum(fields["valid"][n:] == 1)),
                   exceptions=failures.tolist(), first_new_id=int(ids[n]) if ids.size > n else None)
    return details, images, dict(bin_ids=ids, **fields)


def archive_checks(path, layers, pyqz):
    """Historical support is encoded by the signed VALID flags, including failed fits."""
    result = {}
    with fits.open(path) as hdus:
        for region in ("HII", "SF"):
            for method in ("PYQZ", "NB", "JY22"):
                key = f"{method}_VALID_{region}"
                eligible = layers["MODEL_RAW_INPUT_OK" if method == "JY22" else "MODEL_CORR_INPUT_OK"]
                result[key + "_support"] = exact(key, hdus[key].data != NOT_EVALUATED, layers[region] & eligible)
            for name, template in MODELS.items():
                key = template.format(region)
                expected, values = hdus[key].data, pyqz[name]
                selected = layers[region] & layers["MODEL_CORR_INPUT_OK"]
                if expected.dtype.kind == "i":
                    bounds = np.iinfo(expected.dtype)
                    if not np.all((values[selected] >= bounds.min) & (values[selected] <= bounds.max)):
                        raise ValueError(f"Overflow in {key}")
                result[key] = compare_image(expected[selected], values[selected].astype(expected.dtype))
    return result


def products(root, band, build, layers, models):
    layout = Layout.from_workspace(Run("IC3392", band), root)
    old, new = [layout.build_dir(label) / "manifest.json" for label in (PREVIOUS, build)]
    counts = {}
    for family in ("gas", "ewha"):
        a, b = read_fresh(old, family), read_fresh(new, family)
        if b.provenance["sources"] != sources() or b.provenance["build"] != build:
            raise ValueError("Stale model input build")
        if family == "gas":
            if b.metadata["model_inputs"] != models.summary():
                raise ValueError("Saved model record differs from native inputs")
            for key in ("HII", "SF", "MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK"):
                exact(key, layers[key], b.masks[key])
        if a.images.keys() != b.images.keys():
            raise ValueError("Unexpected change to the FITS image set")
        for key, v in a.images.items():
            exact(key, v, b.images[key])
        counts[family] = len(a.images)
        del a, b
    return dict(manifest=digest(new), previous_manifest=digest(old), unchanged=counts)


def compare(root, band, build, controls, output):
    graph, original, _ = reference(root)
    bins, layers, models = native_inputs(root, band, graph)
    ns = control_inputs(root, band, controls, graph, original)
    checks, saved = check_inputs(bins, layers, models, ns, original)
    ratios = transformations(models, ns, original)
    details, pyqz, fields = check_pyqz(band, controls, models, ns, original)
    archive = archive_checks(checked_path(root, graph["files"][band + ".gas_reference"]), layers, pyqz)
    continuity = products(root, band, build, layers, models)
    files = {f"{band}-{name}.npz": save_arrays(output / f"{band}-{name}.npz", arrays)
             for name, arrays in (("inputs", saved), ("pyqz", fields))}
    return dict(summary=models.summary(), checks=checks, transformations=ratios,
                pyqz=details, archive=archive, products=continuity, files=files)


def report(root, build, controls, output):
    output.mkdir(exist_ok=False)
    result = dict(build=build, previous=PREVIOUS, sources=fingerprint(sources()), by_band={},
                  scripts={k: digest(CHECKOUT / "scripts" / (k + ".py")) for k in
                           ("check_model_inputs", "model_batch", "model_control", "fresh_control",
                            "check_baseline", "reference_pairs", "compare_products")})
    for band in ("7000", "8900"):
        row = result["by_band"][band] = compare(root, band, build, controls, output)
        print(band, "verified", row["pyqz"]["historical_bins"], "historical bins and",
              row["pyqz"]["extra_bins"], "additional bins", flush=True)
    with (output / "models.json").open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("workspace", "scratch", "output"):
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--build", required=True)
    args = parser.parse_args()
    root, scratch = (p.resolve(strict=True) for p in (args.workspace, args.scratch))
    if args.output.exists() or scratch.is_relative_to(root) or scratch.is_relative_to(CHECKOUT):
        parser.error("Use separate scratch space and a new output directory")
    graph, recipe = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    with TemporaryDirectory(dir=scratch, prefix="p518-") as temp:
        controls = Path(temp)
        for band in ("7000", "8900"):
            capture(root, graph, recipe, band, "gas", controls)
            legacy_run(root, band, controls)
            expanded_run(root, band, controls)
        report(root, args.build, controls, args.output)


if __name__ == "__main__":
    main()
