"""Reproduce P5.18 pyqz and compare the isolated HII model with a fresh legacy process."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from importlib import metadata
import json
import multiprocessing
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from sigmango.io.provenance import digest, fingerprint
from sigmango.models import compatibility as compat
from sigmango.models.inputs import BinInputs, BinSpectra, LINE_NAMES
from sigmango.pipeline import sources

from .check_model_inputs import COLUMNS, exact
from .model_control import driver, reference, run_pyqz

BASELINE = "P518-IC3392-20261214-v1"
MODELS_SHA256 = "08d1fccd04b522ffabca562f7406238e3c35a9f5189a054d095bdda75b81e156"
DEPENDENCIES_SHA256 = "325fa5848e28402e553da61dd0f345167588cfd105fb29aaa434e582d23b1451"


def inputs(folder, band):
    """Keep the P5.18 receipt bound to its original sources and comparison arrays."""
    report = folder / "models.json"
    if digest(report) != MODELS_SHA256:
        raise ValueError("Changed P5.18 comparison record")
    record = json.loads(report.read_text())
    row = record["by_band"][band]
    if record["build"] != BASELINE or any(digest(folder / name) != sha for name, sha in row["files"].items()):
        raise ValueError("Unexpected P5.18 build or comparison data")
    with np.load(folder / f"{band}-inputs.npz", allow_pickle=False) as data:
        if tuple(data["line_names"]) != LINE_NAMES:
            raise ValueError("Unexpected line order")
        spectra = BinSpectra(*(data["corrected_" + key] for key in COLUMNS))
        return BinInputs(spectra, data["corrected_rows"], data["corrected_legacy_counts"])


def package_tree(package):
    root = Path(metadata.distribution(package).locate_file(package))
    return {p.relative_to(root).as_posix(): [p.stat().st_mtime_ns, digest(p)]
            for p in root.rglob("*") if p.is_file()}


def check_runtime(root, package, module):
    path = root / "references/runtime/20261214-v1/model_dependencies.json"
    if digest(path) != DEPENDENCIES_SHA256:
        raise ValueError("Changed P0 model dependencies")
    reference = json.loads(path.read_text())
    directory = Path(module.__file__).parent
    hashes = {name: digest(directory / name) for name in compat.FILES[package]}
    if package == "pyqz":
        expected = reference["pyqz"]["details"]
        grid = expected["grid_files"][0]
        for name, checksum in expected["checked_original_sha256"].items():
            if (compat.FILES[package][name] != checksum
                    or hashes[name] != expected["overlay_sha256"][name]):
                raise ValueError(f"pyqz original or runtime differs from P0 in {name}")
    else:
        expected = reference["nebula"]["details"]
        grid = expected["grid"]
    grid_file = next(k for k in hashes if not k.endswith(".py"))
    if (metadata.version(package) != expected["version"] or Path(grid["path"]).name != Path(grid_file).name
            or hashes[grid_file] != grid["sha256"]):
        raise ValueError(f"{package} version or grid differs from P0")
    return hashes


def run_hii(original, make_model, spectra):
    ns = {}
    exec(driver(402, 408), ns)
    model = make_model(original.NB_LINE_LIST, interpd_grid_shape=ns["NB_INTERPD_GRID_SHAPE"],
                       interp_order=ns["NB_INTERP_ORDER"], grid_error=ns["NB_GRID_ERROR"])
    return original.run_nebulabayes_spectra(
        model, spectra, norm_line=ns["NB_NORM_LINE"], deredden=ns["NB_DEREDDEN"],
        prior=ns["NB_PRIOR"], likelihood_lines=ns["NB_LIKELIHOOD_LINES"],
    )


def legacy_hii(root, spectra):
    # The original adapter modifies NumPy and SciPy for the rest of its process.
    _, original, legacy = reference(root)
    fit = run_hii(original, legacy.make_nebulabayes_hii_model, spectra)
    return fit.results, fit.failures


def compare(root, band, package, module, batch):
    _, original, _ = reference(root)
    if package == "pyqz":
        spectra = batch.historical_first().spectra
        with np.load(root / "work" / BASELINE / f"{band}-pyqz.npz", allow_pickle=False) as data:
            exact("BINID", data["bin_ids"], spectra.bin_ids)
            expected = {k: data[k] for k in data.files if k != "bin_ids"}
        fit = run_pyqz(spectra, original, SimpleNamespace(load_pyqz_compat=lambda: module), band)
        failures = ()
    else:
        spectra = batch.spectra
        with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
            control = pool.submit(legacy_hii, root, spectra)
            fit = run_hii(original, partial(compat.make_hii_model, module), spectra)
            expected, failures = control.result()
    if fit.failures != failures or fit.results.keys() != expected.keys() or not np.any(expected["valid"]):
        raise ValueError(f"Unexpected fields, failures or empty results in {package} {band}")
    checks = {name: exact(name, values, fit.results[name]) for name, values in expected.items()}
    return dict(bins=len(spectra.bin_ids), historical=int(np.count_nonzero(batch.legacy_counts)),
                valid=int(np.count_nonzero(fit.results["valid"] == 1)), failures=list(fit.failures),
                order_sha256=fingerprint(spectra.bin_ids.tolist()), comparisons=checks)


def verify(root, band, package):
    before = package_tree(package)
    code = fingerprint(sources())
    batch = inputs(root / "work" / BASELINE, band)
    with compat.model_runtime(package) as module:
        hashes = check_runtime(root, package, module)
        results = compare(root, band, package, module, batch)
    if (Path(module.__file__).parent.exists() or any(k.startswith(module.__name__) for k in sys.modules)
            or before != package_tree(package) or code != fingerprint(sources())):
        raise RuntimeError("Runtime cleanup, package integrity or source continuity check failed")
    return dict(baseline=BASELINE, band=band, package=package, version=metadata.version(package),
                installed_files=len(before), installed_sha256=fingerprint(before), runtime_sha256=hashes,
                sources=code, checker=digest(Path(__file__)), **results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--band", required=True, choices=("7000", "8900"))
    parser.add_argument("--package", required=True, choices=tuple(compat.VERSIONS))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output file")
    result = verify(args.workspace, args.band, args.package)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(args.package, args.band, result["bins"], "bins,", len(result["comparisons"]), "fields matched")


if __name__ == "__main__":
    main()
