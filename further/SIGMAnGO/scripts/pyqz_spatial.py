"""Run one native IC3392 pyqz batch and save the exact per-bin comparison."""

import argparse
import json
from pathlib import Path
import time

import numpy as np

from sigmango.io.provenance import digest, fingerprint
from sigmango.models import pyqz
from sigmango.pipeline import sources

from .check_model_compatibility import BASELINE, inputs, package_tree
from .check_model_inputs import exact, save_arrays
from .model_batch import native_inputs
from .reference_pairs import load_selection


def run(root, band, output):
    if output.exists():
        raise FileExistsError(output)
    source = fingerprint(sources())
    installed = fingerprint(package_tree("pyqz"))
    graph, _ = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    _, _, models = native_inputs(root, band, graph)
    folder = root / "work" / BASELINE
    control = inputs(folder, band)
    if control.summary() != models.corrected.summary():
        raise ValueError("Fresh corrected inputs differ from P5.18")
    reference = folder / f"{band}-pyqz.npz"
    checksum = digest(reference)
    started = time.monotonic()

    def progress(done, total, identifier):
        if done == 1 or done % 500 == 0 or done == total:
            print(band, done, "of", total, "BINID", identifier, round(time.monotonic() - started, 1), "s",
                  flush=True)

    state = np.random.get_state()
    fit = pyqz.fit_spatial(models, progress=progress)
    if not all(np.array_equal(a, b) for a, b in zip(state, np.random.get_state(), strict=True)):
        raise ValueError("pyqz changed the caller's random state")
    fields = dict(bin_ids=fit.bin_ids, **fit.results)
    with np.load(reference, allow_pickle=False) as expected:
        if set(fields) != set(expected.files) or fit.failures or fit.recoveries:
            raise ValueError(f"Unexpected fields, failures or recoveries for {band}")
        for key, values in fields.items():
            exact(key, expected[key], values)
    if (source != fingerprint(sources()) or installed != fingerprint(package_tree("pyqz"))
            or checksum != digest(reference)):
        raise ValueError("Sources, installation or control changed during inference")
    evidence = dict(band=band, sources=source, script=digest(__file__), reference=checksum,
                    installed=installed, inputs=fingerprint(models.summary()), recipe=pyqz.recipe(),
                    failures=list(fit.failures), recoveries=list(fit.recoveries))
    save_arrays(output, dict(fields, evidence=np.asarray(json.dumps(evidence, allow_nan=False))))
    print(band, "exact fields", len(fit.results), "valid", int(fit.results["valid"].sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.workspace, args.band, args.output)
