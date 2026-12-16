"""Compare fresh IC3392 NebulaBayes fits with a separate original-adapter calculation."""

import argparse
import json
from pathlib import Path
import time

import numpy as np

from sigmango.io.provenance import digest, fingerprint
from sigmango.models import nebulabayes as nb
from sigmango.pipeline import sources

from .check_model_compatibility import BASELINE, inputs
from .check_model_inputs import exact, save_arrays
from .model_batch import native_inputs
from .nebulabayes_control import identity
from .reference_pairs import load_selection


def expected(root, band, models, control):
    batch = inputs(root / "work" / BASELINE, band)
    if batch.summary() != models.corrected.summary():
        raise ValueError("Fresh corrected inputs differ from P5.18")
    with np.load(control, allow_pickle=False) as data:
        if (set(data.files) != {*nb.IMAGES, "bin_ids", "evidence"}
                or json.loads(data["evidence"].item()) != identity(band, batch)):
            raise ValueError("Stale NebulaBayes control")
        exact("reference BINID", batch.spectra.bin_ids, data["bin_ids"])
        return {key: data[key] for key in nb.IMAGES}


def evidence(band, models, control):
    return dict(band=band, sources=fingerprint(sources()), script=digest(__file__),
                control=digest(control), inputs=fingerprint(models.summary()), recipe=nb.recipe())


def run(root, band, control, output):
    if output.exists():
        raise FileExistsError(output)
    graph, _ = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    _, _, models = native_inputs(root, band, graph)
    proof = evidence(band, models, control)
    target = expected(root, band, models, control)
    before = identity(band, models.corrected)
    start = time.monotonic()

    def progress(done, total, identifier):
        if done == 1 or done % 500 == 0 or done == total:
            print(band, done, "of", total, "BINID", identifier, round(time.monotonic() - start, 1), "s",
                  flush=True)

    fit = nb.fit_spatial(models, progress=progress)
    if (fit.failures or fit.results.keys() != target.keys() or proof != evidence(band, models, control)
            or before != identity(band, models.corrected)):
        raise ValueError(f"Unexpected fields, software change or failed bins: {fit.failures[:3]}")
    exact("native BINID", models.corrected.spectra.bin_ids, fit.bin_ids)
    for key, values in fit.results.items():
        exact(key, target[key], values)
    save_arrays(output, dict(bin_ids=fit.bin_ids, **fit.results,
                             evidence=np.asarray(json.dumps(proof, allow_nan=False))))
    print(band, "exact fields", len(fit.results), "valid", int(fit.results["valid"].sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--control", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.workspace, args.band, args.control, args.output)
