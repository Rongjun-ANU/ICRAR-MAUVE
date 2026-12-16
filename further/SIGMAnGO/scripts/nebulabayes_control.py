"""Run the frozen IC3392 HII-grid adapter in its own interpreter, one band at a time."""

import argparse
import json
from pathlib import Path

import numpy as np

from sigmango.io.provenance import digest, fingerprint

from . import check_model_compatibility as control
from .check_model_inputs import save_arrays


def identity(band, batch):
    return dict(band=band, baseline=control.BASELINE, inputs=fingerprint(batch.summary()),
                installed=fingerprint(control.package_tree("NebulaBayes")),
                adapter=digest(control.__file__), script=digest(__file__))


def run(root, band, output):
    if output.exists():
        raise FileExistsError(output)
    batch = control.inputs(root / "work" / control.BASELINE, band)
    proof = identity(band, batch)
    print(band, "reference spectra", len(batch.spectra.bin_ids), flush=True)
    # legacy_hii verifies the original driver and adapter before importing them.
    # Never run that adapter in the interpreter used for the native comparison.
    results, failures = control.legacy_hii(root, batch.spectra)
    if failures or len(results) != 19 or not (results["valid"] == 1).all():
        raise ValueError(f"Unexpected IC3392 reference results: {failures[:3]}")
    if identity(band, batch) != proof:
        raise ValueError("Reference software changed during the calculation")
    save_arrays(output, dict(bin_ids=batch.spectra.bin_ids, **results,
                             evidence=np.asarray(json.dumps(proof, allow_nan=False))))
    print(band, "saved", len(results), "reference fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--band", choices=("7000", "8900"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.workspace, args.band, args.output)
