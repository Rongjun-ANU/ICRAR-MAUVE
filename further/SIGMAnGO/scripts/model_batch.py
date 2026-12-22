"""Run the expanded native batch through the original seeded adapter in scratch."""

from pathlib import Path

import numpy as np

from sigmango import Layout, Run, plan_run
from sigmango.config import GasSettings
from sigmango.io.inputs import read_config
from sigmango.io.provenance import digest, fingerprint
from sigmango.nebular.lines import spatial_bins
from sigmango.nebular.maps import prepare_gas
from sigmango.pipeline import sources

from .model_control import reference, run_pyqz


def native_inputs(root, band, graph):
    run = Run("IC3392", band)
    plan = plan_run(Layout.from_workspace(run, root), "model-input-audit", ["gas"])
    if not plan.ready:
        raise ValueError(plan.issues)
    for role in ("gas_bin", "mask", "config", "spatial_binning"):
        if digest(plan.inputs[role]) != graph["files"][band + "." + role]["sha256"]:
            raise ValueError(f"Unexpected input {role}")
    config, _ = read_config(plan.inputs["config"], run, ("GAS",))
    bins, grid = spatial_bins(plan.inputs["spatial_binning"])
    gas, _, _, _, layers, chosen, models, _ = prepare_gas(plan.inputs, config, bins, grid, GasSettings())
    return bins, {**layers, **gas.native_classes, "HA_SFR_INPUT": chosen}, models


def expanded_run(root, band, controls):
    graph, original, compat = reference(root)
    source = fingerprint(sources())
    _, _, inputs = native_inputs(root, band, graph)
    batch = inputs.for_method("pyqz")
    print(band, "full and legacy corrected", batch.spectra.bin_ids.size,
          np.count_nonzero(batch.legacy_counts), flush=True)
    result = run_pyqz(batch.spectra, original, compat, band + " expanded")
    if source != fingerprint(sources()):
        raise ValueError("Model input source changed during comparison")
    with (controls / f"{band}-expanded.npz").open("xb") as stream:
        np.savez(stream, input_hash=fingerprint(inputs.summary()), sources=source,
                 script=digest(Path(__file__)), control=digest(Path(__file__).with_name("model_control.py")),
                 bin_ids=batch.spectra.bin_ids, fluxes=batch.spectra.fluxes,
                 errors=batch.spectra.errors, pixel_counts=batch.spectra.pixel_counts,
                 failed=np.array([identifier for identifier, _ in result.failures], dtype=np.int64),
                 **result.results)
