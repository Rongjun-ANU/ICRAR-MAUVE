"""Run the pinned spatial model adapters in scratch for P5.18 validation."""

from pathlib import Path
from textwrap import dedent
import time

from astropy.io import fits
import numpy as np

from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest

from .check_baseline import DRIVER, checked_path
from .reference_pairs import load_selection


def reference(root):
    graph, recipe = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    for key in ("SFR+Z.py", "model_grid_diagnostics.py", "model_grid_compat.py"):
        if digest(CHECKOUT / key) != recipe["record"]["source_sha256"][key]:
            raise ValueError(f"Changed frozen model source {key}")
    if digest(CHECKOUT / "SFR+Z.py") != DRIVER:
        raise ValueError("Unknown spatial driver")
    import model_grid_diagnostics as original
    import model_grid_compat as compat
    for module in (original, compat):
        if Path(module.__file__).resolve() != CHECKOUT / (module.__name__ + ".py"):
            raise ValueError("Wrong model adapter")
    return graph, original, compat


def driver(start, end):
    source = (CHECKOUT / "SFR+Z.py").read_text().splitlines(keepends=True)
    return dedent("".join(source[start-1:end]))


def control_inputs(root, band, controls, graph, original):
    """Execute the original two selection calls on the captured driver inputs."""
    mass = checked_path(root, graph["files"][band + ".mass_reference"])
    ns = dict(np=np, fits=fits, Path=Path, ENABLE_JY22_METALLICITY_PRODUCTS=True,
              MODEL_LINE_BASES=original.MODEL_LINE_BASES,
              build_model_input_valid_mask=original.build_model_input_valid_mask,
              extract_unique_bin_spectra=original.extract_unique_bin_spectra)
    exec(driver(890, 915), ns)
    with np.load(controls / f"{band}-gas.npz", allow_pickle=False) as data:
        ns.update(mask_HII=data["HII"], mask_SF=data["SF"])
        ns["gas_binid_map"] = ns["read_spatial_binid_map"](mass, ns["mask_HII"].shape)
        for line in original.MODEL_LINE_BASES:
            for part in ("_FLUX", "_FLUX_ERR"):
                ns[line + part] = data[line + part]
                ns[line + part + "_corr"] = data[line + part + "_CORR"]
    exec(driver(3948, 3988), ns)
    return ns


def run_pyqz(spectra, original, compat, label):
    """One seeded pass, with the spatial driver settings and no adaptive recovery."""
    ns = {}
    exec(driver(387, 400), ns)
    settings = {k.removeprefix("PYQZ_").lower(): v for k, v in ns.items() if k.startswith("PYQZ_")}
    runtime = compat.load_pyqz_compat()
    before = np.random.get_state()
    start = time.monotonic()

    def status(done, total, bin_id):
        if done == 1 or done % 500 == 0 or done == total:
            print(label, done, "of", total, "bins", round(time.monotonic() - start, 1), "s", flush=True)

    result = original.run_pyqz_spectra(runtime, spectra, progress=status, **settings)
    after = np.random.get_state()
    if not all(np.array_equal(a, b) for a, b in zip(before, after, strict=True)):
        raise ValueError("Random state leaked from pyqz")
    if result.recoveries or not np.any(result.results["valid"] == 1):
        raise ValueError("Unexpected spatial recovery or no successful pyqz fit")
    return result


def legacy_run(root, band, controls):
    graph, original, compat = reference(root)
    ns = control_inputs(root, band, controls, graph, original)
    spectra = ns["model_bin_spectra"]
    result = run_pyqz(spectra, original, compat, band + " legacy")
    with (controls / f"{band}-pyqz.npz").open("xb") as stream:
        np.savez(stream, bin_ids=spectra.bin_ids, fluxes=spectra.fluxes,
                 errors=spectra.errors, pixel_counts=spectra.pixel_counts,
                 failed=np.array([identifier for identifier, _ in result.failures], dtype=np.int64),
                 control=digest(controls / f"{band}-gas.npz"), source=digest(Path(__file__)),
                 **result.results)
