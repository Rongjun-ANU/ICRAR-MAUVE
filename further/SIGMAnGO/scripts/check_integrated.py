"""Add total strong-line measurements to the private IC3392 D10-1 example."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
import numpy as np

from sigmango.config import GasSettings
from sigmango.io.inputs import CHECKOUT, Layout, checked_directory, read_config, require_file
from sigmango.io.provenance import digest
from sigmango.metallicity import curti20
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.lines import read_gas, spatial_bins, spatial_keep
from sigmango.surveys.mauve import Run

from . import catalogue_schema as cat
from . import catalogue_tables as ct
from . import check_catalogue_tables as parent
from . import integrated
from . import strong_line_reference as ref

PARENT = "P63-IC3392-20261215-v1"
RECEIPT = "79ceb4ae28e375c0c83eedc64dd898bd7b9546e0b728974026133c16fc3a5f6e"


def _native(root, record):
    """Reopen only the nGIST files needed for the total under the selected gas run."""
    run = Run(record["cube"], record["band"], record["variant"], record["keyword"])
    layout = Layout.from_workspace(run, root)
    path = layout.build_dir(record["build"]) / "manifest.json"
    if digest(path) != record["manifest_sha256"]:
        raise ValueError("Changed P5 gas manifest")
    doc = json.loads(path.read_text())
    provenance = doc["provenance"]
    native = provenance["inputs"]
    paths = {}
    for key in ("config", "mask", "spatial_binning", "gas_bin"):
        p = require_file(layout.ngist / run.folder / native[key]["name"])
        if digest(p) != native[key]["sha256"]:
            raise ValueError(f"Changed native {key}")
        paths[key] = p
    config, _ = read_config(paths["config"], run, ("GAS",))
    settings = GasSettings(**provenance["settings"]["gas"])
    bins, grid = spatial_bins(paths["spatial_binning"])
    keep = spatial_keep(paths["mask"], bins, grid)
    gas = read_gas(paths["gas_bin"], config, bins, grid, keep)
    meta = doc["products"]["gas"]["metadata"]
    if list(gas.coverage.lines) != meta["coverage"]["lines"] or gas.assumed_units != meta["assumed_flux_units"]:
        raise ValueError("Different native line coverage or units")
    source = dict(location="provenance.inputs.gas_bin", native_name=paths["gas_bin"].name,
                  native_sha256=native["gas_bin"]["sha256"], manifest_sha256=record["manifest_sha256"],
                  available=list(gas.coverage.lines), assumed_flux_units=gas.assumed_units,
                  hdus=[k + tail for k in LINE_NAMES for tail in ("_FLUX", "_FLUX_ERR")])
    with fits.open(paths["mask"]) as masks:
        original_keep = masks["MASKFILE"].data["MASK"].reshape(bins.shape) == 0
    if not np.array_equal(original_keep, keep):
        raise ValueError("Different original MASKFILE selection")
    original = ref.original_maps(paths["gas_bin"], bins, original_keep)
    for name in LINE_NAMES:
        if not np.array_equal(gas.raw[name], original[name], equal_nan=True):
            raise ValueError(f"Different binned raw input for {name}")
    spec = integrated.summed_spectrum(gas.raw, settings)
    results = integrated.strong_lines(spec)
    comparison = ref.compare(original, spec, results)
    comparison["log"] = None
    if run.band == "7000":
        log = CHECKOUT.parent / run.branch / "sfr_logs" / (run.cube + ".log")
        comparison["log"] = dict(**ref.compare_log(log.read_text(), results), sha256=digest(log))
    return bins, settings, source, spec, results, comparison


def add_total(d, alias, bins, settings, source, spec, results):
    """Link one spectrum to its methods. The display selects only O3N2-M13."""
    run = d["runs"][alias]
    selected = np.ones(bins.shape, bool)
    aid = cat.aperture(d, alias, run["cube"], "total", "per_line", bins, selected, spec.used)
    coverage = ct.coverage(d["apertures"][aid], bins, selected, spec.masks)
    law = dict(law=settings.law, rv=settings.rv, intrinsic=settings.intrinsic)
    correction = dict(**law, state=spec.state, ebv=spec.ebv, ebv_error=spec.ebv_error)
    spectrum = dict(source=source, coverage=coverage, correction=correction,
                    measurements={k: (*spec.raw[k], *spec.corrected[k]) for k in LINE_NAMES})
    c20 = dict(curti20.recipe_v1(), id="SFRZ-C20-HB-1", o3s2_denominator="HB4861",
               prior="Root nearest finite integrated D16, otherwise nearest 8.69",
               errors="Independent corrected errors. O3S2 counts H-beta twice, no covariance.")
    recipe = dict(dust=law, reduction="per-line raw sums before one Balmer correction",
                  driver_sha256=ref.DRIVER, calculation_sha256=digest(integrated.__file__))
    weights = {}
    # Resolve individual C20 results before naming the contributors of the mean.
    for name in (*ct.SPEC["strong_lines"], "Combined-C20"):
        values = results[name]["values"]
        diagnostics = dict(results[name]["diagnostics"])
        config = recipe
        label = "M13-1" if name == "O3N2-M13" else "SFRZ-1"
        if name.endswith("-C20"):
            config = dict(recipe, c20=c20)
            label = c20["id"]
        if name == "Combined-C20":
            diagnostics["weights"] = weights
            if len(weights) != (values["n_methods"] or 0):
                raise ValueError("Inconsistent C20 contributors")
        key = cat.result(d, aid, name, label, values, source=source, settings=config, diagnostics=diagnostics)
        if name != "Combined-C20" and values["o_h"] is not None and (values.get("o_h_err") or 0) > 0:
            weights[key] = 1. / values["o_h_err"]**2
    return aid, spectrum


def _save(folder, d, lines, results, report):
    cat.write(d, folder)
    for name, table in (("lines.ecsv", lines), ("results.ecsv", results)):
        table.meta["index_sha256"] = digest(folder / "integrated.json")
        ct.save_table(table, folder / name)
    files = ("integrated.dat", "integrated.json", "lines.ecsv", "results.ecsv")
    report["files"] = {name: digest(folder / name) for name in files}
    (folder / "report.json").write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n")
    portable = (*files, "report.json")
    (folder / "SHA256SUMS").write_text("".join(f"{digest(folder / n)}  {n}\n" for n in portable))
    ct.read_tables(folder)
    return (*portable, "SHA256SUMS")


def rehearse(root, destination):
    destination = checked_directory(destination)
    if destination.exists():
        raise FileExistsError(destination)
    work = root / "work"
    previous = work / PARENT
    if digest(previous / "SHA256SUMS") != RECEIPT:
        raise ValueError("Different P6.3 parent receipt")
    _, d, old_lines, old_results = ct.read_tables(previous)
    sources = json.loads((previous / "report.json").read_text())["sources"]
    if any(digest(CHECKOUT / path) != sha for path, sha in sources.items()):
        raise ValueError("Changed P6.3 source")
    for path in (Path(__file__), Path(integrated.__file__), Path(ref.__file__), Path(parent.__file__),
                 CHECKOUT / "src/sigmango/metallicity/strong_lines.py", CHECKOUT / "SFR+Z.py"):
        sources[path.relative_to(CHECKOUT).as_posix()] = digest(path)
    d["producer"].update({p: sources["scripts/" + p] for p in ("integrated.py", "check_integrated.py")})
    spectra, extras = parent._saved_models(d, work)
    comparisons = {}
    for alias in ("G7000", "G8900"):
        bins, settings, source, spec, results, proof = _native(root, d["runs"][alias])
        aid, spectrum = add_total(d, alias, bins, settings, source, spec, results)
        spectra[aid] = spectrum
        comparisons[alias] = dict(proof, aperture_id=aid, decrement=spec.decrement)
    for obs in d["observations"].values():
        obs["links"] = cat._links(d, obs)
    lines = ct.line_table(d, spectra)
    results = ct.result_table(d, lines, jy22=extras)
    prior = lines[np.isin(lines["spectrum_id"], old_lines["spectrum_id"])]
    if (ct._line_digest(prior) != old_lines.meta["data_sha256"] or extras != old_results.meta["jy22"]):
        raise ValueError("Changed model spectra or covariance")
    report = dict(profile=d["profile"], tables_version=ct.SPEC["tables_version"], parent=PARENT,
                  parent_receipt_sha256=RECEIPT, sources=sources, comparisons=comparisons,
                  spectra=len(spectra), lines=len(lines), results=len(results), groups=len(d["results"]),
                  scalars=sum(len(v["values"]) for v in d["results"].values()))
    with TemporaryDirectory(dir=destination.parent, prefix=".p64-") as tmp:
        folder = Path(tmp)
        files = _save(folder, d, lines, results, report)
        destination.mkdir(mode=0o700, exist_ok=False)
        for name in files:
            (folder / name).rename(destination / name)
    ct.read_tables(destination)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(rehearse(args.workspace, args.output), indent=2))
