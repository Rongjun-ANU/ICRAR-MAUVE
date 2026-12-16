"""Attach D10-1 detail tables to the immutable five-row preview and verify the saved spectra."""

import argparse
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.lines import FLUX_UNIT

from . import catalogue_schema as cat
from . import catalogue_tables as ct

PARENT = "P62-IC3392-20261215-v1"
RECEIPT = "07dfc813d3da8ad08a42da3869e9bffe2af02b51f9933f49f9e43b34a16d3198"


def _parent(folder):
    receipt = folder / "SHA256SUMS"
    if digest(receipt) != RECEIPT:
        raise ValueError("Different P6.2 parent receipt")
    for line in receipt.read_text().splitlines():
        sha, name = line.split()
        if digest(folder / name) != sha:
            raise ValueError(f"Changed parent {name}")
    return cat.read(folder)[1]


def _saved_models(d, work):
    spectra, extras, manifests = {}, {}, {}
    for key, result in d["results"].items():
        aid = result["aperture_id"]
        ap = d["apertures"][aid]
        if ap["support"] != "common6":
            continue
        method = result["method_id"]
        info = cat.measurement(d, key, "o_h")
        path = info["manifest"]
        run = info["run"]
        if path not in manifests:
            if digest(work / path) != run["manifest_sha256"]:
                raise ValueError("Changed gas manifest")
            manifests[path] = json.loads((work / path).read_text())
        doc = manifests[path]
        gas = doc["products"]["gas"]
        meta = gas["metadata"]
        settings = doc["provenance"]["settings"]["gas"]
        inputs = meta["model_inputs"]
        raw = meta["integrated"][ap["region"]]
        model = raw["models"][method]
        if (doc["status"] != "complete" or gas["sha256"] != run["product_sha256"]
                or tuple(inputs["lines"]) != LINE_NAMES or inputs["flux_unit"] != FLUX_UNIT
                or (raw["pixels"], raw["bins"]) != (ap["n_spax"], ap["n_bin"])
                or raw["status"] != "ready" or fingerprint(model["results"]) != fingerprint(result["values"])
                or model["recovery_reason"] != result["diagnostics"]["recovery_reason"]
                or model["failure"] != result["diagnostics"]["failure"]
                or meta["models"][method]["integrated_warnings"] != result["diagnostics"]["warnings"]
                or info["recipe"]["settings"] != dict(gas=settings, model=meta["models"][method]["recipe"])):
            raise ValueError("Different spectrum, fit, recipe or diagnostics")
        if method == "jy22":
            extras[key] = dict(order=["N2", "S2", "R3"], ratios=model["ratios"], unit="dex",
                               covariance=model["covariance"], covariance_unit="dex2")
        if aid in spectra:
            continue
        native = doc["provenance"]["inputs"]["gas_bin"]
        source = dict(location="products.gas.metadata.integrated." + ap["region"],
                      manifest_sha256=run["manifest_sha256"], native_sha256=native["sha256"],
                      native_name=native["name"], available=meta["coverage"]["lines"],
                      assumed_flux_units=meta["assumed_flux_units"])
        correction = dict(state="ready", law=settings["law"], intrinsic=settings["intrinsic"], rv=settings["rv"],
                          ebv=raw["ebv"], ebv_error=raw["ebv_error"])
        arrays = raw["raw"] + raw["corrected"]
        if np.shape(arrays) != (4, len(LINE_NAMES)):
            raise ValueError("Expected the two raw and two corrected vectors")
        spectra[aid] = dict(source=source, correction=correction,
                            measurements=dict(zip(LINE_NAMES, zip(*arrays, strict=True), strict=True)),
                            coverage={line: ct.common_coverage(ap) for line in LINE_NAMES})
    return spectra, extras


def rehearse(root, destination):
    destination = checked_directory(destination)
    if destination.exists():
        raise FileExistsError(destination)
    parent = root / "work" / PARENT
    d = _parent(parent)
    spectra, extras = _saved_models(d, root / "work")
    lines = ct.line_table(d, spectra)
    results = ct.result_table(d, lines, jy22=extras)
    with TemporaryDirectory(dir=destination.parent, prefix=".p63-") as tmp:
        folder = Path(tmp)
        for name in ("integrated.dat", "integrated.json"):
            shutil.copyfile(parent / name, folder / name)
        for name, table in (("lines.ecsv", lines), ("results.ecsv", results)):
            table.meta["index_sha256"] = digest(folder / "integrated.json")
            ct.save_table(table, folder / name)
        files = ("integrated.dat", "integrated.json", "lines.ecsv", "results.ecsv")
        sources = (Path(__file__), Path(ct.__file__), cat.SCHEMA, Path(cat.__file__), ct.SCHEMA,
                   *(CHECKOUT / "src/sigmango" / path for path in (
                       "coverage.py", "models/inputs.py", "models/jy22.py", "nebular/extinction.py",
                       "nebular/lines.py", "metallicity/curti20.py")))
        report = dict(profile=d["profile"], tables_version=ct.SPEC["tables_version"],
                      parent=PARENT, parent_receipt_sha256=RECEIPT,
                      files={name: digest(folder / name) for name in files},
                      sources={p.relative_to(CHECKOUT).as_posix(): digest(p) for p in sources},
                      spectra=len(spectra), lines=len(lines), results=len(results), groups=len(d["results"]),
                      scalars=sum(len(v["values"]) for v in d["results"].values()))
        (folder / "report.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
        portable = (*files, "report.json")
        (folder / "SHA256SUMS").write_text("".join(f"{digest(folder / n)}  {n}\n" for n in portable))
        ct.read_tables(folder)
        destination.mkdir(mode=0o700, exist_ok=False)
        for name in (*portable, "SHA256SUMS"):
            (folder / name).rename(destination / name)
    ct.read_tables(destination)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(rehearse(args.workspace, args.output), indent=2))
