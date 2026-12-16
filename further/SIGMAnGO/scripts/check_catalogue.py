"""Rehearse D10 on existing IC3392 builds and two catalogue-only pair rows."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.table import Table

from sigmango import Layout, read_fresh
from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import digest
from sigmango.nebular.lines import spatial_bins

from . import catalogue_schema as cat
from .check_stellar import LABELS, _run, wiki_rows

STARS = "P5B-IC3392-20261214-v1"
GAS = "P525-IC3392-20261215-v1"


def _reference(path, sha256):
    if digest(path) != sha256:
        raise ValueError(f"Changed reference {path.name}")
    return json.loads(path.read_text())


def _register(d, root, manifests, label, build, expected, aliases):
    run = _run(label)
    layout = Layout.from_workspace(run, root)
    path = layout.build_dir(build) / "manifest.json"
    doc = _reference(path, expected)
    manifests[path.relative_to(root / "work").as_posix()] = expected
    for role, alias in aliases.items():
        cat.register_run(d, alias, role, doc, expected)
    name = doc["provenance"]["inputs"]["spatial_binning"]
    spatial = root / "ngist" / run.branch / run.binning_run.folder / name["name"]
    if digest(spatial) != name["sha256"]:
        raise ValueError("Spatial bins have changed")
    bins, grid = spatial_bins(spatial)
    for role, alias in aliases.items():
        product = read_fresh(path, role)
        check_grid(grid, product.grid)
        yield alias, role, product, bins


def _stars(d, alias, p, bins):
    m = p.metadata["integrated"]
    mask = p.masks["STELLAR_MASS_VALID"]
    light = np.isfinite(p.images["L_R"]) & (p.images["L_R"] > 0)
    flux = np.isfinite(p.images["FLUX_R_CORR"]) & (p.images["FLUX_R_CORR"] > 0)
    if not np.array_equal(light, mask) or not np.array_equal(light, flux):
        raise ValueError("The IC3392 stellar ratio requires matching supports")
    for support, used, fields in (
        ("mass", mask, ("log_mstar", "ml_r")),
        ("light", light, ("magnitude_r", "log_l_r")),
        ("photometry", p.masks["PHOT_VALID"], ("magnitude_r_uncorrected",)),
    ):
        key = cat.aperture(d, alias, "IC3392", "total", support, bins, np.ones_like(used), used)
        ap = d["apertures"][key]
        count = "luminosity" if support == "light" else support
        if ap["n_spax"] != m[count + "_spaxels"] or (support == "mass" and ap["n_bin"] != m["mass_bins"]):
            raise ValueError("Stellar aperture counts changed")
        cat.result(d, key, "stellar", "R-1", {name: m[name] for name in fields},
                   source="products.stellar.metadata.integrated", settings=p.provenance["settings"]["stellar"],
                   diagnostics={"integrated_error": None, "ebv_error_source": p.metadata["ebv_error_source"]})


def _gas(d, alias, p, bins):
    settings = p.provenance["settings"]["gas"]
    rates = p.images["SFR_HA"]
    for region in cat.SPEC["regions"]:
        selected = np.ones(bins.shape, bool) if region == "total" else p.masks[region]
        used = selected & np.isfinite(rates)
        if not used.any() or not np.array_equal(used, selected & np.isfinite(p.images["L_HA"])):
            raise ValueError("Unexpected IC3392 rate or luminosity support")
        key = cat.aperture(d, alias, "IC3392", region, "rate", bins, selected, used)
        sfr = float(rates[used].sum(dtype=np.float64))
        values = dict(sfr=sfr, log_sfr=float(np.log10(sfr)) if sfr > 0 else None,
                      luminosity=float(p.images["L_HA"][used].sum(dtype=np.float64)))
        cat.result(d, key, "halpha", "HA-1", values, source=["SFR_HA", "L_HA"], settings=settings,
                   diagnostics=dict(substituted=int((used & p.masks["SUBSTITUTED"]).sum()), integrated_error=None))
        if region == "total":
            continue
        common = selected & p.masks["MODEL_RAW_INPUT_OK"]
        key = cat.aperture(d, alias, "IC3392", region, "common6", bins, selected, common)
        ap = d["apertures"][key]
        rec = p.metadata["integrated"][region]
        if (ap["n_spax"], ap["n_bin"]) != (rec["pixels"], rec["bins"]):
            raise ValueError("Six-line aperture counts changed")
        for method, model in rec["models"].items():
            info = p.metadata["models"][method]
            cat.result(d, key, method, "P525-1", model["results"],
                       source=f"products.gas.metadata.integrated.{region}.models.{method}.results",
                       settings=dict(gas=settings, model=info["recipe"]),
                       diagnostics=dict(failure=model["failure"], recovery_reason=model["recovery_reason"],
                                        warnings=info["integrated_warnings"]))


def finish(folder, destination):
    """Move exactly the catalogue files, excluding filesystem metadata on external volumes."""
    files = [folder / name for name in ("integrated.dat", "integrated.json", "report.json")]
    expected = {p.name: digest(p) for p in files}
    receipt = folder / "SHA256SUMS"
    receipt.write_text("".join(f"{sha}  {name}\n" for name, sha in expected.items()))
    expected[receipt.name] = digest(receipt)
    destination.mkdir(mode=0o700, exist_ok=False)
    for path in [*files, receipt]:
        path.rename(destination / path.name)
    if any(digest(destination / name) != sha for name, sha in expected.items()):
        raise ValueError("Saved catalogue checksum mismatch")


def rehearse(root, destination):
    """Exercise the schema only. Never rebuild or overwrite a product."""
    destination = checked_directory(destination)
    if destination.exists():
        raise FileExistsError(destination)
    work = root / "work"
    mass = _reference(work / STARS / "report.json",
                      "8e5924ed2fbf495f8a7ee798e2efb6ef7056a9c7db855fbee3b0024d0cac6c07")
    gas = _reference(work / GAS / "summary.json",
                     "7164037c44a6114bbe27ac26ff9c7e3cb514b89cf608f12088aa1b5038b3c088")
    z = CHECKOUT / "new_redshifts"
    inputs = {p.name: digest(p) for p in (z, *(CHECKOUT.parent / name for name in cat.WIKIS))}
    if inputs != mass["catalogue_inputs"]:
        raise ValueError("Different catalogue input files")
    rows = wiki_rows(CHECKOUT.parent, z)
    properties = {g: {k: None if np.ma.is_masked(v) else np.asarray(v).item() for k, v in rows[g].items()}
                  for g in ("IC3392", *cat.PAIR["members"])}
    d = cat.create(inputs, properties)
    d["producer"] = {p.name: digest(p) for p in (Path(__file__), Path(cat.__file__), cat.SCHEMA,
                                                  CHECKOUT / "scripts/check_stellar.py")}
    manifests = {}
    for label in LABELS:
        band = _run(label).band
        star = "S16" if label.endswith("SFH16") else "S" + band
        g, e = "G" + band, "E" + band
        receipt = mass["runs"][label]["manifest_sha256"]
        for alias, _, product, bins in _register(d, root, manifests, label, STARS, receipt, {"stellar": star}):
            _stars(d, alias, product, bins)
        if label == band:
            receipt = gas["by_band"][band]["files"]["manifest.json"]
            for alias, role, product, bins in _register(d, root, manifests, label, GAS, receipt,
                                                         {"gas": g, "ewha": e}):
                if role == "gas":
                    _gas(d, alias, product, bins)
                elif product.metadata["redshift"] != properties["IC3392"]["z"]:
                    raise ValueError("Unexpected IC3392 EW redshift")
        cat.observe(d, "IC3392", band, star, g, e)
    for member in cat.PAIR["members"]:
        cat.observe(d, member, "7000", None, None, None)

    with TemporaryDirectory(dir=destination.parent, prefix=".p62-") as stage:
        folder = Path(stage)
        table = cat.write(d, folder)
        previous = Table.read(work / STARS / "IC3392_stellar.dat", format="ascii.ecsv")
        for i, row in enumerate(previous):
            for name in ["logMstar", *cat.PROPS]:
                if cat.resolve(d, table[i], name)["value"] != row[name]:
                    raise ValueError(f"Changed P5B {name}")
        report = dict(profile=d["profile"], manifests=manifests, matched_ids=len(rows),
                      rows=len(table), runs=len(d["runs"]), apertures=len(d["apertures"]),
                      results=len(d["results"]), files={p.name: digest(p) for p in folder.glob("integrated.*")},
                      sources=d["producer"])
        (folder / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        finish(folder, destination)
    cat.read(destination)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(rehearse(args.workspace, args.output), indent=2))
