"""Check both regular IC3392 products against the separate P5.18 and P5.20 calculations."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.io.development import development_layout
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import load_schema
from sigmango.models import jy22, nebulabayes, pyqz
from sigmango.models.inputs import BinInputs, BinSpectra, ModelInputs
from sigmango.pipeline import sources

from .check_model_compatibility import BASELINE, inputs
from .check_model_inputs import COLUMNS, exact
from .check_masks import additions
from .compare_products import sky_check


# Preserve each independent run's own source identity. Do not regenerate controls
# from the code under test when the production package changes.
SNAPSHOTS = {
    "pyqz": ("P520A-IC3392-20261214-v1", "32eda2d5833e2e1e4c971b97c4f2bce6e0db0eb1b33e475f1814530c1a65254f"),
    "nebulabayes": ("P520B-IC3392-20261214-v1", "cb80618207f0d145ca89fade575231e3e51f02077f25deb77965faa62bc0a8f0"),
    "jy22": ("P520C-IC3392-20261215-v1", "45db180a06ee95923b9f7d452499509640e3d0cccfd79ffaaa74f13adce514b9"),
}
DRIVERS = {"pyqz": pyqz, "nebulabayes": nebulabayes, "jy22": jy22}
BASELINE_REPORT = "c802c087db7891c8372dba820b7cb7c9a86748ad07d9d8bf5e6fc2cbd3200894"
FLAGS = {"PYQZ_FLAG", "PYQZ_VALID", "NB_FLAG", "NB_VALID", "NB_OH_RELIABLE", "NB_LOGU_RELIABLE",
         "NB_LOGPK_RELIABLE", "JY22_FLAG", "JY22_FIT_OK", "JY22_VALID"}
FIELDS = {name for driver in DRIVERS.values() for name in driver.IMAGES.values()}


def reference_files(work, method, band):
    name, expected = SNAPSHOTS[method]
    folder = work / name
    receipt = folder / "SHA256SUMS"
    if digest(receipt) != expected:
        raise ValueError(f"Unexpected {method} comparison receipt")
    hashes = {name: sha for sha, name in (line.split() for line in receipt.read_text().splitlines())}
    check = folder / f"{band}-check.json"
    spatial = folder / f"{band}-spatial.npz"
    for path in (check, spatial):
        if digest(path) != hashes[path.name]:
            raise ValueError(f"Changed reference {path}")
    record = json.loads(check.read_text())
    if (record["band"] != band or record["baseline"] != BASELINE or
            record.get("spatial_sha256", record["spatial"]) != hashes[spatial.name]):
        raise ValueError(f"Mismatched {method} inputs")
    return record, spatial


def baseline(work, band, layout, manifest, gas, fresh):
    folder = work / BASELINE
    corrected = inputs(folder, band)  # Checks P5.18 receipt and both NPZ digests.
    if digest(folder / "report.json") != BASELINE_REPORT:
        raise ValueError("Changed P5.18 gas and EW report")
    previous = json.loads((folder / "report.json").read_text())["by_band"][band]
    for key in ("controls", "coordinates", "c20", "outside_selection", "ew_max_count", "plasma"):
        if previous[key] != fresh[key]:
            raise ValueError(f"Unexpected change in {band} {key} comparisons")
    if ({key: fresh["archive"][key] for key in previous["archive"]} != previous["archive"]
            or len(fresh["archive"]) != len(previous["archive"]) + 2 * len(FIELDS)):
        raise ValueError("Changed historical gas or EW comparisons")
    with np.load(folder / f"{band}-inputs.npz", allow_pickle=False) as data:
        raw = BinInputs(BinSpectra(*(data["raw_" + k] for k in COLUMNS)),
                        data["raw_rows"], data["raw_legacy_counts"])
    batches = ModelInputs(corrected, raw)
    old = layout.build_dir(BASELINE) / "manifest.json"
    ref = json.loads((folder / "models.json").read_text())["by_band"][band]
    if (digest(old) != ref["products"]["manifest"] or batches.summary() != ref["summary"]
            or gas.metadata["model_inputs"] != ref["summary"]):
        raise ValueError("Changed baseline manifest or model inputs")
    counts = {}
    for family in ("gas", "ewha"):
        prior = read_fresh(old, family)
        current = gas if family == "gas" else read_fresh(manifest, family)
        extra = FIELDS | additions(band) if family == "gas" else set()
        if (prior.images.keys() & extra or prior.images.keys() | extra != current.images.keys()
                or any(current.metadata[k] != v for k, v in prior.metadata.items())):
            raise ValueError(f"Unexpected {family} inventory or metadata")
        for key, data in prior.images.items():
            exact(key, data, current.images[key])
        sky_check(prior.grid, current.grid, next(iter(prior.images.values())).shape)
        counts[family] = len(prior.images)
    return batches, counts


def headers(manifest, band):
    info = json.loads(manifest.read_text())["products"]["gas"]
    layout = development_layout(load_schema(), band, "gas")
    flags, measurements = {}, {}
    with fits.open(manifest.parent / info["path"]) as hdus:
        head = hdus[0].header
        if (head["PYQZSEED"], head["PYQZDRAW"], head["NBGRERR"], head["JY22SHA"],
                head["JY22CUT"], head["JY22OFF"]) != (20260823, 800, .10, jy22.GRID_SHA256, 25., .22):
            raise ValueError("Wrong model settings")
        for i, hdu in enumerate(hdus[1:], 1):
            name, header = hdu.name, hdu.header
            section = "quality" if i <= len(info["quality"]) else "measurement"
            if header["SECTION"] != section:
                raise ValueError(f"Misplaced {name}")
            if name not in FIELDS:
                continue
            spec = layout.sources[name][0]
            if ((header["BUNIT"], header["PHYSUNIT"], header["SCALE"], hdu.data.dtype.name)
                    != (spec.unit, spec.physical_unit, spec.scale, spec.dtype)
                    or (section == "quality") != (name in FLAGS)
                    or (hdu.data.dtype.kind == "i" and header["MISSCODE"] != -99)):
                raise ValueError(f"Unexpected {name} metadata")
            (flags if name in FLAGS else measurements)[name] = i
    if set(flags) != FLAGS or len(measurements) != 35:
        raise ValueError("Incomplete combined model layout")
    return layout, flags, measurements, len(info["quality"])


def spatial(gas, layout, method, batch, record, path, archive):
    driver = DRIVERS[method]
    meta = gas.metadata["models"][method]
    with np.load(path, allow_pickle=False) as data:
        proof = json.loads(data["evidence"].item())
        if (proof.get("sources", proof.get("source")) != record["source"]
                or proof["band"] != record["band"] or proof["recipe"] != driver.recipe()
                or meta["recipe"] != driver.recipe() or meta["failures"]):
            raise ValueError(f"Changed {method} model identity or failed bins")
        exact("BINID", data["bin_ids"], batch.spectra.bin_ids)
        values = {key: data[key] for key in driver.IMAGES}
    expected = record["comparisons"]
    full, selected = {}, {}
    for key, name in driver.IMAGES.items():
        # Derive the pixel values directly from the saved row index and original
        # spectra in the execution order for this method.
        vector = values[key]
        fill = -99 if vector.dtype.kind == "i" else np.nan
        shared = np.full(batch.rows.shape, fill, dtype=vector.dtype)
        support = batch.rows >= 0
        shared[support] = vector[batch.rows[support]]
        full[name] = exact(name, shared, gas.images[name])
        for field in layout.sources[name]:
            region = field.selection
            view = np.where(gas.masks[region], shared, fill)
            selected[field.name] = exact(field.name, view, gas.view(name, region))
    if (full != expected["full"] or selected != expected["selected"] or
            {key: archive[key] for key in selected} != expected["archive"]):
        raise ValueError(f"Changed {method} coverage, precision or archive residuals")
    valid = int(np.sum(values["valid"] == 1))
    if (meta["bins"], meta["valid"]) != (len(values["valid"]), valid):
        raise ValueError(f"Wrong {method} counts")
    outside = ~(gas.masks["HII"] | gas.masks["SF"])
    return dict(bins=meta["bins"], valid=valid, full=full, selected=selected,
                valid_outside_pixels=int(np.sum(outside & (gas.images[driver.IMAGES["valid"]] == 1))),
                archive_changed=sum(bool(archive[key]["different"]) for key in selected),
                source=record["source"], spatial_sha256=digest(path))


def integrated(gas, region, references):
    aperture = gas.metadata["integrated"][region]
    models = aperture["models"]
    if aperture["status"] != "ready" or models.keys() != DRIVERS.keys():
        raise ValueError(f"Incomplete aperture {region}")
    count = 0
    for name, driver in DRIVERS.items():
        fit = models[name]
        old = references[name]["integrated"][region]
        quantities = ("bins", "pixels", "raw")
        if name == "jy22":
            if any(fit[k] != old[k] for k in ("ratios", "covariance")):
                raise ValueError(f"Changed JY22 integrated inputs for {region}")
        else:
            quantities += ("corrected", "ebv", "ebv_error")
        if (any(aperture[k] != old[k] for k in quantities) or fit["failure"]
                or fit["recovery_reason"] != old.get("recovery_reason")
                or fit["results"].keys() != driver.IMAGES.keys() or fit["results"] != old["results"]):
            raise ValueError(f"Changed integrated {region} {name} inputs or fit")
        count += len(fit["results"])
    nb, jy = models["nebulabayes"]["results"], models["jy22"]["results"]
    return dict(matched=count, pixels=aperture["pixels"], bins=aperture["bins"],
                pyqz_recovery=models["pyqz"]["recovery_reason"], nb_pressure_reliable=nb["log_pk_reliable"],
                nb_pressure_lower=nb["log_pk_ci68_low"], jy22_chi2_min=jy["chi2_min"], jy22_fit_ok=jy["fit_ok"])


def compare(root, band, build, fresh):
    layout = Layout.from_workspace(Run("IC3392", band), root)
    manifest = layout.build_dir(build) / "manifest.json"
    gas = read_fresh(manifest, "gas")
    if (digest(manifest) != fresh["manifest_sha256"] or gas.provenance["sources"] != sources()
            or gas.provenance["build"] != build or gas.provenance["run"]["band"] != band
            or gas.provenance["inputs"]["jy22_grid"]["sha256"] != jy22.GRID_SHA256):
        raise ValueError("Wrong combined build or report")
    batches, counts = baseline(root / "work", band, layout, manifest, gas, fresh)
    schema, flags, measurements, quality = headers(manifest, band)
    models, references = {}, {}
    for method in DRIVERS:
        record, path = reference_files(root / "work", method, band)
        references[method] = record
        models[method] = spatial(gas, schema, method, batches.for_method(method), record, path, fresh["archive"])
    regions = {key: integrated(gas, key, references) for key in ("HII", "SF")}
    rows = batches.raw.rows
    reliable = np.logical_and.reduce([gas.images[f"NB_{k}_RELIABLE"] == 1 for k in ("OH", "LOGU", "LOGPK")])
    return dict(manifest_sha256=digest(manifest), gas_images=len(gas.images), unchanged=counts, quality=quality,
                flags=flags, measurements=measurements, models=models, integrated=regions,
                jy22_fit_ok=int(np.unique(rows[gas.images["JY22_FIT_OK"] == 1]).size),
                nb_all_reliable=int(np.unique(batches.corrected.rows[reliable]).size))


def report(root, build, fresh, output):
    if output.exists():
        raise FileExistsError(output)
    controls = json.loads(fresh.read_text())
    if controls["build"] != build:
        raise ValueError("Unexpected gas and EW report")
    records = {}
    for band in ("7000", "8900"):
        records[band] = compare(root, band, build, controls["by_band"][band])
        print(band, "matched previous images", records[band]["unchanged"], "and all model fields", flush=True)
    result = dict(build=build, sources=fingerprint(sources()), script=digest(__file__),
                  fresh=digest(fresh), snapshots=SNAPSHOTS, by_band=records)
    with output.open("x") as stream:
        json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--fresh", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    report(args.workspace.resolve(strict=True), args.build, args.fresh, args.report)


if __name__ == "__main__":
    main()
