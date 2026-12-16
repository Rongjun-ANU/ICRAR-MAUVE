"""Bind the seven IC3392 comparisons to one verified P0 inventory and recipe."""

import argparse
import json
import re
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits

from .inventory import BRANCHES, ConfigLoader, digest, expected_slots, transfer_records, write_csv


# These are input roles for reproducing the archived processing sequence.
# An optional mask in the executable is part of this particular frozen selection.
STAGES = {
    "mass": ("Mass.sh", "Mass.py", "mass", ("observed_cube", "spatial_binning",
                                             "sfh_maps", "sfh_weights", "config")),
    "gas": ("SFR.sh", "SFR+Z.py", "sfr", ("gas_bin", "mass_reference", "mask")),
    "ew": ("proxy_EWHa.sh", "proxy_EWHa.py", "proxy_ewha",
           ("gas_reference", "mass_reference", "continuum")),
}


def build_pairs(cube, rows):
    """Assign fixed references by branch, full path and role. Never pick a fallback."""
    slots = {(s.run, s.variant, s.role): s for s in expected_slots(cube)}
    files = {}
    for row in rows:
        identity = row["run"], row["variant"], row["role"]
        slot = slots.pop(identity, None)
        path = Path(row["path"])
        if (not slot or row["cube"] != cube or row["status"] != "ok"
                or row["keyword"] != "" or path.parent != slot.directory
                or slot.keyword(path.name) != "" or row["path"] != path.as_posix()):
            raise ValueError(f"Unexpected, duplicate or unverified {identity} at {path}")
        label = "_SFH16" if slot.variant == "SFH16" else ""
        key = f"{slot.run}{label}.{slot.role}"
        files[key] = {k: row[k] for k in ("run", "variant", "role", "path", "bytes", "sha256")}
    if slots:
        raise ValueError(f"Missing reference roles {sorted(slots)}")

    pairs = []
    for run, variant, _, _ in BRANCHES:
        refit = variant == "SFH16"
        branch = run + ("_SFH16" if refit else "")
        for stage in (("mass",) if refit else STAGES):
            wrapper, driver, _, roles = STAGES[stage]
            inputs = {}
            for role in roles:
                owner = {"observed_cube": "shared", "spatial_binning": run}.get(role, branch)
                inputs[role] = f"{owner}.{role}"
            pairs.append(dict(id=f"{branch}.{stage}", run=run, variant=variant, stage=stage,
                              wrapper=wrapper, driver=driver, inputs=inputs,
                              run_record=f"{branch}.run_log", target=f"{branch}.{stage}_reference"))
    used = {key for p in pairs for key in (*p["inputs"].values(), p["target"], p["run_record"])}
    if not used <= files.keys():
        raise ValueError(f"Unresolved input IDs {used - files.keys()}")
    return dict(cube=cube, files=dict(sorted(files.items())), pairs=pairs,
                context_only=sorted(files.keys() - used))


def check_weights(sfh, header):
    for key in ("METHOD", "LMIN", "LMAX", "MDEG", "NORM_TEMP", "TEMPLATE_SET", "LIBRARY", "LSF_TEMP"):
        expected, actual = sfh[key], header.get(key)
        if key == "LIBRARY":
            expected, actual = (str(v).rstrip("/") for v in (expected, actual))
        if expected != actual:
            raise ValueError(f"Weights and CONFIG disagree on {key}: {expected!r} vs {actual!r}")


def config_digest(header):
    """Reassemble a SHA-256 split across adjacent ML_R history cards."""
    prefix = "ML_R config_sha256="
    cards = list(header.get("HISTORY", []))
    starts = [i for i, text in enumerate(cards) if text.startswith(prefix)]
    if len(starts) != 1:
        raise ValueError("Expected one CONFIG digest in ML_R")
    i = starts[0]
    value = cards[i][len(prefix):]
    while len(value) < 64 and i + 1 < len(cards):
        i += 1
        value += cards[i]
    if not re.fullmatch("[0-9a-f]{64}", value):
        raise ValueError("Invalid ML_R CONFIG digest")
    return value


def check_ew_sources(header, cube, files):
    expected = dict(files, GALAXY=cube, ZFILE="new_redshifts", RSRC="magnitude_r_uncorrected",
                    HA_SRC="HA6562_FLUX", VELSRC="HA6562_VEL", CNTSRC="DATA", BINMODE=True)
    for key, value in expected.items():
        if header.get(key) != value:
            raise ValueError(f"EW {key} does not match {value!r}")


def bin_indices(bins):
    selected = np.isfinite(bins) & (bins >= 0)
    ids = bins[selected]
    if (not ids.size or np.any(ids != np.floor(ids)) or ids.max() >= bins.size):
        raise ValueError("Invalid spatial BINID")
    return selected, ids.astype(np.int64)


def mean_per_bin(bins, values):
    """Reconstruct only the stored EW inputs, following proxy_EWHa.py:536-562."""
    if bins.shape != values.shape:
        raise ValueError("EW input and BINID have different shapes")
    selected, ids = bin_indices(bins)
    flux = np.asarray(values[selected], dtype=np.float64)
    valid = np.isfinite(flux)
    count = np.bincount(ids[valid], minlength=ids.max() + 1)
    total = np.bincount(ids[valid], weights=flux[valid], minlength=len(count))
    means = np.divide(total, count, out=np.full(len(count), np.nan), where=count > 0)
    result = np.full(bins.shape, np.nan)
    result[selected] = means[ids]
    return result


def record_status(path):
    if path is None:
        return "not_checked"
    if not path.is_file():
        return "absent"
    return "present_unverified" if path.stat().st_size else "empty"


def processing_records(graph, workspace, legacy):
    """Only inspect file presence. Never assign the nGIST LOGFILE as a driver log."""
    rows = []
    for pair in graph["pairs"]:
        logs = STAGES[pair["stage"]][2] + "_logs"
        directory = Path(graph["files"][pair["target"]]["path"]).parent
        relative = Path(directory.parent.name) / logs / (directory.name + ".log")
        rows.append(dict(pair=pair["id"], ngist_record=pair["run_record"],
                         expected_relative_log=relative.as_posix(),
                         external=record_status(workspace / "references/further" / relative),
                         legacy=record_status(legacy / relative if legacy else None)))
    return rows


def same_map(source, saved, label):
    if not np.array_equal(source, saved, equal_nan=True):
        raise ValueError(f"Pairing failed for {label}")


def mass_evidence(inputs, target, frozen, cube_shape):
    cfg = yaml.load(inputs["config"].read_text(), Loader=ConfigLoader)
    if (cfg["GENERAL"]["RUN_ID"] != inputs["config"].parent.name
            or cfg["SFH"] != frozen["SFH"] or digest(inputs["config"]) != frozen["sha256"]):
        raise ValueError("CONFIG differs from the pinned fit")
    with fits.open(inputs["spatial_binning"]) as original, fits.open(target) as archive:
        if original[1].name != "BINID":
            raise ValueError("Mass.py expects spatial BINID in extension 1")
        bins = original[1].data
        same_map(bins, archive["BINID"].data, "mass BINID")
        if config_digest(archive["ML_R"].header) != frozen["sha256"]:
            raise ValueError("Archived ML_R names another CONFIG")
        _, ids = bin_indices(bins)
        shape = bins.shape
    with fits.open(inputs["sfh_maps"]) as sfh, fits.open(inputs["sfh_weights"]) as weights:
        if sfh["EBV"].shape != shape or cube_shape[-2:] != shape:
            raise ValueError("Mass EBV, observed DATA and spatial binning shapes differ")
        if (weights[1].name != "WEIGHTS" or weights[2].name != "GRID"
                or "WEIGHTS" not in weights[1].columns.names):
            raise ValueError("Unexpected WEIGHTS or GRID layout")
        hdr = weights[1].header
        check_weights(cfg["SFH"], hdr)
        rows = hdr["NAXIS2"]
        templates = weights[2].header["NAXIS2"]
        if not np.array_equal(np.unique(ids), np.arange(rows)):
            raise ValueError("Weight rows do not cover the observed BINID sequence")
        if weights[1].columns["WEIGHTS"].format.repeat != templates:
            raise ValueError("Weight vector length differs from GRID")
    return dict(config_sha256_matches_ML_R=True, inherited_BINID_equal=True,
                sfh_mdeg=hdr["MDEG"], bins_and_weight_rows=rows, grid_rows=templates,
                ebv_and_binning_shape_yx=list(shape))


def gas_evidence(inputs, target):
    # The gas BIN_ID is a copied gas field. The driver groups by stellar BINID.
    copied = ["BIN_ID", "HA6562_FLUX", "HA6562_FLUX_ERR", "HA6562_VEL"]
    with fits.open(inputs["mass_reference"]) as mass, fits.open(inputs["gas_bin"]) as raw, \
            fits.open(target) as saved, fits.open(inputs["mask"]) as mask:
        shape = mass["BINID"].shape
        for key in copied:
            if raw[key].shape != shape:
                raise ValueError(f"{key} and ordinary mass BINID shapes differ")
            same_map(raw[key].data, saved[key].data, f"gas {key}")
        mask_rows = mask["MASKFILE"].header["NAXIS2"]
        if "MASK" not in mask["MASKFILE"].columns.names or mask_rows != np.prod(shape):
            raise ValueError("Spatial mask does not cover the gas field")
    return dict(copied_fields_equal=copied, mass_field="BINID", mask_rows=mask_rows,
                attribution="Mass and mask paths follow the frozen driver and run layout.")


def ew_evidence(cube, inputs, target, redshift):
    sources = {key: inputs[role].name for key, role in (
        ("BINFILE", "mass_reference"), ("GASFILE", "gas_reference"), ("CNTFILE", "continuum"))}
    with fits.open(inputs["mass_reference"]) as mass, fits.open(inputs["gas_reference"]) as gas, \
            fits.open(inputs["continuum"]) as cont, fits.open(target) as ew:
        hdr = ew[0].header
        check_ew_sources(hdr, cube, sources)
        bins = mass["BINID"].data
        if hdr["REDSHIFT"] != redshift or cont["DATA"].shape[-2:] != bins.shape:
            raise ValueError("EW redshift or continuum footprint mismatch")
        if ew[0].name != "OBS_HA6562_FLUX" or gas[hdr["VELSRC"]].shape != bins.shape:
            raise ValueError("EW primary field or velocity footprint mismatch")
        ha = mean_per_bin(bins, gas[hdr["HA_SRC"]].data)
        same_map(ha, ew[0].data, "EW observed H-alpha")
        mag = np.asarray(mass[hdr["RSRC"]].data, dtype=np.float64)
        expected = mean_per_bin(bins, 10 ** ((22.5 - mag) / 2.5))
        measured = ew["OBS_R_FLUX"].data
        valid = np.isfinite(expected)
        same_map(valid, np.isfinite(measured), "EW R-band support")
        if not valid.any():
            raise ValueError("EW R-band comparison has no shared support")
        delta = np.abs(expected[valid] - measured[valid])
        # Keep a measured discrepancy separate from any future science tolerance.
        return dict(matched_source_names=sources, observed_Ha_equal=True,
                    continuum_channels=cont["DATA"].shape[0], R_support_equal=True,
                    R_finite_pixels=int(valid.sum()), R_unequal_pixels=int(np.count_nonzero(delta)),
                    R_max_abs_delta_nanomaggies=float(delta.max()))


def check_pairs(graph, root, recipe):
    paths = {key: root / item["path"] for key, item in graph["files"].items()}
    with fits.open(paths["shared.observed_cube"], lazy_load_hdus=True) as observed:
        shape = observed["DATA"].shape
    graph["observed_shape_zyx"] = list(shape)
    for pair in graph["pairs"]:
        target = paths[pair["target"]]
        inputs = {role: paths[key] for role, key in pair["inputs"].items()}
        if pair["stage"] == "mass":
            branch = pair["id"].split(".")[0]
            fit = recipe["ngist"]["runs"][branch]
            info = mass_evidence(inputs, target, fit, shape)
        elif pair["stage"] == "gas":
            info = gas_evidence(inputs, target)
        else:
            info = ew_evidence(graph["cube"], inputs, target, recipe["geometry"]["redshift"])
        pair["evidence"] = info
    with fits.open(paths["7000.mass_reference"]) as regular, \
            fits.open(paths["7000_SFH16.mass_reference"]) as refit:
        graph["same_7000_uncorrected_R"] = np.array_equal(
            regular["MAGNITUDE_R_UNCORRECTED"].data,
            refit["MAGNITUDE_R_UNCORRECTED"].data, equal_nan=True)


def verified_file(folder, name):
    """Use checksums from the selected snapshot, without rehashing unrelated resources."""
    target = folder / name
    lines = (folder / "SHA256SUMS").read_text().splitlines()
    expected = [s for s, p in (line.split("  ", 1) for line in lines) if p == name]
    if target.resolve() != target or expected != [digest(target)]:
        raise ValueError(f"Unverified record {target}")
    return target


def load_selection(root, inventory_id, snapshot):
    refs = root / "references"
    inv = refs / "inventory" / inventory_id
    frozen = refs / "legacy-pipeline" / snapshot
    runtime = refs / "runtime" / snapshot
    inventory = json.loads(verified_file(inv, "manifest.json").read_text())
    recipe = yaml.safe_load(verified_file(runtime, "legacy_recipe.yaml").read_text())
    pipeline = json.loads(verified_file(frozen, "manifest.json").read_text())
    identity = recipe["record"]
    if (inventory["transfer"] != pipeline["data_manifest"]
            or inventory["cube"] != identity["target"]
            or pipeline["id"] != snapshot or identity["snapshot"] != snapshot
            or identity["source_checksums_sha256"] != digest(frozen / "SHA256SUMS")):
        raise ValueError("Inconsistent inventory, source snapshot or runtime recipe")
    graph = build_pairs(inventory["cube"], inventory["files"])
    transfer = refs / inventory["transfer"]
    if transfer.resolve().parent != refs:
        raise ValueError("Invalid transfer directory")
    records, hashes = transfer_records(transfer)
    if inventory["transfer_sha256"] != hashes:
        raise ValueError("Transfer metadata changed since the inventory")
    selected = {Path(f["path"]): f for f in graph["files"].values()}
    if len(selected) != len(graph["files"]) or selected.keys() != records.keys():
        raise ValueError("Inventory paths differ from transfer selection")
    for relative, item in selected.items():
        path = root / relative
        if (not path.is_file() or path.resolve() != path or path.stat().st_size != item["bytes"]
                or any(item[k] != records[relative][k] for k in ("bytes", "sha256"))):
            raise ValueError(f"File identity mismatch for {relative}")
    for name, expected in identity["source_sha256"].items():
        if digest(frozen / "source" / name) != expected:
            raise ValueError(f"Changed processing source {name}")
    redshifts = verified_file(frozen, "resources/new_redshifts")
    matches = [line.split()[1] for line in redshifts.read_text().splitlines()
               if line.split()[:1] == [graph["cube"]]]
    if len(matches) != 1 or float(matches[0]) != recipe["geometry"]["redshift"]:
        raise ValueError("Missing, duplicate or mismatched systemic redshift")
    graph["records"] = {str(folder.relative_to(root)): digest(folder / "SHA256SUMS")
                        for folder in (inv, frozen, runtime)}
    graph["transfer"] = inventory["transfer"]
    graph["recipe"] = str((runtime / "legacy_recipe.yaml").relative_to(root))
    return graph, recipe


def write_pairs(graph, logs, output):
    edges = []
    for pair in graph["pairs"]:
        for role, key in pair["inputs"].items():
            edges.append(dict(pair=pair["id"], driver=pair["driver"], role=role,
                              input_id=key, input_path=graph["files"][key]["path"],
                              target_id=pair["target"], target_path=graph["files"][pair["target"]]["path"]))
    text = yaml.safe_dump(graph, sort_keys=False, width=104)
    if yaml.safe_load(text) != graph:
        raise ValueError("Pairing YAML failed readback")
    output.mkdir(parents=True, exist_ok=False)
    (output / "pairings.yaml").write_text(text)
    write_csv(output / "dependencies.csv", edges[0].keys(), edges)
    write_csv(output / "processing_records.csv", logs[0].keys(), logs)
    names = ("pairings.yaml", "dependencies.csv", "processing_records.csv")
    (output / "SHA256SUMS").write_text("".join(f"{digest(output / name)}  {name}\n" for name in names))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True, help="P0.3 inventory directory ID")
    parser.add_argument("--snapshot", required=True, help="Common P0.1 and P0.2 directory ID")
    parser.add_argument("--legacy-root", type=Path, help="Check prior driver log names here")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    out = args.output.resolve()
    if not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", x)
               for x in (args.inventory, args.snapshot)):
        parser.error("Invalid inventory or snapshot ID")
    if (out.exists() or out.is_relative_to(Path(__file__).resolve().parents[1])
            or (out.is_relative_to(root) and not out.is_relative_to(root / "references/pairings"))):
        parser.error("Choose an unused private output directory outside the input trees and checkout")
    if args.legacy_root and not args.legacy_root.is_dir():
        parser.error("Legacy root is missing")
    graph, recipe = load_selection(root, args.inventory, args.snapshot)
    check_pairs(graph, root, recipe)
    logs = processing_records(graph, root, args.legacy_root)
    write_pairs(graph, logs, out)
    print(f"Wrote {len(graph['pairs'])} pairings for {graph['cube']} to {out}")


if __name__ == "__main__":
    main()
