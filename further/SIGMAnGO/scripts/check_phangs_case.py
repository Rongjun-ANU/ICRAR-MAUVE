"""Compare one new PHANGS product to its matched inherited map. No model rerun."""

import argparse
from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.coverage import LineCoverage, OII_RED
from sigmango.geometry import check_grid
from sigmango.io.development import development_layout
from sigmango.io.inputs import checked_directory, require_file
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.surveys.mauve import PHANGS_NATIVE

from .check_fresh import predicted
from .compare_products import compare_image
from .inventory import transfer_records
from .matrix_inputs import SUFFIX, label


def gas_targets(coverage):
    keys = ["NII_BPT", "SII_BPT", "GAS_E_BV_BD", "GAS_E_BV_BD_ERR", "HALPHA_SFR_CORR", "NE_SII"]
    for line in ("HA6562", "HB4861", "NII5754", *OII_RED):
        if line in coverage.lines:
            keys.extend((line + "_FLUX_CORR", line + "_FLUX_ERR_CORR"))
    for region in ("HII", "SF"):
        keys.extend(k + "_" + region for k in
                    ("HB4861_FLUX_CORR", "HALPHA_SFR_CORR", "O_H_D16", "O_H_PYQZ", "PYQZ_FLAG",
                     "PYQZ_VALID", "O_H_NEBULABAYES", "NB_FLAG", "NB_VALID", "NB_OH_RELIABLE",
                     "NB_LOGU_RELIABLE", "NB_LOGPK_RELIABLE", "O_H_JY22", "JY22_VALID",
                     "JY22_FIT_OK", "JY22_FLAG"))
        if coverage.supports("TE_NII"):
            keys.extend(("TE_NII_" + region, "O_H_NII_K25_" + region))
        if coverage.supports("NII_OII7325"):
            keys.append("O_H_NII_OII7325_" + region)
    return keys


def compare_counts(old, native):
    """Keep wrapped legacy counts visible. Never narrow the native counts."""
    if old.dtype.kind != "i" or native.dtype.name not in ("int32", "int64") or np.any(native < 0):
        raise ValueError("Invalid count image")
    limit = np.iinfo(old.dtype).max
    return dict(compare_image(old.astype(native.dtype), native), legacy_negative=int((old < 0).sum()),
                exceeds_legacy_range=int((native > limit).sum()), max_count=int(native.max()))


def compare(root, run, build, module, transfer):
    manifest = Layout.from_workspace(run, root).build_dir(build) / "manifest.json"
    product = read_fresh(manifest, module)
    provenance = product.provenance
    if provenance["run"] != asdict(run) or provenance["build"] != build:
        raise ValueError("Different cube, fit or build")
    records, transfer_hashes = transfer_records(transfer)
    names = {row["sha256"] for row in records.values()}
    for key, entry in provenance["inputs"].items():
        if key in {"config", "binning_config", "observed_cube", "spatial_binning", "gas_bin", "continuum",
                   "sfh_maps", "sfh_weights", "sfh_weights_mc", "run_log", "mask"} and entry["sha256"] not in names:
            raise ValueError(f"Input not in transfer for {key}")
    path = Path("references/further") / run.branch / run.folder / f"{run.run_id}_{SUFFIX[module]}.fits"
    reference = require_file(root / path)
    row = records[path]
    if (row["role"] != "legacy" or row["bytes"] != reference.stat().st_size
            or row["mtime_ns"] != reference.stat().st_mtime_ns or row["sha256"] != row["readback"]):
        raise ValueError(f"Review changed reference {reference}")
    meta = product.metadata
    coverage = None
    if module == "gas":
        c = meta["coverage"]
        coverage = LineCoverage(c["lower"], c["upper"], frozenset(c["fluxes"]), frozenset(c["errors"]))
        if coverage.describe() != c:
            raise ValueError("Stored coverage inconsistent")
    layout = development_layout(load_schema(), label(run), module, coverage=coverage)
    keys = (gas_targets(coverage) if module == "gas" else
            list(product.images) if module == "ewha" else list(layout.targets))
    comparisons = {}
    with fits.open(reference, mode="denywrite") as old:
        for key in sorted(keys, key=old.index_of):
            h = old[key]
            # The archive EW primary is ICRS while its other images share the FK5 comparison grid.
            by_index = module == "ewha" and key == "OBS_HA6562_FLUX"
            if not by_index:
                check_grid(h.header, product.grid)
            actual = predicted(product, layout, key) if module == "gas" else product.images[product.image_name(key)]
            expected = h.data
            diff = (compare_counts(expected, actual) if key == "CONT_HA_NPIX"
                    else compare_image(expected, actual))
            if key in ("HB4861_FLUX_CORR_HII", "HB4861_FLUX_CORR_SF"):
                region = key.rsplit("_", 1)[1]
                comparisons[region] = compare_image(np.isfinite(expected), product.masks[region])
            comparisons[key] = dict(diff, unit=h.header.get("BUNIT", ""), by_index=by_index)
    record = json.loads(manifest.read_text())["products"][module]
    info = dict(run=label(run), cube=run.cube, module=module, build=build, manifest=str(manifest),
                manifest_sha256=digest(manifest), product_sha256=record["sha256"],
                bytes=(manifest.parent / record["path"]).stat().st_size, reference=str(path),
                reference_sha256=row["sha256"], transfer=transfer_hashes, comparisons=comparisons,
                counts=dict(Counter(v["status"] for v in comparisons.values())))
    if module == "gas":
        info.update(models={k: {key: v[key] for key in ("bins", "valid", "failures")}
                            for k, v in meta["models"].items()},
                    regions={k: int(product.masks[k].sum()) for k in ("HII", "SF")},
                    nii5754_finite=int(np.isfinite(product.images["NII5754_FLUX_CORR"]).sum()),
                    integrated=meta["integrated"])
    elif module == "stellar":
        info.update(integrated=meta["integrated"], ebv_error=meta["ebv_error_source"],
                    stat_bins=meta["photometry"]["stat_bins"])
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--transfer", required=True, type=Path)
    parser.add_argument("--cube", required=True, choices=sorted(PHANGS_NATIVE))
    parser.add_argument("--band", required=True, choices=("7000", "8900"))
    parser.add_argument("--variant", default="regular", choices=("regular", "SFH16"))
    parser.add_argument("--module", required=True, choices=tuple(SUFFIX))
    parser.add_argument("--build", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = compare(checked_directory(args.workspace), Run(args.cube, args.band, args.variant),
                     args.build, args.module, checked_directory(args.transfer))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(result["run"], result["module"], result["counts"])
