"""Compare matched native and inherited 7000 Å inputs in the Paper II and Ke01 readers."""

import argparse
from collections import Counter
from contextlib import ExitStack
from dataclasses import asdict
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema

from .check_notebooks import FAMILIES, FIELDS, MIXED, link, paths_for, run_paper
from .compare_products import compare_image
from .consumer_rules import NOTEBOOKS
from .consumer_trace import notebook_cells
from .inventory import transfer_records
from .ke01_check import run_ke01


BUILDS = {
    "IC3392": dict(stellar="P5B-IC3392-20261214-v1", gas="P525-IC3392-20261215-v1",
                   ewha="P525-IC3392-20261215-v1"),
    "NGC4321": {k: f"P72-NGC4321-{k}-20261215-v1" for k in FAMILIES.values()},
}
TRANSFERS = {"IC3392": "IC3392-20261214", "NGC4321": "NGC4321-20261215"}
PROJECT = CHECKOUT.parent


def compare_fields(old, new, *, exact=False):
    """Retain the exact decision for each array, even for tiny recalculation residuals."""
    if not old or old.keys() != new.keys():
        raise ValueError("Missing or changed notebook fields")
    result = {}
    for key, values in old.items():
        a, b = np.asarray(values), np.asarray(new[key])
        if a.dtype.kind not in "biuf":
            raise ValueError(f"Unexpected type for {key}")
        diff = compare_image(a, b)
        if diff["coverage_changes"] or (diff["different"] and (exact or a.dtype.kind != "f")):
            raise ValueError(f"Changed support, selection or discrete value in {key} {diff}")
        if a.dtype.kind == "b":
            diff["true"] = int(a.sum())
        result[key] = diff
    return result


def gas_header(settings, archive):
    # select_regions implements the two-diagram mode. Reproduce the writer's
    # FITS decimal precision for SFRCOEF before checking the legacy interface.
    h = fits.Header()
    h.update(BPTMODE="both", CUT_SN=settings["cut"], NOISE=settings["noise"],
             DIST_MPC=settings["distance_mpc"], DUSTLAW=settings["law"].lower(),
             SFRCOEF=settings["sfr_coefficient"])
    h = fits.Header.fromstring(h.tostring())
    for key in h:
        if archive[key] != h[key]:
            raise ValueError(f"Different notebook header setting {key}")
    return h


def verify_profile(p):
    """Check the counts and pooled linear mean with unit weight per selected spaxel."""
    for i, (lo, hi) in enumerate(zip(p["trend_left"], p["trend_right"], strict=True)):
        def values(group):
            x = p[group.lower() + "_x"]
            member = (x >= lo) & ((x <= hi) if hi == 11. else (x < hi))
            if member.sum() != p["trend_N_" + group][i]:
                raise ValueError(f"Wrong spaxel weight for {group}")
            return 10. ** p[group.lower() + "_y"][member]

        sf = values("SF")
        upper = values("upper")
        if (len(sf) < 10 or np.log10(sf.mean()) != p["trend_log_mean_linear_SF"][i]
                or np.log10(np.concatenate((sf, upper)).mean()) != p["trend_log_mean_linear_SF_upper"][i]):
            raise ValueError(f"Wrong linear profile in [{lo}, {hi}]")


def sources(root, cube):
    """Resolve only the two matched routes, reusing the dated transfer records."""
    run = Run(cube, "7000")
    records, hashes = transfer_records(root / "references" / TRANSFERS[cube])
    old = paths_for(root / "references/further" / run.branch, cube, MIXED)
    ngist = root / "ngist" / run.branch
    upstream = paths_for(ngist, cube, MIXED)
    for kind in ("sfh", "mask"):
        old[kind] = upstream[kind]
    raw = dict(gas_bin=ngist / cube / f"{cube}_gas_bin_maps.fits",
               spatial_binning=ngist / cube / f"{cube}_spatial_binning_maps.fits",
               mask=old["mask"], sfh_maps=old["sfh"])
    inputs = {}
    for path in dict.fromkeys([*old.values(), *raw.values()]):
        rel = path.relative_to(root)
        row = records[rel]
        # The PHANGS transfer includes a full readback and nanosecond timestamps.
        # IC3392 has no matching timestamp receipt, so hash the selected inputs.
        if (row["bytes"] != path.stat().st_size or
                (row.get("mtime_ns") != path.stat().st_mtime_ns and digest(path) != row["sha256"]) or
                (cube == "NGC4321" and row["readback"] != row["sha256"])):
            raise ValueError(f"Changed notebook input {path}")
        inputs[str(rel)] = row["sha256"]
    return old, raw, dict(transfer=hashes, files=inputs, builds={}, maps={}, classes={})


def project(root, cube, kind, original, raw, destination, report):
    """Expose only requested native fields under the loader's legacy EXTNAMEs."""
    family = FAMILIES[kind]
    run = Run(cube, "7000", "SFH16" if kind == "mass" else "regular")
    build = BUILDS[cube][family]
    manifest = Layout.from_workspace(run, root).build_dir(build) / "manifest.json"
    data = read_fresh(manifest, family)
    record = data.provenance
    if record["run"] != asdict(run) or record["build"] != build:
        raise ValueError("Unexpected product identity")
    for role, path in raw.items():
        if role in record["inputs"] and record["inputs"][role] != dict(
                name=path.name, sha256=report["files"][str(path.relative_to(root))]):
            raise ValueError(f"Inconsistent native {role}")
    report["builds"][family] = dict(manifest=str(manifest.relative_to(root)), sha256=digest(manifest),
                                    product_sha256=json.loads(manifest.read_text())["products"][family]["sha256"])
    schema = load_schema()
    label = MIXED if kind == "mass" else "7000"
    destination.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        old = stack.enter_context(fits.open(original, mode="denywrite"))
        opened = {}
        header = fits.Header()
        if kind == "gas":
            header = gas_header(record["settings"]["gas"], old[0].header)
            report["header"] = dict(header)
            for key in ("NII_BPT", "SII_BPT"):
                check_grid(old[key].header, data.grid)
                report["maps"].update(compare_fields({key: old[key].data}, {key: data.images[key]}, exact=True))
                codes, counts = np.unique(data.images[key], return_counts=True)
                report["classes"][key] = dict(zip(map(str, codes), map(int, counts)))
            for region in ("HII", "SF"):
                hb = old[f"HB4861_FLUX_CORR_{region}"]
                check_grid(hb.header, data.grid)
                report["maps"].update(compare_fields({region: np.isfinite(hb.data)}, {region: data.masks[region]}))
        hdus = [fits.PrimaryHDU(header=header)]
        for key in FIELDS[kind]:
            field = schema.resolve(label, family, key)
            upstream = field.action == "Reference"
            if upstream:
                path = raw[field.requires.split(".")[-1]]
                if path not in opened:
                    opened[path] = stack.enter_context(fits.open(path, mode="denywrite"))
                hdu = opened[path][field.target]
                values, sky = hdu.data, hdu.header
                check_grid(sky, data.grid)
            else:
                values = data.view(field.target, field.selection) if field.selection else data.images[field.target]
                sky = data.grid
            check_grid(old[key].header, data.grid)
            report["maps"].update(compare_fields({key: old[key].data}, {key: values}, exact=upstream))
            hdus.append(fits.ImageHDU(data=values, header=sky, name=key))
        fits.HDUList(hdus).writeto(destination, checksum=True)


def bpt(cells, paths):
    result = run_ke01(cells, paths)
    grid = WCS(fits.getheader(paths["gas"], "HA6562_FLUX")).celestial
    delta = np.column_stack((result["x_pix"], result["y_pix"])) + 1 - grid.wcs.crpix
    xy = np.einsum("ij,nj->ni", grid.pixel_scale_matrix, delta) * 3600
    measured = np.column_stack((result["east_arcsec"], result["north_arcsec"]))
    if not np.isfinite(xy).all() or not np.array_equal(xy, measured):
        raise ValueError("Inconsistent Ke01 centroids")
    for key in ("N2", "S2", "O3"):
        if not np.isfinite(result[key]).any():
            raise ValueError(f"Empty corrected ratio {key}")
    return result


def replay(root, cube, storage, links):
    sources_used = {key: NOTEBOOKS[key] for key in ("paper", "ke")}
    cells = {k: notebook_cells(PROJECT / name, sha) for k, (name, sha) in sources_used.items()}
    print(f"{cube} verifying references and native builds", flush=True)
    archive, raw, report = sources(root, cube)
    projected = paths_for(storage, cube, MIXED)
    for kind in FAMILIES:
        project(root, cube, kind, archive[kind], raw, projected[kind], report)
    paths = {}
    for route in ("inherited", "native"):
        paths[route] = paths_for(links / route, cube, MIXED)
        for k, path in paths[route].items():
            target = projected[k] if route == "native" and k in FAMILIES else archive[k]
            link(path, target)
    print(f"{cube} comparing Paper II cells 2–4", flush=True)
    paper = [run_paper(cells["paper"], links / route, PROJECT) for route in paths]
    for p in paper:
        if {k for k in p if k.endswith("_sf_ids")} != {cube + "_sf_ids"}:
            raise ValueError("Wrong Paper II sample")
        verify_profile(p)
    report["paper"] = compare_fields(*paper)
    print(f"{cube} comparing Ke01 readers, sides and pair selections", flush=True)
    ke = [bpt(cells["ke"], path) for path in paths.values()]
    report["ke"] = compare_fields(*ke)
    for name, sha in sources_used.values():
        notebook_cells(PROJECT / name, sha)
    report.update(cube=cube, band="7000", stellar="SFH16", gas="regular", ewha="regular",
                  notebooks=dict(sources_used.values()), project={name: digest(PROJECT / name) for name in
                  ("MAUVE_effective_radii.csv", "mauve_master_wiki_newclass.fits", "MAUVE_galaxy_colors.dat")},
                  scripts={name: digest(CHECKOUT / "scripts" / name) for name in
                  ("check_native_notebooks.py", "check_notebooks.py", "ke01_check.py", "consumer_trace.py",
                   "consumer_rules.py", "compare_products.py")})
    report["status"] = {group: dict(Counter(d["status"] for d in report[group].values()))
                        for group in ("maps", "paper", "ke")}
    # Preserve paired values, pixel identities and weights for direct inspection.
    saved = {}
    for route, p, k in zip(paths, paper, ke, strict=True):
        for key, values in p.items():
            if key.startswith("trend_") or key.endswith(("_ids", "_x", "_y")):
                saved[f"{route}_{key}"] = values
        for key in ("N2", "S2", "O3", "N2_side", "S2_side", "bin_id", "strict_pairs", "pixel_id",
                    "anchor_pixel_id", "reference_pixel_id", "spaxel_weights"):
            saved[f"{route}_{key}"] = k[key]
    return report, saved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--cube", choices=list(BUILDS), required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    root, out = checked_directory(args.workspace), checked_directory(args.report)
    if out.exists():
        raise FileExistsError(out)
    # exFAT holds the staged FITS. Only the temporary symlinks need APFS.
    with (TemporaryDirectory(dir=checked_directory(args.scratch)) as storage,
          TemporaryDirectory(dir="/private/tmp") as links):
        report, saved = replay(root, args.cube, Path(storage), Path(links))
    out.mkdir()
    with (out / "selected.npz").open("xb") as stream:
        np.savez_compressed(stream, **saved)
    (out / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    (out / "SHA256SUMS").write_text("".join(f"{digest(out / f)}  {f}\n" for f in ("report.json", "selected.npz")))
    print(args.cube, report["status"])


if __name__ == "__main__":
    main()
