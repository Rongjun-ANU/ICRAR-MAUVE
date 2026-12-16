"""Run pinned P4 notebook loaders against the old products and SIGMAnGO views."""

import argparse
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd

from sigmango import Galaxy, Run
from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.regions import footprint, select_regions
from sigmango.surveys.mauve import check_name

from .compare_products import compare_image
from .consumer_rules import NOTEBOOKS, LINES, PAIR_SEG
from .consumer_trace import notebook_cells
from .hdu_inventory import inputs
from .reference_support import binned_values


PAIR = "NGC4567_8"
MIXED = "7000_SFH16"
TAGS = {"mass": "spatial_binning_maps_further", "sfh": "sfh_maps",
        "gas": "gas_bin_maps_further", "ew": "proxy_EW_maps_further", "mask": "mask"}
ROLES = {"mass": "mass_reference", "sfh": "sfh_maps", "gas": "gas_reference",
         "ew": "ew_reference", "mask": "mask"}
FAMILIES = {"gas": "gas", "mass": "stellar", "ew": "ewha"}
FIELDS = {
    "gas": ("BIN_ID", "LOGSFR_SURFACE_DENSITY_HII", "LOGSFR_SURFACE_DENSITY_UPPER",
            "LOGSFR_SURFACE_DENSITY", "HA6562_SIGMA", "HA6562_SIGMA_CORR",
            "NII6583_SIGMA", "NII6583_SIGMA_CORR", "HA6562_FLUX_ERR_CORR",
            *(line + suffix for line in LINES for suffix in ("_FLUX", "_FLUX_ERR", "_FLUX_CORR"))),
    "mass": ("BINID", "LOGMASS_SURFACE_DENSITY"),
    "ew": ("PROXY_EWHA",),
}


def paths_for(root, cube, label):
    band, _, fit = label.partition("_")
    stellar = Run(cube, band, fit or "regular")
    result = {}
    for key, tag in TAGS.items():
        name = stellar.folder if key in ("mass", "sfh") else cube
        result[key] = root / name / f"{name}_{tag}.fits"
    return result


def compare(folder, name, old, new):
    """Reject changes in ordering, type, support, signed zero, or any finite value."""
    if not old or old.keys() != new.keys():
        raise ValueError(f"Changed, missing or empty fields in {name}")
    report = {}
    for key, array in old.items():
        a, b = np.asarray(array), np.asarray(new[key])
        if (a.dtype.kind not in "biuf" or a.dtype.name != b.dtype.name or a.shape != b.shape
                or not np.array_equal(a, b, equal_nan=True)
                or (a.dtype.kind == "f" and np.any((a == 0) & (np.signbit(a) != np.signbit(b))))):
            raise ValueError(f"Changed {name} {key}")
        report[key] = dict(shape=list(a.shape), dtype=a.dtype.name, finite=int(np.isfinite(a).sum()))
        if a.dtype.kind == "b":
            report[key]["true"] = int(a.sum())
    # Only one copy is needed after exact equality has been established.
    with (folder / (check_name(name) + ".npz")).open("xb") as handle:
        np.savez_compressed(handle, **old)
    return report


def run_paper(cells, data_root, project):
    """Cell 3's full loader, actual inclination shifts, cell 4's pooled linear means."""
    anchor = "inventory = pd.DataFrame(inventory_rows)"
    if cells[3].count(anchor) != 1:
        raise ValueError("Unexpected Paper II loader")
    arrays = {}

    def capture(galaxy, values):
        for key in ("valid", "pre_snr", "sf", "nd", "nsf", "common_nsf"):
            mask = values[key]
            arrays[f"{galaxy}_{key}"] = mask
            arrays[f"{galaxy}_{key}_ids"] = np.flatnonzero(mask)
        arrays[galaxy + "_gas_bins"] = values["arrays"]["BIN_ID"][values["valid"]]
        arrays[galaxy + "_sf_error_dex"] = values["sf_error_dex"]

    # Instrument only the end of the original per-component loop.
    code = cells[3].replace(anchor, "    capture(gal, locals())\n" + anchor)
    ns = dict(capture=capture, PROJECT_ROOT=project)
    with redirect_stdout(StringIO()):
        exec("\n".join(line for line in cells[2].splitlines()
                       if not line.startswith("PROJECT_ROOT = ")), ns)
        ns.update(DATA_ROOT=data_root, display=lambda *args: None)
        exec(code, ns)
        exec(cells[4], ns)
    for key in ("sf_x", "sf_y", "sf_radius_re", "sf_group", "nd_x", "nd_y", "nd_group",
                "nsf_x", "nsf_y", "nsf_group", "upper_x", "upper_y", "upper_group"):
        arrays[key] = ns[key]
    for table in ("counts", "trend", "fraction_by_galaxy", "intensity_by_galaxy"):
        frame = ns[table]
        for column in frame.select_dtypes(include=["number", "bool"]):
            arrays[table + "_" + column] = frame[column].to_numpy()
    galaxies = ns["counts"].galaxy.tolist()
    if len(set(galaxies)) != len(galaxies) or len(galaxies) != len(ns["inventory"]):
        raise ValueError("Unexpected missing or duplicate Paper II component")
    for i, gal in enumerate(galaxies):
        arrays[gal + "_group"] = np.array(i)
    return arrays


def run_rsfms(cells, root, project, cube, label):
    """The CANFAR loader's explicit mass and SFH routing, using local roots."""
    run = "7000 (SFH16)" if label == MIXED else "8900"
    ns = dict(RUN_ROOTS={run: root}, SEGMENTATION=project / PAIR_SEG,
              pd=pd, np=np, fits=fits, WCS=WCS)
    exec("\n".join(cells[2].splitlines()[43:45]), ns)
    exec(cells[3], ns)
    exec(cells[4], ns)
    paths = ns["product_paths"](run, cube)
    if paths != paths_for(root, cube, label):
        raise ValueError(f"Wrong mass or gas route for {cube} {label}")
    frame = ns["geometry"]
    components = frame[frame.notebook_product_id == cube]
    samples, pixels, shape, header = ns["load_components"](paths, components)
    if set(samples) != set(components.galaxy) or not all(len(v) for v in pixels.values()):
        raise ValueError(f"Missing SF component for {cube}")
    result = {"shape": np.asarray(shape)}
    y, x = np.asarray(shape) - 1
    result["sky"] = WCS(header).celestial.all_pix2world([[0, 0], [x, y], [x, 0], [0, y], [x/2, y/2]], 0)
    for gal, (mass, sfr) in samples.items():
        result[gal + "_sf_ids"] = pixels[gal]
        result[gal + "_mass"] = mass
        result[gal + "_sfr"] = sfr
    if cube == PAIR and np.intersect1d(*pixels.values()).size:
        raise ValueError("Both components received the same pixel")
    return result


def pair_masks(paths):
    """Use the real pair's inherited measurements. No separate raw pair tree is required."""
    with (fits.open(paths["gas"]) as gas, fits.open(paths["mass"]) as mass,
          fits.open(paths["mask"]) as mask):
        bins = mass["BINID"].data
        keep = footprint(bins, mask["MASKFILE"].data["MASK"])["KEEP"]
        raw = {k: tuple(binned_values(bins, gas[k + p].data, keep)
                        for p in ("_FLUX", "_FLUX_ERR")) for k in LINES}
        corrected = {k: (gas[k + "_FLUX_CORR"].data, gas[k + "_FLUX_ERR_CORR"].data)
                     for k in LINES}
        return select_regions(raw, corrected, cut=gas[0].header["CUT_SN"],
                              noise=gas[0].header["NOISE"]).masks


def project_maps(destination, original, galaxy, *, pair=False):
    """Make a disposable FITS interface for unmodified notebook read sites.

    IC3392 uses the verified Galaxy API. For the pair only, test the schema's
    actual regional views against its local augmented gas file. Its inherited
    HDUs serve as references. The pair has no independent nGIST build here.
    """
    masks = pair_masks(original) if pair else None
    schema = load_schema() if pair else None
    for kind, family in FAMILIES.items():
        dest = destination[kind]
        if dest.exists():
            continue
        with fits.open(original[kind]) as old:
            output = [fits.PrimaryHDU()]
            if galaxy is not None:
                layout = galaxy._layouts[family]
                product = galaxy.directory / galaxy._products[family][1]["path"]
            if kind == "gas":
                header = old[0].header if pair else fits.getheader(product, 0)
                for card in ("BPTMODE", "CUT_SN", "NOISE", "DIST_MPC", "DUSTLAW", "SFRCOEF"):
                    if header[card] != old[0].header[card]:
                        raise ValueError(f"Changed {card}")
                    output[0].header[card] = header[card]
            for key in FIELDS[kind]:
                if pair:
                    field = schema.resolve(MIXED if kind == "mass" else "7000", family, key)
                    source = old[key]
                    if field.selection:
                        source = old["LOGSFR_SURFACE_DENSITY"]
                        data = field.view({"LOG_SIGMA_SFR": source.data}, masks)
                    else:
                        data = source.data
                    header = source.header
                else:
                    data = galaxy.legacy(key, family=family)
                    if key in layout.targets:
                        header = fits.getheader(product, layout.targets[key])
                    else:
                        field = layout.legacy[key]
                        path = galaxy.workspace / galaxy.provenance["inputs"][field.requires]["path"]
                        header = fits.getheader(path, field.target)
                if (compare_image(old[key].data, data)["different"] or
                        WCS(header).celestial.to_header() != WCS(old[key].header).celestial.to_header()):
                    raise ValueError(f"Changed {kind} image or WCS for {key}")
                output.append(fits.ImageHDU(data, name=key, header=header))
            fits.HDUList(output).writeto(dest, checksum=True)


def link(path, target):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if not path.samefile(target):
            raise ValueError(f"Ambiguous route for {path}")
    else:
        path.symlink_to(target.resolve(strict=True))


def stage(root, reference, build, project, links, storage, cube, label):
    branch = "mixed" if label == MIXED else label
    old, new = (paths_for(links / mode / branch, cube, label) for mode in ("old", "new"))
    projected = paths_for(storage / branch, cube, label)
    source = {}
    if cube == PAIR:
        source = paths_for(project / "v3tk_v7.6.8_7000", cube, label)
        galaxy = None
    else:
        for kind, role in ROLES.items():
            run = label if kind in ("mass", "sfh") else label.split("_")[0]
            entry = reference["files"][f"{run}.{role}"]
            source[kind] = root / entry["path"]
            if digest(source[kind]) != entry["sha256"]:
                raise ValueError(f"Changed input {run}.{role}")
        galaxy = Galaxy(cube, band=label.split("_")[0], build=build, workspace=root,
                        stellar_variant="SFH16" if label == MIXED else "regular")
    for p in projected.values():
        p.parent.mkdir(parents=True, exist_ok=True)
    project_maps(projected, source, galaxy, pair=cube == PAIR)
    for kind, path in source.items():
        link(old[kind], path)
        link(new[kind], projected[kind] if kind in FAMILIES else path)
    return source


def replay(root, build, project, storage, links, report):
    copied = {}
    for key, (filename, expected) in NOTEBOOKS.items():
        copy = storage / filename
        shutil.copyfile(project / filename, copy)
        copied[key] = notebook_cells(copy, expected)
    reference = inputs(root, "IC3392-20261214-v1")
    compared = {}
    source_files = {name: project / name for name in (PAIR_SEG, "mauve_master_wiki_newclass.fits",
                    "MAUVE_effective_radii.csv", "MAUVE_galaxy_colors.dat")}
    cases = [("IC3392", MIXED), (PAIR, MIXED), ("IC3392", "8900"), ("IC3392", "7000")]
    for cube, label in cases:
        print(f"Preparing {cube} {label}", flush=True)
        source = stage(root, reference, build, project, links, storage, cube, label)
        source_files.update({f"{cube}.{label}.{kind}": path for kind, path in source.items()})
    roots = (links / "old", links / "new")

    def check(name, operation):
        print(f"Comparing {name}", flush=True)
        old, new = (operation(tree) for tree in roots)
        compared[name] = compare(report, name, old, new)
        return old

    for branch, expected in (("mixed", {"IC3392", "NGC4567", "NGC4568"}), ("7000", {"IC3392"})):
        if branch == "7000":
            # Also offer both refit files so the regular-first lookup really competes.
            for tree in roots:
                link(tree / branch / "IC3392_SFH16", tree / "mixed/IC3392_SFH16")
        paper = check("paper_" + branch, lambda tree: run_paper(copied["paper"], tree / branch, project))
        if {k.removesuffix("_sf_ids") for k in paper if k.endswith("_sf_ids")} != expected:
            raise ValueError(f"Missing Paper II components for {branch}")
        if branch == "mixed":
            for cube in ("IC3392", PAIR):
                result = check("rs_" + cube, lambda tree: run_rsfms(copied["rs"], tree / branch,
                                                                     project, cube, MIXED))
                for key in result:
                    if key.endswith("_sf_ids") and not np.array_equal(result[key], paper[key]):
                        raise ValueError(f"Different SF assignments for {key}")
    check("rs_8900", lambda tree: run_rsfms(copied["rs"], tree / "8900", project, "IC3392", "8900"))
    from .ke01_check import run_ke01

    for cube in ("IC3392", PAIR):
        def ke(tree):
            paths = paths_for(tree / "mixed", cube, MIXED)
            result = run_ke01(copied["ke"], dict(paths, segmentation=project / PAIR_SEG))
            # The notebook's matrix multiplication can emit floating-point
            # warnings. Check each coordinate with a separate contraction.
            grid = WCS(fits.getheader(paths["gas"], "HA6562_FLUX")).celestial
            delta = np.column_stack((result["x_pix"], result["y_pix"])) + 1 - grid.wcs.crpix
            xy = np.einsum("ij,nj->ni", grid.pixel_scale_matrix, delta) * 3600
            measured = np.column_stack((result["east_arcsec"], result["north_arcsec"]))
            if not np.isfinite(xy).all() or not np.array_equal(xy, measured):
                raise ValueError(f"Changed Ke01 tangent-plane centroids for {cube}")
            return result
        check("ke_" + cube, ke)
    for key, (filename, expected) in NOTEBOOKS.items():
        notebook_cells(project / filename, expected)
    return dict(build=build, notebooks={name: sha for name, sha in NOTEBOOKS.values()},
                inputs={k: digest(p) for k, p in source_files.items()}, comparisons=compared,
                pair_source="Inherited native HDUs and reconstructed P4 selection views",
                integrated="P6 catalogue and log comparisons")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    out = checked_directory(args.report)
    scratch = checked_directory(args.scratch)
    for directory in (out, scratch):
        if any(directory.is_relative_to(root / k) for k in ("ngist", "products", "references", "cubes", "work/builds")):
            parser.error("Use separate writable scratch and report paths")
    if out.exists():
        raise FileExistsError(out)
    # Only small symlink trees need a local filesystem. Place all actual FITS and
    # notebook copies on scratch, including when that volume has no symlink support.
    with (TemporaryDirectory(dir="/private/tmp") as links, TemporaryDirectory(dir=scratch) as storage,
          TemporaryDirectory(dir=out.parent) as folder):
        stage_dir = Path(folder)
        result = replay(root, args.build, CHECKOUT.parent, Path(storage), Path(links), stage_dir)
        result["scripts"] = {p: digest(CHECKOUT / "scripts" / p) for p in
                             ("check_notebooks.py", "ke01_check.py", "consumer_trace.py", "consumer_rules.py")}
        (stage_dir / "report.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        # exFAT may also have transient AppleDouble files with the same suffix.
        files = [stage_dir / (key + ".npz") for key in sorted(result["comparisons"])]
        files.append(stage_dir / "report.json")
        sums = stage_dir / "SHA256SUMS"
        sums.write_text("".join(f"{digest(p)}  {p.name}\n" for p in files))
        out.mkdir(mode=0o700)
        for path in [*files, sums]:
            path.rename(out / path.name)
    print(out)


if __name__ == "__main__":
    main()
