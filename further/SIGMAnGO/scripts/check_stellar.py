"""Compare all three IC3392 stellar fits and write a small full-precision text table."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from astropy.io import fits
from astropy.table import Table
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.io.inputs import CHECKOUT, checked_directory, read_config
from sigmango.io.provenance import digest, fingerprint
from sigmango.pipeline import sources
from sigmango.stellar.templates import manifest as library_manifest

from .check_baseline import checked_path
from .check_mass_reference import DRIVER_HASH, check_resources, header_parts
from .compare_products import compare_image, sky_check
from .reference_pairs import load_selection


LABELS = ("7000", "7000_SFH16", "8900")
INVENTORY = "IC3392-20261214-v1"
WIKIS = ("mauve_master_wiki.fits", "mauve_master_wiki_newclass.fits")


def _index(items):
    result = {}
    for raw, value in items:
        name = str(raw).upper().replace(" ", "")
        if not name or name in result:
            raise ValueError(f"Duplicate or missing galaxy ID {name}")
        result[name] = value
    return result


def wiki_rows(folder, redshifts):
    """Validate the MAUVE joins independently of the original row order."""
    first, second = [_index((row["Galaxy"], row) for row in Table.read(folder / name)) for name in WIKIS]
    z = _index((line.split()[0], float(line.split()[1])) for line in redshifts.read_text().splitlines()
               if line.strip() and not line.lstrip().startswith("#"))
    if first.keys() != second.keys() or first.keys() != z.keys():
        raise ValueError("Wiki and redshift tables have different galaxy IDs")
    result = {}
    for galaxy, original in first.items():
        updated = second[galaxy]
        if not np.isfinite(z[galaxy]) or z[galaxy] <= -1:
            raise ValueError(f"Invalid redshift for {galaxy}")
        values = {"z": z[galaxy]}
        for key in ("logMstar", "logSFR", "logMHI", "logMH2", "DMS", "vel"):
            if not np.ma.allequal(original[key], updated[key], fill_value=False) and not (
                    np.ma.is_masked(original[key]) and np.ma.is_masked(updated[key])):
                raise ValueError(f"Different {key} for {galaxy}")
            values["wiki_" + key] = updated[key]
        values["wiki_class"] = updated["class"]
        result[galaxy] = values
    return result


def write_summary(path, build, galaxy, runs):
    """One preview row per IC3392 fit. Preserve the two stellar mass sources separately."""
    rows = []
    for label, result in runs.items():
        s = result["integrated"]
        rows.append(dict(galaxy="IC3392", run=label, logMstar=s["log_mstar"], logL_R=s["log_l_r"],
                         ML_R=s["ml_r"], mag_R=s["magnitude_r"], mag_R_obs=s["magnitude_r_uncorrected"],
                         n_spax=s["mass_spaxels"], n_bin=s["mass_bins"], **galaxy))
    table = Table(rows=rows)
    table.meta.update(build=build, profile="IC3392 stellar preview", scale="log10, solar mass and R luminosity",
                      magnitude="AB, mag_R_obs uses all valid photometry, mag_R uses corrected bin members",
                      wiki="Existing MAUVE values as supplied, units absent in the two source FITS tables",
                      redshift="new_redshifts, matched by galaxy ID", provenance="See report.json")
    table.write(path, format="ascii.ecsv", overwrite=False)
    saved = Table.read(path, format="ascii.ecsv")
    if saved.colnames != table.colnames or saved.meta != table.meta:
        raise ValueError("Changed quick-look table schema")
    for key in table.colnames:
        if not np.array_equal(table[key], saved[key]):
            raise ValueError(f"Changed quick-look field {key}")


def compare_totals(expected, actual):
    for key, value in expected.items():
        if not np.isfinite(value) or value != actual[key]:
            raise ValueError(f"Different integrated {key}: {value} vs {actual[key]}")


def _frozen_means(info, inputs):
    """Run only the hash-pinned SSP functions from the original Mass.py."""
    import hashlib
    from ppxf.ppxf_util import gaussian_filter1d
    from scipy.interpolate import interp1d

    data = (CHECKOUT / "Mass.py").read_bytes()
    if sha256(data).hexdigest() != DRIVER_HASH:
        raise ValueError("Mass.py does not match the reference")
    source = data.decode()
    block = source[source.index("_TEMPLATE_RE ="):source.index("def _resource_path")]
    block += source[source.index("def load_lsf("):source.index("def r_light_mass_to_light(")]
    scope = dict(Path=Path, np=np, fits=fits, re=re, hashlib=hashlib, interp1d=interp1d,
                 gaussian_filter1d=gaussian_filter1d)
    exec(compile(block, "frozen Mass.py SSP functions", "exec"), scope)
    curves = scope["load_lsf"](CHECKOUT / inputs["lsf_data"]["name"],
                               CHECKOUT / inputs["lsf_temp"]["name"], info["redshift"])
    grid = [tuple(x) for x in info["grid"]]
    lookup, prepared = scope["build_template_norm_flux_lookup"](
        CHECKOUT / inputs["templates"]["name"], info["lmin"], info["lmax"], lsf_data=curves[0],
        lsf_templates=curves[1], template_velscale=info["template_velscale"], grid_keys=grid)
    if (prepared["template_manifest_sha256"] != inputs["templates"]["sha256"]
            or prepared["prepared_range"] != info["prepared_range"] or len(lookup) != len(grid)):
        raise ValueError("SSP preparation identities disagree")
    return compare_image(np.array([lookup[k] for k in grid]), np.array(info["prepared_means"]))


def _p0_maps(hdus):
    """Reconstruct the two intermediate luminosity arrays and the integrated reference."""
    mag = hdus["MAGNITUDE_R"].data
    light = 10. ** (-.4 * (mag - 5 * np.log10(16.5e6 / 10) - 4.61))
    error = light * np.log(10.) * (.4 * hdus["MAGNITUDE_R_ERR"].data)
    luminosity = np.nansum(light)
    mass = np.nansum(light * hdus["ML_R"].data)
    totals = dict(log_mstar=np.log10(mass), log_l_r=np.log10(luminosity), ml_r=mass / luminosity,
                  magnitude_r=22.5 - 2.5 * np.log10(np.nansum(hdus["FLUX_R_CORR"].data)))
    return dict(L_R=light, L_R_ERR=error), totals


def _run(label):
    band, _, variant = label.partition("_")
    return Run("IC3392", band, variant or "regular")


def _verify_swaps(root, graph):
    rejected = []
    for expected in LABELS:
        for supplied in LABELS:
            if expected == supplied:
                continue
            path = checked_path(root, graph["files"][supplied + ".config"])
            try:
                read_config(path, _run(expected))
            except ValueError as error:
                if "RUN_ID" not in str(error) and "LMAX" not in str(error):
                    raise
                rejected.append(dict(expected=expected, supplied=supplied))
            else:
                raise ValueError(f"Accepted {supplied} CONFIG as {expected}")
    return rejected


def compare_run(root, build, label, graph, baseline, path, *, build_workspace=None):
    run = _run(label)
    manifest = Layout.from_workspace(run, build_workspace or root).build_dir(build) / "manifest.json"
    product = read_fresh(manifest, "stellar")
    record, metadata = product.provenance, product.metadata
    if (record["sources"] != sources() or Run(**record["run"]) != run or record["build"] != build
            or any(record["runtime"][k] != baseline[k] for k in ("astropy", "numpy", "scipy", "ppxf"))):
        raise ValueError(f"Incorrect run or runtime for {label}")
    branch = baseline["runs"][label]
    inputs = record["inputs"]
    identities = {k: entry["sha256"] for k, entry in inputs.items()}
    pair = next(p for p in graph["pairs"] if p["id"] == label + ".mass")
    for role, identifier in pair["inputs"].items():
        if identities[role] != branch["inputs"][role] or identities[role] != graph["files"][identifier]["sha256"]:
            raise ValueError(f"Wrong {role} for {label}")
    if run.variant == "SFH16" and (identities["binning_config"] != graph["files"]["7000.config"]["sha256"]
                                  or identities["run_log"] != graph["files"]["7000_SFH16.run_log"]["sha256"]):
        raise ValueError("Incorrect SFH16 fit or bin source")
    for key in ("inclination", "photometry", "lsf_data", "lsf_temp"):
        if identities[key] != digest(CHECKOUT / inputs[key]["name"]):
            raise ValueError(f"Different stellar resource {key}")
    if inputs["templates"] != library_manifest(CHECKOUT / inputs["templates"]["name"]):
        raise ValueError("Different template library")
    if (digest(path) != branch["rerun_sha256"][0] or not branch["fresh_vs_repeat"]["exact_arrays"]
            or not branch["fresh_vs_repeat"]["matching_headers"]):
        raise ValueError(f"Unverified numerical reference {label}")
    old_path = checked_path(root, graph["files"][pair["target"]])
    spatial = checked_path(root, graph["files"][pair["inputs"]["spatial_binning"]])
    output = manifest.parent / (run.run_id + "_stellar.fits")
    info = metadata["templates"]
    controls, archive, inherited = {}, {}, {}
    with fits.open(path) as current, fits.open(old_path) as old, fits.open(spatial) as native, fits.open(output) as new:
        _, headers = header_parts(current["ML_R"])
        if (headers["template_manifest_sha256"] != identities["templates"]
                or headers["data_lsf_sha256"] != identities["lsf_data"]
                or headers["template_lsf_sha256"] != identities["lsf_temp"]
                or json.loads(headers["prepared_range"]) != info["prepared_range"]
                or new[0].header["VARIANT"] != run.variant or new[0].header["MLMODE"] != "light_norm_to_r"
                or new[0].header["MDEG"] != info["mdeg"]):
            raise ValueError("Disagreement in stellar provenance")
        for key in ("redshift", "galaxy_velscale", "template_velscale", "template_count", "lmin", "lmax"):
            if float(headers[key]) != info[key]:
                raise ValueError(f"Wrong {key}")
        bins = native["BINID"].data
        coordinates = sky_check(native["BINID"].header, product.grid, bins.shape, bins)
        for hdu in current[1:7]:
            inherited[hdu.name] = compare_image(hdu.data, native[hdu.name].data)
        for hdu in current[7:]:
            key = hdu.name.upper()
            field = product.image_name(key)
            unit = "mag" if field in ("MAG_R_CORR_ERR", "MAG_R_OBS_ERR") else hdu.header["BUNIT"]
            if new[field].header["BUNIT"] != unit:
                raise ValueError(f"Different BUNIT for {key}")
            controls[key] = compare_image(hdu.data, product.images[field])
            archive[key] = compare_image(old[key].data, product.images[field])
            p0 = next(row for row in branch["archive_vs_fresh"]["hdus"] if row["name"].upper() == key)
            if (archive[key]["different"] != p0["different_finite"] or archive[key]["coverage_changes"]
                    or archive[key]["max_abs"] != p0["max_abs"]):
                raise ValueError(f"New difference from archive for {label} {key}")
        extra, expected = _p0_maps(current)
        intermediate = {k: compare_image(value, product.images[k]) for k, value in extra.items()}
        compare_totals(expected, metadata["integrated"])
        supported = np.isfinite(current["LOGMSTAR"].data)
        if (not np.array_equal(supported, np.isfinite(product.view("LOG_MSTAR")))
                or not np.array_equal(np.isfinite(product.view("MAG_R_OBS")),
                                      np.isfinite(current["MAGNITUDE_R_UNCORRECTED"].data))
                or metadata["photometry"]["missing_stat_bins"] or metadata["ebv_error_source"] is not None
                or metadata["integrated"]["photometry_spaxels"] != metadata["photometry"]["phot_valid_pixels"]
                or metadata["integrated"]["mass_bins"] != len(np.unique(bins[supported]))):
            raise ValueError("Incorrect stellar support or uncertainty flag")
    intermediate["prepared_means"] = _frozen_means(info, inputs)
    for group in (controls, intermediate, inherited):
        for key, result in group.items():
            if result["status"] != "exact":
                raise ValueError(f"{label} {key} failed exact comparison: {result}")
    return dict(manifest_sha256=digest(manifest), source_digest=fingerprint(record["sources"]),
                input_sha256=identities, controls=controls, archive=archive, inherited=inherited,
                intermediate=intermediate, integrated=metadata["integrated"], coordinates=coordinates,
                ebv_error_source=metadata["ebv_error_source"], geometry=metadata["geometry"],
                photometry=metadata["photometry"], max_fraction_residual=info["max_fraction_residual"])


def check(root, build, target, *, build_workspace=None):
    graph, recipe = load_selection(root, INVENTORY, "20261214-v1")
    check_resources(root / "references/legacy-pipeline" / recipe["record"]["snapshot"])
    reference = root / "work" / ("P0-" + INVENTORY)
    sums = {key: checksum for checksum, key in (s.split(maxsplit=1) for s in
                                                (reference / "SHA256SUMS").read_text().splitlines())}

    def verified(relative):
        path = reference / relative
        if digest(path) != sums[relative]:
            raise ValueError(f"Changed P0 reference {relative}")
        return path

    baseline = json.loads(verified("mass-reference.json").read_text())
    if baseline["script_sha256"] != DRIVER_HASH or baseline["inventory"] != INVENTORY:
        raise ValueError("Wrong frozen mass reference")
    swaps = _verify_swaps(root, graph)
    runs = {}
    for label in LABELS:
        name, = [k for k in sums if k.startswith("mass/" + label + "/") and k.endswith(".fits")]
        runs[label] = compare_run(root, build, label, graph, baseline, verified(name),
                                  build_workspace=build_workspace)
        print(label, "verified", runs[label]["integrated"], flush=True)

    table_root = CHECKOUT.parent
    redshift_path = CHECKOUT / "new_redshifts"
    globals_by_id = wiki_rows(table_root, redshift_path)
    wiki_checksums = {p.name: digest(p) for p in [redshift_path, *(table_root / name for name in WIKIS)]}
    result = dict(build=build, baseline_sha256=sums["mass-reference.json"], runs=runs, config_swaps=swaps,
                  catalogue_inputs=wiki_checksums, joined_ids=len(globals_by_id), script_sha256=digest(Path(__file__)))
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp)
        summary = folder / "IC3392_stellar.dat"
        write_summary(summary, build, globals_by_id["IC3392"], runs)
        report = folder / "report.json"
        report.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
        checksums = folder / "SHA256SUMS"
        checksums.write_text("".join(f"{digest(p)}  {p.name}\n" for p in (summary, report)))
        target.mkdir(mode=0o700, exist_ok=False)
        for file in (summary, report, checksums):
            file.rename(target / file.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build-workspace", type=Path, help="Separate workspace holding temporary stellar builds")
    parser.add_argument("--build", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root, out = args.workspace.resolve(strict=True), checked_directory(args.output)
    builds = args.build_workspace.resolve(strict=True) if args.build_workspace else root
    if out.exists() or out.is_relative_to(CHECKOUT) or any(out.is_relative_to(parent / name)
            for parent in (root, builds)
            for name in ("work/builds", "ngist", "references", "cubes", "products")):
        parser.error("Choose an unused private report directory outside the checkout, builds and inputs")
    check(root, args.build, out, build_workspace=builds)


if __name__ == "__main__":
    main()
