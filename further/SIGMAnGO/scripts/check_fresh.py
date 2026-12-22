"""Verify private IC3392 gas and continuum EW products against two distinct controls."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
import numpy as np

from sigmango import Galaxy, Layout, Run, read_fresh
from sigmango.ew import compute_ew
from sigmango.io.development import development_layout
from sigmango.io.fresh import GAS_REDDENING_NAMES
from sigmango.io.inputs import CHECKOUT, SII_LOOKUP
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import imported_gas_name, load_schema
from sigmango.nebular.lines import spatial_bins
from sigmango.pipeline import sources

from .check_baseline import checked_path, verified_file
from .check_curti20 import diagnostics, impact, original_recipe
from .check_plasma import check_plasma
from .compare_products import compare_image, sky_check
from .fresh_control import capture
from .reference_pairs import load_selection


def predicted(product, layout, name):
    """Translate each key at the point where the control captured it."""
    field = layout.legacy.get(name)
    key = layout.targets.get(name, imported_gas_name(name))
    key = GAS_REDDENING_NAMES.get(key, key)
    if field is not None and field.selection:
        values = product.view(key, field.selection)
        return values.astype(field.dtype) if key in product.masks else values
    if name.startswith("NE_SII"):
        values = product.view(key)
        return values.astype(field.dtype) if key in product.masks else values
    if key in ("HA_SFR_INPUT", "UPPER", "SUBSTITUTED"):
        return product.view(key)
    if name.startswith("O_H_") and key + "_VALID" in product.masks:
        return np.where(product.masks[key + "_VALID"], product.images[key], np.nan)
    return product.images[key]


def compare_ew(expected, actual, name):
    """Widen the control count only after excluding a legacy overflow."""
    if name == "CONT_HA_NPIX":
        if (actual.dtype.name not in ("int32", "int64") or np.any(actual < 0)
                or np.any(actual > np.iinfo(expected.dtype).max)):
            raise ValueError("Continuum sample count outside legacy representation")
        expected = expected.astype(actual.dtype)
    return compare_image(expected, actual)


def compare(root, band, build, controls, graph, recipe):
    run = Run("IC3392", band)
    manifest = Layout.from_workspace(run, root).build_dir(build) / "manifest.json"
    gas = read_fresh(manifest, "gas")
    ew = read_fresh(manifest, "ewha")
    record = gas.provenance
    if (record != ew.provenance or record["sources"] != sources() or record["run"]["band"] != band
            or record["run"]["cube"] != run.cube or record["build"] != build):
        raise ValueError("Build and calculation sources disagree")
    snapshot = root / "references/legacy-pipeline" / recipe["record"]["snapshot"]
    resources = dict(redshifts="new_redshifts", inclination="MAUVE_Inclination.dat", sii_lookup=SII_LOOKUP)
    # A joint build also has SSP and photometric inputs, checked by check_stellar.
    for key in ("config", "spatial_binning", "mask", "gas_bin", "continuum", *resources):
        entry = record["inputs"][key]
        expected = (digest(verified_file(snapshot, "resources/" + resources[key])) if key in resources
                    else graph["files"][band + "." + key]["sha256"])
        if expected != entry["sha256"]:
            raise ValueError(f"Wrong reference input {key}")

    def file(role):
        return checked_path(root, graph["files"][band + "." + role])

    archive = Galaxy(run.cube, band=band, workspace=root, build="P4-IC3392-20261214-v1")
    if archive.coverage.describe() != gas.metadata["coverage"]:
        raise ValueError("Line coverage differs from the verified IC3392 run")
    layout = development_layout(load_schema(), band, "gas", coverage=archive.coverage)
    # The Hα control is a separate, explicitly modified comparison. Require
    # an exact replay of the unmodified Hβ driver as a second check.
    control, legacy_control = {}, {}
    replay = original_recipe(gas)
    with np.load(controls / f"{band}-halpha.npz", allow_pickle=False) as data:
        for key in data.files:
            control[imported_gas_name(key)] = compare_image(data[key], predicted(gas, layout, key))
    with np.load(controls / f"{band}-gas.npz", allow_pickle=False) as data:
        for key in data.files:
            if "C20" in key:
                legacy_control[key] = compare_image(data[key], predicted(replay, layout, key))
    if len(legacy_control) != 59 or set(legacy_control) != {k for k in control if "C20" in k}:
        raise ValueError("Incomplete C20 comparison")
    for prefix, count in (("HALPHA_SFR_CORR_", 6), ("LOGSFR_SURFACE_DENSITY_", 7)):
        if sum(k.startswith(prefix) for k in control) != count:
            raise ValueError(f"Missing regional checks for {prefix}")

    # Use a matching recipe for the archive comparison. Report the effect
    # of the published O3S2 definition on those same archived fields separately.
    bins, grid = spatial_bins(file("spatial_binning"))
    old, plasma = check_plasma(gas, archive.coverage, controls / f"{band}-gas.npz", layout, bins)
    historical = {key: compare_image(archive.legacy(key), predicted(replay if "C20" in key else old, layout, key))
                  for key, target in layout.targets.items() if GAS_REDDENING_NAMES.get(target, target) in gas.images}
    published = {key: compare_image(archive.legacy(key), predicted(gas, layout, key))
                 for key in historical if "C20" in key}
    historical.update({key: compare_image(archive.mask[key], gas.masks[key])
                       for key in archive.mask if key in gas.masks})
    beyond = {}
    outside = ~(gas.masks["HII"] | gas.masks["SF"])
    for key, value in gas.images.items():
        if key.startswith("O_H_") and key + "_VALID" in gas.masks:
            finite = np.isfinite(value)
            beyond[key] = dict(finite=int(finite.sum()), outside_regions=int((finite & outside).sum()),
                               rejected=int((finite & ~gas.masks[key + "_VALID"]).sum()))

    c20 = dict(recipe=gas.metadata["c20"], legacy_controls=legacy_control,
               published_vs_archive=published, diagnostics=diagnostics(gas, bins),
               published_minus_legacy=impact(replay, gas))
    coordinates = {k: sky_check(grid, v.grid, bins.shape, bins) for k, v in (("gas", gas), ("ewha", ew))}
    magnitude = fits.getdata(file("mass_reference"), "MAGNITUDE_R_UNCORRECTED")
    if "stellar" in record["settings"]:
        derived = read_fresh(manifest, "stellar").view("MAG_R_OBS")
        if compare_image(magnitude, derived)["different"]:
            raise ValueError("Regular R photometry disagrees with the control")
        magnitude = derived
    extended, meta = compute_ew(cube=run.cube, gas_path=file("gas_bin"), continuum_path=file("continuum"),
                                redshift_path=verified_file(snapshot, "resources/new_redshifts"),
                                bins=bins, grid=grid, magnitude_r=magnitude)
    with fits.open(controls / f"{band}-ew.fits") as hdus:
        if len(extended) != 7 or len(ew.images) != 4 or set(extended) != {h.name for h in hdus}:
            raise ValueError("Incomplete EW comparison")
        for key, values in extended.items():
            control["with_R." + key] = compare_ew(hdus[key].data, values, key)
            historical["with_R." + key] = compare_ew(archive.legacy(key, family="ewha"), values, key)
        for key, values in ew.images.items():
            control["standalone." + key] = compare_ew(hdus[key].data, values, key)
    return dict(manifest_sha256=digest(manifest), sources=fingerprint(record["sources"]),
                controls=control, archive=historical, coordinates=coordinates, c20=c20, plasma=plasma,
                outside_selection=beyond, ew_max_count=meta["max_count"],
                gas_images=len(gas.images), ew_images=len(ew.images))


def report(root, build, controls, graph, recipe, target):
    checks = {band: compare(root, band, build, controls, graph, recipe) for band in ("7000", "8900")}
    result = dict(build=build, inventory="IC3392-20261214-v1", by_band=checks,
                  recipe=fingerprint(recipe), input_graph=fingerprint(graph),
                  scripts={p: digest(CHECKOUT / "scripts" / (p + ".py")) for p in
                           ("check_fresh", "check_curti20", "fresh_control", "check_baseline", "compare_products",
                            "check_direct", "check_plasma")})
    with target.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    failed = []
    for band, rows in checks.items():
        for domain in ("numerical", "legacy", "regional"):
            comparisons = rows["plasma"][domain]
            changed = [k for k, v in comparisons.items() if v["different"]]
            print(band, "plasma", domain, len(comparisons), "compared,", len(changed), "different")
            failed.extend(band + "." + domain + "." + k for k in changed)
        legacy = rows["c20"]["legacy_controls"]
        failed.extend(band + ".legacy." + k for k, v in legacy.items() if v["different"])
        print(band, "matched legacy C20", sum(not v["different"] for v in legacy.values()), "of", len(legacy))
        for name in ("controls", "archive"):
            changed = [key for key, diff in rows[name].items() if diff["different"]]
            print(band, name, len(rows[name]), "compared,", len(changed), "different")
            if name == "controls":
                failed.extend(band + "." + key for key in changed)
    if failed:
        raise ValueError(f"Local calculation mismatches {failed}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    scratch = args.scratch.resolve(strict=True)
    if scratch.is_relative_to(root) or scratch.is_relative_to(CHECKOUT) or args.report.exists():
        parser.error("Use separate scratch space and a new report")
    graph, recipe = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    with TemporaryDirectory(dir=scratch, prefix="controls-") as tmp:
        controls = Path(tmp)
        for band in ("7000", "8900"):
            for stage in ("gas", "halpha", "ew"):
                capture(root, graph, recipe, band, stage, controls)
        report(root, args.build, controls, graph, recipe, args.report)


if __name__ == "__main__":
    main()
