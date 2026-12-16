"""Check IC3392 bin ownership, selection states and every proposed P2 view."""

import argparse
import json
from pathlib import Path

from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
import numpy as np
import yaml

from sigmango.io.schema import load_schema
from sigmango.regions import BPT_LINES, footprint, select_regions, surface_density

from .build_schema import migration, read_inventory
from .compare_regions import differences, read_image, verified_reports
from .hdu_inventory import inputs, read_maps, select
from .inventory import digest
from .reference_pairs import verified_file
from .reference_support import binned_values


def bin_report(spatial, gas, keep):
    if spatial.shape != gas.shape or spatial.shape != keep.shape or spatial.ndim != 2:
        raise ValueError("Different bin grids")

    def signs(arr):
        return dict(negative=int((arr < 0).sum()), nan=int(np.isnan(arr).sum()),
                    zero=int((arr == 0).sum()), positive=int((arr > 0).sum()))

    return dict(spatial=signs(spatial), gas=signs(gas),
                different=int(differences(spatial, gas).sum()),
                outside_mask=int(((spatial >= 0) & ~keep).sum()),
                kept_invalid=int((~(spatial >= 0) & keep).sum()))


def geometry(header, config):
    """Repeat the arithmetic order of SFR+Z.py, including its intermediate units."""
    scales = (proj_plane_pixel_scales(WCS(header).celestial) * u.deg).to(u.arcsec)
    lengths = scales.to_value(u.rad) * config["distance_Mpc"] * u.Mpc
    area = (lengths[0] * lengths[1]).to_value(u.kpc**2)
    angle, q = config["inclination_deg"], config["intrinsic_axis_ratio"]
    factor = 1.
    if config["apply_inclination_correction"]:
        factor = (config["missing_inclination_factor"] if angle is None else
                  np.sqrt((1 - q**2) * np.cos(np.deg2rad(angle))**2 + q**2))
    return dict(area_kpc2=float(area), inclination_factor=float(factor))


def mismatch(actual, expected):
    if actual.shape != expected.shape or actual.dtype.name != expected.dtype.name:
        raise ValueError("Different image shapes or precision")
    return int(differences(actual, expected).sum())


def verify_views(fields, images, masks, image):
    return {f.name: mismatch(image(f.name), f.view(images, masks))
            for f in fields if f.action == "View"}


def log_trial(stored, density):
    """Test the alternative of dropping the log image. The trial stores it independently."""
    if stored.shape != density.shape or stored.dtype.name != density.dtype.name:
        raise ValueError("Different image shapes or precision for log density")
    with np.errstate(invalid="ignore", divide="ignore"):
        calculated = np.log10(density)
    bad = differences(stored, calculated)
    finite = bad & np.isfinite(stored) & np.isfinite(calculated)
    a, b = stored[finite], calculated[finite]
    return dict(status="rejected" if bad.any() else "exact",
                different=int(bad.sum()), nonfinite_differences=int((bad & ~finite).sum()),
                first_yx=np.argwhere(bad)[0].tolist() if bad.any() else None,
                adjacent=int((np.nextafter(a, b) == b).sum()),
                max_abs_dex=float(np.abs(a - b).max(initial=0.)))


def truth_table(masks):
    """One row per observed mask combination in this branch."""
    bits = np.stack([masks[key].ravel() for key in sorted(masks)], axis=1)
    states, counts = np.unique(bits, axis=0, return_counts=True)
    return [dict(true=[key for key, flag in zip(sorted(masks), row) if flag], pixels=int(n))
            for row, n in zip(states, counts)]


def read_recipe(root, reference):
    pairs = root / "references/pairings" / reference["inventory"]
    graph = yaml.safe_load(verified_file(pairs, "pairings.yaml").read_text())
    path = root / graph["recipe"]
    if (path.resolve() != path or not path.is_relative_to(root / "references/runtime")
            or graph["records"][str(path.parent.relative_to(root))] != digest(path.parent / "SHA256SUMS")):
        raise ValueError("Changed runtime snapshot")
    return yaml.safe_load(verified_file(path.parent, "legacy_recipe.yaml").read_text())


def check_run(root, reference, recipe, schema, run):
    roles = ("mass_reference", "mask", "gas_bin", "gas_reference", "spatial_binning", "ew_reference")
    reports, grids = verified_reports(root, reference, run, roles)
    arrays = read_maps(root, reference, reports, run)
    gas = reports[run + ".gas_reference"]
    expected_masks, evidence, _, _ = select(run, gas, arrays)
    primary = fits.Header.fromstring(gas["headers"][0])
    if (primary["DIST_MPC"] != recipe["geometry"]["distance_Mpc"]
            or primary["SFRIMF"] != recipe["gas"]["sfr"]["IMF"]
            or primary["CUT_SN"] != recipe["gas"]["inputs"]["minimum_sn_inclusive"]
            or primary["NOISE"] != recipe["gas"]["inputs"]["minimum_flux_inclusive"]):
        raise ValueError(f"Inconsistent recipe for {run}")

    def lookup(role, name):
        key = run + "." + role
        row, = [r for r in reports[key]["hdus"] if r["extname"] == name]
        with fits.open(root / reference["files"][key]["path"], do_not_scale_image_data=True) as hdus:
            return read_image(hdus, row).copy()

    bins = lookup("spatial_binning", "BINID")
    masks = footprint(bins, arrays["MASKFILE"])
    stats = bin_report(bins, lookup("gas_bin", "BIN_ID"), masks["KEEP"])
    bad = {"mass_BINID": mismatch(arrays["BINID"], bins)}
    raw = {line: tuple(binned_values(bins, arrays[line + suffix], masks["KEEP"])
                       for suffix in ("_FLUX", "_FLUX_ERR")) for line in BPT_LINES}
    corrected = {line: (arrays[line + "_FLUX_CORR"], arrays[line + "_FLUX_ERR_CORR"])
                 for line in BPT_LINES}
    result = select_regions(raw, corrected, cut=primary["CUT_SN"], noise=primary["NOISE"])
    masks.update(result.masks)
    if masks.keys() != schema.masks.keys():
        raise ValueError("Missing or extra schema masks")
    bad.update({k: int((v != masks[k]).sum()) for k, v in expected_masks.items()})
    bad.update({k: mismatch(arrays[k], v) for k, v in result.classes.items()})
    if any(evidence["class_disagreements"].values()):
        raise ValueError("P0.5 replay disagrees with legacy classifications")

    native = reports[run + ".gas_bin"]
    ha, = [r for r in native["hdus"] if r["extname"] == "HA6562_FLUX"]
    geo = geometry(fits.Header.fromstring(native["headers"][ha["index"]]), recipe["geometry"])
    rows = {r["extname"]: r for r in gas["hdus"]}
    fields = schema.layouts[run, "gas"].values()
    path = root / reference["files"][run + ".gas_reference"]["path"]
    with fits.open(path, do_not_scale_image_data=True) as hdus:
        def image(name):
            return read_image(hdus, rows[name])

        distance = primary["DIST_MPC"] * u.Mpc
        flux = result.ha_sfr_input * 1e-20 * u.erg / u.s / u.cm**2
        luminosity = (flux * 4 * np.pi * distance**2).cgs.value
        bad["L_HA"] = mismatch(image("HALPHA_LUMINOSITY_CORR"), luminosity)
        sfr = image("HALPHA_SFR_CORR")
        bad["SFR_HA"] = mismatch(sfr, recipe["gas"]["sfr"]["coefficient"] * luminosity)
        density = surface_density(sfr, **geo)
        log_density = image("LOGSFR_SURFACE_DENSITY")
        derivation = log_trial(log_density, density)
        images = {"SIGMA_SFR": density, "LOG_SIGMA_SFR": log_density}
        for field in fields:
            if field.action == "View" and field.target not in images:
                images[field.target] = image(field.target)
        views = verify_views(fields, images, masks, image)
    return dict(run=run, bins=stats, geometry=geo, grids=grids, truth_table=truth_table(masks),
                log_derivation=derivation,
                nonhii_upper=int((masks["NONHII"] & masks["UPPER"]).sum()),
                substituted=int(masks["SUBSTITUTED"].sum()), mismatches=bad, views=views)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--require-derived-log", action="store_true",
                        help="Also require an exact log10 recalculation for the alternative storage design")
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    schema = load_schema()
    migration(schema, *read_inventory(root, args.inventory))
    reference = inputs(root, args.inventory)
    recipe = read_recipe(root, reference)
    runs = [check_run(root, reference, recipe, schema, run) for run in ("7000", "8900")]
    if args.json:
        print(json.dumps(dict(inventory=args.inventory, schema=schema.version, runs=runs),
                         allow_nan=False, indent=2))
    else:
        for r in runs:
            print(r["run"], r["bins"], r["geometry"])
            print(f"  {len(r['truth_table'])} combinations   NONHII and UPPER {r['nonhii_upper']}"
                  f"   substitutions {r['substituted']}")
            print(f"  {len(r['views'])} views   {sum(r['views'].values())} pixel disagreements")
            print("  Alternative log10 derivation", r["log_derivation"])
            for key, value in {**r["mismatches"], **r["views"]}.items():
                if value:
                    print(f"  {key}   {value} mismatches")
    return int(any(any(r["mismatches"].values()) or any(r["views"].values())
                   or (args.require_derived_log and r["log_derivation"]["different"]) for r in runs))


if __name__ == "__main__":
    raise SystemExit(main())
