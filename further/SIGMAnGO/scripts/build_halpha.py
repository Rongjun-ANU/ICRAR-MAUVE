"""Build the private IC3392 7000 Å Hα trial from the verified P0 inputs."""

import argparse
from datetime import datetime, timezone
from pathlib import Path
import platform

import astropy
from astropy import units as u
from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, plan_run
from sigmango.io.inputs import CHECKOUT
from sigmango.io.legacy import HalphaProduct, PROFILE, read_legacy
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import load_schema, SCHEMA_PATH
from sigmango.io.writer import write_trial
from sigmango.regions import BPT_LINES, footprint, select_regions, surface_density

from .check_views import geometry, read_recipe
from .compare_products import check_targets, compare_image
from .compare_regions import verified_reports
from .hdu_inventory import inputs, read_maps, select
from .reference_support import binned_values

INVENTORY = "IC3392-20261214-v1"


def sources():
    """Capture uncommitted code by content and logical relative name."""
    paths = [SCHEMA_PATH, *sorted((CHECKOUT / "src/sigmango").rglob("*.py"))]
    for name in ("build_halpha", "check_views", "compare_products", "compare_regions",
                 "hdu_inventory", "reference_support", "reference_pairs", "inventory", "build_schema"):
        paths.append(CHECKOUT / "scripts" / (name + ".py"))
    return {p.relative_to(CHECKOUT).as_posix(): digest(p) for p in paths}


def validate_recipe(header, recipe, inclination, run):
    gas = recipe["gas"]
    loc = recipe["geometry"]
    angles = [float(row.split()[1]) for row in inclination.read_text().splitlines()
              if row.split()[:1] == [run.cube]]
    expected = {"DIST_MPC": loc["distance_Mpc"], "SFRIMF": gas["sfr"]["IMF"],
                "DUSTLAW": gas["dust"]["law"], "BPTMODE": "both",
                "CUT_SN": gas["inputs"]["minimum_sn_inclusive"],
                "NOISE": gas["inputs"]["minimum_flux_inclusive"]}
    if (angles != [loc["inclination_deg"]] or any(header.get(k) != v for k, v in expected.items())
            or gas["sfr"]["coefficient"] != 5.3e-42 * (0.63 / 0.67)):
        raise ValueError("Legacy recipe, geometry or gas header mismatch")


def prepare(layout, plan, schema):
    run = layout.run
    root = layout.ngist.parent.parent
    reference = inputs(root, INVENTORY)
    recipe = read_recipe(root, reference)
    if (reference["cube"] != run.cube or recipe["record"]["target"] != run.cube
            or run != Run("IC3392", "7000")):
        raise ValueError("Expected the registered IC3392 7000 trial inputs")
    roles = ("spatial_binning", "mask", "gas_bin", "mass_reference", "gas_reference")
    files = {role: reference["files"][run.band + "." + role] for role in roles}
    paths = {role: root / info["path"] for role, info in files.items()}
    config = recipe["ngist"]["runs"][run.band]["sha256"]
    if (digest(plan.inputs["config"]) != config or
            any(plan.inputs[k] != paths[k] for k in ("mask", "spatial_binning", "gas_bin"))):
        raise ValueError("Planner and P0 input identities differ")
    # Source file hashes, HDU counts, WCS and the native data used to reconstruct masks.
    reports, grids = verified_reports(root, reference, run.band, roles)
    arrays = read_maps(root, reference, reports, run.band)
    old, withheld, grid, primary = read_legacy(paths["gas_reference"], schema, run.band)
    inclination = plan.inputs["inclination"]
    validate_recipe(primary, recipe, inclination, run)
    gas = reports[run.band + ".gas_reference"]
    independent, evidence, _, _ = select(run.band, gas, arrays)
    with fits.open(paths["spatial_binning"], do_not_scale_image_data=True) as hdus:
        bins = hdus["BINID"].data.copy()
    if compare_image(arrays["BINID"], bins)["different"]:
        raise ValueError("Native spatial bins disagree with mass BINID")
    with fits.open(paths["gas_bin"], do_not_scale_image_data=True) as hdus:
        geo = geometry(hdus["HA6562_FLUX"].header, recipe["geometry"])
    masks = footprint(bins, arrays["MASKFILE"])
    raw = {k: tuple(binned_values(bins, arrays[k + suffix], masks["KEEP"])
                    for suffix in ("_FLUX", "_FLUX_ERR")) for k in BPT_LINES}
    corrected = {k: (old[k + "_FLUX_CORR"], old[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    result = select_regions(raw, corrected, cut=primary["CUT_SN"], noise=primary["NOISE"])
    masks.update(result.masks)
    if (any(evidence["class_disagreements"].values())
            or any(not np.array_equal(masks[k], v) for k, v in independent.items())):
        raise ValueError("Selection replay differs from P0")
    distance = primary["DIST_MPC"] * u.Mpc
    flux = result.ha_sfr_input * 1e-20 * u.erg / u.s / u.cm**2
    luminosity = (flux * 4 * np.pi * distance**2).cgs.value
    sfr = recipe["gas"]["sfr"]["coefficient"] * luminosity
    images = dict(masks, **result.classes, HA6562_FLUX_CORR=corrected["HA6562"][0],
                  HA6562_FLUX_ERR_CORR=corrected["HA6562"][1], HA_SFR_INPUT=result.ha_sfr_input,
                  L_HA=luminosity, SFR_HA=sfr, SIGMA_SFR=surface_density(sfr, **geo),
                  LOG_SIGMA_SFR=old["LOGSFR_SURFACE_DENSITY"])
    code = sources()
    resources = {"inclination": digest(inclination)}
    snapshot = root / "references/runtime" / recipe["record"]["snapshot"]
    metadata = dict(schema_version=schema.version, software_version="0.1.dev", source_sha256=fingerprint(code),
                    recipe_sha256=digest(snapshot / "legacy_recipe.yaml"),
                    input_sha256=dict({k: v["sha256"] for k, v in files.items()}, config=config),
                    resource_sha256=resources, resource_versions=resources,
                    cube=run.cube, run=run.band, product="gas", build=plan.build,
                    created_utc=datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
                    seed=0, geometry=dict(geo, distance_mpc=primary["DIST_MPC"]),
                    dust_law=primary["DUSTLAW"], imf=primary["SFRIMF"],
                    calibrations=["Calzetti2000", "Calzetti2007"], flags_version="1")
    product = HalphaProduct(images, grid, metadata)

    def verify(saved):
        report = check_targets(saved, withheld, grid, schema, bins)
        base = {}
        for key, reference_data in old.items():
            target = schema.resolve(run.band, "gas", key).target
            if target in saved.images:
                diff = compare_image(reference_data, saved.images[target])
                if diff["different"]:
                    raise ValueError(f"Changed {key} at {diff['first_yx']}")
                base[key] = diff
        if (any(digest(path) != metadata["input_sha256"][k] for k, path in paths.items())
                or digest(plan.inputs["config"]) != config or digest(inclination) != resources["inclination"]
                or sources() != code):
            raise ValueError("Input or source changed during the build")
        report.update(profile=PROFILE, inventory=INVENTORY, inventory_sha256=reference["inventory_sha256"],
                      pairings_sha256=reference["pairings_sha256"], base=base, source_files=code,
                      input_grid_offsets_deg=[v["max_axis_difference_deg"] for v in grids],
                      input_grid_count=len(grids), versions=dict(python=platform.python_version(),
                      numpy=np.__version__, astropy=astropy.__version__),
                      selections={k: int(v.sum()) for k, v in masks.items()},
                      masks_from="Native raw bins, spatial mask and unselected archived corrected lines",
                      cut_sn=primary["CUT_SN"], noise=primary["NOISE"],
                      outside_both_sfr=int((np.isfinite(sfr) & ~(masks["HII"] | masks["SF"])).sum()))
        return report

    return product, verify


def build(layout, build_id):
    plan = plan_run(layout, build_id, ["gas"])
    if not plan.ready:
        raise ValueError(f"Trial inputs or destination unavailable {plan.issues}")
    schema = load_schema()
    product, verify = prepare(layout, plan, schema)
    return write_trial(layout, product, schema, verify)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build", required=True)
    args = parser.parse_args()
    layout = Layout.from_workspace(Run("IC3392", "7000"), args.workspace)
    print(build(layout, args.build))


if __name__ == "__main__":
    main()
