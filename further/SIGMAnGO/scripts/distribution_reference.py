"""Recreate the exact IC3392 comparisons from P7.2, preserving individual residuals."""

from dataclasses import replace
import json

from astropy.io import fits
import numpy as np

from sigmango import Galaxy, Run, read_fresh
from sigmango.geometry import check_grid
from sigmango.io.development import development_layout
from sigmango.io.inputs import read_config
from sigmango.metallicity.direct_method import derive_temperatures
from sigmango.nebular.lines import bin_mean, read_gas, spatial_bins

from .case_reference import match_residual
from .check_curti20 import original_recipe
from .check_fresh import predicted
from .compare_products import sky_check
from .distribution_maps import Families, family
from .distribution_survey import classifications, line_summary, selections
from .matrix_inputs import P4, contract, label
from .spatial_metrics import incidence, low_sn, model_counts, model_states, paired, zones


def legacy_oxygen(gas, inputs):
    """Use the two legacy integer aliases only in the matched archive comparison."""
    if not inputs.coverage.supports("NII_OII7325"):
        return gas
    images = gas.images
    corrected = {line: (images[line + "_FLUX_CORR"], images[line + "_FLUX_ERR_CORR"])
                 for line in inputs.coverage.lines}
    settings = gas.provenance["settings"]["gas"]
    replay = derive_temperatures(inputs.coverage, inputs.raw, corrected,
                                 (images["NE_SII"], images["NE_SII_ERR"]),
                                 cut=settings["cut"], noise=settings["noise"], legacy_oii=True)
    changes = {k: v for k, v in replay.items() if k.startswith(("O_PLUS_", "O_H_NII_OII7325"))}
    return replace(gas, images={**images, **changes})


def alternative_ew(product, bins, magnitude):
    """Add the R control in memory from the regular fit only."""
    r = bin_mean(10 ** ((22.5 - magnitude) / 2.5), bins, preserve_missing=False)
    cont = r * 3.631e-29 * 2.99792458e18 / 6562.8**2
    flux = product.images["OBS_HA6562_FLUX"] * product.metadata["flux_to_cgs"]
    pseudo = np.divide(flux, cont, out=np.full_like(cont, np.nan), where=cont > 0.)
    return dict(product.images, OBS_R_FLUX=r, CONT_HA_RBAND=cont, PSEUDO_EWHA=pseudo)


def native_gas(product, inputs, bins, footprint):
    m = product.images
    regions = {r: product.masks[r] for r in ("HII", "SF")}
    low, unknown = low_sn(*inputs.raw["HA6562"])
    areas = zones(bins, footprint, low, unknown, regions)
    hb_low, hb_unknown = low_sn(*inputs.raw["HB4861"])
    areas.update(hb_low=footprint & hb_low, hb_unknown=footprint & hb_unknown)
    states = model_states(m.__getitem__)
    quality = {}
    for name, mask in (("pyqz", "MODEL_CORR_INPUT_OK"), ("NB", "MODEL_CORR_INPUT_OK"),
                       ("JY22", "MODEL_RAW_INPUT_OK")):
        eligible = product.masks[mask]
        if np.any(states[name + "_recorded"] & ~eligible):
            raise ValueError(f"Unexpected {name} record outside eligible area")
        quality[name] = incidence(eligible, bins, footprint)
    models = {r: model_counts(states, bins, sel) for r, sel in dict(regions, footprint=footprint).items()}
    lines = {line: dict(raw_binned=line_summary(*inputs.raw[line], footprint),
                        corrected=line_summary(m[line + "_FLUX_CORR"], m[line + "_FLUX_ERR_CORR"], footprint))
             for line in inputs.coverage.lines}
    return areas, dict(coverage=inputs.coverage.describe(), selections=selections(bins, footprint, regions),
                       classes=classifications(m.__getitem__, bins, footprint),
                       models=models, eligible=quality, lines=lines)


def _check(current, expected, key):
    reference = {k: expected[k] for k in current["comparison"]}
    match_residual(key, current["comparison"], reference)
    if current["comparison"]["different"] and not reference["dtype"].startswith("float"):
        raise ValueError(f"Changed class, selection or integer code in {key}")


def process(snapshot, run, module, images, magnitude=None):
    tag = label(run) + "." + module
    print("Comparing " + tag, flush=True)
    original = snapshot.cases["IC3392"][tag]
    row = snapshot.rows[run.cube, run.band, run.variant, module]
    lane = row["native"]
    path = snapshot.check(lane["manifest"], lane["manifest_sha256"])
    selected = json.loads(path.read_text())["products"][module]
    if selected["sha256"] != lane["sha256"]:
        raise ValueError(f"Different native product in {tag}")
    product = read_fresh(path, module)
    if original["product"] != lane["sha256"] or original["build"] != product.provenance["build"]:
        raise ValueError(f"Product digest link lost for {tag}")
    archive = snapshot.check(row["inherited"]["copies"]["reference"]["path"], original["archive"])
    paths = lane["plans"]["workspace"]["paths"]
    bins, grid = spatial_bins(snapshot.check(paths["spatial_binning"]))
    valid = np.isfinite(bins) & (bins >= 0)
    extra = {}
    if module == "gas":
        cfg, _ = read_config(snapshot.check(paths["config"]), run, ("GAS",))
        inputs = read_gas(snapshot.check(paths["gas_bin"]), cfg, bins, grid, product.masks["KEEP"])
        if inputs.coverage.describe() != original["inventory"]:
            raise ValueError("Different raw line inventory")
        areas, extra = native_gas(product, inputs, bins, valid & product.masks["KEEP"])
        old, c20 = legacy_oxygen(product, inputs), original_recipe(product)
        conversion = row["conversion"]
        manifest = snapshot.check(conversion["manifest"], conversion["manifest_sha256"])
        if (manifest.parent.name != P4 or
                json.loads(manifest.read_text())["products"][tag]["sha256"] != conversion["sha256"]):
            raise ValueError(f"Different P4 mask source for {tag}")
        converted = Galaxy(run.cube, band=run.band, workspace=snapshot.root, build=P4)
        extra["mask_reference"] = conversion["sha256"]
        layout = development_layout(contract()[0], run.band, "gas", coverage=inputs.coverage)
    elif module == "stellar":
        with fits.open(snapshot.check(paths["sfh_maps"]), mode="denywrite") as sfh:
            h = sfh["SNR_POSTFIT"]
            check_grid(h.header, grid)
            low = np.isfinite(h.data) & (h.data <= 25.)
            areas = zones(bins, valid, low, ~np.isfinite(h.data))
        if run.variant == "regular":
            magnitude = product.images["MAGNITUDE_R_UNCORRECTED"]
    else:
        with fits.open(snapshot.check(paths["gas_bin"]), mode="denywrite") as gas:
            pair = []
            for name in ("HA6562_FLUX", "HA6562_FLUX_ERR"):
                check_grid(gas[name].header, grid)
                pair.append(bin_mean(gas[name].data, bins, preserve_missing=False))
            areas = zones(bins, valid, *low_sn(*pair))
        values = alternative_ew(product, bins, magnitude)

    groups = Families(bins, areas)
    comparisons, recipe = {}, {}
    with fits.open(archive, mode="denywrite") as hdus:
        for key, expected in original["comparisons"].items():
            unit = expected["unit"]
            current_recipe = None
            name = key.removeprefix("with_R.")
            if module == "gas":
                if expected.get("source") == "P4 mask":
                    a, b = converted.mask[key], product.masks[key]
                else:
                    matched = c20 if "C20" in key else old
                    a, b = hdus[name].data, predicted(matched, layout, key)
                    if "C20" in key or name.startswith(("O_PLUS_NII_OII7325", "O_H_NII_OII7325")):
                        current_recipe = predicted(product, layout, key)
            elif module == "stellar":
                a, b = hdus[name].data, product.images[name]
            else:
                a, b = hdus[name].data, values[name]
                if name == "CONT_HA_NPIX":
                    if np.any((b < 0) | (b > np.iinfo(a.dtype).max)):
                        raise ValueError("EW sample count cannot be compared at legacy width")
                    a = a.astype(b.dtype)
            result, changed, delta = paired(a, b, bins, areas)
            _check(result, expected, key)
            category = family(module, key)
            comparisons[key] = dict(result, unit=unit, family=category, reference_origin=expected.get("source", "archive"))
            groups.add(category, key, unit, changed, delta)
            if current_recipe is not None:
                result, changed, delta = paired(b, current_recipe, bins, areas)
                group = "Recipe change · " + category
                recipe[key] = dict(result, unit=unit, family=group)
                groups.add(group, key, unit, changed, delta)
    groups.images(tag, images)
    record = dict(build=original["build"], product=original["product"], archive=original["archive"],
                  sky=sky_check(grid, product.grid, bins.shape, bins), fields=comparisons,
                  recipe=recipe, families=groups.records(), **extra)
    return record, magnitude


def reference_profiles(snapshot):
    reports, images = {}, {}
    for band in ("7000", "8900"):
        run = Run("IC3392", band)
        reports[band + ".gas"], _ = process(snapshot, run, "gas", images)
        reports[band + ".stellar"], magnitude = process(snapshot, run, "stellar", images)
        reports[band + ".ewha"], _ = process(snapshot, run, "ewha", images, magnitude)
        if band == "7000":
            refit = Run("IC3392", band, "SFH16")
            reports[label(refit) + ".stellar"], _ = process(snapshot, refit, "stellar", images)
    return reports, images
