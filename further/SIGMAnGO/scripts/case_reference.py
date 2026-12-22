"""Reopen IC3392 and reproduce historical residuals without rebuilding its products."""

from dataclasses import replace
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango import Galaxy, Run, read_fresh
from sigmango.coverage import LineCoverage, OII_RED
from sigmango.io.development import development_layout
from sigmango.io.inputs import read_config
from sigmango.metallicity.direct_method import derive_temperatures
from sigmango.nebular.lines import bin_mean, read_gas, spatial_bins

from .check_curti20 import original_recipe
from .check_fresh import compare_ew, predicted
from .check_masks import PREVIOUS, check_invariants
from .compare_products import compare_image, sky_check
from .matrix_evidence import receipt, results
from .matrix_inputs import P4, P5B, P525, contract, label, validate_inputs

PREVIOUS_RECEIPT = "5b62ace7ad9724515c5ffec30100235e721539343e7ae47a4dc56555538534cb"
MASS_CONTROL = "194430538d23710c3c072eeba36d7413d1453f3b9c68dae931fc0ae1f6e3c8d4"


def counts(bins, selected):
    ids = bins[selected]
    if not np.all(np.isfinite(ids) & (ids >= 0)):
        raise ValueError("Selected pixels outside the bin footprint")
    return dict(pixels=int(ids.size), bins=int(np.unique(ids).size))


def temperature_support(bins, t, masks):
    gate = masks["NII_TE_VALID"]
    finite = gate & np.isfinite(t)
    calibrated = finite & (t >= 8000.) & (t <= 13000.)
    if not np.array_equal(calibrated, masks["NII_K25_VALID"]):
        raise ValueError("Different K25 selection")
    states = dict(eligible=gate, unsolved=gate & ~np.isfinite(t), finite=finite,
                  below=finite & (t < 8000.), above=finite & (t > 13000.), calibrated=calibrated)
    return {r: {k: counts(bins, mask & select) for k, mask in states.items()}
            for r, select in (("all", True), ("HII", masks["HII"]), ("SF", masks["SF"]))}


def match_residual(name, actual, saved):
    if actual != saved or actual["coverage_changes"]:
        raise ValueError(f"Changed residual or coverage in {name}")


def integrated(index, band, coverage, gas, bins):
    run = index["runs"]["G" + band]
    if run["coverage"] != coverage.describe()["methods"]:
        raise ValueError("D10 wavelength inventory mismatch")
    groups = {}
    for region in ("HII", "SF"):
        region_rows = {}
        for result in index["results"].values():
            a = index["apertures"][result["aperture_id"]]
            if a["run_id"] != run["run_id"] or a["region"] != region:
                continue
            key = result["method_id"]
            if key in run["coverage"]:
                if not coverage.supports(key):
                    raise ValueError(f"Unsupported integrated {key}")
                row = dict(pixels=a["n_spax"], bins=a["n_bin"], recipe=result["recipe_id"],
                           support=a["support"], values=result["values"])
                region_rows.setdefault(key, []).append(row)
        allowed = {k for k, missing in run["coverage"].items() if not missing}
        if set(region_rows) != allowed:
            raise ValueError(f"Missing D10 methods in {region}")
        selections = gas.metadata["integrated"][region]
        used = counts(bins, gas.masks[region] & gas.masks["MODEL_RAW_INPUT_OK"])
        if any(selections[k] != v for k, v in used.items()):
            raise ValueError(f"Different integrated {region} footprint")
        groups[region] = dict(methods=region_rows, raw_model_support=used)
    return groups


def gas_checks(root, run, paths, bins, grid, gas, archive, saved, index):
    cfg, _ = read_config(paths["config"], run, ("GAS",))
    coverage = LineCoverage.from_fits(paths["gas_bin"], cfg)
    if (coverage.describe() != gas.metadata["coverage"] or coverage.supports("BR24_DIRECT")
            or coverage.supports("TE_SIII_BR24") or "SIII9068" in coverage.fluxes | coverage.errors
            or coverage.supports("NII_OII7325") != (run.band == "8900")
            or any(coverage.missing_for(k) for k in gas.images)):
        raise ValueError("Unexpected IC3392 spectral inventory")
    layout = development_layout(contract()[0], run.band, "gas", coverage=coverage)
    checked = {}
    # Start with corrected H-alpha and its two independent regional error views.
    def compare(key, product):
        hdu = archive[key]
        current = compare_image(hdu.data, predicted(product, layout, key))
        match_residual(key, current, saved[key])
        checked[key] = dict(current, unit=hdu.header.get("BUNIT"))

    for suffix in ("", "_HII", "_SF"):
        for field in ("HA6562_FLUX_CORR", "HA6562_FLUX_ERR_CORR"):
            compare(field + suffix, gas)
    check_invariants(gas.images)
    replay = original_recipe(gas)
    old = gas
    if coverage.supports("NII_OII7325"):
        raw = read_gas(paths["gas_bin"], cfg, bins, grid, gas.masks["KEEP"]).raw
        corrected = {line: (gas.images[line + "_FLUX_CORR"], gas.images[line + "_FLUX_ERR_CORR"])
                     for line in coverage.lines}
        settings = gas.provenance["settings"]["gas"]
        legacy = derive_temperatures(coverage, raw, corrected, (gas.images["NE_SII"], gas.images["NE_SII_ERR"]),
                                     cut=settings["cut"], noise=settings["noise"], legacy_oii=True)
        changed = {k: v for k, v in legacy.items() if k.startswith(("O_PLUS_", "O_H_NII_OII7325"))}
        old = replace(gas, images={**gas.images, **changed})
    converted = Galaxy(run.cube, band=run.band, workspace=root, build=P4)
    for key in saved:
        if key in checked:
            continue
        if key in layout.targets:
            compare(key, replay if "C20" in key else old)
        else:
            current = compare_image(converted.mask[key], gas.masks[key])
            match_residual(key, current, saved[key])
            checked[key] = dict(current, unit="1", source="P4 mask")
    m = gas.masks
    support = temperature_support(bins, gas.images["TE_NII"], m)
    for region in ("HII", "SF"):
        if support[region]["calibrated"]["pixels"] != checked["O_H_NII_K25_" + region]["finite"]:
            raise ValueError("K25 support disagrees with the archived selection")
    oxygen = {}
    if coverage.supports("NII_OII7325"):
        for region in ("HII", "SF"):
            oxygen[region] = counts(bins, np.isfinite(gas.view("O_H_NII_OII7325", region)))
    return dict(comparisons=checked, temperature=support, inventory=coverage.describe(),
                red_oxygen=oxygen, red_lines=[k for k in OII_RED if k in coverage.lines],
                regions={r: counts(bins, m[r]) for r in ("HII", "SF")},
                overlap=counts(bins, m["HII"] & m["SF"]),
                integrated=integrated(index, run.band, coverage, gas, bins))


def ew_checks(ew, bins, magnitude, archive, saved):
    # The optional R estimator was never part of either standalone EW product.
    r = bin_mean(10 ** ((22.5 - magnitude) / 2.5), bins, preserve_missing=False)
    continuum = r * 3.631e-29 * 2.99792458e18 / 6562.8**2
    ha = ew.images["OBS_HA6562_FLUX"] * ew.metadata["flux_to_cgs"]
    pseudo = np.divide(ha, continuum, out=np.full_like(ha, np.nan), where=continuum > 0.)
    values = dict(ew.images, OBS_R_FLUX=r, CONT_HA_RBAND=continuum, PSEUDO_EWHA=pseudo)
    checked = {}
    for key, expected in saved.items():
        field = key.removeprefix("with_R.")
        actual = compare_ew(archive[field].data, values[field], field)
        match_residual(key, actual, expected)
        checked[key] = dict(actual, unit=archive[field].header.get("BUNIT"),
                            standalone=field in ew.images)
    return dict(comparisons=checked, continuum_samples_max=int(ew.images["CONT_HA_NPIX"].max()))


def stellar_checks(product, archive, saved, baseline):
    previous = {v["name"].upper(): v for v in baseline["archive_vs_fresh"]["hdus"]}
    checked = {}
    for key, expected in saved.items():
        actual = compare_image(archive[key].data, product.view(key))
        match_residual(key, actual, expected)
        prior = previous[key]
        if (prior["different_finite"], prior["different_support"], prior["max_abs"]) != (
                actual["different"], 0, actual["max_abs"]):
            raise ValueError(f"Residual against P0 changed in {key}")
        checked[key] = dict(actual, unit=archive[key].header["BUNIT"])
    valid = np.isfinite(product.view("LOG_MSTAR"))
    if (int(valid.sum()) != product.metadata["integrated"]["mass_spaxels"]
            or product.metadata["ebv_error_source"] is not None
            or ("STELLAR_EBV_ERR_USED" in product.masks and product.masks["STELLAR_EBV_ERR_USED"].any())):
        raise ValueError("Stellar support or reddening error changed")
    return dict(comparisons=checked, valid_mass=int(valid.sum()), ebv_errors=False)


def reference(root, rows, records, index, files):
    work = root / "work"
    previous = receipt(work / PREVIOUS, PREVIOUS_RECEIPT, files)["report"]["by_band"]
    path = work / "P0-IC3392-20261214-v1/mass-reference.json"
    if files.sha(path) != MASS_CONTROL:
        raise ValueError("Changed P0 mass control")
    baseline = json.loads(path.read_text())["runs"]
    results_by_run = {}
    for band in ("7000", "8900"):
        control = records[P525]["report"]["by_band"][band]["archive"]
        if previous[band]["archive"] != control:
            raise ValueError("Residual changes since P5.20D")
        order = [("regular", "gas"), ("regular", "stellar"), ("regular", "ewha")]
        if band == "7000":
            order.append(("SFH16", "stellar"))
        for variant, family in order:
            run = Run("IC3392", band, variant)
            tag = label(run)
            row = rows[run.cube, band, variant, family]
            native = row["native"]
            manifest = Path(native["manifest"])
            doc = json.loads(manifest.read_text())
            info = doc["products"][family]
            alias = row["integrated"]["native"]["alias"]
            if (files.sha(manifest) != native["manifest_sha256"]
                    or info["sha256"] != native["sha256"] or native["sha256"] != index["runs"][alias]["product_sha256"]
                    or not row["integrated"]["native"]["matched"]):
                raise ValueError(f"Changed product identity for {tag} {family}")
            plan = native["plans"]["workspace"]
            validate_inputs(plan, doc, files)
            paths = {k: Path(v) for k, v in plan["paths"].items()}
            source = row["inherited"]["copies"]["reference"]
            if files.sha(Path(source["path"])) != source["sha256"]:
                raise ValueError("Changed archive")
            bins, grid = spatial_bins(paths["spatial_binning"])
            product = read_fresh(manifest, family)
            sky = sky_check(grid, product.grid, bins.shape, bins)
            saved = {k: v for k, v in control.items() if k.startswith("with_R.") == (family == "ewha")}
            with fits.open(source["path"], mode="denywrite") as archive:
                if family == "gas":
                    item = gas_checks(root, run, paths, bins, grid, product, archive, saved, index)
                elif family == "stellar":
                    saved = records[P5B]["report"]["runs"][tag]["archive"]
                    item = stellar_checks(product, archive, saved, baseline[tag])
                    if variant == "regular":
                        regular = product.provenance["inputs"]
                        magnitude = product.view("MAG_R_OBS")
                    else:
                        refit = product.provenance["inputs"]
                        if (refit["binning_config"] != regular["config"]
                                or refit["spatial_binning"] != regular["spatial_binning"]
                                or any(refit[k] == regular[k] for k in ("config", "sfh_maps", "sfh_weights"))):
                            raise ValueError("Different SFH16 pairing")
                else:
                    item = ew_checks(product, bins, magnitude, archive, saved)
            if results(saved) != native["control"]["archive_comparison"]:
                raise ValueError("Changed P7.1 comparison set")
            item.update(product=native["sha256"], archive=source["sha256"], sky=sky,
                        build=native["build"], controls=native["control"]["checks"])
            results_by_run[tag + "." + family] = item
            del product
    return results_by_run
