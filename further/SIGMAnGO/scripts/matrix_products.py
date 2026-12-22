"""Independent checks for inherited maps, archive conversions and native spatial products."""

from dataclasses import asdict, replace
import json
from pathlib import Path

from astropy.io import fits

from sigmango import Galaxy, Run, read_fresh
from sigmango.coverage import LineCoverage
from sigmango.io.development import GAS_FRONT, development_layout
from sigmango.io.fresh import GAS_REDDENING_NAMES, GAS_SFR_VERSIONS, _spec
from sigmango.io.inputs import choose_fits
from sigmango.io.provenance import fingerprint
from sigmango.pipeline import _gas_layout, sources

from .build_schema import ROLES
from .compare_products import compare_image
from .matrix_evidence import CONSUMERS, controls, outcome, results
from .matrix_inputs import (
    ARCHIVE, ERRORS, P4, SUFFIX, contract, inherited, label, legacy_headers, native_inputs, select_build,
    spectral, validate_inputs,
)

AXES = ("input", "schema", "numerical", "consumer", "scientific")
ORIGINS = ("inherited", "conversion", "native")
REVIEW = {
    "stellar": "Review reddening errors, assumed M/L and geometry.",
    "gas": "Review calibration, detection, model flags and covariance of repeated bins. Keep HII and SF separate.",
    "ewha": "Review continuum support and the redshift. The optional R comparison uses regular photometry.",
}


def check(state, reason):
    return dict(state=state, reason=reason)


def blank(reason):
    return {axis: check("untested", reason) for axis in AXES}


def archive_row(run, module, roots, files):
    copies, issues = inherited(run, module, roots, files)
    result = blank("No unique inherited map")
    result.update(copies=copies, issues=issues)
    if issues:
        result["input"] = check("invalid", str(issues))
        return result
    if not copies:
        result["input"] = check("missing", "No matching further FITS in survey or references")
        return result
    info = next(iter(copies.values()))
    path = Path(info["path"])
    result.update(input=check("complete", "Inherited FITS found. Identical copies count once."),
                  sha256=info["sha256"], numerical=check("untested", "No independent spatial calculation here"),
                  consumer=check("untested", "Integrated checks tracked separately"),
                  scientific=check("pending", REVIEW[module]))
    try:
        result["layout"] = legacy_headers(path, run, module)
        result["schema"] = check("pass", "Legacy HDU order, names, types, units, shapes and FITS structure")
    except ERRORS as error:
        result["schema"] = check("fail", str(error))
    if module == "gas":
        # The survey has the SFH16 CONFIG only. It constrains the inherited line inventory
        # but cannot satisfy a regular native CONFIG requirement.
        owner = run
        config = path.parent / "CONFIG"
        if not config.exists() and run.band == "7000" and "survey" in copies:
            owner = Run(run.cube, run.band, "SFH16")
            config = path.parent.parent / owner.folder / "CONFIG"
        if not config.exists() and "reference" in copies:
            owner = run
            config = roots["reference"].parents[1] / "ngist" / run.branch / run.folder / "CONFIG"
        try:
            result["coverage"] = spectral(path, config, owner, files)
        except ERRORS as error:
            result["coverage_issue"] = str(error)
    return result


def conversion_inputs(archive, run, module, plans):
    if archive["input"]["state"] != "complete":
        return archive["input"].copy()
    required = {"config"}
    if module == "gas":
        required.update(("spatial_binning", "gas_bin", "mask"))
    elif module == "stellar":
        required.add("spatial_binning")
        if run.variant == "SFH16":
            required.add("binning_config")
    missing = min((required - p["paths"].keys() for p in plans.values()), key=len)
    if module == "gas":
        # P4 replay_gas reads the regular mass reference to check BINID.
        for item in archive["copies"].values():
            try:
                choose_fits(Path(item["path"]).parent, run.run_id, (SUFFIX["stellar"],))
                break
            except FileNotFoundError:
                continue
            except ERRORS as error:
                return check("invalid", str(error))
        else:
            missing.add("regular mass reference")
    if missing:
        return check("incomplete", "Archive exists. Conversion also needs " + ", ".join(sorted(missing)))
    return check("complete", "Archive map and required upstream files located")


def stored(run, module, build, root, files, records, result):
    path = root / "work/builds" / build / "manifest.json"
    sha = files.sha(path)
    galaxy = Galaxy(run.cube, band=run.band, workspace=root, build=build, stellar_variant=run.variant)
    doc = json.loads(path.read_text())
    fit = label(run)
    info = doc["products"][f"{fit}.{module}"]
    source = galaxy.provenance["inputs"][f"{fit}.{ROLES[module]}"]
    old = root / source["path"]
    if not old.is_relative_to(root / "references") or files.sha(old) != source["sha256"]:
        raise ValueError("Wrong archive reference")
    needed = {f"{fit}.config", f"{fit}.{ROLES[module]}"}
    if module == "gas":
        needed.update(f"{fit}.{k}" for k in ("mass_reference", "mask", "gas_bin", "spatial_binning"))
    if module == "stellar":
        needed.update((f"{run.band}.spatial_binning", f"{run.band}.config"))
    for name in sorted(needed):
        item = galaxy.provenance["inputs"][name]
        source_path = root / item["path"]
        if source_path.is_relative_to(root) and files.sha(source_path) == item["sha256"]:
            continue
        result["input"] = check("invalid", f"Changed archive build input {name}")
    result.update(manifest=str(path), manifest_sha256=sha, sha256=info["sha256"], source=source,
                  hdus=info["hdus"], quality=info["quality"])
    coverage = galaxy.coverage if module == "gas" else None
    if coverage:
        result["coverage"] = coverage.describe()
    layout = development_layout(contract()[0], fit, module, coverage=coverage)
    # The public reader validates the entire requested file on first access.
    galaxy.legacy(next(iter(layout.targets)), family=module)
    result["schema"] = check("pass", "Galaxy checked product hash, identity, HDUs, units and quality layout")
    result["scientific"] = check("pending", "Storage fidelity only. Regional unions retain historical fills.")
    comparisons = {}
    with fits.open(old, mode="denywrite") as legacy:
        for key in layout.targets:
            comparisons[key] = compare_image(legacy[key].data, galaxy.legacy(key, family=module))
    counts = results(comparisons)
    views = sum(bool(layout.legacy[k].selection) for k in comparisons)
    if info["recovered"] != views:
        raise ValueError("Regional target count differs from manifest")
    result.update(regional_views=views, checks=counts)
    status = outcome({"stored": counts})
    reason = "Exact storage comparison for retained targets."
    if counts["empty"]:
        reason += " No finite evidence for " + ", ".join(counts["empty"]) + "."
    result["numerical"] = check(status, reason)
    result["consumer"] = check("fail" if counts["differences"] else "pass",
                               "Galaxy.legacy reopened and reconstructed every retained target")
    if (build == P4 and P4 in records and CONSUMERS in records
            and records[P4]["record"]["product_manifest_sha256"] == sha):
        replay = records[CONSUMERS]["report"]
        original = ROLES[module].removesuffix("_reference")
        if replay["build"] == build and replay["inputs"].get(f"{run.cube}.{fit}.{original}") == source["sha256"]:
            result["historical_consumer"] = CONSUMERS
        if module == "gas":
            direct = next(v for v in records[P4]["direct"] if v["band"] == run.band)
            result["separate_temperature_replay"] = dict(compared=direct["compared"],
                archive_differences=sorted(direct["archive_differences"]),
                runtime_differences=sorted(direct["runtime_differences"]))


def fresh_layout(path, run, module, doc, coverage):
    """Check units and section boundaries in addition to the FRESH-1 reader checks."""
    product = read_fresh(path, module)
    info = doc["products"][module]
    schema = contract()[0]
    layout = development_layout(schema, label(run), module, coverage=coverage)
    if module == "gas":
        layout = _gas_layout(layout)
        if info.get("schema") in GAS_SFR_VERSIONS:
            prefix = ("BALMER", "NII_BPT", "SII_BPT", "HII", "HII+COMP", "SFR_UPPER")
        elif info.get("schema") == "0.4":
            prefix = ("BALMER", "NII_BPT", "SII_BPT", "HII", "HII+COMP", "UPPER", "SUBSTITUTED")
        elif info.get("schema") == "0.3":
            prefix = ("BALMER", "NII_BPT", "SII_BPT", "HII", "HII+COMP",
                      "UNCLASSIFIED1", "UNCLASSIFIED2", "UPPER", "SUBSTITUTED")
        else:
            prefix = GAS_FRONT[2:] if "schema" in info else GAS_FRONT
        if (tuple(info["quality"][:len(prefix)]) != prefix
                or product.metadata["coverage"] != coverage.describe()
                or any(coverage.missing_for(k) for k in info["order"])):
            raise ValueError("Wrong gas mask prefix or wavelength inventory")
    elif module == "stellar":
        if "schema" in info:
            layout = schema.native_stellar
        else:
            luminosities = {k: schema.native_stellar.additions[k] for k in ("L_R", "L_R_ERR")}
            layout = replace(layout, additions=luminosities)
    file = path.parent / info["path"]
    with fits.open(file, mode="denywrite", do_not_scale_image_data=True) as hdus:
        hdus.verify("exception")
        expected = dict(CUBEID=run.cube, RUN=run.band, BUILD=path.parents[2].name, SCHEMAV=schema.version)
        if module == "gas" and "schema" in info:
            expected["SCHEMAV"] = info["schema"]
        if module == "stellar":
            expected.update(VARIANT=run.variant, RUN_ID=run.run_id)
            if "schema" in info:
                if doc["provenance"]["build"] != expected.pop("BUILD"):
                    raise ValueError("Wrong stellar build identity")
                expected["SCHEMAV"] = schema.native_stellar.version
        if any(hdus[0].header[k] != v for k, v in expected.items()):
            raise ValueError("Wrong primary run identity")
        for h in hdus[1:]:
            key = GAS_REDDENING_NAMES.get(h.name, h.name) if module == "gas" else h.name
            unit, scale, physical, dtype = _spec(layout, key, product.images[key])
            section = "quality" if key in info["quality"] else "measurement"
            if (h.header["BUNIT"], h.header["SCALE"], h.header["PHYSUNIT"],
                    fits.BITPIX2DTYPE[h.header["BITPIX"]], h.header["SECTION"]) != (
                    unit, scale, physical, dtype, section):
                raise ValueError(f"Wrong type, unit or section at {key}")
        summary = dict(hdus=len(hdus), shape=list(hdus[1].shape), quality=len(info["quality"]))
    if module == "gas":
        summary["selected"] = {key: int(product.masks[key].sum()) for key in ("HII", product.image_name("SF"))}
    return summary


def native(run, module, build, root, files, records, result):
    path = root / "work/builds" / build / run.product_branch / run.folder / "manifest.json"
    sha = files.sha(path)
    doc = json.loads(path.read_text())
    record = doc["provenance"]
    if record["run"] != asdict(run) or record["build"] != build:
        raise ValueError("Wrong native run")
    info = doc["products"][module]
    result.update(manifest=str(path), manifest_sha256=sha, sha256=info["sha256"],
                  build_sources=fingerprint(record["sources"]), same_sources=record["sources"] == sources())
    plan = result["plans"]["workspace"]
    if not plan["issues"] and not plan["unresolved"]:
        try:
            validate_inputs(plan, doc, files)
            result["input"] = check("complete", "Selected module inputs match the saved native manifest")
        except ERRORS as error:
            result["input"] = check("invalid", str(error))
    coverage = None
    if module == "gas":
        saved = info["metadata"]["coverage"]
        names = [k + "_FLUX" for k in saved["fluxes"]] + [k + "_FLUX_ERR" for k in saved["errors"]]
        coverage = LineCoverage.from_names(names, saved["lower"], saved["upper"])
        if "coverage" in result and any(result["coverage"][k] != v for k, v in saved.items()):
            result["input"] = check("invalid", "Live and saved line inventories differ")
    result["layout"] = fresh_layout(path, run, module, doc, coverage)
    result["schema"] = check("pass", "FRESH-1 hash, HDU checksums, grid, units, types and leading quality order")
    result["consumer"] = check("untested", "No native downstream spatial replay. D10 links are separate.")
    result["scientific"] = check("pending", REVIEW[module])
    if build not in records:
        result["numerical"] = check("untested", "No verified reference receipt for this build")
        return
    evidence = controls(records, run, module, build, sha, info["sha256"])
    if evidence:
        result["control"] = evidence
        status = outcome(evidence["checks"])
        if evidence["coordinates"]["max_shift_arcsec"] != 0:
            status = "fail"
        reason = "Pinned calculation controls for this saved product. Archive residuals separate."
        empty = sorted(k for group in evidence["checks"].values() for k in group["empty"])
        if empty:
            reason += " No finite evidence for " + ", ".join(empty) + "."
        result["numerical"] = check(status, reason)


def product_row(root, project, run, module, profile, archive, candidates, files, records, plans=None):
    """Assess input supply separately from the existence and checks of a saved product."""
    result = blank("No selected spatial build")
    result["candidates"] = sorted(candidates)
    plans = plans or native_inputs(root, project, run, module)
    if profile == ARCHIVE:
        result["input"] = conversion_inputs(archive, run, module, plans)
    else:
        result["plans"] = plans
        ready = [k for k, v in plans.items() if not v["issues"] and not v["unresolved"]]
        if ready:
            result["input"] = check("complete", "Planner selected all module inputs in " + ", ".join(ready))
        else:
            best = max(plans, key=lambda k: (bool(plans[k]["invalid"]), len(plans[k]["paths"])))
            plan = plans[best]
            present = plan["paths"].keys() & {"spatial_binning", "sfh_maps", "gas_bin", "continuum",
                                              "mask", "config", "sfh_weights", "run_log"}
            state = "incomplete" if present else "missing"
            details = [f"{k} {', '.join(plan[k])}" for k in ("missing", "unresolved", "invalid") if plan[k]]
            result["input"] = check("invalid" if plan["invalid"] else state, best + " " + ". ".join(details))
        if module == "gas":
            for p in plans.values():
                paths = p["paths"]
                if {"gas_bin", "config"} <= paths.keys():
                    try:
                        result["coverage"] = spectral(Path(paths["gas_bin"]), Path(paths["config"]), run, files)
                    except ERRORS as error:
                        result["input"] = check("invalid", str(error))
                    break
    try:
        build = select_build(run, module, profile, candidates)
        if build:
            result["build"] = build
            if profile == ARCHIVE:
                stored(run, module, build, root, files, records, result)
            else:
                native(run, module, build, root, files, records, result)
    except ERRORS as error:
        gate = "numerical" if result["schema"]["state"] == "pass" else "schema"
        result[gate] = check("fail", str(error))
    return result
