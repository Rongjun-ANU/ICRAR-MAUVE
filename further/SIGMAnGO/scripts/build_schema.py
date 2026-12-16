"""Reconcile the trial FITS contract with the checksum-verified P0.5 and P0.6 records."""

import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path

from sigmango.io.schema import SCHEMA_PATH, load_schema
from sigmango.surveys.mauve import check_name

from .inventory import digest
from .reference_pairs import verified_file


ROLES = {"gas": "gas_reference", "stellar": "mass_reference", "ewha": "ew_reference"}
COLUMNS = (
    "run,product,legacy_version,index,extname,extver,unit,dtype,domain,origin,action,target,"
    "selection,validity,fill,transform,requires,consumer,test_id,decision,status,kind,"
    "physical_unit,scale,uncertainty,definition,upstream_index"
).split(",")
IDENTITY = ("extname", "version", "kind", "shape", "dtype", "bunit", "blank", "bscale",
            "bzero", "data_sha256", "wcs_sha256")


def read_inventory(root, inventory):
    refs = root / "references"
    h, c = (refs / sub / check_name(inventory) for sub in ("hdus", "consumers"))
    summary = json.loads(verified_file(h, "summary.json").read_text())
    sources = json.loads(verified_file(c, "sources.json").read_text())
    if (any(record["inventory"] != inventory or record["cube"] != "IC3392"
            for record in (summary, sources))
            or sources["hdus_sha256"] != digest(h / "SHA256SUMS")
            or sources["pairings_sha256"] != summary["pairings_sha256"]):
        raise ValueError("Incompatible inventory and consumer records")
    with verified_file(h, "hdus.csv").open(encoding="utf8", newline="") as handle:
        hdus = list(csv.DictReader(handle))
    with verified_file(c, "coverage.csv").open(encoding="utf8", newline="") as handle:
        coverage = list(csv.DictReader(handle))
    return hdus, coverage


def _decision(field):
    if field.action == "Reference":
        return "resolve by input ID and HDU", "P2.3", "Verified native copy. Avoid a second copy."
    if field.action == "View":
        if field.target in ("LOG_SIGMA_SFR", "SIGMA_SFR"):
            return "select with NaN outside", "P2.5", "Use density with the original scale and selection."
        return "select with NaN outside", "P2.6", "Each line or error retains its own support."
    if field.kind == "PRIMARY":
        return "retain source metadata and any data", "P2.1", "Preserve the original primary semantics."
    if field.target == "LOG_SIGMA_SFR":
        return "identity", "P2.5", "Recomputing log10 changed float64 values. Keep the original image."
    if field.selection:
        return "identity", "P2.6", "Keep each method and region pending wider validation."
    return "identity", "P2.4", "Preserve the recorded value and precision."


def _index(rows, label, problems):
    result = {}
    for row in rows:
        key = row["file_id"], row["index"]
        if key in result:
            problems.append(f"{key} duplicate {label} index")
        result[key] = row
    return result


def _check_field(field, row, trace, inputs):
    """Return all issues for one recognised HDU, including any upstream mismatch."""
    header = field.scale == "header"
    if (row["index"] == "0") != (field.kind == "PRIMARY") or header != (row["extname"] == ""):
        yield "primary identity"
    expected = dict(kind=field.kind, dtype=field.dtype, bunit=field.unit,
                    naxis="0" if header else "2", bscale="", bzero="", blank="")
    for key, value in expected.items():
        if row[key] != value:
            yield f"{key} expected {value!r}, found {row[key]!r}"
    if not header and not (row["data_sha256"] and row["wcs_sha256"] and row["shape"]):
        yield "missing image, shape or WCS"
    origin = "augmented_header" if header else "identical" if field.action == "Reference" else "derived"
    if trace["origin"] != origin:
        yield f"origin expected {origin}"
    parent = field.requires if origin != "derived" else ""
    if trace["upstream_file"] != parent:
        yield f"upstream expected {parent}"
    if origin == "identical":
        upstream = inputs.get((parent, trace["upstream_index"]))
        if not upstream or upstream["occurrence"] != "1":
            yield f"missing or ambiguous upstream {parent}"
        else:
            for key in IDENTITY:
                if row[key] != upstream[key]:
                    yield f"upstream {key} mismatch"
        if trace["same_wcs"] != "True" or trace["same_unit"] != "True":
            yield "upstream coverage disagrees on coordinates or units"
    elif trace["upstream_index"]:
        yield "unexpected upstream image"


def migration(schema, hdus, coverage):
    """Collect every difference before failing. Never emit a partial crosswalk."""
    problems, mappings = [], []
    files = {f"{run}.{ROLES[family]}": (run, family) for run, family in schema.layouts}
    inputs = _index(hdus, "inventory", problems)
    uses = _index(coverage, "coverage", problems)
    selected = {k for k in inputs if k[0].endswith("_reference")}
    annotated = {k for k in uses if k[0].endswith("_reference")}
    for key in sorted(selected ^ annotated):
        problems.append(f"{key} coverage and inventory differ")
    for file in sorted({k[0] for k in selected} - files.keys()):
        problems.append(f"{file} unexpected product")
    for file, (run, family) in files.items():
        layout = schema.layouts[run, family]
        seen = set()
        keys = sorted((k for k in selected if k[0] == file), key=lambda k: int(k[1]))
        if [k[1] for k in keys] != [str(i) for i in range(len(layout))]:
            problems.append(f"{file} missing or extra HDU indices")
        for key in keys:
            row = inputs[key]
            name = row["extname"].upper() or "PRIMARY"
            label = f"{file}[{key[1]}] {name}"
            if row["occurrence"] != "1" or name in seen:
                problems.append(f"{label} duplicate legacy key")
            seen.add(name)
            if row["version"] != "1" or row["extver"] not in ("", "1"):
                problems.append(f"{label} unknown version {row['version']}")
            if name not in layout:
                problems.append(f"{label} unknown field")
                continue
            if key not in uses:
                continue
            trace, field = uses[key], layout[name]
            if any(row[k] != trace[k] for k in ("extname", "extver")):
                problems.append(f"{label} coverage name or version mismatch")
            for issue in _check_field(field, row, trace, inputs):
                problems.append(f"{label} {issue}")
            transform, test, decision = _decision(field)
            status = "native unit undeclared" if field.physical_unit == "undeclared" else "trial"
            mappings.append(dict(run=run, product=family, legacy_version=schema.legacy_version,
                                 index=key[1], extname=row["extname"], extver=row["version"],
                                 origin=trace["origin"], upstream_index=trace["upstream_index"],
                                 consumer=trace["readers"] or "none traced", transform=transform,
                                 test_id=f"{test}/{run}/{family}/{name}", decision=decision,
                                 status=status, **{k: v for k, v in vars(field).items() if k != "name"}))
        for name in sorted(layout.keys() - seen):
            problems.append(f"{file} missing {name}")
    if problems:
        raise ValueError("\n".join(problems))
    return mappings


def render_csv(rows):
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def dictionary(schema, rows):
    lines = [
        "# SIGMAnGO FITS data dictionary",
        "",
        f"Trial schema **{schema.version}** covers the **{schema.legacy_version}** archive.",
        "Regenerate this file and the [migration table](../schemas/legacy_hdus.csv)",
        "from [products.yaml](../schemas/products.yaml) with the",
        "[schema checks](../README.md#check-the-fits-design).",
        "",
        "## Scope",
        "",
        "| Run | Product | HDUs | Keep | Reference | View | References with unresolved units |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for run, family in schema.layouts:
        group = [r for r in rows if (r["run"], r["product"]) == (run, family)]
        tally = Counter(r["action"] for r in group)
        undeclared = sum(r["physical_unit"] == "undeclared" for r in group)
        lines.append(f"| {run} | {family} | {sum(tally.values())} | {tally['Keep']} | "
                     f"{tally['Reference']} | {tally['View']} | {undeclared} |")
    lines += [
        "",
        "The inherited gas block includes one augmented primary header per run.",
        "Each additional [O II] line at 8900 contributes seven native images,",
        "two corrected images and four regional views.",
        "",
        "The CSV preserves FITS spelling, blank primary names and zero-based HDU indices.",
        "Look up a field by run, product, legacy version, case-insensitive EXTNAME",
        "and effective EXTVER (1 when absent). Resolve the named EW primary as an image.",
        "A new line set, method, version or repeated name requires explicit review.",
        "",
        "- **Keep** preserves the values, support and precision. A region in a kept name",
        "  describes the original calculation. Preserve all its flags and failure codes.",
        "- **Reference** points to the same-run nGIST file and HDU. Check the input hash,",
        "  image identity, type, units, shape and grid before use. Stop on a missing or",
        "  different input. Leave missing native BUNIT cards empty. The flux scale",
        "  labelled recipe is the interpretation used by the paired gas calculation.",
        "  Treat all other undeclared quantities as native values without conversion.",
        "- **View** applies the named mask to one image, filling the exterior with NaN.",
        "  The uncertainty image has its own support. Never infer a mask from finite values.",
        "",
        "CSV test IDs join the plan step, run, family and field. The consumer codes",
        "identify the gas and EW drivers (gas, ew), Paper II (paper), resolved SFMS",
        "(rs), Ke01 (ke) and integrated metallicity (mz). An empty search result",
        "leaves other uses possible. No field is retired in this trial.",
        "",
        "## Coordinates and selections",
        "",
        "Spatial bins use the regular run’s spatial_binning BINID, including the",
        "7000 SFH16 refit. The gas fit uses gas_bin BIN_ID. Keep both references",
        "even when their images agree. Read MASKFILE[MASK] from the matching mask",
        "table. Require a single binary value per pixel, reshaped in C order to",
        "the spatial grid. Compare shape and celestial WCS before combining maps.",
        "Preserve missing frame cards explicitly, including on the EW primary.",
        "",
        "A spatial-bin quantity is a two-dimensional image on the pixel grid.",
        "Average the finite raw gas flux and error samples separately within each",
        "valid spatial bin. Preserve each input’s missing pixels before applying KEEP.",
        "Stellar photometry uses a mean flux per valid pixel. Its bin-mean uncertainty",
        "uses STAT when available, with a sample error fallback. The EW estimator",
        "broadcasts each mean to the bin. Repeated values share a measurement.",
        "",
        "### Legacy two-diagram decisions",
        "",
        "Use the raw flux and error with the archived inclusive S/N and flux",
        "thresholds (3 and 20). Good requires both comparisons to pass. Bad means",
        "either falls below its threshold. Missing data can satisfy neither.",
        "Strict detections additionally require finite flux and finite positive error.",
        "Test corrected ratios at the centre and four single-axis 1σ offsets.",
        "A full diagram with finite coordinates and errors receives a positive code",
        "only if its central class survives all offsets. Code 0 marks ambiguity,",
        "and −1 marks missing detections or invalid coordinates.",
        "",
        "The regional decisions group the NII HII and composite offsets. The SII",
        "offsets must agree on one class. The joint case test requires BALMER and",
        "a good or bad outcome for each of NII and OIII. Both SII outcomes, including",
        "the complement of doublet detection, enter the regional decision. Hence",
        "a missing diagram code can coexist with a selected pixel.",
        "",
        "| Condition | Classification 1 | Classification 2 |",
        "| --- | --- | --- |",
        "| Case test passes, stable HII on SII, central NII HII with grouped stability | SF | HII |",
        "| Same with central NII composite | SF | NONHII |",
        "| Both diagrams classify, outside the positive selection | NONSF | NONHII |",
        "| BALMER and unresolved under the relevant scheme | UNCLASSIFIED1 | UNCLASSIFIED2 |",
        "| Failed Balmer comparison, stable classification 2 | UPPER | NONHII and UPPER |",
        "",
        "Classification 1 includes the case test in its classified domain.",
        "Classification 2 tests stability independently for that domain and applies",
        "the case test to HII. The exact definitions live in",
        "[regions.py](../src/sigmango/regions.py). The private view check records",
        "every observed combination, including substitutions and the footprint.",
        "",
        "Each selection below has its own uint8 image with 0 false and 1 true.",
        "The regional decisions use two distinct stability tests. A pixel can be",
        "both NONHII and UPPER. No confidence level is assigned to the SFR substitution.",
        "",
        "| Mask | Meaning |",
        "| --- | --- |",
    ]
    lines.extend(f"| `{key}` | {text} |" for key, text in schema.masks.items())
    lines += [
        "",
        "## Additional gas images",
        "",
        "| Name | Quantity | Type | Definition |",
        "| --- | --- | --- | --- |",
    ]
    for name, spec in schema.additions.items():
        lines.append(f"| `{name}` | {spec['scale']} {spec['physical_unit']} | "
                     f"{spec['dtype']} | {spec['definition']} |")
    lines += [
        "",
        "Pixel area uses the two projected WCS pixel scales in radians times distance",
        "in kpc. Multiply the resulting lengths. The legacy gas inclination factor",
        "is sqrt((1 − q₀²) cos² i + q₀²), with q₀ = 0.2, or 1 when disabled or missing.",
        "Carry the applied factor and area at full precision. Preserve the original log",
        "map independently. A regional HALPHA_SFR_CORR request always uses surface density.",
        "",
        "### Method masks and open science checks",
        "",
        "Keep model flags even when a fit fails. In the regional VALID images for",
        "pyqz, NebulaBayes and JY22, −99 means unevaluated, 0 failed and 1 valid.",
        "The first two use positive corrected inputs and errors, while JY22 uses",
        "positive raw inputs and errors. Temperature-method VALID images record",
        "eligible inputs only. A valid input can still give a missing abundance.",
        "Each bound, uncertainty, reliability flag and fit decision retains its own image.",
        "",
        "Review these potential scientific changes separately from storage compatibility.",
        "",
        "- Quantify the effects of stricter raw error checks and alternative handling of",
        "  nonfinite Balmer decrements before changing any classification or SFR proxy.",
        "- Evaluate covariance from shared Balmer lines and calibrations before revising",
        "  flux, line-ratio or combined C20 uncertainties.",
        "- Establish support and repeatability for each model and auroral-line method",
        "  before sharing regional estimates. Empty intersections provide no value test.",
        "",
        "## Provenance",
        "",
        "Record portable logical IDs and hashes. Keep filesystem paths in the private",
        "build record. Input identifiers distinguish the two bands and the SFH16 variant.",
        "",
        "| Required key | Meaning |",
        "| --- | --- |",
    ]
    lines.extend(f"| `{key}` | {text} |" for key, text in schema.provenance.items())
    lines += [
        "",
        "## Field index",
        "",
        "Entries common to several runs appear once per product. See the CSV for",
        "individual runs, legacy BUNIT, required inputs, readers and test IDs.",
        "Scale and physical quantity refer to the stored measurement. The fill",
        "column describes the legacy missing or exterior convention. A zero in a",
        "binary image is a false value. A count of zero means no samples.",
    ]
    for family in ROLES:
        lines += [
            "", f"### {family}", "",
            "| Legacy name | Action and target | Selection | Domain | Scale and quantity | Type and fill | Definition | Validity | Uncertainty |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        seen = set()
        for (run, product), fields in schema.layouts.items():
            if product != family:
                continue
            for field in fields.values():
                if field in seen:
                    continue
                seen.add(field)
                units = field.scale + (" " + field.physical_unit if field.physical_unit else "")
                lines.append(f"| `{field.name}` | {field.action} `{field.target}` | "
                             f"{field.selection or '—'} | {field.domain} | {units} | "
                             f"{field.dtype}, {field.fill} | {field.definition} | "
                             f"{field.validity} | {field.uncertainty} |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--write", action="store_true", help="Update the two generated source files")
    args = parser.parse_args()
    schema = load_schema()
    try:
        rows = migration(schema, *read_inventory(args.workspace.resolve(strict=True), args.inventory))
    except ValueError as exc:
        parser.error(str(exc))
    files = {
        SCHEMA_PATH.with_name("legacy_hdus.csv"): render_csv(rows),
        SCHEMA_PATH.parents[1] / "docs/data-dictionary.md": dictionary(schema, rows),
    }
    errors = []
    for path, body in files.items():
        if args.write:
            path.write_text(body, encoding="utf8")
        if not path.is_file() or path.read_bytes() != body.encode("utf8"):
            errors.append(path.name)
    if errors:
        parser.error("Generated files missing or out of date: " + ", ".join(errors))
    for run, family in schema.layouts:
        items = [r for r in rows if (r["run"], r["product"]) == (run, family)]
        unknown = sum(r["physical_unit"] == "undeclared" for r in items)
        print(f"{run} {family} {len(items)} HDUs  {dict(Counter(r['action'] for r in items))}"
              f"  {unknown} undeclared native units")
    print(f"Verified {len(rows)} HDUs. Zero missing, duplicate or unassigned fields.")


if __name__ == "__main__":
    main()
