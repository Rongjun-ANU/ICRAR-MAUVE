"""Build or verify a private P7 matrix without calculating or modifying any maps."""

import argparse
from collections import Counter
import csv
from datetime import date
import io
import json
from pathlib import Path

from sigmango.io.inputs import CHECKOUT, checked_directory, overlaps, require_file
from sigmango.io.provenance import digest
from sigmango.surveys.mauve import PHANGS_NATIVE

from . import survey_catalogue
from .matrix_evidence import P6, RECEIPTS, integrated, load_records
from .matrix_inputs import ARCHIVE, ERRORS, FRESH, PAIR, Files, combinations, discover, native_inputs, scan_builds
from .matrix_products import AXES, ORIGINS, archive_row, product_row

PROFILE = "P7-MATRIX-1"
KEY = ("cube", "band", "variant", "module")
PRODUCTS = ("matrix.csv", "report.json", "summary.md")
SYNTHETIC = {
    "two-bin support": ["tests/unit/test_bins.py"],
    "mixed HII and SF regions": ["tests/integration/test_line_views.py", "tests/integration/test_legacy_export.py"],
    "damaged inputs and interrupted writes": ["tests/integration/test_line_views.py", "tests/integration/test_run_plan.py"],
}


def cases(run, module):
    tags = ["discovered sample"]
    if run.cube == "IC3392":
        tags.append("IC3392 " + run.variant)
    if run.band == "8900":
        tags.append("8900 line inventory" if module == "gas" else "8900 observation")
    if run.cube in PHANGS_NATIVE:
        tags.append("PHANGS file and BUNIT")
        if run.cube == "NGC4254" and module == "gas":
            tags.append("signed pyqz overflow")
    if run.cube == "NGC4698" and module == "ewha":
        tags.append("damaged and intact continuum")
    if run.cube == PAIR["cube"]:
        tags.append("one shared map grid")
    if run.cube == "NGC4501":
        tags.append("memory, runtime and restart")
    return tags


def link_catalogue(row, origin, evidence):
    """An integrated link can never change a spatial gate."""
    lane = row[origin]
    matches = evidence["product_sha256"] == lane.get("sha256") and not evidence.get("changed_inputs")
    if origin == "native":
        matches = matches and (lane.get("build"), lane.get("manifest_sha256")) == (
            evidence["build"], evidence["manifest_sha256"])
    row["integrated"][origin] = dict(evidence, matched=matches)


def collect(root, project, as_of, *, progress=None):
    work = root / "work"
    files = Files()
    for name in ("matrix_inputs", "matrix_evidence", "matrix_products", "run_matrix"):
        files.sha(CHECKOUT / "scripts" / (name + ".py"))
    for name in ("products.yaml", "legacy_hdus.csv", "integrated.yaml", "integrated_tables.yaml"):
        files.sha(CHECKOUT / "schemas" / name)
    for path in sorted((CHECKOUT / "src/sigmango").rglob("[!.]*.py")):
        files.sha(path)
    records, problems = load_records(work, files)
    candidates, omitted = scan_builds(work, files)
    roots = dict(survey=project, reference=root / "references/further")
    roster, _ = survey_catalogue.properties(project)
    inventory, exclusions = discover(dict(**roots, ngist=root / "ngist"), roster)
    for cube in sorted({run.cube for run, _, _ in candidates}):
        inventory.setdefault(cube, []).append("spatial manifest")
    links, catalogue = {}, {}
    if P6 in records:
        if progress:
            progress("Checking D10 tables, manifests and archive input hashes")
        try:
            links, catalogue = integrated(work, project, files, records[P6]["report"])
        except (*ERRORS, AssertionError) as error:
            problems[P6] = str(error)
    rows = []
    for run, module in combinations(inventory):
        if progress and (not rows or run.cube != rows[-1]["cube"]):
            progress(f"Checking {run.cube}")
        archive = archive_row(run, module, roots, files)
        plans = native_inputs(root, project, run, module)
        row = dict(cube=run.cube, band=run.band, variant=run.variant, module=module,
                   cases=cases(run, module), inherited=archive, integrated={})
        for name, profile in (("conversion", ARCHIVE), ("native", FRESH)):
            row[name] = product_row(root, project, run, module, profile, archive,
                                    candidates.get((run, module, profile), []), files, records, plans)
        for origin in ("inherited", "native"):
            evidence = links.pop((run, module, origin), None)
            if evidence:
                link_catalogue(row, origin, evidence)
        if module == "stellar" and run.variant == "regular" and run.band == "7000":
            log = catalogue.get("regular_log_mass", {}).get(run.cube)
            if log:
                row["regular_log"] = log
        rows.append(row)
    if links:
        raise ValueError("Unresolved catalogue keys")
    document = dict(profile=PROFILE, as_of=as_of, workspace=str(root), project=str(project),
                    inventory=inventory, exclusions=exclusions, omitted_manifests=omitted,
                    synthetic={k: dict(state="untested", references=v) for k, v in SYNTHETIC.items()},
                    receipts={k: RECEIPTS[k] for k in records}, evidence_issues=problems,
                    catalogue=catalogue, rows=rows, files=files.finish())
    document["summary"] = summarize(document)
    return document


def summarize(doc):
    rows = doc["rows"]
    expected = {(r.cube, r.band, r.variant, m) for r, m in combinations(doc["inventory"])}
    actual = [tuple(row[k] for k in KEY) for row in rows]
    if (not actual or len(actual) != len(set(actual)) or set(actual) != expected
            or set(doc["inventory"]) & PAIR["members"].keys()):
        raise ValueError("Missing, duplicate, unsupported or split spatial row")
    gates, links, models = {}, Counter(), Counter()
    for origin in ORIGINS:
        gates[origin] = {axis: dict(Counter(r[origin][axis]["state"] for r in rows)) for axis in AXES}
    for row in rows:
        for origin, link in row["integrated"].items():
            if not link["matched"]:
                links["unmatched"] += 1
                continue
            links[origin] += 1
            for m in link["models"]:
                models["apertures"] += 1
                for k in ("pyqz_recovered", "pyqz_off_grid", "open_lower_pressure", "jy22_fit_failed"):
                    models[k] += int(m[k])
    return dict(cubes=len(doc["inventory"]), rows=len(rows), gates=gates, links=dict(links),
                integrated_models=dict(models))


def csv_text(doc):
    stream = io.StringIO()
    fields = [*KEY, "cases", "inherited_sources"]
    for origin in ORIGINS:
        if origin != "inherited":
            fields.append(origin + "_build")
        fields.extend(origin + "_" + key for key in (*AXES, "methods", "reasons"))
    fields.extend(("native_same_sources", "inherited_D10", "native_D10", "regular_mass_log"))
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for row in doc["rows"]:
        flat = {k: row[k] for k in KEY}
        flat["cases"] = " | ".join(row["cases"])
        flat["inherited_sources"] = " ".join(sorted(row["inherited"].get("copies", {})))
        flat["native_same_sources"] = row["native"].get("same_sources", "")
        for origin in ORIGINS:
            lane = row[origin]
            prefix = origin + "_"
            if origin != "inherited":
                flat[prefix + "build"] = lane.get("build", "")
            for key in AXES:
                flat[prefix + key] = lane[key]["state"]
            methods = lane.get("coverage", {}).get("methods", {})
            flat[prefix + "methods"] = " ".join(sorted(k for k, missing in methods.items() if not missing))
            flat[prefix + "reasons"] = " | ".join(dict.fromkeys(lane[k]["reason"] for k in AXES))
        for origin, link in row["integrated"].items():
            flat[origin + "_D10"] = link["alias"] + (" " + link["role"] if link["matched"] else " unmatched")
        flat["regular_mass_log"] = row.get("regular_log", {}).get("path", "")
        writer.writerow(flat)
    return stream.getvalue()


def summary_text(doc):
    summary = doc["summary"]
    lines = [f"# Local spatial validation · {doc['as_of']}", "",
             f"{summary['cubes']} cubes give {summary['rows']} supported run and module combinations.",
             "Each column below uses all combinations as its denominator. Read the three origins independently.",
             "", "| Check | Inherited FITS | Archive conversion | Native build |", "| --- | --- | --- | --- |"]
    for axis in AXES:
        counts = [summary["gates"][origin][axis] for origin in ORIGINS]
        cells = [", ".join(f"{n} {state}" for state, n in sorted(c.items())) for c in counts]
        lines.append("| " + " | ".join([axis.capitalize(), *cells]) + " |")
    lines.extend(["", "## Selected spatial builds", "",
                  "Numerical checks compare conversions with the archive and native maps with pinned calculation controls.",
                  "Empty comparisons give no evidence for finite values. The last column counts fields that differ",
                  "from the historical archive across all comparisons, including the separate R-based EW check.",
                  "Check native_same_sources before applying an earlier result to the current code.",
                  "", "| Cube | Band | Fit | Module | Origin | Build | Numerical | Empty | Archive differences |",
                  "| --- | --- | --- | --- | --- | --- | --- | ---: | ---: |"])
    for row in doc["rows"]:
        for origin in ("conversion", "native"):
            lane = row[origin]
            if "build" not in lane:
                continue
            control = lane.get("control", {})
            groups = control.get("checks", {"storage": lane.get("checks", {})})
            empty = sum(len(v.get("empty", [])) for v in groups.values())
            residuals = control.get("archive_comparison", lane.get("checks", {}))
            differences = (f"{len(residuals['differences'])}/{sum(residuals['counts'].values())}"
                           if residuals else "—")
            cells = [*(row[k] for k in KEY), origin, lane["build"], lane["numerical"]["state"],
                     str(empty) if any(groups.values()) else "—", str(differences)]
            lines.append("| " + " | ".join(cells) + " |")
    lines.extend(["", "## Integrated evidence", "",
                  "D10 links refer to integrated calculations or EW provenance. They cannot pass a spatial check.",
                  "Component labels apply only to integrated NGC4567 and NGC4568 apertures on the shared grid.",
                  "HII and SF selections overlap. Repeated-bin covariance remains unknown.", ""])
    for k, v in sorted(summary["links"].items()):
        lines.append(f"- {v} {k} module links")
    labels = dict(apertures="integrated model apertures", pyqz_recovered="pyqz recoveries",
                  pyqz_off_grid="off-grid pyqz centres", open_lower_pressure="open lower pressure bounds",
                  jy22_fit_failed="failed JY22 χ² checks")
    for key, description in labels.items():
        if key in summary["integrated_models"]:
            lines.append(f"- {summary['integrated_models'][key]} {description}")
    lines.extend(["", "## Scope and exceptions", "",
                  "The matrix covers local inputs and saved builds. Deployment and scientific approval remain open.",
                  "Use matrix.csv for the run list and report.json for evidence, missing paths and method exclusions.", ""])
    for name, issue in sorted(doc["evidence_issues"].items()):
        lines.append(f"- {name} — {issue}")
    for row in doc["rows"]:
        for origin in ORIGINS:
            for axis in AXES:
                item = row[origin][axis]
                if item["state"] in ("invalid", "fail", "partial"):
                    lines.append("- " + " ".join(row[k] for k in KEY) + f" {origin} {axis} — {item['reason']}")
    return "\n".join(lines).rstrip() + "\n"


def check_destination(root, project, target):
    target = checked_directory(target)
    if (target.exists() or overlaps(project, target) or overlaps(CHECKOUT, target)
            or (overlaps(root, target) and target.parent != root / "work")):
        raise ValueError(f"Choose an unused private report directory outside protected trees {target}")
    return target


def save(doc, target):
    """Reserve a new report ID. A partial write has no completion receipt."""
    if summarize(doc) != doc["summary"]:
        raise ValueError("Inconsistent matrix totals")
    target.mkdir(mode=0o700, exist_ok=False)
    for name, content in zip(PRODUCTS, (csv_text(doc), json.dumps(doc, indent=2, sort_keys=True,
                                      allow_nan=False) + "\n", summary_text(doc)), strict=True):
        with (target / name).open("x", encoding="utf8") as stream:
            stream.write(content)
    with (target / "SHA256SUMS").open("x") as stream:
        for name in PRODUCTS:
            stream.write(f"{digest(target / name)}  {name}\n")
    return verify(target)


def verify(target):
    expected = [f"{digest(require_file(target / name))}  {name}" for name in PRODUCTS]
    if require_file(target / "SHA256SUMS").read_text().splitlines() != expected:
        raise ValueError("Matrix receipt mismatch")
    doc = json.loads((target / "report.json").read_text(encoding="utf8"))
    if (doc["profile"] != PROFILE or doc["summary"] != summarize(doc)
            or (target / "matrix.csv").read_text(encoding="utf8") != csv_text(doc)
            or (target / "summary.md").read_text(encoding="utf8") != summary_text(doc)):
        raise ValueError("Inconsistent private report")
    return doc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path)
    parser.add_argument("--project", type=Path, default=CHECKOUT.parent)
    parser.add_argument("--as-of", type=date.fromisoformat, default=date.today())
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        doc = verify(args.verify)
    else:
        if not args.workspace:
            parser.error("--output requires --workspace")
        root, project = (p.resolve(strict=True) for p in (args.workspace, args.project))
        target = check_destination(root, project, args.output)
        doc = collect(root, project, args.as_of.isoformat(), progress=lambda msg: print(msg, flush=True))
        save(doc, target)
    print(json.dumps(doc["summary"], indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
