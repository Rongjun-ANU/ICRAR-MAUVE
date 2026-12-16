"""Trace reviewed P4 consumers against the verified IC3392 HDUs and their originals."""

import argparse
import ast
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import yaml
from astropy.io import fits

from .consumer_rules import EXTERNAL, LINES, LOOKUPS, NOTEBOOKS, RESOURCES, rules_for
from .inventory import digest, write_csv
from .reference_pairs import verified_file


def notebook_cells(path, expected):
    """Pin just the code and its 1-based positions. Never use stored outputs as evidence."""
    cells = {i: "".join(c["source"]) for i, c in enumerate(json.loads(path.read_text())["cells"], 1)
             if c["cell_type"] == "code"}
    encoded = json.dumps({str(i): s for i, s in cells.items()}, sort_keys=True).encode()
    if hashlib.sha256(encoded).hexdigest() != expected:
        raise ValueError(f"Notebook changed, review the reader sites before updating the pin: {path}")
    return cells


class Catalogue:
    def __init__(self, rows, headers, columns):
        self.files = defaultdict(list)
        self.headers = headers
        self.columns = {(c["file_id"], int(c["index"]), c["column"]) for c in columns}
        for row in rows:
            self.files[row["file_id"]].append(row)

    @lru_cache(maxsize=256)
    def header(self, file, index):
        return fits.Header.fromstring(self.headers[file][index])

    def find(self, file, name):
        rows = self.files.get(file, [])
        if name.startswith("#"):
            matches = [r for r in rows if int(r["index"]) == int(name[1:])]
        elif name == "3D":
            matches = [r for r in rows if int(r["naxis"]) == 3][:1]
        else:
            matches = [r for r in rows if r["extname"].upper() == name.upper()]
        if len(matches) > 1:
            raise ValueError(f"ambiguous unversioned HDU {file} {name}")
        return matches[0] if matches else None

    def resolve(self, file, selector, access="image", key="", fallback=""):
        for name in selector.split("|"):
            row = self.find(file, name)
            if row:
                break
        if not row:
            if fallback:
                return dict(index=None, extname="", value=fallback, status="default")
            raise ValueError(f"Required field absent in {file}: {selector}")
        index = int(row["index"])
        result = dict(index=index, extname=row["extname"], value="", status="resolved")
        if access == "column" and (file, index, key) not in self.columns:
            raise ValueError(f"Missing column {file} {name} {key}")
        if access == "image" and (row["kind"] == "BINTABLE" or not row["data_sha256"]):
            raise ValueError(f"Expected an image at {file} {name}")
        if access == "card":
            header = self.header(file, index)
            match = next((k for k in key.split("|") if k in header), None)
            if match:
                result.update(value=header[match], actual_key=match)
            elif fallback:
                result.update(value=fallback, status="default")
            else:
                raise ValueError(f"Missing card {file} {name} {key}")
        if access == "wcs":
            if not row["wcs_sha256"]:
                raise ValueError(f"Missing WCS {file} {name}")
            result["value"] = row["wcs_sha256"]
        return result

    def origin(self, row):
        """Check payloads against the same-run original, never a matching basename alone."""
        branch, role = row["file_id"].split(".")
        if role not in ("gas_reference", "mass_reference"):
            return "", "derived" if role == "ew_reference" else "input"
        raw = "gas_bin" if role == "gas_reference" else "spatial_binning"
        parent = branch.split("_")[0] + "." + raw
        if int(row["index"]) == 0:
            return parent, "augmented_header"
        source = self.find(parent, row["extname"])
        if not source:
            # Missing original is a risk only for a member of the inherited block.
            if role == "gas_reference":
                marker = self.find(row["file_id"], "GAS_E_BV_BD")
            else:
                marker = self.find(row["file_id"], "FLUX_R_CORR")
            if marker and int(row["index"]) >= int(marker["index"]):
                return "", "derived"
            return parent, "copy_only"
        attrs = ("data_sha256", "bitpix", "shape", "bscale", "bzero", "blank")
        equal = bool(row["data_sha256"]) and all(source[k] == row[k] for k in attrs)
        return parent, "identical" if equal else "different"

    def dependencies(self):
        lines = {}
        for run in ("7000", "8900"):
            file = run + ".gas_bin"
            names = {r["extname"].upper() for r in self.files[file]}
            lines[run] = sorted(k[:-5] for k in names if k.endswith("_FLUX") and k+"_ERR" in names)
            if not set(LINES).issubset(lines[run]):
                raise ValueError(f"Missing a required gas pair in {file}")
        for rule in rules_for(lines):
            file = rule["file_id"]
            selectors = [rule["selector"]]
            if selectors == ["*"]:
                selectors = [f"#{r['index']}" for r in self.files[file]]
            for name in selectors:
                read = self.resolve(file, name, rule["access"], rule["key"], rule["fallback"])
                yield dict(rule, actual_key=rule["key"], resolved_selector=name) | read


def trace_hdus(catalog, reference):
    uses = defaultdict(list)
    edges = list(catalog.dependencies())
    for edge in edges:
        file, i = edge["file_id"], edge["index"]
        edge.update(path=reference["files"][file]["path"], origin="", upstream_file="", upstream_index="")
        if i is not None:
            uses[file, i].append(edge)
    fields = []
    for file, rows in catalog.files.items():
        for row in rows:
            i = int(row["index"])
            parent, origin = catalog.origin(row)
            src = catalog.find(parent, row["extname"]) if parent and i else None
            upstream = src["index"] if src else ""
            here = uses[file, i]
            for edge in here:
                edge.update(origin=origin, upstream_file=parent, upstream_index=upstream)
            readers = sorted({e["consumer"] for e in here if e["access"] != "copy"})
            fields.append(dict(file_id=file, index=i, extname=row["extname"], extver=row["extver"],
                               origin=origin, upstream_file=parent, upstream_index=upstream,
                               readers=readers, reads=sorted({e["access"] for e in here}),
                               same_wcs=(row["wcs_sha256"] == src["wcs_sha256"]) if src else "",
                               same_unit=(row["bunit"] == src["bunit"]) if src else ""))
    return edges, fields


def log_contract(cells):
    """Recover match patterns from literal assignments, without opening any logs."""
    rows = []
    for cell, symbol, directory, field, source, encoding in (
        (2, "LOG_PREFIX", "sfr_logs", "O3N2_M13_total", "SFR+Z.py:7661", "float string"),
        (21, "mass_log_pattern", "mass_logs", "log10_stellar_mass_R", "Mass.py:1857", "3 decimals"),
        (21, "sfr_log_pattern", "sfr_logs", "log10_SFR_with_substitutions", "SFR+Z.py:7622", "2 decimals"),
    ):
        assignments = [n for n in ast.parse(cells[cell]).body if isinstance(n, ast.Assign)
                       and any(isinstance(t, ast.Name) and t.id == symbol for t in n.targets)]
        if len(assignments) != 1 or not isinstance(assignments[0].value, ast.Constant):
            raise ValueError(f"Expected literal assignment to {symbol}")
        node = assignments[0]
        rows.append(dict(consumer="mz", field=field, path=f"v3tk_v7.6.8_7000/{directory}/{{cube}}.log",
                         producer=source, display_precision=encoding, match=node.value.value,
                         declaration=f"{cell}:{node.lineno}", reader="3:1-24" if cell == 2 else "21:9-23",
                         policy="last prefix, return status" if cell == 2 else "last regex, fail missing or nonfinite"))
    return rows


def source_index(legacy, recipe):
    sources, cells, sites = {}, {}, []
    for key, (name, sha) in NOTEBOOKS.items():
        parts = notebook_cells(legacy / name, sha)
        cells[key] = parts
        sources[name] = dict(code_sha256=sha, code_cells=len(parts))
        for i, code in parts.items():
            for node in ast.walk(ast.parse(code)):
                if not isinstance(node, ast.Call):
                    continue
                func = ast.unparse(node.func)
                if func.endswith((".open", ".read_text", ".read_csv", ".getdata", ".read")):
                    sites.append(dict(consumer=key, cell=i, line=node.lineno, call=func))
    for name, expected in recipe["record"]["source_sha256"].items():
        path = Path(__file__).resolve().parents[1] / name
        if path.parent != Path(__file__).resolve().parents[1] or digest(path) != expected:
            raise ValueError(f"Review changed driver {name}")
        sources[name] = dict(sha256=expected)
    return sources, cells, sorted(sites, key=lambda r: (r["consumer"], r["cell"], r["line"]))


def read_trace(workspace, inventory, legacy):
    """Only access source, saved manifests, FITS header strings and schema tables."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", inventory):
        raise ValueError("Invalid inventory ID")
    refs = workspace / "references"
    hdus, pairs = (refs / group / inventory for group in ("hdus", "pairings"))
    summary = json.loads(verified_file(hdus, "summary.json").read_text())
    graph = yaml.safe_load(verified_file(pairs, "pairings.yaml").read_text())
    if (summary["inventory"] != inventory or summary["cube"] != graph["cube"]
            or summary["pairings_sha256"] != digest(pairs / "SHA256SUMS")
            or summary["inventory_sha256"] != graph["records"][f"references/inventory/{inventory}"]):
        raise ValueError("Reference records disagree")
    for file, info in summary["files"].items():
        if any(info[k] != v for k, v in graph["files"][file].items()):
            raise ValueError(f"File mismatch for {file}")
    recipe_path = workspace / graph["recipe"]
    if (recipe_path.parent.parent != refs / "runtime" or recipe_path.name != "legacy_recipe.yaml"
            or digest(recipe_path.parent / "SHA256SUMS") != graph["records"][str(recipe_path.parent.relative_to(workspace))]):
        raise ValueError("Unverified runtime recipe")
    recipe = yaml.safe_load(verified_file(recipe_path.parent, recipe_path.name).read_text())
    sources, cells, sites = source_index(legacy, recipe)

    def table(name):
        with verified_file(hdus, name).open(newline="") as f:
            return list(csv.DictReader(f))

    catalog = Catalogue(table("hdus.csv"), json.loads(verified_file(hdus, "headers.json").read_text()),
                        table("columns.csv"))
    if catalog.files.keys() != summary["files"].keys():
        raise ValueError("Unmatched file IDs")
    for file, rows in catalog.files.items():
        if [int(r["index"]) for r in rows] != list(range(summary["files"][file]["hdus"])):
            raise ValueError(f"HDU sequence mismatch in {file}")
    dependencies, coverage = trace_hdus(catalog, summary)
    for rule in dependencies:
        if rule["consumer"] in cells:
            cell, lines = rule["location"].split(":")
            if int(lines.split("-")[-1]) > len(cells[rule["consumer"]][int(cell)].splitlines()):
                raise ValueError(f"Invalid source range {rule['location']}")
        # Card lookups need key names and default rules only.
        rule.pop("value")
    records = dict(inventory=inventory, cube=summary["cube"], sources=sources,
                   hdus_sha256=digest(hdus / "SHA256SUMS"), pairings_sha256=summary["pairings_sha256"],
                   recipe=graph["recipe"], format_version=1,
                   origin_counts=dict(Counter(r["origin"] for r in coverage)),
                   stages=[{k: pair[k] for k in ("id", "wrapper", "driver", "inputs", "target")}
                           for pair in graph["pairs"]])

    def records_for(keys, values):
        return [dict(zip(keys.split(), row, strict=True)) for row in values]

    tables = dict(dependencies=dependencies, coverage=coverage, notebook_io=sites,
                  path_rules=records_for("consumer location role lookup alternatives condition", LOOKUPS),
                  auxiliary=records_for("consumer location path selector fields condition", EXTERNAL),
                  resources=records_for("source location input fields purpose", RESOURCES),
                  log_fields=log_contract(cells["mz"]))
    return records, tables


def output_directory(workspace, output):
    out = output.resolve()
    if (out.exists() or out.is_relative_to(Path(__file__).resolve().parents[1])
            or (out.is_relative_to(workspace) and not out.is_relative_to(workspace / "references/consumers"))):
        raise ValueError("Choose a new private directory outside the inputs and checkout")
    return out


def write_trace(out, records, tables):
    out.mkdir(parents=True, exist_ok=False)
    (out / "sources.json").write_text(json.dumps(records, indent=2) + "\n")
    paths = [out / "sources.json"]
    for name, rows in tables.items():
        path = out / f"{name}.csv"
        write_csv(path, rows[0].keys(), rows)
        paths.append(path)
    (out / "SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in paths))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--legacy-root", type=Path, required=True)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    out = output_directory(root, args.output)
    records, tables = read_trace(root, args.inventory, args.legacy_root.resolve(strict=True))
    write_trace(out, records, tables)
    print(f"Recorded {len(tables['coverage'])} HDU identities and {len(tables['dependencies'])} accesses")


if __name__ == "__main__":
    main()
