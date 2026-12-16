"""Local entry point for planning or running a single MAUVE build."""

import argparse
import csv
from dataclasses import asdict
import json
import os
from pathlib import Path
import sys

from . import __version__
from .galaxy import Galaxy
from .io.fresh import read_fresh
from .io.inputs import CHECKOUT, Layout, require_file
from .io.provenance import digest
from .models.compatibility import ModelCompatibilityError
from .surveys.mauve import BRANCHES, Run
from .workflow import MODULE_INPUTS, RunPlan, build_run, plan_run


def print_plan(plan: RunPlan) -> None:
    run = plan.run
    print(f"{run.run_id}  {run.band} Å  {run.variant}  build {plan.build}")
    print("File selection " + ("ready" if plan.ready else "blocked"))
    for module, roles in plan.modules.items():
        print(f"  {module} uses {', '.join(roles)}")
    for title, rows in (("Inputs", plan.inputs), ("CONFIG SHA-256", plan.config_hashes),
                        ("Proposed FITS products", plan.outputs), ("Logs", plan.logs),
                        ("Private build", {"manifest": plan.manifest, "cache": plan.cache}),
                        ("Issues", plan.issues)):
        if rows:
            print(title)
            for key, value in rows.items():
                print(f"  {key:<18} {value}")
    for note in plan.notes:
        print(f"  {note}")


def _arguments(cmd, execute):
    cmd.add_argument("cube", help="Base cube ID, e.g. IC3392 or NGC4567_8")
    cmd.add_argument("--band", required=True, choices=BRANCHES)
    cmd.add_argument("--variant", choices=("regular", "SFH16"),
                     help="Explicit fit selection required when calculating stellar mass.")
    cmd.add_argument("--keyword", default="", help="Exact optional nGIST filename keyword")
    cmd.add_argument("--build", required=True, help="Private build identifier")
    cmd.add_argument("--module", action="append", required=execute,
                     choices=MODULE_INPUTS,
                     help="Repeat to select modules explicitly.")
    cmd.add_argument("--workspace", type=Path, default=os.environ.get("SIGMANGO_WORKSPACE"),
                     help="Local root containing ngist/ and cubes/v3tk/ (or SIGMANGO_WORKSPACE)")
    cmd.add_argument("--resources", type=Path, default=os.environ.get("SIGMANGO_RESOURCES", CHECKOUT),
                     help="MAUVE resource root (or SIGMANGO_RESOURCES). Set explicitly after installation.")
    if not execute:
        cmd.add_argument("--json", action="store_true", help="Print the complete plan as JSON")


def check_resources(root, inventory):
    """Compare the local resource tree with an independently trusted P0 inventory."""
    expected = {}
    with require_file(inventory).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            path = Path(row["path"])
            if path.parts[:1] != ("resources",) or row["kind"] == "PyNeb diagnostic":
                continue
            relative = path.relative_to("resources")
            if ".." in relative.parts or relative in expected:
                raise ValueError(f"Unsafe or duplicate resource {relative}")
            expected[relative] = row["sha256"]
    if not expected:
        raise ValueError("No resources in inventory")
    for relative, sha in expected.items():
        if digest(require_file(root / relative)) != sha:
            raise ValueError(f"Resource digest mismatch for {relative}")
    for path in (root / "EMILES_baseFe_safe").glob("[!.]*.fits"):
        if path.relative_to(root) not in expected:
            raise ValueError(f"Unregistered template {path.name}")
    return len(expected)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="sigmango", description="Plan, build and read local SIGMAnGO products.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(required=True, dest="action")
    _arguments(sub.add_parser("plan", help="Check inputs without writing files."), False)
    _arguments(sub.add_parser("build", help="Run a private calculation in work/builds/."), True)
    for name in ("inspect", "validate"):
        cmd = sub.add_parser(name, help=f"{name.capitalize()} one FRESH-1 module including checksums.")
        cmd.add_argument("manifest", type=Path)
        cmd.add_argument("--module", required=True, choices=MODULE_INPUTS)
    check = sub.add_parser("resources", help="Check a full resource tree against a trusted P0 inventory.")
    check.add_argument("inventory", type=Path)
    check.add_argument("--resources", type=Path, required=True)
    export = sub.add_parser("export", help="Export regional ARCHIVE-1 images with native bins.")
    export.add_argument("cube")
    export.add_argument("--workspace", type=Path, default=os.environ.get("SIGMANGO_WORKSPACE"))
    export.add_argument("--build", required=True)
    export.add_argument("--band", required=True, choices=BRANCHES)
    export.add_argument("--variant", required=True, choices=("regular", "SFH16"))
    export.add_argument("--region", required=True)
    export.add_argument("--field", action="append", required=True)
    export.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.action == "resources":
            print(f"Verified {check_resources(args.resources, args.inventory)} resources")
            return 0
        if args.action in ("inspect", "validate"):
            product = read_fresh(args.manifest, args.module)
            record = product.provenance
            result = dict(run=record["run"], build=record["build"], schema=record["schema"],
                          module=args.module, verified=True)
            if args.action == "inspect":
                result["images"] = {k: [v.dtype.name, *v.shape] for k, v in product.images.items()}
            print(json.dumps(result))
            return 0
        if args.workspace is None:
            parser.error("Set SIGMANGO_WORKSPACE or specify --workspace")
        if args.action == "export":
            galaxy = Galaxy(args.cube, band=args.band, stellar_variant=args.variant,
                            workspace=args.workspace, build=args.build)
            print(galaxy.export(args.output, region=args.region, fields=args.field))
            return 0
        if args.action == "build" and "stellar" in args.module and args.variant is None:
            parser.error("Choose --variant regular or --variant SFH16 for stellar mass")
        run = Run(args.cube, args.band, args.variant or "regular", args.keyword)
        layout = Layout.from_workspace(run, args.workspace, args.resources)
        if args.action == "build":
            def progress(method, done, total, bin_id):
                print(f"{run.run_id} {run.band} {method} {done}/{total} bins (BINID {bin_id})",
                      file=sys.stderr, flush=True)

            print(build_run(layout, args.build, args.module, progress=progress))
            return 0
        plan = plan_run(layout, args.build, args.module)
    except (KeyError, ValueError, OSError, ImportError, ModelCompatibilityError) as error:
        parser.error(str(error))
    if args.json:
        print(json.dumps({"ready": plan.ready, **asdict(plan)}, default=str, indent=2))
    else:
        print_plan(plan)
    return 0 if plan.ready else 1
