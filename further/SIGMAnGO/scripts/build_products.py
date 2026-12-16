"""Build the IC3392 archive migration in an exclusive private directory."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from sigmango import Layout, Run
from sigmango.io.development import PROFILE
from sigmango.io.inputs import CHECKOUT, checked_directory, read_config
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import load_schema
from sigmango.surveys.mauve import check_name

from .build_schema import migration, read_inventory
from .check_development import prepare_product, write_preview, verify_preview
from .check_views import read_recipe
from .hdu_inventory import inputs


def sources():
    scripts = ("build_products", "check_development", "check_views", "compare_regions",
               "hdu_inventory", "reference_pairs", "reference_support", "inventory", "build_schema")
    modules = ("coverage", "regions", "surveys/mauve", "io/schema", "io/development",
               "io/inputs", "io/provenance")
    paths = ["schemas/products.yaml", *(f"scripts/{k}.py" for k in scripts),
             *(f"src/sigmango/{k}.py" for k in modules)]
    return {p: digest(CHECKOUT / p) for p in paths}


def make_product(root, reference, schema, label, family, stage, provenance):
    band, _, variant = label.partition("_")
    run = Run(reference["cube"], band, variant or "regular")
    relative = Path(run.product_branch, run.folder, f"{run.run_id}_{family}.fits")
    dest = stage / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    src, layout, masks, additions = prepare_product(root, reference, schema, label, family)
    identity = dict(CUBEID=run.cube, RUN=label, PRODUCT=family, BUILD=provenance["build"],
                    SCHEMAV=schema.version, PROVSHA=fingerprint(provenance))
    write_preview(src, dest, layout, masks, additions, identity=identity)
    verify_preview(src, dest, layout, masks, additions)
    count = sum(bool(layout.legacy[k].selection) for k in layout.targets)
    print(f"{label} {family} verified {len(layout.order)} HDUs, {count} views, "
          f"skipped {len(layout.skipped)} unavailable fields", flush=True)
    return dict(path=relative.as_posix(), sha256=digest(dest), bytes=dest.stat().st_size,
                hdus=len(layout.order), quality=len(layout.quality), recovered=count,
                skipped=layout.skipped, coverage=layout.coverage.describe() if layout.coverage else None)


def build(root, inventory, build_id):
    root = Path(root).resolve(strict=True)
    base = checked_directory(root / "work/builds")
    destination = checked_directory(base / check_name(build_id))
    if destination.exists():
        raise FileExistsError(destination)
    schema = load_schema()
    migration(schema, *read_inventory(root, inventory))
    reference = inputs(root, inventory)
    recipe = read_recipe(root, reference)
    cube = reference["cube"]
    if cube != "IC3392" or recipe["record"]["target"] != cube:
        raise ValueError("Expected the IC3392 archive")
    files = {}
    for key, info in reference["files"].items():
        if key.split(".")[1] in {"gas_reference", "mass_reference", "ew_reference",
                                "spatial_binning", "gas_bin", "mask"}:
            files[key] = {k: info[k] for k in ("path", "sha256")}
    for label in sorted({r for r, _ in schema.layouts}):
        band, _, variant = label.partition("_")
        run = Run(cube, band, variant or "regular")
        plan = Layout.from_workspace(run, root)
        path = plan.ngist / run.folder / "CONFIG"
        _, sha = read_config(path, run)
        if sha != recipe["ngist"]["runs"][label]["sha256"]:
            raise ValueError(f"Wrong CONFIG for {label}")
        files[label + ".config"] = dict(path=path.relative_to(root).as_posix(), sha256=sha)
    provenance = dict(cube=cube, build=build_id, schema=schema.version, inventory=inventory,
                      created_utc=datetime.now(timezone.utc).isoformat(), source_files=sources(),
                      inventory_sha256=reference["inventory_sha256"], inputs=files,
                      pairings_sha256=reference["pairings_sha256"], recipe_sha256=fingerprint(recipe))
    base.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=base, prefix=".archive-") as folder:
        stage = Path(folder)
        products = {f"{r}.{f}": make_product(root, reference, schema, r, f, stage, provenance)
                    for r, f in schema.layouts}
        if sources() != provenance["source_files"] or any(
                digest(root / item["path"]) != item["sha256"] for item in files.values()):
            raise ValueError("Source or input changed during the build")
        manifest = dict(profile=PROFILE, status="complete", provenance=provenance, products=products)
        final = stage / "manifest.json"
        final.write_text(json.dumps(manifest, sort_keys=True, indent=2, allow_nan=False) + "\n")
        # Reserve the ID before moving anything. Readers require the manifest, moved last.
        destination.mkdir(mode=0o700, exist_ok=False)
        for branch in sorted({Path(p["path"]).parts[0] for p in products.values()}):
            (stage / branch).rename(destination / branch)
        final.rename(destination / "manifest.json")
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--build", required=True)
    args = parser.parse_args()
    print(build(args.workspace, args.inventory, args.build))


if __name__ == "__main__":
    main()
