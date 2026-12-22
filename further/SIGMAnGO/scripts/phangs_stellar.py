"""Build the three P7 PHANGS stellar cases from a single native Bessell-R projection."""

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import platform
from tempfile import TemporaryDirectory
import time

from sigmango import Layout, Run, __version__, plan_run
from sigmango.config import StellarSettings, read_inclination
from sigmango.geometry import check_grid
from sigmango.io.fresh import PROFILE, write_product
from sigmango.io.inputs import checked_directory, read_config
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.nebular.lines import spatial_bins
from sigmango.pipeline import _inputs, sources
from sigmango.stellar import mass, photometry, templates
from sigmango.surveys.mauve import PHANGS_NATIVE, SFH_DEGREES

from .inventory import transfer_records
from .matrix_inputs import label


def project(path, grid, shape, settings):
    """Use the same projection and support cut as compute_photometry before any bin averaging."""
    return photometry.project_cube(path, grid, shape, settings.row_block_size)


def calculate(plan, bins, grid, settings, shared):
    """Use the same stellar calculation as the standalone builder."""
    config, _ = read_config(plan.inputs["config"], plan.run)
    return mass.compute_stellar(plan.inputs, config, bins, grid, settings, projection=shared)


def shared_source(root, plans, transfer):
    rows, hashes = transfer_records(transfer)
    path, = {p.inputs["observed_cube"] for p in plans}
    row = rows[path.relative_to(root)]
    info = path.stat()
    if (row["role"] != "observed" or row["sha256"] != row["readback"]
            or info.st_size != row["bytes"] or info.st_mtime_ns != row["mtime_ns"]
            or row["local"] != str(path)):
        raise ValueError("Review changed observation or transfer receipt before reuse")
    return path, row["sha256"], hashes


def build(root, cube, build_id, transfer):
    start = time.monotonic()
    plans = [plan_run(Layout.from_workspace(Run(cube, *key), root), build_id, ["stellar"])
             for key in sorted(SFH_DEGREES)]
    for plan in plans:
        if not plan.ready:
            raise ValueError(f"Blocked stellar plan {plan.issues}")
    before = [_inputs(plan.inputs) for plan in plans]
    path, observation_sha, hashes = shared_source(root, plans, transfer)
    settings = StellarSettings(inclination_deg=read_inclination(plans[0].inputs["inclination"], cube))
    schema = load_schema()
    source = sources()
    driver = digest(Path(__file__))
    runtime = dict(sigmango=__version__, python=platform.python_version(), **{k: version(k) for k in
                   ("numpy", "astropy", "scipy", "ppxf", "speclite")})
    first, sky = spatial_bins(plans[0].inputs["spatial_binning"])
    print(f"Projecting {path.name} once for {len(plans)} stellar fits", flush=True)
    shared = project(path, sky, first.shape, settings)
    print(f"Projection complete after {time.monotonic() - start:.1f} s", flush=True)
    cache = {path: dict(name=path.name, sha256=observation_sha)}
    for plan, initial in zip(plans, before, strict=True):
        inputs, run = plan.inputs, plan.run
        if initial != _inputs(inputs):
            raise ValueError("Changed stellar input during projection")
        bins, grid = spatial_bins(inputs["spatial_binning"])
        check_grid(grid, sky)
        if bins.shape != first.shape:
            raise ValueError("Different stellar grid shape")
        for role, file in inputs.items():
            if file not in cache:
                cache[file] = (templates.manifest(file) if role == "templates"
                               else dict(name=file.name, sha256=digest(file)))
        files = {k: cache[p] for k, p in inputs.items()}
        if any(files[k]["sha256"] != v for k, v in plan.config_hashes.items()):
            raise ValueError("Stellar CONFIG changed after planning")
        record = dict(run=asdict(run), build=plan.build, inputs=files, schema=schema.version,
                      created_utc=datetime.now(timezone.utc).isoformat(), settings=dict(stellar=asdict(settings)),
                      sources=source, runtime=runtime, shared_projection=dict(driver="scripts/phangs_stellar.py",
                      driver_sha256=driver, transfer=transfer.name, receipts=hashes))
        images, meta = calculate(plan, bins, grid, settings, shared)
        layout = schema.native_stellar
        dest = plan.manifest.parent
        dest.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".fresh-", dir=dest.parent) as folder:
            target = Path(folder) / plan.outputs["stellar"].name
            info = write_product(target, "stellar", images, meta, grid, layout, record)
            del images
            if initial != _inputs(inputs) or source != sources() or digest(Path(__file__)) != driver:
                raise ValueError("Stellar inputs or calculation changed")
            manifest = dict(profile=PROFILE, status="complete", provenance=record, products=dict(stellar=info))
            last = Path(folder) / plan.manifest.name
            last.write_text(json.dumps(manifest, sort_keys=True, indent=2, allow_nan=False) + "\n")
            dest.mkdir(mode=0o700, exist_ok=False)
            target.rename(dest / target.name)
            last.rename(plan.manifest)
        print(f"{label(run)} after {time.monotonic()-start:.1f} s    {plan.manifest}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--cube", required=True, choices=sorted(PHANGS_NATIVE))
    parser.add_argument("--transfer", required=True, type=Path)
    parser.add_argument("--build", required=True)
    args = parser.parse_args()
    build(checked_directory(args.workspace), args.cube, args.build, checked_directory(args.transfer))
