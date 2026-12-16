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

import numpy as np

from sigmango import Layout, Run, plan_run
from sigmango.config import StellarSettings, read_inclination
from sigmango.geometry import check_grid
from sigmango.io.development import development_layout
from sigmango.io.fresh import PROFILE, write_product
from sigmango.io.inputs import checked_directory, read_config
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.nebular.lines import spatial_bins
from sigmango.pipeline import _inputs, _stellar_layout, sources
from sigmango.stellar import mass, photometry, templates
from sigmango.surveys.mauve import PHANGS_NATIVE, SFH_DEGREES

from .inventory import transfer_records
from .matrix_inputs import label


def project(path, grid, shape, settings):
    """Use the same projection and support cut as compute_photometry before any bin averaging."""
    meta = dict(filter=settings.filter, effective_um=settings.effective_um, has_stat=False,
                stat_status="missing", stat_bunit="", assumed_units=[], total_flux_unit="erg s-1 cm-2 Hz-1",
                data_unit="1e-20 erg s-1 cm-2 Angstrom-1", stat_unit="1e-40 erg2 s-2 cm-4 Angstrom-2",
                min_filter_support_fraction=photometry._MIN_SUPPORT, row_block_size=settings.row_block_size,
                variance_model="independent spectral samples and spaxels",
                scatter_fallback="sample standard error, zero for a singleton")
    arrays = photometry._photometry(path, grid, shape, settings.row_block_size, meta)
    return arrays, meta


def calculate(plan, bins, grid, settings, shared):
    """Apply the native fit-specific calculations. The observation is shared, the bins need not match."""
    paths = plan.inputs
    config, _ = read_config(paths["config"], plan.run)
    ml, preparation = mass.mass_to_light(paths, config, bins)
    ebv, err, error_source = mass.read_attenuation(paths["sfh_maps"], bins.shape, grid)
    arrays, calibration = shared
    calibration = calibration.copy()
    phot = photometry._bin_photometry(bins, *arrays, calibration)
    images, meta = mass.calculate_mass(phot, ml, ebv, err, grid, settings)
    total = calibration["total_flux_uncorrected"]
    meta["integrated"].update(
        magnitude_r_uncorrected=float(-2.5 * np.log10(total / photometry._F0)) if total > 0 else None,
        photometry_spaxels=int(phot["PHOT_VALID"].sum()),
        mass_bins=int(np.unique(bins[images["STELLAR_MASS_VALID"]]).size))
    meta.update(photometry=calibration, templates=preparation, ebv_error_source=error_source,
                spatial_bin_source="spatial_binning.BINID", spatial_file=paths["spatial_binning"].name,
                ebv_file=paths["sfh_maps"].name)
    return images, meta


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
    runtime = dict(python=platform.python_version(), **{k: version(k) for k in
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
        layout = _stellar_layout(development_layout(schema, label(run), "stellar"))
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
