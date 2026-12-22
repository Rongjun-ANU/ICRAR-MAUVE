"""Execute one validated plan without reading any earlier derived product."""

from dataclasses import asdict, replace
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import astropy
import numpy as np

from . import __version__
from .config import GasSettings, StellarSettings, read_inclination
from .io.development import development_layout
from .io.fresh import (GAS_ALIASES, GAS_INTERNAL_FIELDS, GAS_REDDENING_NAMES, PROFILE,
                       corrected_line_pairs, write_product)
from .io.inputs import PACKAGE, read_config, require_file
from .io.provenance import digest
from .io.schema import load_schema, SCHEMA_PATH
from .nebular.lines import spatial_bins


def sources():
    files = {"schemas/products.yaml": digest(SCHEMA_PATH)}
    for path in PACKAGE.rglob("*.py"):
        if not path.name.startswith(".") and path != PACKAGE / "synthetic_run.py":
            files["src/sigmango/" + path.relative_to(PACKAGE).as_posix()] = digest(path)
    return files


def _identity(path):
    stat = require_file(path).stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _inputs(inputs):
    """Include every individual template in the immutable input inventory."""
    result = {}
    for key, path in inputs.items():
        if key == "templates":
            from .stellar.templates import library_files
            result[key] = {p.name: _identity(p) for p in library_files(path)}
        else:
            result[key] = _identity(path)
    return result


def _gas_layout(layout):
    """Add native diagnostics without extending the archive conversion schema."""
    from .metallicity.curti20 import METHODS
    from .metallicity.direct_method import SOLVER_FLAGS
    from .regions import BPT_CODES

    counts = ["COMBINED_C20_NMETHOD", *(f"C20_{name}_NROOT" for name in METHODS)]
    extra = {f"C20_{name}_WEIGHT": dict(unit="1", physical_unit="1", scale="linear", dtype="float64")
             for name in METHODS}
    for key in ("COMBINED_C20_FORMAL_ERR", "COMBINED_C20_SCATTER"):
        extra[key] = dict(unit="dex", physical_unit="dex", scale="log10 error", dtype="float64")
    counters = {k: dict(unit="1", physical_unit="1", scale="count", dtype="int16") for k in counts}
    codes = {k: dict(unit="1", physical_unit="1", scale="bitmask" if k in SOLVER_FLAGS else "code",
                     dtype="int16") for k in (*BPT_CODES, "PG16_LOG_INF", *SOLVER_FLAGS)}
    flags = {k + "_FLAG": dict(unit="1", physical_unit="1", scale="code", dtype="float32")
             for k in layout.coverage.lines}

    def native_quality(keys):
        for key in keys:
            if key not in GAS_INTERNAL_FIELDS:
                yield GAS_ALIASES.get(key, key)
            if key == "SF":
                yield "SFR_UPPER"

    # Keep older BPT and C20 specifications in additions to validate saved products.
    quality = tuple(native_quality((*layout.quality, *flags, *counts, *codes)))
    masks = tuple(native_quality(layout.masks))
    # The archive has separate flux and error blocks after the reddening pair.
    # Reorder only those two blocks, leaving the archive dictionary intact.
    pairs = corrected_line_pairs(layout.coverage.lines)
    end = len(GAS_REDDENING_NAMES) + len(pairs)
    if (layout.measurements[:2] != tuple(GAS_REDDENING_NAMES)
            or set(layout.measurements[2:end]) != set(pairs)):
        raise ValueError("Unexpected archive reddening or corrected line inventory")
    measurements = (*GAS_REDDENING_NAMES.values(), *pairs,
                    *(k for k in (*layout.measurements[end:], *extra) if k not in GAS_INTERNAL_FIELDS))
    sources = {GAS_REDDENING_NAMES.get(k, k): v for k, v in layout.sources.items()}
    targets = {k: GAS_REDDENING_NAMES.get(v, v) for k, v in layout.targets.items()}
    return replace(layout, quality=quality, masks=masks, measurements=measurements,
                   sources=sources, targets=targets,
                   additions={**layout.additions, **extra, **flags, **counters, **codes})


def execute(plan, *, progress=None):
    run, inputs = plan.run, plan.inputs
    identities = _inputs(inputs)
    files = {k: dict(name=p.name, sha256=digest(p)) for k, p in inputs.items() if k != "templates"}
    sections = tuple(s for s, role in (("GAS", "gas_bin"), ("CONT", "continuum")) if role in inputs)
    config, sha = read_config(inputs["config"], run, sections)
    if sha != files["config"]["sha256"] or any(
            files[k]["sha256"] != expected for k, expected in plan.config_hashes.items()):
        raise ValueError("CONFIG changed after planning")
    schema = load_schema()
    bins, grid = spatial_bins(inputs["spatial_binning"])
    settings = {}
    runtime = dict(sigmango=__version__, python=sys.version.split()[0],
                   numpy=np.__version__, astropy=astropy.__version__)
    if "stellar" in plan.modules:
        from .stellar.templates import manifest as template_manifest

        files["templates"] = template_manifest(inputs["templates"])
        stellar = StellarSettings(inclination_deg=read_inclination(inputs["inclination"], run.cube))
        settings["stellar"] = asdict(stellar)
        runtime.update({name: version(name) for name in ("scipy", "ppxf", "speclite")})
    if "gas" in plan.modules:
        gas = GasSettings(inclination_deg=read_inclination(inputs["inclination"], run.cube))
        settings["gas"] = asdict(gas)
        runtime.update({name: version(name) for name in
                        ("scipy", "pyqz", "NebulaBayes", "contourpy", "statsmodels")})
    if "ewha" in plan.modules:
        from .ew import compute_ew, REFERENCE_VAC_A, WINDOW_VAC_A
        settings["ewha"] = dict(legacy_r=False, rest_vacuum_a=list(WINDOW_VAC_A), reference_a=REFERENCE_VAC_A)
    record = dict(run=asdict(run), build=plan.build, inputs=files, schema=schema.version,
                  created_utc=datetime.now(timezone.utc).isoformat(), settings=settings,
                  sources=sources(), runtime=runtime)
    destination = plan.manifest.parent
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".fresh-", dir=destination.parent) as tmp:
        stage = Path(tmp)
        products = {}
        for family in plan.modules:
            coverage = None
            if family == "stellar":
                from .stellar.mass import compute_stellar
                images, metadata = compute_stellar(inputs, config, bins, grid, stellar)
            elif family == "gas":
                from .nebular.maps import compute_gas
                images, metadata, coverage = compute_gas(inputs, config, bins, grid, gas, progress=progress)
            elif family == "ewha":
                images, metadata = compute_ew(
                    cube=run.cube, gas_path=inputs["gas_bin"], continuum_path=inputs["continuum"],
                    redshift_path=inputs["redshifts"], bins=bins, grid=grid)
            else:
                raise ValueError(f"Unimplemented module {family}")
            label = run.band + ("_SFH16" if run.variant == "SFH16" else "")
            layout = (schema.native_stellar if family == "stellar" else
                      development_layout(schema, label, family, coverage=coverage))
            if family == "gas":
                layout = _gas_layout(layout)
            path = stage / plan.outputs[family].name
            products[family] = write_product(path, family, images, metadata, grid, layout, record)
            del images

        if sources() != record["sources"] or _inputs(inputs) != identities:
            raise ValueError("Source or input changed during calculation")
        manifest = dict(profile=PROFILE, status="complete", provenance=record, products=products)
        last = stage / plan.manifest.name
        last.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")
        destination.mkdir(mode=0o700, exist_ok=False)
        for info in products.values():
            (stage / info["path"]).rename(destination / info["path"])
        last.rename(plan.manifest)
    return plan.manifest
