"""Round-trip a spatial model through the fresh gas layout and both regional selections."""

import json

import numpy as np
from astropy.io import fits

from sigmango import Layout, Run, read_fresh
from sigmango.io.development import development_layout
from sigmango.io.fresh import GAS_INTERNAL_FIELDS, PROFILE, write_product
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.models.inputs import NOT_EVALUATED
from sigmango.pipeline import _gas_layout, sources

from .check_model_compatibility import BASELINE, MODELS_SHA256
from .check_model_inputs import exact
from .compare_products import compare_image
from .model_control import driver


def trial_product(root, band, scratch, layers, maps, *, method, recipe, gate, flags):
    """Keep pre-existing products read-only and verify all checksums, positions and units."""
    run = Run("IC3392", band)
    path = Layout.from_workspace(run, root).build_dir(BASELINE) / "manifest.json"
    receipt = root / "work" / BASELINE / "models.json"
    if (digest(receipt) != MODELS_SHA256 or
            digest(path) != json.loads(receipt.read_text())["by_band"][band]["products"]["manifest"]):
        raise ValueError("Unexpected IC3392 baseline")
    gas = read_fresh(path, "gas")
    for mask in ("HII", "SF", gate):
        exact(mask, gas.masks[mask], layers[mask])
    if maps.keys() & gas.images.keys():
        raise ValueError("Duplicate gas quantity")
    layout = _gas_layout(development_layout(load_schema(), band, "gas"))
    record = dict(gas.provenance, build=method + "-roundtrip", sources=sources(), base_manifest=digest(path))
    metadata = {**gas.metadata, method: recipe}
    output = scratch / f"{run.run_id}_gas.fits"
    info = write_product(output, "gas", {**gas.images, **maps}, metadata, gas.grid, layout, record)
    manifest = scratch / "manifest.json"
    with manifest.open("x") as stream:
        json.dump(dict(profile=PROFILE, status="complete", provenance=record, products={"gas": info}),
                  stream, allow_nan=False)
    reopened = read_fresh(manifest, "gas")
    for name, data in gas.images.items():
        internal = name in GAS_INTERNAL_FIELDS and name not in reopened.images
        exact(name, data, layers[name] if internal else reopened.images[name])
    quality = [name for name in info["quality"] if name in maps]
    if set(quality) != set(flags):
        raise ValueError(f"Wrong {method} flag placement")
    with fits.open(output, memmap=False) as hdus:
        for name, data in maps.items():
            spec = layout.sources[name][0]
            header = hdus[name].header
            exact(name, data, reopened.images[name])
            if (header["BUNIT"] != spec.unit or header["SCALE"] != spec.scale
                    or header["PHYSUNIT"] != spec.physical_unit
                    or header["SECTION"] != ("quality" if name in flags else "measurement")):
                raise ValueError(f"Unexpected FITS metadata for {name}")
    trial = dict(previous=len(gas.images), total=len(reopened.images), quality=quality,
                 fields={k: info["order"].index(k)+1 for k in maps})
    return reopened, layout, trial


def views(archive, gas, layout, shared, names, ns, *, gate, legacy_gate, method, lines):
    """Run only after verifying the frozen driver. Compare actual archive precision and special values."""
    context = dict(np=np, NOT_EVALUATED_FLAG=NOT_EVALUATED, MODEL_OUTPUT_MAPS={})
    exec(driver(3767, 3777), context)
    exec(driver(*lines), context)
    full, selected, archived = {}, {}, {}
    eligible = gas.masks[gate]
    for key, name in names.items():
        fill = NOT_EVALUATED if shared[key].dtype.kind == "i" else np.nan
        full[name] = exact(name, np.where(eligible, shared[key], fill), gas.images[name])
    with fits.open(archive) as hdus:
        for region in ("HII", "SF"):
            mask = gas.masks[region]
            exact(region, ns["mask_" + region], mask)
            context["store_" + method + "_region_maps"](region, mask, shared, ns[legacy_gate])
            for name in names.values():
                old = next(field.name for field in layout.sources[name] if field.selection == region)
                data = gas.images[name]
                view = np.where(mask, data, NOT_EVALUATED if data.dtype.kind == "i" else np.nan)
                selected[old] = exact(old, context["MODEL_OUTPUT_MAPS"][old], view)
                check = compare_image(hdus[old].data, view)
                if check["coverage_changes"] or (data.dtype.kind == "i" and check["different"]):
                    raise ValueError(f"Changed support, signed limits or flags in {old}")
                archived[old] = check
    if selected.keys() != context["MODEL_OUTPUT_MAPS"].keys():
        raise ValueError("Missing or extra historical fields")
    return dict(full=full, selected=selected, archive=archived)
