"""Build, reopen and verify disposable IC3392 FITS files with shared measurements and flags."""

import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
import numpy as np

from sigmango.coverage import LineCoverage
from sigmango.io.development import PROFILE, development_layout, gas_layers, merge_regional
from sigmango.io.inputs import read_config
from sigmango.io.schema import load_schema
from sigmango.regions import BPT_LINES, footprint, surface_density
from sigmango.surveys.mauve import Run

from .build_schema import ROLES, migration, read_inventory
from .check_views import geometry, mismatch, read_recipe
from .compare_regions import verified_reports
from .hdu_inventory import WCS, inputs, read_maps, select
from .inventory import digest
from .reference_support import binned_values


def grid_header(image):
    return fits.Header([card for card in image.header.cards if WCS.fullmatch(card.keyword)])


def primary_header(source, layout):
    header = source[0].header.copy()
    for name in ("EXTNAME", "BUNIT", "DATASUM", "CHECKSUM", "BSCALE", "BZERO", "BLANK"):
        header.pop(name, None)
    header["SIGMTEST"] = (True, "Archive preview, no fresh fits")
    header["PROFILE"] = PROFILE
    header["NQUALITY"] = (len(layout.quality), "Number of quality images before measurements")
    if layout.coverage is not None:
        header["GASMIN"] = (layout.coverage.lower, "GAS.LMIN [Angstrom]")
        header["GASMAX"] = (layout.coverage.upper, "GAS.LMAX [Angstrom]")
        header["NSKIP"] = (len(layout.skipped), "Physical fields omitted for line coverage")
        for method, missing in layout.coverage.describe()["methods"].items():
            if missing:
                header.add_history(f"Skipped {method} due to " + ", ".join(missing))
    return header


def fill_value(field):
    return np.dtype(field.dtype).type(field.fill)


def check_inputs(source, layout, masks, additions):
    old = {h.name.upper(): h for h in source}
    if (len(old) != len(source) or old.keys() != layout.legacy.keys()
            or set(layout.masks) != masks.keys() or additions.keys() != layout.additions.keys()):
        raise ValueError("Missing or duplicate source, mask or additional image")
    grid = old["HA6562_FLUX_CORR"] if masks else source[1]
    for key in layout.targets:
        hdu, field = old[key], layout.legacy[key]
        if (hdu.shape != grid.shape or hdu.data.dtype.name != field.dtype
                or hdu.header.get("BUNIT", "") != field.unit):
            raise ValueError(f"Inconsistent grid, unit or type for {key}")
    for key, data in masks.items():
        if data.dtype != np.bool_ or data.shape != grid.shape or data.ndim != 2:
            raise ValueError(f"Invalid Boolean mask or grid for {key}")
    for key, data in additions.items():
        if data.shape != grid.shape or data.dtype.name != layout.additions[key]["dtype"]:
            raise ValueError(f"Invalid additional measurement {key}")
    return old, grid_header(grid)


def write_preview(src, out, layout, masks, additions, *, identity=None):
    """Store one image per distinct quantity, with selectors and flags first."""
    with fits.open(src, mode="readonly", do_not_scale_image_data=True) as source:
        old, grid = check_inputs(source, layout, masks, additions)
        hdus = [fits.PrimaryHDU(header=primary_header(source, layout))]
        if identity:
            hdus[0].header.update(identity)
        for name in layout.order[1:]:
            if name in masks:
                image = fits.ImageHDU(masks[name].astype(np.uint8), header=grid, name=name)
                image.header["BUNIT"] = "1"
                image.header["MASKTRUE"] = (1, "Satisfies the named selection")
            elif name in additions:
                image = fits.ImageHDU(additions[name], header=grid, name=name)
                image.header["BUNIT"] = layout.additions[name]["unit"]
            else:
                fields = layout.sources[name]
                field = fields[0]
                original = old[field.name.upper()]
                if len(fields) == 2:
                    other = old[fields[1].name.upper()]
                    if grid_header(original) != grid_header(other):
                        raise ValueError(f"Different regional grids for {name}")
                    data = merge_regional(original.data, other.data, masks, fill_value(field))
                    image = fits.ImageHDU(data, header=grid_header(original), name=name)
                    image.header["BUNIT"] = field.unit
                    image.header["SIGMCOV"] = ("HII_OR_SF", "Limited to archived selections")
                    image.header["SIGMFILL"] = (field.fill, "Fill outside archived selections")
                else:
                    header = original.header.copy()
                    for card in ("CHECKSUM", "DATASUM", "EXTNAME"):
                        header.pop(card, None)
                    image = fits.ImageHDU(original.data, header=header, name=name)
            hdus.append(image)
        fd = os.open(out, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        with os.fdopen(fd, "wb") as stream:
            fits.HDUList(hdus).writeto(stream, checksum=True, output_verify="exception")


def verify_preview(src, out, layout, masks, additions):
    """Read back every layer and recover each supported regional image."""
    with (fits.open(src, do_not_scale_image_data=True) as source,
          fits.open(out, do_not_scale_image_data=True) as reopened):
        reopened.verify("exception")
        for image in reopened:
            if image.verify_checksum() != 1 or image.verify_datasum() != 1:
                raise ValueError(f"Failed FITS checksum for {image.name}")
        old, grid = check_inputs(source, layout, masks, additions)
        if (tuple(h.name for h in reopened) != layout.order or reopened[0].data is not None
                or reopened[0].header.get("NQUALITY") != len(layout.quality)):
            raise ValueError("Unexpected development HDU order or primary")
        for name, expected in masks.items():
            image = reopened[name]
            if (image.data.dtype != np.uint8 or not np.array_equal(image.data, expected)
                    or image.header["MASKTRUE"] != 1 or image.header["BUNIT"] != "1"
                    or grid_header(image) != grid):
                raise ValueError(f"Changed mask {name}")
        for name, expected in additions.items():
            image = reopened[name]
            if (mismatch(image.data, expected) or grid_header(image) != grid
                    or image.header["BUNIT"] != layout.additions[name]["unit"]):
                raise ValueError(f"Changed derived image {name}")
        for key, name in layout.targets.items():
            original, image = old[key], reopened[name]
            field = layout.legacy[key]
            if (image.header.get("BUNIT", "") != field.unit
                    or grid_header(image) != grid_header(original)):
                raise ValueError(f"Changed unit or WCS for {name} from {key}")
            data = image.data
            if field.selection:
                # Also verify fills outside the union, which neither regional view can see.
                if field.action != "View":
                    outside = ~(masks["HII"] | masks["SF"])
                    if (image.header.get("SIGMCOV") != "HII_OR_SF"
                            or image.header.get("SIGMFILL") != field.fill
                            or mismatch(data[outside], original.data[outside])):
                        raise ValueError(f"Changed archive coverage or fill for {name}")
                selected = reopened[field.selection].data.astype(bool)
                data = np.where(selected, data, fill_value(field))
            if mismatch(original.data, data):
                raise ValueError(f"Changed {name} while recovering {key}")


def gas_inputs(root, reference, run):
    """Read wavelength limits and native pairs before any line calculations."""
    recipe = read_recipe(root, reference)
    identity = Run(reference["cube"], run)
    folder = root / "ngist" / identity.branch / identity.folder
    config, sha = read_config(folder / "CONFIG", identity, ("GAS",))
    if sha != recipe["ngist"]["runs"][run]["sha256"]:
        raise ValueError(f"Changed GAS configuration in {run}")
    path = root / reference["files"][run + ".gas_bin"]["path"]
    coverage = LineCoverage.from_fits(path, config)
    coverage.require_bpt()
    return coverage, recipe


def replay_gas(root, reference, run):
    """Rebuild independent masks from verified raw and unselected corrected line inputs."""
    coverage, recipe = gas_inputs(root, reference, run)
    roles = ("mass_reference", "mask", "gas_bin", "gas_reference", "spatial_binning")
    reports, _ = verified_reports(root, reference, run, roles)
    arrays = read_maps(root, reference, reports, run)
    for name in list(arrays):
        if name.endswith(("_FLUX", "_FLUX_ERR")):
            line = name.split("_")[0]
            original = arrays.pop(name)
            canonical = "SIII9068" if line == "SIII9069" else line
            if canonical in coverage.lines:
                arrays[canonical + name[len(line):]] = original
    spatial = root / reference["files"][run + ".spatial_binning"]["path"]
    with fits.open(spatial, do_not_scale_image_data=True) as hdus:
        if mismatch(hdus["BINID"].data, arrays["BINID"]):
            raise ValueError(f"Different native spatial bins in {run}")
    gas = reports[run + ".gas_reference"]
    header = fits.Header.fromstring(gas["headers"][0])
    original, evidence, _, _ = select(run, gas, arrays)
    bins, flags = arrays["BINID"], arrays["MASKFILE"]
    keep = footprint(bins, flags)["KEEP"]
    lines = [key.removesuffix("_FLUX") for key in arrays if key.endswith("_FLUX")]
    raw = {line: tuple(binned_values(bins, arrays[line + k], keep)
                       for k in ("_FLUX", "_FLUX_ERR")) for line in lines}
    corrected = {k: (arrays[k + "_FLUX_CORR"], arrays[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    result, ha_input = gas_layers(bins, flags, raw, corrected,
                                  cut=header["CUT_SN"], noise=header["NOISE"])
    if any(evidence["class_disagreements"].values()) or any(
            not np.array_equal(result[k], v) for k, v in original.items()):
        raise ValueError(f"Legacy selection disagreement in {run}")
    for method in ("PYQZ", "NB", "JY22"):
        eligible = result["MODEL_RAW_INPUT_OK" if method == "JY22" else "MODEL_CORR_INPUT_OK"]
        for region in ("HII", "SF"):
            evaluated = arrays[f"{method}_VALID_{region}"] != -99
            if not np.array_equal(eligible & result[region], evaluated):
                raise ValueError(f"Changed {method} {region} evaluation mask in {run}")
    native = reports[run + ".gas_bin"]
    ha, = [r for r in native["hdus"] if r["extname"] == "HA6562_FLUX"]
    geo = geometry(fits.Header.fromstring(native["headers"][ha["index"]]), recipe["geometry"])
    path = root / reference["files"][run + ".gas_reference"]["path"]
    with fits.open(path, do_not_scale_image_data=True) as source:
        density = surface_density(source["HALPHA_SFR_CORR"].data, **geo)
    return result, {"SIGMA_SFR": density, "HA_SFR_INPUT": ha_input}, coverage


def prepare_product(root, reference, schema, run, family):
    info = reference["files"][f"{run}.{ROLES[family]}"]
    src = root / info["path"]
    if family == "gas":
        masks, additions, coverage = replay_gas(root, reference, run)
    else:
        if digest(src) != info["sha256"]:
            raise ValueError(f"Changed {run} {family} source")
        masks, additions, coverage = {}, {}, None
    layout = development_layout(schema, run, family, coverage=coverage)
    return src, layout, masks, additions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--scratch", type=Path, required=True, help="Existing temporary storage directory")
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    scratch = args.scratch.resolve(strict=True)
    if any(scratch.is_relative_to(root / name) for name in ("ngist", "references", "cubes", "products")):
        parser.error("Choose temporary storage outside the data and product trees")
    schema = load_schema()
    migration(schema, *read_inventory(root, args.inventory))
    reference = inputs(root, args.inventory)
    for run, family in schema.layouts:
        src, layout, masks, additions = prepare_product(root, reference, schema, run, family)
        with TemporaryDirectory(dir=scratch, prefix="sigmango-preview-") as folder:
            out = Path(folder) / "preview.fits"
            write_preview(src, out, layout, masks, additions)
            verify_preview(src, out, layout, masks, additions)
        count = sum(bool(layout.legacy[k].selection) for k in layout.targets)
        print(f"{run} {family}  primary + {len(layout.quality)} quality + "
              f"{len(layout.measurements)} measurements, {len(layout.skipped)} fields skipped, "
              f"{count} regional images recovered", flush=True)


if __name__ == "__main__":
    main()
