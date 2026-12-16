"""Inspect a local PHANGS transfer. No downloads, product writes or science builds."""

import argparse
from collections import Counter
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, plan_run
from sigmango.ew import _cgs_factor, _redshift, _wavelengths
from sigmango.geometry import check_grid
from sigmango.io.inputs import checked_directory, read_config, require_file
from sigmango.nebular.lines import read_gas, spatial_bins, spatial_keep
from sigmango.stellar.photometry import _check_unit, _wavelength
from sigmango.surveys.mauve import PHANGS_NATIVE, SFH_DEGREES

from .inventory import digest, expected_slots, fits_headers, transfer_records
from .matrix_inputs import label, legacy_headers


def expected(cube):
    if cube not in PHANGS_NATIVE:
        raise ValueError(f"Unsupported PHANGS cube {cube}")
    result = {}
    for slot in expected_slots(cube):
        name = (cube + "_PHANGS_DATACUBE_native_fixed.fits" if slot.role == "observed_cube"
                else slot.default_name)
        result[slot.directory / name] = slot
    return result


def observation(path, shape, grid):
    """Check the data and variance headers without allocating a spectral cube."""
    result = dict(assumed_units=[])
    with fits.open(path, mode="denywrite", do_not_scale_image_data=True) as hdus:
        if [h.name for h in hdus if h.name in ("DATA", "STAT")] != ["DATA", "STAT"]:
            raise ValueError("Expected unique DATA followed by STAT")
        data, stat = hdus["DATA"], hdus["STAT"]
        if len(data.shape) != 3 or data.shape[1:] != shape or stat.shape != data.shape:
            raise ValueError("DATA and STAT must match the bin grid")
        for h in (data, stat):
            header = h.header
            if (header.get("XTENSION") != "IMAGE" or header.get("BSCALE", 1) != 1
                    or header.get("BZERO", 0) != 0 or "BLANK" in header):
                raise ValueError("Expected unscaled spectral images")
            _check_unit(h.name, header, result)
        if result["assumed_units"]:
            raise ValueError("Missing PHANGS unit")
        check_grid(data.header, grid)
        wave = _wavelength(data.header).value
        if "CTYPE1" in stat.header or "CTYPE2" in stat.header:
            check_grid(stat.header, grid)
        if "CTYPE3" in stat.header and not np.allclose(
                wave, _wavelength(stat.header).value, rtol=0., atol=1.e-10):
            raise ValueError("Different DATA and STAT wavelengths")
        result.update(shape=list(data.shape), angstrom=[float(wave[0]), float(wave[-1])],
                      stat_grid_assumed=any(f"CTYPE{i}" not in stat.header for i in (1, 2, 3)))
    return result


def continuum(path, shape, grid):
    with fits.open(path, mode="denywrite") as hdus:
        hdu = next(h for h in hdus if h.is_image and h.header["NAXIS"] == 3)
        wave, info = _wavelengths(hdu.header, hdu.shape)
        axis = 3 - info["spectral_fits_axis"]
        if hdu.shape[:axis] + hdu.shape[axis+1:] != shape:
            raise ValueError("Continuum shape differs from spatial bins")
        header = hdu.header.copy()
        units = {1.: "Angstrom", 10.: "nm", 1.e4: "um", 1.e10: "m"}
        header[f"CUNIT{3 - axis}"] = units[info["wavelength_to_angstrom"]]
        check_grid(header, grid)
        unit = header.get("BUNIT", "")
        return dict(hdu=hdu.name, shape=list(hdu.shape), angstrom=[float(wave[0]), float(wave[-1])],
                    bunit=unit, flux_to_cgs=_cgs_factor(unit), **info)


def inspect_run(root, run, roles):
    plan = plan_run(Layout.from_workspace(run, root), "phangs-input-check")
    if not plan.ready:
        raise ValueError(f"Planning failed for {label(run)} {plan.issues}")
    for role, wanted in roles.items():
        if role in plan.inputs and plan.inputs[role] != wanted:
            raise ValueError(f"Unexpected {role} input")
    p = plan.inputs
    cfg, sha = read_config(p["config"], run, ("GAS", "CONT") if run.variant == "regular" else ())
    source = p["observed_cube"].name
    if Path(cfg["GENERAL"]["INPUT"]).name != source or source not in roles["run_log"].read_text():
        raise ValueError("Review CONFIG, observed cube and run log names")
    bins, grid = spatial_bins(p["spatial_binning"])
    result = dict(modules=sorted(plan.modules), fit=cfg["SFH"]["MDEG"], config_sha256=sha,
                  binning=p["spatial_binning"].relative_to(root).as_posix(), grid=list(bins.shape),
                  observation=observation(p["observed_cube"], bins.shape, grid), observed_name=source,
                  references={})
    for key, module in (("mass_reference", "stellar"), ("gas_reference", "gas"), ("ew_reference", "ewha")):
        if key in roles:
            info = legacy_headers(roles[key], run, module)
            if info["shape"] != list(bins.shape):
                raise ValueError(f"Different grid shape for {key}")
            result["references"][module] = info
    if run.variant == "regular":
        keep = spatial_keep(p["mask"], bins, grid)
        gas = read_gas(p["gas_bin"], cfg, bins, grid, keep)
        support = {}
        for line, (flux, err) in gas.raw.items():
            paired = np.isfinite(flux) & np.isfinite(err)
            support[line] = dict(finite_flux=int(np.isfinite(flux).sum()),
                                 finite_error=int(np.isfinite(err).sum()), finite_pair=int(paired.sum()),
                                 bins=int(np.unique(bins[paired]).size))
        result.update(continuum=continuum(p["continuum"], bins.shape, grid),
                      coverage=gas.coverage.describe(), support=support, assumed_units=gas.assumed_units,
                      redshift=_redshift(run.cube, p["redshifts"])[0],
                      kept=int((keep & np.isfinite(bins) & (bins >= 0)).sum()))
    return result


def inspect(root, folder, cube, *, rehash=False):
    root, folder = checked_directory(root), checked_directory(folder)
    records, hashes = transfer_records(folder)
    slots = expected(cube)
    if slots.keys() != records.keys():
        raise ValueError("Transfer does not contain exactly the requested PHANGS paths")
    entries, by_run = {}, {}
    for rel, slot in slots.items():
        row = records[rel]
        path = require_file(root / rel)
        category = {"cubes": "observed", "references": "legacy", "ngist": "ngist"}[rel.parts[0]]
        if (row["role"] != category or row["field"] != slot.role or row["bytes"] != path.stat().st_size
                or row["readback"] != row["sha256"] or (rehash and digest(path) != row["sha256"])):
            raise ValueError(f"Check PHANGS file identity {rel}")
        if slot.role != "observed_cube":
            by_run.setdefault((slot.run, slot.variant), {})[slot.role] = path
        else:
            observed = path
        if path.suffix == ".fits":
            n, repeats = fits_headers(path, str(rel), row["bytes"])
            entries[str(rel)] = dict(hdus=n, repeats=dict(Counter(v["kind"] for v in repeats)),
                                     conflicts=[r for r in repeats if r["kind"] == "conflicting"])
    runs = {}
    for band, variant in sorted(SFH_DEGREES):
        run = Run(cube, band, variant)
        roles = dict(by_run[band, variant], observed_cube=observed)
        if variant != "regular":
            base = by_run[band, "regular"]
            roles.update(spatial_binning=base["spatial_binning"], binning_config=base["config"])
        runs[label(run)] = inspect_run(root, run, roles)
    return dict(cube=cube, transfer=folder.name, files=len(slots), bytes=sum(r["bytes"] for r in records.values()),
                transfer_hashes=hashes, rehashed=rehash, fits=entries, runs=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--transfer", type=Path, required=True)
    parser.add_argument("--cube", required=True, choices=sorted(PHANGS_NATIVE))
    parser.add_argument("--rehash", action="store_true", help="Also read every byte and recalculate local SHA-256")
    args = parser.parse_args()
    result = inspect(args.workspace, args.transfer, args.cube, rehash=args.rehash)
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
