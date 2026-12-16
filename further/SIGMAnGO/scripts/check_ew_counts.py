"""Recount the regular NGC4698 7000 Å EW samples from the original fitted cube."""

import argparse
import csv
from dataclasses import asdict
import json
from pathlib import Path
import re

from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from sigmango import Layout, Run, plan_run, read_fresh
from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT, checked_directory, read_config
from sigmango.io.provenance import digest
from sigmango.nebular.lines import spatial_bins

from .check_phangs_case import compare_counts
from .compare_products import compare_image
from .inventory import fits_headers


RUN = Run("NGC4698", "7000")


def recount(cube, wave, bins, velocity, z, edges):
    """Sort spaxels by BINID and count finite voxels in inclusive air windows.

    The independent path uses the archived air edges, relativistic rapidity,
    sorted wavelength indices and reductions over pixels. It never uses the
    native EW window, aggregation helpers or stored counts.
    """
    if (cube.shape != (len(wave), *bins.shape) or velocity.shape != bins.shape
            or not np.all(np.diff(wave) > 0) or not np.isfinite(wave).all()):
        raise ValueError("Expected aligned maps and increasing wavelengths")
    inside = np.isfinite(bins) & (bins >= 0)
    index = np.flatnonzero(inside)
    index = index[np.argsort(bins.flat[index], kind="stable")]
    ids, starts, size = np.unique(bins.flat[index], return_index=True, return_counts=True)
    v = velocity.flat[index].astype(float)
    good = np.isfinite(v)
    n = np.add.reduceat(good.astype(np.int64), starts)
    total = np.add.reduceat(np.where(good, v, 0.), starts)
    speed = np.divide(total, n, out=np.zeros_like(total), where=n > 0)
    beta = np.tanh(np.log1p(z)) + speed / 299792.458
    if not np.isfinite(beta).all() or np.any(abs(beta) >= 1):
        raise ValueError("Invalid bin velocities")
    factor = np.exp(np.arctanh(beta))
    lo = np.searchsorted(wave, factor * edges[0], side="left")
    stop = np.searchsorted(wave, factor * edges[1], side="right")
    first, end = lo.min(), stop.max()
    if first >= end:
        raise ValueError("No H-alpha coverage")
    # Only access the intersecting slice. Reduce finite samples per pixel
    # before summing by bin. Invalid pixels keep zero on the output grid.
    slab = cube[first:end].reshape(end - first, -1)[:, index]
    plane = np.arange(first, end)[:, None]
    window = (plane >= lo) & (plane < stop)
    good = np.isfinite(slab) & np.repeat(window, size, axis=1)
    count = np.add.reduceat(good.sum(axis=0, dtype=np.int64), starts)
    image = np.zeros(bins.shape, dtype=np.int64)
    image.flat[index] = np.repeat(count, size)
    rows = dict(bin_id=ids.astype(int), pixels=size, first_plane_0=lo, end_exclusive=stop,
                planes=stop - lo, finite=count, missing=(stop - lo) * size - count,
                velocity_pixels=n, first_pixel_0=index[starts])
    return image, rows


def verify_counts(independent, old, native):
    if (old.dtype.name != "int16" or independent.dtype.name != "int64"
            or native.dtype.name not in ("int32", "int64") or np.any(independent < 0)):
        raise ValueError("Unexpected count representation")
    result = compare_counts(old, native)
    match = compare_image(independent, native.astype(np.int64))
    signed = (independent + 32768) % 65536 - 32768
    wrap = compare_image(signed, old.astype(np.int64))
    if match["different"] or wrap["different"]:
        raise ValueError(f"Unexplained count differences {match} {wrap}")
    return dict(result, independent_match=match, wrapped_match=wrap)


def inputs(root, receipt):
    """Validate the transfer identity and every FITS extent before reading the window."""
    layout = Layout.from_workspace(RUN, root)
    plan = plan_run(layout, "check-ew-inputs", ["ewha"])
    if not plan.ready:
        raise ValueError(plan.issues)
    p = plan.inputs
    config, sha = read_config(p["config"], RUN, ("GAS", "CONT"))
    if (config["GAS"]["LEVEL"] != "BOTH" or config["CONT"]["MDEG"] != 12
            or config["READ_DATA"]["LMAX_TOT"] != 7000):
        raise ValueError("Unexpected NGC4698 fit")
    record = json.loads(receipt.read_text())
    entries = {r["name"]: r for r in record["files"]}
    if (not record["stable_before_after"] or len(entries) != 4 or len(record["files"]) != 4
            or Path(record["source"]).parts[-3:] != ("products", RUN.branch, RUN.cube)
            or entries["CONFIG"]["readback_sha256"] != sha):
        raise ValueError("Unexpected transfer receipt")
    report = dict(receipt_sha256=digest(receipt), inputs={}, hdus={})
    for role, path in p.items():
        if role == "redshifts":
            sha = digest(path)
        else:
            entry = entries[path.name]
            sha = entry["readback_sha256"]
            if (entry["pawsey_sha256"] != sha or path.stat().st_size != entry["bytes"]
                    or path.stat().st_mtime_ns != entry["mtime_ns"]):
                raise ValueError(f"Transfer identity changed for {role}")
        report["inputs"][role] = dict(name=path.name, sha256=sha)
        if path.suffix == ".fits":
            count, repeated = fits_headers(path, path.name, entry["bytes"])
            if any(r["kind"] == "conflicting" for r in repeated):
                raise ValueError(f"Conflicting FITS cards for {path.name}")
            report["hdus"][role] = count
    branch = CHECKOUT.parent / RUN.branch
    ref = branch / RUN.cube / "NGC4698_proxy_EW_maps_further.fits"
    log = branch / "proxy_ewha_logs/NGC4698.log"
    bins, grid = spatial_bins(p["spatial_binning"])
    z = config["GENERAL"]["REDSHIFT"]
    header = fits.getheader(ref, 0)
    ref_cont = fits.getheader(ref, "CONT_HA_MEAN")
    cards = dict(GALAXY=RUN.cube, REDSHIFT=z, CNTFILE=p["continuum"].name, CNTSRC="DATA",
                 HA_SRC="HA6562_FLUX", VELSRC="HA6562_VEL", BINMODE=True,
                 GASFILE="NGC4698_gas_bin_maps_further.fits",
                 BINFILE="NGC4698_spatial_binning_maps_further.fits", EWLOVAC=6557.6, EWHIVAC=6571.6)
    if any(header[k] != v for k, v in cards.items()):
        raise ValueError("Inherited EW identity or window changed")
    text = log.read_text()
    if (f"/{RUN.branch}/{RUN.cube}/{header['CNTFILE']}" not in text
            or not re.search(r"^Continuum cube source HDU\s*: DATA$", text, re.M)):
        raise ValueError("Wrong continuum in EW log")
    with fits.open(p["continuum"], mode="denywrite") as hdus:
        hdu, = hdus
        h = hdu.header
        check_grid(h, grid)
        if (hdu.name != "DATA" or h["OBJECT"] != RUN.cube or h["CTYPE3"] != "AWAV"
                or h["BUNIT"] != ref_cont["CNTBUNIT"] or hdu.shape != (ref_cont["NWAVE"], *bins.shape)
                or WCS(h).celestial.wcs.radesys != "FK5" or WCS(header).wcs.radesys != "ICRS"):
            raise ValueError("Review continuum identity, units, wavelength axis and frames")
        report.update(shape=list(hdu.shape), bunit=h["BUNIT"], continuum_frame="FK5",
                      archive_primary_frame="ICRS", primary_comparison="array indices only")
    # The archived driver used augmented gas and binning files. Check the
    # actual raw fields and the shared BINID used by the earlier P7.2 survey.
    mass = branch / "NGC4698_SFH16/NGC4698_SFH16_spatial_binning_maps_further.fits"
    gas = ref.with_name(header["GASFILE"])
    raw = {}
    with (fits.open(mass, mode="denywrite") as stars, fits.open(gas, mode="denywrite") as old,
          fits.open(p["gas_bin"], mode="denywrite") as new):
        check_grid(stars["BINID"].header, grid)
        raw["BINID"] = compare_image(stars["BINID"].data, bins)
        for key in ("HA6562_FLUX", "HA6562_VEL"):
            for hdus in (new, old):
                check_grid(hdus[key].header, grid)
                if "BUNIT" in hdus[key].header:
                    raise ValueError("Review H-alpha units")
            raw[key] = compare_image(old[key].data, new[key].data)
    if any(v["status"] != "exact" for v in raw.values()):
        raise ValueError(f"Different input maps {raw}")
    report.update(shared_inputs=raw, assumed_gas_units=["1e-20 erg s-1 cm-2", "km/s"],
                  redshift=z, reference_sha256=digest(ref), log_sha256=digest(log))
    return layout, p, report, ref, text


def compare(root, receipt, build):
    layout, p, report, ref, log = inputs(root, receipt)
    manifest = layout.build_dir(build) / "manifest.json"
    ew = read_fresh(manifest, "ewha")
    if (ew.provenance["run"] != asdict(RUN) or ew.provenance["build"] != build
            or ew.provenance["inputs"] != report["inputs"] or ew.metadata["redshift"] != report["redshift"]):
        raise ValueError("EW inputs differ from the verified transfer or redshift")
    bins, grid = spatial_bins(p["spatial_binning"])
    check_grid(ew.grid, grid)
    velocity = fits.getdata(p["gas_bin"], "HA6562_VEL")
    with fits.open(ref, mode="denywrite") as old, fits.open(p["continuum"], mode="denywrite") as hdus:
        header = old[0].header
        edges = [header["EWLOAIR"], header["EWHIAIR"]]
        hdu = hdus["DATA"]
        axis = WCS(hdu.header).spectral
        wave = (axis.pixel_to_world_values(np.arange(hdu.shape[0])) * u.Unit(axis.wcs.cunit[0])).to_value(u.AA)
        independent, rows = recount(hdu.data, wave, bins, velocity, report["redshift"], edges)
        comparisons = {}
        for key, data in ew.images.items():
            if key != "OBS_HA6562_FLUX":
                check_grid(old[key].header, grid)
            if key == "CONT_HA_NPIX":
                stored = old[key].data
                comparisons[key] = verify_counts(independent, stored, data)
                rows.update(native=data.flat[rows["first_pixel_0"]], archived=stored.flat[rows["first_pixel_0"]])
            else:
                comparisons[key] = compare_image(old[key].data, data)
                if comparisons[key]["status"] != "exact":
                    raise ValueError(f"Review EW mismatch {key} {comparisons[key]}")
        overflow = rows["finite"] > 32767
        finite = np.isfinite(ew.images["PROXY_EWHA"])
        report.update(finite_ew_on_overflow=int(np.count_nonzero(finite & (independent > 32767))),
                      overflow_bins=int(overflow.sum()), negative_bins=int((rows["archived"] < 0).sum()),
                      bins=len(overflow), pixels=int(rows["pixels"].sum()),
                      missing_samples=int(rows["missing"].sum()), samples=int(rows["finite"].sum()),
                      window_air_a=edges, window_planes=int(rows["end_exclusive"].max() - rows["first_plane_0"].min()),
                      comparisons=comparisons)
    for label, value in (("Continuum planes in window", report["window_planes"]),
                         ("Valid proxy_EWHa pixels", int(finite.sum())),
                         ("Finite Halpha velocity bins", int((rows["velocity_pixels"] > 0).sum()))):
        if not re.search(rf"^{label}\s*:\s*{value}$", log, re.M):
            raise ValueError(f"EW log disagrees on {label}")
    i, = np.flatnonzero(rows["bin_id"] == 14007)
    report.update(bin14007={k: int(v[i]) for k, v in rows.items()}, manifest=str(manifest),
                  manifest_sha256=digest(manifest), script_sha256=digest(__file__),
                  product_sha256=json.loads(manifest.read_text())["products"]["ewha"]["sha256"])
    return report, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--build")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    root = checked_directory(args.workspace)
    if not args.build and not args.report:
        print(json.dumps(inputs(root, args.receipt)[2], indent=2))
        return
    if not (args.build and args.report):
        parser.error("Specify both --build and --report for a comparison")
    out = checked_directory(args.report)
    if out.exists():
        raise FileExistsError(out)
    report, rows = compare(root, args.receipt, args.build)
    out.mkdir()
    with (out / "bins.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(rows)
        writer.writerows(zip(*rows.values(), strict=True))
    (out / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    (out / "SHA256SUMS").write_text("".join(f"{digest(out / f)}  {f}\n" for f in ("bins.csv", "report.json")))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
