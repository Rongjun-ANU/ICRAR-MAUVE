"""Read-only checks on selected inherited MAUVE maps. Segmentation is local to D10."""

from hashlib import sha256
from pathlib import Path
import re

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from sigmango import Run
from sigmango.config import GasSettings
from sigmango.ew import _redshift
from sigmango.geometry import check_grid, pixel_geometry
from sigmango.io.inputs import CHECKOUT
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.lines import bin_mean, spatial_bins, spatial_keep
from sigmango.surveys.mauve import PHANGS_NATIVE

from . import catalogue_schema as cat, survey_catalogue as survey
from .build_catalogue import verify_pair
from .compare_products import compare_image
from .matrix_inputs import native_inputs


def logged_cube(text, cube):
    names = re.findall(r"^Cube\s*:\s*(\S+)$", text, re.M)
    loads = re.findall(r"^Loading:\s*(\S*DATACUBE\S+)$", text, re.M)
    if (len(names) != 1 or names != loads
            or Path(names[0]).name != cube + "_PHANGS_DATACUBE_native_fixed.fits.gz"):
        raise ValueError(f"Review {cube} PHANGS input")
    return Path(names[0]).name


def flags(path, bins, grid):
    result = {}
    with fits.open(path, mode="denywrite") as gas:
        for hdu in gas:
            if hdu.name not in ("NII_BPT", "SII_BPT") and "_FLAG_" not in hdu.name:
                continue
            check_grid(hdu.header, grid)
            x = hdu.data
            if x.shape != bins.shape or x.dtype.kind != "i":
                raise ValueError(f"Invalid grid or signed codes in {hdu.name}")
            high = x > np.iinfo("i2").max
            result[hdu.name] = dict(dtype=x.dtype.name, sha256=sha256(x.tobytes()).hexdigest(),
                                    low=int(x.min()), high=int(x.max()), minus99=int((x == -99).sum()),
                                    above_int16=int(high.sum()), code91234=int((x == 91234).sum()),
                                    high_bins=np.unique(bins[high]).astype(int).tolist())
    return result


def phangs(paths, files):
    result = {}
    for cube in sorted(PHANGS_NATIVE):
        row = {}
        for role in ("mass_log", "regular_log"):
            path = paths[cube][role]
            files.sha(path)
            row[role] = logged_cube(path.read_text(), cube)
        row.update(observed_cube="missing", bunit="untested")
        if cube == "NGC4254":
            bins, grid = spatial_bins(paths[cube]["mass"])
            row["quality"] = flags(paths[cube]["gas"], bins, grid)
            for region in survey.REGIONS:
                field = row["quality"]["PYQZ_FLAG_" + region]
                if field["dtype"] != "int32" or not field["code91234"] or not field["minus99"]:
                    raise ValueError("Missing full-width NGC4254 pyqz evidence")
        result[cube] = row
    return result


def negative_counts(bins, count):
    if bins.shape != count.shape or count.dtype.kind != "i":
        raise ValueError("Expected signed counts on the bin grid")
    bad = count < 0
    ids = np.unique(bins[bad])
    affected = []
    for code in ids:
        pixels = bins == code
        stored = np.unique(count[pixels])
        if not np.isfinite(code) or code < 0 or len(stored) != 1:
            raise ValueError("Invalid bin or inconsistent count within a bin")
        affected.append(dict(bin_id=int(code), pixels=int(pixels.sum()), stored=int(stored[0])))
    return dict(bins=len(affected), pixels=int(bad.sum()), affected=affected,
                dtype=count.dtype.name, status="invalid" if affected else "no negative values")


def ew_counts(rows, files):
    """Scope the negative-count failure without inferring the original number of samples."""
    result = {}
    for (cube, band, variant, module), row in rows.items():
        if (band, variant, module) != ("7000", "regular", "ewha"):
            continue
        def source(r):
            copy = r["inherited"]["copies"]["survey"]
            path = Path(copy["path"])
            if files.sha(path) != copy["sha256"]:
                raise ValueError(f"Changed file {path}")
            return path

        bins, grid = spatial_bins(source(rows[cube, band, "SFH16", "stellar"]))
        gas_path = source(rows[cube, band, variant, "gas"])
        with fits.open(source(row), mode="denywrite") as hdus, fits.open(gas_path, mode="denywrite") as gas:
            count = hdus["CONT_HA_NPIX"]
            check_grid(count.header, grid)
            item = negative_counts(bins, count.data)
            # Preserve the primary frame discrepancy. Source H-alpha on the FK5 gas grid.
            primary, cont, ew = [hdus[k] for k in ("OBS_HA6562_FLUX", "CONT_HA_MEAN", "PROXY_EWHA")]
            ha = gas["HA6562_FLUX"]
            item.update(primary_frame=WCS(primary.header).wcs.radesys,
                        primary_radesys=primary.header.get("RADESYS"), grid_frame=WCS(grid).wcs.radesys)
            for h, unit in ((ha, ""), (cont, "erg s-1 cm-2 Angstrom-1"), (ew, "Angstrom")):
                check_grid(h.header, grid)
                if h.header.get("BUNIT", "").strip() != unit or h.shape != bins.shape:
                    raise ValueError(f"Review {cube} {h.name}")
            if primary.header["BUNIT"] != "1e-20 erg s-1 cm-2" or count.header["BUNIT"] != "count":
                raise ValueError("Recheck flux and sample units")
            flux = bin_mean(ha.data, bins, preserve_missing=False)
            item["primary_array_only"] = compare_image(primary.data, flux)
            values = np.divide(flux * 1.e-20, cont.data, out=np.full_like(flux, np.nan),
                               where=np.isfinite(cont.data) & (cont.data > 0.))
            item["proxy"] = compare_image(ew.data, values)
            item["negative_with_finite_proxy"] = int(((count.data < 0) & np.isfinite(ew.data)).sum())
            if any(item[k]["status"] != "exact" for k in ("proxy", "primary_array_only")):
                raise ValueError(f"Different {cube} proxy EW or H-alpha array")
            if cube == "NGC4698":
                log = survey.BRANCH / "proxy_ewha_logs/NGC4698.log"
                files.sha(log)
                text = log.read_text()
                if (not re.search(r"^Continuum FITS\s*: .*/NGC4698_cont_cube.fits$", text, re.M)
                        or not re.search(r"^Continuum cube source HDU\s*: DATA$", text, re.M)
                        or int(re.search(r"Valid proxy_EWHa pixels\s*:\s*(\d+)", text)[1])
                        != item["proxy"]["finite"]):
                    raise ValueError("NGC4698 log mismatch")
                item.update(continuum="missing", logged_hdu="DATA")
            result[cube] = item
    return result


def pair(paths, index, audits):
    cube = survey.PAIR
    bins, grid = spatial_bins(paths["mass"])
    keep = spatial_keep(paths["mask"], bins, grid)
    quality = flags(paths["gas"], bins, grid)
    z, ids = _redshift(cube, CHECKOUT / "new_redshifts")
    redshifts = {k: index["galaxies"][k]["z"] for k in cat.PAIR["members"]}
    if set(ids) != set(redshifts) or z != np.mean(list(redshifts.values())):
        raise ValueError("Different pair redshifts")
    angle = survey.inclination(cube, paths)
    geometry = pixel_geometry(grid, GasSettings(inclination_deg=angle))
    for alias in ("A" + cube, "F" + cube):
        run = index["runs"][alias]
        if (angle is not None or run["inclination"] != dict(mode="projected", factor=1., degrees=None)
                or geometry["area_kpc2"] != run["area_kpc2"]):
            raise ValueError("Different projected pixel geometry")

    # No galaxy label is used in reading or creating a spatial field.
    with fits.open(paths["gas"], mode="denywrite") as g, fits.open(paths["mass"], mode="denywrite") as m:
        def image(hdu):
            check_grid(hdu.header, grid)
            if hdu.shape != bins.shape:
                raise ValueError("Changed shared grid")
            return np.asarray(hdu.data, dtype=float)

        regions = {r: np.isfinite(image(g["HB4861_FLUX_CORR_" + r])) for r in survey.REGIONS}
        if any((v & ~keep).any() for v in regions.values()):
            raise ValueError("Region outside pair footprint")
        regions["total"] = np.ones_like(keep)
        fields = dict(mass=10.**image(m["LOGMSTAR"]), light=image(m["FLUX_R_CORR"]),
                      sfr=image(g["HALPHA_SFR_CORR"]), luminosity=image(g["HALPHA_LUMINOSITY_CORR"]))
        for line in LINE_NAMES:
            raw = bin_mean(image(g[line + "_FLUX"]), bins, preserve_missing=True)
            fields[line] = np.where(keep, raw, np.nan)

    parts, segment, partition = survey.segmentation(bins, grid, keep)
    sums = {r: survey.additive(parts, fields, select) for r, select in regions.items()}
    if partition != audits[cube]["partition"] or sums != audits[cube]["additivity"]:
        raise ValueError("Changed photometric partition or extensive sums")
    verify_pair(index, audits)
    trial = dict(runs=index["runs"], apertures={})
    for component, mask in dict(whole=regions["total"], **parts).items():
        for region, select in regions.items():
            selected = select & mask
            aid = cat.aperture(trial, "A" + cube, component, region, "rate", bins, selected,
                               selected & np.isfinite(fields["sfr"]),
                               segment=None if component == "whole" else segment)
            entry = trial["apertures"][aid]
            entry["area_kpc2"] = entry["n_spax"] * geometry["area_kpc2"]
            if index["apertures"].get(aid) != entry:
                raise ValueError("Changed pair aperture")
    return dict(quality=quality, redshifts=redshifts, ew_redshift=z, partition=partition, geometry=geometry,
                valid_pixels=int(keep.sum()), apertures=trial["apertures"], sums=sums,
                regions={r: int(v.sum()) for r, v in regions.items()})


def archive_cases(root, rows, files, index, report):
    paths, missing = {}, {}
    for cube, module, role in [*((c, "stellar", "observed_cube") for c in sorted(PHANGS_NATIVE)),
                               ("NGC4698", "ewha", "continuum"), (survey.PAIR, "gas", "gas_bin"),
                               ("NGC4501", "gas", "gas_bin")]:
        plans = native_inputs(root, survey.PROJECT, Run(cube, "7000"), module)
        if any(role not in v["missing"] for v in plans.values()):
            raise ValueError(f"Revisit {cube} native {role} availability")
        missing[cube] = {origin: p["missing"] for origin, p in plans.items()}
        paths[cube] = survey.files(cube)
        for key, path in paths[cube].items():
            entry = index["archive"][cube]["inputs"][key]
            if survey.PROJECT / entry["path"] != path or files.sha(path) != entry["sha256"]:
                raise ValueError(f"Changed D10 input {path}")
    for path in (CHECKOUT / "new_redshifts", CHECKOUT / "proxy_EWHa.py", survey.PROJECT / cat.PAIR["filename"]):
        files.sha(path)
    return dict(missing=missing, phangs=phangs(paths, files), ew_counts=ew_counts(rows, files),
                pair=pair(paths[survey.PAIR], index, report["archive"]))
