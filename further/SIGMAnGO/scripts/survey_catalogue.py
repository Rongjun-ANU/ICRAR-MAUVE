"""Read-only archive ingestion and integrated photometry on D10 galaxy apertures."""

from dataclasses import asdict
from pathlib import Path
import re

import numpy as np
from astropy.io import fits

from sigmango.config import GasSettings
from sigmango.coverage import LineCoverage
from sigmango.geometry import check_grid, pixel_geometry
from sigmango.io.inputs import CHECKOUT, choose_fits, read_config, require_file
from sigmango.io.provenance import digest, fingerprint
from sigmango.models.inputs import LINE_NAMES
from sigmango.nebular.extinction import correct_resolved_lines
from sigmango.nebular.lines import bin_mean, spatial_bins, spatial_keep
from sigmango.regions import select_regions
from sigmango.surveys.mauve import Run

from . import catalogue_schema as cat
from .check_stellar import wiki_rows

PROJECT = CHECKOUT.parent
BRANCH = PROJECT / "v3tk_v7.6.8_7000"
BUILD = "P6-catalogue-20261215-v1"
PAIR = cat.PAIR["cube"]
REGIONS = ("HII", "SF")


def properties(folder=PROJECT, z=CHECKOUT / "new_redshifts"):
    rows = wiki_rows(folder, z)
    named = {galaxy: {k: None if np.ma.is_masked(v) else np.asarray(v).item()
                      for k, v in values.items()} for galaxy, values in rows.items()}
    files = {p.name: digest(p) for p in (z, *(folder / name for name in cat.WIKIS))}
    return named, files


def partition(labels):
    if labels.ndim != 2 or not np.all(np.isnan(labels) | np.isin(labels, [0, 1, 2])):
        raise ValueError("Invalid member labels")
    parts = {k: labels == code for k, code in cat.PAIR["members"].items()}
    parts.update(mixed=labels == 0, outside=np.isnan(labels))
    if not np.all(sum(parts.values()) == 1):
        raise ValueError("Overlapping or unassigned labels")
    return parts


def segmentation(bins, grid, keep):
    """Only the integrated aperture builder sees the versioned segmentation."""
    path = PROJECT / cat.PAIR["filename"]
    if digest(path) != cat.PAIR["sha256"]:
        raise ValueError("Changed pair segmentation")
    with fits.open(path, mode="readonly", memmap=False) as f:
        h, = f
        check_grid(h.header, grid)
        if (h.shape != bins.shape or h.verify_checksum() != 1 or h.verify_datasum() != 1
                or [h.header[k] for k in ("SEGTYPE", "LABEL0", "LABEL1", "LABEL2", "MIXLO", "MIXHI")]
                != ["PHOTOMETRIC", 0, 1, 2, .2, .8]):
            raise ValueError("Unexpected version or shape of the 7000 primary image")
        labels = h.data
    masks = partition(labels)
    if (not np.array_equal(np.isfinite(labels), keep)
            or not np.array_equal(keep, np.isfinite(bins) & (bins >= 0))):
        raise ValueError("Different 7000 segmentation, mask or BINID footprint")
    ids = {k: np.unique(bins[v]) for k, v in masks.items()}
    audit = dict(sha256=cat.PAIR["sha256"], hdu=0, shape=list(bins.shape),
                 pixels={k: int(v.sum()) for k, v in masks.items()},
                 overlaps=int((masks["NGC4567"] & masks["NGC4568"]).sum()),
                 cross_member_bins=int(np.intersect1d(ids["NGC4567"], ids["NGC4568"]).size),
                 mixed_boundary_bins={k: int(np.intersect1d(ids[k], ids["mixed"]).size)
                                      for k in cat.PAIR["members"]})
    return masks, (labels, cat.PAIR["sha256"]), audit


def files(cube):
    run = Run(cube, "7000", "SFH16")
    fit = run.folder
    return dict(gas=choose_fits(BRANCH/cube, cube, ("gas_bin_maps_further",)),
                mask=choose_fits(BRANCH/cube, cube, ("mask",)), sfr_log=BRANCH/"sfr_logs"/(cube + ".log"),
                mass=choose_fits(BRANCH/fit, fit, ("spatial_binning_maps_further",)),
                snr=choose_fits(BRANCH/fit, fit, ("sfh_maps",)), config=BRANCH/fit/"CONFIG",
                mass_log=BRANCH/"mass_logs"/(fit + ".log"), regular_log=BRANCH/"mass_logs"/(cube + ".log"))


def input_records(paths):
    records = {}
    for key, p in paths.items():
        require_file(p)
        name = p.relative_to(PROJECT).as_posix()
        records[key] = dict(path=name, sha256=digest(p))
    return records


def logged_mass(path, source):
    pattern = r"^Total stellar mass \(R\)\s*:\s*([-+.0-9]+) log10"
    matches = [(i, float(m[1])) for i, s in enumerate(path.read_text().splitlines(), 1)
               if (m := re.match(pattern, s))]
    if not matches:
        raise ValueError(f"Missing regular mass in {path.name}")
    line, value = matches[-1]
    return dict(**source, line=line, value=value, scale="log10", unit="M_sun", precision_dex=.001)


def inclination(cube, paths):
    values = []
    for key in ("mass_log", "sfr_log"):
        text = paths[key].read_text()
        angles = re.findall(r"Galaxy (\S+) inclination: ([.\d]+)°", text)
        if angles and angles[-1][0] == cube and "correction ENABLED" in text:
            values.append(float(angles[-1][1]))
        elif "using ba_factor = 1.0" in text:
            values.append(None)
        else:
            raise ValueError(f"Unknown inclination convention for {cube} {key}")
    if values[0] != values[1]:
        raise ValueError("Different stellar and gas inclination")
    return values[0]


def _register(d, run, alias, role, meta, product, settings, geometry):
    """An archive manifest identifies inherited products, never a fresh map build."""
    inputs = meta["inputs"]
    header_sha = fingerprint(meta["gas_header"])
    config = inputs["config"]["sha256"] if role == "stellar" else header_sha
    row = dict(**asdict(run), branch=run.branch, run_name=run.run_id, role=role, build=BUILD,
               origin="inherited", manifest_sha256=fingerprint(meta), product_sha256=inputs[product]["sha256"],
               config_sha256=config, binning_config_sha256=header_sha, bins_sha256=inputs["mass"]["sha256"],
               config_source="SFH16 CONFIG" if role == "stellar" else "archive gas header",
               binning_config_source="archive gas header, original regular CONFIG unavailable",
               mask_sha256=inputs["mask"]["sha256"] if role == "gas" else None, mask_applied=role == "gas",
               area_kpc2=geometry["area_kpc2"], inclination=dict(
                   degrees=settings.inclination_deg, factor=geometry["inclination_factor"],
                   mode="projected" if settings.inclination_deg is None else "applied"))
    if role == "gas":
        row["coverage"] = meta["coverage"]["methods"]
    cat._check_run(row)
    row["run_id"] = cat._key("run", row)
    cat._insert(d["runs"], alias, row)


def read_cube(d, cube):
    paths = files(cube)
    sources = input_records(paths)
    run, fit = Run(cube, "7000"), Run(cube, "7000", "SFH16")
    cfg, _ = read_config(paths["config"], fit, ("GAS",))
    bins, grid = spatial_bins(paths["mass"])
    keep = spatial_keep(paths["mask"], bins, grid)
    settings = GasSettings(inclination_deg=inclination(cube, paths))
    geometry = pixel_geometry(grid, settings)
    with fits.open(paths["gas"]) as g, fits.open(paths["mass"]) as m, fits.open(paths["snr"]) as s:
        def image(hdu, unit=None):
            if hdu.shape != bins.shape or (unit is not None and hdu.header.get("BUNIT") != unit):
                raise ValueError(f"Invalid grid or unit in {cube} {hdu.name}")
            check_grid(hdu.header, grid)
            return np.array(hdu.data, dtype=float)

        header = g[0].header
        config = {k: header[k] for k in ("BPTMODE", "CUT_SN", "NOISE", "DIST_MPC", "DUSTLAW", "SFRIMF", "SFRCOEF")}
        if (config["BPTMODE"] != "both" or [config[k] for k in ("CUT_SN", "NOISE", "DIST_MPC", "DUSTLAW", "SFRIMF")]
                != [settings.cut, settings.noise, settings.distance_mpc, "calzetti", settings.imf]
                or not np.isclose(config["SFRCOEF"], settings.sfr_coefficient, atol=0, rtol=1.e-13)):
            raise ValueError(f"Unexpected reduction for {cube}")
        coverage = LineCoverage.from_names([h.name for h in g], cfg["GAS"]["LMIN"], cfg["GAS"]["LMAX"])
        coverage.require_bpt()
        names = (*LINE_NAMES, "NII5754", "NII6548")
        columns = [k + suf for k in names for suf in ("_FLUX", "_FLUX_ERR")]
        if any(g[name].header.get("BUNIT", "").strip() for name in columns):
            raise ValueError("Recheck inherited gas flux units")
        inherited = {k: (image(g[k+"_FLUX"]), image(g[k+"_FLUX_ERR"])) for k in names}
        raw = {k: tuple(np.where(keep, bin_mean(x, bins, preserve_missing=True), np.nan) for x in pair)
               for k, pair in inherited.items()}
        velocity = np.where(keep, bin_mean(image(g["V_STARS2"]), bins, preserve_missing=True), np.nan)
        # Reproduce the archived BPT offsets with the original Balmer errors.
        corrected = correct_resolved_lines({k: raw[k] for k in LINE_NAMES}, velocity, settings,
                                           balmer_covariance=False)[2]
        regions = select_regions(raw, corrected, cut=settings.cut, noise=settings.noise).masks
        for region in REGIONS:
            if not np.array_equal(regions[region], np.isfinite(image(g["HB4861_FLUX_CORR_"+region]))):
                raise ValueError(f"Reconstructed {cube} {region} mask disagrees with archive")
        data = dict(mass=image(m["LOGMSTAR"], "log(Msol)"), snr=image(s["SNR_POSTFIT"]),
                    light=image(m["FLUX_R_CORR"], "nanomaggies"),
                    rates=image(g["HALPHA_SFR_CORR"], "M_sun/yr"),
                    lum=image(g["HALPHA_LUMINOSITY_CORR"], "erg/s"), density=image(g["NE_SII"], "cm-3"))
    meta = dict(origin="inherited 7000", cube=cube, inputs=sources, gas_header=config,
                regular_config=None, spatial_binning="SFH16 spatial file, inherited BINID",
                coverage=coverage.describe(), assumed_flux_units=columns,
                regular_mass=logged_mass(paths["regular_log"], sources["regular_log"]))
    cat._insert(d["archive"], cube, meta)
    _register(d, run, "A"+cube, "gas", meta, "gas", settings, geometry)
    _register(d, fit, "F"+cube, "stellar", meta, "mass", settings, geometry)
    return bins, grid, keep, settings, raw, inherited, regions, data, meta


def photometry(d, cube, component, segment, bins, selected, data, regular):
    alias = "F" + cube
    mass = np.power(10., data["mass"])
    valid = selected & np.isfinite(mass)
    positive = selected & np.isfinite(data["light"]) & (data["light"] > 0)
    mass_id = cat.aperture(d, alias, component, "total", "mass", bins, selected, valid, segment=segment)
    light_id = cat.aperture(d, alias, component, "total", "light", bins, selected, positive, segment=segment)
    total = float(mass[valid].sum())
    flux = float(data["light"][positive].sum())
    mag = float(22.5 - 2.5*np.log10(flux)) if flux > 0 else None
    log_l = float(-.4*(mag - 5*np.log10(16.5e6/10.) - 4.61)) if mag is not None else None
    ml = float(total/10.**log_l) if log_l is not None and np.array_equal(valid, positive) else None
    log_m = float(np.log10(total)) if total > 0 else None
    params = dict(distance_mpc=16.5, solar_ab=4.61, stellar="SFH16", flux_unit="nanomaggies")
    cat.result(d, mass_id, "stellar", "R-1", dict(log_mstar=log_m, ml_r=ml),
               source=["LOGMSTAR", "FLUX_R_CORR"], settings=params)
    cat.result(d, light_id, "stellar", "R-1", dict(log_l_r=log_l, magnitude_r=mag),
               source="FLUX_R_CORR", settings=params)
    if component in cat.PAIR["members"]:
        denominator = float(np.nansum(mass))
        fraction = total / denominator if denominator > 0 and total > 0 else None
        proxy = float(np.log10(10.**regular["value"] * total / denominator)) if fraction is not None else None
        cat.result(d, mass_id, "mass_proxy", "MZR-scaled-1", dict(log_mstar=proxy),
                   source=dict(regular_log_sha256=regular["sha256"], line=regular["line"], map="LOGMSTAR"),
                   settings=dict(estimate=True, normalisation="regular log, SFH16 whole-cube denominator"),
                   diagnostics=dict(fraction=fraction, denominator=denominator,
                                    status="empty" if fraction is None else "measured"))
    return dict(mass=total, light=flux, magnitude_r=mag, log_l_r=log_l, log_mstar=log_m, ml_r=ml)


def rate(d, alias, component, segment, region, bins, selected, data, substitutions):
    valid = selected & np.isfinite(data["rates"])
    if not np.array_equal(valid, selected & np.isfinite(data["lum"])):
        raise ValueError("Different linear luminosity and rate support")
    aid = cat.aperture(d, alias, component, region, "rate", bins, selected, valid, segment=segment)
    sfr = float(data["rates"][valid].sum()) if valid.any() else None
    lum = float(data["lum"][valid].sum()) if valid.any() else None
    log_sfr = float(np.log10(sfr)) if sfr and sfr > 0 else None
    cat.result(d, aid, "halpha", "HA-1", dict(sfr=sfr, log_sfr=log_sfr, luminosity=lum),
               source=["HALPHA_SFR_CORR", "HALPHA_LUMINOSITY_CORR"],
               settings=d["archive"][d["runs"][alias]["cube"]]["gas_header"],
               diagnostics=dict(substituted=int((valid & substitutions).sum()),
                                status="empty" if not valid.any() else "zero_rate" if not sfr else "measured"))
    return dict(sfr=sfr, luminosity=lum, log_sfr=log_sfr)


def additive(parts, fields, selection):
    """Check extensive quantities only. The mixed and outside terms remain independent."""
    terms = {}
    for key, image in fields.items():
        valid = selection & np.isfinite(image)
        def measure(use):
            selected = use & valid
            return dict(n=int(selected.sum()), value=float(image[selected].sum()) if selected.any() else None)
        full = measure(selection)
        rows = {name: measure(mask) for name, mask in parts.items()}
        total = sum((r["value"] or 0.) for r in rows.values())
        if (sum(r["n"] for r in rows.values()) != full["n"]
                or not np.isclose(total, full["value"] or 0., rtol=1.e-12, atol=0.)):
            raise ValueError(f"Nonadditive {key} on the partition")
        terms[key] = dict(rows, whole=full)
    return terms


def cube_records(cube):
    from .catalogue_spectra import plasma_gates, spectra

    d = dict(runs={}, archive={}, apertures={}, recipes={}, results={})
    bins, grid, keep, settings, raw, inherited, masks, data, meta = read_cube(d, cube)
    gates = plasma_gates(raw, data["density"], meta["coverage"]["methods"])
    blocks, audit = {}, {}
    total = np.ones(bins.shape, dtype=bool)
    parts, segment = {}, None
    if cube == PAIR:
        parts, segment, audit["partition"] = segmentation(bins, grid, keep)
        extensive = dict(mass=10.**data["mass"], light=data["light"], sfr=data["rates"], luminosity=data["lum"],
                         **{k: raw[k][0] for k in LINE_NAMES})
        audit["additivity"] = {r: additive(parts, extensive, sel)
                               for r, sel in (("total", total), ("SF", masks["SF"]), ("HII", masks["HII"]))}
    source = dict(location="inherited gas HDUs after spatial bin means and MASKFILE",
                  native_name=Path(meta["inputs"]["gas"]["path"]).name, native_sha256=meta["inputs"]["gas"]["sha256"],
                  manifest_sha256=fingerprint(meta), available=meta["coverage"]["lines"],
                  assumed_flux_units=meta["assumed_flux_units"])
    strict = np.isfinite(data["snr"]) & (data["snr"] > 25.)
    alias = "A" + cube
    base = "whole" if parts else cube
    for component, select in {base: total, **parts}.items():
        seg = None if component == base else segment
        entry = {}
        audit[component] = entry
        entry["stellar"] = photometry(d, cube, component, seg, bins, select, data, meta["regular_mass"])
        for region in cat.SPEC["regions"]:
            selected = select if region == "total" else select & masks[region]
            rates = rate(d, alias, component, seg, region, bins, selected, data, masks["SUBSTITUTED"])
            entry[region] = dict(rate=rates)
            if component in ("outside", "mixed"):
                continue
            member_total = component in cat.PAIR["members"] and region == "total"
            direct = dict(source, location="inherited raw line HDUs within member label")
            info = spectra(d, blocks, alias, component, seg, region, bins, selected,
                           inherited if member_total else raw, direct if member_total else source,
                           settings, gates=gates, direct_member=member_total)
            entry[region].update(info)
        if component not in ("outside", "mixed"):
            spectra(d, blocks, alias, component, seg, "total", bins, select & strict, inherited,
                    dict(source, location="inherited raw HDUs within SNR_POSTFIT > 25",
                         snr_sha256=meta["inputs"]["snr"]["sha256"]), settings, strict=True)
    return dict(index=d, blocks=blocks, audit=audit)
