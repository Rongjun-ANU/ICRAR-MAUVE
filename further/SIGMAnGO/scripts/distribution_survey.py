"""Describe the inherited 7000 Å survey separately from comparisons to native builds."""

from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango.geometry import check_grid
from sigmango.nebular.lines import FLUX_UNIT, bin_mean, spatial_bins, spatial_keep

from . import survey_catalogue as survey
from .case_archive import negative_counts
from .spatial_metrics import distribution, incidence, low_sn, model_counts, model_states, zones, zone_counts


def selections(bins, footprint, regions):
    for key in ("HII", "SF"):
        if (regions[key] & ~footprint).any():
            raise ValueError(f"{key} outside footprint")
    return {key: incidence(s, bins, footprint) for key, s in (
        ("HII", regions["HII"]), ("SF", regions["SF"]), ("both", regions["HII"] & regions["SF"]),
        ("HII_only", regions["HII"] & ~regions["SF"]), ("SF_only", regions["SF"] & ~regions["HII"]),
        ("neither", footprint & ~regions["SF"] & ~regions["HII"]))}


def classifications(get, bins, footprint):
    result = {}
    for key in ("NII_BPT", "SII_BPT"):
        a = get(key)
        if a.dtype.kind != "i" or not np.isin(a, [-1, 0, 1, 2, 3]).all():
            raise ValueError(f"Unexpected class in {key}")
        result[key] = {str(code): incidence((a == code) & footprint, bins, footprint)
                       for code in (-1, 0, 1, 2, 3)}
    return result


def line_summary(flux, error, select):
    a, b = flux[select], error[select]
    return dict(flux=distribution(a), error=distribution(b), unit=FLUX_UNIT,
                missing_error_given_flux=int((np.isfinite(a) & ~np.isfinite(b)).sum()),
                finite_pair=int((np.isfinite(a) & np.isfinite(b)).sum()))


def read_survey(row, ew_row, previous, source):
    """Use the P6 Hβ support identity for HII and SF. Read no member labels."""
    cube = row["cube"]
    paths = survey.files(cube)
    paths["ew"] = Path(ew_row["inherited"]["copies"]["survey"]["path"])
    for name in ("gas", "mass", "mask", "ew"):
        source(paths[name])
    if str(paths["gas"]) != row["inherited"]["copies"]["survey"]["path"]:
        raise ValueError("Changed survey branch")
    bins, grid = spatial_bins(paths["mass"])
    footprint = spatial_keep(paths["mask"], bins, grid) & np.isfinite(bins) & (bins >= 0)
    grid_size = np.ones_like(footprint)
    cached = set()

    def image(hdu):
        if hdu.name not in cached:
            check_grid(hdu.header, grid)
            if hdu.shape != bins.shape:
                raise ValueError(f"Misaligned {cube} {hdu.name}")
            cached.add(hdu.name)
        return hdu.data

    lines = row["inherited"]["coverage"]["lines"]
    with fits.open(paths["gas"], mode="denywrite") as gas, fits.open(paths["ew"], mode="denywrite") as ew:
        def get(key):
            return image(gas[key])

        regions = {r: np.isfinite(get("HB4861_FLUX_CORR_" + r)) for r in survey.REGIONS}
        selected = selections(bins, footprint, regions)
        classes = classifications(get, bins, footprint)
        models, fluxes = {}, {}
        for region, mask in regions.items():
            states = model_states(lambda k: get(k + "_" + region) if not k.endswith("_CI68_LOW")
                                  else get(k.removesuffix("_CI68_LOW") + "_" + region + "_CI68_LOW"))
            if any((v & ~mask).any() for v in states.values()):
                raise ValueError(f"Model state outside {cube} {region}")
            models[region] = model_counts(states, bins, mask)
        for line in lines:
            for suffix in ("_FLUX", "_FLUX_ERR"):
                name = line + suffix
                if (gas[name].header.get("BUNIT", "").strip()
                        or gas[name + "_CORR"].header.get("BUNIT") != FLUX_UNIT):
                    raise ValueError(f"Review {cube} {name} units")
            fluxes[line] = {state: line_summary(get(line + "_FLUX" + suffix),
                                                get(line + "_FLUX_ERR" + suffix), footprint)
                            for state, suffix in (("raw_stored", ""), ("corrected", "_CORR"))}
        pair = [bin_mean(get("HA6562_" + name), bins, preserve_missing=True) for name in ("FLUX", "FLUX_ERR")]
        low, unknown = low_sn(*pair)
        areas = zones(bins, footprint, low, unknown, regions)
        count = image(ew["CONT_HA_NPIX"])
        damaged = negative_counts(bins, count)
        if any(previous[k] != v for k, v in damaged.items()):
            raise ValueError(f"Different P7.2 continuum support {cube}")
        proxy = image(ew["PROXY_EWHA"])
        if int(np.isfinite(proxy).sum()) != previous["proxy"]["finite"]:
            raise ValueError("Different EW support")
        bad = count < 0
        bad_map = None
        if bad.any():
            # A separate diagnostic image of the existing count field. No corrected values.
            bad_map = np.select((bad, footprint), (2, 1), default=0).astype(np.uint8)
        summary = dict(shape=list(bins.shape), footprint=incidence(footprint, bins, grid_size),
                       selections=selected, classes=classes, models=models, fluxes=fluxes,
                       proxy_ew=distribution(proxy[footprint]), negative_counts=zone_counts(bad, bins, areas),
                       negative_with_proxy=int((bad & np.isfinite(proxy)).sum()))
    return summary, bad_map


def survey_profiles(rows, prior, source):
    reports, maps = {}, {}
    for cube in sorted(prior):
        row = rows[cube, "7000", "regular", "gas"]
        ew_row = rows[cube, "7000", "regular", "ewha"]
        reports[cube], bad = read_survey(row, ew_row, prior[cube], source)
        if bad is not None:
            maps[cube] = bad
    return reports, maps
