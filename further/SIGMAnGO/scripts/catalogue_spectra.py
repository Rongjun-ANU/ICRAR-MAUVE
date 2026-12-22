"""Reduce selected spectra and keep their contributions independent of the spatial products."""

import numpy as np

from sigmango.coverage import REQUIRED, COMMON, NII_LINES, OII_RED, OIII_PAIR
from sigmango.io.provenance import digest
from sigmango.metallicity import curti20
from sigmango.metallicity.direct_method import _sum
from sigmango.models.inputs import LINE_NAMES
from sigmango.regions import line_quality

from . import apertures as ap
from . import catalogue_schema as cat
from . import integrated
from .strong_line_reference import DRIVER


def strong(d, aid, source, spec, *, member=False):
    fits = integrated.strong_lines(spec)
    if member:
        fits["O3N2-M13"] = ap.m13(spec)
    settings = dict(driver_sha256=DRIVER, calculation_sha256=digest(integrated.__file__),
                    order="raw sums then one Balmer correction", dust="Calzetti", rv=4.05, intrinsic=2.86)
    legacy = dict(curti20.recipe_v1(), id="SFRZ-C20-HB-1", o3s2_denominator="HB4861",
                  prior="Nearest finite integrated D16, otherwise 8.69",
                  errors="Independent corrected errors, H-beta counted twice in O3S2")
    weights = {}
    for name, row in fits.items():
        is_c20 = name.endswith("-C20")
        recipe = legacy["id"] if is_c20 else "M13-1" if name == "O3N2-M13" else "SFRZ-1"
        if name == "Combined-C20":
            row["diagnostics"]["weights"] = weights
            if len(weights) != (row["values"]["n_methods"] or 0):
                raise ValueError("Different C20 contributor count")
        rid = cat.result(d, aid, name, recipe, source=source,
                         settings=dict(settings, c20=legacy) if is_c20 else settings, **row)
        err = row["values"].get("o_h_err")
        if name != "Combined-C20" and err and err > 0 and row["values"]["o_h"] is not None:
            weights[rid] = 1. / err**2
    revised_c20(d, aid, source, spec, fits["D16"]["values"]["o_h"])
    return fits


def revised_c20(d, aid, source, spec, prior):
    """Keep the six revised methods, their contributor IDs and the revised mean."""
    settings = dict(calculation_sha256=digest(curti20.__file__), dust="Calzetti", rv=4.05, intrinsic=2.86,
                    order="raw sums then one Balmer correction")
    if spec.state == "ready":
        pairs = {k: tuple(np.array([[v]], float) for v in pair) for k, pair in spec.corrected.items()}
        maps = curti20.calculate_v1(pairs, prior)
        revised = curti20.recipe_v1()
        revised_weights = {}
        for tag in (*curti20.METHODS, "COMBINED"):
            base = "O_H_" + tag + "_C20"
            valid = maps[base+"_VALID"].item()
            z = integrated._finite(maps[base].item()) if valid else None
            err = integrated._finite(maps[base+"_ERR"].item()) if valid else None
            diag = {}
            values = dict(o_h=z, o_h_err=err)
            if tag == "COMBINED":
                values.update(n_methods=maps["COMBINED_C20_NMETHOD"].item(),
                              dominant=maps["COMBINED_C20_METHOD"].item())
                diag.update(weights=revised_weights, formal_error=integrated._finite(maps["COMBINED_C20_IVAR_ERR"].item()),
                            scatter=integrated._finite(maps["COMBINED_C20_SCATTER"].item()))
                if len(revised_weights) != values["n_methods"]:
                    raise ValueError("Different revised contributors")
            else:
                diag["n_roots"] = maps["C20_"+tag+"_NROOT"].item()
            if z is None:
                diag["status"] = "no_solution"
            name = "Combined-C20" if tag == "COMBINED" else tag+"-C20"
            key = cat.result(d, aid, name, revised["id"], values, source=source,
                             settings=dict(settings, c20=revised), diagnostics=diag)
            if tag != "COMBINED" and z is not None and err and err > 0:
                revised_weights[key] = 1. / err**2


def plasma_gates(raw, density, supported):
    def detect(names):
        return line_quality(*_sum(raw, names)).detected

    common = np.isfinite(density)
    for name in COMMON:
        common &= detect((name,))
    gates = {"density": (common, COMMON)}
    if supported.get("TE_NII") == {}:
        nitrogen = common & detect(("NII5754",)) & detect(NII_LINES[1:])
        gates["nitrogen"] = nitrogen, REQUIRED["TE_NII"]
        if supported.get("NII_OII7325") == {}:
            gates["oxygen"] = nitrogen & detect(OII_RED) & detect(OIII_PAIR), REQUIRED["NII_OII7325"]
    return gates


def spectra(d, blocks, alias, component, segment, region, bins, selection, raw, source, settings,
            *, strict=False, gates=None, skip_models=False, direct_member=False):
    def register(kind, spec):
        aid, block = ap.register(d, alias, component, segment, region, kind, bins, selection, spec, source, settings)
        cat._insert(blocks, aid, block)
        return aid

    if strict:
        spec = ap.spectrum(raw, selection, names=LINE_NAMES[:4], settings=settings)
        aid = register("strict_snr", spec)
        cat.result(d, aid, "O3N2-M13", "M13-SNR25-1", source=source, **ap.m13(spec),
                   settings=dict(snr="finite SNR_POSTFIT > 25", variant="SFH16", dust=settings.law,
                                 rv=settings.rv, intrinsic=settings.intrinsic, fluxes="four raw HDUs"))
        return {}
    spec = ap.spectrum(raw, selection, settings=settings)
    aid = register("per_line", spec)
    fits = strong(d, aid, source, spec, member=direct_member)
    info = dict(legacy={name: item["values"] for name, item in fits.items()},
                sums={k: list(v) for k, v in spec.raw.items()})
    if region == "total":
        return info
    if not skip_models:
        common = ap.spectrum(raw, selection, common=True, settings=settings)
        key = register("common6", common)
        audit = ap.model_audit(raw, common, bins, d["runs"][alias]["area_kpc2"])
        info["common6"] = dict(audit, aperture_id=key)
    for support, (gate, names) in (gates or {}).items():
        # The plasma error mask requires the line's flux on the same pixel.
        pairs = {k: (raw[k][0], np.where(np.isfinite(raw[k][0]), raw[k][1], np.nan)) for k in names}
        spec = ap.spectrum(pairs, selection & gate, names=names, settings=settings)
        info[support] = register(support, spec)
    return info
