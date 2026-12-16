"""Independent P5.16 controls for the two regular IC3392 spectra."""

from dataclasses import replace
from textwrap import dedent

import numpy as np

from sigmango.coverage import FIELD_METHOD, REQUIRED
from sigmango.io.inputs import CHECKOUT, SII_LOOKUP
from sigmango.io.provenance import digest
from sigmango.metallicity.direct_method import derive_temperatures

from .check_baseline import DRIVER
from .check_direct import frozen_reference
from .compare_products import compare_image


def _density(raw, corrected, velocity, cut, noise, *, numerical):
    """Run the pinned density code with a read-only original table."""
    import pyneb as pn

    driver = CHECKOUT / "SFR+Z.py"
    if digest(driver) != DRIVER:
        raise ValueError("Unexpected density driver revision")
    lines = driver.read_text().splitlines(keepends=True)
    with np.load(CHECKOUT / SII_LOOKUP, allow_pickle=False) as table:
        grid = table["density_grid"], table["selected_ratio_grid"]
        if table["selected_tem"].item() != 10000.:
            raise ValueError("Wrong frozen grid temperature")
    atom = pn.Atom("S", 2)
    ns = dict(np=np, cut=cut, noise=noise, V_STARS2=velocity, PYNEB_S2=atom,
              load_or_create_sii_density_lookup=lambda *args, **kwargs: grid)

    def evaluate(start, end):
        exec(dedent("".join(lines[start-1:end])), ns)

    evaluate(1624, 1721)
    evaluate(1885, 1951)
    evaluate(2028, 2032)
    ns["TE_DETECTED"] = {k: ns["line_detection_mask"](*raw[k]) for k in ("SII6716", "SII6730")}
    for k in ns["TE_DETECTED"]:
        ns[k + "_FLUX_corr"], ns[k + "_FLUX_ERR_corr"] = corrected[k]
    evaluate(4456, 4463)
    if numerical:
        ns["SII_DENSITY_VALID"] = np.isfinite(ns["SII_DENSITY_RATIO"])
    evaluate(4464, 4508)
    low, high = ns["NE_SII_LOW"], ns["NE_SII_HIGH"]
    evaluate(4509, 4512)
    result = {k: ns[k] for k in ("NE_SII", "NE_SII_ERR", "NE_SII_FIXED20")}
    result["NE_SII_EXACT_HIDEN"] = ns["NE_SII_EXACT_HIGH_DENSITY"]
    if numerical:
        available = ns["SII_DENSITY_VALID"]
        ratio = ns["SII_DENSITY_RATIO"]
        result["NE_SII_FLOOR"] = (ratio >= grid[1].max()) & ~result["NE_SII_FIXED20"]
        result["NE_SII_ERR_MISSING"] = available & ~np.isfinite(ns["SII_DENSITY_RATIO_ERR"])
        result["NE_SII_ERR_FALLBACK"] = available & ~(
            np.isfinite(low) & (low >= 20.) & np.isfinite(high) & (high >= 20.))
        # Distinguish a failed attempt from a returned, finite interpolant.
        failed = np.zeros_like(available)
        for y, x in zip(*np.where(result["NE_SII_EXACT_HIDEN"]), strict=True):
            try:
                value = atom.getTemDen(ratio[y, x], tem=10000., wave1=6716, wave2=6731)
                failed[y, x] = not (np.isfinite(value) and value > 0)
            except Exception:
                failed[y, x] = True
        result["NE_SII_EXACT_FAILED"] = failed
    else:
        result["NE_SII_ALL"] = ns["NE_SII_ALL"]
        result["SII_DENSITY_VALID"] = ns["SII_DENSITY_VALID"]
        result["NE_SII_FILLED"] = np.isfinite(velocity) & ~np.isfinite(ns["NE_SII"])
    return result


def _independent(coverage, raw, corrected, velocity, cut, noise):
    """Reduce only bitwise-identical inputs, then restore every spatial pixel."""
    original_shape = velocity.shape
    columns = [velocity.ravel()]
    for data in (raw, corrected):
        columns.extend(x.ravel() for pair in data.values() for x in pair)
    rows = np.ascontiguousarray(np.column_stack(columns))
    codes = rows.view(np.dtype((np.void, rows.strides[0]))).ravel()
    _, first, back = np.unique(codes, return_index=True, return_inverse=True)
    del rows, codes

    def reduce(data):
        return {k: tuple(x.ravel()[first][None, :] for x in pair) for k, pair in data.items()}

    raw, corrected = reduce(raw), reduce(corrected)
    velocity = velocity.ravel()[first][None, :]
    for numerical in (True, False):
        result = _density(raw, corrected, velocity, cut, noise, numerical=numerical)
        te = frozen_reference(coverage, raw, corrected, (result["NE_SII"], result["NE_SII_ERR"]),
                              cut, noise, np.ones_like(velocity, dtype=bool), numerical=numerical)
        result.update({k: v for k, v in te.items() if k.removesuffix("_ERR") in FIELD_METHOD
                       or k in ("NII_TE_VALID", "COMMON_TE") or k.endswith("_DETECTED")})
        yield {k: v.ravel()[back].reshape(original_shape)
               for k, v in result.items() if not numerical or v.dtype != bool or k.startswith("NE_SII_")}


def _impact(gas, old):
    """Separate the change in transition IDs from unrelated archival differences."""
    result = {}
    for key in ("O_PLUS_NII_OII7325", "O_H_NII_OII7325"):
        rows = {}
        for label in ("numerical", "HII", "SF"):
            a, b = [p.images[key] if label == "numerical" else p.view(key, label) for p in (old, gas)]
            valid = np.isfinite(a) & np.isfinite(b)
            delta = np.log10(b[valid] / a[valid]) if key.startswith("O_PLUS") else b[valid] - a[valid]
            rows[label] = dict(shared=int(valid.sum()), median_dex=float(np.median(delta)) if delta.size else None,
                               max_abs_dex=float(np.max(np.abs(delta))) if delta.size else None,
                               coverage_changes=int(np.count_nonzero(np.isfinite(a) ^ np.isfinite(b))))
        result[key] = rows
    return result


def check_plasma(gas, coverage, control, layout, bins):
    """Compare every numerical map and each legacy selection, including flags."""
    import pyneb as pn

    recipe = gas.metadata["plasma"]
    if (recipe["pyneb"] != pn.__version__
            or recipe["lookup_sha256"] != gas.provenance["inputs"]["sii_lookup"]["sha256"]):
        raise ValueError("Different PyNeb runtime or lookup")
    needed = sorted({k for method, lines in REQUIRED.items() if coverage.supports(method) for k in lines})
    with np.load(control, allow_pickle=False) as data:
        raw = {k: (data[k + "_FLUX"], data[k + "_FLUX_ERR"]) for k in needed}
        corrected = {k: (data[k + "_FLUX_CORR"], data[k + "_FLUX_ERR_CORR"]) for k in needed}
        velocity = data["V_STARS2"]
    cut, noise = (gas.provenance["settings"]["gas"][k] for k in ("cut", "noise"))
    full, legacy = _independent(coverage, raw, corrected, velocity, cut, noise)
    checks = {key: compare_image(v, gas.images[key]) for key, v in full.items()}
    old = gas
    if coverage.supports("NII_OII7325"):
        # Replay the integer aliases on fresh measurements. Never write
        # these alternative abundances into the development FITS product.
        pairs = {k: (gas.images[k + "_FLUX_CORR"], gas.images[k + "_FLUX_ERR_CORR"]) for k in needed}
        old_te = derive_temperatures(coverage, raw, pairs, (gas.images["NE_SII"], gas.images["NE_SII_ERR"]),
                                     cut=cut, noise=noise, legacy_oii=True)
        changed = {k: v for k, v in old_te.items() if k.startswith(("O_PLUS_", "O_H_NII_OII7325"))}
        old = replace(gas, images={**gas.images, **changed})
    gates = {k: compare_image(v, old.view(k)) for k, v in legacy.items()}
    regional = {}
    for key, fields in layout.sources.items():
        if key.removesuffix("_ERR") not in FIELD_METHOD:
            continue
        for field in fields:
            if not field.selection:
                continue
            mask = gas.masks[field.selection]
            reference = np.where(mask, legacy[key], float(field.fill)).astype(field.dtype)
            regional[field.name] = compare_image(reference, old.view(key, field.selection).astype(field.dtype))

    support = {}
    outside = ~(gas.masks["HII"] | gas.masks["SF"])
    for key in (*full, *(k for k in legacy if k not in full)):
        values = gas.images[key]
        valid = values if values.dtype == bool else np.isfinite(values)
        row = dict(pixels=int(valid.sum()), bins=int(np.unique(bins[valid & (bins >= 0)]).size),
                   outside_regions=int((valid & outside).sum()))
        if values.dtype != bool:
            for label in (None, "HII", "SF"):
                selected = np.isfinite(gas.view(key, label))
                row[label or "detected"] = int(selected.sum())
                row[(label or "detected") + "_bins"] = int(np.unique(bins[selected & (bins >= 0)]).size)
        support[key] = row
    return old, dict(recipe=recipe, numerical=checks, legacy=gates, regional=regional, support=support,
                     transition_change=_impact(gas, old) if old is not gas else {})
