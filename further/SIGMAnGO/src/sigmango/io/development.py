"""Selections and flags first, followed by a single image for each measurement."""

from dataclasses import dataclass, fields

import numpy as np

from .schema import Field, imported_gas_name
from ..coverage import LineCoverage
from ..models.inputs import input_mask
from ..regions import LineQuality, footprint, line_quality, select_regions


# Original signed class images sit alongside the independent Boolean selections.
GAS_FRONT = ("KEEP", "VALID_BIN", "BALMER", "NII_BPT", "SII_BPT", "HII", "SF",
             "NONHII", "NONSF", "UNCLASSIFIED1", "UNCLASSIFIED2", "UPPER", "SUBSTITUTED")
INPUT_MASKS = ("MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK")
LINE_STATES = tuple(f.name for f in fields(LineQuality))
PROFILE = "ARCHIVE-1"


@dataclass(frozen=True)
class DevelopmentLayout:
    quality: tuple[str, ...]
    measurements: tuple[str, ...]
    masks: tuple[str, ...]
    targets: dict[str, str]
    sources: dict[str, tuple[Field, ...]]
    additions: dict[str, dict]
    legacy: dict[str, Field]
    skipped: dict[str, tuple[str, ...]]
    coverage: LineCoverage | None

    @property
    def order(self):
        return ("PRIMARY", *self.quality, *self.measurements)


def _is_quality(field):
    # The number of local maxima is a measurement with a -99 fill, not a flag.
    if field.name.startswith("NB_NLOCALMAX_"):
        return False
    return (field.scale in {"code", "boolean"}
            or field.name in {"NII_HA_BPT", "SII_HA_BPT", "CONT_HA_NPIX"})


def development_layout(schema, run, family, *, coverage=None):
    """Translate the archive dictionary to the new physical HDU order and aliases."""
    old = schema.layouts[run, family]
    quality, masks, additions = [], [], {}
    if family == "gas":
        leading = set(GAS_FRONT) - {"NII_BPT", "SII_BPT"}
        if schema.masks.keys() != leading or leading.intersection(old):
            raise ValueError("Unexpected development mask or name collision")
        # The static dictionary represents nominal coverage. Builds use the actual
        # nGIST gas file and CONFIG, which may lack individual line pairs.
        if coverage is None:
            coverage = LineCoverage.from_names(old, 4800, int(run))
        coverage.require_bpt()
        lines = [k.removesuffix("_FLUX") for k in old if k.endswith("_FLUX")
                 and k.removesuffix("_FLUX") in coverage.lines]
        per_line = [f"{line}_{state.upper()}" for line in lines for state in LINE_STATES]
        quality.extend((*GAS_FRONT, *INPUT_MASKS))
        masks.extend((*schema.masks, *INPUT_MASKS, *per_line))
        additions = schema.additions.copy()
    elif coverage is not None:
        raise ValueError("Spectral line coverage applies only to gas")

    targets, groups = {}, {}
    for key, field in old.items():
        if key == "PRIMARY":
            continue
        if field.action == "Reference" and key not in {"NII_HA_BPT", "SII_HA_BPT"}:
            continue
        target = field.target
        if field.action == "View":
            # In particular, regional HALPHA_SFR_CORR is a density. SFR_HA is per pixel.
            targets[key] = target
            continue
        if field.selection:
            # A region selects the same underlying fit, including its flags and errors.
            parts = key.split("_")
            parts.remove(field.selection)
            target = "_".join(parts)
            if family == "gas":
                target = imported_gas_name(target)
        if _is_quality(field) and target not in quality:
            quality.append(target)
        targets[key] = target
        groups.setdefault(target, []).append(field)

    sources = {}
    for target, group in groups.items():
        if len(group) > 1 or group[0].selection:
            pair = {f.selection: f for f in group}
            if (len(group) != 2 or set(pair) != {"HII", "SF"}
                    or len({(f.dtype, f.unit, f.physical_unit, f.scale, f.fill, f.domain)
                            for f in group}) != 1):
                raise ValueError(f"Missing or inconsistent regional pair for {target}")
            group = [pair["HII"], pair["SF"]]
        sources[target] = tuple(group)

    skipped = {}
    if family == "gas":
        for name in groups:
            missing = coverage.missing_for(name)
            if missing:
                skipped[name] = missing
                del sources[name]
        targets = {k: v for k, v in targets.items() if v not in skipped}
        quality = [k for k in quality if k not in skipped]
        quality.extend(per_line)
    measurements = tuple(k for k in sources if k not in quality) + tuple(additions)
    layout = DevelopmentLayout(tuple(quality), measurements, tuple(masks), targets, sources,
                               additions, old, skipped, coverage)
    if (len(set(layout.order)) != len(layout.order) or set(masks) & groups.keys()
            or set(quality) - set(masks) - groups.keys() or set(targets.values()) - set(layout.order)):
        raise ValueError("Duplicate, missing or unassigned development layer")
    return layout


def merge_regional(hii, sf, masks, fill):
    """For archive previews only, recover the measured union and leave other pixels unknown."""
    h, s = masks["HII"], masks["SF"]
    if (hii.dtype != sf.dtype or hii.ndim != 2 or h.dtype != bool or s.dtype != bool
            or not (hii.shape == sf.shape == h.shape == s.shape)):
        raise ValueError("Incompatible regional grids or types")
    for image, mask in ((hii, h), (sf, s)):
        outside = image[~mask]
        if not (np.isnan(outside).all() if np.isnan(fill) else (outside == fill).all()):
            raise ValueError("Unexpected data outside the regional selection")
    common = h & s
    a, b = hii[common], sf[common]
    if not np.array_equal(a, b, equal_nan=True) or np.any((np.signbit(a) != np.signbit(b)) & (a == 0)):
        raise ValueError("Inconsistent regional overlap")
    combined = np.full_like(hii, fill)
    combined[h] = hii[h]
    combined[s] = sf[s]
    return combined


def gas_layers(bins, mask_column, raw, corrected, *, cut, noise, include_classes=False,
               ratio_errors=None, floor_errors=None):
    """Return Boolean layers and the Hα input for aligned, spatially binned line pairs.

    The two model masks describe possible inputs, independently of region or fit
    success. They never replace the archived method-specific flags.
    """
    masks = footprint(bins, mask_column)
    regions = select_regions(raw, corrected, cut=cut, noise=noise, ratio_errors=ratio_errors,
                             floor_errors=floor_errors)
    masks.update(regions.masks)
    if include_classes:
        masks.update(regions.classes)
        masks.update(regions.diagnostics)
    usable = masks["KEEP"] & masks["VALID_BIN"]
    for name, source in zip(INPUT_MASKS, (corrected, raw), strict=True):
        masks[name] = input_mask(source, usable)
    for line, pair in raw.items():
        quality = regions.quality.get(line)
        if quality is None:
            quality = line_quality(*pair, cut=cut, noise=noise)
        if quality.good.shape != usable.shape:
            raise ValueError(f"{line} does not match the bin grid")
        for state in LINE_STATES:
            masks[f"{line}_{state.upper()}"] = getattr(quality, state)
    return masks, regions.ha_sfr_input
