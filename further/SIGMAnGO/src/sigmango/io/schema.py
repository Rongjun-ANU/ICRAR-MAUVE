"""SIGMAnGO's draft FITS contract. Expand only explicitly listed legacy names."""

from dataclasses import dataclass
from datetime import datetime
from itertools import product
import math
from pathlib import Path
import re
from string import Formatter

import numpy as np
import yaml

from .inputs import CHECKOUT, ConfigLoader
from ..surveys.mauve import Run, check_name


SCHEMA_PATH = CHECKOUT / "schemas/products.yaml"


def imported_gas_name(name):
    """Translate physical fields from frozen inputs once. Never resolve user lookups here."""
    if name == "O_H_PG16":
        return "O_H_PG16_SCAL"
    if name == "O_H_PG16_VALID":
        return "O_H_PG16_SCAL_VALID"
    return name


@dataclass(frozen=True)
class Field:
    name: str
    kind: str
    dtype: str
    unit: str
    physical_unit: str
    scale: str
    domain: str
    action: str
    target: str
    selection: str
    validity: str
    fill: str
    requires: str
    definition: str
    uncertainty: str

    def view(self, images, masks):
        """Apply a registered regional view to one measurement on an aligned grid."""
        if self.action != "View":
            raise ValueError(f"{self.name} requires {self.action}, not a regional view")
        data = np.asarray(images[self.target])
        mask = np.asarray(masks[self.selection])
        if data.ndim != 2 or data.shape != mask.shape or mask.dtype != np.bool_:
            raise ValueError(f"{self.name} requires an aligned 2D boolean selection")
        if data.dtype.name != self.dtype:
            raise ValueError(f"{self.name} requires {self.dtype}, got {data.dtype}")
        return np.where(mask, data, np.nan)


@dataclass(frozen=True)
class StellarLayout:
    """The native stellar layout has no stored quality masks."""
    version: str
    additions: dict[str, dict]
    aliases: dict[str, str]
    quality: tuple = ()

    @property
    def measurements(self):
        return tuple(self.additions)

    def expected(self, with_mc):
        return [k for k in self.measurements if with_mc or k != "ML_R_ERR"]


@dataclass
class Schema:
    version: str
    legacy_version: str
    masks: dict[str, str]
    additions: dict[str, dict]
    provenance: dict[str, str]
    layouts: dict[tuple[str, str], dict[str, Field]]
    native_stellar: StellarLayout

    def resolve(self, run: str, family: str, name: str, extver: int = 1) -> Field:
        """A blank primary is distinct from EW's named primary image."""
        if extver != 1:
            raise KeyError(f"Unregistered EXTVER {extver} for {name}")
        return self.layouts[run, family][name.upper() or "PRIMARY"]


def validate_fields(fields, schema):
    """Validate one file before indexing. Only named views can share a target."""
    fields = tuple(fields)
    names, targets, views = set(), {}, set()
    for f in fields:
        if f.name.upper() in names:
            raise ValueError(f"duplicate legacy name {f.name}")
        names.add(f.name.upper())
        if f.action not in {"View", "Keep", "Reference"}:
            raise ValueError(f"Unknown action {f.action}")
        if f.selection and (f.selection not in schema.masks or f.selection not in f.name.split("_")):
            raise ValueError(f"Inconsistent selection {f.selection} for {f.name}")
        if f.action == "View":
            continue
        if f.target in targets or f.target in schema.additions or f.target in schema.masks:
            raise ValueError(f"Duplicate stored target {f.target}")
        targets[f.target] = f
    for f in fields:
        if f.action != "View":
            continue
        key = (f.target, f.selection)
        if not f.selection or key in views:
            raise ValueError(f"Missing or duplicate selection for {f.target}")
        views.add(key)
        if f.target in targets:
            source = targets[f.target]
            if (source.action != "Keep" or source.selection or source.domain != f.domain
                    or f.uncertainty != source.uncertainty):
                raise ValueError(f"Invalid view target {f.target}")
            expected = source.unit, source.physical_unit, source.scale, source.dtype
        elif f.target in schema.additions:
            extra = schema.additions[f.target]
            expected = tuple(extra[k] for k in ("unit", "physical_unit", "scale", "dtype"))
        else:
            raise ValueError(f"Unknown view target {f.target}")
        if (f.unit, f.physical_unit, f.scale, f.dtype) != expected:
            raise ValueError(f"Incompatible unit, scale or type for {f.name}")
        if f.fill != "NaN" or not f.dtype.startswith("float"):
            raise ValueError(f"Unsupported view fill for {f.name}")


def _expand(rule, axes, types, band):
    style = types[rule["type"]]
    for template in rule["names"].split():
        keys = [key for _, key, _, _ in Formatter().parse(template) if key is not None]
        for values in product(*(axes[key] for key in keys)):
            parts = dict(zip(keys, values, strict=True))
            name = template.format(**parts)
            region = next((parts[k] for k in ("region", "density", "log_density") if k in parts), "")
            target = rule.get("target", name).format(**parts).upper()
            action = rule.get("action", "Keep")
            unit = style["unit"]
            yield Field(
                name=name, kind=rule.get("kind", "IMAGE"), dtype=style.get("dtype", "float64"),
                unit=unit, physical_unit=style.get("physical", unit), scale=style.get("scale", "linear"),
                domain=rule["domain"], action=action, target=target, selection=region,
                validity=rule["validity"], fill=str(style.get("fill", "NaN")),
                requires=rule.get("requires", "").format(band=band), definition=rule["definition"].format(**parts),
                uncertainty=rule.get("uncertainty", "none").format(**parts),
            )


def load_schema(path: Path = SCHEMA_PATH) -> Schema:
    spec = yaml.load(Path(path).read_text(encoding="utf8"), Loader=ConfigLoader)
    native = spec["native_stellar"]
    measurements = {}
    for key, kind in native["measurements"].items():
        style = spec["types"][kind]
        measurements[key] = dict(unit=style["unit"], physical_unit=style.get("physical", style["unit"]),
                                 scale=style.get("scale", "linear"), dtype=style.get("dtype", "float64"))
    aliases = native["aliases"]
    if (set(aliases) & measurements.keys() or len(set(aliases.values())) != len(aliases)
            or set(aliases.values()) - measurements.keys() or "ML_R_ERR" not in measurements):
        raise ValueError("Invalid native stellar field mapping")
    schema = Schema(spec["version"], spec["legacy_version"], spec["masks"], spec["additions"],
                    spec["provenance"], {}, StellarLayout(native["version"], measurements, aliases))
    for run, config in spec["runs"].items():
        axes = {name: values.split() for name, values in spec["axes"].items()}
        axes["line"] = config.get("lines", "").split()
        for family in config["products"].split():
            fields = [field for rule in spec["fields"][family]
                      for field in _expand(rule, axes, spec["types"], run.split("_")[0])]
            validate_fields(fields, schema)
            if sum(f.kind == "PRIMARY" for f in fields) != 1:
                raise ValueError(f"Expected one primary HDU for {run} {family}")
            schema.layouts[run, family] = {f.name.upper(): f for f in fields}
    return schema


def validate_provenance(record, schema):
    """Validate a portable product record. Logical IDs take the place of local filenames."""
    if not isinstance(record, dict):
        raise ValueError("Expected a provenance record")
    if record.keys() != schema.provenance.keys():
        raise ValueError(f"Provenance key mismatch {sorted(record.keys() ^ schema.provenance.keys())}")

    def identifier(value):
        if not isinstance(value, str):
            raise ValueError("Expected a logical identifier")
        return check_name(value)

    run, product = identifier(record["run"]), identifier(record["product"])
    if record["schema_version"] != schema.version or (run, product) not in schema.layouts:
        raise ValueError("Unknown schema, run or product")
    band, _, variant = run.partition("_")
    Run(identifier(record["cube"]), band, variant or "regular")
    for key in ("software_version", "build", "dust_law", "imf", "flags_version"):
        identifier(record[key])
    if not isinstance(record["calibrations"], list):
        raise ValueError("Expected calibration IDs")
    for item in record["calibrations"]:
        identifier(item)
    if type(record["seed"]) is not int or record["seed"] < 0:
        raise ValueError("Expected a nonnegative seed")
    stamp = record["created_utc"]
    if not isinstance(stamp, str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?Z", stamp):
        raise ValueError("Expected a UTC creation timestamp")
    datetime.fromisoformat(stamp[:-1])
    hashes = [record["source_sha256"], record["recipe_sha256"]]
    for key in ("input_sha256", "resource_sha256"):
        if not isinstance(record[key], dict) or not record[key]:
            raise ValueError(f"Missing identities in {key}")
        for name, digest in record[key].items():
            identifier(name)
            hashes.append(digest)
    if "config" not in record["input_sha256"]:
        raise ValueError("Missing CONFIG identity")
    versions = record["resource_versions"]
    if not isinstance(versions, dict) or versions.keys() != record["resource_sha256"].keys():
        raise ValueError("Expected a version for each resource")
    for version in versions.values():
        identifier(version)
    if any(not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value) for value in hashes):
        raise ValueError("Invalid SHA-256")
    geometry = record["geometry"]
    if (not isinstance(geometry, dict) or set(geometry) != {"area_kpc2", "inclination_factor", "distance_mpc"}
            or any(type(x) not in (int, float) or not math.isfinite(x) or x <= 0 for x in geometry.values())
            or geometry["inclination_factor"] > 1):
        raise ValueError("Invalid product geometry")
