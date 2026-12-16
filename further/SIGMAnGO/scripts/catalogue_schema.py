"""Executable D10 contract for local catalogue checks, independent of the map builders."""

from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import re

import numpy as np
from astropy.table import MaskedColumn, Table
import yaml

from sigmango.coverage import REQUIRED
from sigmango.io.fresh import PROFILE
from sigmango.io.inputs import CHECKOUT, ConfigLoader
from sigmango.io.provenance import digest, fingerprint
from sigmango.nebular.lines import validate_bins
from sigmango.surveys.mauve import Run, check_name

SCHEMA = CHECKOUT / "schemas/integrated.yaml"
SPEC = yaml.load(SCHEMA.read_text(), Loader=ConfigLoader)
PAIR = SPEC["pair"]
ROLES = SPEC["runs"]
KEY = SPEC["keys"]["observation"]
FIELDS = SPEC["measurements"]
PROPS = SPEC["properties"]
METHODS = {name: group for group in SPEC["methods"] for name in group["ids"]}
SUPPORTS = {name for group in SPEC["methods"] for name in group["supports"]}
WIKIS = ("mauve_master_wiki.fits", "mauve_master_wiki_newclass.fits")


def create(inputs, galaxies):
    return dict(profile=SPEC["profile"], schema_sha256=digest(SCHEMA), inputs=inputs,
                galaxies=galaxies, runs={}, apertures={}, recipes={}, results={}, observations={})


def _sha(value):
    if not isinstance(value, str) or not re.fullmatch("[a-f0-9]{64}", value):
        raise ValueError("Expected a SHA-256 digest")
    return value


def _key(kind, row):
    return fingerprint({k: row[k] for k in SPEC["keys"][kind]})


def _insert(collection, key, row):
    if key in collection:
        raise ValueError(f"Duplicate identity {key}")
    collection[key] = row
    return key


def _check_run(row):
    run = Run(row["cube"], row["band"], row["variant"], row["keyword"])
    role = row["role"]
    if role not in ROLES.values() or (role != "stellar" and run.variant != "regular"):
        raise ValueError("Gas and EW require regular runs")
    if (row["branch"], row["run_name"]) != (run.branch, run.run_id):
        raise ValueError("Inconsistent branch or nGIST run")
    check_name(row["build"])
    for key, value in row.items():
        if key.endswith("_sha256") and not (key == "mask_sha256" and value is None):
            _sha(value)
    if run.variant == "regular" and row["binning_config_sha256"] != row["config_sha256"]:
        raise ValueError("Regular run uses a different binning CONFIG")
    if row["mask_applied"] != (role == "gas" and row["mask_sha256"] is not None):
        raise ValueError("Inconsistent spatial mask usage")
    if role != "ewha":
        inc = row["inclination"]
        if inc["mode"] == "projected":
            if inc["degrees"] is not None or inc["factor"] != 1.:
                raise ValueError("Inconsistent projected-area fallback")
        elif (inc["mode"] != "applied" or not 0 <= inc["degrees"] <= 90
              or not 0 < inc["factor"] <= 1):
            raise ValueError("Invalid inclination correction")
        if not math.isfinite(row["area_kpc2"]) or row["area_kpc2"] <= 0:
            raise ValueError("Invalid projected pixel area")


def register_run(d, alias, role, manifest, manifest_sha256):
    """Bind a short file-local alias to a specific completed module."""
    if manifest["profile"] != PROFILE or manifest["status"] != "complete":
        raise ValueError("Expected a complete FRESH manifest")
    p = manifest["provenance"]
    fit = Run(**p["run"])
    inputs, product = p["inputs"], manifest["products"][role]
    row = dict(**p["run"], branch=fit.branch, run_name=fit.run_id, role=role, build=p["build"],
               manifest_sha256=manifest_sha256, product_sha256=product["sha256"],
               config_sha256=inputs["config"]["sha256"], bins_sha256=inputs["spatial_binning"]["sha256"],
               binning_config_sha256=inputs["config" if fit.variant == "regular" else "binning_config"]["sha256"],
               mask_sha256=inputs.get("mask", {}).get("sha256"), mask_applied=role == "gas" and "mask" in inputs)
    if role != "ewha":
        meta = product["metadata"]
        if role == "gas":
            row["coverage"] = meta.get("coverage", {}).get("methods", {})
        mode = "projected" if meta["projected_only"] else "applied"
        row["inclination"] = dict(mode=mode, degrees=p["settings"][role]["inclination_deg"],
                                  factor=meta["geometry"]["inclination_factor"])
        row["area_kpc2"] = meta["geometry"]["area_kpc2"]
    _check_run(row)
    row["run_id"] = _key("run", row)
    if any(other["run_id"] == row["run_id"] for other in d["runs"].values()):
        raise ValueError("Duplicate run under a second alias")
    return _insert(d["runs"], check_name(alias), row)


def _component(run, component, segment):
    if run["cube"] != PAIR["cube"]:
        if component != run["cube"] or segment is not None:
            raise ValueError("Unexpected component for single galaxy")
    elif component == "whole":
        if segment is not None:
            raise ValueError("The whole cube has no segmentation cut")
    else:
        labels = dict(PAIR["members"], mixed=PAIR["mixed"], outside=None)
        if (run["band"] != PAIR["band"] or component not in labels or not segment
                or segment["hdu"] != PAIR["hdu"] or segment["label"] != labels[component]
                or segment["sha256"] != PAIR["sha256"]):
            raise ValueError("Unverified pair segment, grid or label")
        _sha(segment["sha256"])


def _pixels(mask):
    return sha256(mask.tobytes(order="C")).hexdigest()


def aperture(d, alias, component, region, support, bins, selected, used, *, segment=None):
    """Take Boolean selections on an already verified spatial BINID grid."""
    run = d["runs"][alias]
    validate_bins(bins)
    if (any(m.shape != bins.shape or m.dtype != bool for m in (selected, used))
            or (used & ~selected).any()):
        raise ValueError("Expected contributing pixels inside the aligned selection")
    if region not in SPEC["regions"] or support not in SUPPORTS:
        raise ValueError("Unknown region or support")
    seg = None
    if segment is not None:
        labels, identity = segment
        code = PAIR["members"].get(component, PAIR["mixed"] if component == "mixed" else None)
        seg = dict(hdu=PAIR["hdu"], label=code, sha256=identity)
        member = np.isnan(labels) if code is None else labels == code
        if labels.shape != bins.shape or np.any(selected & ~member):
            raise ValueError("Selected pixels outside the requested segment")
    _component(run, component, seg)
    valid = np.isfinite(bins) & (bins >= 0) & used
    row = dict(run_id=run["run_id"], component=component, segment=seg, region=region, support=support,
               shape=list(bins.shape), selected_sha256=_pixels(selected), used_sha256=_pixels(used),
               n_selected=int(selected.sum()), n_spax=int(used.sum()), n_bin=int(np.unique(bins[valid]).size),
               n_unbinned=int((used & ~valid).sum()))
    key = _key("aperture", row)
    if d["apertures"].setdefault(key, row) != row:
        raise ValueError("Conflicting aperture counts")
    return key


def _check_values(ap, run, method, values, source):
    group = METHODS.get(method)
    if (not group or group["role"] != run["role"] or ap["region"] not in group["regions"]
            or ap["support"] not in group["supports"]):
        raise ValueError(f"Incompatible method or aperture for {method}")
    if method == "mass_proxy":
        if (ap["component"] not in PAIR["members"] or run["variant"] != "SFH16"
                or not isinstance(source, dict) or source.get("map") != "LOGMSTAR"
                or type(source.get("line")) is not int or source["line"] < 1):
            raise ValueError("Expected the member SFH16 map and a regular mass log reference")
        _sha(source.get("regular_log_sha256"))
    if method in REQUIRED and run.get("coverage", {}).get(method) != {}:
        raise ValueError(f"Missing line coverage for {method}")
    if not isinstance(values, dict) or not values:
        raise ValueError("Expected named results")
    for name, value in values.items():
        check_name(name)
        if value is None:
            continue
        if not ap["n_spax"]:
            raise ValueError("Empty aperture cannot have a measurement")
        if isinstance(value, str) and value in ("-inf", "+inf") and name.endswith(("_low", "_high")):
            continue
        if type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError(f"Invalid result {name}")


def result(d, aperture_id, method, recipe, values, *, source, settings=None, diagnostics=None):
    """Index one fit or measurement group once, with named full-precision fields."""
    if aperture_id not in d["apertures"] or not values or not source:
        raise ValueError("Expected a known aperture, named values and a source")
    ap = d["apertures"][aperture_id]
    run = next(r for r in d["runs"].values() if r["run_id"] == ap["run_id"])
    _check_values(ap, run, method, values, source)
    spec = dict(method_id=check_name(method), name=check_name(recipe), settings=settings or {})
    recipe_id = fingerprint(spec)
    d["recipes"][recipe_id] = spec
    row = dict(aperture_id=aperture_id, method_id=method, recipe_id=recipe_id,
               values=values, source=source, diagnostics=diagnostics or {})
    return _insert(d["results"], _key("result", row), row)


def _identity(d, row):
    galaxy = row["galaxy"]
    cube = PAIR["cube"] if galaxy in PAIR["members"] else galaxy
    if galaxy not in d["galaxies"] or "_" in galaxy or row["cube"] != cube:
        raise ValueError("Expected a physical galaxy and its parent cube")
    Run(cube, row["band"])
    identity = dict(galaxy=galaxy, cube=cube, band=row["band"])
    grids = set()
    for column, role in ROLES.items():
        alias = row[column]
        if alias is None:
            identity[column] = None
            continue
        run = d["runs"].get(alias)
        if not run or (run["role"], run["cube"], run["band"]) != (role, cube, row["band"]):
            raise ValueError(f"Wrong run for {column}")
        grids.add((run["bins_sha256"], run["binning_config_sha256"]))
        identity[column] = run["run_id"]
    if len(grids) > 1:
        raise ValueError("The chosen runs do not share spatial bins and their CONFIG")
    return _key("observation", identity)


def _links(d, row):
    """Join on identity and recipe before inspecting values or missing states."""
    links = {}
    for column, spec in FIELDS.items():
        alias = row[spec["run"]]
        found = []
        if alias is not None:
            rid = d["runs"][alias]["run_id"]
            for key, record in d["results"].items():
                ap = d["apertures"][record["aperture_id"]]
                recipe = d["recipes"][record["recipe_id"]]
                if ((ap["run_id"], ap["component"], ap["region"], ap["support"], record["method_id"],
                     recipe["name"]) == (rid, row["galaxy"], spec["region"], spec["support"],
                                          spec["method"], spec["recipe"])
                        and spec["quantity"] in record["values"]):
                    found.append(key)
        if len(found) > 1:
            raise ValueError(f"Ambiguous result for {column}")
        links[column] = found[0] if found else None
    return links


def observe(d, galaxy, band, stellar_run, gas_run, ew_run):
    cube = PAIR["cube"] if galaxy in PAIR["members"] else galaxy
    row = dict(galaxy=galaxy, cube=cube, band=band, stellar_run=stellar_run, gas_run=gas_run, ew_run=ew_run)
    key = _identity(d, row)
    row["links"] = _links(d, row)
    return _insert(d["observations"], key, row)


def _lookup(d, row):
    key = {k: None if np.ma.is_masked(row[k]) else str(row[k]) for k in KEY}
    obs = d["observations"].get(_identity(d, key))
    if obs is None:
        raise ValueError("Table row has no matching observation")
    return obs


def measurement(d, result_id, quantity):
    """Locate any field, including those only present in the companion."""
    rec = d["results"][result_id]
    ap = d["apertures"][rec["aperture_id"]]
    run = next(r for r in d["runs"].values() if r["run_id"] == ap["run_id"])
    fit = Run(run["cube"], run["band"], run["variant"], run["keyword"])
    path = Path("builds") / run["build"] / fit.product_branch / fit.folder / "manifest.json"
    return dict(value=rec["values"][quantity], result_id=result_id, quantity=quantity,
                result=rec, aperture=ap, recipe=d["recipes"][rec["recipe_id"]],
                run=run, manifest=path.as_posix())


def resolve(d, row, column):
    """Follow one ECSV cell to the source scalar or the named result and its lineage."""
    obs = _lookup(d, row)
    galaxy = obs["galaxy"]
    if column in PROPS:
        files = ("new_redshifts",) if column == "z" else WIKIS[1:] if column == "wiki_class" else WIKIS
        return dict(value=d["galaxies"][galaxy][column], galaxy=galaxy, field=column.removeprefix("wiki_"),
                    sources={name: d["inputs"][name] for name in files})
    spec = FIELDS[column]
    alias = obs[spec["run"]]
    key = obs["links"][column]
    if key is None:
        return dict(value=None, reason="no run" if alias is None else "no result")
    return measurement(d, key, spec["quantity"])


def _display(d, obs, name):
    if name in KEY:
        return obs[name]
    if name in PROPS:
        value = d["galaxies"][obs["galaxy"]][name]
        digits = PROPS[name][1]
    else:
        spec = FIELDS[name]
        key = obs["links"][name]
        value = d["results"][key]["values"][spec["quantity"]] if key else None
        digits = spec["decimals"]
    if value is None:
        return None
    if isinstance(value, bool) or not math.isfinite(value):
        raise ValueError(f"Invalid scalar for {name}")
    if name in ("wiki_vel", "wiki_class") and int(value) != value:
        raise ValueError(f"Nonintegral {name}")
    return round(value, digits)


def _table(d):
    table = Table()
    rows = list(d["observations"].values())
    for name in [*KEY, "z", *FIELDS, *list(PROPS)[1:]]:
        data = [_display(d, obs, name) for obs in rows]
        empty = [x is None for x in data]
        # Only the display is rounded. Every source number remains in the index.
        dtype = str if name in KEY else "int16" if name == "wiki_vel" else "float64"
        fill = "" if dtype is str else 0
        table[name] = MaskedColumn([fill if x is None else x for x in data], mask=empty, dtype=dtype)
    return table


def validate(d, table=None):
    """Check all keys, including results not projected into the short table."""
    if (d["profile"] != SPEC["profile"] or d["schema_sha256"] != digest(SCHEMA)
            or not d["observations"] or set(d["inputs"]) != {*WIKIS, "new_redshifts"}):
        raise ValueError("Wrong schema, missing sources or empty catalogue")
    for sha in d["inputs"].values():
        _sha(sha)
    for galaxy, props in d["galaxies"].items():
        if ("_" in galaxy or set(props) != set(PROPS) or props["z"] is None
                or not math.isfinite(props["z"]) or props["z"] <= -1):
            raise ValueError(f"Invalid galaxy properties for {galaxy}")
    runs = {}
    for alias, run in d["runs"].items():
        check_name(alias)
        _check_run(run)
        if run["run_id"] != _key("run", run):
            raise ValueError("Run identity changed")
        _insert(runs, run["run_id"], run)
    for key, ap in d["apertures"].items():
        if (key != _key("aperture", ap) or ap["run_id"] not in runs or ap["region"] not in SPEC["regions"]
                or ap["support"] not in SUPPORTS):
            raise ValueError("Invalid aperture identity")
        _component(runs[ap["run_id"]], ap["component"], ap["segment"])
        for field in ("selected_sha256", "used_sha256"):
            _sha(ap[field])
        if (len(ap["shape"]) != 2 or any(type(n) is not int or n <= 0 for n in ap["shape"])
                or any(type(ap[k]) is not int for k in ("n_spax", "n_bin", "n_selected", "n_unbinned"))
                or not 0 <= ap["n_unbinned"] <= ap["n_spax"] <= ap["n_selected"] <= math.prod(ap["shape"])
                or not 0 <= ap["n_bin"] <= ap["n_spax"] - ap["n_unbinned"]
                or (ap["n_bin"] == 0) != (ap["n_spax"] == ap["n_unbinned"])):
            raise ValueError("Invalid aperture counts")
    for key, spec in d["recipes"].items():
        if key != fingerprint(spec):
            raise ValueError("Changed recipe")
    for key, rec in d["results"].items():
        if (key != _key("result", rec) or rec["aperture_id"] not in d["apertures"]
                or d["recipes"].get(rec["recipe_id"], {}).get("method_id") != rec["method_id"]
                or not rec["source"] or not rec["values"]):
            raise ValueError("Invalid result link")
        ap = d["apertures"][rec["aperture_id"]]
        _check_values(ap, runs[ap["run_id"]], rec["method_id"], rec["values"], rec["source"])
    for key, obs in d["observations"].items():
        if key != _identity(d, obs) or obs["links"] != _links(d, obs):
            raise ValueError("Mismatched observation or measurement link")
    expected = _table(d)
    if table is None:
        return expected
    if table.colnames != expected.colnames or len(table) != len(expected):
        raise ValueError("Different catalogue fields or size")
    seen = set()
    for row in table:
        obs = _lookup(d, row)
        key = _identity(d, obs)
        if key in seen:
            raise ValueError("Duplicate table observation")
        seen.add(key)
        for name in table.colnames:
            want = _display(d, obs, name)
            got = row[name]
            if np.ma.is_masked(got) != (want is None) or (want is not None and got != want):
                raise ValueError(f"Different display value for {obs['galaxy']} {name}")


def _unique(pairs):
    out = {}
    for key, value in pairs:
        _insert(out, key, value)
    return out


def read(folder):
    folder = Path(folder)
    table = Table.read(folder / "integrated.dat", format="ascii.ecsv")
    index = folder / "integrated.json"
    if (table.meta.get("profile") != SPEC["profile"] or table.meta.get("index") != index.name
            or table.meta.get("index_sha256") != digest(index)):
        raise ValueError("Wrong catalogue profile or companion digest")
    d = json.loads(index.read_text(), object_pairs_hook=_unique)
    validate(d, table)
    return table, d


def _aligned(table):
    """Pad the space-delimited ECSV body. Every ID is a single token."""
    stream = StringIO()
    table.write(stream, format="ascii.ecsv")
    header = [s for s in stream.getvalue().splitlines() if s.startswith("#")]
    rows = [table.colnames]
    for row in table:
        fields = []
        for name in table.colnames:
            value = row[name]
            if np.ma.is_masked(value):
                fields.append('""')
            elif name in KEY:
                fields.append(str(value))
            else:
                digits = PROPS[name][1] if name in PROPS else FIELDS[name]["decimals"]
                fields.append(f"{value:.{digits}f}")
        rows.append(fields)
    widths = [max(map(len, col)) for col in zip(*rows, strict=True)]
    for row in rows:
        header.append(" ".join(field.ljust(n) for field, n in zip(row, widths, strict=True)).rstrip())
    return "\n".join(header) + "\n"


def write(d, folder):
    """Write a new private schema example. Refuse either occupied path."""
    table = validate(d)
    index, preview = (Path(folder) / name for name in ("integrated.json", "integrated.dat"))
    if preview.exists():
        raise FileExistsError(preview)
    text = json.dumps(d, allow_nan=False, indent=2)
    with index.open("x") as stream:
        stream.write(text + "\n")
    table.meta.update(profile=d["profile"], index=index.name, index_sha256=digest(index),
                      precision="Display only. Use the index for full precision and provenance.",
                      units="logMstar and logSFR* in log10 solar masses and solar masses/yr. OH_M13 = 12+log10(O/H).",
                      external="z is the adopted galaxy redshift. Wiki FITS inputs declare no units.")
    with preview.open("x") as stream:
        stream.write(_aligned(table))
    saved, checked = read(folder)
    if fingerprint(checked) != fingerprint(d):
        raise ValueError("Changed full-precision index")
    return saved
