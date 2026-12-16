"""Lossless line and result tables for the local D10-1 integrated catalogue."""

import json
import math
from pathlib import Path

from astropy import units as u
from astropy.table import MaskedColumn, Table
import numpy as np
import yaml

from sigmango.coverage import REQUIRED, WAVELENGTHS
from sigmango.io.inputs import CHECKOUT, ConfigLoader
from sigmango.io.provenance import digest, fingerprint
from sigmango.metallicity.curti20 import METHODS as C20
from sigmango.models.inputs import LINE_NAMES
from sigmango.models.jy22 import ratios_and_covariance
from sigmango.nebular.extinction import calzetti
from sigmango.nebular.lines import FLUX_UNIT, validate_bins
from . import catalogue_schema as cat

SCHEMA = CHECKOUT / "schemas/integrated_tables.yaml"
SPEC = yaml.load(SCHEMA.read_text(), Loader=ConfigLoader)
METHODS = {name: group for group in SPEC["methods"] for name in group["ids"]}
CODES = {"boolean", "integer", "index", "digits", "bits"}
LINE_UNITS = {"wavelength": "Angstrom", "ebv": "mag", "ebv_error": "mag",
              **dict.fromkeys(("raw", "raw_error", "corrected", "corrected_error"), FLUX_UNIT)}
if SPEC["profile"] != cat.SPEC["profile"] or METHODS.keys() != cat.METHODS.keys():
    raise ValueError("Detail and catalogue method registries disagree")


def common_coverage(ap):
    """All six fluxes and all six errors share the validated D10 contributing set."""
    if ap["support"] != "common6":
        raise ValueError("Cannot assume common support for this aperture")
    n = ap["n_spax"]
    return dict(n_flux=n, n_error=n, n_both=n, n_bin=ap["n_bin"], n_error_bin=ap["n_bin"],
                flux_sha256=ap["used_sha256"], error_sha256=ap["used_sha256"])


def coverage(ap, bins, selected, masks):
    """Count already aligned per-line flux and error samples. Only flux defines the union."""
    validate_bins(bins)
    if (not masks or list(bins.shape) != ap["shape"] or selected.shape != bins.shape or selected.dtype != bool
            or cat._pixels(selected) != ap["selected_sha256"] or int(selected.sum()) != ap["n_selected"]):
        raise ValueError("Different grid or selected pixels")
    common = ap["support"] == "common6"
    if common and set(masks) != set(LINE_NAMES):
        raise ValueError("Expected all six common lines")
    binned = np.isfinite(bins) & (bins >= 0)

    def count(mask):
        return int(np.unique(bins[mask & binned]).size)

    union = np.zeros_like(selected)
    rows = {}
    for name, (flux, error) in masks.items():
        if name not in WAVELENGTHS or any(x.shape != bins.shape or x.dtype != bool or (x & ~selected).any()
                                          for x in (flux, error)):
            raise ValueError(f"Invalid masks for {name}")
        union |= flux
        row = dict(n_flux=int(flux.sum()), n_error=int(error.sum()), n_both=int((flux & error).sum()),
                   n_bin=count(flux), n_error_bin=count(error), flux_sha256=cat._pixels(flux),
                   error_sha256=cat._pixels(error))
        if common and row != common_coverage(ap):
            raise ValueError(f"Different common support for {name}")
        rows[name] = row
    if (cat._pixels(union) != ap["used_sha256"] or int(union.sum()) != ap["n_spax"]
            or int((union & ~binned).sum()) != ap["n_unbinned"] or count(union) != ap["n_bin"]):
        raise ValueError("Flux union disagrees with the D10 aperture")
    return rows


def _number(value, *, error=False):
    if value is not None and (isinstance(value, (str, bool)) or not math.isfinite(value) or (error and value < 0)):
        raise ValueError("Expected a finite number, nonnegative uncertainty or null")
    return value


def line_values(line, counts, measurements, correction):
    """Validate the four supplied scalars without replacing missing measurements by zero."""
    raw, raw_error, corrected, corrected_error = measurements
    nf, ne, both = (counts[k] for k in ("n_flux", "n_error", "n_both"))
    if (line not in WAVELENGTHS or correction not in SPEC["correction_states"]
            or not 0 <= both <= min(nf, ne) or not 0 <= counts["n_bin"] <= nf
            or not 0 <= counts["n_error_bin"] <= ne):
        raise ValueError("Invalid line or coverage")
    if (raw is not None and not nf) or (raw_error is not None and not ne):
        raise ValueError("Sum without contributing samples")
    if correction == "ready":
        if ((raw is None) != (corrected is None) or
                (corrected_error is not None and (raw_error is None or corrected is None))):
            raise ValueError("Corrected quantity without usable input")
    elif corrected is not None or corrected_error is not None:
        raise ValueError("Corrected value without a correction")
    state = "no_flux" if not nf else "invalid_raw" if raw is None else "measured"
    errors = "absent" if not ne else "matched" if nf == ne == both else "partial"
    if ne and raw_error is None:
        errors = "missing"
    return dict(line=line, wavelength=WAVELENGTHS[line], **counts, state=state, error_state=errors,
                correction_state=correction, raw=_number(raw), raw_error=_number(raw_error, error=True),
                corrected=_number(corrected), corrected_error=_number(corrected_error, error=True))


def _code(name, scale, value):
    if value is not None:
        if type(value) is not int or not -(2**31) <= value < 2**31:
            raise ValueError(f"Invalid signed code {name}")
        if value != -99 and ((scale == "boolean" and value not in (0, 1))
                             or (scale == "index" and not -1 <= value <= 5)
                             or (scale != "index" and value < 0)
                             or (name == "n_methods" and value > 6)):
            raise ValueError(f"Invalid flag or count {name}")
    return value


def _uncertainty(name, kind, unit, scale, values):
    suffixes = SPEC["uncertainties"][kind]
    keys = [name + suffix for suffix in suffixes]
    error = lower = upper = None
    state, error_unit = "none", None
    if keys:
        state = "missing"
        error_unit = "dex" if scale in ("12+log10", "log10") else unit
        if any(k not in values for k in keys):
            raise ValueError(f"Use explicit null for an unavailable {kind} field of {name}")
        if len(keys) == 1:
            error = _number(values[keys[0]], error=True)
            if error is not None:
                state = "finite"
        else:
            lo, hi = (values[k] for k in keys)
            lower = -math.inf if kind == "ci68" and lo == "-inf" else _number(lo)
            upper = math.inf if kind == "ci68" and hi == "+inf" else _number(hi)
            if lower is not None and upper is not None:
                if lower > upper:
                    raise ValueError("Reversed interval")
                state = "finite" if math.isfinite(lower) and math.isfinite(upper) else "open"
            elif lower is not None or upper is not None:
                state = "partial"
    return dict(uncertainty=kind, error_unit=error_unit, error_state=state,
                error=error, lower=lower, upper=upper), keys


def fields(method, values, diagnostics):
    """Fold errors and interval endpoints into their parent rows. Keep codes as signed integers."""
    specs = METHODS[method]["fields"]
    rows, remaining = [], set(values)
    missing = "solver_failure" if diagnostics.get("failure") else diagnostics.get("status", "missing")
    for name, (unit, scale, kind) in specs.items():
        if name not in values:
            continue
        item = values[name]
        code = scale in CODES
        uncertainty, keys = _uncertainty(name, kind, unit, scale, values)
        state = "recorded" if code else "measured"
        if item is None:
            state = diagnostics.get("missing", {}).get(name, missing)
            if state not in SPEC["missing_states"]:
                raise ValueError(f"Unknown missing state {state}")
        elif code and item == -99:
            state = "not_evaluated"
        rows.append(dict(quantity=name, unit=unit, scale=scale, state=state, **uncertainty,
                         value=None if code else _number(item), code=_code(name, scale, item) if code else None))
        remaining.difference_update([name, *keys])
    if remaining or not rows:
        raise ValueError(f"Unknown or orphaned fields for {method}: {sorted(remaining)}")
    return rows


def _table(kind, rows, **metadata):
    table = Table()
    table.meta.update(profile=SPEC["profile"], tables_version=SPEC["tables_version"], schema_sha256=digest(SCHEMA),
                      primary_key=SPEC["keys"][kind], **metadata)
    for dtype, names in SPEC[kind[:-1] + "_columns"].items():
        for name in names:
            values = [row[name] for row in rows]
            fill = "" if dtype == "str" else 0
            table[name] = MaskedColumn([fill if x is None else x for x in values],
                                       mask=[x is None for x in values], dtype=dtype)
    return table


def _spectrum(ap, key, record):
    cov, data = record["coverage"], record["measurements"]
    src, dust = record["source"], record["correction"]
    cat._sha(src["native_sha256"])
    if (not src["location"] or not data or set(data) != set(cov) or not set(data) <= set(src["available"])
            or ap["support"] in ("rate", "photometry", "light", "mass")):
        raise ValueError("Expected supported native lines on a spectral aperture")
    if ap["support"] == "common6" and (set(data) != set(LINE_NAMES)
                                        or any(c != common_coverage(ap) for c in cov.values())):
        raise ValueError("Inconsistent six-line spectrum")
    state = dust["state"]
    ebv, sigma = _number(dust["ebv"], error=True), _number(dust["ebv_error"], error=True)
    if (dust["law"] != "Calzetti" or not 0 < _number(dust["rv"]) or not 0 < _number(dust["intrinsic"])
            or (state == "ready" and ebv is None) or (ebv is None and sigma is not None)
            or (state == "empty") != (ap["n_spax"] == 0)):
        raise ValueError("Invalid correction or empty-aperture state")
    identity = dict(aperture_id=key, run_id=ap["run_id"], source=src, lines=list(data),
                    law=dust["law"], rv=dust["rv"], intrinsic=dust["intrinsic"],
                    coverage_sha256=fingerprint(cov))
    spectrum_id = fingerprint(identity)
    rows = []
    for line, values in data.items():
        counts = cov[line]
        for k in ("flux_sha256", "error_sha256"):
            cat._sha(counts[k])
        if (counts["n_flux"] > ap["n_spax"]
                or counts["n_flux"] + counts["n_error"] - counts["n_both"] > ap["n_selected"]):
            raise ValueError("Line exceeds the D10 selection")
        row = line_values(line, counts, values, state)
        if row["corrected_error"] is not None and sigma is None:
            raise ValueError("Corrected error without a Balmer uncertainty")
        if ap["support"] == "common6" and state in ("ready", "invalid_corrected"):
            required = values if state == "ready" else values[:2]
            if any(v is None or v <= 0 for v in required):
                raise ValueError("Expected positive common fluxes and errors")
        row.update(spectrum_id=spectrum_id, aperture_id=key, ebv=ebv, ebv_error=sigma,
                   k_lambda=float(calzetti(row["wavelength"], dust["rv"])))
        rows.append(row)
    return spectrum_id, identity, rows


def line_table(d, spectra):
    """One spectrum per D10 aperture in this profile. Share it across inference methods."""
    rows, identities = [], {}
    for key, record in spectra.items():
        spectrum_id, identity, block = _spectrum(d["apertures"][key], key, record)
        identities[spectrum_id] = identity
        rows.extend(block)
    table = _table("lines", rows, spectra=identities, flux_unit=FLUX_UNIT,
                   errors="Independent spaxel quadrature. Repeated BINID covariance omitted.",
                   correction="One correction after summing. Independent flux and reddening terms.")
    for name, unit in LINE_UNITS.items():
        table[name].unit = unit
    table.meta["data_sha256"] = _line_digest(table)
    return table


def _line_digest(table):
    """Include the masks and signed values. Reading in another row order is harmless."""
    rows = [{name: None if np.ma.is_masked(row[name]) else row[name].item()
             for name in table.colnames} for row in table]
    return fingerprint(sorted(rows, key=lambda r: (r["spectrum_id"], r["line"])))


def _spectra_by_aperture(d, lines):
    if (any(lines[name].unit != u.Unit(unit) for name, unit in LINE_UNITS.items())
            or _line_digest(lines) != lines.meta["data_sha256"]):
        raise ValueError("Changed line values, masks or units")
    grouped = {}
    for row in lines:
        key, sid = row["aperture_id"], row["spectrum_id"]
        identity = lines.meta["spectra"].get(sid)
        if (not identity or fingerprint(identity) != sid or identity["aperture_id"] != key
                or identity["run_id"] != d["apertures"][key]["run_id"]):
            raise ValueError("Unresolved spectrum")
        block = grouped.setdefault(key, (sid, row["correction_state"], set()))
        if row["line"] in block[2] or block[:2] != (sid, row["correction_state"]):
            raise ValueError("Duplicate line or mixed corrections")
        block[2].add(row["line"])
    if len(grouped) != len(lines.meta["spectra"]):
        raise ValueError("Missing spectrum")
    for sid, _, names in grouped.values():
        if set(lines.meta["spectra"][sid]["lines"]) != names:
            raise ValueError("Missing spectrum line")
    return grouped


def _check_covariance(lines, sid, entry):
    if (not entry or entry["order"] != ["N2", "S2", "R3"]
            or (entry["unit"], entry["covariance_unit"]) != ("dex", "dex2")):
        raise ValueError("Missing JY22 ratios, covariance or units")
    by_name = {row["line"]: row for row in lines if row["spectrum_id"] == sid}
    ratios, cov = ratios_and_covariance(*([by_name[line][k] for line in LINE_NAMES]
                                           for k in ("raw", "raw_error")))
    for name, numeric in (("ratios", ratios), ("covariance", cov)):
        if np.shape(entry[name]) != numeric.shape or not np.allclose(entry[name], numeric, rtol=1.e-14, atol=0):
            raise ValueError(f"Different raw JY22 {name}")


def _check_lines(method, names, values):
    if method in REQUIRED:
        needed = set(REQUIRED[method])
    elif method in SPEC["strong_lines"] or method == "Combined-C20":
        needed = {"HB4861", "HA6562"}
        if method == "Combined-C20":
            possible = {i for i, tag in enumerate(C20) if set(SPEC["strong_lines"][tag + "-C20"]) <= names}
            count, dominant = values.get("n_methods"), values.get("dominant")
            if (not possible or (count is not None and count > len(possible))
                    or (dominant is not None and dominant >= 0 and dominant not in possible)):
                raise ValueError("Unsupported C20 contributor")
        else:
            needed.update(SPEC["strong_lines"][method])
    else:
        needed = set(LINE_NAMES)
    if not needed <= names:
        raise ValueError(f"Missing lines for {method}: {sorted(needed - names)}")


def result_table(d, lines, *, jy22=None):
    """Join on exact aperture ID. The same raw and corrected line rows serve all three fits."""
    spectra = _spectra_by_aperture(d, lines)
    jy22 = {} if jy22 is None else jy22
    if any(d["results"].get(k, {}).get("method_id") != "jy22" for k in jy22):
        raise ValueError("Orphaned JY22 diagnostics")
    rows = []
    for key, rec in d["results"].items():
        ap, method = rec["aperture_id"], rec["method_id"]
        kind = METHODS[method]["input"]
        sid = None
        failed = False
        diagnostics = dict(rec["diagnostics"])
        if kind != "map":
            if ap not in spectra:
                raise ValueError(f"Missing input spectrum for {method}")
            sid, state, names = spectra[ap]
            _check_lines(method, names, rec["values"])
            failed = state in ("empty", "invalid_raw") or ("corrected" in kind and state != "ready")
            if failed:
                diagnostics.setdefault("status", state)
            if method == "jy22" and (rec["values"].get("valid") == 1 or key in jy22):
                _check_covariance(lines, sid, jy22.get(key))
        items = fields(method, rec["values"], diagnostics)
        if failed and any(r["value"] is not None for r in items):
            raise ValueError(f"Incompatible input state for {method}")
        for row in items:
            row.update(result_id=key, aperture_id=ap, method_id=method, recipe_id=rec["recipe_id"],
                       spectrum_id=sid, input=kind)
            rows.append(row)
    return _table("results", rows, jy22=jy22, result_source="integrated.json / results / result_id")


def _plain(x):
    if np.ma.is_masked(x):
        return None
    if np.isinf(x):
        return "-inf" if x < 0 else "+inf"
    return x.item() if isinstance(x, np.generic) else x


def decode(table):
    """Restore every named D10-1 scalar, including signed limits and integer flags."""
    groups = {}
    for row in table:
        group = groups.setdefault(str(row["result_id"]), {})
        name = str(row["quantity"])
        col = "code" if row["scale"] in CODES else "value"
        cat._insert(group, name, _plain(row[col]))
        suffixes = SPEC["uncertainties"][row["uncertainty"]]
        columns = {0: (), 1: ("error",), 2: ("lower", "upper")}[len(suffixes)]
        for suffix, column in zip(suffixes, columns, strict=True):
            cat._insert(group, name + suffix, _plain(row[column]))
    return groups


def save_table(table, path):
    """Reopen the ECSV and check metadata, masks, types, values and signed zeros."""
    with Path(path).open("x") as stream:
        table.write(stream, format="ascii.ecsv")
    saved = Table.read(path, format="ascii.ecsv")
    _compare(table, saved)
    return saved


def _compare(expected, saved):
    if expected.meta != saved.meta or expected.colnames != saved.colnames:
        raise ValueError("Changed ECSV table layout or metadata")
    for name in expected.colnames:
        left, right = expected[name], saved[name]
        mask = np.ma.getmaskarray(left)
        if (left.unit != right.unit or not np.array_equal(mask, np.ma.getmaskarray(right))
                or (left.dtype.kind != "U" and left.dtype != right.dtype)):
            raise ValueError(f"Changed ECSV type, mask or unit for {name}")
        a, b = np.asarray(left)[~mask], np.asarray(right)[~mask]
        if (not np.array_equal(a, b)
                or (a.dtype.kind == "f" and not np.array_equal(np.signbit(a), np.signbit(b)))):
            raise ValueError(f"Changed ECSV field {name}")


def read_tables(folder):
    """Read a complete local example using its own receipt and its exact D10-1 parent."""
    folder = Path(folder)
    names = ("integrated.dat", "integrated.json", "lines.ecsv", "results.ecsv")
    receipt = (folder / "SHA256SUMS").read_text().splitlines()
    expected = {name: digest(folder / name) for name in (*names, "report.json")}
    if sorted(receipt) != sorted(f"{sha}  {name}" for name, sha in expected.items()):
        raise ValueError("Catalogue receipt mismatch")
    report = json.loads((folder / "report.json").read_text())
    if report["files"] != {k: expected[k] for k in names}:
        raise ValueError("Different catalogue files")
    table, d = cat.read(folder)
    lines, results = [Table.read(folder / name, format="ascii.ecsv") for name in names[2:]]
    for data in (lines, results):
        if (data.meta["schema_sha256"] != digest(SCHEMA) or data.meta["profile"] != d["profile"]
                or data.meta["tables_version"] != SPEC["tables_version"]
                or data.meta["index_sha256"] != expected["integrated.json"]):
            raise ValueError("Incompatible catalogue or schema")
    rebuilt = result_table(d, lines, jy22=results.meta["jy22"])
    rebuilt.meta["index_sha256"] = expected["integrated.json"]
    _compare(rebuilt, results)
    if fingerprint(decode(results)) != fingerprint({key: r["values"] for key, r in d["results"].items()}):
        raise ValueError("Lost or altered D10 quantities")
    return table, d, lines, results
