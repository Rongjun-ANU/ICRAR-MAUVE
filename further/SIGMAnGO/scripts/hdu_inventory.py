"""Inventory paired P0 FITS images, tables, stored codes and spatial support."""

import argparse
import gzip
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits
from astropy.wcs import WCS as FitsWCS

from .inventory import digest, write_csv
from .reference_pairs import build_pairs, verified_file
from .reference_support import BPT_LINES, binned_values, line_states, regions


TYPES = {8: "u1", 16: ">i2", 32: ">i4", 64: ">i8", -32: ">f4", -64: ">f8"}
COUNTS = ("finite", "nan", "posinf", "neginf", "blanks")
CHUNK = 8 * 1024 * 1024
WCS = re.compile(
    r"(?:WCSAXES|WCSNAME|RADESYS|RADECSYS|EQUINOX|LONPOLE|LATPOLE|SPECSYS|"
    r"SSYSOBS|VELOSYS|RESTFRQ|RESTWAV|(?:CTYPE|CNAME|CRVAL|CRPIX|CUNIT|CDELT|CROTA)\d+|"
    r"(?:CD|PC|PS|PV)\d+_\d+|(?:A|B|AP|BP)_(?:ORDER|\d+_\d+))[A-Z]?"
)


class HashedInput(io.FileIO):
    """Hash the physical file as the outer buffer reads it, before decompression."""

    def __init__(self, path):
        super().__init__(path, "rb")
        self.sha = hashlib.sha256()

    def readinto(self, buffer):
        n = super().readinto(buffer)
        self.sha.update(memoryview(buffer)[:n])
        return n


def read_exact(stream, n):
    data = stream.read(n)
    if len(data) != n:
        raise ValueError(f"Truncated FITS block ({len(data)} of {n} bytes)")
    return data


def samples(data, blank=None, scale=1, zero=0):
    """Test integer BLANK before scaling. Keep raw integers exact for flag counts."""
    values = data.ravel()
    if blank is not None and values.dtype.kind in "iu":
        values = values[values != blank]
    if scale != 1 or zero != 0:
        values = values.astype("f8") * scale + zero
    finite = np.isfinite(values)
    counts = dict(finite=int(finite.sum()), nan=int(np.isnan(values).sum()),
                  posinf=int(np.isposinf(values).sum()), neginf=int(np.isneginf(values).sum()),
                  blanks=data.size - values.size)
    return counts, values, finite


def add_codes(hist, values):
    unique, counts = np.unique(values, return_counts=True)
    hist.update(dict(zip(unique.tolist(), counts.tolist())))


def table_fields(header, payload):
    """The P0 binary tables have fixed-width numeric columns."""
    table = fits.BinTableHDU.fromstring(header.tostring().encode("ascii") + payload)
    for i in range(1, header["TFIELDS"] + 1):
        field = {key.lower(): header.get(f"{key}{i}") for key in
                 ("TFORM", "TUNIT", "TDIM", "TSCAL", "TZERO", "TNULL")}
        field.update(position=i, column=header[f"TTYPE{i}"])
        data = table.data.field(i - 1)
        if data.dtype.kind not in "iuf" or (field["tnull"] is not None and
                                           (field["tscal"] is not None or field["tzero"] is not None)):
            raise ValueError(f"Unsupported column encoding {field}")
        counts, values, finite = samples(data, field["tnull"])
        field.update(elements=data.size, **counts)
        hist = Counter()
        if data.dtype.kind in "iu":
            add_codes(hist, values[finite])
        yield field, hist


def scan_hdu(stream, header, row, report, collect):
    axes = [header[f"NAXIS{i+1}"] for i in range(header["NAXIS"])]
    kind = header.get("XTENSION", "PRIMARY")
    if (kind not in {"PRIMARY", "IMAGE", "BINTABLE"} or header.get("GROUPS")
            or header.get("ZIMAGE") or header.get("GCOUNT", 1) != 1 or header.get("PCOUNT", 0)):
        raise ValueError(f"Unsupported P0 HDU encoding at {row}")
    table = kind == "BINTABLE"
    size = header.data_size
    bitpix = header["BITPIX"]
    dtype = np.dtype(TYPES[bitpix])
    wcs = {k: header[k] for k in header if WCS.fullmatch(k)}
    signature = hashlib.sha256(json.dumps(wcs, sort_keys=True).encode()).hexdigest() if wcs else None
    row.update(kind=kind, naxis=len(axes), shape="x".join(map(str, reversed(axes))),
               bitpix=bitpix, dtype=None if table else dtype.name, data_bytes=size,
               elements=None if table else size // dtype.itemsize,
               bscale=header.get("BSCALE"), bzero=header.get("BZERO"), blank=header.get("BLANK"),
               bunit=header.get("BUNIT"), wcs_sha256=signature,
               axes="|".join(str(header.get(f"CTYPE{i+1}", "")) for i in range(len(axes))),
               data_sha256=None, **dict.fromkeys(COUNTS))
    key = {k: row[k] for k in ("file_id", "index", "extname")}
    sha = hashlib.sha256()
    codes = {}
    if table:
        payload = read_exact(stream, header.data_size_padded)
        sha.update(payload[:size])
        for field, hist in table_fields(header, payload):
            report["columns"].append(dict(**key, **field))
            codes[field["column"]] = hist
    elif size:
        totals, hist = Counter(), Counter()
        for start in range(0, size, CHUNK):
            data = read_exact(stream, min(CHUNK, size - start))
            sha.update(data)
            raw = np.frombuffer(data, dtype)
            counts, values, finite = samples(raw, row["blank"], header.get("BSCALE", 1),
                                             header.get("BZERO", 0))
            totals.update(counts)
            if bitpix > 0 or (row["extname"] or "").upper() in {
                    "BINID", "BIN_ID", "NII_HA_BPT", "SII_HA_BPT"}:
                add_codes(hist, values[finite])
            if collect and len(axes) == 2:
                keep = np.zeros(raw.size, bool)
                keep[raw != row["blank"] if row["blank"] is not None and bitpix > 0
                     else slice(None)] = finite
                collect(row, start // dtype.itemsize, keep)
        read_exact(stream, header.data_size_padded - size)
        if sum(totals.values()) != row["elements"]:
            raise ValueError(f"Unaccounted samples at {key}")
        row.update(totals)
        codes[""] = hist
    for column, hist in codes.items():
        report["codes"].extend(dict(**key, column=column, value=v, count=n)
                               for v, n in sorted(hist.items()))
    if size:
        row["data_sha256"] = sha.hexdigest()


def scan_file(path, file_id, expected_sha256, collect=None):
    report = dict(hdus=[], headers=[], columns=[], codes=[])
    seen = Counter()
    with ExitStack() as stack:
        raw = stack.enter_context(HashedInput(path))
        stream = stack.enter_context(io.BufferedReader(raw, buffer_size=1024 * 1024))
        if path.name.endswith(".gz"):
            stream = stack.enter_context(gzip.GzipFile(fileobj=stream, mode="rb"))
        while stream.peek(1):
            index = len(report["hdus"])
            start = stream.tell()
            header = fits.Header.fromfile(stream)
            if ((stream.tell() - start) % 2880 or not header
                    or header.cards[0].keyword != ("XTENSION" if index else "SIMPLE")):
                raise ValueError(f"Invalid FITS header at {file_id}[{index}]")
            name = header.get("EXTNAME")
            version = header.get("EXTVER", 1)
            key = (name.upper() if name else "", version)
            seen[key] += 1
            row = dict(file_id=file_id, index=index, extname=name, extver=header.get("EXTVER"),
                       version=version, occurrence=seen[key])
            report["headers"].append(header.tostring())
            scan_hdu(stream, header, row, report, collect)
            report["hdus"].append(row)
        if not report["hdus"] or raw.sha.hexdigest() != expected_sha256:
            raise ValueError(f"Empty FITS or SHA-256 mismatch at {file_id}")
    return report


def inputs(root, inventory_id):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", inventory_id):
        raise ValueError("Invalid inventory ID")
    inv = root / "references/inventory" / inventory_id
    pairs = root / "references/pairings" / inventory_id
    manifest = json.loads(verified_file(inv, "manifest.json").read_text())
    saved = yaml.safe_load(verified_file(pairs, "pairings.yaml").read_text())
    expected = build_pairs(manifest["cube"], manifest["files"])
    anchor = digest(inv / "SHA256SUMS")
    if (saved["cube"] != expected["cube"] or saved["files"] != expected["files"]
            or saved["records"][str(inv.relative_to(root))] != anchor):
        raise ValueError("Pairings disagree with file inventory")
    counts = {r["path"]: r["hdus"] for r in manifest["files"]}
    files = {}
    for file_id, info in saved["files"].items():
        if info["role"] in {"run_log", "config"}:
            continue
        path = root / info["path"]
        if (path.resolve() != path or not path.is_file() or path.stat().st_size != info["bytes"]
                or not counts[info["path"]]):
            raise ValueError(f"Invalid input {file_id}")
        files[file_id] = dict(info, hdus=counts[info["path"]])
    return dict(cube=manifest["cube"], inventory=inventory_id, inventory_sha256=anchor,
                pairings_sha256=digest(pairs / "SHA256SUMS"), files=files)


def scan(root, reference):
    """Keep only packed finite footprints in memory for subsequent spatial counts."""
    reports, footprints = {}, {}
    for file_id, info in reference["files"].items():
        path = root / info["path"]
        before = path.stat()
        print(f"Reading {file_id}", flush=True)

        def remember(row, offset, finite):
            key = (row["file_id"], row["index"])
            if offset == 0:
                footprints[key] = np.empty((row["elements"] + 7) // 8, dtype="u1")
            packed = np.packbits(finite)
            footprints[key][offset // 8:offset // 8 + packed.size] = packed

        report = scan_file(path, file_id, info["sha256"], remember)
        after = path.stat()
        if (len(report["hdus"]) != info["hdus"] or before.st_size != after.st_size
                or before.st_mtime_ns != after.st_mtime_ns or before.st_ino != after.st_ino):
            raise ValueError(f"Changed file or HDU count for {file_id}")
        reports[file_id] = report
    return reports, footprints


def compare(left, right):
    """An inserted line moves indices. Match field names, version and occurrence."""
    def fields(rows):
        return {((r["extname"] or "").upper(), r["version"], r["occurrence"]): r
                for r in rows}

    a, b = fields(left), fields(right)
    properties = ("extname", "extver", "kind", "shape", "bitpix", "bscale", "bzero", "blank",
                  "bunit", "wcs_sha256")
    for key in dict.fromkeys([*a, *b]):
        x, y = a.get(key, {}), b.get(key, {})
        both = bool(x and y)
        same = None
        if both and x["data_sha256"] and y["data_sha256"]:
            same = x["data_sha256"] == y["data_sha256"]
        yield dict(left_id=left[0]["file_id"], right_id=right[0]["file_id"], name=key[0],
                   version=key[1], occurrence=key[2], left_index=x.get("index"),
                   right_index=y.get("index"), side="both" if both else "left" if x else "right",
                   same_bytes=same, changed=[p for p in properties if both and x[p] != y[p]])


def comparisons(reports):
    for other in ("8900", "7000_SFH16"):
        for file_id in reports:
            branch, role = file_id.split(".")
            if branch == other:
                yield from compare(reports[f"7000.{role}"]["hdus"], reports[file_id]["hdus"])
    for run in ("7000", "8900", "7000_SFH16"):
        raw = run.split("_")[0]
        yield from compare(reports[f"{raw}.spatial_binning"]["hdus"],
                           reports[f"{run}.mass_reference"]["hdus"])
        if run == raw:
            yield from compare(reports[f"{run}.gas_bin"]["hdus"],
                               reports[f"{run}.gas_reference"]["hdus"])


def duplicates(rows):
    """Return groups of matching storage. WCS, units and semantics still need review."""
    groups = defaultdict(list)
    for r in rows:
        if r["data_sha256"] and r["kind"] != "BINTABLE":
            key = tuple(r[k] for k in ("data_sha256", "shape", "bitpix", "bscale", "bzero", "blank"))
            groups[key].append(r)
    for group in groups.values():
        if len(group) > 1:
            for row in group:
                yield {k: row[k] for k in ("data_sha256", "file_id", "index", "extname",
                                            "finite", "bunit", "wcs_sha256")}


def map_support(rows, footprints, masks):
    """Count finite pixels in independent masks. Test only regional line support here."""
    counts, checks = [], []
    maps = {}
    for row in rows:
        if row["naxis"] != 2 or row["kind"] == "BINTABLE" or not row["elements"]:
            continue
        shape = tuple(map(int, row["shape"].split("x")))
        if any(m.shape != shape for m in masks.values()):
            raise ValueError(f"Selection shape mismatch in {row['file_id']}")
        key = row["file_id"], row["index"]
        finite = np.unpackbits(footprints[key], count=row["elements"]).reshape(shape).view(bool)
        if finite.sum() != row["finite"]:
            raise ValueError(f"Footprint count mismatch at {key}")
        info = {k: row[k] for k in ("file_id", "index", "extname", "finite")}
        info.update({k + "_finite": int((finite & mask).sum()) for k, mask in masks.items()})
        counts.append(info)
        name = (row["extname"] or "").upper()
        if row["file_id"].endswith(".gas_reference") and "_FLUX_" in name:
            if name in maps:
                raise ValueError(f"Ambiguous line {name}")
            maps[name] = finite
    for name, finite in maps.items():
        match = re.fullmatch(r"(.+_FLUX(?:_ERR)?_CORR)_(HII|SF)", name)
        if match:
            base, region = match.groups()
            expected = masks[region] & maps[base]
            checks.append(dict(file_id=rows[0]["file_id"], name=name, region=region,
                               selected=int(masks[region].sum()), expected=int(expected.sum()),
                               observed=int(finite.sum()), missing=int((expected & ~finite).sum()),
                               extra=int((finite & ~expected).sum())))
    return counts, checks


def read_maps(root, reference, reports, run):
    """Reopen a small subset for detection and classification. Verify every payload used."""
    arrays = {}
    required = {line + suffix for line in BPT_LINES
                for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR")}
    for role in ("mass_reference", "mask", "gas_bin", "gas_reference"):
        key = f"{run}.{role}"
        path = root / reference["files"][key]["path"]
        with fits.open(path, mode="readonly", memmap=True, do_not_scale_image_data=True) as opened:
            for row in reports[key]["hdus"]:
                name = (row["extname"] or "").upper()
                if not ((role == "mass_reference" and name == "BINID")
                        or (role == "mask" and name == "MASKFILE")
                        or (role == "gas_bin" and re.fullmatch(r".+_FLUX(?:_ERR)?", name))
                        or (role == "gas_reference" and (name in required or
                            (row["elements"] and row["bitpix"] > 0)))):
                    continue
                if name in arrays or any(row[p] is not None for p in ("blank", "bscale", "bzero")):
                    raise ValueError(f"Ambiguous or scaled selection input {key} {name}")
                hdu = opened[row["index"]]
                data = hdu.data
                if hdu.name != name or hashlib.sha256(data.tobytes()).hexdigest() != row["data_sha256"]:
                    raise ValueError(f"Changed selection input {key} {name}")
                arrays[name] = np.array(data["MASK"] if role == "mask" else data)
    return arrays


def check_grids(reports):
    """Compare native longitude/latitude at fixed pixels. Keep omitted frames explicit."""
    grids = {}
    base = None
    for report in reports.values():
        for row, text in zip(report["hdus"], report["headers"], strict=True):
            if not row["elements"]:
                continue
            signature = row["wcs_sha256"]
            height, width = map(int, row["shape"].split("x")[-2:])
            if not signature:
                raise ValueError(f"No coordinate grid in {row['file_id']}[{row['index']}]")
            if signature in grids:
                if (height, width) != grids[signature]["shape_yx"]:
                    raise ValueError("Mismatched spatial grid shape")
                grids[signature]["images"] += 1
                continue
            hdr = fits.Header.fromstring(text)
            cards = {k: hdr[k] for k in hdr if WCS.fullmatch(k)}
            cel = FitsWCS(fits.Header(cards)).celestial
            if cel.pixel_n_dim != 2:
                raise ValueError("Expected a celestial grid")
            if base is None:
                points = [[x, y] for x in (0, (width-1)/2, width-1)
                          for y in (0, (height-1)/2, height-1)]
                points.append((cel.wcs.crpix - 1).tolist())
                base = cel.all_pix2world(points, 0)
                shape = (height, width)
            offset = float(np.max(np.abs(cel.all_pix2world(points, 0) - base)))
            if (height, width) != shape or not np.isfinite(offset) or offset > 1e-10:
                raise ValueError(f"Spatial grid differs at {row['file_id']}[{row['index']}]")
            grids[signature] = dict(wcs_sha256=signature, cards=cards, shape_yx=shape, images=1,
                                    radesys=hdr.get("RADESYS"), equinox=hdr.get("EQUINOX"),
                                    max_axis_difference_deg=offset, points_xy_zero_based=points)
    return list(grids.values())


def select(run, report, arrays):
    """Reconstruct the two selection schemes, the exact BPT classes and line detections."""
    primary = fits.Header.fromstring(report["headers"][0])
    if primary["BPTMODE"] != "both":
        raise ValueError("Only the frozen two-diagram mode is supported")
    bins = arrays["BINID"]
    mask = arrays["MASKFILE"]
    if mask.size != bins.size or not np.isin(mask, (0, 1)).all():
        raise ValueError("Expected a binary MASKFILE with one row per pixel")
    keep = mask.reshape(bins.shape) == 0
    valid = np.isfinite(bins) & (bins >= 0)
    states, detections = {}, []
    for key in sorted(k for k in arrays if k.endswith("_FLUX")):
        line = key.removesuffix("_FLUX")
        flux = binned_values(bins, arrays[key], keep)
        err = binned_values(bins, arrays[key + "_ERR"], keep)
        state = line_states(flux, err, primary["CUT_SN"], primary["NOISE"])
        states[line] = state
        detections.append(dict(run=run, line=line, pixels=int(bins.size),
                               cut_sn=primary["CUT_SN"], noise=primary["NOISE"],
                               **{k: int(v.sum()) for k, v in state.items()},
                               neither=int((~(state["good"] | state["bad"])).sum())))
    flux = {line: arrays[line + "_FLUX_CORR"] for line in BPT_LINES}
    error = {line: arrays[line + "_FLUX_ERR_CORR"] for line in BPT_LINES}
    gas, exact = regions(states, flux, error)
    masks = dict(KEEP=keep, VALID_BIN=valid, **gas)
    for row in detections:
        for label in ("HII", "SF"):
            row[label + "_detected"] = int((gas[label] & states[row["line"]]["detected"]).sum())
    evidence = dict(pixels=int(bins.size), selections={k: int(v.sum()) for k, v in masks.items()},
                    HII_outside_SF=int((gas["HII"] & ~gas["SF"]).sum()),
                    NONHII_and_UPPER=int((gas["NONHII"] & gas["UPPER"]).sum()),
                    NONSF_and_UPPER=int((gas["NONSF"] & gas["UPPER"]).sum()),
                    keep_bin_disagreements=int((keep != valid).sum()),
                    class_disagreements={k: int((v != arrays[k]).sum()) for k, v in exact.items()})
    code_counts = []
    for row in report["hdus"]:
        if row["bitpix"] <= 0 or not row["elements"]:
            continue
        arr = arrays[row["extname"]]
        for value in np.unique(arr):
            code = arr == value
            code_counts.append(dict(run=run, index=row["index"], extname=row["extname"],
                                    value=int(value), pixels=int(code.sum()),
                                    HII=int((code & gas["HII"]).sum()), SF=int((code & gas["SF"]).sum())))
    return masks, evidence, detections, code_counts


def gas_changes(diffs, reports):
    """Locate the gas-only additions or losses and identify fields present in nGIST."""
    changes = []
    for d in diffs:
        if (d["left_id"], d["right_id"]) != ("7000.gas_reference", "8900.gas_reference"):
            continue
        side = d["side"]
        if side == "both":
            continue
        run = d[side + "_id"].split(".")[0]
        row = reports[d[side + "_id"]]["hdus"][d[side + "_index"]]
        raw = reports[run + ".gas_bin"]["hdus"]
        match = [r for r in raw if (r["extname"], r["version"], r["occurrence"]) ==
                 (row["extname"], row["version"], row["occurrence"])]
        origin = "derived"
        if match:
            origin = "nGIST" if match[0]["data_sha256"] == row["data_sha256"] else "changed"
        line, _, quantity = d["name"].partition("_")
        changes.append(dict(run=run, index=row["index"], extname=row["extname"],
                            line=line, quantity=quantity, origin=origin,
                            finite=row["finite"], bunit=row["bunit"]))
    return changes


def summarise(root, reference, reports, footprints):
    grids = check_grids(reports)
    rows = [r for v in reports.values() for r in v["hdus"]]
    summary = dict(format_version=1, **reference, hdus=len(rows), maps_2d=len(footprints),
                   cubes=sum(r["naxis"] == 3 for r in rows),
                   tables=sum(r["kind"] == "BINTABLE" for r in rows),
                   empty_hdus=sum(r["data_bytes"] == 0 for r in rows), runs={})
    diffs = list(comparisons(reports))
    changes = gas_changes(diffs, reports)
    tables = dict(hdus=rows, columns=[r for v in reports.values() for r in v["columns"]],
                  comparisons=diffs, gas_difference=changes, duplicates=list(duplicates(rows)),
                  codes=[], bin_ids=[], support=[], line_support=[], gas_codes=[], detections=[])
    for v in reports.values():
        for r in v["codes"]:
            name = "bin_ids" if r["extname"] in {"BINID", "BIN_ID"} else "codes"
            tables[name].append(r)
    for run in ("7000", "8900"):
        key = run + ".gas_reference"
        arrays = read_maps(root, reference, reports, run)
        masks, evidence, detections, codes = select(run, reports[key], arrays)
        tables["detections"].extend(detections)
        tables["gas_codes"].extend(codes)
        for file_id, report in reports.items():
            if not file_id.startswith((run + ".", run + "_SFH16.")):
                continue
            counts, checks = map_support(report["hdus"], footprints, masks)
            tables["support"].extend(counts)
            tables["line_support"].extend(checks)
        gas = reports[key]["hdus"]
        line_checks = [r for r in tables["line_support"] if r["file_id"] == key]
        sfr = {}
        for row in gas:
            name = row["extname"] or ""
            for prefix in ("LOGSFR_SURFACE_DENSITY_", "HALPHA_SFR_CORR_"):
                if name.startswith(prefix) and name[len(prefix):] in masks:
                    target = masks[name[len(prefix):]]
                    finite = np.unpackbits(footprints[key, row["index"]], count=target.size)
                    sfr[name] = int((finite.reshape(target.shape) != target).sum())
        evidence.update(gas_hdus=len(gas), empty_maps=sum(r["finite"] == 0 for r in gas),
                        line_maps=len(line_checks), sfr_support_disagreements=sfr,
                        missing=sum(r["missing"] for r in line_checks),
                        extra=sum(r["extra"] for r in line_checks))
        summary["runs"][run] = evidence
    headers = {k: v["headers"] for k, v in reports.items()}
    return {"summary": summary, "headers": headers, "grids": grids}, tables


def write_report(output, documents, tables):
    """Use an exclusive directory and create SHA256SUMS last."""
    output.mkdir(parents=True, exist_ok=False)
    paths = []
    for key, obj in documents.items():
        path = output / (key + ".json")
        path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
        paths.append(path)
    for key, rows in tables.items():
        if rows:
            path = output / (key + ".csv")
            write_csv(path, rows[0].keys(), rows)
            paths.append(path)
    (output / "SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in paths))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True, help="Shared P0.3 and P0.4 record ID")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    out = args.output.resolve()
    if (out.exists() or out.is_relative_to(Path(__file__).resolve().parents[1])
            or (out.is_relative_to(root) and not out.is_relative_to(root / "references/hdus"))):
        parser.error("Choose a new private report directory outside the inputs and checkout")
    reference = inputs(root, args.inventory)
    reports, footprints = scan(root, reference)
    documents, tables = summarise(root, reference, reports, footprints)
    write_report(out, documents, tables)
    print(f"Wrote {len(tables['hdus'])} HDUs from {len(reports)} files to {out}")


if __name__ == "__main__":
    main()
