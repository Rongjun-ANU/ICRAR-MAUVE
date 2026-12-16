"""Read-only file inventory for the three branches of the MAUVE reference set."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import stat
import warnings
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import yaml
from astropy.io import fits
from astropy.io.fits.verify import VerifyError


# A run describes the wavelength range. Only the fit variant changes for SFH16.
BRANCHES = (
    ("7000", "regular", "v3tk_v7.6.8_7000", 12),
    ("7000", "SFH16", "v3tk_v7.6.8_7000", 16),
    ("8900", "regular", "v3tk_v7.6.8", 23),
)
REPEAT_FIELDS = ("path", "hdu", "keyword", "count", "kind")


@dataclass(frozen=True)
class Slot:
    directory: Path
    run: str
    variant: str
    role: str
    use: str
    consumer: str
    suffixes: tuple[str, ...]

    @property
    def default_name(self):
        if self.role == "observed_cube":
            return self.suffixes[0] + ".gz"
        if self.role in {"config", "run_log"}:
            return self.suffixes[0]
        return self.directory.name + "_" + self.suffixes[0]

    def keyword(self, name):
        """Return the text between the full run ID and suffix, or None on no match."""
        if self.role in {"config", "run_log"}:
            return "" if name == self.default_name else None
        base = name.removesuffix(".gz")
        if self.role == "observed_cube":
            prefix = self.suffixes[0].removesuffix(".fits")
            if base.startswith(prefix) and base.endswith(".fits"):
                return base[len(prefix):-5]
            return None
        prefix = self.directory.name + "_"
        if not base.startswith(prefix):
            return None
        rest = base[len(prefix):]
        for suffix in self.suffixes:
            if rest.lower() == suffix.lower():
                return ""
            if rest.lower().endswith("_" + suffix.lower()):
                return rest[:-len(suffix)-1]
        return None


def expected_slots(cube):
    yield Slot(Path("cubes/v3tk"), "shared", "shared", "observed_cube", "input",
               "Mass.py", (cube + "_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits",))
    for run, variant, folder, _ in BRANCHES:
        refit = variant == "SFH16"
        name = cube + ("_SFH16" if refit else "")
        raw = Path("ngist") / folder / name
        derived = Path("references/further") / folder / name
        yield Slot(raw, run, variant, "config", "input", "Mass.py", ("CONFIG",))
        yield Slot(raw, run, variant, "run_log", "provenance",
                   "Mass.sh presence check" if refit else "Run provenance", ("LOGFILE",))
        yield Slot(raw, run, variant, "sfh_maps", "input", "Mass.py", ("sfh_maps.fits",))
        yield Slot(raw, run, variant, "sfh_weights", "input", "Mass.py",
                   ("sfh_weights.fits", "sfh-weights.fits"))
        yield Slot(derived, run, variant, "mass_reference", "reference",
                   "Mass comparison" if refit else "Mass comparison, SFR+Z.py, proxy_EWHa.py",
                   ("spatial_binning_maps_further.fits",))
        if refit:
            continue
        yield Slot(raw, run, variant, "spatial_binning", "input",
                   "Mass.py (regular and SFH16)" if run == "7000" else "Mass.py",
                   ("spatial_binning_maps.fits",))
        yield Slot(raw, run, variant, "gas_bin", "input", "SFR+Z.py, proxy_EWHa.py fallback",
                   ("gas_bin_maps.fits", "bin_maps.fits"))
        yield Slot(raw, run, variant, "continuum", "input", "proxy_EWHa.py",
                   ("cont_cube.fits", "CONTcube.fits"))
        yield Slot(raw, run, variant, "mask", "optional", "SFR+Z.py", ("mask.fits",))
        yield Slot(raw, run, variant, "kinematics", "context", "nGIST context", ("kin_maps.fits",))
        yield Slot(raw, run, variant, "gas_spaxel", "context", "nGIST context",
                   ("gas_spaxel_maps.fits",))
        yield Slot(derived, run, variant, "gas_reference", "reference",
                   "Gas comparison, proxy_EWHa.py", ("gas_bin_maps_further.fits",))
        yield Slot(derived, run, variant, "ew_reference", "reference",
                   "EW comparison", ("proxy_EW_maps_further.fits",))


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def transfer_records(folder):
    """Require a unique, consistent transfer baseline before reading its paths."""
    manifest = folder / "manifest.json"
    sums = folder / "SHA256SUMS"
    data = json.loads(manifest.read_text())
    if data["id"] != folder.name:
        raise ValueError("Transfer ID differs from the selected directory")
    records = {}
    for row in data["files"]:
        name = row["path"]
        rel = Path(name)
        if (not name or rel.is_absolute() or ".." in rel.parts or rel.as_posix() != name
                or rel in records or not re.fullmatch("[a-f0-9]{64}", row["sha256"])
                or not isinstance(row["bytes"], int) or row["bytes"] < 0 or not row["source"]):
            raise ValueError(f"Invalid or duplicate transfer entry {name!r}")
        records[rel] = row
    checksums = {}
    for line in sums.read_text().splitlines():
        checksum, name = line.split("  ", 1)
        if name in checksums:
            raise ValueError(f"Repeated transfer checksum for {name}")
        checksums[name] = checksum
    if not records or checksums != {p.as_posix(): r["sha256"] for p, r in records.items()}:
        raise ValueError("Transfer manifest and SHA256SUMS disagree")
    return records, {p.name: digest(p) for p in (manifest, sums)}


class ConfigLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep)
        if len(mapping) != len(node.value):
            raise ValueError("Repeated CONFIG mapping key")
        return mapping


def check_config(path, slot):
    cfg = yaml.load(path.read_text(), Loader=ConfigLoader)
    degree = next(m for r, v, _, m in BRANCHES if (r, v) == (slot.run, slot.variant))
    return (cfg["GENERAL"]["RUN_ID"] == slot.directory.name
            and cfg["SFH"]["LMAX"] == int(slot.run) and cfg["SFH"]["MDEG"] == degree)


def fits_headers(path, relative_path, size):
    """Read 2880-byte FITS blocks and skip padded arrays without materialising them."""
    compressed = path.name.endswith(".gz")
    repeats = []
    count = 0
    opener = gzip.open if compressed else open
    with opener(path, "rb") as stream:
        while stream.peek(1):
            start = stream.tell()
            header = fits.Header.fromfile(stream)
            first = "SIMPLE" if count == 0 else "XTENSION"
            if (not header or header.cards[0].keyword != first
                    or "NAXIS" not in header or "BITPIX" not in header
                    or (stream.tell() - start) % 2880):
                raise ValueError("Invalid FITS header")
            for key, n in Counter(header.keys()).items():
                if n < 2:
                    continue
                kind = "commentary"
                if key not in ("COMMENT", "HISTORY", ""):
                    values = {repr(header[key, i]) for i in range(n)}
                    kind = "identical" if len(values) == 1 else "conflicting"
                repeats.append(dict(path=relative_path, hdu=count, keyword=key, count=n, kind=kind))
            length = header.data_size_padded
            end = stream.tell() + length
            if length < 0 or (not compressed and end > size) or stream.seek(length, 1) != end:
                raise ValueError("Truncated FITS array")
            count += 1
    if not count:
        raise ValueError("No FITS HDUs")
    return count, repeats


def inspect_file(path, slot, row):
    """Keep all failures on the row even if only one determines its status."""
    issues = row["issues"]
    repeats = []
    try:
        info = path.lstat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError("Not a regular file")
        row["bytes"] = info.st_size
        row["sha256"] = digest(path)
        if row["expected_sha256"] is not None:
            if row["expected_bytes"] != info.st_size:
                issues.append("size_mismatch")
            if row["expected_sha256"] != row["sha256"]:
                issues.append("sha256_mismatch")
        if info.st_size == 0:
            issues.append("empty")
        elif slot.role == "config":
            if not check_config(path, slot):
                issues.append("config_mismatch")
        elif path.name.lower().endswith((".fits", ".fits.gz")):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                row["hdus"], repeats = fits_headers(path, row["path"], info.st_size)
            if caught:
                issues.append("fits_warning")
                row["detail"] = ", ".join(sorted({w.category.__name__ for w in caught}))
            if any(k["kind"] != "commentary" for k in repeats):
                issues.append("repeated_header_key")
        after = path.lstat()
        if (info.st_ino, info.st_size, info.st_mtime_ns) != (
                after.st_ino, after.st_size, after.st_mtime_ns):
            issues.append("changed_during_read")
    except FileNotFoundError:
        issues.append("missing")
    except (OSError, EOFError, ValueError, TypeError, KeyError, IndexError, OverflowError,
            VerifyError, yaml.YAMLError, zlib.error) as error:
        issues.append("unreadable")
        row["detail"] = type(error).__name__
    return repeats


def status(issues):
    for code in ("missing", "empty", "unreadable"):
        if code in issues:
            return code
    if "changed_during_read" in issues or any(s.endswith("_mismatch") for s in issues):
        return "mismatched"
    if "multiple_candidates" in issues:
        return "ambiguous"
    if "unlisted" in issues or "unexpected_role" in issues:
        return "unverified"
    return "review" if issues else "ok"


def candidates(root, records, cube):
    """Include absent expected roles, transfer-only paths and newly found files."""
    folders = defaultdict(list)
    for slot in expected_slots(cube):
        folders[slot.directory].append(slot)
    if any(p.parent not in folders for p in records):
        raise ValueError("Transfer contains paths outside the selected cube and branches")
    for directory, slots in folders.items():
        folder = root / directory
        if folder.resolve() != folder:
            raise ValueError(f"Linked input directory {directory}")
        listed = {p.name for p in records if p.parent == directory}
        try:
            names = {p.name for p in folder.iterdir()
                     if not p.name.startswith("._") and p.name != ".DS_Store"}
        except FileNotFoundError:
            names = set()
        found = defaultdict(list)
        for name in sorted(names | listed):
            for slot in slots:
                key = slot.keyword(name)
                if key is not None:
                    found[slot].append((name, key))
                    break
            else:
                first = slots[0]
                if first.role == "observed_cube" and not name.startswith(cube + "_"):
                    if name in listed:
                        raise ValueError("Observed cube belongs to another target")
                    continue
                other = Slot(directory, first.run, first.variant, "unexpected", "unknown", "unknown", (name,))
                yield other, directory / name, "", ["unexpected_role"]
        for slot in slots:
            matches = found[slot]
            # A missing transfer path is a gap, never a competing copy on disk.
            present = [(name, key) for name, key in matches if name in names]
            for name, key in matches or [(slot.default_name, "")]:
                issues = []
                if name in names and len(present) > 1:
                    issues.append("multiple_candidates")
                    peers = [n for n, k in present if k == key]
                    if len(peers) > 1:
                        issues.append("repeated_keyword")
                    if any(n.endswith(".gz") != name.endswith(".gz") for n in peers):
                        issues.append("compressed_counterpart")
                yield slot, directory / name, key, issues


def build_inventory(workspace, transfer, cube):
    root = Path(workspace).resolve(strict=True)
    if not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", s) for s in (transfer, cube)):
        raise ValueError("Invalid transfer or cube ID")
    folder = root / "references" / transfer
    if folder.resolve() != folder:
        raise ValueError("Linked transfer directory")
    records, hashes = transfer_records(folder)
    files, repeated = [], []
    for slot, path, keyword, issues in candidates(root, records, cube):
        ref = records.get(path, {})
        group = {"ngist": "ngist", "references": "legacy", "cubes": "observed"}[path.parts[0]]
        if not ref:
            issues.append("unlisted")
        elif ref["role"] != group:
            issues.append("transfer_role_mismatch")
        row = dict(cube=cube, run=slot.run, variant=slot.variant, group=group,
                   role=slot.role, use=slot.use, consumer=slot.consumer, keyword=keyword,
                   path=path.as_posix(), source=ref.get("source", "unrecorded"),
                   expected_bytes=ref.get("bytes"), expected_sha256=ref.get("sha256"),
                   bytes=None, sha256=None, hdus=None, status=None, issues=issues, detail="")
        repeated.extend(inspect_file(root / path, slot, row))
        row["status"] = status(row["issues"])
        files.append(row)
    files.sort(key=lambda r: r["path"])
    return dict(format_version=1, transfer=transfer, transfer_sha256=hashes,
                cube=cube, files=files, repeated_keywords=repeated,
                status_counts=dict(Counter(r["status"] for r in files)),
                total_bytes=sum(r["bytes"] or 0 for r in files))


def write_csv(path, fields, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "|".join(v) if isinstance(v, list) else v for k, v in row.items()})


def write_report(report, output):
    """A new directory and a final checksum list distinguish a finished capture."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    rows = report["files"]
    (output / "manifest.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    write_csv(output / "inventory.csv", rows[0].keys(), rows)
    write_csv(output / "gaps.csv", rows[0].keys(), (r for r in rows if r["status"] != "ok"))
    write_csv(output / "repeated_keywords.csv", REPEAT_FIELDS, report["repeated_keywords"])
    files = ("manifest.json", "inventory.csv", "gaps.csv", "repeated_keywords.csv")
    (output / "SHA256SUMS").write_text("".join(f"{digest(output / f)}  {f}\n" for f in files))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--transfer", required=True, help="Directory ID under references/")
    parser.add_argument("--cube", required=True)
    parser.add_argument("--output", type=Path, required=True, help="New private report directory")
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    out = args.output.resolve()
    if out.exists():
        parser.error("Output already exists")
    if (out.is_relative_to(root) and not out.is_relative_to(root / "references/inventory")):
        parser.error("Inside the workspace, write only under references/inventory/")
    if out.is_relative_to(Path(__file__).resolve().parents[1]):
        parser.error("Keep private inventories outside the checkout")
    report = build_inventory(root, args.transfer, args.cube)
    write_report(report, out)
    print(args.cube, report["total_bytes"], "bytes", report["status_counts"])
    return 0 if set(report["status_counts"]) == {"ok"} else 1


if __name__ == "__main__":
    raise SystemExit(main())
