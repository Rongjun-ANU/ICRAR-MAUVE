"""Offline selection and verified copying between idle, operator-controlled trees."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from astropy.io import fits

from sigmango import Run
from sigmango.io.inputs import CHECKOUT, checked_directory, overlaps, require_file
from sigmango.io.provenance import digest


def allowed(run, recipient, modules=(), export=None):
    """Return exact run-relative choices grouped by logical product."""
    if recipient == "export":
        if modules or not export or Path(export).name != export or not export.startswith(run.cube + "_"):
            raise ValueError("Specify a single requested cube export")
        if not export.endswith((".fits", ".fits.gz")) or "further" in export.lower():
            raise ValueError("Expected a standalone FITS export")
        return [(export,)]
    if export:
        raise ValueError("Export name only applies to export")
    if recipient == "backup":
        valid = {"stellar"} if run.variant == "SFH16" else {"stellar", "gas", "ewha"}
        if not modules or not set(modules) <= valid or len(set(modules)) != len(modules):
            raise ValueError("Choose the exact native modules in one private build")
        return [("manifest.json",), *((f"{run.run_id}_{m}.fits",) for m in modules)]
    if recipient != "original" or modules or run.keyword:
        raise ValueError("Original retrieval supports untagged runs only")

    # Mirror the two Setonix upload selectors. A refit also needs the regular
    # CONFIG and binning, but never a second copy of the regular gas maps.
    groups = []

    def add(owner, *names):
        groups.append(tuple(f"{owner.branch}/{owner.folder}/{name}{suffix}"
                            for name in names for suffix in (("", ".gz") if name.endswith(".fits") else ("",))))

    add(run, "CONFIG")
    add(run, "LOGFILE")
    add(run, run.run_id + "_sfh_maps.fits")
    add(run, run.run_id + "_sfh_weights.fits", run.run_id + "_sfh-weights.fits")
    if run.variant == "SFH16":
        add(run.binning_run, "CONFIG")
    else:
        for role in ("mask", "kin_maps", "gas_spaxel_maps"):
            add(run, f"{run.cube}_{role}.fits")
        add(run, run.cube + "_gas_bin_maps.fits", run.cube + "_gas_BIN_maps.fits")
        add(run, run.cube + "_cont_cube.fits", run.cube + "_CONTcube.fits")
    add(run.binning_run, run.cube + "_spatial_binning_maps.fits")
    return groups


def inventory(root, groups):
    """Enumerate rejected entries without following symlinks or hashing extras."""
    root = checked_directory(root)
    if not root.is_dir():
        raise NotADirectoryError(root)
    entries = {}
    pending = [root]
    while pending:
        for path in pending.pop().iterdir():
            if not path.is_symlink() and path.is_dir():
                pending.append(path)
            else:
                entries[path.relative_to(root).as_posix()] = path
    selected = {}
    for group in groups:
        hits = [p for p in group if p in entries]
        if len(hits) != 1:
            raise ValueError(f"Expected exactly one {group}, found {hits}")
        name, = hits
        path = require_file(entries.pop(name))
        selected[name] = {"bytes": path.stat().st_size, "sha256": digest(path)}
    return selected, sorted(entries)


def proposal(root, run, recipient, *, modules=(), export=None):
    groups = allowed(run, recipient, modules, export)
    files, rejected = inventory(root, groups)
    if recipient == "export":
        with fits.open(root / export, memmap=False) as hdus:
            hdus.verify("exception")
            region = hdus[0].header.get("REGION")
            if (len(hdus) < 4 or hdus[0].data is not None or not region
                    or hdus[1].name != region or hdus[1].header.get("MASKTRUE") != 1
                    or hdus[2].name != "BINID"
                    or any(h.verify_checksum() != 1 or h.verify_datasum() != 1 for h in hdus)):
                raise ValueError("Expected a verified regional export")
    return dict(run=asdict(run), recipient=recipient, files=files), rejected


def transfer(root, destination, run, recipient, approved, *, modules=(), export=None):
    """Use a fresh version directory. Never modify or replace an existing version."""
    root = checked_directory(root)
    destination = checked_directory(destination)
    if any(overlaps(destination, p) for p in (root, CHECKOUT)):
        raise ValueError("Keep destination outside inputs and checkout")
    if destination.exists():
        raise FileExistsError(destination)
    groups = allowed(run, recipient, modules, export)
    receipt, rejected = proposal(root, run, recipient, modules=modules, export=export)
    if receipt != approved:
        raise ValueError("Selection, size or SHA-256 differs from approved receipt")
    files = receipt["files"]
    if recipient == "backup":
        from sigmango import read_fresh
        doc = json.loads((root / "manifest.json").read_text())
        if set(doc["products"]) != set(modules) or Run(**doc["provenance"]["run"]) != run:
            raise ValueError("Expected the complete selected build")
        for module in modules:
            read_fresh(root / "manifest.json", module)
    with TemporaryDirectory(dir=destination.parent, prefix=".transfer-") as tmp:
        stage = Path(tmp) / "payload"
        for name in files:
            source = require_file(root / name)
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            with source.open("rb") as stream, target.open("xb") as out:
                shutil.copyfileobj(stream, out)
        if inventory(stage, groups) != (files, []):
            raise ValueError("Staged size or SHA-256 mismatch")
        destination.mkdir(mode=0o700)
        stage.rename(destination / "payload")
    return rejected


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipient", choices=("original", "backup", "export"))
    parser.add_argument("root", type=Path)
    parser.add_argument("cube")
    parser.add_argument("--band", required=True)
    parser.add_argument("--variant", required=True)
    parser.add_argument("--keyword", default="")
    parser.add_argument("--module", action="append", default=[])
    parser.add_argument("--export")
    parser.add_argument("--approved", type=Path)
    parser.add_argument("--destination", type=Path)
    args = parser.parse_args(argv)
    if bool(args.approved) != bool(args.destination):
        parser.error("Supply both --approved and --destination to copy")
    run = Run(args.cube, args.band, args.variant, args.keyword)
    options = dict(modules=args.module, export=args.export)
    if args.destination:
        approved = json.loads(require_file(args.approved).read_text())
        rejected = transfer(args.root, args.destination, run, args.recipient, approved, **options)
        print(json.dumps({"verified": approved, "rejected": rejected}, indent=2))
    else:
        receipt, rejected = proposal(checked_directory(args.root), run, args.recipient, **options)
        print(json.dumps({"proposed": receipt, "rejected": rejected}, indent=2))


if __name__ == "__main__":
    main()
