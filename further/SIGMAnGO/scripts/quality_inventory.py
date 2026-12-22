"""Inventory the leading quality HDUs in the seven private IC3392 files."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, read_fresh
from sigmango.io.provenance import digest
from sigmango.io.schema import imported_gas_name


def distribution(name, data):
    """Report pixel counts in the on-disk convention. Keep signed states distinct."""
    if name == "CONT_HA_NPIX":
        return dict(dtype=data.dtype.name, zero=int(np.sum(data == 0)), maximum=int(data.max()))
    if data.dtype == bool:
        data = data.astype(np.uint8)
    values, counts = np.unique(data, return_counts=True)
    return dict(dtype=data.dtype.name,
                counts={("NaN" if np.isnan(v) else str(v.item())): int(n)
                        for v, n in zip(values, counts, strict=True)})


def inventory(manifest, family):
    sha = digest(manifest)
    product = read_fresh(manifest, family)
    info = json.loads(manifest.read_text())["products"][family]
    fields = {}
    with fits.open(manifest.parent / info["path"]) as hdus:
        for index, hdu in enumerate(hdus[1:], 1):
            section = "quality" if index <= len(info["quality"]) else "measurement"
            if hdu.header["SECTION"] != section:
                raise ValueError(f"Unexpected section for {hdu.name}")
            if section == "quality":
                key = imported_gas_name(hdu.name) if family == "gas" else hdu.name
                entry = distribution(hdu.name, product.images[key])
                if entry["dtype"] != hdu.data.dtype.name:
                    raise ValueError(f"Unexpected stored type for {hdu.name}")
                fields[hdu.name] = dict(hdu=index, **entry)
    if list(fields) != info["quality"] or sha != digest(manifest):
        raise ValueError("Changed field order or manifest")
    return dict(build=product.provenance["build"], manifest=sha, product=info["sha256"],
                pixels=next(iter(product.images.values())).size, fields=fields)


def write_inventory(root, build, stellar, output):
    if output.exists():
        raise FileExistsError(output)
    products = {}
    for label in ("7000", "7000_SFH16", "8900"):
        band, _, variant = label.partition("_")
        run = Run("IC3392", band, variant or "regular")
        layout = Layout.from_workspace(run, root)
        for family in (("stellar",) if variant else ("stellar", "gas", "ewha")):
            expected = stellar if family == "stellar" else build
            manifest = layout.build_dir(expected) / "manifest.json"
            info = inventory(manifest, family)
            if info["build"] != expected:
                raise ValueError(f"Unexpected build for {label} {family}")
            products[f"{label}.{family}"] = info
            print(label, family, len(info["fields"]), "quality images", flush=True)
    with output.open("x") as stream:
        json.dump(dict(script=digest(__file__), products=products), stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--stellar", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_inventory(args.workspace.resolve(strict=True), args.build, args.stellar, args.output)


if __name__ == "__main__":
    main()
