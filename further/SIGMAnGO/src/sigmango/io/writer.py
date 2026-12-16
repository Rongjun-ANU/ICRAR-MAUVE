"""Stage, verify and publish a private Hα trial. Existing builds are immutable."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from .legacy import PROFILE, celestial, specs
from .provenance import digest, primary_header
from .reader import read_trial


def write_fits(path, product, schema):
    record = product.provenance
    hdus = [fits.PrimaryHDU(header=primary_header(record))]
    grid = celestial(product.grid)
    for name, (dtype, unit, scale, physical) in specs(schema, record["run"]).items():
        data = product.images[name]
        image = fits.ImageHDU(data.astype(dtype, copy=False), header=grid, name=name)
        image.header["BUNIT"] = unit
        image.header["SCALE"] = scale
        image.header["PHYSUNIT"] = physical
        if name in schema.masks:
            image.header["MASKTRUE"] = (1, "Satisfies the named selection")
            image.header.add_comment(schema.masks[name].encode("ascii", "replace").decode())
        if name in ("NII_BPT", "SII_BPT"):
            image.header.add_comment("-1 unknown or non-detection, 0 unclassified, 1-3 stable class")
        hdus.append(image)
    fits.HDUList(hdus).writeto(path, output_verify="exception", checksum=True, overwrite=False)


def write_trial(layout, product, schema, compare):
    """Run the independent science comparison before publishing a manifest last."""
    product.validate(schema)
    record = product.provenance
    run = layout.run
    if (run.cube != record["cube"] or run.band != record["run"]
            or run.variant != "regular" or run.keyword):
        raise ValueError("Trial product identity differs from the requested run")
    destination = layout.build_dir(record["build"])
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    name = run.cube + "_gas.fits"
    with TemporaryDirectory(dir=destination.parent, prefix=".halpha-") as folder:
        stage = Path(folder)
        path = stage / name
        write_fits(path, product, schema)
        reopened = read_trial(path, schema)
        if reopened.provenance != record or reopened.grid != celestial(product.grid):
            raise ValueError("Changed provenance or WCS")
        for key, data in product.images.items():
            saved = reopened.images[key]
            if (not np.array_equal(data, saved, equal_nan=True)
                    or (data.dtype.kind == "f" and
                        np.any((data == 0) & (np.signbit(data) != np.signbit(saved))))):
                raise ValueError(f"Changed stored image {key}")
        report = compare(reopened)
        report["fits_bytes"] = path.stat().st_size
        comparison = stage / "comparison.json"
        comparison.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
        files = {p.name: dict(bytes=p.stat().st_size, sha256=digest(p)) for p in (path, comparison)}
        manifest = dict(profile=PROFILE, status="complete", fits=name, files=files, provenance=record)
        final = stage / "manifest.json"
        final.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")
        # Exclusive creation protects another build with the same ID. A process killed
        # between moves cannot leave a manifest that advertises an incomplete product.
        destination.mkdir(mode=0o700, exist_ok=False)
        for file in (path, comparison, final):
            file.rename(destination / file.name)
    return destination / name
