"""Verified reader for a single trial FITS or a completed private build."""

import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from .inputs import require_file
from .legacy import HalphaProduct, ORDER, PROFILE, celestial, specs
from .provenance import digest, parse_header
from ..surveys.mauve import check_name


def read_trial(path, schema):
    """Detach the maps from the file. Reject any change in coverage encoding or units."""
    with fits.open(require_file(Path(path)), do_not_scale_image_data=True) as hdus:
        hdus.verify("exception")
        if hdus[0].data is not None or tuple(h.name for h in hdus) != ("PRIMARY", *ORDER):
            raise ValueError("Unexpected trial HDU names or order")
        for hdu in hdus:
            if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
                raise ValueError(f"Invalid FITS checksum for {hdu.name}")
        record = parse_header(hdus[0].header, schema)
        grid = celestial(hdus[1].header)
        images = {}
        for name, (dtype, unit, scale, physical) in specs(schema, record["run"]).items():
            hdu = hdus[name]
            header = hdu.header
            if (hdu.ver != 1 or hdu.data.dtype.name != dtype or celestial(header) != grid
                    or any(k in header for k in ("BZERO", "BSCALE", "BLANK"))
                    or any(header.count(k) != 1 or header[k] != v for k, v in
                           (("BUNIT", unit), ("SCALE", scale), ("PHYSUNIT", physical)))):
                raise ValueError(f"Inconsistent metadata for {name}")
            if name in schema.masks:
                if header.get("MASKTRUE") != 1 or np.any(hdu.data > 1):
                    raise ValueError(f"Invalid Boolean mask {name}")
                images[name] = hdu.data.astype(bool)
            else:
                images[name] = hdu.data.copy()
    product = HalphaProduct(images, grid, record)
    product.validate(schema)
    return product


def open_build(directory, schema):
    """A FITS alone is insufficient evidence that the comparison succeeded."""
    directory = Path(directory)
    manifest = json.loads(require_file(directory / "manifest.json").read_text())
    if manifest["profile"] != PROFILE or manifest["status"] != "complete":
        raise ValueError("Incomplete build")
    name = check_name(manifest["fits"])
    if set(manifest["files"]) != {name, "comparison.json"}:
        raise ValueError("Incomplete build records")
    for file, info in manifest["files"].items():
        path = require_file(directory / file)
        if path.stat().st_size != info["bytes"] or digest(path) != info["sha256"]:
            raise ValueError(f"Build digest or size changed for {file}")
    product = read_trial(directory / name, schema)
    if (manifest["provenance"] != product.provenance or
            name != product.provenance["cube"] + "_gas.fits"):
        raise ValueError("FITS and manifest disagree")
    return product
