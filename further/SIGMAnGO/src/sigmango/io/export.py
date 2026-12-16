"""Write an explicit set of regional images for standalone FITS readers."""

import re
from numbers import Integral
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from .inputs import checked_path
from .legacy import celestial


# Celestial WCS can retain free-text WCSNAME and CNAME, observing site and time.
# Rebuild the geometric cards from their values, including rotation and SIP.
_GEOMETRY = re.compile(
    r"WCSAXES|LONPOLE|LATPOLE|RADESYS|EQUINOX|(?:CRPIX|CRVAL|CTYPE|CUNIT|CDELT)[12]"
    r"|(?:PC|CD|PV)[12]_\d+|(?:A|B|AP|BP)_(?:ORDER|\d+_\d+)"
)


def _name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_]{1,68}", value):
        raise ValueError("Expected an image name")
    return value.upper()


def _array(name, data, shape):
    if (not isinstance(data, np.ndarray) or np.ma.isMaskedArray(data) or data.shape != shape
            or data.dtype.name not in {"bool", "uint8", "int16", "int32", "int64", "float32", "float64"}):
        raise ValueError(f"Expected an aligned FITS image for {name}")


def _fill(name, data, fills):
    if data.dtype.kind == "f":
        return np.nan
    if data.dtype == bool:
        return 0
    value = fills.get(name)
    limits = np.iinfo(data.dtype)
    if (not isinstance(value, Integral) or isinstance(value, bool)
            or not limits.min <= int(value) <= limits.max):
        raise ValueError(f"Specify a representable integer fill for {name}")
    return int(value)


def _publish(path, hdus):
    """Verify the subset before reserving a fresh name on the same filesystem."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent, prefix=".export-") as work:
        staged = Path(work) / ("region.fits.gz" if path.suffix.lower() == ".gz" else "region.fits")
        fits.HDUList(hdus).writeto(staged, checksum=True, output_verify="exception", overwrite=False)
        with fits.open(staged) as saved:
            saved.verify("exception")
            for hdu in saved:
                if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
                    raise ValueError(f"FITS checksum failure for {hdu.name}")
        # Hard links are unavailable on some scratch volumes. Exclusive creation
        # also catches a destination created by another writer during staging.
        path.open("xb").close()
        try:
            staged.replace(path)
        except BaseException:
            path.unlink(missing_ok=True)
            raise


def export_region(path, *, fields, region, mask, bin_ids, grid, units, fills=None) -> Path:
    """Mask an aligned image subset without changing its celestial pixel grid.

    Resolve physical names before export. Map each requested name to its
    array in fields, its BUNIT in units and, for integer fields, its outside
    code in fills. Boolean fields use zero and floating fields use NaN.
    The named mask distinguishes the outside code from a selected value
    with the same code. BINID retains the original signed or floating type.
    """
    path = checked_path(path)
    if path.exists():
        raise FileExistsError(path)
    if (not isinstance(mask, np.ndarray) or np.ma.isMaskedArray(mask)
            or mask.dtype != bool or mask.ndim != 2 or not mask.size):
        raise ValueError("Expected a two-dimensional Boolean selection")
    if not fields:
        raise ValueError("Request at least one field")
    region = _name(region)
    names = ["PRIMARY", region, "BINID", *map(_name, fields)]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate or reserved export image name")
    if any(grid.get(f"NAXIS{i}", n) != n for i, n in enumerate(mask.shape[::-1], 1)):
        raise ValueError("Inconsistent WCS dimensions")
    _array("BINID", bin_ids, mask.shape)
    if bin_ids.dtype.kind not in "if":
        raise ValueError("Expected signed or floating BINID")
    if bin_ids.dtype.kind == "f":
        finite = bin_ids[np.isfinite(bin_ids)]
        if np.isinf(bin_ids).any() or np.any(finite != np.floor(finite)):
            raise ValueError("Invalid spatial BINID")
    coords = fits.Header()
    for key, value in celestial(grid).items():
        if _GEOMETRY.fullmatch(key):
            if isinstance(value, str) and not re.fullmatch(r"[A-Za-z0-9_-]+", value):
                raise ValueError(f"Unsafe WCS value for {key}")
            coords[key] = value
    primary = fits.PrimaryHDU()
    primary.header["REGION"] = region
    hdus = [primary]

    def add(name, data, unit, fill):
        if (not isinstance(unit, str) or not re.fullmatch(r"[a-zA-Z0-9%_+*^(). /-]*", unit)
                or unit.strip() != unit or unit.startswith("/") or ".." in unit):
            raise ValueError(f"Invalid or missing unit for {name}")
        selected = np.full_like(data, fill, dtype=np.uint8 if data.dtype == bool else data.dtype)
        selected[mask] = data[mask]
        hdu = fits.ImageHDU(selected, header=coords, name=name.upper())
        hdu.header["BUNIT"] = unit
        hdu.header["OUTFILL"] = "NaN" if data.dtype.kind == "f" else fill
        if data.dtype == bool:
            hdu.header["MASKTRUE"] = (1, "Pixel satisfies this selection")
        hdus.append(hdu)

    add(region, mask, "1", 0)
    add("BINID", bin_ids, "1", np.nan if bin_ids.dtype.kind == "f" else -1)
    for name, data in fields.items():
        _array(name, data, mask.shape)
        add(name, data, units.get(name), _fill(name, data, fills or {}))
    _publish(path, hdus)
    return path
