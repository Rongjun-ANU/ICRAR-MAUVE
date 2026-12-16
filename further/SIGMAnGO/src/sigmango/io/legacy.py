"""The Hα trial keeps independent regional targets outside the candidate product."""

from dataclasses import dataclass

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from .development import GAS_FRONT
from .schema import validate_provenance
from ..regions import BPT_LINES, surface_density


PROFILE = "HALPHA-1"
MEASUREMENTS = ("HA6562_FLUX_CORR", "HA6562_FLUX_ERR_CORR", "HA_SFR_INPUT",
                "L_HA", "SFR_HA", "SIGMA_SFR", "LOG_SIGMA_SFR")
ORDER = (*GAS_FRONT, *MEASUREMENTS)


def specs(schema, run):
    """One ordered storage definition per field. Booleans use unsigned bytes in FITS."""
    table = {}
    for name in schema.masks:
        table[name] = ("uint8", "1", "boolean", "1")
    for f in schema.layouts[run, "gas"].values():
        if f.action == "Keep" and f.target in ORDER:
            table[f.target] = (f.dtype, f.unit, f.scale, f.physical_unit)
    for name, extra in schema.additions.items():
        table[name] = tuple(extra[k] for k in ("dtype", "unit", "scale", "physical_unit"))
    return {name: table[name] for name in ORDER}


def targets(schema, run):
    return tuple(f.name for f in schema.layouts[run, "gas"].values()
                 if f.action == "View" and f.target in MEASUREMENTS)


def celestial(header):
    wcs = WCS(header)
    if not wcs.has_celestial or wcs.pixel_n_dim != 2:
        raise ValueError("Expected a two-dimensional celestial WCS")
    return wcs.celestial.to_header(relax=True)


@dataclass
class HalphaProduct:
    images: dict[str, np.ndarray]
    grid: fits.Header
    provenance: dict

    def legacy_view(self, name, schema):
        field = schema.resolve(self.provenance["run"], "gas", name)
        if field.action != "View" or field.target not in MEASUREMENTS:
            raise ValueError(f"Unsupported regional request {name}")
        return field.view(self.images, self.images)

    def validate(self, schema):
        record = self.provenance
        validate_provenance(record, schema)
        if record["product"] != "gas" or set(self.images) != set(ORDER):
            raise ValueError("Invalid Hα product or fields")
        celestial(self.grid)
        shape = self.images["HA6562_FLUX_CORR"].shape
        if len(shape) != 2 or min(shape) == 0:
            raise ValueError("Empty or invalid image")
        for name, (dtype, *_rest) in specs(schema, record["run"]).items():
            data = self.images[name]
            expected = "bool" if name in schema.masks else dtype
            if data.dtype.name != expected or data.shape != shape:
                raise ValueError(f"Invalid shape or type for {name}")
            if name in ("NII_BPT", "SII_BPT") and not np.isin(data, [-1, 0, 1, 2, 3]).all():
                raise ValueError(f"Invalid class for {name}")
        geo = record["geometry"]
        density = surface_density(self.images["SFR_HA"], area_kpc2=geo["area_kpc2"],
                                  inclination_factor=geo["inclination_factor"])
        if not np.array_equal(density, self.images["SIGMA_SFR"], equal_nan=True):
            raise ValueError("SIGMA_SFR must use the recorded pixel area and inclination")


def read_legacy(path, schema, run):
    """Read unselected inputs and independently withheld views by name and EXTVER."""
    names = targets(schema, run)
    base = ["HALPHA_LUMINOSITY_CORR", "HALPHA_SFR_CORR", "LOGSFR_SURFACE_DENSITY",
            "NII_BPT", "SII_BPT"]
    for line in BPT_LINES:
        base.extend([line + "_FLUX_CORR", line + "_FLUX_ERR_CORR"])
    with fits.open(path, mode="readonly", do_not_scale_image_data=True) as hdus:
        index = {h.name.upper(): h for h in hdus}
        if len(index) != len(hdus) or not set((*names, *base)) <= index.keys():
            raise ValueError("Duplicate or missing legacy comparison image")
        grid = celestial(index["HA6562_FLUX_CORR"].header)
        shape = index["HA6562_FLUX_CORR"].shape

        def read(key):
            hdu = index[key]
            spec = schema.resolve(run, "gas", key, hdu.ver)
            if (hdu.header.get("BUNIT") != spec.unit or hdu.data.dtype.name != spec.dtype
                    or hdu.shape != shape or celestial(hdu.header) != grid
                    or any(k in hdu.header for k in ("BLANK", "BSCALE", "BZERO"))):
                raise ValueError(f"Legacy grid, precision, scaling or units differ for {key}")
            return hdu.data.copy()

        return ({k: read(k) for k in base}, {k: read(k) for k in names}, grid, hdus[0].header.copy())
