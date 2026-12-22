"""Read a private multi-product archive build with explicit run and coverage checks."""

from collections.abc import Mapping
from functools import cached_property
import json
import os
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np

from .coverage import LineCoverage
from .io.development import PROFILE, development_layout
from .io.export import export_region
from .io.inputs import checked_directory, require_file
from .io.legacy import celestial
from .io.provenance import digest, fingerprint
from .io.schema import imported_gas_name, load_schema
from .surveys.mauve import Run, check_name


class UnavailableMethodError(KeyError):
    """The method is defined but its required lines are outside this input."""


def _readonly(data):
    data.flags.writeable = False
    return data


def _grid(header):
    """Compare coordinate transforms independently of optional astrometric errors."""
    grid = celestial(header)
    for key in ("CSYER1", "CSYER2", "CRDER1", "CRDER2"):
        grid.pop(key, None)
    return grid


class _Images(Mapping):
    """Case-insensitive access to exactly one section of the physical HDUs."""

    def __init__(self, galaxy, entries):
        self.galaxy = galaxy
        self.entries = entries

    def __getitem__(self, name):
        key = name.upper()
        if key not in self.entries:
            self.galaxy._missing(key)
        return self.galaxy._images(self.entries[key])[key]

    def __contains__(self, name):
        return isinstance(name, str) and name.upper() in self.entries

    def __iter__(self):
        return iter(self.entries)

    def __len__(self):
        return len(self.entries)


class Galaxy:
    """Select one band and stellar fit. Read and verify each product on first use."""

    def __init__(self, cube, *, band, workspace=None, build=None, stellar_variant="regular"):
        workspace = workspace or os.getenv("SIGMANGO_WORKSPACE")
        build = build or os.getenv("SIGMANGO_BUILD")
        if not workspace or not build:
            raise ValueError("Specify workspace and build or set SIGMANGO_WORKSPACE and SIGMANGO_BUILD")
        root = Path(workspace).expanduser().resolve(strict=True)
        self._open(root / "work/builds" / check_name(build), cube, band, stellar_variant, root, build)

    @classmethod
    def from_directory(cls, directory, cube, *, band, stellar_variant="regular", workspace=None):
        """Open a copied build offline. Supply workspace for native nGIST references."""
        self = cls.__new__(cls)
        root = Path(workspace).expanduser().resolve(strict=True) if workspace else None
        self._open(directory, cube, band, stellar_variant, root, None)
        return self

    def _open(self, directory, cube, band, stellar_variant, workspace, build):
        self.directory = checked_directory(directory)
        self.workspace = workspace
        record = json.loads(require_file(self.directory / "manifest.json").read_text())
        if record.get("profile") != PROFILE or record.get("status") != "complete":
            raise ValueError("Incomplete or incompatible archive build")
        schema = load_schema()
        self.provenance = record["provenance"]
        if (self.provenance["schema"] != schema.version or self.provenance["cube"] != cube
                or (build is not None and self.provenance["build"] != build)):
            raise ValueError("Wrong build, cube or schema")
        self.band = str(band)
        run = Run(cube, self.band)
        fit = Run(cube, self.band, stellar_variant)
        self._products, self._layouts, self._cache, self._native = {}, {}, {}, {}
        self._grids = {}
        self._owner = {}
        masks, flags = {}, {}
        for family in ("gas", "stellar", "ewha"):
            selection = fit if family == "stellar" else run
            label = selection.band + ("_SFH16" if selection.variant == "SFH16" else "")
            info = record["products"][f"{label}.{family}"]
            relative = Path(selection.product_branch, selection.folder, f"{selection.run_id}_{family}.fits")
            if info["path"] != relative.as_posix():
                raise ValueError(f"Wrong relative path for {family}")
            coverage = None
            if family == "gas":
                saved = info["coverage"]
                names = [k + "_FLUX" for k in saved["fluxes"]] + [k + "_FLUX_ERR" for k in saved["errors"]]
                coverage = LineCoverage.from_names(names, saved["lower"], saved["upper"])
                if coverage.describe() != saved or coverage.upper != int(self.band):
                    raise ValueError("Inconsistent wavelength coverage")
                self.coverage = coverage
            layout = development_layout(schema, label, family, coverage=coverage)
            if (info["hdus"] != len(layout.order) or info["quality"] != len(layout.quality)
                    or info["skipped"] != {k: list(v) for k, v in layout.skipped.items()}):
                raise ValueError(f"Inconsistent {family} layout or coverage")
            self._products[family] = (label, info)
            self._layouts[family] = layout
            if self._owner.keys() & set(layout.order[1:]):
                raise ValueError("Ambiguous physical field name")
            self._owner.update(dict.fromkeys(layout.order[1:], family))
            masks.update(dict.fromkeys(layout.masks, family))
            flags.update({k: family for k in layout.quality if k not in layout.masks})
            setattr(self, family, _Images(self, dict.fromkeys(layout.measurements, family)))
        self.mask, self.flag = _Images(self, masks), _Images(self, flags)
        self.skipped = self._layouts["gas"].skipped.copy()

    def _missing(self, name):
        if name in self.skipped:
            reasons = ", ".join(f"{k} ({self.coverage.reason(k)})" for k in self.skipped[name])
            raise UnavailableMethodError(f"{name} unavailable for {self.band} Å, requires {reasons}")
        raise KeyError(name)

    def _images(self, family):
        if family in self._cache:
            return self._cache[family]
        label, info = self._products[family]
        layout = self._layouts[family]
        path = require_file(self.directory / info["path"])
        if path.stat().st_size != info["bytes"] or digest(path) != info["sha256"]:
            raise ValueError(f"Changed {family} product")
        images = {}
        with fits.open(path, mode="denywrite", do_not_scale_image_data=True) as hdus:
            hdus.verify("exception")
            identity = dict(PROFILE=PROFILE, CUBEID=self.provenance["cube"], RUN=label, PRODUCT=family,
                            BUILD=self.provenance["build"], SCHEMAV=self.provenance["schema"],
                            PROVSHA=fingerprint(self.provenance), NQUALITY=info["quality"], SIGMTEST=True)
            if family == "gas":
                identity.update(GASMIN=self.coverage.lower, GASMAX=self.coverage.upper, NSKIP=len(self.skipped))
            names = tuple(imported_gas_name(h.name) if family == "gas" else h.name for h in hdus)
            if (names != layout.order or hdus[0].data is not None
                    or any(hdus[0].header.get(k) != v for k, v in identity.items())):
                raise ValueError(f"Inconsistent {family} FITS identity or order")
            shape = hdus[1].shape
            for name, hdu in zip(names[1:], hdus[1:]):
                dtype, unit, _ = self._spec(name)
                if (hdu.shape != shape or len(shape) != 2 or hdu.data.dtype.name != dtype
                        or hdu.header.get("BUNIT", "") != unit or hdu.ver != 1
                        or any(k in hdu.header for k in ("BSCALE", "BZERO", "BLANK"))):
                    raise ValueError(f"Inconsistent image metadata for {name}")
                data = hdu.data
                if name in layout.masks:
                    if hdu.header.get("MASKTRUE") != 1 or np.any(data > 1):
                        raise ValueError(f"Invalid mask {name}")
                    data = data.astype(bool)
                elif len(layout.sources.get(name, ())) == 2 and hdu.header.get("SIGMCOV") != "HII_OR_SF":
                    raise ValueError(f"Missing archived coverage for {name}")
                images[name] = _readonly(data)
                # The archived EW primary can declare a different frame from
                # the continuum images. Keep each image's own coordinate grid.
                self._grids[name] = _grid(hdu.header)
        self._cache[family] = images
        return images

    def _spec(self, key):
        layout = self._layouts[self._owner[key]]
        if key in layout.masks:
            return "uint8", "1", 0
        if key in layout.additions:
            extra = layout.additions[key]
            return extra["dtype"], extra["unit"], None
        field = layout.sources[key][0]
        return field.dtype, field.unit, int(field.fill) if np.dtype(field.dtype).kind in "iu" else None

    def _upstream(self, field):
        role = field.requires
        if self.workspace is None:
            raise FileNotFoundError(f"Reading {field.name} requires upstream {role} and workspace")
        if role not in self._native:
            info = self.provenance["inputs"][role]
            path = require_file(self.workspace / info["path"])
            if (not path.is_relative_to(self.workspace / "ngist") or digest(path) != info["sha256"]):
                raise ValueError(f"Changed nGIST reference {role}")
            self._native[role] = path
        with fits.open(self._native[role], mode="denywrite", do_not_scale_image_data=True) as hdus:
            hdu = hdus[field.target]
            if hdu.data.ndim != 2 or hdu.data.dtype.name != field.dtype:
                raise ValueError(f"Invalid upstream image {field.name}")
            if field.target == "BINID":
                self._grids["bins"] = _grid(hdu.header)
            return _readonly(hdu.data)

    def legacy(self, name, *, family="gas"):
        """Recover one registered EXTNAME, preserving dtype, region, units and fill."""
        key = name.upper()
        layout = self._layouts[family]
        field = layout.legacy[key]
        if key not in layout.targets:
            if field.action == "Reference":
                return self._upstream(field)
            parts = key.split("_")
            if field.selection and field.action != "View":
                parts.remove(field.selection)
            self._missing(field.target if field.action == "View" else "_".join(parts))
        data = self._images(family)[layout.targets[key]]
        if field.selection:
            data = np.where(self.mask[field.selection], data, data.dtype.type(field.fill))
        return _readonly(data)

    @cached_property
    def bins(self):
        """Spatial BINID from nGIST. The gas BIN_ID is a separate legacy field."""
        return self.legacy("BINID", family="stellar")

    @cached_property
    def bin_table(self):
        valid = self.mask["VALID_BIN"]
        if not np.array_equal(valid, np.isfinite(self.bins) & (self.bins >= 0)):
            raise ValueError("Native bins disagree with the gas grid")
        ids, counts = np.unique(self.bins[valid], return_counts=True)
        return Table({"BINID": ids.astype(np.int64), "NPIX": counts})

    def export(self, path, *, region, fields):
        """Export only the selected physical fields and their common spatial grid."""
        region = region.upper()
        mask = self.mask[region]
        if isinstance(fields, str):
            raise ValueError("Pass a sequence of field names")
        images, units, fills = {}, {}, {}
        for name in fields:
            key = name.upper()
            if key not in self._owner:
                self._missing(key)
            if key in images:
                raise ValueError(f"Duplicate field {key}")
            images[key] = self._images(self._owner[key])[key]
            _, units[key], fills[key] = self._spec(key)
        bins = self.bins
        if any(self._grids[k] != self._grids[region] for k in ("bins", *images)):
            raise ValueError("Export requires matching celestial grids")
        return export_region(path, fields=images, mask=mask, region=region, bin_ids=bins,
                             units=units, fills=fills, grid=self._grids[region])
