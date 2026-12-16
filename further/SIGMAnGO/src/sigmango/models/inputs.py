"""Six-line model inputs at spatial BINID resolution, with pixel-level support."""

from dataclasses import dataclass
from hashlib import sha256
from typing import ClassVar

import numpy as np

from ..nebular.lines import FLUX_UNIT, validate_bins


# The model adapters use positional columns. This differs from the BPT order.
LINE_NAMES = ("HB4861", "OIII5006", "HA6562", "NII6583", "SII6716", "SII6730")
NOT_EVALUATED = -99


def input_mask(pairs, support):
    """Require positive finite flux and error in all six lines, with no S/N cut."""
    if support.ndim != 2 or support.dtype != bool:
        raise ValueError("Expected a two-dimensional Boolean model footprint")
    valid = support.copy()
    for line in LINE_NAMES:
        flux, error = pairs[line]
        for values in (flux, error):
            if np.shape(values) != valid.shape:
                raise ValueError(f"{line} does not match the bin grid")
            valid &= np.isfinite(values) & (values > 0.)
    return valid


@dataclass(frozen=True)
class BinSpectra:
    """One row per distinct bin in the order supplied to an adapter."""

    bin_ids: np.ndarray
    fluxes: np.ndarray
    errors: np.ndarray
    pixel_counts: np.ndarray
    line_names: ClassVar = LINE_NAMES

    def __post_init__(self):
        for field in (self.bin_ids, self.fluxes, self.errors, self.pixel_counts):
            field.flags.writeable = False

    def take(self, index, *, counts=None):
        return BinSpectra(self.bin_ids[index], self.fluxes[index], self.errors[index],
                          (self.pixel_counts if counts is None else counts)[index])


@dataclass(frozen=True)
class BinInputs:
    """Represent missing pixels by row -1, even inside a bin with usable data."""

    spectra: BinSpectra
    rows: np.ndarray
    legacy_counts: np.ndarray

    def __post_init__(self):
        self.rows.flags.writeable = False
        self.legacy_counts.flags.writeable = False

    def legacy(self):
        """The old HII-or-SF selection, counting only qualifying pixels."""
        return self.spectra.take(self.legacy_counts > 0, counts=self.legacy_counts)

    def historical_first(self):
        """Keep the original draw sequence in a single seeded pyqz batch."""
        order = np.argsort(self.legacy_counts == 0, kind="stable")
        if np.array_equal(order, np.arange(order.size)):
            return self
        # Reindex spatial rows too, retaining -1 at every ineligible pixel.
        lookup = np.full(order.size + 1, -1, dtype=np.int64)
        lookup[order] = np.arange(order.size)
        return BinInputs(self.spectra.take(order), lookup[self.rows], self.legacy_counts[order])

    def broadcast(self, results):
        """Place one result per evaluated bin only on that input's eligible pixels."""
        output = {}
        eligible = self.rows >= 0
        positions = self.rows[eligible]
        for key, data in results.items():
            values = np.asarray(data)
            if values.shape != self.spectra.bin_ids.shape:
                raise ValueError(f"{key} must have shape {self.spectra.bin_ids.shape}")
            if values.dtype.kind == "f":
                image = np.full(self.rows.shape, np.nan, dtype=np.float64)
            elif values.dtype.kind in "ib":
                image = np.full(self.rows.shape, NOT_EVALUATED, dtype=np.result_type(values.dtype, np.int16))
            else:
                raise ValueError(f"Expected floating values or signed flags in {key}")
            image[eligible] = values[positions]
            output[key] = image
        return output

    def summary(self):
        """Fingerprint the ordered spectra, pixel membership and legacy selection."""
        s = self.spectra
        previous = self.legacy_counts > 0
        fields = dict(bin_ids=s.bin_ids, fluxes=s.fluxes, errors=s.errors,
                      pixel_counts=s.pixel_counts, legacy_counts=self.legacy_counts, rows=self.rows)
        hashes = {key: sha256(value.astype(value.dtype.newbyteorder("<"), copy=False).tobytes()).hexdigest()
                  for key, value in fields.items()}
        return dict(bins=int(s.bin_ids.size), pixels=int(s.pixel_counts.sum()),
                    legacy_bins=int(previous.sum()), legacy_pixels=int(self.legacy_counts.sum()),
                    new_bins=int((~previous).sum()), new_pixels=int((s.pixel_counts - self.legacy_counts).sum()),
                    shared_bins=int((previous & (s.pixel_counts > self.legacy_counts)).sum()),
                    sha256=hashes)


@dataclass(frozen=True)
class ModelInputs:
    corrected: BinInputs
    raw: BinInputs

    def for_method(self, method):
        """The canonical sets stay sorted. Only pyqz needs a special execution order."""
        if method == "pyqz":
            return self.corrected.historical_first()
        if method == "nebulabayes":
            return self.corrected
        if method == "jy22":
            return self.raw
        raise ValueError(f"Unknown spatial model {method}")

    def summary(self):
        return dict(lines=list(LINE_NAMES), flux_unit=FLUX_UNIT, bin_source="spatial_binning.BINID",
                    corrected=self.corrected.summary(), raw=self.raw.summary(),
                    pyqz_order="ascending legacy IDs then ascending additional IDs",
                    pyqz_order_sha256=self.for_method("pyqz").summary()["sha256"]["bin_ids"])


def _extract(bins, pairs, eligible, union):
    """Take the first eligible pixel in row-major order, checking every other one."""
    ids, first, inverse, counts = np.unique(bins[eligible].astype(np.int64), return_index=True,
                                           return_inverse=True, return_counts=True)
    fluxes = np.empty((ids.size, len(LINE_NAMES)), dtype=np.float64)
    errors = np.empty_like(fluxes)
    for column, line in enumerate(LINE_NAMES):
        for values, target, label in zip(pairs[line], (fluxes, errors), ("flux", "error"), strict=True):
            samples = np.asarray(values, dtype=np.float64)[eligible]
            target[:, column] = samples[first]
            # Match the driver's consistency criterion. No second bin averaging.
            same = np.isclose(samples, target[inverse, column], rtol=1.e-10, atol=1.e-12)
            if not same.all():
                bad = ids[inverse[np.flatnonzero(~same)[0]]]
                raise ValueError(f"Inconsistent {line} {label} in BINID {bad}")
    rows = np.full(bins.shape, -1, dtype=np.int64)
    rows[eligible] = inverse
    legacy_counts = np.bincount(inverse[union[eligible]], minlength=ids.size)
    return BinInputs(BinSpectra(ids, fluxes, errors, counts), rows, legacy_counts)


def prepare_inputs(bins, raw, corrected, masks):
    """Require consistency between the solver inputs and the leading FITS masks."""
    validate_bins(bins)
    for key in ("KEEP", "VALID_BIN", "HII", "SF", "MODEL_CORR_INPUT_OK", "MODEL_RAW_INPUT_OK"):
        if masks[key].shape != bins.shape or masks[key].dtype != bool:
            raise ValueError(f"Expected an aligned Boolean {key} mask")
    if not np.array_equal(masks["VALID_BIN"], np.isfinite(bins) & (bins >= 0)):
        raise ValueError("Inconsistent VALID_BIN mask")
    support = masks["KEEP"] & masks["VALID_BIN"]
    union = masks["HII"] | masks["SF"]

    def collect(pairs, key):
        eligible = input_mask(pairs, support)
        if not np.array_equal(eligible, masks[key]):
            raise ValueError(f"Inconsistent {key} mask")
        return _extract(bins, pairs, eligible, union)

    return ModelInputs(collect(corrected, "MODEL_CORR_INPUT_OK"), collect(raw, "MODEL_RAW_INPUT_OK"))
