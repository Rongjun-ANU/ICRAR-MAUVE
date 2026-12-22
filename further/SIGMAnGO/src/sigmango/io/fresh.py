"""Private calculation products. One named image per quantity and explicit masks."""

from dataclasses import dataclass, field
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from ..coverage import FIELD_METHOD
from ..geometry import check_grid
from ..metallicity import curti20, strong_lines
from ..metallicity.direct_method import SOLVER_FLAGS
from ..models.inputs import NOT_EVALUATED
from ..nebular.bpt import positive_errors
from ..nebular.extinction import FLOOR_DRAWS, FLOOR_SEED
from ..regions import (BPT_CODES, BPT_LINES, BPT_MASKS, bpt_selections,
                       measured_bpt_ratios, scheme1_domain, scheme2_domain, sfr_upper)
from ..surveys.mauve import Run
from .inputs import require_file
from .legacy import celestial
from .provenance import digest, fingerprint
from .schema import imported_gas_name, load_schema
from . import bpt_errors, line_flags, stellar

PROFILE = "FRESH-1"
GAS_SCHEMA = "0.23"
GAS_BPT_FLOOR_VERSIONS = (GAS_SCHEMA,)
GAS_BPT_COVARIANCE_VERSIONS = ("0.22", *GAS_BPT_FLOOR_VERSIONS)
GAS_FLOOR_MC_VERSIONS = ("0.21", *GAS_BPT_COVARIANCE_VERSIONS)
GAS_BALMER_COVARIANCE_VERSIONS = ("0.20", *GAS_FLOOR_MC_VERSIONS)
GAS_PAIRED_VERSIONS = ("0.19", *GAS_BALMER_COVARIANCE_VERSIONS)
GAS_REDDENING_VERSIONS = ("0.18", *GAS_PAIRED_VERSIONS)
GAS_FINAL_CUT_VERSIONS = ("0.17", *GAS_REDDENING_VERSIONS)
GAS_PP04_VERSIONS = ("0.16", *GAS_FINAL_CUT_VERSIONS)
GAS_M13_VERSIONS = ("0.15", *GAS_PP04_VERSIONS)
GAS_N06_VERSIONS = ("0.14", *GAS_M13_VERSIONS)
GAS_PG16_VERSIONS = ("0.13", *GAS_N06_VERSIONS)
GAS_D16_VERSIONS = ("0.12", *GAS_PG16_VERSIONS)
GAS_STRONG_VERSIONS = ("0.11", *GAS_D16_VERSIONS)
GAS_INDIVIDUAL_VERSIONS = ("0.10", *GAS_STRONG_VERSIONS)
GAS_COMBINED_VERSIONS = ("0.9", *GAS_INDIVIDUAL_VERSIONS)
GAS_LINE_VERSIONS = ("0.8", *GAS_COMBINED_VERSIONS)
GAS_BPT_VERSIONS = ("0.7", *GAS_LINE_VERSIONS)
GAS_MODEL_VERSIONS = ("0.6", *GAS_BPT_VERSIONS)
GAS_SFR_VERSIONS = ("0.5", *GAS_MODEL_VERSIONS)
INDEX_LIMITS = {"O_H_" + method: limits for method, limits in strong_lines.RANGES.items()}
INDEX_VERSIONS = {"M13": GAS_M13_VERSIONS, "PP04": GAS_PP04_VERSIONS}
STRONG_ABUNDANCES = frozenset((*strong_lines.ABUNDANCE_KEYS, *curti20.ABUNDANCE_KEYS,
                               "O_H_COMBINED_C20", "O_H_COMBINED_C20_WEIGHTED"))
GAS_FOOTPRINT_MASKS = frozenset({"KEEP", "VALID_BIN"})
GAS_INTERNAL_03 = GAS_FOOTPRINT_MASKS | {"NONHII", "NONSF"}
GAS_INTERNAL_04 = GAS_INTERNAL_03 | {"UNCLASSIFIED1", "UNCLASSIFIED2"}
GAS_INTERNAL_05 = GAS_INTERNAL_04 | {"UPPER", "SUBSTITUTED"}
MODEL_STATUS_SOURCES = {
    "MODEL_CORR_INPUT_OK": ("NB_VALID", "PYQZ_VALID"),
    "MODEL_RAW_INPUT_OK": ("JY22_VALID",),
}
GAS_INTERNAL_06 = GAS_INTERNAL_05 | frozenset(MODEL_STATUS_SOURCES)
UPSTREAM_BPT = ("NII_HA_BPT", "SII_HA_BPT")
GAS_INTERNAL_07 = GAS_INTERNAL_06 | {*BPT_MASKS, "HA_SFR_INPUT", *BPT_CODES, *UPSTREAM_BPT}
GAS_INTERNAL_08 = GAS_INTERNAL_07 | line_flags.MASKS
C20_STORED = frozenset({"O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR",
                        "COMBINED_C20_SCATTER", "COMBINED_C20_NMETHOD"})
C20_INTERNAL = frozenset({"COMBINED_C20_METHOD", "O_H_COMBINED_C20_VALID",
                          "COMBINED_C20_IVAR_ERR", "COMBINED_C20_FORMAL_ERR",
                          *(f"C20_{name}_WEIGHT" for name in curti20.METHODS)})
GAS_INTERNAL_09 = GAS_INTERNAL_08 | C20_INTERNAL
C20_INDIVIDUAL_QUALITY = frozenset({
    *(f"C20_{name}_NROOT" for name in curti20.METHODS),
    *(f"{key}_VALID" for key in curti20.ABUNDANCE_KEYS),
    *(f"C20_{name}_INPUT_OK" for name in ("O3N2", "O3S2_RS32", "R3", "N2", "S2")),
})
GAS_INTERNAL_010 = GAS_INTERNAL_09 | C20_INDIVIDUAL_QUALITY
GAS_INTERNAL_FIELDS = GAS_INTERNAL_010 | strong_lines.QUALITY_KEYS
GAS_ALIASES = {"SF": "HII+COMP"}
# Translate archive specifications and earlier FRESH-1 files at import only.
GAS_REDDENING_NAMES = {"GAS_E_BV_BD": "GAS_E_BV", "GAS_E_BV_BD_ERR": "GAS_E_BV_ERR"}

MODEL_COMMENTS = {
    "PYQZ_EXCEPTION": "Spatial solver exception. See manifest for BINID and reason.",
    "PYQZ_FLAG": "Signed package code. Consult PYQZ_VALID and the failure record.",
    "PYQZ_VALID": "Finite oxygen abundance and log q. Check PYQZ_FLAG as well.",
    "NB_FLAG": "Bits 1,2,4 O/H,U,P/k modes at edge. 8 open interval. 16 error.",
    "NB_VALID": "Finite estimates. Check the separate parameter reliability flags.",
    "JY22_FLAG": "Bits 1,2 edges. 4 posterior. 8 covariance. 16 error. 32 poor fit.",
    "JY22_FIT_OK": "Minimum chi-square within JY22CUT. Check edge flags separately.",
    "JY22_VALID": "Finite solution. A poor fit can still have a finite solution.",
}


def _signed_quality(key, data):
    return data.dtype.kind == "i" and (key.startswith(("PYQZ_", "NB_", "JY22_"))
                                       or key in BPT_CODES or key in SOLVER_FLAGS or key == "PG16_LOG_INF")


def _describe_quality(header, key):
    if key in line_flags.FLAGS:
        header.add_comment("1 detected, 0 usable non-detection, NaN missing or invalid.")
        header.add_comment("Observed F and error E must be finite with E > 0.")
        header.add_comment("Detection requires F/E >= CUT_SN and F >= NOISE before dereddening.")
    elif key == "SFR_UPPER":
        header.add_comment("1 = Treat finite SFR_HA outside HII as an upper limit.")
        header.add_comment("Includes unclassified and Balmer non-detected spaxels.")
        header.add_comment("Analysis convention. No confidence level. Missing SFR gives 0.")
    elif key == "HII+COMP":
        header.add_comment("Scheme 1 (SF). [N II] centre H II-like or composite.")
        header.add_comment("[S II] centre H II-like. BPT case and offset cuts apply.")
    elif key == "HII":
        header.add_comment("Scheme 2. NII centre H II-like, all NII offsets H II or composite.")
        header.add_comment("All SII offsets H II-like. BPT case cuts apply.")
    elif key == "NE_SII_SOLVER_FLAG":
        header.add_comment("Bits 1,2,4 exact exception at centre, low, high. See EXACT_FAILED.")
        header.add_comment("8,16 exact failure low, high. 32,64 replaced by 20 low, high.")
    elif key in SOLVER_FLAGS:
        header.add_comment("Bits 1 retry, 2 exception, 4 invalid solution, 8 Te out of bounds.")
        header.add_comment("16 missing error. 32,64 nonfinite low, high. 128,256 endpoint")
        header.add_comment("retry, exception. Test nonnegative flags before bit operations.")
    elif key == "PG16_LOG_INF":
        header.add_comment("log10(1.34 NII6583/HB4861) is +inf (1), -inf (-1), else 0.")
    elif key in ("PG16_LOWER", "PG16_UPPER"):
        op = "<" if key.endswith("LOWER") else ">="
        header.add_comment(f"Finite log10(1.34 NII6583/HB4861) {op} -0.6. See PG16_LOG_INF.")
    elif key == "NII_K25_IN_RANGE":
        header.add_comment("8000 <= Te([N II]) <= 13000 K before detection cuts.")
    elif key.startswith("C20_") and key.endswith("_INPUT_OK"):
        header.add_comment("Required fluxes and errors pass input cuts before root selection.")
    elif key.endswith("_INPUT_OK") and not key.startswith("MODEL_"):
        header.add_comment("Required fluxes and any diagnostic range before abundance cut.")


PLASMA_COMMENTS = {
    "SII_DENSITY_VALID": "Both raw [S II] lines detected. Check finite density too.",
    "NE_SII": "All solvable corrected ratios. No detection or region cut.",
    "NE_SII_ALL": "Detected densities or 20 on finite V_STARS2. Never used for Te.",
    "NE_SII_FILLED": "NE_SII_ALL substitutes 20 for a missing or undetected result.",
    "NE_SII_FIXED20": "Low-density assignment to 20 with zero formal error.",
    "NE_SII_FLOOR": "Lookup saturates at 20 without an explicit low-density fix.",
    "NE_SII_EXACT_HIDEN": "Attempted exact central inversion outside grid or at ne >= 1e4.",
    "NE_SII_EXACT_FAILED": "Exact inversion failed. Initial interpolant retained, even NaN.",
    "NE_SII_ERR_FALLBACK": "At least one density perturbation endpoint replaced by 20.",
    "NE_SII_ERR_MISSING": "Missing ratio error. Legacy fallback can give a zero error.",
    "NE_SII_ERR": "Check finite NE_SII, ERR_MISSING, ERR_FALLBACK and FIXED20.",
    "COMMON_TE": "Detected Balmer and [S II] lines with finite measured density.",
    "NII_TE_VALID": "COMMON_TE and raw auroral and nebular sum detections.",
    "NII_K25_VALID": "NII_TE_VALID and Te within 8000 to 13000 K inclusive.",
    "NII_OII7325_VALID": "NII_TE_VALID and detected [O II] and [O III] sums. Check ions.",
    "TE_OIII_NII_CHAIN": "Inferred from Te([N II]) via inferred Te([S III]).",
}


def _bpt_inputs(images, masks, version, rv, metadata):
    """Recover both uncertainty prescriptions without drawing new samples."""
    try:
        corrected = {k: (images[k + "_FLUX_CORR"], images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    except KeyError as exc:
        raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
    errors = zero = detected = None
    if version in GAS_BPT_COVARIANCE_VERSIONS:
        for key in ("GAS_E_BV", "GAS_E_BV_ERR", *corrected_line_pairs(BPT_LINES)):
            if key not in images or images[key].dtype.name != "float64":
                raise ValueError(f"Expected full-precision BPT input {key}")
        errors = positive_errors(corrected, images["GAS_E_BV"], rv, ebv_error=images["GAS_E_BV_ERR"])
    if version in GAS_BPT_FLOOR_VERSIONS:
        try:
            detected = {k: masks[k + "_DETECTED"] for k in BPT_LINES}
        except KeyError as exc:
            raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
        zero = bpt_errors.decode(metadata, images["GAS_E_BV"], detected)
    return corrected, errors, zero, detected


def reconstruct_bpt_diagnostics(images, masks, *, version=GAS_SCHEMA, rv=4.05, metadata=None):
    """Rebuild both diagrams from the saved measurements and raw comparisons."""
    corrected, errors, zero, detected = _bpt_inputs(images, masks, version, rv, metadata)
    try:
        good = {k: masks[k + "_GOOD"] for k in BPT_LINES}
        bad = {k: masks[k + "_BAD"] for k in ("NII6583", "OIII5006")}
    except KeyError as exc:
        raise ValueError(f"Missing BPT input {exc.args[0]}") from exc
    regions, classes, diagnostics = bpt_selections(corrected, good, bad, ratio_errors=errors,
                                                   floor_errors=zero, detected=detected)
    for key, expected in classes.items():
        if key not in images or images[key].dtype.name != "int16" or not np.array_equal(images[key], expected):
            raise ValueError(f"Inconsistent BPT class {key}")
    for key in ("BALMER", "HII", "SF"):
        name = GAS_ALIASES.get(key, key)
        if name not in masks or not np.array_equal(masks[name], regions[key]):
            raise ValueError(f"Inconsistent BPT selection {name}")
    for values in diagnostics.values():
        values.flags.writeable = False
    return diagnostics


def reconstruct_model_masks(images):
    """Recover eligibility from signed VALID codes, including failed fits (0)."""
    recovered = {}
    for name, sources in MODEL_STATUS_SOURCES.items():
        for key in sources:
            if key not in images:
                continue
            status = images[key]
            if (status.ndim != 2 or status.dtype.kind != "i"
                    or not np.isin(status, (NOT_EVALUATED, 0, 1)).all()):
                raise ValueError(f"Invalid signed model status {key}")
            eligible = status != NOT_EVALUATED
            if name in recovered and not np.array_equal(eligible, recovered[name]):
                raise ValueError(f"Model statuses disagree on {name}")
            eligible.flags.writeable = False
            recovered[name] = eligible
    return recovered


def reconstruct_strong_lines(images, *, version=GAS_SCHEMA):
    """Restore the checks without repeating the N06 polynomial inversion."""
    for key in (*strong_lines.ABUNDANCE_KEYS, *(k + "_FLUX_CORR" for k in BPT_LINES)):
        if key not in images or images[key].dtype.name != "float64":
            raise ValueError(f"Expected full-precision strong-line input {key}")
    fluxes = {k: images[k + "_FLUX_CORR"] for k in BPT_LINES}
    d16 = strong_lines.D16_RANGE if version in GAS_D16_VERSIONS else strong_lines.LEGACY_RANGE
    pg16 = strong_lines.PG16_SCAL_RANGE if version in GAS_PG16_VERSIONS else strong_lines.LEGACY_RANGE
    recovered = strong_lines.recover_quality(fluxes, images, d16_range=d16, pg16_range=pg16,
                                            legacy_n06=version not in GAS_N06_VERSIONS,
                                            legacy_m13=version not in GAS_M13_VERSIONS,
                                            legacy_pp04=version not in GAS_PP04_VERSIONS,
                                            apply_final_cut=version in GAS_FINAL_CUT_VERSIONS)
    for key in strong_lines.ABUNDANCE_KEYS:
        if not np.array_equal(np.isnan(images[key]), ~recovered[key + "_VALID"]):
            raise ValueError(f"Unmasked rejected strong-line value in {key}")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def original_c20_prior(images, version):
    """Since 0.12 the displayed D16 interval differs from the v1 branch prior."""
    if version in GAS_D16_VERSIONS:
        return strong_lines.unmasked_d16({k: images[k + "_FLUX_CORR"] for k in BPT_LINES})
    return images["O_H_D16"]


def reconstruct_individual_c20(images, *, version=GAS_SCHEMA):
    """Recover the 17 individual checks using the same v1 inputs as the writer."""
    keys = [line + suffix for line in BPT_LINES for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR")]
    for key in (*keys, "O_H_D16"):
        if key not in images or images[key].dtype.name != "float64":
            raise ValueError(f"Expected full-precision individual C20 input {key}")
    corrected = {k: (images[k + "_FLUX_CORR"], images[k + "_FLUX_ERR_CORR"]) for k in BPT_LINES}
    recovered = curti20.individual_v1(corrected, original_c20_prior(images, version), quality_only=True)
    if recovered.keys() != C20_INDIVIDUAL_QUALITY:
        raise ValueError("Unexpected individual C20 quality inventory")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def reconstruct_combined_c20(images):
    """Check the four stored maps and recover the nine internal diagnostics."""
    for base in curti20.ABUNDANCE_KEYS:
        for key in (base, base + "_ERR"):
            if key not in images or images[key].dtype.name != "float64":
                raise ValueError(f"Expected full-precision C20 input {key}")
    recovered = curti20.combined_images(images)
    for key in C20_STORED:
        expected = recovered.pop(key)
        if (key not in images or images[key].dtype.name != expected.dtype.name
                or not np.array_equal(images[key], expected, equal_nan=True)):
            raise ValueError(f"Inconsistent combined C20 field {key}")
    for values in recovered.values():
        values.flags.writeable = False
    return recovered


def _stored_model_masks(names, metadata):
    """Single-model comparison files still need the other input selection."""
    present = set(names)
    if "models" in metadata:
        for sources in MODEL_STATUS_SOURCES.values():
            if not present.issuperset(sources):
                raise ValueError("Missing model status in complete gas product")
    return {k for k, sources in MODEL_STATUS_SOURCES.items() if present.isdisjoint(sources)}


class _GasImages(dict):
    """Resolve aliases and derived images while listing only physical HDUs."""

    def __init__(self, images, aliases, derived):
        super().__init__(images)
        self._aliases = aliases
        self._derived = derived

    def __getitem__(self, key):
        key = self._aliases.get(key, key)
        if key in self._derived:
            return self._derived[key]
        return super().__getitem__(key)

    def __contains__(self, key):
        key = self._aliases.get(key, key)
        return key in self._derived or super().__contains__(key)

    def get(self, key, default=None):
        return self[key] if key in self else default


@dataclass
class FreshProduct:
    images: dict
    masks: dict
    grid: fits.Header
    provenance: dict
    metadata: dict
    aliases: dict = field(default_factory=dict)
    schema: str | None = None

    def image_name(self, name):
        """Resolve old and new names to the stored or reconstructed field."""
        key = name.upper()
        return self.aliases.get(key, key)

    def bpt_ratios(self):
        """Detected log ratios and symmetric errors in dex, keyed by nii, sii and oiii."""
        if "NII_BPT" not in self.images:
            raise ValueError("BPT ratios require a gas product")
        rv = self.provenance["settings"]["gas"]["rv"] if self.schema in GAS_BPT_COVARIANCE_VERSIONS else None
        pairs, errors, zero, detected = _bpt_inputs(self.images, self.masks, self.schema, rv, self.metadata)
        if detected is None:
            detected = {k: self.masks[k + "_DETECTED"] for k in BPT_LINES}
        axes = measured_bpt_ratios(pairs, detected, ratio_errors=errors, floor_errors=zero)
        return dict(zip(bpt_errors.AXES, axes, strict=True))

    def _ha_sfr_input(self):
        if "HA_SFR_INPUT" in self.images:
            return self.images["HA_SFR_INPUT"]
        # Since schema 0.5 EBVND=0 leaves observed Hα intact outside BALMER.
        flux = self.images["HA6562_FLUX_CORR"]
        noise = self.provenance["settings"]["gas"]["noise"]
        return np.where(self.masks["BALMER"], flux, np.maximum(noise, flux))

    def _selection(self, region):
        key = self.image_name(region)
        if key in self.masks:
            return self.masks[key]
        # Older files store some of these regions. Rebuild only missing filters.
        if key == "SFR_UPPER":
            return sfr_upper(self.images["SFR_HA"], self.masks["HII"])
        if key == "UPPER":
            return self.masks["HA6562_BAD"] | (self.masks["HA6562_GOOD"] & self.masks["HB4861_BAD"])
        if key == "SUBSTITUTED":
            return ~self.masks["BALMER"] & np.isfinite(self._ha_sfr_input())
        if key == "NONSF":
            return self.masks["BALMER"] & ~self._selection("UNCLASSIFIED1") & ~self.masks["HII+COMP"]
        if key == "UNCLASSIFIED1":
            domain = scheme1_domain(self.masks["BPT_CASES"], self.images["NII_BPT_CENTRE"],
                                    self.images["NII_BPT_STABLE"], self.masks["NII_BPT_PAIR"],
                                    self.images["SII_BPT_CENTRE"], self.images["SII_BPT_STABLE"])
            return self.masks["BALMER"] & ~domain
        if key in ("NONHII", "UNCLASSIFIED2"):
            domain = scheme2_domain(self.images["NII_BPT_CENTRE"], self.images["NII_BPT_STABLE"],
                                    self.masks["NII_BPT_PAIR"], self.images["SII_BPT_STABLE"])
            if key == "UNCLASSIFIED2":
                return self.masks["BALMER"] & ~domain
            return domain & ~self.masks["HII"]
        raise KeyError(key)

    def view(self, name, region=None, *, legacy=True):
        """Apply optional region and legacy input cuts to the current recipe."""
        key = self.image_name(name)
        selection = self._selection(region) if region else True
        base = key.removesuffix("_ERR")
        method = FIELD_METHOD.get(base, base)
        gate = {"NE_SII": "SII_DENSITY_VALID", "TE_NII": "NII_TE_VALID",
                "TE_SIII_BR24": "SIII_TE_VALID"}.get(method, method + "_VALID")
        if legacy and key != "NE_SII_ALL" and gate in self.masks:
            selection = selection & self.masks[gate]
        if key in self.masks or key in ("UPPER", "SUBSTITUTED", "SFR_UPPER"):
            return selection & self._selection(key)
        if key in line_flags.FLAGS and key not in self.images:
            line = key.removesuffix("_FLAG")
            data = line_flags.detection_flag(self.masks[line + "_DETECTED"], self.masks[line + "_UNUSABLE"])
        else:
            data = self._ha_sfr_input() if key == "HA_SFR_INPUT" else self.images[key]
        if _signed_quality(key, data):
            return np.where(selection, data, data.dtype.type(NOT_EVALUATED))
        return np.where(selection, data, np.nan)


def _spec(layout, key, values):
    if values.dtype == bool:
        return "1", "boolean", "1", "uint8"
    if key in layout.additions:
        spec = layout.additions[key]
        return spec["unit"], spec["scale"], spec["physical_unit"], spec["dtype"]
    source = layout.sources[key][0]
    dtype = values.dtype.name if key == "CONT_HA_NPIX" else source.dtype
    return source.unit, source.scale, source.physical_unit, dtype


def write_product(path, family, images, metadata, grid, layout, record):
    """Place selection and quality images before all measurements. Verify each stored value."""
    checks = {}
    if family == "stellar":
        images = stellar.measurements(images, metadata, layout)
    elif family == "gas":
        # The internal selections have served the calculations and aperture fits.
        # Rename only at the FITS boundary, before collecting Boolean images.
        names = [name for name in images if name in ("SF", "HII+COMP")]
        if len(names) != 1 or images[names[0]].dtype != bool:
            raise ValueError("Expected one Boolean scheme 1 mask (SF or HII+COMP)")
        stored = _stored_model_masks(images, metadata)
        for name in MODEL_STATUS_SOURCES:
            if name not in images or images[name].dtype != bool:
                raise ValueError(f"Expected Boolean input mask {name}")
            checks[name] = images[name]
        for name, recovered in reconstruct_model_masks(images).items():
            if not np.array_equal(recovered, checks[name]):
                raise ValueError(f"Model status does not reproduce {name}")
        checks.update({k: images[k] for k in (*BPT_CODES, *BPT_MASKS) if k in images})
        checks.update({k: images[k] for k in C20_INTERNAL | C20_INDIVIDUAL_QUALITY if k in images})
        if "models" in metadata or any(k in images for k in strong_lines.ABUNDANCE_KEYS):
            checks.update({k: images[k] for k in strong_lines.QUALITY_KEYS})
            # Each validity mask includes the method and final abundance cuts.
            # Preserve the full internal maps used by the original C20 calculation.
            images = images.copy()
            for key in strong_lines.ABUNDANCE_KEYS:
                images[key] = np.where(checks[key + "_VALID"], images[key], np.nan)
        flags, exceptions = line_flags.encode(images, metadata["coverage"]["lines"])
        checks.update({k: images[k] for k in line_flags.MASKS if k in images})
        if exceptions or line_flags.EXCEPTIONS in metadata:
            metadata = dict(metadata)
            metadata.pop(line_flags.EXCEPTIONS, None)
            if exceptions:
                metadata[line_flags.EXCEPTIONS] = exceptions
        images = {GAS_ALIASES.get(k, k): v for k, v in images.items()
                  if k not in GAS_INTERNAL_FIELDS or k in stored}
        images.update(flags)
        images["SFR_UPPER"] = sfr_upper(images["SFR_HA"], images["HII"])
    quality = [key for key in layout.quality if key in images]
    quality.extend(k for k, v in images.items() if v.dtype == bool and k not in quality)
    order = quality + [k for k in layout.measurements if k in images]
    if len(order) != len(images) or set(order) != set(images):
        raise ValueError(f"Unsupported or duplicate {family} fields {set(images) - set(order)}")
    masks = [k for k in quality if images[k].dtype == bool]
    info = dict(path=path.name, metadata=metadata, order=order, quality=quality, masks=masks)
    if family == "stellar":
        info.update(schema=layout.version, provsha=fingerprint(record))
        head = stellar.primary(record, metadata, layout.version)
    else:
        if family == "gas":
            info["schema"] = GAS_SCHEMA
        head = fits.Header(dict(ORIGIN="SIGMAnGO", PROFILE=PROFILE, MODULE=family,
                                CUBEID=record["run"]["cube"], RUN=record["run"]["band"],
                                BUILD=record["build"], SCHEMAV=info.get("schema", record["schema"]),
                                PROVSHA=fingerprint(record), METASHA=fingerprint(info)))
    if family == "gas":
        config = record["settings"]["gas"]
        head["EBVND"] = (0.0, "Assumed gas E(B-V) [mag] for resolved Balmer ND")
        head["BDNMC"] = (FLOOR_DRAWS, "Draws for detected Balmer errors at E(B-V)=0")
        head["BDSEED"] = (FLOOR_SEED, "Seed for paired Gaussian Balmer flux draws")
        head["SLZMIN"] = (strong_lines.FINAL_RANGE[0], "Inclusive strong-line minimum in 12+log(O/H)")
        head["SLZMAX"] = (strong_lines.FINAL_RANGE[1], "Inclusive strong-line maximum in 12+log(O/H)")
        head.add_comment("Apply SLZMIN and SLZMAX after each strong-line calibration.")
        head.add_comment("Balmer ND: E(B-V) error is NaN. Line fluxes and errors stay raw.")
        head.add_comment("SFR uses corrected H-alpha if BALMER, else max(raw H-alpha, NOISE).")
        head.add_comment("See SFR_UPPER for upper-limit treatment of finite SFR outside HII.")
        for name, sources in MODEL_STATUS_SOURCES.items():
            for key in sources:
                if key in images:
                    head.add_comment(f"{name} = {key} != {NOT_EVALUATED}. Include failed fits (0).")
        c20 = metadata["c20"]
        head["C20RECP"] = (c20["id"], "MAUVE C20 calculation")
        head["O3S2DEN"] = (c20["o3s2_denominator"], "Balmer line dividing [S II] in O3S2")
        head["C20PRIOR"] = ("D16", "v1 uses unmasked D16 in [7.63,9.23], else 8.69")
        head["C20XMIN"], head["C20XMAX"] = c20["x_range"]
        plasma = metadata["plasma"]
        head.update(PYNEB=plasma["pyneb"], NETEMP=plasma["temperature_k"],
                    NEFLOOR=plasma["floor_cm3"], NEEXACT=plasma["exact_threshold_cm3"],
                    CUT_SN=config["cut"], NOISE=config["noise"])
        if "oii_expression" in plasma:
            head["OIIEXPR"] = (plasma["oii_expression"], "Four red [O II] transitions")
        if "models" in metadata:
            qz, nb, jy = (metadata["models"][k]["recipe"] for k in ("pyqz", "nebulabayes", "jy22"))
            head.update(PYQZVER=qz["package"], PYQZSEED=qz["seed"], PYQZDRAW=qz["draws"],
                        NBAYVER=nb["package"], NBGRERR=nb["grid_error"],
                        JY22CUT=jy["chi2_max"], JY22OFF=jy["depletion_dex"], JY22SHA=jy["grid_sha256"])
            head.add_comment("pyqz and NebulaBayes use corrected spectra. JY22 uses raw spectra.")
            head.add_comment("HII and HII+COMP use HII and SF aperture keys in the manifest.")
        head.update(DUSTLAW=config["law"], DIST_MPC=config["distance_mpc"], SFRIMF=config["imf"],
                    AREAKPC2=metadata["geometry"]["area_kpc2"], INCLFACT=metadata["geometry"]["inclination_factor"],
                    LMIN=metadata["coverage"]["lower"], LMAX=metadata["coverage"]["upper"])
    elif family == "ewha":
        head.update(REDSHIFT=metadata["redshift"], MAXCOUNT=metadata["max_count"])
    hdus = [fits.PrimaryHDU(header=head)]
    sky = celestial(grid)
    for key in order:
        data = images[key]
        unit, scale, physical, dtype = _spec(layout, key, data)
        if data.dtype != bool and data.dtype.name != dtype:
            raise ValueError(f"Wrong precision for {key}: {data.dtype} instead of {dtype}")
        hdu = fits.ImageHDU(data.astype(dtype, copy=False), header=sky, name=key)
        hdu.header.update(BUNIT=unit, PHYSUNIT=physical, SCALE=scale,
                          SECTION="quality" if key in quality else "measurement")
        if key in masks:
            hdu.header["MASKTRUE"] = (1, "Satisfies the named selection")
        if key in line_flags.FLAGS:
            hdu.header.update(CUT_SN=head["CUT_SN"], NOISE=head["NOISE"])
        if key == "GAS_E_BV":
            hdu.header.add_comment(f"Balmer decrement. H-alpha/H-beta floored at {config['intrinsic']:g} for BALMER.")
            hdu.header.add_comment("If BALMER fails inside the footprint, use EBVND from the primary.")
        if key == "GAS_E_BV_ERR":
            hdu.header.add_comment("Propagated H-alpha and H-beta errors. NaN for assumed reddening.")
        if key in ("HA6562_FLUX_ERR_CORR", "HB4861_FLUX_ERR_CORR"):
            hdu.header.add_comment("For E(B-V)>0, both Balmer lines share a fractional error.")
            hdu.header.add_comment("Propagated jointly from independent raw H-alpha and H-beta errors.")
            hdu.header.add_comment("BALMER=1 at E(B-V)=0: max(F-P16,P84-F) about the measured flux F.")
            hdu.header.add_comment("Apply the decrement floor per draw. See BDNMC and BDSEED.")
        if key in PLASMA_COMMENTS:
            hdu.header.add_comment(PLASMA_COMMENTS[key])
        _describe_quality(hdu.header, key)
        if _signed_quality(key, data):
            hdu.header["MISSCODE"] = (NOT_EVALUATED, "No value. Keep distinct from zero.")
        if key in MODEL_COMMENTS:
            hdu.header.add_comment(MODEL_COMMENTS[key])
        if family == "gas" and key in STRONG_ABUNDANCES:
            for card in ("SLZMIN", "SLZMAX"):
                hdu.header[card] = (head[card], head.comments[card])
        if key in strong_lines.ABUNDANCE_KEYS:
            hdu.header.add_comment("NaN for missing or rejected abundance. No region cut applied.")
        if key == "O_H_D16":
            hdu.header["D16MIN"] = (strong_lines.D16_RANGE[0], "Inclusive lower bound in 12+log(O/H)")
            hdu.header["D16MAX"] = (strong_lines.D16_RANGE[1], "Inclusive upper bound in 12+log(O/H)")
        if key == "O_H_PG16_SCAL":
            hdu.header["PG16MIN"] = (strong_lines.PG16_SCAL_RANGE[0], "Inclusive lower bound in 12+log(O/H)")
            hdu.header["PG16MAX"] = (strong_lines.PG16_SCAL_RANGE[1], "Inclusive upper bound in 12+log(O/H)")
            hdu.header.add_comment("Pilyugin & Grebel (2016) S calibration. Adopted Te sample limits.")
        if key == "O_H_N2S2_N06":
            hdu.header["N06MIN"] = (strong_lines.N06_RANGE[0], "Exclusive lower bound in 12+log(O/H)")
            hdu.header["N06MAX"] = (strong_lines.N06_RANGE[1], "Exclusive upper bound in 12+log(O/H)")
            hdu.header.add_comment("Nagao et al. (2006). Positive corrected NII6583, SII6716, SII6730.")
        if key in INDEX_LIMITS:
            index, calibration = key.removeprefix("O_H_").split("_")
            low, high = INDEX_LIMITS[key]
            hdu.header[calibration + "MIN"] = (low, f"Exclusive lower bound on the {index} index")
            hdu.header[calibration + "MAX"] = (high, f"Exclusive upper bound on the {index} index")
            if key == "O_H_N2_M13":
                hdu.header.add_comment("N2 sensitivity decreases near -0.4 (Marino et al. 2013).")
            if key == "O_H_N2_PP04":
                hdu.header.add_comment("Pettini & Pagel (2004), equation 2, cubic N2 calibration.")
            if key == "O_H_O3N2_PP04":
                hdu.header.add_comment("Pettini & Pagel (2004), equation 3, linear O3N2 calibration.")
        if "_NEBULABAYES_CI68_" in key:
            hdu.header.add_comment("Signed infinity denotes an open limit. NaN denotes missing data.")
        if family == "stellar" and key.endswith("_ERR"):
            hdu.header.add_comment("Formal uncertainty. See the primary header for included terms.")
        if key in ("NII_BPT", "SII_BPT"):
            hdu.header.add_comment("-1 unknown or non-detection, 0 unclassified, 1-3 stable class")
            hdu.header.add_comment("Corrected centre and four axis offsets at +/-1 sigma must agree.")
            hdu.header.add_comment("E(B-V)>0: propagate raw errors through the shared decrement.")
            hdu.header.add_comment("Detected E(B-V)=0: see bpt_floor_errors_dex in the gas manifest.")
            hdu.header.add_comment("1 H II, " + ("2 composite, 3 AGN" if key == "NII_BPT" else "2 LINER, 3 Seyfert"))
        if key == "COMBINED_C20_NMETHOD":
            hdu.header.add_comment("0-6 C20 estimates with finite abundance and positive finite error.")
        elif key.startswith("C20_") and key.endswith("_NROOT"):
            hdu.header.add_comment("Allowed roots. -1 no usable ratio, 0 no solution in range")
        elif key == "COMBINED_C20_SCATTER":
            hdu.header.add_comment("Weighted RMS in dex. Zero for one contributor, NaN for none.")
        elif key.endswith("_C20_VALID"):
            hdu.header.add_comment("Accepted solution before HII or HII+COMP selection")
        elif key == "O_H_COMBINED_C20_ERR":
            hdu.header.add_comment("sqrt(1/sum(w) + COMBINED_C20_SCATTER^2), w = 1/sigma^2.")
            hdu.header.add_comment("Covariance between methods is omitted.")
        if key in ("O_H_O3S2_C20", "O_H_COMBINED_C20"):
            hdu.header["O3S2DEN"] = head["O3S2DEN"]
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, checksum=True, output_verify="exception")
    info["sha256"] = digest(path)
    if family == "stellar":
        info["metasha"] = fingerprint(info)
    reopened = _read(path, family, info, record, layout if family == "stellar" else None)
    check_grid(reopened.grid, grid)
    for name, original in checks.items():
        if not np.array_equal(original, reopened.images[name], equal_nan=True):
            raise ValueError(f"Changed reconstructed field {name}")
    for key, original in images.items():
        saved = reopened.images[key]
        if (not np.array_equal(original, saved, equal_nan=True)
                or (original.dtype.kind == "f" and
                    np.any((original == 0) & (np.signbit(original) != np.signbit(saved))))):
            raise ValueError(f"Changed image {key}")
    return info


def corrected_line_pairs(lines):
    """Native measurement order for the lines present in this product."""
    return [line + suffix for line in lines for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR")]


def _gas_aliases(info):
    """Validate the versioned mask inventory before enabling lookup aliases."""
    stored = set()
    if "schema" not in info:
        name, excluded = "SF", {"HII+COMP"}
    elif info["schema"] == "0.2":
        name, excluded = "SF", GAS_FOOTPRINT_MASKS | {"HII+COMP"}
    elif info["schema"] == "0.3":
        name, excluded = "HII+COMP", GAS_INTERNAL_03 | {"SF"}
    elif info["schema"] == "0.4":
        name, excluded = "HII+COMP", GAS_INTERNAL_04 | {"SF"}
    elif info["schema"] == "0.5":
        name, excluded = "HII+COMP", GAS_INTERNAL_05 | {"SF", "HA_SFR_INPUT"}
    elif info["schema"] in GAS_MODEL_VERSIONS:
        stored = _stored_model_masks(info["order"], info["metadata"])
        internal = {"0.6": GAS_INTERNAL_06 | {"HA_SFR_INPUT"}, "0.7": GAS_INTERNAL_07,
                    "0.8": GAS_INTERNAL_08, "0.9": GAS_INTERNAL_09,
                    "0.10": GAS_INTERNAL_010,
                    **dict.fromkeys(GAS_STRONG_VERSIONS, GAS_INTERNAL_FIELDS)}[info["schema"]]
        name, excluded = "HII+COMP", (internal - stored) | {"SF"}
    else:
        raise ValueError("Unexpected gas schema")
    if info.get("schema") in GAS_LINE_VERSIONS:
        lines = info["metadata"]["coverage"]["lines"]
        expected = {line + "_FLAG" for line in lines}
        if (len(expected) != len(lines) or not expected <= line_flags.FLAGS
                or any(line_flags.FLAGS.intersection(info[k]) != expected for k in ("order", "quality"))
                or line_flags.FLAGS.intersection(info["masks"])):
            raise ValueError("Unexpected gas line flag inventory")
    for field in ("order", "quality", "masks"):
        names = [imported_gas_name(k) for k in info[field]]
        if (len(set(names)) != len(names) or (info.get("schema") in GAS_PG16_VERSIONS and names != info[field])
                or names.count(name) != 1 or excluded.intersection(names)
                or any(info[field].count(key) != 1 for key in stored)):
            raise ValueError(f"Unexpected gas mask inventory in {field}")
        if info[field].count("SFR_UPPER") != int(info.get("schema") in GAS_SFR_VERSIONS):
            raise ValueError(f"Unexpected SFR_UPPER inventory in {field}")
    # Only earlier partial comparisons can omit the pair. From 0.22 both
    # reddening maps are needed to recover the BPT axis offsets.
    if info.get("schema") in GAS_REDDENING_VERSIONS:
        pair = list(GAS_REDDENING_NAMES.values())
        start = len(info["quality"])
        required = (info["schema"] in GAS_BPT_COVARIANCE_VERSIONS or "models" in info["metadata"]
                    or any(k in info["order"] for k in pair))
        if (any(k in info["order"] for k in GAS_REDDENING_NAMES)
                or (required and info["order"][start:start + 2] != pair)):
            raise ValueError("Expected GAS_E_BV and GAS_E_BV_ERR as the first gas measurements")
        if info["schema"] in GAS_PAIRED_VERSIONS:
            if required:
                start += len(pair)
            pairs = corrected_line_pairs(info["metadata"]["coverage"]["lines"])
            if info["order"][start:start + len(pairs)] != pairs:
                raise ValueError("Expected adjacent corrected flux and error pairs in coverage order")
    elif set(GAS_REDDENING_NAMES.values()).intersection(info["order"]):
        raise ValueError("Unexpected reddening name for earlier gas schema")
    aliases = GAS_ALIASES.copy() if name == "HII+COMP" else {"HII+COMP": "SF"}
    if info.get("schema") in GAS_COMBINED_VERSIONS:
        aliases["COMBINED_C20_FORMAL_ERR"] = "COMBINED_C20_IVAR_ERR"
    elif "COMBINED_C20_FORMAL_ERR" in info["order"]:
        aliases["COMBINED_C20_IVAR_ERR"] = "COMBINED_C20_FORMAL_ERR"
    return aliases


def _read(path, family, info, record, stellar_layout=None):
    if digest(require_file(path)) != info["sha256"]:
        raise ValueError(f"Product digest mismatch for {path.name}")
    images, masks, aliases = {}, {}, {}
    native = family == "stellar" and "schema" in info
    version = record["schema"]
    if family == "gas":
        version = info.get("schema", version)
        aliases = _gas_aliases(info)
    with fits.open(path, memmap=False, do_not_scale_image_data=True) as hdus:
        head = hdus[0].header
        if native:
            mc = info["metadata"]["templates"]["mc"].get("used", 0)
            if (info["schema"] != stellar_layout.version or info["masks"] or info["quality"]
                    or info["order"] != stellar_layout.expected(mc >= 2)
                    or info.get("provsha") != fingerprint(record)
                    or info.get("metasha") != fingerprint({k: v for k, v in info.items() if k != "metasha"})):
                raise ValueError("Unexpected stellar schema, provenance or image order")
            stellar.verify_header(head, stellar.primary(record, info["metadata"], stellar_layout.version))
            aliases = stellar_layout.aliases
        elif (head.get("PROFILE") != PROFILE or head["MODULE"] != family
                or head["SCHEMAV"] != version
                or head["PROVSHA"] != fingerprint(record)
                or head["METASHA"] != fingerprint({k: v for k, v in info.items() if k != "sha256"})):
            raise ValueError("Unexpected FITS identity, provenance or image order")
        elif family == "stellar":
            aliases = {v: k for k, v in stellar_layout.aliases.items()}
        if (family == "gas" and version in GAS_FLOOR_MC_VERSIONS
                and (head.get("BDNMC"), head.get("BDSEED")) != (FLOOR_DRAWS, FLOOR_SEED)):
            raise ValueError("Unexpected Balmer floor sampling settings")
        if ([h.name for h in hdus[1:]] != info["order"]
                or len(set(info["order"])) != len(hdus) - 1
                or info["order"][:len(info["quality"])] != info["quality"]):
            raise ValueError("Unexpected FITS identity, provenance or image order")
        sky = celestial(hdus[1].header)
        for hdu in hdus:
            if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
                raise ValueError(f"Checksum mismatch for {hdu.name}")
            if (family == "gas" and version in GAS_FINAL_CUT_VERSIONS
                    and (hdu is hdus[0] or hdu.name in STRONG_ABUNDANCES)):
                if (hdu.header.get("SLZMIN"), hdu.header.get("SLZMAX")) != strong_lines.FINAL_RANGE:
                    raise ValueError(f"Unexpected final strong-line interval for {hdu.name}")
                # The original C20 recipe is entirely within this interval.
                # The other seven maps are checked by reconstruct_strong_lines.
                if hdu.name in STRONG_ABUNDANCES and hdu.name not in strong_lines.ABUNDANCE_KEYS:
                    if not (np.isnan(hdu.data) | strong_lines.in_range(hdu.data, *strong_lines.FINAL_RANGE)).all():
                        raise ValueError(f"Out-of-range C20 abundance in {hdu.name}")
            if hdu is hdus[0]:
                continue
            check_grid(hdu.header, sky)
            values = hdu.data
            if native:
                spec = stellar_layout.additions[hdu.name]
                if (values.dtype.name != spec["dtype"] or hdu.header.get("SECTION") != "measurement"
                        or hdu.header.get("BUNIT") != spec["unit"] or hdu.header.get("SCALE") != spec["scale"]
                        or hdu.header.get("PHYSUNIT") != spec["physical_unit"]):
                    raise ValueError(f"Unexpected stellar field metadata for {hdu.name}")
            if values.shape != hdus[1].shape or values.ndim != 2:
                raise ValueError(f"Inconsistent shape for {hdu.name}")
            if (family == "gas" and version in GAS_D16_VERSIONS and hdu.name == "O_H_D16"
                    and (hdu.header.get("D16MIN"), hdu.header.get("D16MAX")) != strong_lines.D16_RANGE):
                raise ValueError("Unexpected D16 abundance interval")
            if (family == "gas" and version in GAS_PG16_VERSIONS and hdu.name == "O_H_PG16_SCAL"
                    and (hdu.header.get("PG16MIN"), hdu.header.get("PG16MAX")) != strong_lines.PG16_SCAL_RANGE):
                raise ValueError("Unexpected PG16 S calibration abundance interval")
            if (family == "gas" and version in GAS_N06_VERSIONS and hdu.name == "O_H_N2S2_N06"
                    and (hdu.header.get("N06MIN"), hdu.header.get("N06MAX")) != strong_lines.N06_RANGE):
                raise ValueError("Unexpected N06 abundance interval")
            if family == "gas" and hdu.name in INDEX_LIMITS:
                calibration = hdu.name.rsplit("_", 1)[1]
                bounds = (hdu.header.get(calibration + "MIN"), hdu.header.get(calibration + "MAX"))
                if version in INDEX_VERSIONS[calibration] and bounds != INDEX_LIMITS[hdu.name]:
                    raise ValueError(f"Unexpected {calibration} index interval for {hdu.name}")
            if (family == "gas" and version in GAS_LINE_VERSIONS and hdu.name in line_flags.FLAGS
                    and (hdu.header.get("SECTION") != "quality" or hdu.header.get("SCALE") != "code"
                         or "MASKTRUE" in hdu.header or hdu.header.get("CUT_SN") != head["CUT_SN"]
                         or hdu.header.get("NOISE") != head["NOISE"])):
                raise ValueError(f"Invalid line flag metadata for {hdu.name}")
            if (family == "gas" and version in GAS_MODEL_VERSIONS
                    and any(hdu.name in group for group in MODEL_STATUS_SOURCES.values())
                    and (hdu.name not in info["quality"] or hdu.header.get("MISSCODE") != NOT_EVALUATED)):
                raise ValueError(f"Invalid model status metadata for {hdu.name}")
            name = hdu.name
            if family == "gas" and version not in GAS_PG16_VERSIONS:
                name = imported_gas_name(name)
            if family == "gas" and version not in GAS_REDDENING_VERSIONS:
                name = GAS_REDDENING_NAMES.get(name, name)
            if hdu.name in info["masks"]:
                if values.dtype != np.uint8 or not np.isin(values, (0, 1)).all():
                    raise ValueError(f"Invalid selection {hdu.name}")
                values = masks[name] = values.astype(bool)
            values.flags.writeable = False
            images[name] = values
    if family == "gas":
        if version in GAS_SFR_VERSIONS and (
                "HII" not in masks or "SFR_HA" not in images
                or not np.array_equal(masks["SFR_UPPER"], sfr_upper(images["SFR_HA"], masks["HII"]))):
            raise ValueError("SFR_UPPER must select exactly the finite SFR_HA values outside HII")
        derived = reconstruct_model_masks(images) if version in GAS_MODEL_VERSIONS else {}
        if version in GAS_LINE_VERSIONS:
            meta = info["metadata"]
            derived.update(line_flags.decode(images, meta["coverage"]["lines"], meta.get(line_flags.EXCEPTIONS, {})))
        if version in GAS_BPT_VERSIONS:
            rv = record["settings"]["gas"]["rv"] if version in GAS_BPT_COVARIANCE_VERSIONS else None
            derived.update(reconstruct_bpt_diagnostics(images, {**masks, **derived}, version=version, rv=rv,
                                                       metadata=info["metadata"]))
        # Single-model comparisons can omit entire abundance families.
        if version in GAS_STRONG_VERSIONS and (
                "models" in info["metadata"] or any(k in images for k in strong_lines.ABUNDANCE_KEYS)):
            derived.update(reconstruct_strong_lines(images, version=version))
        if version in GAS_COMBINED_VERSIONS and ("models" in info["metadata"] or any("C20" in k for k in images)):
            derived.update(reconstruct_combined_c20(images))
            if version in GAS_INDIVIDUAL_VERSIONS:
                derived.update(reconstruct_individual_c20(images, version=version))
        images = _GasImages(images, aliases, derived)
        masks = _GasImages(masks, aliases, {k: v for k, v in derived.items() if v.dtype == bool})
    return FreshProduct(images, masks, sky, record, info["metadata"], aliases, head["SCHEMAV"])


def read_fresh(manifest, family):
    """Load one verified independent module without requiring any other build."""
    path = require_file(Path(manifest))
    doc = json.loads(path.read_text())
    if doc.get("profile") != PROFILE or doc.get("status") != "complete" or family not in ("stellar", "gas", "ewha"):
        raise ValueError("Expected a complete private stellar, gas or EW build")
    record = doc["provenance"]
    schema = load_schema()
    if record.get("schema") != schema.version:
        raise ValueError("Unsupported FRESH-1 schema")
    run = Run(**record["run"])
    info = doc["products"][family]
    if info["path"] != f"{run.run_id}_{family}.fits":
        raise ValueError("Invalid product path")
    return _read(path.parent / info["path"], family, info, record, schema.native_stellar)
