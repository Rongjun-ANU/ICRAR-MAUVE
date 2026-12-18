"""Private calculation products. One named image per quantity and explicit masks."""

from dataclasses import dataclass
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from ..coverage import FIELD_METHOD
from ..geometry import check_grid
from ..metallicity.direct_method import SOLVER_FLAGS
from ..models.inputs import NOT_EVALUATED
from ..regions import BPT_CODES
from ..surveys.mauve import Run
from .inputs import require_file
from .legacy import celestial
from .provenance import digest, fingerprint
from .schema import load_schema

PROFILE = "FRESH-1"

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
    if key in BPT_CODES:
        header.add_comment("Before detection cuts. 0 no class. 1 HII. " +
                           ("2 composite. 3 AGN." if key.startswith("NII_") else "2 LINER. 3 Seyfert."))
        if key.endswith("_STABLE"):
            header.add_comment("Four offsets agree. Disagreement also gives 0.")
    elif key == "NII_BPT_PAIR":
        header.add_comment("All four nitrogen offsets in HII or composite.")
    elif key == "BPT_CASES":
        header.add_comment("BALMER and explicit GOOD or BAD for both NII6583 and OIII5006.")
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

STELLAR_MASKS = {
    "PHOT_VALID": "Finite observed R magnitude, including unbinned pixels",
    "PHOT_BIN_VALID": "Valid R photometry and a nonnegative spatial BINID",
    "PHOT_USE_STAT": "Bin error from STAT on its finite subset",
    "STELLAR_EBV_ERR_USED": "Finite stellar E(B-V) error propagated in this pixel",
    "STELLAR_MASS_VALID": "Finite, positive stellar mass in this pixel",
}


@dataclass
class FreshProduct:
    images: dict
    masks: dict
    grid: fits.Header
    provenance: dict
    metadata: dict

    def view(self, name, region=None, *, legacy=True):
        """Apply optional region and legacy input cuts to the current recipe."""
        key = name.upper()
        selection = self.masks[region.upper()] if region else True
        base = key.removesuffix("_ERR")
        method = FIELD_METHOD.get(base, base)
        gate = {"NE_SII": "SII_DENSITY_VALID", "TE_NII": "NII_TE_VALID",
                "TE_SIII_BR24": "SIII_TE_VALID"}.get(method, method + "_VALID")
        if legacy and key != "NE_SII_ALL" and gate in self.masks:
            selection = selection & self.masks[gate]
        if key in self.masks:
            return selection & self.masks[key]
        data = self.images[key]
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
    quality = [key for key in layout.quality if key in images]
    quality.extend(k for k, v in images.items() if v.dtype == bool and k not in quality)
    order = quality + [k for k in layout.measurements if k in images]
    if len(order) != len(images) or set(order) != set(images):
        raise ValueError(f"Unsupported or duplicate {family} fields {set(images) - set(order)}")
    masks = [k for k in quality if images[k].dtype == bool]
    info = dict(path=path.name, metadata=metadata, order=order, quality=quality, masks=masks)
    head = fits.Header(dict(ORIGIN="SIGMAnGO", PROFILE=PROFILE, MODULE=family,
                            CUBEID=record["run"]["cube"], RUN=record["run"]["band"],
                            BUILD=record["build"], SCHEMAV=record["schema"],
                            PROVSHA=fingerprint(record), METASHA=fingerprint(info)))
    if family == "gas":
        config = record["settings"]["gas"]
        head["EBVND"] = (0.0, "Assumed gas E(B-V) [mag] for resolved Balmer ND")
        head.add_comment("Balmer ND: E(B-V) error is NaN. Line fluxes and errors stay raw.")
        c20 = metadata["c20"]
        head["C20RECP"] = (c20["id"], "MAUVE C20 calculation")
        head["O3S2DEN"] = (c20["o3s2_denominator"], "Balmer line dividing [S II] in O3S2")
        head["C20PRIOR"] = ("D16", "In range, otherwise 8.69")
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
            head.add_comment("HII and SF are selections. See manifest for separate summed fits.")
        head.update(DUSTLAW=config["law"], DIST_MPC=config["distance_mpc"], SFRIMF=config["imf"],
                    AREAKPC2=metadata["geometry"]["area_kpc2"], INCLFACT=metadata["geometry"]["inclination_factor"],
                    LMIN=metadata["coverage"]["lower"], LMAX=metadata["coverage"]["upper"])
    elif family == "stellar":
        config = record["settings"]["stellar"]
        fit = metadata["templates"]
        head.update(VARIANT=record["run"]["variant"], RUN_ID=Run(**record["run"]).run_id,
                    MLMODE=config["weights"], MLNORM="NGIST_PREPARED", NORMTEMP=fit["norm_temp"],
                    LMIN=fit["lmin"], LMAX=fit["lmax"], MDEG=fit["mdeg"], VELSCALE=fit["galaxy_velscale"],
                    FILTER=config["filter"], IMF=config["imf"], DUSTLAW=config["law"],
                    EBVERR=metadata["ebv_error_source"] or "ABSENT",
                    DIST_MPC=config["distance_mpc"], AREAKPC2=metadata["geometry"]["area_kpc2"],
                    INCLFACT=metadata["geometry"]["inclination_factor"])
    else:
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
        if key in STELLAR_MASKS:
            hdu.header.add_comment(STELLAR_MASKS[key])
        if key in PLASMA_COMMENTS:
            hdu.header.add_comment(PLASMA_COMMENTS[key])
        _describe_quality(hdu.header, key)
        if _signed_quality(key, data):
            hdu.header["MISSCODE"] = (NOT_EVALUATED, "No value. Keep distinct from zero.")
        if key in MODEL_COMMENTS:
            hdu.header.add_comment(MODEL_COMMENTS[key])
        if "_NEBULABAYES_CI68_" in key:
            hdu.header.add_comment("Signed infinity denotes an open limit. NaN denotes missing data.")
        if family == "stellar" and key.endswith("_ERR"):
            hdu.header.add_comment("Formal error only. M/L, distance and geometry held fixed.")
            if not metadata["ebv_error_source"]:
                hdu.header.add_comment("No stellar E(B-V) error map. Photometric uncertainty only.")
        if key in ("NII_BPT", "SII_BPT"):
            hdu.header.add_comment("-1 unknown or non-detection, 0 unclassified, 1-3 stable class")
        if key == "COMBINED_C20_METHOD":
            hdu.header.add_comment("Dominant weight. -1 none, 0 O3N2, 1 O3S2, 2 RS32, 3 R3, 4 N2, 5 S2")
        elif key == "COMBINED_C20_NMETHOD":
            hdu.header.add_comment("Number of C20 estimates contributing to the weighted mean")
        elif key.startswith("C20_") and key.endswith("_NROOT"):
            hdu.header.add_comment("Allowed roots. -1 no usable ratio, 0 no solution in range")
        elif key.startswith("C20_") and key.endswith("_WEIGHT"):
            hdu.header.add_comment("Fraction of total inverse variance. Zero for a non-contributor")
        elif key.endswith("_C20_VALID"):
            hdu.header.add_comment("Accepted solution before HII or SF selection")
        elif key == "O_H_COMBINED_C20_ERR":
            hdu.header.add_comment("Formal error and weighted method scatter in quadrature")
        if key in ("O_H_O3S2_C20", "O_H_COMBINED_C20"):
            hdu.header["O3S2DEN"] = head["O3S2DEN"]
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, checksum=True, output_verify="exception")
    info["sha256"] = digest(path)
    reopened = _read(path, family, info, record)
    check_grid(reopened.grid, grid)
    for key, original in images.items():
        saved = reopened.images[key]
        if (not np.array_equal(original, saved, equal_nan=True)
                or (original.dtype.kind == "f" and
                    np.any((original == 0) & (np.signbit(original) != np.signbit(saved))))):
            raise ValueError(f"Changed image {key}")
    return info


def _read(path, family, info, record):
    if digest(require_file(path)) != info["sha256"]:
        raise ValueError(f"Product digest mismatch for {path.name}")
    images, masks = {}, {}
    with fits.open(path, memmap=False, do_not_scale_image_data=True) as hdus:
        head = hdus[0].header
        if (head["PROFILE"] != PROFILE or head["MODULE"] != family
                or head["SCHEMAV"] != record["schema"]
                or head["PROVSHA"] != fingerprint(record)
                or head["METASHA"] != fingerprint({k: v for k, v in info.items() if k != "sha256"})
                or [h.name for h in hdus[1:]] != info["order"]
                or len(set(info["order"])) != len(hdus) - 1
                or info["order"][:len(info["quality"])] != info["quality"]):
            raise ValueError("Unexpected FITS identity, provenance or image order")
        sky = celestial(hdus[1].header)
        for hdu in hdus:
            if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
                raise ValueError(f"Checksum mismatch for {hdu.name}")
            if hdu is hdus[0]:
                continue
            check_grid(hdu.header, sky)
            values = hdu.data
            if values.shape != hdus[1].shape or values.ndim != 2:
                raise ValueError(f"Inconsistent shape for {hdu.name}")
            if hdu.name in info["masks"]:
                if values.dtype != np.uint8 or not np.isin(values, (0, 1)).all():
                    raise ValueError(f"Invalid selection {hdu.name}")
                values = masks[hdu.name] = values.astype(bool)
            values.flags.writeable = False
            images[hdu.name] = values
    return FreshProduct(images, masks, sky, record, info["metadata"])


def read_fresh(manifest, family):
    """Load one verified independent module without requiring any other build."""
    path = require_file(Path(manifest))
    doc = json.loads(path.read_text())
    if doc.get("profile") != PROFILE or doc.get("status") != "complete" or family not in ("stellar", "gas", "ewha"):
        raise ValueError("Expected a complete private stellar, gas or EW build")
    record = doc["provenance"]
    if record.get("schema") != load_schema().version:
        raise ValueError("Unsupported FRESH-1 schema")
    run = Run(**record["run"])
    info = doc["products"][family]
    if info["path"] != f"{run.run_id}_{family}.fits":
        raise ValueError("Invalid product path")
    return _read(path.parent / info["path"], family, info, record)
