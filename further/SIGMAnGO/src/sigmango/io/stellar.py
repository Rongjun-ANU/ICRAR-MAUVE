"""Native stellar HDU selection and primary metadata for FRESH-1."""

from datetime import datetime, timezone

from astropy.io import fits
import numpy as np

from ..surveys.mauve import Run


INTERNAL = ("PHOT_VALID", "PHOT_BIN_VALID", "PHOT_USE_STAT", "STELLAR_EBV_ERR_USED",
            "STELLAR_MASS_VALID")


def measurements(images, metadata, layout):
    """Check the internal selections before dropping them from the delivered maps."""
    missing = set(INTERNAL) - images.keys()
    if missing or any(images[k].dtype != bool for k in INTERNAL):
        raise ValueError("Missing or invalid internal stellar selections")
    member = images["PHOT_BIN_VALID"]
    if (np.any(member & ~images["PHOT_VALID"])
            or not np.array_equal(member, np.isfinite(images["MAGNITUDE_R_UNCORRECTED"]))
            or not np.array_equal(images["PHOT_USE_STAT"], np.isfinite(images["MAGNITUDE_R_UNCORRECTED_ERR"]))
            or not np.array_equal(images["STELLAR_MASS_VALID"], np.isfinite(images["LOGMSTAR"]))
            or (not metadata["ebv_error_source"] and images["STELLAR_EBV_ERR_USED"].any())):
        raise ValueError("Inconsistent internal stellar selections")
    selected = {layout.aliases.get(k, k): v for k, v in images.items() if k not in INTERNAL}
    expected = layout.expected(metadata["templates"]["mc"].get("used", 0) >= 2)
    if (len(selected) + len(INTERNAL) != len(images) or set(selected) != set(expected)
            or any(a.dtype != np.float64 for a in selected.values())):
        raise ValueError("Unexpected stellar measurement names or precision")
    return selected


def primary(record, meta, version):
    """Use the selected fit's CONFIG values and the calibration applied to the images."""
    run = Run(**record["run"])
    cfg = record["settings"]["stellar"]
    fit = meta["templates"]
    nmc = fit["mc"].get("used", 0)
    created = datetime.fromisoformat(record["created_utc"]).astimezone(timezone.utc)
    h = fits.Header()
    h["ORIGIN"] = "SIGMAnGO"
    h["SIGMVER"] = (record["runtime"]["sigmango"], "SIGMAnGO software version")
    h["NGISTVER"] = (fit["ngist_version"], "nGIST version of the MAUVE input series")
    h["SCHEMAV"] = (version, "Native stellar schema")
    h["DATE"] = (created.replace(tzinfo=None).isoformat(timespec="seconds"), "Build UTC")
    h["MODULE"] = "stellar"
    h["CUBEID"] = run.cube
    h["RUN"] = (run.band, "MAUVE wavelength branch")
    h["VARIANT"] = (run.variant, "Stellar fit variant")
    h["RUN_ID"] = (run.run_id, "nGIST run identifier")
    h["SFHMETH"] = (fit["method"], "Stellar population fitting method")
    h["LMIN"] = (fit["lmin"], "[Angstrom] Rest-frame SFH lower limit")
    h["LMAX"] = (fit["lmax"], "[Angstrom] Rest-frame SFH upper limit")
    h["VELSCALE"] = (fit["galaxy_velscale"], "[km/s/pixel] Galaxy spectral sampling")
    h["MDEG"] = (fit["mdeg"], "Multiplicative Legendre polynomial degree")
    h["REGUL"] = (fit["regul"], "SFH regularisation strength")
    h["FIXKIN"] = (fit["fixed"], "Stellar kinematics fixed in SFH fit")
    h["SFHMASK"] = (fit["spec_mask"], "SFH spectral mask")
    h["IMF"] = cfg["imf"]
    h["NORMTEMP"] = (fit["norm_temp"], "nGIST template normalisation")
    h["MLMODE"] = (cfg["weights"], "SFH weight conversion to R-band M/L")
    h["MLNORM"] = ("NGIST_PREPARED", "Template normalisation used for M/L")
    h["SSPLIB"] = (record["inputs"]["templates"]["name"], "Stellar template library")
    h["MLTABLE"] = (record["inputs"]["photometry"]["name"], "R-band M/L reference")
    h["FILTER"] = cfg["filter"]
    h["MAGSYS"] = "AB"
    h["MSUN_R"] = (cfg["solar_mag_ab"], "[mag] Solar absolute R magnitude")
    h["RMINCOV"] = (meta["photometry"]["min_filter_support_fraction"], "Minimum weighted R filter coverage")
    h["RPHOT"] = ("BIN_MEAN", "Mean flux per contributing spaxel in a bin")
    h["DUSTLAW"] = (cfg["law"], "Stellar attenuation law")
    h["R_V"] = (cfg["rv"], "Total to selective attenuation ratio")
    h["ATTWAVE"] = (cfg["effective_um"], "[um] Wavelength used for attenuation")
    h["K_R"] = (meta["k_r"], "A_R / stellar E(B-V)")
    h["DIST_MPC"] = (cfg["distance_mpc"], "[Mpc] Adopted distance")
    h["AREAKPC2"] = (meta["geometry"]["area_kpc2"], "[kpc2] Projected area per spaxel")
    h["INCLDEG"] = (cfg["inclination_deg"], "[deg] Inclination, undefined for projected maps")
    h["Q0"] = (cfg["q0"], "Intrinsic disc thickness")
    h["INCLFACT"] = (meta["geometry"]["inclination_factor"], "Surface density inclination factor")
    h["EBVERR"] = (meta["ebv_error_source"] or "ABSENT", "Stellar E(B-V) error source")
    h["MLERR"] = ("MC" if nmc else "ABSENT", "R-band M/L uncertainty source")
    if nmc:
        h["MLNMC"] = (nmc, "MC draws used in at least one bin")
        h.add_comment("ML_R_ERR is half the P84-P16 range of M/L across usable draws.")
        h.add_comment("The manifest gives MC counts per bin. At least two are required.")
    h.add_comment("Formal errors propagate MUSE STAT assuming independent samples.")
    h.add_comment("Stellar E(B-V) and M/L errors enter the mass errors where available.")
    h.add_comment("Distance, geometry and stellar population systematics are excluded.")
    h.add_comment("Spaxels in the same spatial bin share the fitted quantities.")
    h.add_comment("FLUX_R_CORR, MAG_R_CORR and L_R include stellar attenuation correction.")
    return h


def verify_header(header, expected):
    for key in expected:
        if key == "COMMENT":
            continue
        value = expected[key]
        # FITS decimal cards round some floating-point values.
        if key not in header or header.count(key) != 1 or (header[key] != value and not (
                isinstance(value, float) and isinstance(header[key], (int, float))
                and np.isclose(header[key], value, rtol=1e-13, atol=0.))):
            raise ValueError(f"Unexpected stellar header keyword {key}")
    if (any(k in header for k in ("PROFILE", "BUILD", "PROVSHA", "METASHA"))
            or ("MLNMC" in header) != ("MLNMC" in expected)):
        raise ValueError("Unexpected stellar metadata in primary header")
