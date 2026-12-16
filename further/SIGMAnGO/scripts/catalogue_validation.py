"""Checks against the processing logs at their original precision."""

from collections import Counter
import math
import re

from sigmango.io.provenance import digest
from sigmango.metallicity.curti20 import METHODS
from . import survey_catalogue as survey


def _log_numbers(line):
    """Ignore digits in the labels, such as chi2, JY22, N2 or the contour name."""
    line = line.split(" (")[0].replace("+/-", " ")
    return re.findall(r"(?<![A-Za-z0-9])[-+]?(?:nan|inf|\d+(?:\.\d+)?(?:e[+-]\d+)?)", line)


def _format(value, fmt):
    if value is None:
        return "nan"
    if isinstance(value, str):
        return value.removeprefix("+")
    return format(value, fmt)


def _models(rows, values, ap, dust):
    keys = ("o_h", "log_u", "log_pk")
    numbers = [
        [(ap["n_spax"], "d"), (ap["n_bin"], "d"), (dust["ebv"], ".5f"), (dust["ebv_error"], ".5f")],
        [(values["pyqz"][k], fmt) for k, fmt in (
            [(v+s, ".5f") for v in ("o_h", "log_q", "log_u") for s in ("", "_err")]
            + [("flag", "d"), ("rs_offgrid", ".2f"), ("valid", "d")])],
        [(values["nebulabayes"][k], fmt) for k, fmt in (
            [(v+s, ".5f") for v in keys for s in ("", "_ci68_low", "_ci68_high")]
            + [(v+"_mode", ".5f") for v in keys] + [(v+"_reliable", "d") for v in keys]
            + [("chi2_red", ".4g"), ("n_localmax", "d"), ("flag", "d"), ("valid", "d")])],
        [(values["jy22"][k], fmt) for k, fmt in (
            [(v+s, ".5f") for v in ("o_h", "o_h_pre", "log_u") for s in ("", "_16", "_84")]
            + [("chi2_min", ".4g")] + [("resid_"+v, ".4f") for v in ("n2", "s2", "r3", "norm")]
            + [(v, "d") for v in ("fit_ok", "flag", "valid")])],
    ]
    for line, fields in zip(rows, numbers, strict=True):
        saved = _log_numbers(line)
        expected = [_format(x, fmt) for x, fmt in fields]
        if expected != saved:
            raise ValueError(f"Model fields differ {line} {saved} vs {expected}")
    return sum(map(len, numbers))


def _plasma(text, region, values, apertures):
    rows = text.split("Integrated PyNeb Te-method values:")[-1].split(f"  {region}:\n")[-1].splitlines()
    for i, method, label, key, fmt, unit in (
        (0, "NE_SII", "NE_SII", "ne_sii", ".2f", "cm^-3"),
        (1, "TE_NII", "Te(NII)", "te_nii", ".1f", "K"),
        (4, "NII_K25", "O_H_NII_K25", "o_h", ".4f", "dex"),
    ):
        v = values[method]
        value = _format(v[key], fmt)
        if v[key] is not None and v[key+"_err"] is not None:
            value += " +/- " + _format(v[key+"_err"], fmt)
        flags = ""
        if method == "NE_SII":
            flags = f", fixed20={v['fixed20']}, exact_high_density={v['exact_high_density']}"
        expected = f"{label}: {value} {unit} (n_pix={apertures[method]['n_spax']}{flags})"
        if rows[i].strip() != expected:
            raise ValueError(f"Plasma {region} {rows[i]} vs {expected}")
    if rows[2:4] != ["    O_H_BR24_DIRECT: nan dex (n_pix=0)", "    O_H_NII_OII7325: nan dex (n_pix=0)"]:
        raise ValueError("Unexpected additional plasma coverage")


def logged_photometry(lines, source):
    fields = (
        ("Total R-band magnitude (uncorrected)", "magnitude_r_uncorrected", "mag AB", 3),
        ("Total R-band magnitude (corrected)", "magnitude_r", "mag AB", 3),
        ("Total R-band luminosity", "log_l_r", "log10 L_sun_R", 3),
        ("Total stellar mass (R)", "log_mstar", "log10 M_sun", 3),
        ("Integrated stellar M/L_R", "ml_r", "M_sun/L_sun_R", 4),
    )
    result = {}
    for prefix, key, unit, places in fields:
        matches = [(i, s.split(":")[-1].split()[0]) for i, s in enumerate(lines, 1) if s.startswith(prefix)]
        line, value = matches[-1]
        result[key] = dict(line=line, text=value, unit=unit, decimals=places)
    return dict(**source, fields=result)


def check_logs(d, blocks, audits):
    counts = Counter()
    photometry = {}
    max_delta = 0.
    by_aperture = {}
    for r in d["results"].values():
        by_aperture.setdefault(r["aperture_id"], {})[r["method_id"]] = r
    for cube, audit in audits.items():
        base = audit["whole" if cube == survey.PAIR else cube]
        paths = survey.files(cube)
        inputs = d["archive"][cube]["inputs"]
        for role in ("mass_log", "regular_log", "sfr_log"):
            if digest(paths[role]) != inputs[role]["sha256"]:
                raise ValueError(f"Changed {cube} {role}")
        photometry[cube] = {k: logged_photometry(paths[k].read_text().splitlines(), inputs[k])
                            for k in ("mass_log", "regular_log")}
        for key, field in photometry[cube]["mass_log"]["fields"].items():
            if key == "magnitude_r_uncorrected":
                continue
            if field["text"] != _format(base["stellar"][key], f".{field['decimals']}f"):
                raise ValueError(f"SFH16 mismatch {cube} {key}")
            counts["stellar"] += 1
        text = paths["sfr_log"].read_text()
        lines = text.splitlines()
        for region in ("total", *survey.REGIONS):
            area = base[region]
            rates = area["rate"]
            prefix = "Total Halpha SFR " + ("map sum" if region == "total" else "from "+region+" region")
            line = [s for s in lines if s.startswith(prefix)][-1]
            if [s.split()[0] for s in line.split(": ")[1:]] != [_format(rates[k], ".2f") for k in ("sfr", "log_sfr")]:
                raise ValueError(f"Rate mismatch {cube} {region}")
            counts["sfr_pairs"] += 1
            if region != "HII":
                prefix = "Total Halpha luminosity map sum" if region == "total" else "Total corrected Halpha luminosity from SF"
                line = [s for s in lines if s.startswith(prefix)][-1]
                if line.split(": ")[1].split()[0] != _format(rates["luminosity"], ".2e"):
                    raise ValueError(f"Luminosity mismatch {cube} {region}")
                counts["luminosity"] += 1
            for name, values in area["legacy"].items():
                prefix = "[O/H] " + name + (":" if region == "total" else " "+region+":")
                line = [s for s in lines if s.startswith(prefix)][-1]
                logged = float(line.split(":")[2].split()[0])
                new = values["o_h"]
                if new is None and math.isnan(logged):
                    counts["strong_missing"] += 1
                elif new is not None and math.isclose(logged, new, rel_tol=0., abs_tol=1.e-13):
                    counts["strong_finite"] += 1
                    max_delta = max(max_delta, abs(logged-new))
                else:
                    raise ValueError(f"Abundance mismatch {cube} {region} {name}")
                if name == "Combined-C20" and new is not None:
                    tag = METHODS[values["dominant"]]
                    if f"(weighted {values['n_methods']} methods; dominant {tag})" not in line:
                        raise ValueError(f"C20 contributors {cube} {region} {line}")
                    counts["c20_combinations"] += 1
            if region == "total":
                continue
            aid = area["common6"]["aperture_id"]
            start = max(i for i, s in enumerate(lines) if s.startswith(f"  {region}: ") and "pixels," in s)
            fits = by_aperture[aid]
            values = {m: x["values"] for m, x in fits.items()}
            if ("adaptive-local-KDE recovery" in lines[start+1]) != bool(fits["pyqz"]["diagnostics"]["recovery_reason"]):
                raise ValueError(f"Different pyqz recovery {cube} {region}")
            counts["model_and_heading_fields"] += _models(lines[start:start+4], values, d["apertures"][aid],
                                                        blocks[aid]["correction"])
            keys = dict(NE_SII=area["density"], TE_NII=area["nitrogen"], NII_K25=area["nitrogen"])
            _plasma(text, region, {k: by_aperture[v][k]["values"] for k, v in keys.items()},
                    {k: d["apertures"][v] for k, v in keys.items()})
            counts["plasma_methods"] += len(keys)
    return dict(counts=dict(counts), max_abs_strong_dex=max_delta, logged_photometry=photometry)
