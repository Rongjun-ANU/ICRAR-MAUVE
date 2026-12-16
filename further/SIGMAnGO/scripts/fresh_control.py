"""Capture the frozen IC3392 calculations in scratch for P5 comparisons only."""

from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .check_baseline import CHECKOUT, checked_path, digest, gas_probe, run_driver, verified_file


def control_source(source):
    """Keep the pinned expressions through both choose_BPT calls before model inference."""
    probe = gas_probe(source)  # also pins the driver hash
    body, capture = probe.split("\nif not np.array_equal(mask_upper_HII, mask_upper):")
    body = body.split("= choose_BPT(classification=2)")[0] + "= choose_BPT(classification=2)\n"
    capture = capture.split(", bin_ids=model_bin_spectra.bin_ids")[0]
    # Observe the original combination's local arrays without changing its return values.
    marker = "    return combined, combined_error, dominant_method, n_methods"
    if body.count(marker) != 1:
        raise ValueError("Unexpected C20 combination")
    body = body.replace(marker, """    global c20_diagnostics
    c20_diagnostics = dict(COMBINED_C20_NMETHOD=n_methods.astype(np.int16),
                           COMBINED_C20_FORMAL_ERR=formal_error,
                           COMBINED_C20_SCATTER=np.where(has_value, method_scatter, np.nan))
    for name, w in zip(C20_METHOD_NAMES, weights):
        c20_diagnostics["C20_" + name + "_WEIGHT"] = np.divide(
            w, sum_weights, out=np.zeros_like(w), where=has_value)
""" + marker)
    return body + "if not np.array_equal(mask_upper_HII, mask_upper):" + capture + """)
for line in GAS_LINE_BASES:
    for part in ("_FLUX", "_FLUX_ERR"):
        saved[line + part + "_CORR"] = globals()[line + part + "_corr"]
for method in ("D16", "PG16", "N2S2_N06", "N2_M13", "O3N2_M13", "N2_PP04", "O3N2_PP04"):
    for suffix in ("", "_HII", "_SF"):
        key = "O_H_" + method + suffix
        saved[key] = globals()[key]
for method in (*C20_METHOD_NAMES, "COMBINED"):
    key = "O_H_" + method + "_C20"
    saved[key + "_VALID"] = globals()[method.lower() + "_c20_good_mask"]
    for suffix in ("", "_HII", "_SF"):
        for error in ("", "_ERR"):
            field = key + suffix + error
            saved[field] = globals()[field]
saved["COMBINED_C20_METHOD"] = combined_c20_method_map.astype(np.int16)
saved.update(c20_diagnostics)
for code in ("HII", "nonHII", "unclassified2", "SF", "nonSF", "unclassified1", "upper"):
    if code != "upper":
        saved["HALPHA_SFR_CORR_" + code.upper()] = globals()["SFR_map_" + code]
    saved["LOGSFR_SURFACE_DENSITY_" + code.upper()] = globals()["LOG_SFR_surface_density_map_" + code]
np.savez(sys.argv[0] + ".npz", **saved)
"""


def halpha_control(source):
    """Separate sensitivity test. Change only the O3S2 sulphur denominator and its error."""
    probe = control_source(source)
    start = probe.index("def calculate_o3s2_c20_metallicity(")
    end = probe.index("# Calculate O3S2-C20 metallicity with", start)
    method = probe[start:end]
    # This test uses the driver's unmodified corrected Balmer images. Both
    # callers (individual and combined) operate on the same full image grid.
    edits = {
        "sii_hb = sii_total / hb4861_flux": "sii_hb = sii_total / HA6562_FLUX_corr",
        "sii_total, hb4861_flux, sii_total_err, hb4861_flux_err":
            "sii_total, HA6562_FLUX_corr, sii_total_err, HA6562_FLUX_ERR_corr",
        "combined_mask = np.copy(good_mask)":
            "good_mask &= (np.isfinite(HA6562_FLUX_corr) & (HA6562_FLUX_corr > 0)"
            " & np.isfinite(HA6562_FLUX_ERR_corr))\n    combined_mask = np.copy(good_mask)",
    }
    for before, after in edits.items():
        if method.count(before) != 1:
            raise ValueError("Unexpected O3S2 driver")
        method = method.replace(before, after)
    return probe[:start] + method + probe[end:]


def quality_control(source):
    """Observe every Boolean image in the same-recipe driver before model fitting."""
    probe, _ = halpha_control(source).rsplit("np.savez(", 1)
    return probe + """
states = {key: array for key, array in globals().copy().items()
          if isinstance(array, np.ndarray) and array.ndim == 2 and array.dtype == bool}
np.savez_compressed(sys.argv[0] + ".npz", **states)
"""


def capture(root, graph, recipe, run, stage, scratch):
    def file(role):
        return checked_path(root, graph["files"][run + "." + role])

    def resource(name):
        return verified_file(root / "references/legacy-pipeline" / recipe["record"]["snapshot"],
                             "resources/" + name)

    def script(name):
        path = CHECKOUT / name
        if digest(path) != recipe["record"]["source_sha256"][name]:
            raise ValueError(f"Changed control source {name}")
        return path

    with TemporaryDirectory(dir=scratch, prefix="control-") as tmp:
        work = Path(tmp)
        mass = file("mass_reference")
        driver = work / "probe.py"
        args = ["--galaxy", graph["cube"], "--root", work, "--product-subdir", mass.parent.parent.name]
        if stage in ("gas", "halpha", "quality"):
            for name in ("model_grid_compat.py", "model_grid_diagnostics.py"):
                shutil.copyfile(script(name), work / name)
            shutil.copyfile(resource("MAUVE_Inclination.dat"), work / "MAUVE_Inclination.dat")
            for path in (mass, file("mask"), file("gas_bin")):
                product = work / path.parent.parent.name / graph["cube"]
                product.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, product / path.name)
            instrument = {"gas": control_source, "halpha": halpha_control, "quality": quality_control}[stage]
            probe = instrument(script("SFR+Z.py").read_text())
            if stage == "gas":
                # Retain the binned raw inputs for the independent plasma control.
                before, output = probe.rsplit("np.savez(", 1)
                probe = before + """saved["V_STARS2"] = V_STARS2
for line in GAS_LINE_BASES:
    for part in ("_FLUX", "_FLUX_ERR"):
        saved[line + part] = globals()[line + part]
np.savez(""" + output
            driver.write_text(probe)
            result = work / "probe.py.npz"
        elif stage == "ew":
            shutil.copyfile(script("proxy_EWHa.py"), driver)
            result = work / "probe.fits"
            args += ["--gas-file", file("gas_reference"), "--bin-file", mass,
                     "--cont-file", file("continuum"), "--redshift-file", resource("new_redshifts"),
                     "--out", result]
        else:
            raise ValueError(stage)
        run_driver(work, driver, args)
        path = Path(scratch) / (run + "-" + stage + result.suffix)
        with result.open("rb") as src, path.open("xb") as dest:
            shutil.copyfileobj(src, dest)
        return path
