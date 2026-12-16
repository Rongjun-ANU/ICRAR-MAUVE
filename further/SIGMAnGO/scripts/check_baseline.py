"""Repeat frozen IC3392 gas and EW calculations in disposable directories."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from .compare_products import compare_image
from .inventory import digest
from .reference_pairs import load_selection, verified_file

CHECKOUT = Path(__file__).resolve().parents[1]
DRIVER = "36151a053bd028e14dd2822ba6f0081fcaea5864aae2eb7de73399319b817edb"
MODELS = {"o_h": "O_H_PYQZ_{}", "o_h_err": "O_H_PYQZ_{}_ERR",
          "log_q": "LOG_Q_PYQZ_{}", "log_q_err": "LOG_Q_PYQZ_{}_ERR",
          "log_u": "LOG_U_PYQZ_{}", "log_u_err": "LOG_U_PYQZ_{}_ERR",
          "flag": "PYQZ_FLAG_{}", "valid": "PYQZ_VALID_{}", "rs_offgrid": "PYQZ_RS_OFFGRID_{}"}


def checked_path(root, info):
    path = root / info["path"]
    if (not path.is_relative_to(root) or path.resolve() != path or not path.is_file()
            or digest(path) != info["sha256"]):
        raise ValueError(f"Changed file {info['path']}")
    return path


def repeatability(first, second):
    if set(first) != set(second):
        raise ValueError("Changed result fields")
    if "bin_ids" in first:
        ids = first["bin_ids"]
        if not ids.size or not np.all(ids[1:] > ids[:-1]):
            raise ValueError("Expected nonempty ascending bin IDs")
    result = {key: compare_image(first[key], second[key]) for key in first}
    bad = [name for name, diff in result.items() if diff["different"]]
    if bad:
        raise ValueError(f"Not repeatable {bad}")
    return result


def gas_probe(source):
    """Use the unchanged driver through the first spatial pyqz call, limiting its work.

    Take the first eight original spectra in order so they see the original random
    sequence. No integrated recovery, later models or archive writer run here.
    """
    if sha256(source.encode()).hexdigest() != DRIVER:
        raise ValueError("Unexpected SFR+Z driver revision")
    body = source.split('        print_model_failures("pyqz bins",')[0]
    start = '        pyqz_bin_run = run_pyqz_spectra('
    prefix, call = body.split(start)
    return prefix + """
        model_bin_spectra = BinSpectra(
            model_bin_spectra.bin_ids[:8], model_bin_spectra.fluxes[:8],
            model_bin_spectra.errors[:8], model_bin_spectra.pixel_counts[:8],
            model_bin_spectra.line_names)
""" + start + call + """
if not np.array_equal(mask_upper_HII, mask_upper):
    raise ValueError("Different upper selections")
saved = dict(GAS_E_BV_BD=E_BV_BD, GAS_E_BV_BD_ERR=E_BV_BD_ERR, NII_BPT=NII_BPT, SII_BPT=SII_BPT,
             HALPHA_LUMINOSITY_CORR=HA6562_LUM, HALPHA_SFR_CORR=SFR_map,
             LOGSFR_SURFACE_DENSITY=LOG_SFR_surface_density_map,
             HII=mask_HII, SF=mask_SF, NONSF=mask_nonSF, NONHII=mask_nonHII,
             UNCLASSIFIED1=mask_unclassified1, UNCLASSIFIED2=mask_unclassified2,
             UPPER=mask_upper, BALMER=Balmer_detected, HA_SFR_INPUT=HA6562_FLUX_Corr,
             SIGMA_SFR=SFR_surface_density_map_corrected, bin_ids=model_bin_spectra.bin_ids,
             eligible=model_corrected_input_valid, spatial=gas_binid_map,
             seed=np.array([PYQZ_RANDOM_SEED]), **pyqz_bin_run.results)
for line in GAS_LINE_BASES:
    for part in ("_FLUX", "_FLUX_ERR"):
        saved[line + part + "_CORR"] = globals()[line + part + "_corr"]
np.savez(sys.argv[0] + ".npz", **saved)
"""


def run_driver(directory, script, args):
    env = {**os.environ, "TMPDIR": str(directory), "MPLCONFIGDIR": str(directory / "mpl"),
           "PYTHONPATH": str(directory)}
    log = directory / (script.name + ".log")
    with log.open("x") as stream:
        result = subprocess.run([sys.executable, "-B", str(script), *map(str, args)],
                                cwd=directory, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(log.read_text()[-1200:])


def compare_gas(fields, archive):
    """Compare archived images and the same selected pyqz samples, with native code widths."""
    if fields["seed"].tolist() != [20260823] or len(fields["bin_ids"]) != 8:
        raise ValueError("Unexpected pyqz seed or sample")
    direct = {k for k in fields if k.endswith("_CORR") or k in {
        "GAS_E_BV_BD", "GAS_E_BV_BD_ERR", "NII_BPT", "SII_BPT", "LOGSFR_SURFACE_DENSITY"}}
    with fits.open(archive, do_not_scale_image_data=True) as old:
        report = {k: compare_image(old[k].data, fields[k]) for k in sorted(direct)}
        for region in ("HII", "SF", "NONHII", "NONSF", "UNCLASSIFIED1", "UNCLASSIFIED2", "UPPER"):
            for name, source in (("HALPHA_SFR_CORR", "SIGMA_SFR"),
                                 ("LOGSFR_SURFACE_DENSITY", "LOGSFR_SURFACE_DENSITY"),
                                 ("HA6562_FLUX_CORR", "HA6562_FLUX_CORR"),
                                 ("HA6562_FLUX_ERR_CORR", "HA6562_FLUX_ERR_CORR")):
                key = name + "_" + region
                if key in old:
                    report[key] = compare_image(old[key].data, np.where(fields[region], fields[source], np.nan))
        ids = fields["bin_ids"]
        chosen = fields["eligible"] & np.isin(fields["spatial"], ids)
        if not np.array_equal(np.unique(fields["spatial"][chosen]), ids):
            raise ValueError("Missing spatial pyqz sample")
        for region in ("HII", "SF"):
            select = chosen & fields[region]
            lookup = np.searchsorted(ids, fields["spatial"][select])
            for result, template in MODELS.items():
                key = template.format(region)
                expected = old[key].data[select]
                values = fields[result][lookup]
                if expected.dtype.kind == "i":
                    bounds = np.iinfo(expected.dtype)
                    if not np.all((values >= bounds.min) & (values <= bounds.max)):
                        raise ValueError(f"Overflow in {key}")
                    values = values.astype(expected.dtype)
                report[key] = compare_image(expected, values)
    return report


def capture(root, graph, recipe, run, stage, scratch):
    def file(role):
        return checked_path(root, graph["files"][run + "." + role])

    snapshot = root / "references/legacy-pipeline" / recipe["record"]["snapshot"]
    old = file(stage + "_reference")
    sources = recipe["record"]["source_sha256"]
    scripts = ["SFR+Z.py", "model_grid_compat.py", "model_grid_diagnostics.py"] if stage == "gas" else ["proxy_EWHa.py"]
    for name in scripts:
        if digest(CHECKOUT / name) != sources[name]:
            raise ValueError(f"Checkout differs from snapshot for {name}")
    mass = file("mass_reference")
    with TemporaryDirectory(dir=scratch, prefix=run + "-" + stage + "-") as work:
        work = Path(work)
        if stage == "gas":
            for name in scripts[1:]:
                shutil.copyfile(CHECKOUT / name, work / name)
            shutil.copyfile(verified_file(snapshot, "resources/MAUVE_Inclination.dat"), work / "MAUVE_Inclination.dat")
            for path in (mass, file("mask"), file("gas_bin")):
                product = work / path.parent.parent.name / graph["cube"]
                product.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, product / path.name)
            probe = gas_probe((CHECKOUT / scripts[0]).read_text())
        else:
            gas, cont = file("gas_reference"), file("continuum")
            redshift = verified_file(snapshot, "resources/new_redshifts")
        results = []
        for attempt in ("first", "repeat"):
            if stage == "gas":
                script = work / (attempt + ".py")
                script.write_text(probe)
                run_driver(work, script, ["--galaxy", graph["cube"], "--root", work,
                                          "--product-subdir", product.parent.name])
                with np.load(str(script) + ".npz", allow_pickle=False) as saved:
                    results.append(dict(saved))
            else:
                out = work / (attempt + ".fits")
                script = work / (attempt + ".py")
                shutil.copyfile(CHECKOUT / scripts[0], script)
                run_driver(work, script, ["--galaxy", graph["cube"], "--root", work, "--gas-file", gas,
                                          "--bin-file", mass, "--cont-file", cont, "--redshift-file", redshift,
                                          "--product-subdir", mass.parent.parent.name, "--out", out])
                with fits.open(out, do_not_scale_image_data=True) as hdus:
                    results.append({h.name: h.data.copy() for h in hdus})
            print(run, stage, attempt, "done", flush=True)
        repeated = repeatability(*results)
        fields = results[0]
        details = {}
        if stage == "gas":
            historical = compare_gas(fields, old)
            details = dict(pyqz_bin_ids=fields["bin_ids"].tolist(), seed=int(fields["seed"][0]),
                           probe_sha256=sha256(probe.encode()).hexdigest())
        else:
            with fits.open(old, do_not_scale_image_data=True) as hdus:
                if set(fields) != {h.name for h in hdus}:
                    raise ValueError("EW fields changed")
                historical = {h.name: compare_image(h.data, fields[h.name]) for h in hdus}
        return dict(run=run, stage=stage, repeat=repeated, archive=historical, **details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--run", choices=("7000", "8900"), required=True)
    parser.add_argument("--stage", choices=("ew", "gas"), required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    scratch = args.scratch.resolve(strict=True)
    if (not scratch.is_dir() or scratch.is_relative_to(root) or scratch.is_relative_to(CHECKOUT)
            or args.inventory != "IC3392-20261214-v1"):
        parser.error("Use the pinned IC3392 inventory and separate scratch storage")
    graph, recipe = load_selection(root, args.inventory, "20261214-v1")
    result = capture(root, graph, recipe, args.run, args.stage, scratch)
    report = dict(inventory=args.inventory, records=graph["records"], files=graph["files"],
                  source=recipe["record"]["source_sha256"], **result)
    with (scratch / f"{args.run}-{args.stage}.json").open("x") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    diff = {k: v["different"] for k, v in result["archive"].items() if v["different"]}
    print(args.run, args.stage, "repeatable", len(result["repeat"]), "archive differences", diff)


if __name__ == "__main__":
    main()
