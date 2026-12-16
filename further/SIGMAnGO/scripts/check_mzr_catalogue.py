"""Replay the 7000 MZR notebook's readers and fits with the archive and D10."""

from collections import defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np

from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import digest, fingerprint

from . import catalogue_schema as cat
from . import catalogue_tables as ct
from .consumer_rules import NOTEBOOKS
from .consumer_trace import notebook_cells

NAME = NOTEBOOKS["mz"][0]
# Cells 1–27 match the P0 pin. The appended Salpeter comparison (28–31)
# adds no reader sites and stays outside the original D10 replay.
PIN = "7c3ba30af9bab8d624e310a3c4dda1dfa19886d99b7a6aca64fdbfe527818ef4"
PAIR = cat.PAIR["members"]
QUARTET = ("HB4861", "OIII5006", "HA6562", "NII6583")
FITS = ("mauve_a", "mauve_b", "pre_peak_slope", "pre_peak_intercept", "logged_mzr_a",
        "logged_mzr_b", "pre_peak_slope_logged", "pre_peak_intercept_logged", "snr_mzr_a", "snr_mzr_b")
SAMPLES = ("galaxies", "valid", "sfms_data", "fmr_data", "pre_peak", "low_mass", "high_mass",
           "high_mass_in_range", "logged_galaxies", "pre_peak_logged", "snr_abundances", "snr_mzr", "snr_fmr")


def _detail(index, row, support, method, recipe=None):
    """Require a unique companion result for this member and this exact run."""
    alias = row["stellar_run" if method == "mass_proxy" else "gas_run"]
    run = index["runs"][alias]["run_id"]
    matches = []
    for result in index["results"].values():
        if result["method_id"] != method:
            continue
        ap = index["apertures"][result["aperture_id"]]
        if ((ap["run_id"], ap["component"], ap["region"], ap["support"]) ==
                (run, row["galaxy"], "total", support)
                and (recipe is None or index["recipes"][result["recipe_id"]]["name"] == recipe)):
            matches.append((result, ap))
    if len(matches) != 1:
        raise ValueError(f"Expected one {support} {method} for {row['galaxy']}")
    return matches[0]


def _spectrum(lines, result, *, selected=None):
    """Expose cell 5's diagnostics from the linked line rows. Take O/H from D10."""
    quartet = [lines[result["aperture_id"]][line] for line in QUARTET]
    value = result["values"]["o_h"]
    data = dict(balmer_decrement=np.nan, ebv_gas=np.nan, o3n2=np.nan,
                oxygen_abundance=np.nan if value is None else value)
    if selected == 0:
        return dict(data, status="No spaxels with SNR_POSTFIT > 25")
    if not all(np.isfinite(r["raw"]) and r["raw"] > 0 for r in quartet):
        return dict(data, status="Invalid total-region flux sum")
    hb, oiii, ha, nii = (r["corrected"] for r in quartet)
    if not all(np.isfinite(x) and x > 0 for x in (hb, oiii, ha, nii)):
        raise ValueError("Missing corrected M13 quartet")
    ratio = np.log10((oiii / hb) / (nii / ha))
    if (-1.1 <= ratio <= 1.7) != (value is not None):
        raise ValueError("M13 result and calibration support disagree")
    return dict(data, balmer_decrement=max(quartet[2]["raw"] / quartet[0]["raw"], 2.86),
                ebv_gas=quartet[0]["ebv"], o3n2=ratio,
                status="OK" if value is not None else "Outside O3N2 calibration")


def _records(table, index, lines):
    spectra = defaultdict(dict)
    for line in lines:
        spectra[line["aperture_id"]][line["line"]] = line
    records = {}
    for row in table:
        if row["band"] != "7000" or not str(row["gas_run"]).startswith("A"):
            continue
        galaxy, cube = str(row["galaxy"]), str(row["cube"])
        if galaxy in records:
            raise ValueError(f"Duplicate archive galaxy {galaxy}")
        regular = index["archive"][cube]["regular_mass"]
        total = cat.resolve(index, row, "OH_M13")
        strict, ap = _detail(index, row, "strict_snr", "O3N2-M13", "M13-SNR25-1")
        n = ap["n_selected"]
        entry = dict(cube=cube, wiki=[cat.resolve(index, row, key)["value"]
                                     for key in ("wiki_logMstar", "wiki_logSFR", "wiki_class")],
                     log_mstar=regular["value"], log_sfr=cat.resolve(index, row, "logSFR")["value"],
                     abundance=total["value"], selection=(ap["shape"], ap["selected_sha256"]),
                     strict=dict(_spectrum(spectra, strict, selected=n), snr_spaxels=n))
        if galaxy in PAIR:
            proxy, _ = _detail(index, row, "mass", "mass_proxy")
            ref = proxy["source"]
            if (ref["regular_log_sha256"], ref["line"]) != (regular["sha256"], regular["line"]):
                raise ValueError("Pair mass proxy uses another normalisation")
            entry.update(log_mstar=proxy["values"]["log_mstar"], pair=_spectrum(spectra, total["result"]))
        records[galaxy] = entry
    if {r["cube"] for r in records.values()} != set(index["archive"]) or not PAIR.keys() <= records.keys():
        raise ValueError("Incomplete archive coverage or missing pair member")
    return records


def _switch(cells):
    """Change the inputs in a temporary copy, keeping the joins, filters and fits."""
    code = dict(cells)
    code[2] = code[2].replace("Table.read(CATALOGUE_PATH, hdu=1)", """Table(
    rows=[(g, *r['wiki']) for g, r in _records.items()],
    names=('Galaxy', 'logMstar', 'logSFR', 'class'))""")
    code[3] = """def read_logged_abundance(cube):
    value = _records[cube]['abundance']
    return dict(oxygen_abundance=np.nan if value is None else value, log_line=None, log_file=None,
                status='Non-finite logged value' if value is None else 'OK')
"""
    code[5] = code[5].split("with fits.open(PAIR_GAS")[0] + """
pair_measurements = {g: _records[g]['pair'] for g in PAIR_MEMBERS}
"""
    code[6] = code[6].replace('"SFR log"', '"D10"')
    code[21] = code[21].split("def read_logged_total")[0] + """def read_logged_total(path, pattern):
    mass = pattern == mass_log_pattern
    value = _records[path.stem]['log_mstar' if mass else 'log_sfr']
    if _displayed and path.stem not in PAIR_MEMBERS:
        return float(format(value, '.3f' if mass else '.2f'))
    return value

logged_totals = {}
for cube in valid['galaxy']:
""" + "".join(code[21].splitlines(True)[20:24] + code[21].splitlines(True)[77:])
    code[25] = code[25].split("def measure_snr_selected_abundances")[0] + """
def measure_snr_selected_abundances():
    return pd.DataFrame([dict(galaxy=g, **r['strict']) for g, r in _records.items()]
                        ).set_index('galaxy', verify_integrity=True)
""" + "".join(code[25].splitlines(True)[40:])
    return code


def _execute(cells, records=None, *, displayed=False):
    """Use the pinned one-based source ranges for analysis, excluding plots and literature comparisons."""
    selection = {}

    def capture(galaxy, mask):
        selection[galaxy] = (list(mask.shape), sha256(mask.tobytes(order="C")).hexdigest())

    ns = dict(PROJECT_ROOT=CHECKOUT.parent, display=lambda *args: None, _capture=capture,
              _records=records, _displayed=displayed, selection=selection)
    code = dict(cells)
    code[2] = "\n".join(line for line in code[2].splitlines() if not line.startswith(
        ("import matplotlib", "from matplotlib", "from IPython", "PROJECT_ROOT = ")))
    if records is None:
        anchor = "                result = integrate_total_fluxes(flux_maps, aperture)"
        code[25] = code[25].replace(anchor, "                _capture(galaxy, aperture)\n" + anchor)
    for cell, ranges in {8: [(1, 5), (24, 26), (54, 62)], 10: [(1, 11), (27, 29)],
                         12: [(3, 21)], 23: [(12, 14)]}.items():
        code[cell] = "\n".join("\n".join(cells[cell].splitlines()[a-1:b]) for a, b in ranges)
    with redirect_stdout(StringIO()):
        for cell in (2, 3, 5, 6, 8, 10, 12, 21, 23, 25):
            exec(compile(code[cell], f"{NAME} cell {cell}", "exec"), ns)
    return ns


def _frame(ns, name):
    frame = ns[name]
    if frame.index.name != "galaxy":
        frame = frame.set_index("galaxy", verify_integrity=True)
    return frame.sort_index()


def _delta(a, b, key, tolerance=1e-12):
    """Reject finite-support changes and record the largest unrounded absolute deviation."""
    x, y = a.to_numpy(dtype=float), b.to_numpy(dtype=float)
    if np.isinf([x, y]).any() or not np.array_equal(np.isnan(x), np.isnan(y)):
        raise ValueError(f"Changed finite support for {key}")
    good = np.isfinite(x)
    if not good.any():
        return dict(n=0, max_abs=None, galaxy=None)
    diff = np.abs(x[good] - y[good])
    i = int(diff.argmax())
    galaxy = str(a.index[good][i])
    if diff[i] > tolerance:
        raise ValueError(f"{key} differs for {galaxy} by {diff[i]}")
    return dict(n=int(good.sum()), different=int(np.count_nonzero(diff)), max_abs=float(diff[i]), galaxy=galaxy)


def _compare(legacy, current, displayed, records):
    selected = {g: r["selection"] for g, r in records.items()}
    if selected != legacy["selection"]:
        raise ValueError("Strict SNR_POSTFIT selections differ")
    if not legacy["use_mass_proxy"]:
        raise ValueError("Notebook now uses a direct regular pair mass map")
    membership = {}
    for name in SAMPLES:
        ids = _frame(legacy, name).index
        if any(not ids.equals(_frame(ns, name).index) for ns in (current, displayed)):
            raise ValueError(f"Changed membership of {name}")
        membership[name] = dict(n=len(ids), galaxies_sha256=fingerprint(ids.tolist()))
    fields = {}
    for name, columns in (
        ("galaxies", "stage_code log_mstar oxygen_abundance balmer_decrement ebv_gas o3n2"),
        ("sfms_data", "log_sfr"), ("fmr_data", "predicted_oxygen_abundance"),
        ("snr_abundances", "snr_spaxels balmer_decrement ebv_gas o3n2 oxygen_abundance "
                           "total_region_oxygen_abundance delta_oxygen_abundance log_mstar log_sfr"),
        ("snr_fmr", "predicted_oxygen_abundance"),
    ):
        old, new = _frame(legacy, name), _frame(current, name)
        if "status" in old and not old.status.equals(new.status):
            raise ValueError(f"Changed {name} status")
        for field in columns.split():
            key = f"{name}.{field}"
            fields[key] = _delta(old[field], new[field], key)
    old, new, rounded = (_frame(ns, "logged_galaxies") for ns in (legacy, current, displayed))
    for field, tolerance in (("log_mstar", 0.), ("log_sfr", .005), ("predicted_oxygen_abundance", .0001)):
        key = f"logged_galaxies.{field}"
        fields[key] = _delta(old[field], new[field], key, tolerance + 1e-12)
        fields[key + "_log_precision"] = _delta(old[field], rounded[field], key)
        fields[key + "_pair"] = _delta(old.loc[list(PAIR), field], new.loc[list(PAIR), field], key)
    fits = {}
    for key in FITS:
        before, after, replay = (float(ns[key]) for ns in (legacy, current, displayed))
        if not np.isfinite([before, after, replay]).all() or abs(before - replay) > 1e-12:
            raise ValueError(f"Changed {key} at log precision")
        fits[key] = dict(legacy=before, catalogue=after, delta=after-before, log_precision_delta=replay-before)
    strict = _frame(current, "snr_abundances")
    return dict(membership=membership, differences=fields, fits=fits,
                strict=dict(selection_sha256=fingerprint(selected), n_selected=int(strict.snr_spaxels.sum()),
                            statuses=strict.status.value_counts().to_dict()),
                pair_mass="SFH16 split scaled to the regular whole-cube log mass (estimate)",
                cubes=len({r["cube"] for r in records.values()}), galaxies=len(records))


def _verify_sources(index):
    """Bind the live notebook's small file inputs to the archive snapshot."""
    wiki = cat.WIKIS[1]
    expected = {wiki: index["inputs"][wiki], cat.PAIR["filename"]: cat.PAIR["sha256"]}
    for cube, meta in index["archive"].items():
        for role, directory in (("regular_log", "mass_logs"), ("sfr_log", "sfr_logs")):
            source = meta["inputs"][role]
            path = f"v3tk_v7.6.8_7000/{directory}/{cube}.log"
            if source["path"] != path or (role == "regular_log" and
                    any(meta["regular_mass"][k] != source[k] for k in ("path", "sha256"))):
                raise ValueError(f"Unexpected {role} source for {cube}")
            expected[path] = source["sha256"]
    for name, sha in expected.items():
        if digest(CHECKOUT.parent / name) != sha:
            raise ValueError(f"Changed notebook input {name}")
    return fingerprint(expected)


def compare(folder, scratch):
    """Compare a receipted D10 folder with the live notebook, using only disposable copies."""
    table, index, lines, _ = ct.read_tables(folder)
    sources = _verify_sources(index)
    records = _records(table, index, lines)
    source = CHECKOUT.parent / NAME
    original = digest(source)
    with TemporaryDirectory(dir=checked_directory(scratch), prefix="mzr-") as tmp:
        path = Path(tmp) / NAME
        copyfile(source, path)
        cells = notebook_cells(path, PIN)
        legacy = _execute(cells)
        switched = _switch(cells)
        notebook = json.loads(path.read_text())
        for number, code in switched.items():
            notebook["cells"][number-1].update(source=code.splitlines(True), outputs=[], execution_count=None)
        path.write_text(json.dumps(notebook, ensure_ascii=False))
        pin = sha256(json.dumps({str(i): s for i, s in switched.items()}, sort_keys=True).encode()).hexdigest()
        code = notebook_cells(path, pin)
        result = _compare(legacy, _execute(code, records), _execute(code, records, displayed=True), records)
    if digest(source) != original:
        raise ValueError("Notebook changed during comparison")
    return dict(result, notebook=NAME, notebook_sha256=original, code_sha256=PIN, small_inputs_sha256=sources,
                switched_code_sha256=pin, index_sha256=digest(Path(folder) / "integrated.json"))
