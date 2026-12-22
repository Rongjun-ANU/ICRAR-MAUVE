"""Validate the leading IC3392 masks against the pinned driver and the previous native files."""

import argparse
import json
from operator import and_, or_
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy.io import fits
import numpy as np

from sigmango import Layout, Run, plan_run, read_fresh
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.io.schema import imported_gas_name
from sigmango.nebular.lines import spatial_bins
from sigmango.pipeline import sources

from . import check_solver_flags, fresh_control
from .check_model_inputs import exact
from .compare_products import sky_check
from .reference_pairs import load_selection


PREVIOUS = "P520D-IC3392-20261215-v1"
SUMMARY = "34780d50676b3ccd25bab808337c7fc9867fe5b12825355b656fc9a95853d7d6"
BANDS = ("7000", "8900")
DIAGRAMS = {"N2": ("NII", ("HII", "Comp", "AGN")), "S2": ("SII", ("HII", "LINER", "Seyfert"))}
OFFSETS = ("left", "right", "down", "up")
STRONG = ("N2S2_N06", "O3N2_M13", "N2_M13", "O3N2_PP04", "N2_PP04")
C20 = ("O3N2", "O3S2", "RS32", "R3", "N2", "S2")
BPT = {line + "_BPT_" + pos.upper() for line, _ in DIAGRAMS.values()
       for pos in ("centre", *OFFSETS, "stable")}
ELIGIBILITY = {
    "O3N2": ("NII6583", "HA6562", "OIII5006", "HB4861"),
    "O3S2_RS32": ("OIII5006", "HB4861", "SII6716", "SII6730", "HA6562"),
    "R3": ("OIII5006", "HB4861"), "N2": ("NII6583", "HA6562"),
    "S2": ("SII6716", "SII6730", "HA6562"),
}
BOOLEAN = {"BPT_CASES", "NII_BPT_PAIR", "PG16_LOWER", "NII_K25_IN_RANGE", "PYQZ_EXCEPTION",
           *(name + "_INPUT_OK" for name in STRONG), *(f"C20_{name}_INPUT_OK" for name in ELIGIBILITY)}


def solver_flags(band):
    """Expected from these two specific IC3392 line inventories."""
    if band not in BANDS:
        raise ValueError(band)
    extra = {"O_PLUS_SOLVER_FLAG", "O_DPLUS_NII_OII7325_SOLVER_FLAG"} if band == "8900" else set()
    return {"TE_NII_SOLVER_FLAG", "NE_SII_SOLVER_FLAG"} | extra


def additions(band):
    return BOOLEAN | BPT | solver_flags(band) | {"PG16_LOG_INF"}


def original_states(images):
    """Reconstruct every named pre-model Boolean image from the stored quality section."""
    m = images
    balmer = m["BALMER"]
    states = dict(spatial_keep_mask=m["KEEP"], Balmer_detected=balmer, Balmer_not_detected=~balmer,
                  HA_detected=m["HA6562_GOOD"], HA_not_detected=m["HA6562_BAD"],
                  HA_detected_HB_detected=balmer, HA_detected_HB_not_detected=m["HA6562_GOOD"] & m["HB4861_BAD"],
                  upper_mask=m["PG16_UPPER"] | (m["PG16_LOG_INF"] == 1),
                  lower_mask=m["PG16_LOWER"] | (m["PG16_LOG_INF"] == -1), mask_upper_HII=m["UPPER"])
    for name in STRONG:
        states[name.lower() + "_good_mask"] = m[name + "_INPUT_OK"]
    for name in (*C20, "COMBINED"):
        states[name.lower() + "_c20_good_mask"] = m[f"O_H_{name}_C20_VALID"]
    for line in ("HA6562", "HB4861", "NII6583", "OIII5006", "SII6716", "SII6730"):
        for side in ("good", "bad"):
            states[f"{line}_QC_{side}"] = m[line + "_" + side.upper()]
    for key in ("SF", "nonSF", "unclassified1", "HII", "nonHII", "unclassified2", "upper"):
        states["mask_" + key] = m[key.upper()]

    for diagram, (line, names) in DIAGRAMS.items():
        prefix = line + "_BPT"
        states["mask_" + prefix + "_valid"] = m[prefix] >= 0
        for index, label in enumerate(names, 1):
            states[f"mask_{prefix}_{label}"] = m[prefix] == index
            states[f"mask_{diagram}_{label}"] = m[prefix + "_CENTRE"] == index
            for direction in OFFSETS:
                states[f"mask_{diagram}_{direction}_{label}"] = m[prefix + "_" + direction.upper()] == index

        if diagram == "N2":
            passing, failing = m["NII6583_GOOD"], m["NII6583_BAD"]
        else:
            passing = m["SII6716_GOOD"] & m["SII6730_GOOD"]
            failing = ~passing
        for sense, selection in (("detected", passing), ("not_detected", failing)):
            key = f"HA_detected_HB_detected_{line}_{sense}"
            states[key] = balmer & selection
            states[key + "_OIII_detected"] = states[key] & m["OIII5006_GOOD"]
            states[key + "_OIII_not_detected"] = states[key] & m["OIII5006_BAD"]

    n, s = m["NII_BPT_CENTRE"], m["SII_BPT_CENTRE"]
    ns, ss, pair = m["NII_BPT_STABLE"], m["SII_BPT_STABLE"], m["NII_BPT_PAIR"]
    states.update(mask_classified1_N2_HII_Comp=pair, mask_classified1_N2_AGN=ns == 3,
                  mask_classified1_S2_HII=ss == 1, mask_classified1_S2_LINER=ss == 2,
                  mask_classified1_S2_Seyfert=ss == 3)
    # Nitrogen has explicit GOOD and BAD tests. The sulphur alternatives
    # exhaust the plane, including missing doublet components.
    scases = balmer & (m["OIII5006_GOOD"] | m["OIII5006_BAD"])
    for diagram, cases, sf, other, stable, hii, rest, label in (
        ("N2", m["BPT_CASES"], (n == 1) | (n == 2), n == 3, pair | (ns == 3),
         pair & (n == 1), (pair & (n == 2)) | (ns == 3), "Comp_AGN"),
        ("S2", scases, s == 1, s > 1, ss > 0, ss == 1, ss > 1, "LINER_Seyfert"),
    ):
        key = "mask_" + diagram
        states[key + "_SF"], states[key + "_nonSF"] = sf, other
        states[key + "_classified1"], states[key + "_unclassified1"] = stable, ~stable
        states["mask_SF_" + diagram] = cases & stable & sf
        states["mask_nonSF_" + diagram] = cases & stable & other
        states["mask_classified1_" + diagram] = cases & stable & (sf | other)
        states[f"mask_unclassified1_{diagram}_final"] = cases & ~stable

        key = "mask_classified2_" + diagram
        states[key + "_HII"] = states[key + "_SF"] = hii
        states[key + "_" + label] = states[key + "_nonSF"] = rest
        states[key] = hii | rest
        states["mask_unclassified2_" + diagram] = ~states[key]
        states[f"mask_SF_{diagram}_class2"] = cases & hii
        states[f"mask_nonSF_{diagram}_class2"] = cases & rest
        states[f"mask_unclassified2_{diagram}_final"] = cases & ~states[key]

    for scheme, suffix in ((1, ""), (2, "_class2")):
        for choice, combine in (("both", and_), ("either", or_)):
            classified = combine(*(states[f"mask_classified{scheme}_{d}"] for d in DIAGRAMS))
            selected = combine(*(states[f"mask_SF_{d}{suffix}"] for d in DIAGRAMS))
            states[f"mask_classified{scheme}_{choice}"] = classified
            states[f"mask_SF_{choice}{suffix}"] = selected
            states[f"mask_nonSF_{choice}{suffix}"] = classified & ~selected
            states[f"mask_unclassified{scheme}_{choice}"] = balmer & ~classified
    return states


def compare_states(images, capture):
    states = original_states(images)
    if capture.keys() != states.keys() or len(states) != 146:
        raise ValueError(f"Unexpected control inventory {states.keys() ^ capture.keys()}")
    counts = {}
    for name, values in states.items():
        if values.dtype != bool:
            raise ValueError(f"Expected Boolean selection {name}")
        exact(name, capture[name], values)
        counts[name] = int(values.sum())
    return counts


def previous_manifest(root, band):
    summary = root / "work" / PREVIOUS / "summary.json"
    if digest(summary) != SUMMARY:
        raise ValueError("Unexpected P5.20D summary")
    prior = json.loads(summary.read_text())
    manifest = Layout.from_workspace(Run("IC3392", band), root).build_dir(PREVIOUS) / "manifest.json"
    if digest(manifest) != prior["by_band"][band]["files"]["manifest.json"]:
        raise ValueError("Unexpected P5.20D manifest")
    return manifest


def capture_solvers(root, band, scratch):
    old = previous_manifest(root, band)
    flags = check_solver_flags.reference(read_fresh(old, "gas"))
    if flags.keys() != solver_flags(band):
        raise ValueError("Unexpected solver inventory")
    target = scratch / f"{band}-solvers.npz"
    with target.open("xb") as stream:
        np.savez_compressed(stream, **flags, manifest=digest(old), script=digest(check_solver_flags.__file__))
    return target


def check_invariants(m):
    """Check the stored intermediate states, including those without an old FITS name."""
    for line, _ in DIAGRAMS.values():
        prefix = line + "_BPT_"
        offsets = np.stack([m[prefix + direction.upper()] for direction in OFFSETS])
        agreed = np.all(offsets == offsets[0], axis=0)
        stable = np.where(agreed, offsets[0], 0).astype(np.int16)
        exact(prefix + "STABLE", stable, m[prefix + "STABLE"])
        if line == "NII":
            exact("NII_BPT_PAIR", np.isin(offsets, (1, 2)).all(axis=0), m["NII_BPT_PAIR"])
        if not np.isin(offsets, (0, 1, 2, 3)).all() or not np.isin(m[prefix + "CENTRE"], (0, 1, 2, 3)).all():
            raise ValueError(f"Unknown {line} geometric code")
    cases = m["BALMER"] & (m["NII6583_GOOD"] | m["NII6583_BAD"]) & (m["OIII5006_GOOD"] | m["OIII5006_BAD"])
    exact("BPT_CASES", cases, m["BPT_CASES"])
    states = original_states(m)
    for suffix, key in (("SF", "SF_both"), ("NONSF", "nonSF_both"), ("UNCLASSIFIED1", "unclassified1_both"),
                        ("HII", "SF_both_class2"), ("NONHII", "nonSF_both_class2"),
                        ("UNCLASSIFIED2", "unclassified2_both")):
        exact(suffix, states["mask_" + key], m[suffix])

    for name, lines in ELIGIBILITY.items():
        arrays = [m[line + "_FLUX_CORR"] for line in lines]
        errors = [m[line + "_FLUX_ERR_CORR"] for line in lines]
        ok = np.isfinite(arrays + errors).all(axis=0) & (np.stack(arrays) > 0).all(axis=0)
        if name in ("N2", "R3", "S2"):
            ok &= (np.stack(errors) > 0).all(axis=0)
        key = "C20_" + name + "_INPUT_OK"
        exact(key, ok, m[key])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.log10(1.34 * m["NII6583_FLUX_CORR"] / m["HB4861_FLUX_CORR"])
    inf = np.select([np.isneginf(ratio), np.isposinf(ratio)], [-1, 1], 0).astype(np.int16)
    exact("PG16_LOG_INF", inf, m["PG16_LOG_INF"])
    exact("PG16_UPPER", np.isfinite(ratio) & (ratio >= -.6), m["PG16_UPPER"])
    exact("PG16_LOWER", np.isfinite(ratio) & (ratio < -.6), m["PG16_LOWER"])
    if np.any((inf != 0) & m["O_H_PG16_SCAL_VALID"]):
        raise ValueError("Infinite PG16 diagnostic with valid abundance")
    k25 = (m["TE_NII"] >= 8000.) & (m["TE_NII"] <= 13000.)
    exact("NII_K25_IN_RANGE", k25, m["NII_K25_IN_RANGE"])
    exact("NII_K25_VALID", k25 & m["NII_TE_VALID"], m["NII_K25_VALID"])
    ne = m["NE_SII_SOLVER_FLAG"]
    exact("NE_SII_ERR_FALLBACK", (ne >= 0) & ((ne & 96) != 0), m["NE_SII_ERR_FALLBACK"])
    if np.any((ne >= 0) & ((ne & 1) != 0) & ~m["NE_SII_EXACT_FAILED"]):
        raise ValueError("Density exception outside failed exact calls")


def model_exceptions(gas, bins):
    counts = {}
    m = gas.images
    for method, label in (("pyqz", "PYQZ"), ("nebulabayes", "NB"), ("jy22", "JY22")):
        failed = [i for i, _ in gas.metadata["models"][method]["failures"]]
        support = m["MODEL_RAW_INPUT_OK" if method == "jy22" else "MODEL_CORR_INPUT_OK"]
        if set(failed) - set(bins[support]):
            raise ValueError(f"Unexpected {method} failure outside input footprint")
        flag = m[label + "_FLAG"]
        exception = m["PYQZ_EXCEPTION"] if method == "pyqz" else (flag != -99) & ((flag & 16) != 0)
        exact(method, support & np.isin(bins, failed), exception)
        counts[method] = dict(bins=len(failed), pixels=int(exception.sum()))
    return counts


def unchanged(prior, actual, extra):
    if (actual.images.keys() != prior.images.keys() | extra or prior.images.keys() & extra
            or prior.metadata != actual.metadata):
        raise ValueError("Changed inventory, aperture fit or method metadata")
    for name, values in prior.images.items():
        exact(name, values, actual.images[name])
    sky_check(prior.grid, actual.grid, next(iter(prior.images.values())).shape)
    return len(prior.images)


def check_headers(manifest, band, gas):
    info = json.loads(manifest.read_text())["products"]["gas"]
    new = additions(band)
    if not new <= set(info["quality"]) or set(info["masks"]) & new != BOOLEAN:
        raise ValueError("Missing quality HDU or code read as Boolean")
    positions = {}
    with fits.open(manifest.parent / info["path"]) as hdus:
        for name in sorted(new):
            pos = hdus.index_of(name)
            h = hdus[pos].header
            kind = "boolean" if name in BOOLEAN else "bitmask" if name in solver_flags(band) else "code"
            if (pos > len(info["quality"]) or h["SECTION"] != "quality" or h["SCALE"] != kind
                    or h["BUNIT"] != "1" or h["PHYSUNIT"] != "1" or "COMMENT" not in h):
                raise ValueError(f"Incorrect quality header {name}")
            if name in BOOLEAN:
                if h["BITPIX"] != 8 or h["MASKTRUE"] != 1:
                    raise ValueError(f"Incorrect mask {name}")
            elif h["BITPIX"] != 16 or h["MISSCODE"] != -99:
                raise ValueError(f"Incorrect signed code {name}")
            for region in ("HII", "SF"):
                expected = np.where(gas.masks[region], gas.images[name], False if name in BOOLEAN else -99)
                exact(name + "." + region, expected.astype(gas.images[name].dtype), gas.view(name, region))
            positions[name] = pos
    return positions


def compare(root, build, band, controls):
    layout = Layout.from_workspace(Run("IC3392", band), root)
    manifest = layout.build_dir(build) / "manifest.json"
    old = previous_manifest(root, band)
    gas = read_fresh(manifest, "gas")
    prior = read_fresh(old, "gas")
    if (gas.provenance["build"] != build or gas.provenance["sources"] != sources()
            or any(gas.provenance[k] != prior.provenance[k] for k in ("inputs", "runtime", "settings", "run"))):
        raise ValueError("Changed gas inputs, settings, source or runtime")
    same = {"gas": unchanged(prior, gas, additions(band)),
            "ewha": unchanged(read_fresh(old, "ewha"), read_fresh(manifest, "ewha"), set())}
    del prior
    positions = check_headers(manifest, band, gas)
    check_invariants(gas.images)
    source = plan_run(layout, build, ["gas"]).inputs["spatial_binning"]
    if digest(source) != gas.provenance["inputs"]["spatial_binning"]["sha256"]:
        raise ValueError("Changed spatial grid")
    bins, _ = spatial_bins(source)
    failures = model_exceptions(gas, bins)
    masks = controls / f"{band}-quality.npz"
    solvers = controls / f"{band}-solvers.npz"
    # Do not expose measurements to the reconstruction.
    quality = map(imported_gas_name, json.loads(manifest.read_text())["products"]["gas"]["quality"])
    with np.load(masks, allow_pickle=False) as capture:
        counts = compare_states({k: gas.images[k] for k in quality}, capture)
    solver_counts = {}
    with np.load(solvers, allow_pickle=False) as expected:
        if (expected["manifest"].item() != digest(old) or expected["script"].item() != digest(check_solver_flags.__file__)
                or set(expected.files) != solver_flags(band) | {"manifest", "script"}):
            raise ValueError("Unverified solver control")
        for key in solver_flags(band):
            actual = gas.images[key]
            exact(key, expected[key], actual)
            solver_counts[key] = {str(value): int(n) for value, n in zip(*np.unique(actual, return_counts=True))}
    return dict(manifest=digest(manifest), prior=digest(old), unchanged=same, hdu=positions,
                controls={p.name: digest(p) for p in (masks, solvers)}, original_true=counts,
                solvers=solver_counts, exceptions=failures, positive_infinity=int((gas.images["PG16_LOG_INF"] == 1).sum()))


def report(root, build, controls, output):
    if output.exists():
        raise FileExistsError(output)
    rows = {}
    for band in BANDS:
        row = rows[band] = compare(root, build, band, controls)
        print(band, len(row["original_true"]), "original masks matched,", len(row["hdu"]), "new HDUs",
              row["unchanged"], "prior images unchanged", flush=True)
    result = dict(build=build, previous=PREVIOUS, sources=fingerprint(sources()), prior_summary=SUMMARY,
                  scripts={p.stem: digest(p) for p in map(Path, (__file__, fresh_control.__file__,
                                                                 check_solver_flags.__file__))},
                  by_band=rows)
    with output.open("x") as stream:
        json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--build", required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    scratch = args.scratch.resolve(strict=True)
    if scratch.is_relative_to(root) or scratch.is_relative_to(CHECKOUT) or args.report.exists():
        parser.error("Use separate scratch space and a new report")
    graph, recipe = load_selection(root, "IC3392-20261214-v1", "20261214-v1")
    with TemporaryDirectory(dir=scratch, prefix="quality-") as tmp:
        controls = Path(tmp)
        for band in BANDS:
            fresh_control.capture(root, graph, recipe, band, "quality", controls)
            capture_solvers(root, band, controls)
        report(root, args.build, controls, args.report)


if __name__ == "__main__":
    main()
