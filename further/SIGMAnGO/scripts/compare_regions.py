"""Compare archived HII and SF gas maps on independently replayed selections.

P2.6 checks stored values, including interval endpoints and QC codes. It does
not rerun calibrations, infer eligibility from finite pixels or approve HDU
removal. Use --json for the individual pairs, including first differences.
"""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.io import fits

from .hdu_inventory import check_grids, inputs, read_maps, scan_file, select
from .reference_support import BPT_LINES, binned_values, line_states


REGION = re.compile(r"_(HII|SF)(?=_|$)")
LINE = re.compile(r"(.+_FLUX(?:_ERR)?_CORR)_HII")


def region_pairs(rows):
    """Match the standalone region token, even when a statistic follows it."""
    pairs = {}
    for row in rows:
        name = (row["extname"] or "").upper()
        match = REGION.search(name)
        if not match:
            continue
        key = REGION.sub("_{region}", name), row["version"], row["occurrence"]
        group = pairs.setdefault(key, {})
        if match[1] in group or REGION.search(name, match.end()):
            raise ValueError(f"Duplicate region in {name}")
        group[match[1]] = row
    for key, group in pairs.items():
        if len(group) != 2:
            raise ValueError(f"Unpaired region for {key}")
        yield group["HII"], group["SF"]


def differences(a, b):
    """Require exact numbers and signs, including signed zeros and infinities."""
    if a.dtype.kind in "iu":
        return a != b
    return ((a != b) | (np.signbit(a) != np.signbit(b))) & ~(np.isnan(a) & np.isnan(b))


def compare_overlap(hii, sf, overlap):
    if hii.shape != sf.shape or hii.shape != overlap.shape or overlap.dtype != bool:
        raise ValueError("Expected two images and a boolean mask with matching shape")
    if hii.dtype != sf.dtype:
        raise ValueError("Incompatible regional data types")
    a, b = hii[overlap], sf[overlap]
    bad = differences(a, b)
    left, right = np.isfinite(a), np.isfinite(b)
    first = None
    codes = {}
    if a.dtype.kind in "iu":
        for key, values in (("hii_codes", a), ("sf_codes", b)):
            counts = np.unique(values, return_counts=True)
            codes[key] = {int(x): int(n) for x, n in zip(*counts)}
    if bad.any():
        status = "different"
        first = np.argwhere(overlap)[bad.argmax()].tolist()
    elif not a.size:
        status = "no_overlap"
    elif codes:
        status = "codes_equal"
    else:
        status = "exact" if (left & right).any() else "no_finite"
    return dict(status=status, different=int(bad.sum()), first_yx=first,
                both_finite=int((left & right).sum()), hii_only_finite=int((left & ~right).sum()),
                sf_only_finite=int((right & ~left).sum()), **codes)


def check_gates(arrays, masks, primary, image):
    """Replay the six input gates with archived VALID fields, separately from results.

    Corrected and raw model inputs follow SFR+Z.py's two six-line apertures.
    Te uses grouped detections, the stored density and, for K25, the stored
    regional temperature. A missing auroral component fails its group.
    """
    raw = {k: binned_values(arrays["BINID"], v, masks["KEEP"]) for k, v in arrays.items()
           if k.endswith(("_FLUX", "_FLUX_ERR"))}

    def positive(source, suffix):
        valid = masks["VALID_BIN"].copy()
        for line in BPT_LINES:
            for part in ("_FLUX", "_FLUX_ERR"):
                value = source[line + part + suffix]
                valid &= np.isfinite(value) & (value > 0)
        return valid

    def detected(*lines):
        if any(line + "_FLUX" not in raw for line in lines):
            return np.zeros_like(masks["KEEP"])
        flux = sum(raw[line + "_FLUX"] for line in lines)
        err = raw[lines[0] + "_FLUX_ERR"]
        if len(lines) > 1:
            # Legacy quadrature_sum drops nonfinite error terms. A zero sum
            # is rejected by line_states, including when no terms survived.
            errors = [raw[line + "_FLUX_ERR"] for line in lines]
            err = np.sqrt(sum(np.where(np.isfinite(v), v**2, 0.) for v in errors))
        return line_states(flux, err, primary["CUT_SN"], primary["NOISE"])["detected"]

    corrected = positive(arrays, "_CORR")
    common = (detected("HA6562") & detected("HB4861") & detected("SII6716")
              & detected("SII6730") & np.isfinite(image("NE_SII")))
    nii = common & detected("NII5754") & detected("NII6548", "NII6583")
    semi = (nii & detected("OII7318", "OII7319", "OII7329", "OII7330")
            & detected("OIII4958", "OIII5006"))
    direct = semi & detected("SIII6312") & detected("SIII9068")
    gates = dict(PYQZ=corrected, NB=corrected, JY22=positive(raw, ""),
                 BR24_DIRECT=direct, NII_OII7325=semi, NII_K25=nii)
    report = {}
    for method, gate in gates.items():
        mismatches = 0
        eligible = np.ones_like(gate)
        passed = np.ones_like(gate)
        for region in ("HII", "SF"):
            expected = masks[region] & gate
            if method == "NII_K25":
                te = image("TE_NII_" + region)
                expected &= (te >= 8000) & (te <= 13000)
            stored = arrays[method + "_VALID_" + region]
            # Model VALID=0 is a failed result on eligible input. -99 is
            # the mask fill. Te VALID instead records its binary input gate.
            if method in ("PYQZ", "NB", "JY22"):
                bad = np.where(expected, ~np.isin(stored, [0, 1]), stored != -99)
            else:
                bad = stored != expected
            mismatches += int(bad.sum())
            eligible &= expected
            passed &= stored == 1
        report[method] = dict(eligible=int(eligible.sum()), both_valid=int((eligible & passed).sum()),
                              mismatches=mismatches)
    return report


def verified_reports(root, reference, run, roles):
    """Verify the P0 inputs for a single run before reopening individual images."""
    reports = {}
    for role in roles:
        key = run + "." + role
        file = reference["files"][key]
        path = root / file["path"]
        reports[key] = scan_file(path, key, file["sha256"])
        if len(reports[key]["hdus"]) != file["hdus"]:
            raise ValueError(f"Changed HDU count in {key}")
    return reports, check_grids(reports)


def read_image(opened, row):
    name = row["extname"]
    if row["naxis"] != 2 or any(row[k] is not None for k in ("blank", "bzero", "bscale")):
        raise ValueError(f"Unsupported image encoding in {name}")
    hdu = opened[row["index"]]
    if hdu.name != name.upper() or hashlib.sha256(hdu.data.tobytes()).hexdigest() != row["data_sha256"]:
        raise ValueError(f"Changed image {name}")
    return hdu.data


def compare_run(root, reference, run):
    """Verify the four P0 inputs read for this branch and compare all gas pairs."""
    roles = ("mass_reference", "mask", "gas_bin", "gas_reference")
    reports, _ = verified_reports(root, reference, run, roles)
    arrays = read_maps(root, reference, reports, run)
    gas = reports[run + ".gas_reference"]
    masks, evidence, _, _ = select(run, gas, arrays)
    if any(evidence["class_disagreements"].values()):
        raise ValueError(f"Replayed BPT maps differ in {run}")
    overlap = masks["HII"] & masks["SF"]
    rows = gas["hdus"]
    fields = {r["extname"].upper(): r for r in rows if r["extname"]}
    if len(fields) != sum(bool(r["extname"]) for r in rows):
        raise ValueError("Ambiguous gas EXTNAME for the P0 reference")
    pairs = []
    line_maps = line_mismatches = 0
    gas_path = root / reference["files"][run + ".gas_reference"]["path"]
    with fits.open(gas_path, mode="readonly", memmap=True, do_not_scale_image_data=True) as opened:
        def image(name):
            return read_image(opened, fields[name.upper()])

        gates = check_gates(arrays, masks, opened[0].header, image)
        for left, right in region_pairs(rows):
            names = left["extname"], right["extname"]
            line = LINE.fullmatch(names[0].upper())
            peers = [right, fields[line[1]]] if line else [right]
            for attr in ("shape", "bitpix", "bunit"):
                if any(left[attr] != other[attr] for other in peers):
                    raise ValueError(f"Incompatible {attr} for {names[0]}")
            a, b = map(image, names)
            record = dict(hii=names[0], sf=names[1], **compare_overlap(a, b, overlap))
            if line:
                base = image(line[1])
                counts = {}
                for region, actual in (("HII", a), ("SF", b)):
                    expected = np.where(masks[region], base, np.nan)
                    counts[region] = int(differences(actual, expected).sum())
                record["line_mismatches"] = counts
                line_maps += 2
                line_mismatches += sum(counts.values())
            pairs.append(record)
    return dict(run=run, hii=int(masks["HII"].sum()), sf=int(masks["SF"].sum()),
                overlap=int(overlap.sum()), counts=dict(Counter(row["status"] for row in pairs)),
                line_maps=line_maps, line_mismatches=line_mismatches, gates=gates, pairs=pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--json", action="store_true", help="Include individual field records")
    args = parser.parse_args()
    root = args.workspace.resolve(strict=True)
    reference = inputs(root, args.inventory)
    runs = [compare_run(root, reference, run) for run in ("7000", "8900")]
    if args.json:
        print(json.dumps(dict(cube=reference["cube"], inventory=args.inventory, runs=runs),
                         indent=2, allow_nan=False))
    else:
        for run in runs:
            print(f"{reference['cube']} {run['run']}   HII ∩ SF {run['overlap']} pixels")
            print(f"  {len(run['pairs'])} pairs  {run['counts']}")
            print(f"  {run['line_maps']} corrected maps  {run['line_mismatches']} mismatches")
            for method, counts in run["gates"].items():
                print(f"  {method}  {counts}")
            for row in run["pairs"]:
                if row["different"]:
                    print(f"  {row['hii']} / {row['sf']}  first y,x {row['first_yx']}")
    return int(any(run["counts"].get("different") or run["line_mismatches"]
                   or any(g["mismatches"] for g in run["gates"].values()) for run in runs))


if __name__ == "__main__":
    raise SystemExit(main())
