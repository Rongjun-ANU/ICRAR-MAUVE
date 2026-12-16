"""Private P7.2 checks for the dated P7.1 matrix. No science build or notebook writes."""

import argparse
from collections import Counter
from datetime import datetime, timezone
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from sigmango.io.inputs import CHECKOUT, require_file
from sigmango.io.provenance import digest

from . import catalogue_schema, run_matrix, survey_catalogue
from .case_archive import archive_cases
from .case_benchmark import benchmark
from .case_reference import reference
from .matrix_evidence import P6, load_records
from .matrix_inputs import Files

PROFILE = "P7-CASES-1"
MATRIX = "P71-matrix-20261215-v1"
PARENT = "1dc4edb32146ff57e2cfec7f5113f0c961aab8865061146f0c106f1d04f70d6c"
OUTPUTS = ("cases.json", "summary.md")
TESTS = (
    "tests/unit/test_bins.py",
    "tests/unit/test_regions.py",
    "tests/unit/test_config.py",
    "tests/integration/test_line_views.py",
    "tests/integration/test_legacy_export.py",
    "tests/integration/test_run_plan.py",
    "tests/integration/test_stellar_build.py::test_swapped_configs_aborted_before_output",
    "tests/unit/test_photometry.py::test_phangs_fixed_precedes_native_and_supports_either_compression",
    "tests/regression/test_validation_cases.py::test_ngc4698_continuum_truncation_stops_before_ew",
    "tests/unit/test_ew.py::test_counts_cannot_wrap_at_signed_int16_limit",
)


def synthetic(files):
    for name in TESTS:
        files.sha(CHECKOUT / name.split("::")[0])
    with TemporaryDirectory(prefix="P72-tests-") as scratch:
        path = Path(scratch) / "results.xml"
        cmd = [sys.executable, "-B", "-m", "pytest", "-q", "-p", "no:cacheprovider",
               "-o", "junit_family=xunit1", "--junitxml", str(path), *TESTS]
        env = {k: v for k, v in os.environ.items() if not k.startswith("SIGMANGO_") and k != "PYTEST_ADDOPTS"}
        subprocess.run(cmd, cwd=CHECKOUT, env=env, check=True)
        cases = ElementTree.parse(path).findall(".//testcase")
        if not cases or any(any(c.tag in {"skipped", "failure", "error"} for c in case) for case in cases):
            raise ValueError("Incomplete synthetic checks")
        names = [case.get("file") + "::" + case.get("name") for case in cases]
        if len(set(names)) != len(names) or not all(any(n.startswith(t) for n in names) for t in TESTS):
            raise ValueError("Missing or repeated synthetic cases")
        return sorted(names)


def collect(root):
    files = Files()
    folder = root / "work" / MATRIX
    if files.sha(folder / "SHA256SUMS") != PARENT:
        raise ValueError("Unreviewed P7 matrix")
    matrix = run_matrix.verify(folder)
    if (matrix["workspace"] != str(root) or matrix["project"] != str(survey_catalogue.PROJECT)
            or matrix["evidence_issues"]):
        raise ValueError("Different survey, workspace or incomplete evidence")
    for name, sha in matrix["files"].items():
        path = Path(name)
        if path.is_relative_to(CHECKOUT) and path.suffix in (".py", ".yaml", ".csv") and files.sha(path) != sha:
            raise ValueError(f"Changed P7.1 code or schema {path}")
    for path in sorted((CHECKOUT / "scripts").glob("[!.]*.py")):
        files.sha(path)
    print("Checking synthetic cases", flush=True)
    tests = synthetic(files)
    records, problems = load_records(root / "work", files)
    if problems:
        raise ValueError(problems)
    _, index = catalogue_schema.read(root / "work" / P6)
    rows = {tuple(r[k] for k in run_matrix.KEY): r for r in matrix["rows"]}
    print("Reopening IC3392, checking H-alpha, masks, historical recipes and integrated support", flush=True)
    ic = reference(root, rows, records, index, files)
    print("Checking survey EW counts, PHANGS evidence, NGC4698 and the shared pair", flush=True)
    archive = archive_cases(root, rows, files, index, records[P6]["report"])
    print("Timing the bounded NGC4501 model check", flush=True)
    timing = benchmark()
    for path, identity in files.hashes.items():
        if str(path) in matrix["files"] and matrix["files"][str(path)] != identity:
            raise ValueError(f"Different matrix input {path}")
    return dict(profile=PROFILE, matrix=MATRIX, matrix_receipt=PARENT, workspace=str(root),
                completed_utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                platform=platform.platform(), versions={k: version(k) for k in ("numpy", "astropy", "pyneb", "pytest")},
                survey=matrix["summary"], synthetic=tests, IC3392=ic, inherited=archive,
                NGC4501=timing, files=files.finish())


def summary(d):
    ic, archive = d["IC3392"], d["inherited"]
    ew = archive["ew_counts"]
    affected = {k: v for k, v in ew.items() if v["pixels"]}
    pair = archive["pair"]
    checks = Counter(v["status"] for item in ic.values() for v in item["comparisons"].values())
    sample = d["NGC4501"]["stages"]
    flags = archive["phangs"]["NGC4254"]["quality"]
    lines = [
        "# Private local validation cases",
        "",
        f"Parent `{d['matrix']}`. Completed {d['completed_utc']}. Local evidence only. Science review is open.",
        "",
        f"All {len(d['synthetic'])} selected synthetic cases passed. See `synthetic` for the test IDs.",
        "",
        "## IC3392",
        "",
        f"Rechecked {len(ic)} native products against matched archive recipes and P4 masks. "
        f"{checks['different']} historical differences reproduced, {checks['exact']} exact, "
        f"{checks['no_coverage']} empty. No changes in coverage. Inspect each field in its own units.",
        "",
        "| Run | Eligible [N II] bins | Finite | Below 8000 K | Above 13000 K | K25 bins |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for band in ("7000", "8900"):
        t = ic[band + ".gas"]["temperature"]["all"]
        lines.append("| " + band + " | " + " | ".join(str(t[k]["bins"]) for k in
                     ("eligible", "finite", "below", "above", "calibrated")) + " |")
    lines.extend([
        "",
        "Inspect HII and SF separately. The 8900 red oxygen chain has one selected total abundance bin. "
        "Neither run covers [S III] 9069. D10 preserves the separate integrated spectra and recipes.",
        "",
        "## Inherited 7000 Å products",
        "",
        f"Negative signed counts occur in {len(affected)} of {len(ew)} EW maps. "
        f"{sum(v['bins'] for v in affected.values())} cube and BINID pairs account for "
        f"{sum(v['pixels'] for v in affected.values())} pixels. Do not use these counts. "
        "Positive counts could also have wrapped. All proxy arrays reproduce using FK5 gas H-alpha "
        "and the saved continuum. Primary arrays were checked by index only.",
        "",
        "| Cube | Negative bins | Negative pixels | Finite proxy at negative count |",
        "| --- | ---: | ---: | ---: |",
        *[f"| {c} | {v['bins']} | {v['pixels']} | {v['negative_with_finite_proxy']} |"
          for c, v in sorted(affected.items())],
        "",
        "PHANGS fixed gzip choices match both mass logs. Source BUNIT remains untested. "
        "NGC4698 continuum truncation and intact reads used synthetic data.",
        *[f"NGC4254 {r} preserves code 91234 on {flags['PYQZ_FLAG_' + r]['code91234']} pixels."
          for r in survey_catalogue.REGIONS],
        "",
        f"NGC4567_8 has one grid with {pair['valid_pixels']} valid pixels. "
        f"Rechecked {len(pair['apertures'])} integrated rate apertures and "
        f"{sum(map(len, pair['sums'].values()))} extensive sums including mixed and outside.",
        "",
        "## NGC4501",
        "",
        f"Measured {sample['extract']['unique_bins']} spatial bins and "
        f"{sample['extract']['eligible_bins']} eligible raw six-line bins. "
        f"{sample['full']['fit_ok']} of 64 sampled JY22 results passed the fit check. "
        "The two-process restart matched all arrays exactly. Native build timing remains open.",
        "",
        "| Stage | Worker seconds | Wall seconds | Peak RSS in bytes | Output bytes |",
        "| --- | ---: | ---: | ---: | ---: |",
        *[f"| {k} | {v['elapsed_s']:.4f} | {v['wall_s']:.4f} | {v['peak_rss_bytes']} | "
          f"{v.get('output_bytes', 'input only')} |" for k in ("extract", "full", "first", "resume")
          for v in [sample[k]]],
        "",
        "See `inherited.missing` for the unavailable native inputs. Preserve the P6 model "
        "exceptions, unresolved repeated-bin covariance and the stellar error limitations.",
    ])
    return "\n".join(lines) + "\n"


def verify(folder):
    expected = [f"{digest(require_file(folder / name))}  {name}" for name in OUTPUTS]
    if require_file(folder / "SHA256SUMS").read_text().splitlines() != expected:
        raise ValueError("Case receipt mismatch")
    d = json.loads((folder / OUTPUTS[0]).read_text())
    if (d.get("profile") != PROFILE or d.get("matrix_receipt") != PARENT or not d.get("synthetic")
            or len(d["IC3392"]) != 7 or len(d["inherited"]["ew_counts"]) != d["survey"]["cubes"]
            or d["NGC4501"]["restart"] != "exact" or summary(d) != (folder / OUTPUTS[1]).read_text()):
        raise ValueError("Incomplete or inconsistent case report")
    return d


def save(d, folder):
    payloads = (json.dumps(d, allow_nan=False, sort_keys=True, indent=2) + "\n", summary(d))
    folder.mkdir(mode=0o700, exist_ok=False)
    for name, body in zip(OUTPUTS, payloads, strict=True):
        with (folder / name).open("x", encoding="utf8") as stream:
            stream.write(body)
    with (folder / "SHA256SUMS").open("x") as stream:
        for name in OUTPUTS:
            stream.write(f"{digest(folder / name)}  {name}\n")
    return verify(folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", type=Path)
    mode.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.verify:
        d = verify(args.verify)
    else:
        if not args.workspace:
            parser.error("--output requires --workspace")
        root = args.workspace.resolve(strict=True)
        folder = run_matrix.check_destination(root, survey_catalogue.PROJECT, args.output)
        d = save(collect(root), folder)
    print(summary(d))


if __name__ == "__main__":
    main()
