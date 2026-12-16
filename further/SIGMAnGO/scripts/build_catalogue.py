"""Build the private D10-1 survey catalogue from native and inherited inputs."""

import argparse
import json
from pathlib import Path
from shutil import copytree, ignore_patterns
from tempfile import TemporaryDirectory

import numpy as np

from sigmango.io.inputs import CHECKOUT, checked_directory
from sigmango.io.provenance import canonical, digest, fingerprint
from sigmango.pipeline import sources
from sigmango.surveys.mauve import Run
from . import catalogue_models as models
from . import catalogue_schema as cat
from . import catalogue_tables as ct
from . import survey_catalogue as survey
from .catalogue_plasma import plasma
from .catalogue_validation import check_logs
from .check_integrated import _save
from .check_mzr_catalogue import compare
from .strong_line_reference import DRIVER


PARENT = "P64-IC3392-20261215-v1"
RECEIPT = "5fa92d16ff60147422ba84a8004cd35e8ee5dcb26239d7114393f0ed4b9409ee"


def native_records(work):
    parent = work / PARENT
    if digest(parent / "SHA256SUMS") != RECEIPT:
        raise ValueError("Different P6.4 parent")
    _, d, lines, results = ct.read_tables(parent)
    extras = results.meta["jy22"]
    blocks = {}
    for sid, meta in lines.meta["spectra"].items():
        subset = lines[lines["spectrum_id"] == sid]
        record = dict(source=meta["source"], measurements={}, coverage={})
        for line in subset:
            name = str(line["line"])
            record["coverage"][name] = {k: line[k].item() for k in (*ct.SPEC["line_columns"]["int64"],
                                                                    "flux_sha256", "error_sha256")}
            record["measurements"][name] = [ct._plain(line[k]) for k in
                                            ("raw", "raw_error", "corrected", "corrected_error")]
        record["correction"] = dict(law=meta["law"], rv=meta["rv"], intrinsic=meta["intrinsic"],
                                    state=str(subset["correction_state"][0]), ebv=ct._plain(subset["ebv"][0]),
                                    ebv_error=ct._plain(subset["ebv_error"][0]))
        blocks[meta["aperture_id"]] = record
    if ct.line_table(d, blocks).meta["data_sha256"] != lines.meta["data_sha256"]:
        raise ValueError("Different native spectra")
    proof = {a: models.native(work, d, blocks, extras, a) for a in ("G7000", "G8900")}
    return dict(index=d, blocks=blocks, extras=extras, proof=proof)


def provenance():
    files = ("apertures", "survey_catalogue", "build_catalogue", "catalogue_models", "catalogue_spectra",
             "catalogue_plasma", "catalogue_validation", "check_mzr_catalogue", "catalogue_tables",
             "consumer_trace", "consumer_rules", "strong_line_reference")
    if digest(CHECKOUT / "SFR+Z.py") != DRIVER:
        raise ValueError("Review the changed integrated driver")
    return {**sources(), **{name+".py": digest(CHECKOUT / "scripts" / (name+".py")) for name in files},
            ct.SCHEMA.name: digest(ct.SCHEMA), "SFR+Z.py": DRIVER}


def snapshot(paths):
    state = {}
    for file in paths:
        s = file.stat()
        state[file] = s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_ino
    return state


def merge(d, blocks, part):
    for kind, rows in part["index"].items():
        for key, row in rows.items():
            if kind == "recipes" and d[kind].get(key) == row:
                continue
            cat._insert(d[kind], key, row)
    for key, row in part["blocks"].items():
        cat._insert(blocks, key, row)


def manifests(work, folder, d, *, create=False):
    """Write only archive source records. Native manifests remain at their original build paths."""
    ledger = {}
    for record in d["runs"].values():
        run = Run(record["cube"], record["band"], record["variant"], record["keyword"])
        relative = Path(run.product_branch) / run.folder / "manifest.json"
        name = Path("builds") / record["build"] / relative
        if record.get("origin") == "inherited":
            if record["build"] != survey.BUILD:
                raise ValueError("Unexpected archive build")
            path = folder / relative
            metadata = d["archive"][run.cube]
            if create:
                path.parent.mkdir(parents=True, exist_ok=False)
                path.write_bytes(canonical(metadata).encode("ascii"))
            if digest(path) != fingerprint(metadata):
                raise ValueError("Changed inherited source record")
        else:
            path = work / name
        if digest(path) != record["manifest_sha256"]:
            raise ValueError(f"Different manifest {name}")
        ledger[name.as_posix()] = record["manifest_sha256"]
    return ledger


def verify_pair(d, audits):
    """Require agreement between the stored measurements and each matched-support sum."""
    audit = audits[survey.PAIR]
    for component in ("whole", *cat.PAIR["members"], "mixed", "outside"):
        entry = audit[component]
        for region, fields in audit["additivity"].items():
            values = dict(entry[region]["rate"])
            values.pop("log_sfr")
            if region == "total":
                values.update({k: entry["stellar"][k] or None for k in ("mass", "light")})
            values.update({k: pair[0] for k, pair in entry[region].get("sums", {}).items()})
            for field, value in values.items():
                expected = fields[field][component]["value"]
                if value is None or expected is None:
                    if expected is not value:
                        raise ValueError(f"Unmatched empty support for {field} {region} {component}")
                else:
                    np.testing.assert_allclose(value, expected, rtol=1.e-12, atol=0.)
    for alias in ("A"+survey.PAIR, "F"+survey.PAIR):
        selected = {k: v for k, v in d["apertures"].items() if v["run_id"] == d["runs"][alias]["run_id"]}
        if {a["component"] for a in selected.values()} != {"whole", "mixed", "outside", *cat.PAIR["members"]}:
            raise ValueError("Missing pair aperture")
        if any((a["component"] == "whole") != (a["segment"] is None) for a in selected.values()):
            raise ValueError("Whole cube and segment identity disagree")


def build(work, folder, scratch):
    pins = provenance()
    native = native_records(work)
    d, blocks, extras = native["index"], native["blocks"], native["extras"]
    galaxies, inputs = survey.properties()
    if inputs != d["inputs"] or any(galaxies[k] != x for k, x in d["galaxies"].items()):
        raise ValueError("Inconsistent external snapshot")
    d["galaxies"], d["archive"] = galaxies, {}
    d["producer"].update(pins)
    d["observations"] = {k: v for k, v in d["observations"].items() if v["galaxy"] not in cat.PAIR["members"]}
    cubes = {survey.PAIR if g in cat.PAIR["members"] else g for g in galaxies}
    if cubes != {p.stem for p in (survey.BRANCH/"sfr_logs").glob("*.log") if not p.name.startswith(".")}:
        raise ValueError("Archive logs and named galaxy catalogue disagree")
    audits, stats = {}, {}
    for cube in sorted(cubes):
        stats.update(snapshot(survey.files(cube).values()))
        record = survey.cube_records(cube)
        merge(d, blocks, record)
        audits[cube] = record["audit"]
        print(f"Integrated {cube}", flush=True)
    verify_pair(d, audits)
    for galaxy in sorted(galaxies):
        cube = survey.PAIR if galaxy in cat.PAIR["members"] else galaxy
        cat.observe(d, galaxy, "7000", "F"+cube, "A"+cube, None)
    areas = {r["run_id"]: r["area_kpc2"] for r in d["runs"].values() if r["role"] != "ewha"}
    for ap in d["apertures"].values():
        ap["area_kpc2"] = ap["n_spax"] * areas[ap["run_id"]]
    ledger = manifests(work, folder, d, create=True)
    gas = d["runs"]["G8900"]
    path, = [path for path, sha in ledger.items() if sha == gas["manifest_sha256"]]
    plasma(d, blocks, json.loads((work / path).read_text())["products"]["gas"]["metadata"]["plasma"])
    print("Fitting inherited integrated spectra", flush=True)
    fits = models.fit_archive(d, blocks, extras)
    checks = check_logs(d, blocks, audits)
    print("Comparisons", checks["counts"], flush=True)
    lines = ct.line_table(d, blocks)
    results = ct.result_table(d, lines, jy22=extras)
    sizes = dict(galaxies=len(galaxies), archive_cubes=len(cubes), runs=len(d["runs"]), rows=len(d["observations"]),
                 apertures=len(d["apertures"]), spectra=len(blocks), lines=len(lines),
                 groups=len(d["results"]), results=len(results))
    report = dict(profile=d["profile"], build=survey.BUILD, sizes=sizes, parent=PARENT, parent_sha256=RECEIPT,
                  manifests=ledger, native=native["proof"], model_fits=fits, logs=checks, archive=audits,
                  uncertainties="Spaxel quadrature ignores repeated-bin covariance. Correlated errors are a sensitivity test.",
                  segmentation="Integrated apertures only. The NGC4567_8 maps remain shared.")
    _save(folder, d, lines, results, report)
    print("Checking the MZR notebook copy", flush=True)
    report["mzr"] = compare(folder, scratch)
    if snapshot(stats) != stats or provenance() != pins or survey.properties()[1] != inputs:
        raise ValueError("Source snapshot changed during the comparison")
    path = folder / "report.json"
    path.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n")
    (folder / "SHA256SUMS").write_text("".join(f"{digest(folder / n)}  {n}\n"
                                               for n in (*report["files"], path.name)))
    return sizes


def verify(work, folder):
    _, d, lines, results = ct.read_tables(folder)
    report = json.loads((folder / "report.json").read_text())
    if (report["manifests"] != manifests(work, folder, d)
            or report["mzr"]["index_sha256"] != digest(folder / "integrated.json")
            or report["sizes"]["lines"] != len(lines) or report["sizes"]["results"] != len(results)):
        raise ValueError("Catalogue or MZR references differ")
    verify_pair(d, report["archive"])
    return report["sizes"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    work = checked_directory(args.workspace / "work")
    output = checked_directory(work / "builds" / survey.BUILD)
    if not args.verify:
        if output.exists():
            raise FileExistsError(output)
        if args.scratch is None:
            parser.error("--scratch is required to build the catalogue")
        scratch = checked_directory(args.scratch)
        with TemporaryDirectory(dir=scratch, prefix="survey-") as tmp:
            candidate = Path(tmp)
            build(work, candidate, scratch)
            verify(work, candidate)
            copytree(candidate, output, ignore=ignore_patterns("._*"))
    print(output, verify(work, output), digest(output / "SHA256SUMS"))


if __name__ == "__main__":
    main()
