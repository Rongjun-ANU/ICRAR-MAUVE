"""Bind saved control and integrated evidence to the exact files used by P7."""

from collections import Counter, defaultdict
import json
from pathlib import Path

from sigmango.io.inputs import CHECKOUT
from sigmango.surveys.mauve import Run, check_name

from . import catalogue_tables as ct
from . import survey_catalogue as survey
from .matrix_inputs import ERRORS, P4, P5B, P525, PAIR, label

CONSUMERS = "P4-consumers-IC3392-20261214-v1"
P6 = "builds/" + survey.BUILD
# Reviewed receipt identities. New builds need their own control evidence.
RECEIPTS = {
    P4: "a2257f9ccac5ebcbe1b38aff98972392e5fe3fc5f6e575090799d2b464e9111a",
    CONSUMERS: "c131ac1f8d22e9f76b3fcc328a4c16594f85e15dcf01e05c6989b5ec9be1195c",
    P5B: "16bf37e88c4a7b9b400349bc68d2c4d0592863e239c1397041350e49d2b02b25",
    P525: "b4dcd2297a9eb44e87ee8efa19d05b8e9f23fb3d0d3efde9e9bb873300c21a3b",
    P6: "40994f0a16e936ce1216a0c2c8a28a6b5c15146811806a622786956da82cd818",
}


def receipt(folder, expected, files):
    path = folder / "SHA256SUMS"
    if files.sha(path) != expected:
        raise ValueError(f"Changed receipt {path}")
    reports = {}
    for line in path.read_text().splitlines():
        sha, name = line.split()
        item = folder / check_name(name)
        if files.sha(item) != sha:
            raise ValueError(f"Changed report {item}")
        if name.endswith(".json") and name != "integrated.json":
            reports[item.stem] = json.loads(item.read_text())
    return reports


def load_records(work, files):
    records, problems = {}, {}
    for name, expected in RECEIPTS.items():
        try:
            records[name] = receipt(work / name, expected, files)
        except ERRORS as error:
            problems[name] = str(error)
    return records, problems


def results(comparisons):
    """Separate numerical agreement, empty support and differences, including signed fills."""
    counts = Counter(v["status"] for v in comparisons.values())
    if any(v["status"] not in ("exact", "different", "no_coverage")
           or bool(v["different"]) != (v["status"] == "different")
           or (v["status"] == "exact" and not v["finite"]) for v in comparisons.values()):
        raise ValueError("Inconsistent comparison evidence")
    return dict(counts=dict(counts), empty=sorted(k for k, v in comparisons.items() if v["status"] == "no_coverage"),
                differences={k: v for k, v in comparisons.items() if v["different"]})


def outcome(groups):
    counts = Counter()
    for item in groups.values():
        counts.update(item["counts"])
    if counts["different"]:
        return "fail"
    if not counts["exact"]:
        return "no_coverage" if counts["no_coverage"] else "untested"
    if counts["no_coverage"] or any(not x["counts"] for x in groups.values()):
        return "partial"
    return "pass"


def controls(records, run, module, build, sha, product_sha):
    """Saved comparisons apply to the run, module and product digest that produced them."""
    if run.cube != "IC3392" or build != (P5B if module == "stellar" else P525):
        return None
    data = records[build]["report"]
    if data["build"] != build:
        raise ValueError("Control build ID mismatch")
    fit = label(run)
    row = data["runs"][fit] if module == "stellar" else data["by_band"][fit]
    if row["manifest_sha256"] != sha:
        raise ValueError("Control manifest mismatch")
    if P525 in records:
        inventory = records[P525]["quality"]["products"][f"{fit}.{module}"]
        if (inventory["build"], inventory["manifest"], inventory["product"]) != (build, sha, product_sha):
            raise ValueError("Quality inventory mismatch")
    extra = {}
    if module == "stellar":
        groups = {k: results(row[k]) for k in ("controls", "inherited", "intermediate")}
        grid = row["coordinates"]
        archive = row["archive"]
    else:
        grid = row["coordinates"][module]
        is_ew = module == "ewha"
        groups = {"controls": results({k: v for k, v in row["controls"].items()
                                       if k.startswith(("with_R.", "standalone.")) == is_ew})}
        archive = {k: v for k, v in row["archive"].items() if k.startswith("with_R.") == is_ew}
        if is_ew:
            extra["scope"] = "Four standalone images plus the separate regular R comparison"
        else:
            groups["legacy_c20"] = results(row["c20"]["legacy_controls"])
            for name in ("numerical", "legacy", "regional"):
                groups["plasma_" + name] = results(row["plasma"][name])
            models = records[build]["models"]["by_band"][fit]
            masks = records[build]["masks"]["by_band"][fit]
            if models["manifest_sha256"] != sha or masks["manifest"] != sha:
                raise ValueError("Model or mask manifest mismatch")
            for name, values in models["models"].items():
                for domain in ("full", "selected"):
                    groups[name + "_" + domain] = results(values[domain])
            extra.update(original_masks=len(masks["original_true"]), solvers=len(masks["solvers"]),
                         jy22_fit_ok_bins=models["jy22_fit_ok"], nb_reliable_bins=models["nb_all_reliable"],
                         pg16_positive_infinity=masks["positive_infinity"])
    return dict(build=build, checks=groups, coordinates=grid, archive_comparison=results(archive), **extra)


def model_rows(index):
    """One record per actual common-six-line aperture, never per display row."""
    rows = defaultdict(dict)
    for result in index["results"].values():
        method = result["method_id"]
        if method in ("pyqz", "nebulabayes", "jy22"):
            aid = result["aperture_id"]
            if method in rows[aid]:
                raise ValueError("Duplicate model fit")
            rows[aid][method] = result
    output = defaultdict(list)
    for aid, ap in index["apertures"].items():
        if ap["support"] != "common6":
            continue
        qz, nb, jy = (rows[aid][k] for k in ("pyqz", "nebulabayes", "jy22"))
        output[ap["run_id"]].append(dict(
            aperture_id=aid, component=ap["component"], region=ap["region"],
            pixels=ap["n_spax"], bins=ap["n_bin"],
            pyqz_recovered=bool(qz["diagnostics"].get("recovery_reason")),
            pyqz_off_grid=qz["diagnostics"].get("status") == "off_grid",
            open_lower_pressure=nb["values"]["log_pk_ci68_low"] == "-inf",
            jy22_valid=jy["values"]["valid"], jy22_fit_failed=jy["values"]["fit_ok"] == 0))
    return output


def integrated(work, project, files, report):
    """Read D10 tables and attest their links. No P5 or P6 calculations or segmentation."""
    from .build_catalogue import manifests, verify_pair

    folder = work / P6
    table, index, lines, results_table = ct.read_tables(folder)
    if (report["manifests"] != manifests(work, folder, index)
            or report["mzr"]["index_sha256"] != files.sha(folder / "integrated.json")
            or report["sizes"]["lines"] != len(lines) or report["sizes"]["results"] != len(results_table)
            or len(table) != report["sizes"]["rows"]):
        raise ValueError("Catalogue identity mismatch")
    verify_pair(index, report["archive"])
    if files.sha(project / PAIR["filename"]) != PAIR["sha256"]:
        raise ValueError("Integrated pair segmentation changed")
    mzr = report["mzr"]
    if files.sha(project / check_name(mzr["notebook"])) != mzr["notebook_sha256"]:
        raise ValueError("MZR notebook changed")
    for name, sha in index["inputs"].items():
        if files.sha((CHECKOUT if name == "new_redshifts" else project) / check_name(name)) != sha:
            raise ValueError(f"Changed catalogue input {name}")
    changed = defaultdict(list)
    count = 0
    for cube, metadata in index["archive"].items():
        for role, source in metadata["inputs"].items():
            path = project / source["path"]
            try:
                if not path.is_relative_to(project) or files.sha(path) != source["sha256"]:
                    raise ValueError("Different input")
                count += 1
            except ERRORS as error:
                changed[cube].append(f"{role} {error}")
    models = model_rows(index)
    links = {}
    for alias, record in index["runs"].items():
        run = Run(record["cube"], record["band"], record["variant"], record["keyword"])
        module = record["role"]
        inherited = record.get("origin") == "inherited"
        origin = "inherited" if inherited else "native"
        key = run, module, origin
        if key in links:
            raise ValueError("Ambiguous catalogue link")
        observations = [o["galaxy"] for o in index["observations"].values()
                        if alias in (o["stellar_run"], o["gas_run"], o["ew_run"])]
        detail = dict(alias=alias, build=record["build"], manifest_sha256=record["manifest_sha256"],
                      product_sha256=record["product_sha256"], galaxies=sorted(observations),
                      role="link only" if module == "ewha" else "integrated measurements",
                      models=models.get(record["run_id"], []))
        if inherited:
            detail.update(changed_inputs=changed.get(run.cube, []), config_source=record["config_source"],
                          comparison="P6 whole-cube log controls at printed precision",
                          consumer="MZR live readers at log precision, regular log mass and SFH16 pair fractions")
        links[key] = detail
    pair = report["archive"][PAIR["cube"]]
    evidence = dict(build=survey.BUILD, sizes=report["sizes"], archive_inputs_matched=count,
                    changed_inputs=dict(changed), manifests=len(report["manifests"]),
                    regular_log_mass={k: v["regular_mass"] for k, v in index["archive"].items()},
                    pair_partition=pair["partition"], pair_sums=sum(map(len, pair["additivity"].values())),
                    mzr=dict(notebook=mzr["notebook"], strict=mzr["strict"], selections=len(mzr["membership"])),
                    log_checks=report["logs"]["counts"], uncertainties=report["uncertainties"])
    return links, evidence
