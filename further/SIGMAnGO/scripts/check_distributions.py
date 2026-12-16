"""Generate or verify the private P7.3 spatial distributions for the P7.2 inputs."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np

from sigmango.io.inputs import CHECKOUT, checked_directory, require_file
from sigmango.io.provenance import digest

from . import check_cases, distribution_gaps, distribution_maps, run_matrix
from .distribution_inputs import RECEIPT, Snapshot, check_receipt, outputs, stage, write_json
from .distribution_overview import overview
from .distribution_tables import TABLES, csv_text, summary, totals

PROFILE = "P7-SPATIAL-1"
ARRAYS = {"paired": "residuals.npz", "survey": "count_masks.npz", "gaps": "missing_masks.npz"}
PRODUCTS = ("report.json", "summary.md", *TABLES, *ARRAYS.values(),
            "residuals.pdf", "overview.png", "continuum-counts.png", "balmer-gaps.png")


def check_families(run):
    members = defaultdict(list)
    for kind in ("fields", "recipe"):
        for key, field in run[kind].items():
            group = field["family"]
            if group.startswith("Recipe change · ") != (kind == "recipe"):
                raise ValueError("Incorrect recipe family")
            if field["comparison"]["different"]:
                members[group].append(key)
    if ({k: sorted(v) for k, v in members.items()} !=
            {k: r["members"] for k, r in run["families"].items()}):
        raise ValueError("Missing or repeated discrepant family member")


def read_stages(root, folder):
    """Only combine complete stages from the same source set and dated reports."""
    snapshot = Snapshot(root)
    sources, evidence = {}, {}
    doc = dict(profile=PROFILE, workspace=str(root), parent=RECEIPT, matrix=check_cases.PARENT,
               matplotlib=matplotlib.__version__, files=sources, stages=evidence)
    for lane in ARRAYS:
        source = folder / lane
        check_receipt(source, ("metrics.json", "images.npz"))
        data = json.loads((source / "metrics.json").read_text())
        if (data["lane"], data["profile"], data["workspace"], data["parent"]) != (
                lane, PROFILE, str(root), RECEIPT):
            raise ValueError(f"Unexpected {lane} input")
        doc[lane] = data.pop("rows")
        for name, sha in data.pop("files").items():
            if sources.setdefault(name, sha) != sha or snapshot.paths.get(name, sha) != sha:
                raise ValueError(f"Conflicting file hashes for {name}")
        evidence[lane] = dict(data, sha256=digest(source / "SHA256SUMS"),
                              images=digest(source / "images.npz"))
    for key in ("python", "astropy", "numpy"):
        if evidence["paired"][key] != evidence["survey"][key]:
            raise ValueError(f"Check stage dependencies for {key}")
    for name in ("check_distributions", "distribution_overview", "distribution_tables"):
        path = CHECKOUT / "scripts" / (name + ".py")
        sources[str(path)] = digest(path)
    for name, sha in sources.items():
        if Path(name).suffix == ".py" and digest(require_file(Path(name))) != sha:
            raise ValueError(f"Recompute after source change {name}")
    if set(doc["survey"]) != set(snapshot.cases["inherited"]["ew_counts"]):
        raise ValueError("Changed survey roster")
    if set(doc["paired"]) != set(snapshot.cases["IC3392"]):
        raise ValueError("Missing IC3392 run")
    for tag, row in doc["paired"].items():
        prior = snapshot.cases["IC3392"][tag]
        if (any(prior[k] != row[k] for k in ("product", "archive", "build"))
                or row["fields"].keys() != prior["comparisons"].keys()):
            raise ValueError(f"Different fields or source for {tag}")
        for key, entry in row["fields"].items():
            recorded = prior["comparisons"][key]
            if any(recorded[k] != v for k, v in entry["comparison"].items()):
                raise ValueError(f"Recheck {tag} {key}")
    doc["totals"] = totals(doc)
    return doc


def verify_counts(doc, directory):
    if (doc["profile"] != PROFILE or doc["parent"] != RECEIPT or doc["matrix"] != check_cases.PARENT
            or doc["totals"] != totals(doc) or doc["survey"].keys() != doc["gaps"].keys()):
        raise ValueError("Inconsistent report totals or source")
    for lane, name in ARRAYS.items():
        if doc["stages"][lane]["images"] != digest(directory / name):
            raise ValueError(f"Different arrays {lane}")
    with (np.load(directory / ARRAYS["survey"], allow_pickle=False) as counts,
          np.load(directory / ARRAYS["gaps"], allow_pickle=False) as gaps):
        expected = {c for c, row in doc["survey"].items() if row["negative_counts"]["grid"]["different"]["pixels"]}
        if set(counts.files) != expected or set(gaps.files) != set(doc["survey"]):
            raise ValueError("Missing or extra survey maps")
        for cube, row in doc["survey"].items():
            trace = doc["gaps"][cube]
            if any(trace["disagreements"].values()):
                raise ValueError(f"Unexplained Balmer gap in {cube}")
            for images, zones in ((counts, row["negative_counts"]), (gaps, trace["error_gaps"])):
                if cube not in images:
                    continue
                a = images[cube]
                if (list(a.shape) != row["shape"] or a.dtype != np.uint8 or np.any(a > 2)
                        or (a > 0).sum() != row["footprint"]["pixels"]
                        or (a == 2).sum() != zones["grid"]["different"]["pixels"]):
                    raise ValueError(f"Inconsistent survey map {cube}")
    with np.load(directory / ARRAYS["paired"], allow_pickle=False) as maps:
        for tag, item in doc["paired"].items():
            check_families(item)
            zones = {key.split("/")[1]: maps[key] for key in maps.files
                     if key.startswith(tag + "/") and key.count("/") == 1}
            for group, record in item["families"].items():
                name = tag + "/" + group + "/"
                union, signed, changed = (maps[name + k] for k in ("union", "signed", "changed"))
                if (union.dtype != bool or changed.dtype != bool or signed.shape != union.shape
                        or changed.sum() != record["representative_pixels"] or np.any(changed & ~union)
                        or np.any(np.isfinite(signed) & (signed != 0) & ~changed)
                        or union.sum() != record["zones"]["grid"]["different"]["pixels"]):
                    raise ValueError(f"Unexpected residual map {name}")
                for k, mask in zones.items():
                    zone = record["zones"][k]
                    if (mask.dtype != bool or mask.shape != union.shape or mask.sum() != zone["pixels"]
                            or (mask & union).sum() != zone["different"]["pixels"]):
                        raise ValueError(f"Check {name} {k}")


def balmer_map(doc, masks):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    names = sorted(masks.files)
    nrows = (len(names) + 4) // 5
    fig, axes = plt.subplots(nrows, 5, figsize=(14, 2.36 * nrows + 2), squeeze=False,
                             facecolor=distribution_maps.PAPER)
    fig.subplots_adjust(top=.911, bottom=.036, left=.035, right=.965, wspace=.1, hspace=.25)
    fig.text(.042, .966, "Inherited 7000 Å    /    Balmer error coverage", size=21, weight="bold",
             color=distribution_maps.INK)
    fig.text(.042, .944, "Purple shows missing corrected Hα and Hβ errors. Grey shows the remaining footprint. "
             "Labels give affected pixels and spatial bins.", size=11, color=distribution_maps.MUTED)
    for i, ax in enumerate(axes.flat):
        ax.set_axis_off()
        if i < len(names):
            name = names[i]
            counts = doc["gaps"][name]["error_gaps"]["grid"]["different"]
            ax.imshow(masks[name], origin="lower", interpolation="nearest", vmin=0, vmax=2,
                      cmap=ListedColormap(("#f9faf9", "#c7d1d8", "#55398d")))
            ax.set_title(f"{name}    {counts['pixels']:,} / {counts['bins']:,}",
                         fontsize=10, weight="bold", color=distribution_maps.INK)
    fig.text(.042, .016, "Each panel spans its own grid. Selection masks and original data are unchanged.",
             size=10, color=distribution_maps.MUTED)
    return fig


def verify(directory):
    check_receipt(directory, PRODUCTS)
    doc = json.loads((directory / "report.json").read_text())
    verify_counts(doc, directory)
    for name, rows in TABLES.items():
        if (directory / name).read_text() != csv_text(rows(doc)):
            raise ValueError(f"Inconsistent {name}")
    if (directory / "summary.md").read_text() != summary(doc):
        raise ValueError("Inconsistent summary")
    return doc


def assemble(root, folder, target):
    import matplotlib.pyplot as plt

    target = run_matrix.check_destination(root, CHECKOUT.parent, target)
    doc = read_stages(root, folder)
    target.mkdir(mode=0o700, exist_ok=False)
    for lane, name in ARRAYS.items():
        copyfile(folder / lane / "images.npz", target / name)
    verify_counts(doc, target)
    write_json(target / "report.json", doc)
    for name, rows in TABLES.items():
        (target / name).write_text(csv_text(rows(doc)))
    (target / "summary.md").write_text(summary(doc))
    fig = overview(doc)
    fig.savefig(target / "overview.png", dpi=180)
    plt.close(fig)
    with (np.load(target / ARRAYS["paired"], allow_pickle=False) as maps,
          np.load(target / ARRAYS["survey"], allow_pickle=False) as counts,
          np.load(target / ARRAYS["gaps"], allow_pickle=False) as gaps):
        # Embed TrueType glyphs so Hα and Hβ remain searchable in the PDF.
        with matplotlib.rc_context({"pdf.fonttype": 42}):
            distribution_maps.render(target, doc, maps, counts)
        fig = balmer_map(doc, gaps)
        fig.savefig(target / "balmer-gaps.png", dpi=180)
        plt.close(fig)
    (target / "SHA256SUMS").write_text(outputs(target, PRODUCTS))
    return verify(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        doc = verify(checked_directory(args.verify))
    elif not args.workspace:
        parser.error("--output requires --workspace")
    else:
        root = checked_directory(args.workspace)
        target = run_matrix.check_destination(root, CHECKOUT.parent, args.output)
        with TemporaryDirectory(prefix="spatial-") as scratch:
            folder = Path(scratch)
            stage(root, folder / "paired", "paired")
            stage(root, folder / "survey", "survey")
            distribution_gaps.audit(Snapshot(root), folder / "gaps")
            doc = assemble(root, folder, target)
    print(summary(doc))


if __name__ == "__main__":
    main()
