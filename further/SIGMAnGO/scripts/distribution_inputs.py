"""Inputs and resumable local statistics for the P7.3 snapshot."""

from datetime import datetime, timezone
import json
from pathlib import Path
import platform

from astropy import __version__ as astropy_version
import numpy as np

from sigmango.io.inputs import CHECKOUT, require_file
from sigmango.io.provenance import digest

from . import check_cases, run_matrix
from .matrix_inputs import Files

CASES = "P72-cases-20261215-v1"
RECEIPT = "ce69bb76b29d08ec92d032711e540834b97681b65a8f7239ba13ae5986e3a13f"


class Snapshot:
    def __init__(self, root):
        self.root = root
        self.files = Files()
        self.paths = {}
        work = root / "work"
        for folder, sha in ((work / check_cases.MATRIX, check_cases.PARENT), (work / CASES, RECEIPT)):
            if self.files.sha(folder / "SHA256SUMS") != sha:
                raise ValueError("Unreviewed parent receipt")
        matrix = run_matrix.verify(work / check_cases.MATRIX)
        self.cases = check_cases.verify(work / CASES)
        if matrix["workspace"] != str(root) or self.cases["workspace"] != str(root):
            raise ValueError("Different workspace")
        self.rows = {tuple(row[k] for k in run_matrix.KEY): row for row in matrix["rows"]}
        self.paths.update(matrix["files"])
        for name, sha in self.cases["files"].items():
            if self.paths.setdefault(name, sha) != sha:
                raise ValueError(f"Different source {name}")
        for name in self.paths:
            path = Path(name)
            if path.is_relative_to(CHECKOUT) and path.suffix in (".py", ".yaml", ".csv"):
                self.check(path)

    def check(self, path, sha=None):
        path = Path(path)
        recorded = self.paths.get(str(path), sha)
        if (sha and recorded != sha) or self.files.sha(path) != recorded:
            raise ValueError(f"Different source {path}")
        return path


def outputs(folder, names):
    return "".join(f"{digest(require_file(folder / name))}  {name}\n" for name in names)


def check_receipt(folder, names):
    if outputs(folder, names) != require_file(folder / "SHA256SUMS").read_text():
        raise ValueError(f"Invalid report receipt {folder}")


def write_json(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def stage(root, folder, lane):
    if folder.exists():
        raise FileExistsError(folder)
    snapshot = Snapshot(root)
    for name in ("spatial_metrics", "distribution_inputs", "distribution_maps", "distribution_survey"):
        snapshot.files.sha(CHECKOUT / "scripts" / (name + ".py"))
    if lane == "survey":
        from .distribution_survey import survey_profiles
        previous = snapshot.cases["inherited"]["ew_counts"]
        if len(previous) != snapshot.cases["survey"]["cubes"]:
            raise ValueError("Incomplete survey roster")
        rows, images = survey_profiles(snapshot.rows, previous, snapshot.check)
    elif lane == "paired":
        from .distribution_reference import reference_profiles
        snapshot.files.sha(CHECKOUT / "scripts/distribution_reference.py")
        rows, images = reference_profiles(snapshot)
    else:
        raise ValueError("Unknown evidence origin")
    receipt = dict(profile="P7-SPATIAL-1", lane=lane, parent=RECEIPT, workspace=str(root),
                   python=platform.python_version(), astropy=astropy_version, numpy=np.__version__,
                   created_utc=datetime.now(timezone.utc).isoformat(), files=snapshot.files.finish(), rows=rows)
    folder.mkdir(mode=0o700, exist_ok=False)
    write_json(folder / "metrics.json", receipt)
    with (folder / "images.npz").open("xb") as stream:
        np.savez_compressed(stream, **images)
    (folder / "SHA256SUMS").write_text(outputs(folder, ("metrics.json", "images.npz")))
    check_receipt(folder, ("metrics.json", "images.npz"))
    print(f"{lane}    {len(rows)} entries    {len(images)} diagnostic arrays", flush=True)
