"""Read-only discovery and FITS checks for the local run matrix."""

from collections import defaultdict
import csv
from functools import lru_cache
import json
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.utils.exceptions import AstropyWarning
import yaml

from sigmango import Layout, Run, plan_run
from sigmango.coverage import LineCoverage
from sigmango.io.development import PROFILE as ARCHIVE
from sigmango.io.fresh import PROFILE as FRESH
from sigmango.io.inputs import CHECKOUT, choose_fits, read_config, require_file
from sigmango.io.provenance import digest
from sigmango.io.schema import load_schema
from sigmango.stellar.templates import manifest as template_manifest
from sigmango.surveys.mauve import BRANCHES, SFH_DEGREES, check_name
from sigmango.workflow import dependencies

from .catalogue_schema import PAIR

SUFFIX = dict(stellar="spatial_binning_maps_further", gas="gas_bin_maps_further",
              ewha="proxy_EW_maps_further")
ERRORS = (OSError, ValueError, KeyError, IndexError, TypeError, EOFError, yaml.YAMLError,
          AstropyWarning, fits.verify.VerifyError)
P4 = "P4-IC3392-20261214-v1"
P5B = "P5B-IC3392-20261214-v1"
P525 = "P525-IC3392-20261215-v1"


def label(run):
    return run.band if run.variant == "regular" else run.band + "_" + run.variant


def combinations(cubes):
    for cube in sorted(cubes):
        for band, variant in sorted(SFH_DEGREES):
            run = Run(cube, band, variant)
            for module in dependencies(run, None):
                yield run, module


def discover(roots, roster):
    """Union of roster, survey, references and native folders, including partial cubes."""
    seen = defaultdict(list)
    exclusions = []
    for name in roster:
        cube = PAIR["cube"] if name in PAIR["members"] else name
        seen[Run(cube, "7000").cube].append("roster/" + name)
    for origin, root in roots.items():
        for band, branch in BRANCHES.items():
            for folder in sorted((root / branch).glob("[!.]*")):
                if not folder.is_dir() or folder.name.endswith("_logs"):
                    continue
                cube = folder.name.removesuffix("_SFH16")
                try:
                    if cube in PAIR["members"]:
                        raise ValueError("Use the shared pair cube for maps")
                    run = Run(cube, band, "regular" if cube == folder.name else "SFH16")
                except ValueError as error:
                    exclusions.append(dict(folder=str(folder), reason=str(error)))
                    continue
                seen[run.cube].append(f"{origin}/{branch}/{folder.name}")
    return dict(seen), exclusions


class Files:
    """Hash each unique input once and reject changes during the scan."""

    def __init__(self):
        self.hashes = {}
        self.before = {}

    @staticmethod
    def identity(path):
        s = require_file(path).stat()
        return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns

    def sha(self, path):
        if path not in self.hashes:
            self.before[path] = self.identity(path)
            self.hashes[path] = digest(path)
        return self.hashes[path]

    def finish(self):
        for path, previous in self.before.items():
            if self.identity(path) != previous:
                raise ValueError(f"File changed during validation {path}")
        return {str(p): sha for p, sha in self.hashes.items()}


def scan_builds(work, files):
    """Only completed spatial profiles are candidates. Keep source records out of the index."""
    base = work / "builds"
    candidates = defaultdict(list)
    omitted = defaultdict(list)
    for path in sorted([*base.glob("[!.]*/manifest.json"),
                        *base.glob("[!.]*/[!.]*_SIGMAnGO/[!.]*/manifest.json")]):
        name = str(path.relative_to(base))
        try:
            files.sha(path)
            doc = json.loads(path.read_text())
            profile = doc.get("profile")
            if profile not in (FRESH, ARCHIVE):
                omitted["source record" if doc.get("origin", "").startswith("inherited")
                        else str(profile or "unrecognised")].append(name)
                continue
            build = check_name(path.relative_to(base).parts[0])
            provenance = doc["provenance"]
            if doc["status"] != "complete" or provenance["build"] != build or not doc["products"]:
                raise ValueError("Incomplete or wrong build ID")
            entries = []
            for field, product in doc["products"].items():
                if profile == FRESH:
                    run, module = Run(**provenance["run"]), field
                    location = base / build / run.product_branch / run.folder
                    expected = f"{run.run_id}_{module}.fits"
                else:
                    fit, module = field.split(".")
                    band, _, variant = fit.partition("_")
                    run = Run(provenance["cube"], band, variant or "regular")
                    location = base / build
                    expected = f"{run.product_branch}/{run.folder}/{run.run_id}_{module}.fits"
                if (run.keyword or run.cube in PAIR["members"] or module not in dependencies(run, None)
                        or path.parent != location or product["path"] != expected):
                    raise ValueError(f"Wrong identity or unsupported variant for {field}")
                entries.append((run, module, profile))
            for key in entries:
                candidates[key].append(build)
        except ERRORS as error:
            omitted[f"invalid manifest {error}"].append(name)
    return candidates, dict(omitted)


def select_build(run, module, profile, candidates):
    """Pin reviewed IC3392 builds. Never fall back to a superseded calculation."""
    if run.cube == "IC3392":
        preferred = P4 if profile == ARCHIVE else P5B if module == "stellar" else P525
        if preferred in candidates:
            return preferred
        if candidates:
            raise ValueError(f"Reviewed {preferred} absent, only other builds available")
    if len(candidates) > 1:
        raise ValueError("Multiple builds without a reviewed selection")
    return next(iter(candidates), None)


@lru_cache(maxsize=1)
def contract():
    order = defaultdict(list)
    with (CHECKOUT / "schemas/legacy_hdus.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            names = order[row["run"], row["product"]]
            if int(row["index"]) != len(names):
                raise ValueError("Non-contiguous legacy HDU index")
            names.append(row["extname"].upper() or "PRIMARY")
    return load_schema(), order


def legacy_headers(path, run, module):
    """Check the recorded legacy layout, including EW's named primary. No array rewrite."""
    schema, order = contract()
    key = label(run), module
    expected = schema.layouts[key]
    with warnings.catch_warnings(), fits.open(path, mode="denywrite", do_not_scale_image_data=True) as hdus:
        warnings.filterwarnings("error", message=".*truncated.*", category=AstropyWarning)
        hdus.verify("exception")
        names = [h.name.upper() for h in hdus]
        if names != order[key]:
            index = next((i for i, (a, b) in enumerate(zip(names, order[key])) if a != b),
                         min(len(names), len(order[key])))
            raise ValueError(f"HDU order or names differ at index {index}")
        shape = hdus[1].shape
        for h, name in zip(hdus, names, strict=True):
            spec = expected[name]
            if (not h.is_image or h.ver != 1 or h.shape != (() if spec.scale == "header" else shape)
                    or len(shape) != 2 or min(shape) <= 0
                    or fits.BITPIX2DTYPE[h.header["BITPIX"]] != spec.dtype
                    or h.header.get("BUNIT", "") != spec.unit
                    or any(k in h.header for k in ("BSCALE", "BZERO", "BLANK"))):
                raise ValueError(f"Incompatible type, unit, version or shape at {name}")
        if hdus[0].header.get("GALAXY", run.cube) != run.cube:
            raise ValueError("Wrong GALAXY")
        if not str(path).lower().endswith(".gz"):
            info = hdus[-1].fileinfo()
            if info["datLoc"] + info["datSpan"] > path.stat().st_size:
                raise ValueError("Truncated FITS payload")
    return dict(hdus=len(names), shape=list(shape))


def spectral(path, config, owner, files):
    """Infer support only from the selected limits and actual two-dimensional line HDUs."""
    cfg, sha = read_config(config, owner, ("GAS",))
    if files.sha(config) != sha:
        raise ValueError("CONFIG changed during scan")
    coverage = LineCoverage.from_fits(path, cfg)
    coverage.require_bpt()
    return dict(config=str(config), config_variant=owner.variant, **coverage.describe())


def inherited(run, module, roots, files):
    copies, issues = {}, {}
    for source, root in roots.items():
        folder = root / run.branch / run.folder
        try:
            path = choose_fits(folder, run.run_id, (SUFFIX[module],))
            copies[source] = dict(path=str(path), sha256=files.sha(path))
        except FileNotFoundError:
            continue
        except ERRORS as error:
            issues[source] = str(error)
    if len({item["sha256"] for item in copies.values()}) > 1:
        issues["identity"] = "Survey and reference have different hashes"
    return copies, issues


def native_inputs(root, survey, run, module):
    """Try each coherent input tree independently. Never substitute a further map."""
    plans = {}
    for name, ngist in (("workspace", root / "ngist"), ("survey", survey)):
        layout = Layout.from_parents(run, ngist=ngist, products=root/"products", resources=CHECKOUT,
                                     cubes=root/"cubes/v3tk", work=root/"work")
        plan = plan_run(layout, "matrix-input-check", [module])
        issues = {k: v for k, v in plan.issues.items() if k in plan.modules[module]}
        # The planner cannot choose an LSF or template library without the stellar CONFIG.
        # Distinguish those unresolved roles from files it actually looked for.
        unavailable = set(plan.modules[module]) - plan.inputs.keys()
        absent = sorted(role for role, reason in issues.items()
                        if reason.startswith(("[Errno 2]", "Missing ")))
        plans[name] = dict(paths={k: str(p) for k, p in plan.inputs.items()}, missing=absent,
                           unresolved=sorted(unavailable - issues.keys()), invalid=sorted(issues.keys() - set(absent)),
                           issues=issues, notes=plan.notes, config_hashes=plan.config_hashes)
    return plans


def validate_inputs(plan, manifest, files):
    for role, name in plan["paths"].items():
        path = Path(name)
        expected = manifest["provenance"]["inputs"][role]
        if role == "templates":
            actual = template_manifest(path)
        else:
            actual = dict(name=path.name, sha256=files.sha(path))
        if expected != actual:
            raise ValueError(f"Changed or substituted input {role}")
