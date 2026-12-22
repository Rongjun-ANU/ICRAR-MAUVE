"""Local MAUVE input discovery. Planning never creates a directory."""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import stat

from astropy.io import fits
import yaml

from sigmango.surveys.mauve import BRANCHES, MAP_NAMES, PHANGS_NATIVE, SFH_DEGREES, Run, check_name


PACKAGE = Path(__file__).resolve().parents[1]
# Protect the source checkout in development and the installed package in a wheel.
CHECKOUT = PACKAGE.parent.parent if PACKAGE.parent.name == "src" else PACKAGE
JY22_GRID = "Peng2026/photoionization_models/photoionization_grid_interpolated.fits"
SII_LOOKUP = "pyneb_sii_6716_6731_density_lookup_te8000_13000_step1000_ne20_100000_n4096.npz"


def checked_path(path: Path) -> Path:
    """Reject redirects, even for a missing leaf underneath a symlink."""
    path = Path(path).expanduser().absolute()
    if ".." in path.parts or path.resolve() != path or path.is_symlink():
        raise ValueError(f"Unsafe linked or escaping path {path}")
    return path


def checked_directory(path: Path) -> Path:
    """Check the nearest existing ancestor without creating output parents."""
    path = checked_path(path)
    parent = path
    while not parent.exists() and parent != parent.parent:
        parent = parent.parent
    if not parent.is_dir():
        raise ValueError(f"Expected a directory at {parent}")
    return path


def overlaps(a: Path, b: Path) -> bool:
    # The development filesystems are case insensitive. Be conservative on Linux.
    a, b = Path(str(a).casefold()), Path(str(b).casefold())
    return a.is_relative_to(b) or b.is_relative_to(a)


@dataclass(frozen=True)
class Layout:
    """ngist and release are concrete run roots and can share a parent."""

    run: Run
    ngist: Path
    cubes: Path
    resources: Path
    release: Path
    work: Path

    def __post_init__(self):
        for key in ("ngist", "cubes", "resources", "release", "work"):
            object.__setattr__(self, key, checked_directory(getattr(self, key)))
        if self.ngist.name != self.run.branch or self.release.name != self.run.product_branch:
            raise ValueError("The run and directory names disagree")
        upstream = [self.ngist.parent / branch for branch in BRANCHES.values()]
        for output in (self.release, self.work):
            for source in (*upstream, self.cubes, self.resources, CHECKOUT):
                if overlaps(output, source):
                    raise ValueError(f"Output {output} overlaps protected path {source}")
        if overlaps(self.work, self.release):
            raise ValueError("Keep private builds outside the release tree")

    @classmethod
    def from_parents(cls, run: Run, *, ngist, products, cubes, resources, work):
        return cls(run, Path(ngist) / run.branch, cubes, resources,
                   Path(products) / run.product_branch, work)

    @classmethod
    def from_workspace(cls, run: Run, root: Path, resources: Path = CHECKOUT):
        root = Path(root).expanduser().resolve()
        return cls.from_parents(run, ngist=root / "ngist", products=root / "products",
                                cubes=root / "cubes/v3tk", resources=resources, work=root / "work")

    @property
    def release_dir(self) -> Path:
        return checked_directory(self.release / self.run.folder)

    def build_dir(self, build: str) -> Path:
        return checked_directory(self.work / "builds" / check_name(build)
                                 / self.run.product_branch / self.run.folder)


def require_file(path: Path) -> Path:
    checked_path(path)
    info = path.stat()
    if not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError(f"empty or non-regular input {path}")
    return path


def choose_fits(directory: Path, prefix: str, suffixes: tuple[str, ...]) -> Path:
    """Match a complete RUN_ID. Never silently pick one of two copies."""
    names = {s.lower() + ext for s in suffixes for ext in (".fits", ".fits.gz")}
    start = prefix + "_"
    candidates = sorted(p for p in checked_path(directory).iterdir()
                        if p.name.startswith(start) and p.name[len(start):].lower() in names)
    if not candidates:
        raise FileNotFoundError(f"Missing {directory / start}{suffixes[0]}.fits[.gz]")
    if len(candidates) > 1:
        raise ValueError(f"ambiguous input in {directory}: " + ", ".join(p.name for p in candidates))
    return require_file(candidates[0])


def observed_cube(layout: Layout, notes: list[str]) -> Path:
    cube = layout.run.cube
    if cube not in PHANGS_NATIVE:
        return choose_fits(layout.cubes, cube, ("DATACUBE_FINAL_WCS_Pall_mad_red_v3tk",))
    # The fixed PHANGS cube is an intentional preference, distinct from
    # duplicated storage formats of the same input.
    native = "PHANGS_DATACUBE_native"
    try:
        fixed = choose_fits(layout.cubes, cube, (native + "_fixed",))
    except FileNotFoundError:
        return choose_fits(layout.cubes, cube, (native,))
    for path in sorted(layout.cubes.iterdir()):
        if path.name in (f"{cube}_{native}.fits", f"{cube}_{native}.fits.gz"):
            notes.append(f"Preferred fixed cube {fixed.name} over {path.name}")
    return fixed


class ConfigLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep)
        if len(mapping) != len(node.value):
            raise ValueError("Repeated CONFIG mapping key")
        return mapping


def read_config(path: Path, run: Run, sections: tuple[str, ...] = ()) -> tuple[dict, str]:
    """Bind the selected fit to the exact local CONFIG and its content digest."""
    raw = require_file(path).read_bytes()
    config = yaml.load(raw, Loader=ConfigLoader)
    general, sfh = config["GENERAL"], config["SFH"]
    expected = {"GENERAL.RUN_ID": (general["RUN_ID"], run.run_id),
                "SFH.LMAX": (sfh["LMAX"], int(run.band)),
                "SFH.MDEG": (sfh["MDEG"], SFH_DEGREES[run.band, run.variant])}
    for section in sections:
        if section in config:
            expected[f"{section}.LMAX"] = (config[section]["LMAX"], int(run.band))
    if "OUTPUT" in general:
        # Archived CONFIGs contain machine-specific absolute paths. Compare
        # their run and cube labels only. Never follow them to load a file.
        expected["GENERAL.OUTPUT"] = (Path(general["OUTPUT"]).parts[-2:], (run.branch, run.folder))
    for key, (actual, wanted) in expected.items():
        if actual != wanted:
            raise ValueError(f"{path} {key} is {actual!r}, expected {wanted!r}")
    return config, sha256(raw).hexdigest()


def check_weights(path: Path, sfh: dict):
    """The archive stores the population fit metadata in the primary header."""
    header = fits.getheader(path, 0)
    check_fit_header(header, sfh, path)


def check_fit_header(header, sfh, path):
    for key in ("LMIN", "LMAX", "MDEG", "METHOD", "NORM_TEMP", "TEMPLATE_SET",
                "LIBRARY", "LSF_TEMP", "SPEC_EMICLEAN", "REGUL", "FIXED", "SPEC_MASK", "MC_PPXF"):
        if key in ("REGUL", "FIXED", "SPEC_MASK", "MC_PPXF") and key not in sfh and key not in header:
            continue
        actual, wanted = header[key], sfh[key]
        if key == "LIBRARY":
            actual, wanted = str(actual).rstrip("/"), str(wanted).rstrip("/")
        if header.count(key) != 1 or actual != wanted:
            raise ValueError(f"{path} {key} disagrees with CONFIG or occurs more than once")


def resource_names(config: dict) -> dict[str, str]:
    """Allow only filenames and the library directory under the resource root."""
    general, sfh = config["GENERAL"], config["SFH"]
    return {"lsf_data": check_name(general["LSF_DATA"]),
            "lsf_temp": check_name(sfh["LSF_TEMP"]),
            "templates": check_name(sfh["LIBRARY"].removesuffix("/"))}


def source_path(layout: Layout, role: str, resources: dict[str, str], notes: list[str]) -> Path:
    run = layout.run
    if role in MAP_NAMES:
        owner = run.binning_run if role == "spatial_binning" else run
        return choose_fits(layout.ngist / owner.folder, owner.run_id, MAP_NAMES[role])
    if role == "observed_cube":
        return observed_cube(layout, notes)
    if role == "run_log":
        return require_file(layout.ngist / run.folder / "LOGFILE")
    if role == "redshifts":
        alias = layout.resources / "new_redshifts"
        table = alias.with_suffix(".txt")
        if alias.exists() or alias.is_symlink():
            require_file(alias)
            if table.exists() and alias.read_bytes() != require_file(table).read_bytes():
                raise ValueError("Conflicting new_redshifts and new_redshifts.txt")
            return alias
        return require_file(table)
    path = checked_path(layout.resources / resources[role])
    if role == "templates":
        templates = sorted(path.glob("[!.]*.fits"))
        if not templates:
            raise ValueError(f"Missing stellar templates in {path}")
        for template in templates:
            require_file(template)
        return path
    return require_file(path)
