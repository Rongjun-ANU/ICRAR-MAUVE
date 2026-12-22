"""MAUVE v3tk v7.6.8 run identities. A cube can contain two galaxies."""

from dataclasses import dataclass
import re


NGIST_VERSION = "7.6.8"
BRANCHES = {"8900": f"v3tk_v{NGIST_VERSION}", "7000": f"v3tk_v{NGIST_VERSION}_7000"}
SFH_DEGREES = {("8900", "regular"): 23, ("7000", "regular"): 12, ("7000", "SFH16"): 16}
PHANGS_NATIVE = {"NGC4254", "NGC4321", "NGC4535"}

# Exact suffixes, with case variants and optional gzip compression.
MAP_NAMES = {
    "spatial_binning": ("spatial_binning_maps",),
    "sfh_maps": ("sfh_maps",),
    "sfh_weights": ("sfh_weights", "sfh-weights"),
    "sfh_weights_mc": ("sfh_weights_mc", "sfh-weights_mc"),
    "gas_bin": ("gas_bin_maps", "bin_maps"),
    "mask": ("mask",),
    "continuum": ("cont_cube", "CONTcube"),
}


def check_name(value: str) -> str:
    """One non-hidden path component, suitable for a keyword or a build ID."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ValueError(f"Invalid path component {value!r}")
    return value


@dataclass(frozen=True)
class Run:
    cube: str
    band: str
    variant: str = "regular"
    keyword: str = ""

    def __post_init__(self):
        if not re.fullmatch(r"(?:IC|NGC)[0-9]+(?:_[0-9]+)?", self.cube):
            raise ValueError(f"Expected a MAUVE cube ID, got {self.cube!r}")
        if (self.band, self.variant) not in SFH_DEGREES:
            raise ValueError(f"Unsupported MAUVE run {self.band} {self.variant}")
        if self.keyword and check_name(self.keyword).upper().split("_")[0] == "SFH16":
            raise ValueError("Select SFH16 as a fit variant")

    @property
    def branch(self) -> str:
        return BRANCHES[self.band]

    @property
    def product_branch(self) -> str:
        return self.branch + "_SIGMAnGO"

    @property
    def folder(self) -> str:
        return self.cube + ("_SFH16" if self.variant == "SFH16" else "")

    @property
    def run_id(self) -> str:
        return self.folder + ("_" + self.keyword if self.keyword else "")

    @property
    def binning_run(self) -> "Run":
        """The refit inherits the ordinary, untagged 7000 spatial bins."""
        return self if self.variant == "regular" else Run(self.cube, self.band)
