"""Explicit numerical settings for the private MAUVE builds."""

from dataclasses import dataclass
from math import isfinite
from numbers import Real
from pathlib import Path


def _finite(x):
    return isinstance(x, Real) and not isinstance(x, bool) and isfinite(x)


def _check_inclination(angle):
    if angle is not None and not (_finite(angle) and 0 <= angle <= 90):
        raise ValueError("Expected an inclination between 0 and 90 degrees")


def _check_geometry(distance, angle, q0):
    if not _finite(distance) or distance <= 0 or not _finite(q0) or not 0 < q0 <= 1:
        raise ValueError("Invalid distance or intrinsic thickness")
    _check_inclination(angle)


@dataclass(frozen=True)
class StellarSettings:
    distance_mpc: float = 16.5
    inclination_deg: float | None = None
    q0: float = .2
    row_block_size: int = 16
    filter: str = "bessell-R"
    effective_um: float = .64
    solar_mag_ab: float = 4.61
    law: str = "Calzetti"
    rv: float = 4.05
    imf: str = "Chabrier"
    weights: str = "light_norm_to_r"

    def __post_init__(self):
        _check_geometry(self.distance_mpc, self.inclination_deg, self.q0)
        if type(self.row_block_size) is not int or self.row_block_size <= 0:
            raise ValueError("Invalid photometry block size")
        if ((self.filter, self.effective_um, self.solar_mag_ab, self.law, self.rv, self.imf, self.weights)
                != ("bessell-R", .64, 4.61, "Calzetti", 4.05, "Chabrier", "light_norm_to_r")):
            raise ValueError("Unsupported stellar calibration")


@dataclass(frozen=True)
class GasSettings:
    distance_mpc: float = 16.5
    inclination_deg: float | None = None
    cut: float = 3.
    noise: float = 20.
    law: str = "Calzetti"
    rv: float = 4.05
    intrinsic: float = 2.86
    q0: float = .2
    imf: str = "Chabrier"
    sfr_coefficient: float = 5.3e-42 * (.63 / .67)

    def __post_init__(self):
        _check_geometry(self.distance_mpc, self.inclination_deg, self.q0)
        for name in ("cut", "noise", "rv", "intrinsic", "sfr_coefficient"):
            value = getattr(self, name)
            if not _finite(value) or value <= 0:
                raise ValueError(f"Expected a positive finite {name}")
        if self.law != "Calzetti" or self.imf != "Chabrier":
            raise ValueError("Unsupported geometry, dust law or IMF")


def read_inclination(path, cube):
    """Absent exact match means projected area, including a combined cube."""
    matches = []
    for line in Path(path).read_text().splitlines():
        row = line.partition("#")[0].split()
        if row and row[0].upper() == cube.upper():
            if len(row) != 2:
                raise ValueError(f"Malformed inclination for {cube}")
            matches.append(float(row[1]))
    if len(matches) > 1:
        raise ValueError(f"Ambiguous inclination for {cube}")
    if not matches:
        return None
    _check_inclination(matches[0])
    return matches[0]
