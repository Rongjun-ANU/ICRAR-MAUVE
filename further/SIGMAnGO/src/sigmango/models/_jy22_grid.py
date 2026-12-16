"""Read the pinned Peng surface and interpolate it on the MAUVE JY22 axes."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np
from astropy.io import fits

from ..io.inputs import CHECKOUT, JY22_GRID


GRID_PATH = CHECKOUT / JY22_GRID
GRID_SHA256 = "d7a219b60c9a1ea8b29339988c84b1832028b28b3c417d1c3c58b420831eb38a"
COLUMNS = ("log_N2_NII6584_Halpha", "log_S2_SII6717_6731_Halpha", "log_R3_OIII5007_Hbeta")
SOLAR_OH = 8.69
U_RANGE = (-4., -.5)
SHAPE = (200, 200)


@dataclass(frozen=True)
class Grid:
    oh_pre: np.ndarray
    log_u: np.ndarray
    ratios: np.ndarray

    def __post_init__(self):
        for axis in (self.oh_pre, self.log_u):
            if (axis.ndim != 1 or axis.size < 2 or not np.isfinite(axis).all()
                    or not np.all(np.diff(axis) > 0)):
                raise ValueError("Invalid JY22 inference axis")
        if self.ratios.shape != (self.oh_pre.size, self.log_u.size, 3) or not np.isfinite(self.ratios).all():
            raise ValueError("Invalid JY22 model ratios")
        for array in (self.oh_pre, self.log_u, self.ratios):
            array.flags.writeable = False


def _source(rows):
    required = {"grid_kind", "log_Z_Zsun", "log_U", *COLUMNS}
    if not required.issubset(rows.dtype.names or ()):
        raise ValueError("Missing JY22 grid column")
    kinds = np.char.lower(np.char.strip(rows["grid_kind"].astype(str)))
    if not (kinds == "interpolated").all():
        raise ValueError("Expected only interpolated JY22 rows")
    z, u = (np.asarray(rows[name], dtype=np.float64) for name in ("log_Z_Zsun", "log_U"))
    values = np.column_stack([rows[name] for name in COLUMNS]).astype(np.float64)
    if not all(np.isfinite(a).all() for a in (z, u, values)):
        raise ValueError("Non-finite source grid")
    zs, zi = np.unique(z, return_inverse=True)
    us, ui = np.unique(u, return_inverse=True)
    if ((zs.size, us.size) != (40, 40) or (us[0], us[-1]) != (-4., 1.)
            or len(rows) != zs.size*us.size or np.unique(zi*us.size + ui).size != len(rows)):
        raise ValueError("Incomplete or duplicate JY22 grid coordinates")
    surface = np.empty((zs.size, us.size, 3))
    surface[zi, ui] = values
    return zs, us, surface


def load_grid(path=GRID_PATH):
    """Verify exactly the bytes we read. Retain the source row above log U = −0.5."""
    from scipy.interpolate import RegularGridInterpolator

    payload = Path(path).read_bytes()
    if sha256(payload).hexdigest() != GRID_SHA256:
        raise ValueError("Unexpected JY22 grid checksum")
    with fits.open(BytesIO(payload), memmap=False) as hdus:
        if len(hdus) < 2 or not isinstance(hdus[1], fits.BinTableHDU):
            raise ValueError("Expected a JY22 binary table in extension 1")
        z, u, source = _source(hdus[1].data)
    target_z = np.linspace(z[0], z[-1], SHAPE[0])
    target_u = np.linspace(*U_RANGE, SHAPE[1])
    points = np.stack(np.meshgrid(target_z, target_u, indexing="ij"), axis=-1)
    ratios = np.empty((*SHAPE, len(COLUMNS)))
    for k in range(len(COLUMNS)):
        interpolate = RegularGridInterpolator((z, u), source[..., k], method="linear", bounds_error=True)
        ratios[..., k] = interpolate(points)
    return Grid(target_z + SOLAR_OH, target_u, ratios)
