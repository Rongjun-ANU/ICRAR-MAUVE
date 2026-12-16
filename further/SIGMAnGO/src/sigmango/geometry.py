"""Spatial alignment on the native nGIST grid, without resampling."""

from astropy import units as u
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
import numpy as np


def pixel_geometry(header, settings):
    """Projected pixel area and the common MAUVE b/a surface-density correction."""
    scales = (proj_plane_pixel_scales(WCS(header).celestial) * u.deg).to(u.arcsec)
    if scales.shape != (2,) or not np.all(np.isfinite(scales.value) & (scales.value > 0)):
        raise ValueError("Invalid celestial pixel scale")
    lengths = scales.to_value(u.rad) * (settings.distance_mpc * u.Mpc)
    area = (lengths[0] * lengths[1]).to_value(u.kpc**2)
    factor = 1.
    if settings.inclination_deg is not None:
        cos_i = np.cos(np.deg2rad(settings.inclination_deg))
        factor = np.abs(np.sqrt((1 - settings.q0**2) * cos_i**2 + settings.q0**2))
    return dict(area_kpc2=float(area), inclination_factor=float(factor))


def check_grid(header, grid):
    """Require the same celestial axes, transform and frame on the overlap."""
    def transform(h):
        try:
            sky = WCS(h).celestial
            if not sky.has_celestial or sky.pixel_n_dim != 2:
                raise ValueError("Missing celestial WCS")
            result = sky.to_header(relax=True)
        except (ValueError, TypeError, RuntimeError) as exc:
            raise ValueError("Invalid celestial WCS") from exc
        # Uncertainties and descriptive labels do not change coordinates.
        for card in ("CSYER1", "CSYER2", "CRDER1", "CRDER2", "WCSNAME", "CNAME1", "CNAME2"):
            result.pop(card, None)
        # FITS can express the same linear transform with CD or CDELT and PC.
        for card in ("CDELT1", "CDELT2", "PC1_1", "PC1_2", "PC2_1", "PC2_2"):
            result.pop(card, None)
        return dict(result), sky.pixel_scale_matrix
    source, a = transform(header)
    target, b = transform(grid)
    if source != target or not np.allclose(a, b, rtol=1e-13, atol=0):
        raise ValueError("Different celestial transforms or frames")


def align_image(data, header, shape, grid, *, allow_edge=False):
    """Pad a missing last row or column only with explicit permission. Never truncate."""
    check_grid(header, grid)
    image = np.asarray(data)
    if image.ndim != 2 or len(shape) != 2:
        raise ValueError("Expected two-dimensional spatial maps")
    if image.shape == tuple(shape):
        return image
    if not allow_edge or any(a - b not in (0, 1) for a, b in zip(shape, image.shape)):
        raise ValueError(f"Cannot align {image.shape} to {shape} without a crop or shift")
    padded = np.full(shape, np.nan, dtype=np.result_type(image.dtype, float))
    padded[:image.shape[0], :image.shape[1]] = image
    return padded
