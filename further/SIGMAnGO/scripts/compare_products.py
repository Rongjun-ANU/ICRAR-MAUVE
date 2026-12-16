"""Exact comparisons in stored units. No tolerance is fitted from residuals."""

import numpy as np
from astropy.coordinates import angular_separation
from astropy.wcs import WCS

from sigmango.io.legacy import celestial, targets


def compare_image(reference, actual):
    """Compare shape, precision, special values, signed zero and every finite value."""
    a, b = np.asarray(reference), np.asarray(actual)
    if a.shape != b.shape or a.dtype.name != b.dtype.name:
        raise ValueError(f"Different shapes or precision {a.shape} {a.dtype} vs {b.shape} {b.dtype}")
    finite = np.isfinite(a)
    joint = finite & np.isfinite(b)
    changed = a != b
    if a.dtype.kind == "f":
        changed = (changed | (np.signbit(a) != np.signbit(b))) & ~(np.isnan(a) & np.isnan(b))
    different = int(changed.sum())
    error = np.abs(a[joint].astype("f8") - b[joint].astype("f8"))
    return dict(status="different" if different else "exact" if joint.any() else "no_coverage",
                different=different, first_yx=np.argwhere(changed)[0].tolist() if different else None,
                shape=list(a.shape), dtype=a.dtype.name, finite=int(finite.sum()),
                coverage_changes=int((changed & ~joint).sum()),
                max_abs=float(error.max()) if joint.any() else None,
                p95_abs=float(np.percentile(error, 95)) if joint.any() else None)


def sky_check(grid, actual, shape, bins=None):
    """Compare pixel coordinates including the sky reference and sampled bin edges."""
    ny, nx = shape
    reference = WCS(grid).celestial
    points = [(0, 0), (nx - 1, 0), (0, ny - 1), (nx - 1, ny - 1),
              ((nx - 1) / 2, (ny - 1) / 2), tuple(reference.wcs.crpix - 1)]
    if bins is not None:
        if bins.shape != shape:
            raise ValueError("Incorrect spatial bin shape")
        for axis in (0, 1):
            edges = np.argwhere(np.diff(np.where(bins >= 0, bins, -1), axis=axis) != 0)
            for y, x in edges[::max(1, len(edges) // 32)]:
                points.extend([(x, y), (x + (axis == 1), y + (axis == 0))])
    x, y = np.array(points).T
    a = reference.pixel_to_world(x, y)
    b = WCS(actual).celestial.pixel_to_world(x, y)
    # SkyCoord.separation can precess even an FK5 point compared with itself.
    # Require the same frame first and compare native longitudes and latitudes.
    if celestial(grid) != celestial(actual) or not a.is_equivalent_frame(b):
        raise ValueError("Changed celestial WCS")
    offset = angular_separation(a.spherical.lon, a.spherical.lat,
                                b.spherical.lon, b.spherical.lat).to_value("arcsec")
    if not np.all(offset == 0):
        raise ValueError("Changed celestial WCS")
    return dict(max_shift_arcsec=float(offset.max()), coordinates_checked=len(points))


def check_targets(product, withheld, grid, schema, bins=None):
    """The only reconstruction inputs are the maps and masks in the reopened file."""
    keys = targets(schema, product.provenance["run"])
    if set(keys) != set(withheld):
        raise ValueError("Incorrect withheld regional fields")
    sky = sky_check(grid, product.grid, product.images["HII"].shape, bins)
    fields = {}
    for key in keys:
        result = compare_image(withheld[key], product.legacy_view(key, schema))
        if result["different"]:
            raise ValueError(f"Mismatch in {key} at {result['first_yx']}")
        fields[key] = result
    return dict(fields=fields, **sky)
