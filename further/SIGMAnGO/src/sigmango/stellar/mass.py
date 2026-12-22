"""Bessell R luminosity, stellar mass and inclination-corrected surface density."""

from astropy import units as u
from astropy.io import fits
import numpy as np

from ..geometry import align_image, pixel_geometry
from ..nebular.extinction import calzetti
from .templates import mass_to_light


ERROR_NAMES = ("EBV_ERR", "EBV_ERROR", "E_BV_ERR", "EBV_STD", "EBV_SIGMA")


def read_attenuation(path, shape, grid):
    """The matching SFH fit supplies stellar reddening. Errors may be absent."""
    with fits.open(path, memmap=False) as hdus:
        def aligned(hdu):
            return align_image(hdu.data.astype(np.float32), hdu.header, shape, grid)

        ebv_hdu, = [h for h in hdus if h.name == "EBV"]
        ebv = aligned(ebv_hdu)
        uncertainty = [h for h in hdus if h.name in ERROR_NAMES]
        if not uncertainty:
            return ebv, np.full_like(ebv, np.nan), None
        if len(uncertainty) > 1:
            raise ValueError("Ambiguous stellar EBV uncertainty")
        return ebv, aligned(uncertainty[0]), uncertainty[0].name


def _quadrature(a, b):
    """Propagate available terms independently, preserving a wholly missing error."""
    va, vb = np.isfinite(a), np.isfinite(b)
    total = np.where(va, a, 0.).astype(float)**2 + np.where(vb, b, 0.).astype(float)**2
    return np.where(va | vb, np.sqrt(total), np.nan)


def _integrated(flux, luminosity, mass):
    def positive_sum(values):
        finite = np.isfinite(values) & (values > 0)
        return float(np.nansum(np.where(finite, values, np.nan))) if finite.any() else None

    f = positive_sum(flux)
    light = positive_sum(luminosity)
    m = positive_sum(mass)
    same = np.array_equal(np.isfinite(mass), np.isfinite(luminosity))
    return dict(magnitude_r=22.5 - 2.5*np.log10(f) if f else None,
                log_l_r=float(np.log10(light)) if light else None,
                log_mstar=float(np.log10(m)) if m else None,
                ml_r=m / light if m and light and same else None,
                mass_spaxels=int((np.isfinite(mass) & (mass > 0)).sum()),
                luminosity_spaxels=int((np.isfinite(luminosity) & (luminosity > 0)).sum()))


def calculate_mass(phot, ml, ebv, ebv_err, grid, settings, *, ml_err=None):
    """Keep the original float32 lookup precision before applying the attenuation."""
    mag = phot["MAGNITUDE_R_UNCORRECTED"]
    err = phot["MAGNITUDE_R_UNCORRECTED_ERR"]
    member = phot["PHOT_BIN_VALID"]
    if (mag.ndim != 2 or member.dtype != bool or any(
            a.shape != mag.shape for a in (*phot.values(), ml, ebv, ebv_err))):
        raise ValueError("Unaligned stellar inputs")
    coeff = calzetti(settings.effective_um * 10000., settings.rv)
    corrected = np.where(member, mag - coeff * ebv, np.nan)
    propagated = _quadrature(err, np.abs(coeff) * ebv_err)
    sigma_mag = np.where(np.isfinite(corrected), propagated, np.nan)
    flux = 10**((22.5 - corrected) / 2.5)
    sigma_flux = np.where(np.isfinite(flux), np.abs(flux) * (np.log(10.) / 2.5) * sigma_mag, np.nan)
    distance_modulus = 5 * np.log10((settings.distance_mpc * u.Mpc).to(u.pc).value / 10)
    luminosity = 10**(-.4 * (corrected - distance_modulus - settings.solar_mag_ab))
    mass = luminosity * ml
    valid = np.isfinite(mass) & (mass > 0)
    sigma_log = np.where(valid, .4 * sigma_mag, np.nan)
    if ml_err is not None:
        if ml_err.shape != mag.shape or np.any(ml_err < 0) or np.isinf(ml_err).any():
            raise ValueError("Invalid or unaligned stellar M/L uncertainties")
        sigma_ml = np.divide(ml_err, ml.astype(float) * np.log(10.),
                             out=np.full(mag.shape, np.nan), where=valid)
        sigma_log = _quadrature(sigma_log, sigma_ml)
    sigma_mass = np.abs(mass) * np.log(10.) * sigma_log
    geom = pixel_geometry(grid, settings)
    density = mass / geom["area_kpc2"] * geom["inclination_factor"]
    sigma_density = sigma_mass / geom["area_kpc2"] * geom["inclination_factor"]
    with np.errstate(invalid="ignore", divide="ignore"):
        log_mass = np.where(valid, np.log10(mass), np.nan)
        log_density = np.where(valid, np.log10(density), np.nan)
        log_density_err = np.where(valid, sigma_density / (density * np.log(10.)), np.nan)
    images = {key: a if a.dtype == bool else a.astype(float) for key, a in phot.items()}
    images.update(STELLAR_EBV_ERR_USED=np.isfinite(corrected) & np.isfinite(ebv_err),
                  STELLAR_MASS_VALID=valid, ML_R=ml.astype(float),
                  MAGNITUDE_R=corrected, MAGNITUDE_R_ERR=sigma_mag,
                  FLUX_R_CORR=flux, FLUX_R_CORR_ERR=sigma_flux,
                  L_R=luminosity, L_R_ERR=luminosity * np.log(10.) * (.4 * sigma_mag),
                  LOGMSTAR=log_mass, LOGMSTAR_ERR=sigma_log,
                  LOGMASS_SURFACE_DENSITY=log_density, LOGMASS_SURFACE_DENSITY_ERR=log_density_err)
    if ml_err is not None:
        images["ML_R_ERR"] = ml_err.astype(float, copy=False)
    meta = dict(geometry=geom, projected_only=settings.inclination_deg is None,
                k_r=float(coeff), distance_modulus=float(distance_modulus),
                integrated=_integrated(flux, luminosity, mass))
    return images, meta


def compute_stellar(inputs, config, bins, grid, settings, *, projection=None):
    from .photometry import _bin_photometry, compute_photometry

    ml, ml_err, preparation = mass_to_light(inputs, config, bins)
    ebv, err, error_source = read_attenuation(inputs["sfh_maps"], bins.shape, grid)
    if projection is None:
        phot, calibration = compute_photometry(inputs["observed_cube"], bins, grid,
                                              row_block_size=settings.row_block_size)
    else:
        arrays, calibration = projection
        calibration = calibration.copy()
        phot = _bin_photometry(bins, *arrays, calibration)
    if calibration["filter"] != settings.filter or calibration["effective_um"] != settings.effective_um:
        raise ValueError("Stellar attenuation and R-band filter disagree")
    images, meta = calculate_mass(phot, ml, ebv, err, grid, settings, ml_err=ml_err)
    total = calibration["total_flux_uncorrected"]
    meta["integrated"].update(
        magnitude_r_uncorrected=float(-2.5 * np.log10(total / 3631e-23)) if total > 0 else None,
        photometry_spaxels=int(phot["PHOT_VALID"].sum()),
        mass_bins=int(np.unique(bins[images["STELLAR_MASS_VALID"]]).size))
    meta.update(photometry=calibration, templates=preparation, ebv_error_source=error_source,
                spatial_bin_source="spatial_binning.BINID", spatial_file=inputs["spatial_binning"].name,
                ebv_file=inputs["sfh_maps"].name)
    return images, meta
