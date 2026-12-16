"""H-alpha maps from the single, explicitly selected SFR input."""

from astropy import units as u
import numpy as np

from ..geometry import pixel_geometry
from ..regions import surface_density


def calculate_sfr(flux, header, settings):
    distance = settings.distance_mpc * u.Mpc
    lum = (flux * 1e-20 * u.erg / u.s / u.cm**2 * 4 * np.pi * distance**2).cgs.value
    sfr = settings.sfr_coefficient * lum
    geometry = pixel_geometry(header, settings)
    density = surface_density(sfr, **geometry)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_density = np.log10(density)
    return dict(L_HA=lum, SFR_HA=sfr, SIGMA_SFR=density, LOG_SIGMA_SFR=log_density), geometry
