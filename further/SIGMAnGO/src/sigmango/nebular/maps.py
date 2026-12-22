"""Fresh gas maps on the original spatial bins."""

import numpy as np

from .classification import classify
from .extinction import correct_resolved_lines
from .lines import read_gas, spatial_keep
from .sfr import calculate_sfr
from ..io import bpt_errors
from ..metallicity import curti20, direct_method
from ..metallicity.strong_lines import abundances
from ..models import gas as gas_models
from ..models.inputs import prepare_inputs


def prepare_gas(inputs, config, bins, grid, settings):
    """Read and classify the native measurements before any derived-property fits."""
    keep = spatial_keep(inputs["mask"], bins, grid)
    gas = read_gas(inputs["gas_bin"], config, bins, grid, keep)
    ebv, err, lines = correct_resolved_lines(gas.raw, gas.velocity, settings)
    layers, chosen, zero = classify(bins, keep, gas.raw, lines, settings, ebv=ebv)
    models = prepare_inputs(bins, gas.raw, lines, layers)
    return gas, ebv, err, lines, layers, chosen, models, zero


def compute_gas(inputs, config, bins, grid, settings, *, progress=None):
    gas, ebv, err, lines, layers, chosen, models, zero = prepare_gas(inputs, config, bins, grid, settings)
    rates, geometry = calculate_sfr(chosen, gas.header, settings)
    metals, flags = abundances(lines)
    images = dict(**layers, **gas.native_classes, **flags, GAS_E_BV=ebv, GAS_E_BV_ERR=err)
    for line, (flux, error) in lines.items():
        images[line + "_FLUX_CORR"] = flux
        images[line + "_FLUX_ERR_CORR"] = error
    images.update(HA_SFR_INPUT=chosen, **rates, **metals)
    # The writer masks D16 separately. Use v1 until the joint fit is ready.
    images.update(curti20.calculate_v1(lines, metals["O_H_D16"]))
    plasma, recipe = direct_method.calculate(gas.coverage, gas.raw, lines, gas.velocity,
                                             cut=settings.cut, noise=settings.noise, lookup=inputs["sii_lookup"])
    images.update(plasma)
    maps, fits, apertures = gas_models.calculate(models, layers, settings, inputs["jy22_grid"],
                                                 progress=progress)
    images.update(maps)
    metadata = dict(geometry=geometry, coverage=gas.coverage.describe(), c20=curti20.recipe_v1(),
                    plasma=recipe, model_inputs=models.summary(),
                    models=fits, integrated=apertures,
                    assumed_flux_units=gas.assumed_units,
                    spatial_bin_source="spatial_binning.BINID", gas_bin_source="gas_bin.BIN_ID",
                    matching_bin_grids=np.array_equal(bins, gas.gas_ids, equal_nan=True),
                    projected_only=settings.inclination_deg is None)
    metadata[bpt_errors.KEY] = bpt_errors.encode(zero)
    return images, metadata, gas.coverage
