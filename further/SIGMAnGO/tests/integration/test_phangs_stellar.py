"""The shared observation must give the same result as standalone native stellar fits."""

import numpy as np

from test_stellar_build import fits_pair

from scripts.phangs_stellar import calculate, project
from scripts.check_phangs_case import compare_counts, gas_targets
from sigmango import plan_run
from sigmango.config import StellarSettings
from sigmango.coverage import LineCoverage, WAVELENGTHS
from sigmango.io.inputs import read_config
from sigmango.nebular.lines import spatial_bins
from sigmango.stellar.mass import compute_stellar


def test_shared_observation_preserves_independent_fits(fits_pair):
    options = StellarSettings(inclination_deg=45.)
    shared = None
    for layout in fits_pair:
        plan = plan_run(layout, "shared", ["stellar"])
        assert plan.ready
        paths = plan.inputs
        config, _ = read_config(paths["config"], plan.run)
        bins, grid = spatial_bins(paths["spatial_binning"])
        if shared is None:
            shared = project(paths["observed_cube"], grid, bins.shape, options)
        for sample in (bins, np.flip(bins, axis=1)):
            images, info = calculate(plan, sample, grid, options, shared)
            expected, reference = compute_stellar(paths, config, sample, grid, options)
            assert images.keys() == expected.keys() and info == reference
            for key in images:
                np.testing.assert_array_equal(images[key], expected[key], strict=True)
        assert "stat_bins" not in shared[1]


def test_case_reports_count_overflow_without_narrowing_the_new_image():
    old = np.array([[10, -32768]], dtype=np.int16)
    actual = np.array([[10, 32768]], dtype=np.int32)
    result = compare_counts(old, actual)
    assert result["different"] == result["legacy_negative"] == result["exceeds_legacy_range"] == 1
    assert result["max_abs"] == 65536


def test_phangs_gas_comparison_selects_supported_lines_and_both_regions():
    names = [line + ending for line in WAVELENGTHS for ending in ("_FLUX", "_FLUX_ERR")]
    for upper in (7000, 8900):
        targets = gas_targets(LineCoverage.from_names(names, 4800, upper))
        assert ("OII7330_FLUX_CORR" in targets) == (upper == 8900)
        assert {"HB4861_FLUX_CORR_HII", "HB4861_FLUX_CORR_SF", "NII5754_FLUX_CORR"} <= set(targets)
        assert not any("BR24" in k for k in targets)
