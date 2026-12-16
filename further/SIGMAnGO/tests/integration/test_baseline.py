"""Failure cases for P0.7–P0.9 and the strict P3 comparison rule."""

import numpy as np
import pytest


def test_exact_comparison_keeps_coverage_precision_and_sign():
    from scripts.compare_products import compare_image

    ref = np.array([[0., 1., np.nan, np.inf, -np.inf]])
    assert compare_image(ref, ref.copy())["different"] == 0
    trial = np.array([[-0., np.nextafter(1., 0.), 3., -np.inf, -np.inf]])
    result = compare_image(ref, trial)
    assert result["different"] == 4 and result["first_yx"] == [0, 0]
    assert result["coverage_changes"] == 2 and result["max_abs"] == 1. - trial[0, 1]
    assert compare_image(np.full_like(ref, np.nan), np.full_like(ref, np.nan))["status"] == "no_coverage"
    for invalid in (trial.T, trial.astype("f4")):
        with pytest.raises(ValueError):
            compare_image(ref, invalid)
    flag = np.array([[-99, 0, 1, 91234]], dtype="i4")
    assert compare_image(flag, flag + 1)["different"] == 4


def test_seeded_sample_must_be_ordered_and_repeatable():
    from scripts.check_baseline import repeatability

    data = {"bin_ids": np.array([11, 13, 47]), "flag": np.array([8, 13, 13]),
            "o_h": np.array([8.7, np.nan, 8.6])}
    assert repeatability(data, data)["flag"]["different"] == 0
    for change in [dict(bin_ids=np.array([11, 47, 13])), dict(o_h=np.array([8.7, 8.5, 8.6])),
                   dict(flag=np.array([-99, 13, 13]))]:
        with pytest.raises(ValueError):
            repeatability(data, dict(data, **change))
    with pytest.raises(ValueError):
        repeatability(dict(data, bin_ids=np.array([11, 11, 47])), dict(data, bin_ids=np.array([11, 11, 47])))


def test_probe_respects_frozen_source_and_stops_before_output():
    from scripts.check_baseline import gas_probe, CHECKOUT

    driver = (CHECKOUT / "SFR+Z.py").read_text()
    body = gas_probe(driver)
    compile(body, "probe.py", "exec")
    assert "model_bin_spectra.bin_ids[:" in body and "np.savez" in body
    assert "writeto(" not in body
    with pytest.raises(ValueError):
        gas_probe(driver + "# changed\n")


def test_reference_files_are_regular_hashed_inputs(tmp_path):
    from scripts.check_baseline import checked_path
    from scripts.inventory import digest

    data = tmp_path / "example"
    data.write_bytes(b"example")
    ref = {"path": "example", "sha256": digest(data)}
    assert checked_path(tmp_path, ref) == data
    data.write_bytes(b"changed")
    with pytest.raises(ValueError):
        checked_path(tmp_path, ref)
    link = tmp_path / "linked"
    link.symlink_to(data)
    with pytest.raises(ValueError):
        checked_path(tmp_path, {"path": link.name, "sha256": digest(data)})


def test_precision_probe_changes_only_the_tested_operation():
    from scripts.check_roundoff import decimal_values, step_count

    numbers = np.array([[1., 10., np.nan, 10., 100.]])
    logarithm = decimal_values(numbers, "log10")
    np.testing.assert_equal(logarithm, [[0., 1., np.nan, 1., 2.]])
    np.testing.assert_equal(decimal_values(logarithm, "power10"), numbers)
    trial = numbers.copy()
    trial[0, 4] = np.nextafter(100., np.inf)
    assert step_count(trial, numbers) == 1
    trial[0, 2] = 1.
    with pytest.raises(ValueError):
        step_count(trial, numbers)
    with pytest.raises(ValueError):
        decimal_values(numbers, "sqrt")
