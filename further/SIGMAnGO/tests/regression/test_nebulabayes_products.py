"""Reopen both IC3392 runs without rerunning the spatial grid inference."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts import check_nebulabayes as check
from scripts import model_product_check, nebulabayes_control, nebulabayes_marginals, nebulabayes_spatial
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import nebulabayes as nb
from sigmango.pipeline import sources


def test_commands_preserve_existing_files(tmp_path):
    saved = tmp_path / "control.npz"
    saved.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        nebulabayes_control.run(tmp_path, "7000", saved)
    with pytest.raises(FileExistsError):
        nebulabayes_spatial.run(tmp_path, "7000", tmp_path / "absent", saved)
    assert saved.read_bytes() == b"keep"


def test_open_interval_json_is_unambiguous():
    values = np.array([np.nan, np.inf, -np.inf, 0.])
    assert json.dumps([check._number(x) for x in values], allow_nan=False) == '[null, "+inf", "-inf", 0.0]'


@pytest.mark.parametrize("band,bins,old,prior,reliable,open_low,open_high,apertures", [
    ("7000", 3700, 2473, 183, (3698, 3252, 2404, 1956), 882, 1, (15031, 18321)),
    ("8900", 3990, 2679, 222, (3990, 3402, 2638, 2050), 891, 0, (14845, 18029)),
])
def test_verified_nebulabayes_products(band, bins, old, prior, reliable, open_low, open_high, apertures):
    root = os.getenv("SIGMANGO_REGRESSION_ROOT")
    folder = os.getenv("SIGMANGO_NB_DIR")
    if not (root and folder):
        pytest.skip("Set SIGMANGO_REGRESSION_ROOT and SIGMANGO_NB_DIR")
    root, folder = Path(root), Path(folder)
    record = json.loads((folder / f"{band}-check.json").read_text())
    assert record["band"] == band and record["baseline"] == check.BASELINE
    assert record["source"] == fingerprint(sources()) and record["script"] == digest(check.__file__)
    assert record["pdf_script"] == digest(nebulabayes_marginals.__file__)
    assert record["product_script"] == digest(model_product_check.__file__)
    for key in ("control", "spatial"):
        assert digest(folder / f"{band}-{key}.npz") == record[key]
    graph, _, _ = check.reference(root)
    assert record["reference"] == graph["files"][band + ".gas_reference"]["sha256"]
    _, layers, models = check.native_inputs(root, band, graph)
    fit, fields, _ = check.read_batch(root, band, models, folder)
    assert record["fields"] == fields and len(fields) == 19
    assert record["historical"] == old == np.count_nonzero(fit.batch.legacy_counts)
    assert record["valid"] == record["bins"] == bins
    assert record["extra"]["valid"] == bins - old
    data = fit.results
    for key, value in check.statistics(data).items():
        assert record[key] == value
    assert tuple(record["parameters"][k]["reliable"] for k in nb.PARAMETERS) == reliable[:3]
    assert record["all_reliable"] == reliable[3]
    assert np.isneginf(data["log_pk_ci68_low"]).sum() == open_low
    assert np.isposinf(data["log_u_ci68_high"]).sum() == open_high
    for stem, (_, bit) in nb.PARAMETERS.items():
        low, high = data[stem + "_ci68_low"], data[stem + "_ci68_high"]
        closed = np.isfinite(low) & np.isfinite(high)
        np.testing.assert_equal(data[stem + "_reliable"] == 1, closed & ((data["flag"] & bit) == 0))
        assert np.all((data["flag"][~closed] & 8) == 8)
    maps = fit.images()
    eligible = layers["MODEL_CORR_INPUT_OK"]
    assert int(eligible.sum()) == record["pixels"]
    for key, name in nb.IMAGES.items():
        if key in nb.INTEGERS:
            assert maps[name].dtype == np.int16 and np.all(maps[name][~eligible] == -99)
        else:
            assert maps[name].dtype == np.float64 and np.isnan(maps[name][~eligible]).all()
    assert np.all(maps["NB_VALID"][eligible] == 1)
    assert np.isneginf(maps["LOG_PK_NEBULABAYES_CI68_LOW"]).any()
    assert np.isfinite(maps["O_H_NEBULABAYES"][eligible & ~(layers["HII"] | layers["SF"])]).any()

    trial = record["trial"]
    flags = set(nb.INTEGERS.values()) - {"NB_NLOCALMAX"}
    assert trial["previous"] == prior and trial["total"] == prior + 19
    assert set(trial["quality"]) == flags and set(trial["fields"]) == set(maps)
    assert max(trial["fields"][k] for k in flags) < min(trial["fields"][k] for k in maps.keys() - flags)
    for key, n in (("full", 19), ("selected", 38), ("archive", 38)):
        group = record["comparisons"][key]
        assert len(group) == n
        for name, comparison in group.items():
            assert not comparison["coverage_changes"]
            if key != "archive" or comparison["dtype"] == "int16":
                assert not comparison["different"], name
    for label, n in (("spatial_pdf", bins), ("integrated_pdf", 2)):
        pdf = record[label]
        assert pdf["spectra"] == n and pdf["exact_fields"] == 15
        assert set(pdf["max_abs"]) == {"o_h", "log_u", "log_pk", "chi2_red"}
    for region, pixels in zip(("HII", "SF"), apertures, strict=True):
        aperture = record["integrated"][region]
        rows = models.raw.rows[layers[region] & (models.raw.rows >= 0)]
        assert len(rows) == aperture["pixels"] == pixels and len(np.unique(rows)) == aperture["bins"]
        assert set(aperture["comparison"]) == set(nb.IMAGES)
        assert not any(c["different"] for c in aperture["comparison"].values())
        values = aperture["results"]
        assert values["flag"] == 12 and values["valid"] == 1
        assert values["o_h_reliable"] == values["log_u_reliable"] == 1
        assert values["log_pk_reliable"] == 0 and values["log_pk_ci68_low"] == "-inf"
        assert np.isfinite(values["log_pk_ci68_high"])
        assert values["log_pk_mode"] == pytest.approx(4.2)
        assert np.isfinite(values["chi2_red"]) and values["chi2_red"] > 0.
