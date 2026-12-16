"""Read back the three closing reports without loading the survey or fitting models."""

from collections import Counter
import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts.check_native_notebooks import verify_profile
from scripts.consumer_trace import notebook_cells
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest


def saved(case, data):
    root = os.getenv("SIGMANGO_P7_WORK")
    if not root:
        pytest.skip("Set SIGMANGO_P7_WORK to the restricted work directory")
    folder = Path(root) / f"{case}-20261215-v1"
    checks = {name: sha for sha, name in (s.split("  ", 1) for s in (folder / "SHA256SUMS").read_text().splitlines())}
    for name in ("report.json", data):
        assert digest(folder / name) == checks[name]
    return json.loads((folder / "report.json").read_text()), folder / data


def test_ngc4698_stored_and_recounted_samples():
    r, path = saved("P72-NGC4698", "bins.csv")
    assert r["script_sha256"] == digest(CHECKOUT / "scripts/check_ew_counts.py")
    assert (r["archive_primary_frame"], r["continuum_frame"]) == ("ICRS", "FK5")
    rows = np.genfromtxt(path, names=True, delimiter=",", dtype=np.int64)
    assert len(np.unique(rows["bin_id"])) == len(rows) == r["bins"] == 22547
    assert rows["pixels"].sum() == r["pixels"] == 353515
    assert rows["finite"].sum() == r["samples"] == 3969698
    assert np.all(rows["finite"] == rows["pixels"] * rows["planes"] - rows["missing"])
    np.testing.assert_array_equal(rows["finite"], rows["native"])
    np.testing.assert_array_equal(rows["finite"].astype("i2"), rows["archived"])
    bad, = rows[rows["native"] != rows["archived"]]
    assert tuple(bad[k] for k in ("bin_id", "pixels", "planes", "finite", "archived")) == (
        14007, 3239, 11, 35629, -29907)
    counts = r["comparisons"]["CONT_HA_NPIX"]
    assert counts["dtype"] == "int32" and counts["different"] == r["finite_ew_on_overflow"] == 3239
    assert counts["independent_match"]["different"] == counts["wrapped_match"]["different"] == 0
    for key in ("OBS_HA6562_FLUX", "CONT_HA_MEAN", "PROXY_EWHA"):
        m = r["comparisons"][key]
        assert m["status"] == "exact" and m["finite"] == r["pixels"]


@pytest.mark.parametrize("cube,usable,sf,nbins,strict,anchors,profiles,exact", [
    ("IC3392", 63036, 13908, 3750, 40, 742, 13, 150),
    ("NGC4321", 808604, 382825, 43768, 1377, 22557, 19, 151),
])
def test_notebook_selections_and_profile(cube, usable, sf, nbins, strict, anchors, profiles, exact):
    report, path = saved("P78-" + cube, "selected.npz")
    assert (report["cube"], report["band"], report["stellar"], report["gas"], report["ewha"]) == (
        cube, "7000", "SFH16", "regular", "regular")
    for name, sha in report["scripts"].items():
        assert digest(CHECKOUT / "scripts" / name) == sha
    for name, sha in report["notebooks"].items():
        notebook_cells(CHECKOUT.parent / name, sha)
    results = [d for group in ("maps", "paper", "ke") for d in report[group].values()]
    assert Counter(d["status"] for d in results) == {"exact": exact, "different": 197 - exact}
    assert all(not d["coverage_changes"] for d in results)
    assert all(d["dtype"] == "float64" for d in results if d["different"])
    for key in ("HII", "SF", "NII_BPT", "SII_BPT"):
        assert report["maps"][key]["status"] == "exact"
    with np.load(path, allow_pickle=False) as data:
        old, new = ({k.removeprefix(prefix): data[k] for k in data if k.startswith(prefix)}
                    for prefix in ("inherited_", "native_"))
    assert old.keys() == new.keys()
    for key, value in old.items():
        if value.dtype.kind != "f" or key == "spaxel_weights":
            np.testing.assert_array_equal(value, new[key])
        else:
            np.testing.assert_array_equal(np.isfinite(value), np.isfinite(new[key]))
    for name in ("N2", "S2", "O3"):
        assert np.nanmax(abs(old[name] - new[name])) == report["ke"][name]["max_abs"]
    for values in (old, new):
        verify_profile(values)
        assert len(values["trend_left"]) == profiles
        assert len(values[cube + "_valid_ids"]) == usable
        assert len(values[cube + "_sf_ids"]) == sf
        assert len(values["bin_id"]) == nbins and len(values["strict_pairs"]) == strict
        assert len(values["anchor_pixel_id"]) == values["spaxel_weights"].sum() == anchors
    for group in ("sf", "upper"):
        edges = np.linspace(5., 11., 41)
        np.testing.assert_array_equal(np.digitize(old[group + "_x"], edges), np.digitize(new[group + "_x"], edges))
