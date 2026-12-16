"""The MAUVE folder name identifies the upstream run. A build is private."""

from pathlib import Path

import pytest

from sigmango import Layout, Run


@pytest.mark.parametrize("cube,band,fit,branch,folder", [
    ("IC3392", "8900", "regular", "v3tk_v7.6.8", "IC3392"),
    ("NGC4567_8", "7000", "regular", "v3tk_v7.6.8_7000", "NGC4567_8"),
    ("NGC4567_8", "7000", "SFH16", "v3tk_v7.6.8_7000", "NGC4567_8_SFH16"),
])
def test_sibling_run_names(tmp_path, cube, band, fit, branch, folder):
    run = Run(cube, band, fit)
    root = tmp_path / "products"
    layout = Layout.from_parents(run, ngist=root, products=root, cubes=tmp_path / "cubes",
                                 resources=tmp_path / "resources", work=tmp_path / "work")
    assert layout.ngist == root / branch
    assert layout.release == root / (branch + "_SIGMAnGO")
    assert layout.release_dir == layout.release / folder
    assert layout.build_dir("try-01") == tmp_path / "work/builds/try-01" / layout.release.name / folder
    assert layout.build_dir("try-02") != layout.build_dir("try-01")
    assert not root.exists()


@pytest.mark.parametrize("changes", [
    {"cube": "../IC3392"}, {"cube": "NGC4567_8_SFH16"}, {"cube": "IC3392/."},
    {"band": "7000_SFH16"}, {"band": "8900", "variant": "SFH16"},
    {"variant": "something"}, {"keyword": "../old"}, {"keyword": "SFH16"},
])
def test_illegal_identity(changes):
    with pytest.raises(ValueError):
        Run(**({"cube": "IC3392", "band": "7000"} | changes))


def test_protect_inputs_and_checkout(tmp_path):
    run = Run("IC3392", "7000")
    layout = Layout.from_workspace(run, tmp_path, tmp_path / "resources")
    assert layout.ngist == tmp_path / "ngist" / run.branch
    assert layout.release == tmp_path / "products" / run.product_branch
    for invalid in ("", ".", "..", "../test", "/tmp", "a/b", "a\\b"):
        with pytest.raises(ValueError):
            layout.build_dir(invalid)
    checkout = Path(__file__).resolve().parents[2]
    for bad in (layout.ngist, layout.ngist / "sub", layout.cubes, layout.resources,
                tmp_path, layout.release, checkout / "trial"):
        with pytest.raises(ValueError):
            Layout(run, layout.ngist, layout.cubes, layout.resources, layout.release, bad)
    layout.ngist.mkdir(parents=True)
    layout.release.parent.mkdir()
    layout.release.symlink_to(layout.ngist)
    with pytest.raises(ValueError):
        Layout.from_workspace(run, tmp_path, tmp_path / "resources")


def test_reject_redirected_subtrees(tmp_path):
    run = Run("IC3392", "7000")
    layout = Layout.from_workspace(run, tmp_path, tmp_path / "resources")
    layout.release.mkdir(parents=True)
    (layout.release / run.folder).symlink_to(tmp_path / "elsewhere")
    with pytest.raises(ValueError, match="link"):
        _ = layout.release_dir
    layout.work.mkdir()
    (layout.work / "builds").symlink_to(tmp_path / "elsewhere")
    with pytest.raises(ValueError, match="link"):
        layout.build_dir("v1")


@pytest.mark.parametrize("protected", ["v3tk_v7.6.8", "v3tk_v7.6.8_7000"])
def test_outputs_cannot_land_under_either_ngist_run(tmp_path, protected):
    parent = tmp_path / "input"
    with pytest.raises(ValueError):
        Layout.from_parents(Run("IC3392", "7000"), ngist=parent, products=parent / protected,
                            cubes=tmp_path / "cubes", resources=tmp_path / "resources",
                            work=tmp_path / "work")


def test_existing_file_in_output_parent(tmp_path):
    layout = Layout.from_workspace(Run("IC3392", "7000"), tmp_path)
    layout.release.mkdir(parents=True)
    (layout.release / "IC3392").write_bytes(b"prior file")
    with pytest.raises(ValueError, match="directory"):
        _ = layout.release_dir
