"""Synthetic run trees. No science calculation or remote service is needed."""

from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest
from astropy.io import fits
import yaml

from sigmango import Layout, Run, plan_run
from sigmango.io.inputs import JY22_GRID, SII_LOOKUP


def put(path, payload=b"input"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    return path


def make_run(root, band="7000", variant="regular", cube="IC3392", keyword=""):
    run = Run(cube, band, variant, keyword)
    layout = Layout.from_workspace(run, root, root / "resources")
    folder = layout.ngist / run.folder
    sfh = dict(METHOD="ppxf", LMIN=4800, LMAX=int(band), MDEG=16 if variant == "SFH16"
               else 12 if band == "7000" else 23, NORM_TEMP="LIGHT", TEMPLATE_SET="miles",
               LIBRARY="EMILES/", LSF_TEMP="lsf_temp", SPEC_EMICLEAN=False)
    config = dict(GENERAL=dict(RUN_ID=run.run_id, LSF_DATA="lsf_data"), SFH=sfh)
    put(folder / "CONFIG", yaml.safe_dump(config).encode())
    put(folder / "LOGFILE")
    put(folder / f"{run.run_id}_SFH_maps.fits")
    header = fits.Header({("HIERARCH " if len(k) > 8 else "") + k: v for k, v in sfh.items()})
    fits.PrimaryHDU(header=header).writeto(folder / f"{run.run_id}_sfh-weights.fits.gz")
    if variant == "regular":
        for suffix in ("SPATIAL_BINNING_maps.fits", "gas_BIN_maps.fits.gz", "mask.fits",
                       "CONTcube.fits", "gas_bin_maps_further.fits", "spatial_binning_maps_further.fits"):
            put(folder / f"{run.run_id}_{suffix}")
    for resource in ("EMILES/t01.fits", "lsf_data", "lsf_temp", "BaSTI+Chabrier.dat",
                     "MAUVE_Inclination.dat", "new_redshifts.txt", SII_LOOKUP, JY22_GRID):
        put(layout.resources / resource)
    put(layout.cubes / f"{cube}_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits.gz")
    return layout


@pytest.fixture
def regular(tmp_path):
    return make_run(tmp_path)


def snapshot(root):
    return {str(p.relative_to(root)): (sha256(p.read_bytes()).hexdigest(), p.stat().st_mtime_ns)
            if p.is_file() else None for p in root.rglob("*")}


@pytest.mark.parametrize("band", ["8900", "7000"])
def test_plan_has_only_selected_sources_and_leaves_tree_untouched(tmp_path, band):
    layout = make_run(tmp_path, band=band, cube="NGC4567_8")
    before = snapshot(tmp_path)
    plan = plan_run(layout, "trial")
    assert plan.ready, plan.issues
    assert plan == plan_run(layout, "trial")
    assert before == snapshot(tmp_path)
    assert plan.inputs["gas_bin"].name == "NGC4567_8_gas_BIN_maps.fits.gz"
    assert plan.inputs["sfh_weights"].name == "NGC4567_8_sfh-weights.fits.gz"
    assert plan.inputs["continuum"].name == "NGC4567_8_CONTcube.fits"
    assert plan.inputs["redshifts"].name == "new_redshifts.txt"
    assert not any("_further" in p.name for p in plan.inputs.values())
    assert plan.config_hashes["config"] == sha256(plan.inputs["config"].read_bytes()).hexdigest()
    assert set(plan.outputs) == set(plan.logs) == {"stellar", "gas", "ewha"}
    for module, path in plan.outputs.items():
        assert path == layout.release_dir / f"NGC4567_8_{module}.fits"
        assert plan.logs[module] == layout.build_dir("trial") / "logs" / f"{module}.log"
    assert plan.cache == layout.build_dir("trial") / "cache"
    assert plan.manifest == layout.build_dir("trial") / "manifest.json"


def test_refit_uses_own_config_and_regular_bins(regular, tmp_path):
    layout = make_run(tmp_path, variant="SFH16")
    folder = layout.ngist / "IC3392_SFH16"
    put(folder / "IC3392_SFH16_spatial_binning_maps.fits")
    plan = plan_run(layout, "v1")
    assert plan.ready, plan.issues
    assert plan.inputs["spatial_binning"].parent.name == "IC3392"
    assert plan.inputs["binning_config"].parent.name == "IC3392"
    for role in ("config", "run_log", "sfh_maps", "sfh_weights"):
        assert plan.inputs[role].parent == folder
    assert set(plan.config_hashes) == {"config", "binning_config"}
    assert set(plan.outputs) == {"stellar"}
    assert plan.outputs["stellar"] == layout.release_dir / "IC3392_SFH16_stellar.fits"
    assert "gas_bin" not in plan.inputs
    with pytest.raises(ValueError, match="SFH16"):
        plan_run(layout, "v1", ["gas"])
    plan.inputs["spatial_binning"].unlink()
    assert "spatial_binning" in plan_run(layout, "v1").issues


def test_gas_and_continuum_ew_are_independent_of_stellar_products(regular):
    folder = regular.ngist / "IC3392"
    (folder / "IC3392_sfh-weights.fits.gz").unlink()
    (folder / "IC3392_mask.fits").unlink()
    (regular.resources / "lsf_temp").unlink()
    plan = plan_run(regular, "trial", ["ewha"])
    assert plan.ready, plan.issues
    assert set(plan.inputs) == {"config", "spatial_binning", "gas_bin", "continuum", "redshifts"}
    assert set(plan.outputs) == {"ewha"}
    assert set(plan_run(regular, "trial", ["gas"]).issues) == {"mask"}
    assert set(plan_run(regular, "trial").issues) == {"sfh_weights", "lsf_temp", "mask"}
    put(folder / "IC3392_mask.fits")
    assert plan_run(regular, "trial", ["gas"]).ready
    (regular.resources / JY22_GRID).unlink()
    assert set(plan_run(regular, "trial", ["gas"]).issues) == {"jy22_grid"}
    assert plan_run(regular, "trial", ["ewha"]).ready


@pytest.mark.parametrize("fault", ["keyword", "other_fit", "wrong_band", "repeated", "stale_weights",
                                   "bad_yaml", "template_path", "wrong_run"])
def test_refuse_inconsistent_run(regular, fault):
    path = regular.ngist / "IC3392/CONFIG"
    data = yaml.safe_load(path.read_bytes())
    if fault == "keyword":
        data["GENERAL"]["RUN_ID"] = "IC3392_alt"
    if fault == "other_fit":
        data["SFH"]["MDEG"] = 16
    if fault == "wrong_band":
        data["SFH"]["LMAX"] = 8900
    if fault == "stale_weights":
        data["SFH"]["NORM_TEMP"] = "MASS"
    if fault == "template_path":
        data["SFH"]["LIBRARY"] = "../outside"
    if fault == "wrong_run":
        data["GENERAL"]["OUTPUT"] = "/old/v3tk_v7.6.8/IC3392"
    path.write_text(yaml.safe_dump(data) + {"repeated": "GENERAL: {}\n", "bad_yaml": "["}.get(fault, ""))
    plan = plan_run(regular, "trial")
    assert not plan.ready
    assert ("sfh_weights" if fault == "stale_weights" else "config") in plan.issues


def test_exact_keyword_only(tmp_path):
    layout = make_run(tmp_path, keyword="try_A")
    folder = layout.ngist / "IC3392"
    put(folder / "IC3392_gas_bin_maps.fits")
    put(folder / "IC3392_try_B_gas_bin_maps.fits")
    plan = plan_run(layout, "trial")
    assert plan.ready
    assert plan.inputs["gas_bin"].name == "IC3392_try_A_gas_BIN_maps.fits.gz"
    assert plan.outputs["gas"].name == "IC3392_try_A_gas.fits"
    plan.inputs["gas_bin"].unlink()
    assert "gas_bin" in plan_run(layout, "trial").issues


@pytest.mark.parametrize("other", ["gas_bin_maps.fits", "sfh_weights.fits", "CONT_cube.fits.gz"])
def test_duplicate_candidates_fail(regular, other):
    extra = put(regular.ngist / "IC3392" / ("IC3392_" + other))
    plan = plan_run(regular, "trial")
    assert not plan.ready
    assert any("ambiguous" in message and extra.name in message for message in plan.issues.values())


def test_missing_linked_and_empty_inputs_are_all_reported(regular, tmp_path):
    folder = regular.ngist / "IC3392"
    (folder / "IC3392_gas_BIN_maps.fits.gz").unlink()
    (folder / "IC3392_CONTcube.fits").write_bytes(b"")
    (folder / "IC3392_mask.fits").unlink()
    (folder / "IC3392_mask.fits").symlink_to(put(tmp_path / "unrelated"))
    plan = plan_run(regular, "trial")
    assert set(plan.issues) == {"gas_bin", "mask", "continuum"}
    assert "link" in plan.issues["mask"]
    assert "empty" in plan.issues["continuum"]


def test_existing_build_and_existing_product_are_protected(regular):
    original = put(regular.release_dir / "IC3392_stellar.fits")
    put(regular.build_dir("trial") / "manifest.json")
    plan = plan_run(regular, "trial")
    assert not plan.ready and len(plan.issues) == 2
    assert original.read_bytes() == b"input"


@pytest.mark.parametrize("cube", ["NGC4254", "NGC4321", "NGC4535"])
def test_phangs_requires_native_cube_and_prefers_fixed(tmp_path, cube):
    layout = make_run(tmp_path, cube=cube)
    assert "observed_cube" in plan_run(layout, "trial").issues
    native = put(layout.cubes / f"{cube}_PHANGS_DATACUBE_native.fits")
    assert plan_run(layout, "trial").inputs["observed_cube"] == native
    fixed = put(layout.cubes / f"{cube}_PHANGS_DATACUBE_native_fixed.fits.gz")
    plan = plan_run(layout, "trial")
    assert plan.inputs["observed_cube"] == fixed
    assert any(native.name in message for message in plan.notes)


def cli(root, *args):
    src = Path(__file__).resolve().parents[2] / "src"
    return subprocess.run(
        [sys.executable, "-B", "-m", "sigmango", "plan", "IC3392", "--band", "7000",
         "--build", "cli-v1", "--resources", str(root / "resources"), *args],
        cwd=root, text=True, capture_output=True,
        env={**os.environ, "PYTHONPATH": str(src), "SIGMANGO_WORKSPACE": str(root)},
    )


def test_cli_plans_then_reports_all_gaps(regular, tmp_path):
    before = snapshot(tmp_path)
    result = cli(tmp_path, "--json", "--module", "gas", "--module", "ewha")
    assert result.returncode == 0, result.stderr
    data = json.loads(result.stdout)
    assert data["ready"] and data["run"]["band"] == "7000"
    assert data["outputs"]["gas"] == str(regular.release_dir / "IC3392_gas.fits")
    assert "stellar" not in data["modules"]
    assert before == snapshot(tmp_path)
    (regular.ngist / "IC3392/IC3392_mask.fits").unlink()
    (regular.resources / "new_redshifts.txt").unlink()
    before = snapshot(tmp_path)
    result = cli(tmp_path, "--workspace", str(tmp_path))
    assert result.returncode == 1 and "mask" in result.stdout and "redshifts" in result.stdout
    assert "blocked" in result.stdout.lower() and not result.stderr
    assert before == snapshot(tmp_path)


def test_cli_bad_combination_stops_before_reading(tmp_path):
    result = cli(tmp_path, "--variant", "SFH16", "--module", "gas")
    assert result.returncode == 2 and "SFH16" in result.stderr
    assert "Traceback" not in result.stderr
    assert not list(tmp_path.iterdir())


def test_no_subprocess_or_socket_during_planning(regular, tmp_path):
    # Isolate the audit hook so it cannot affect other tests.
    src = Path(__file__).resolve().parents[2] / "src"
    program = """
import sys
from pathlib import Path
from sigmango import Layout, Run, plan_run

def guard(event, args):
    if event.startswith(("socket.", "subprocess.", "os.system", "os.posix_spawn")):
        raise AssertionError(event)

sys.addaudithook(guard)
layout = Layout.from_workspace(Run("IC3392", "7000"), Path.cwd(), Path.cwd() / "resources")
assert plan_run(layout, "test").ready
"""
    subprocess.run([sys.executable, "-B", "-c", program], cwd=tmp_path,
                   env={**os.environ, "PYTHONPATH": str(src)}, check=True)


def test_redshift_aliases_must_agree_and_templates_must_be_nonempty(regular):
    put(regular.resources / "new_redshifts", b"different")
    put(regular.resources / "EMILES/t01.fits", b"")
    assert set(plan_run(regular, "other").issues) == {"redshifts", "templates"}


def test_module_dependencies_do_not_depend_on_cli_order(regular):
    assert plan_run(regular, "trial", ["gas", "stellar"]).ready
    for modules in ([], ["gas", "gas"], ["typo"]):
        with pytest.raises(ValueError):
            plan_run(regular, "trial", modules)


def test_nonstellar_run_requires_matching_gas_and_continuum_band(regular):
    path = regular.ngist / "IC3392/CONFIG"
    path.write_text(path.read_text() + "GAS: {LMAX: 8900}\nCONT: {LMAX: 8900}\n")
    for modules in (["gas"], ["ewha"]):
        assert "config" in plan_run(regular, "trial", modules).issues
    assert plan_run(regular, "trial", ["stellar"]).ready


def test_package_api(regular):
    import sigmango

    assert sigmango.Run is Run
    assert sigmango.Layout is Layout
    assert sigmango.plan_run(regular, "trial").ready
