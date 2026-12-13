"""Offline checks for the standalone Setonix downloader. No CADC credentials needed."""

from contextlib import contextmanager
import hashlib
import io
from pathlib import Path
import subprocess
import sys
from urllib.parse import parse_qs

import pytest

import canfar_further_to_setonix as app


G = "NGC4567_8"
SFH = G + "_SFH16"


def example_tree(run):
    sfh = SFH if run == app.SHORT else G
    contents = {G: {G + suffix: 10 for suffix in (
        "_mask.fits", "_kin_maps.fits", "_gas_BIN_maps_further.fits.gz",
        "_proxy_EW_maps_further.fits", "_SFR_maps_further.fits", "_cont_cube.fits",
        "_spatial_binning_maps_further.fits", "_cont_cube.fits.corrupt_123")}}
    contents.setdefault(sfh, {}).update({name: 10 for name in (
        "CONFIG", "LOGFILE", sfh + "_sfh_maps.fits", sfh + "_sfh_weights.fits",
        sfh + "_spatial_binning_maps_further.fits")})
    for log in app.LOGS:
        contents[log] = {G + ".log": 10}
    if run == app.SHORT:
        contents["mass_logs"][SFH + ".log"] = 14
    return contents


@pytest.mark.parametrize("run,count", [(app.NORMAL, 12), (app.SHORT, 14)])
def test_inventory(monkeypatch, run, count):
    tree = example_tree(run)
    monkeypatch.setattr(app, "listing", lambda ctx, name: tree if name == run else tree[name.split("/")[-1]])
    files = app.select_run(None, run, app.arguments([]))
    assert len(files) == count
    sfh = SFH if run == app.SHORT else G
    assert run + "/" + sfh + "/CONFIG" in files
    assert run + "/" + G + "/" + G + "_gas_BIN_maps_further.fits.gz" in files
    assert all(run + "/" + log + "/" + G + ".log" in files for log in app.LOGS)
    assert not any("_SFR_maps_further" in name or "cont_cube" in name for name in files)
    assert app.select_run(None, run, app.arguments(["--all-further", G])) == files
    local = app.select_run(None, run, app.arguments(["--local", G]))
    if run == app.SHORT:
        assert files.keys() - local.keys() == {run + "/" + G + "/" + G + "_spatial_binning_maps_further.fits"}
        assert local[run + "/mass_logs/" + SFH + ".log"] == 14
        assert run + "/" + SFH + "/" + SFH + "_spatial_binning_maps_further.fits" in local
    else:
        assert files == local
    del tree[sfh]["CONFIG"]
    with pytest.raises(ValueError, match="CONFIG"):
        app.select_run(None, run, app.arguments([]))


@pytest.mark.parametrize("local", [False, True])
def test_missing_project_log_blocks_download(monkeypatch, tmp_path, local):
    tree = example_tree(app.SHORT)
    del tree["mass_logs"][SFH + ".log"]
    tree["mass_logs"][SFH + "_mass.log"] = 300
    monkeypatch.setattr(app, "listing", lambda ctx, name: tree if name == app.SHORT else tree[name.split("/")[-1]])
    monkeypatch.setattr(app, "certificate", lambda: None)
    monkeypatch.setattr(app, "DEST", tmp_path / "further")
    monkeypatch.setattr(app, "checksums", lambda *args: pytest.fail("unexpected checksum job"))
    args = (["--local"] if local else []) + ["--download", "7000", G]
    with pytest.raises(ValueError, match="Incomplete SFH16 logs"):
        app.main(args)
    assert not app.DEST.exists()


def test_mac_wrappers():
    root = Path(app.__file__).resolve().parent
    for script in ("vcp_v3tk_v768_from_canfar.sh", "vcp_v3tk_v768_7000_from_canfar.sh"):
        r = subprocess.run(["zsh", str(root / script), "--dry-run", "7000", G],
                           check=True, text=True, capture_output=True)
        assert len(r.stdout.splitlines()) == 13
        assert "/mass_logs/" + SFH + ".log" in r.stdout
        assert "/mass_logs/" + G + ".log" in r.stdout
        assert "/QC/" not in r.stdout and "arc:home" not in r.stdout
        assert G + "_spatial_binning_maps_further.fits" not in r.stdout


def test_default_is_read_only(monkeypatch, tmp_path):
    monkeypatch.setattr(app, "DEST", tmp_path / "further")
    monkeypatch.setattr(app, "certificate", lambda: None)
    calls = []

    def select(ctx, run, options):
        calls.append(run)
        return {run + "/IC3392/CONFIG": 10}

    monkeypatch.setattr(app, "select_run", select)
    monkeypatch.setattr(app, "checksums", lambda *args: pytest.fail("unexpected checksum job"))
    assert app.main([]) == 0
    assert calls == [app.NORMAL, app.SHORT]
    assert not app.DEST.exists()
    assert app.arguments([SFH, G]).ids == {G}
    assert app.arguments([SFH]).runs == [app.SHORT]


@pytest.mark.parametrize("args", [["../NGC4321"], ["--jobs", "0"], ["--download", "--dry-run"], ["7001"]])
def test_rejects_invalid_arguments(args):
    with pytest.raises(SystemExit) as error:
        app.arguments(args)
    assert error.value.code == 2


def test_checksum_job_and_cleanup(monkeypatch, tmp_path):
    root = tmp_path / "products"
    name = app.SHORT + "/" + SFH + "/CONFIG"
    source = root / name
    source.parent.mkdir(parents=True)
    source.write_bytes(b"configuration")
    files = {name: source.stat().st_size}
    cleaned, submitted = [], []

    @contextmanager
    def fake_request(context, method, path, body=None):
        control = tmp_path / Path(path).name
        if method == "GET" and path == app.SESSIONS:
            yield io.BytesIO(b"[]")
        elif method == "PUT":
            assert path.startswith("/arc/files/home/RongjunHuang/.mauve_further_")
            control.write_bytes(body.replace(b"/arc/projects/mauve/products", str(root).encode()))
            yield io.BytesIO()
        elif method == "POST":
            args = parse_qs(body.decode())["args"][0].split()
            submitted.append(args)
            assert args[0] == "python3"
            subprocess.run([sys.executable, str(tmp_path / Path(args[1]).name)], check=True)
            yield io.BytesIO(b"test-job")
        elif method == "GET" and path.endswith(".json"):
            yield io.BytesIO(control.read_bytes())
        elif method == "DELETE":
            cleaned.append(path)
            yield io.BytesIO()
        else:
            pytest.fail((method, path))

    monkeypatch.setattr(app, "request", fake_request)
    assert app.checksums(None, files) == {name: [13, hashlib.sha256(b"configuration").hexdigest()]}
    assert len(submitted) == 1
    assert cleaned[0] == app.SESSIONS + "/test-job"
    assert {Path(p).suffix for p in cleaned[1:]} == {".py", ".json", ".tmp"}
    assert all(p.startswith("/arc/nodes/home/RongjunHuang/.mauve_further_") for p in cleaned[1:])
    for data in ({"token": "wrong", "entries": {}}, {"token": "ok", "entries": {name: [13, "bad"]}}):
        with pytest.raises(ValueError):
            app.validate_manifest(data, files, "ok")


def test_uncertain_submission_is_not_replayed(monkeypatch):
    calls = []

    @contextmanager
    def fake_request(context, method, path, body=None):
        calls.append((method, path))
        if method == "POST":
            raise TimeoutError("uncertain submission")
        if method == "DELETE":
            raise app.HTTPError(method, path, 404)
        yield io.BytesIO(b"[]")

    monkeypatch.setattr(app, "request", fake_request)
    with pytest.raises(TimeoutError, match="uncertain submission"):
        app.checksums(None, {app.NORMAL + "/" + G + "/CONFIG": 10})
    assert [method for method, path in calls] == ["GET", "PUT", "POST", "DELETE", "DELETE", "DELETE"]
    assert all(path.startswith("/arc/nodes/home/RongjunHuang/.mauve_further_")
               for method, path in calls if method == "DELETE")


def test_verified_copy_resume_backup_and_corruption(monkeypatch, tmp_path):
    monkeypatch.setattr(app, "DEST", tmp_path / "further")
    monkeypatch.setattr(app.time, "sleep", lambda delay: None)
    name = app.SHORT + "/" + SFH + "/CONFIG"
    target = app.DEST / name
    expected = [4, hashlib.sha256(b"good").hexdigest()]
    requests = []

    @contextmanager
    def mock_get(context, method, path):
        assert method == "GET" and path == "/arc/files/projects/mauve/products/" + name
        requests.append(path)
        yield io.BytesIO(current)

    monkeypatch.setattr(app, "request", mock_get)
    current = b"good"
    assert app.transfer(None, name, expected) == "downloaded"
    assert app.transfer(None, name, expected) == "matched"
    assert len(requests) == 1
    target.write_bytes(b"prev")
    current = b"oops"
    assert app.download(None, {name: expected}, 1) == 1
    assert target.read_bytes() == b"prev"
    assert list(target.parent.iterdir()) == [target]
    current = b"good"
    assert app.transfer(None, name, expected) == "replaced"
    assert target.read_bytes() == b"good"
    assert [p.read_bytes() for p in target.parent.glob("CONFIG.previous.*")] == [b"prev"]


def test_symlink_protection(monkeypatch, tmp_path):
    monkeypatch.setattr(app, "DEST", tmp_path / "further")
    app.DEST.mkdir()
    (app.DEST / app.NORMAL).symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="symlink"):
        app.target_path(app.NORMAL + "/" + G + "/CONFIG")
