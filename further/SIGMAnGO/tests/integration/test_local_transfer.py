"""Exercise the offline transfer boundary without real data or credentials."""

import json
from pathlib import Path

import numpy as np
import pytest

from examples.synthetic_run import run_example
from scripts import local_transfer as copy
from sigmango import Run, export_region, read_fresh


PAIR = Run("NGC4567_8", "7000")


def put(path, data=b"native"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


@pytest.fixture
def mixed(tmp_path):
    root = tmp_path / "inputs"
    prefix = root / PAIR.branch / PAIR.cube
    for group in copy.allowed(PAIR, "original"):
        put(root / group[-1])
    extras = [prefix / "NGC4567_8_gas_bin_maps_further.fits",
              prefix / "NGC4567_8_mask.fits.previous.1", prefix / "plot.ipynb",
              prefix / "NGC4567_8_extra.fits", prefix.parent / "mass_logs/NGC4567_8_SFH16.log"]
    for path in extras:
        put(path, b"private")
    (root / "linked").symlink_to(prefix)
    return root, sorted(["linked", *(str(p.relative_to(root)) for p in extras)])


def test_mixed_cli_and_checked_retrieval(mixed, tmp_path, capsys):
    root, extras = mixed
    args = ["original", str(root), PAIR.cube, "--band", "7000", "--variant", "regular"]
    copy.main(args)
    preview = json.loads(capsys.readouterr().out)
    assert preview["rejected"] == extras
    files = preview["proposed"]["files"]
    assert len(files) == 10 and any("gas_BIN_maps.fits.gz" in name for name in files)
    receipt = tmp_path / "reviewed.json"
    receipt.write_text(json.dumps(preview["proposed"]))
    dest = tmp_path / "v1"
    copy.main(args + ["--approved", str(receipt), "--destination", str(dest)])
    assert copy.inventory(dest / "payload", copy.allowed(PAIR, "original")) == (files, [])
    assert not any("further" in name for name in files)


def test_duplicate_and_linked_inputs(mixed):
    root, _ = mixed
    mask = root / PAIR.branch / PAIR.cube / "NGC4567_8_mask.fits"
    put(mask)
    with pytest.raises(ValueError, match="exactly one"):
        copy.proposal(root, PAIR, "original")
    mask.unlink()
    zipped = mask.with_suffix(".fits.gz")
    zipped.unlink()
    zipped.symlink_to(root / PAIR.branch / PAIR.cube / "CONFIG")
    with pytest.raises(ValueError, match="linked"):
        copy.proposal(root, PAIR, "original")


@pytest.mark.parametrize("fault", ["denied", "interrupt", "corrupt", "collision", "wrong_hash", "wrong_run"])
def test_preserve_and_retry(mixed, tmp_path, monkeypatch, fault):
    root, _ = mixed
    dest = tmp_path / "new"
    old = tmp_path / "previous"
    receipt, _ = copy.proposal(root, PAIR, "original")
    copy.transfer(root, old, PAIR, "original", receipt)
    with monkeypatch.context() as patch:
        def broken(src, out):
            if fault == "denied":
                raise PermissionError()
            if fault == "interrupt":
                out.write(b"n")
                raise KeyboardInterrupt()
            out.write(b"broken")  # same length as native

        bad = json.loads(json.dumps(receipt))
        if fault == "wrong_hash":
            next(iter(bad["files"].values()))["sha256"] = "0" * 64
        elif fault == "wrong_run":
            bad["run"]["band"] = "8900"
        elif fault != "collision":
            patch.setattr(copy.shutil, "copyfileobj", broken)
        expected = {"denied": PermissionError, "interrupt": KeyboardInterrupt,
                    "collision": FileExistsError}.get(fault, ValueError)
        with pytest.raises(expected):
            copy.transfer(root, old if fault == "collision" else dest, PAIR, "original", bad)
    assert not dest.exists() and not list(tmp_path.glob(".transfer-*"))
    assert copy.proposal(old / "payload", PAIR, "original") == (receipt, [])
    copy.transfer(root, dest, PAIR, "original", receipt)
    assert copy.proposal(dest / "payload", PAIR, "original") == (receipt, [])


def test_refit_inherits_regular_binning_only(tmp_path):
    run = Run(PAIR.cube, "7000", "SFH16")
    groups = copy.allowed(run, "original")
    assert len(groups) == 6
    for choices in groups:
        put(tmp_path / choices[0])
    names = copy.proposal(tmp_path, run, "original")[0]["files"]
    regular = {Path(name).name for name in names if "_SFH16/" not in name}
    assert regular == {"CONFIG", PAIR.cube + "_spatial_binning_maps.fits"}
    assert len(copy.allowed(Run("IC3392", "8900"), "original")) == 10


def test_backup_and_export_are_distinct(tmp_path):
    manifest = run_example(tmp_path / "demo")
    run = Run("IC0000", "7000")
    root = manifest.parent
    name = "IC0000_HII.fits"
    ew = read_fresh(manifest, "ewha")
    export_region(root / name, fields={"EW": ew.images["PROXY_EWHA"]}, units={"EW": "Angstrom"},
                  region="HII", mask=np.array([[True, True, False]]),
                  grid=ew.grid, bin_ids=np.array([[0, 0, 5]]))
    put(root / "private.log")
    for recipient, opts, names in [
            ("backup", dict(modules=["ewha"]), {"manifest.json", "IC0000_ewha.fits"}),
            ("export", dict(export=name), {name})]:
        receipt, rejected = copy.proposal(root, run, recipient, **opts)
        assert set(receipt["files"]) == names and "private.log" in rejected
        dest = tmp_path / recipient
        copy.transfer(root, dest, run, recipient, receipt, **opts)
        assert {p.name for p in (dest / "payload").iterdir()} == names
    with pytest.raises(ValueError, match="regional export"):
        copy.proposal(root, run, "export", export="IC0000_ewha.fits")
    with pytest.raises(ValueError):
        copy.allowed(run, "export", export="../IC0000_HII.fits")
