"""The reference audit uses tiny synthetic FITS files, never private data."""

import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from scripts import inventory


CUBE = "DEMO_1"
TRANSFER = "synthetic"
RUN = Path("ngist/v3tk_v7.6.8_7000") / CUBE
GAS = RUN / f"{CUBE}_gas_BIN_maps.fits.gz"


def image(path, cards=()):
    primary = fits.PrimaryHDU()
    primary.header.add_history("first")
    primary.header.add_history("second")
    extension = fits.ImageHDU(np.ones((2, 3), dtype=np.int16), name="TEST")
    for card in cards:
        extension.header.append(card)
    fits.HDUList([primary, extension]).writeto(path, overwrite=True)


def record(root):
    folder = root / "references" / TRANSFER
    folder.mkdir(exist_ok=True)
    files = []
    for parent, role in (("ngist", "ngist"), ("references/further", "legacy"),
                         ("cubes/v3tk", "observed")):
        for path in sorted((root / parent).rglob("*")):
            if not path.is_file() or path.name.startswith("."):
                continue
            raw = path.read_bytes()
            files.append(dict(path=path.relative_to(root).as_posix(), role=role, source="local",
                              local=path.name, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
    (folder / "manifest.json").write_text(json.dumps(dict(id=TRANSFER, files=files)))
    (folder / "SHA256SUMS").write_text("".join(f"{r['sha256']}  {r['path']}\n" for r in files))


@pytest.fixture()
def sample(tmp_path):
    root = tmp_path / "workspace"
    for branch, suffix, degree in [("v3tk_v7.6.8_7000", "", 12),
                                   ("v3tk_v7.6.8_7000", "_SFH16", 16),
                                   ("v3tk_v7.6.8", "", 23)]:
        name = CUBE + suffix
        ngist = root / "ngist" / branch / name
        legacy = root / "references/further" / branch / name
        ngist.mkdir(parents=True)
        legacy.mkdir(parents=True)
        lmax = 8900 if degree == 23 else 7000
        (ngist / "CONFIG").write_text(
            f"GENERAL:\n  RUN_ID: {name}\nSFH:\n  LMAX: {lmax}\n  MDEG: {degree}\n")
        (ngist / "LOGFILE").write_bytes(b"\xffopaque\n")
        image(ngist / f"{name}_sfh-weights.fits")
        image(ngist / f"{name}_SFH_maps.fits")
        image(legacy / f"{name}_spatial_binning_maps_further.fits")
        if not suffix:
            for product in ("mask", "kin_maps", "SPATIAL_BINNING_maps", "gas_spaxel_maps", "CONTcube"):
                image(ngist / f"{name}_{product}.fits")
            image(ngist / f"{name}_gas_BIN_maps.fits.gz")
            for product in ("gas_bin_maps", "proxy_EW_maps"):
                image(legacy / f"{name}_{product}_further.fits")
    cubes = root / "cubes/v3tk"
    cubes.mkdir(parents=True)
    image(cubes / f"{CUBE}_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk.fits.gz")
    record(root)
    (root / RUN / "._CONFIG").write_bytes(b"AppleDouble")
    return root


def audit(root):
    return inventory.build_inventory(root, TRANSFER, CUBE)


def by_path(report, path):
    return next(r for r in report["files"] if r["path"] == str(path))


def test_stable_reference_and_report(sample, tmp_path):
    report = audit(sample)
    assert report == audit(sample)
    assert len(report["files"]) == 32
    assert {r["status"] for r in report["files"]} == {"ok"}
    assert sum(r["role"] == "observed_cube" for r in report["files"]) == 1
    refit = [r for r in report["files"] if r["variant"] == "SFH16"]
    assert {r["role"] for r in refit} == {"config", "run_log", "sfh_maps", "sfh_weights", "mass_reference"}
    assert all(r["run"] == "7000" and r["cube"] == CUBE for r in refit)
    gas = by_path(report, GAS)
    assert gas["keyword"] == "" and gas["role"] == "gas_bin"
    assert gas["consumer"].startswith("SFR+Z.py") and gas["hdus"] == 2
    assert gas["sha256"] == hashlib.sha256((sample / GAS).read_bytes()).hexdigest()
    assert len(report["repeated_keywords"]) == 26
    assert all(k["kind"] == "commentary" for k in report["repeated_keywords"])
    out = tmp_path / "audit"
    inventory.write_report(report, out)
    assert json.loads((out / "manifest.json").read_text()) == report
    with (out / "inventory.csv").open() as stream:
        assert len(list(csv.DictReader(stream))) == 32
    for line in (out / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ")
        assert digest == hashlib.sha256((out / name).read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):
        inventory.write_report(report, out)


def test_missing_empty_invalid_and_same_length_change(sample):
    (sample / GAS).unlink()
    (sample / RUN / "CONFIG").write_bytes(b"")
    (sample / RUN / "LOGFILE").write_bytes(b"\xffOpaque\n")
    damaged = RUN / f"{CUBE}_SFH_maps.fits"
    path = sample / damaged
    path.write_bytes(path.read_bytes()[:-2880])
    r = audit(sample)
    assert by_path(r, GAS)["status"] == "missing"
    assert by_path(r, RUN / "CONFIG")["status"] == "empty"
    changed = by_path(r, RUN / "LOGFILE")
    assert changed["status"] == "mismatched" and changed["bytes"] == changed["expected_bytes"]
    assert by_path(r, damaged)["status"] == "unreadable"
    assert (sample / RUN / "LOGFILE").read_bytes() == b"\xffOpaque\n"


def test_competing_files_and_keywords(sample):
    sibling = (sample / GAS).with_suffix("")
    sibling.write_bytes(gzip.decompress((sample / GAS).read_bytes()))
    other = sample / RUN / f"{CUBE}_try_one_gas_bin_maps.fits"
    image(other)
    r = audit(sample)
    rows = [a for a in r["files"] if a["run"] == "7000" and a["role"] == "gas_bin"]
    assert len(rows) == 3
    assert {a["keyword"] for a in rows} == {"", "try_one"}
    assert all(a["status"] == "ambiguous" for a in rows)
    assert "compressed_counterpart" in by_path(r, GAS)["issues"]
    assert "repeated_keyword" in by_path(r, GAS)["issues"]
    assert by_path(r, other.relative_to(sample))["source"] == "unrecorded"


def test_missing_from_both_lists_config_drift_and_duplicate_card(sample):
    (sample / GAS).unlink()
    cfg = sample / RUN / "CONFIG"
    cfg.write_text(cfg.read_text().replace("MDEG: 12", "MDEG: 16"))
    path = RUN / f"{CUBE}_mask.fits"
    image(sample / path, [("CHECKME", 1), ("CHECKME", 2)])
    record(sample)
    r = audit(sample)
    assert any(a["status"] == "missing" and a["role"] == "gas_bin" for a in r["files"])
    assert by_path(r, RUN / "CONFIG")["status"] == "mismatched"
    assert any(k["keyword"] == "CHECKME" and k["hdu"] == 1 and k["kind"] == "conflicting"
               for k in r["repeated_keywords"])
    assert by_path(r, path)["status"] == "review"


def test_corrupt_compression_and_duplicate_config_key(sample):
    f = sample / GAS
    f.write_bytes(f.read_bytes()[:-7])
    cfg = sample / RUN / "CONFIG"
    cfg.write_text(cfg.read_text() + "  MDEG: 12\n")
    record(sample)
    report = audit(sample)
    assert by_path(report, GAS)["status"] == "unreadable"
    assert by_path(report, RUN / "CONFIG")["status"] == "unreadable"


def test_invalid_transfer_records(sample):
    folder = sample / "references" / TRANSFER
    sums = folder / "SHA256SUMS"
    sums.write_text(sums.read_text() + sums.read_text().splitlines()[0] + "\n")
    with pytest.raises(ValueError):
        audit(sample)
    record(sample)
    manifest = folder / "manifest.json"
    data = json.loads(manifest.read_text())
    data["files"][0]["path"] = "../outside"
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        audit(sample)


def test_replacement_is_not_a_second_existing_file(sample):
    stored = sample / GAS
    sibling = stored.with_suffix("")
    sibling.write_bytes(gzip.decompress(stored.read_bytes()))
    stored.unlink()
    report = audit(sample)
    assert by_path(report, GAS)["status"] == "missing"
    replacement = by_path(report, sibling.relative_to(sample))
    assert replacement["status"] == "unverified"
    assert replacement["issues"] == ["unlisted"]


def test_unlisted_and_unreadable_cases(sample, monkeypatch):
    new = sample / RUN / "unexpected.dat"
    new.write_bytes(b"other")
    original = inventory.digest

    def deny_gas(path):
        if path == sample / GAS:
            raise PermissionError()
        return original(path)

    monkeypatch.setattr(inventory, "digest", deny_gas)
    report = audit(sample)
    assert by_path(report, GAS)["status"] == "unreadable"
    extra = by_path(report, new.relative_to(sample))
    assert extra["status"] == "unverified" and "unexpected_role" in extra["issues"]


def test_cli_guards_and_partial_report(sample, tmp_path, monkeypatch):
    args = ["inventory.py", "--workspace", str(sample), "--transfer", TRANSFER,
            "--cube", CUBE, "--output"]
    for unsafe in (sample / RUN / "audit", sample / "references" / TRANSFER / "audit"):
        monkeypatch.setattr(sys, "argv", args + [str(unsafe)])
        with pytest.raises(SystemExit) as exc:
            inventory.main()
        assert exc.value.code == 2 and not unsafe.exists()
    out = tmp_path / "private"
    monkeypatch.setattr(sys, "argv", args + [str(out)])
    (sample / GAS).unlink()
    assert inventory.main() == 1
    with (out / "gaps.csv").open() as stream:
        assert [r["status"] for r in csv.DictReader(stream)] == ["missing"]
    with pytest.raises(SystemExit):
        inventory.main()
