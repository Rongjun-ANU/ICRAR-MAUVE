"""Local distribution and CLI contracts."""

import json
from hashlib import sha256

import pytest

from examples.synthetic_run import run_example
from sigmango.cli import main
from sigmango.models import compatibility


def test_synthetic_cli(tmp_path, capsys):
    path = run_example(tmp_path / "demo")
    for action in ("validate", "inspect"):
        assert main([action, str(path), "--module", "ewha"]) == 0
        result = json.loads(capsys.readouterr().out)
        assert result["verified"] and result["schema"] == "0.1"
    assert result["images"]["CONT_HA_NPIX"] == ["int32", 1, 3]
    doc = json.loads(path.read_text())
    assert "src/sigmango/pipeline.py" in doc["provenance"]["sources"]
    doc["provenance"]["schema"] = "99.0"
    path.write_text(json.dumps(doc))
    with pytest.raises(SystemExit) as exc:
        main(["validate", str(path), "--module", "ewha"])
    assert exc.value.code == 2 and "Unsupported FRESH-1 schema" in capsys.readouterr().err


def test_resource_identity(tmp_path):
    inventory = tmp_path / "inventory.csv"
    inventory.write_text("path,kind,sha256\nresources/new_redshifts,table," +
                         sha256(b"ok").hexdigest() + "\n")
    args = ["resources", str(inventory), "--resources", str(tmp_path)]
    with pytest.raises(SystemExit):
        main(args)
    table = tmp_path / "new_redshifts"
    table.write_bytes(b"ok")
    assert main(args) == 0
    table.write_bytes(b"changed")
    with pytest.raises(SystemExit):
        main(args)


def test_optional_grid_missing(monkeypatch):
    def missing(package):
        raise compatibility.metadata.PackageNotFoundError(package)

    monkeypatch.setattr(compatibility.metadata, "distribution", missing)
    with pytest.raises(compatibility.ModelCompatibilityError, match="not installed"):
        with compatibility.model_runtime("pyqz"):
            pytest.fail("Missing grid should fail before use")
