"""Runtime checks for the two optional, version-specific photoionisation packages."""

from hashlib import sha256
from importlib import metadata
import logging
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import integrate

from sigmango.models import compatibility as compat


PACKAGES = ("pyqz", "NebulaBayes")
LINES = ("Hbeta", "OIII5007", "Halpha", "NII6583", "SII6716", "SII6731")


def installed(package):
    try:
        return Path(metadata.distribution(package).locate_file(package))
    except metadata.PackageNotFoundError:
        pytest.skip(f"Optional package {package} absent")


def snapshot(directory):
    return {p.relative_to(directory): (p.stat().st_mtime_ns, sha256(p.read_bytes()).hexdigest())
            for p in directory.rglob("*") if p.is_file()}


def global_state():
    aliases = [(np, ("int", "str", "float", "product", "trapz")),
               (integrate, ("simps", "cumtrapz"))]
    symbols = [(key in vars(mod), vars(mod).get(key)) for mod, keys in aliases for key in keys]
    loggers = [(logger.level, tuple(logger.handlers))
               for logger in (logging.getLogger(), logging.getLogger("NebulaBayes"))]
    return symbols, loggers, np.geterr(), sys.path.copy()


def test_import_needs_no_model_packages_or_legacy_drivers():
    src = Path(__file__).resolve().parents[2] / "src"
    subprocess.run([sys.executable, "-B", "-c", """
import sys
before = set(sys.modules)
from sigmango.models import compatibility
unused = {"model_grid_compat", "model_grid_diagnostics", "pyqz", "NebulaBayes",
          "matplotlib", "pandas", "statsmodels", "contourpy"}
assert not (set(sys.modules) - before) & unused
"""], check=True, env={**os.environ, "PYTHONPATH": str(src)})


def test_unknown_package_does_not_trigger_package_discovery(monkeypatch):
    monkeypatch.setattr(metadata, "distribution", lambda name: pytest.fail(name))
    with pytest.raises(ValueError, match="Unsupported model package"):
        with compat.model_runtime("unknown"):
            pytest.fail("Unknown package loaded")


@pytest.mark.parametrize("package,expected", [("pyqz", "0.8.4.0"), ("NebulaBayes", "0.9.9")])
def test_version_mismatch_precedes_read_or_import(monkeypatch, package, expected):
    monkeypatch.setattr(metadata, "distribution", lambda name: SimpleNamespace(version="99.1"))
    with pytest.raises(compat.ModelCompatibilityError) as error:
        with compat.model_runtime(package):
            pytest.fail("Unknown release loaded")
    assert all(word in str(error.value) for word in (package, expected, "99.1"))


@pytest.mark.parametrize("package", PACKAGES)
def test_missing_package(monkeypatch, package):
    def absent(name):
        raise metadata.PackageNotFoundError(name)

    monkeypatch.setattr(metadata, "distribution", absent)
    with pytest.raises(compat.ModelCompatibilityError, match=f"{package}.*not installed"):
        with compat.model_runtime(package):
            pytest.fail("Missing package loaded")


@pytest.mark.parametrize("package,relative", [
    ("pyqz", "pyqz.py"), ("pyqz", "ref_data/MVgrid_QZ_pp_GCZO_Pk50_kinf_samp_2.csv"),
    ("NebulaBayes", "NB3_Bayes.py"), ("NebulaBayes", "grids/NB_HII_grid.fits.gz"),
])
@pytest.mark.parametrize("damage", ["missing", "changed"])
def test_rejects_changed_code_or_grid_before_import(tmp_path, monkeypatch, package, relative, damage):
    source = installed(package)
    dist = metadata.distribution(package)
    # Build a separate, deliberately incomplete or altered installation.
    clone = tmp_path / package
    for name in compat.FILES[package]:
        (clone / name).parent.mkdir(parents=True, exist_ok=True)
        if name != relative:
            shutil.copyfile(source / name, clone / name)
    if damage == "changed":
        (clone / relative).write_bytes(b"Changed source or grid")
    substitute = SimpleNamespace(version=dist.version, locate_file=tmp_path.joinpath)
    monkeypatch.setattr(metadata, "distribution", lambda name: substitute)
    with pytest.raises(compat.ModelCompatibilityError) as error:
        with compat.model_runtime(package):
            pytest.fail("Damaged package loaded")
    assert relative in str(error.value) and package in str(error.value)
    assert ("SHA-256" if damage == "changed" else "missing") in str(error.value)


@pytest.mark.parametrize("package", PACKAGES)
def test_disposable_runtime_and_cleanup_on_error(tmp_path, monkeypatch, package):
    source = installed(package)
    before = snapshot(source)
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    sentinel = object()
    monkeypatch.setitem(sys.modules, package, sentinel)
    state = global_state()
    with pytest.raises(LookupError, match="stop fit"):
        with compat.model_runtime(package) as outer:
            path = Path(outer.__file__).parent
            assert path.is_relative_to(tmp_path)
            with compat.model_runtime(package) as inner:
                assert inner is not outer and inner.__name__ != outer.__name__
                inner_path = Path(inner.__file__).parent
                assert inner_path != path and inner_path.is_dir()
                assert sys.modules[package] is sentinel
                assert global_state() == state
            assert not inner_path.exists() and path.is_dir()
            raise LookupError("stop fit")
    for module in (inner, outer):
        assert not any(k == module.__name__ or k.startswith(module.__name__ + ".")
                       for k in sys.modules)
    assert not any(tmp_path.iterdir())
    assert not any(str(k).startswith(str(tmp_path)) for k in sys.path_importer_cache)
    assert sys.modules[package] is sentinel
    assert global_state() == state
    assert snapshot(source) == before


@pytest.mark.parametrize("package,dependency", [("NebulaBayes", "scipy.signal"), ("pyqz", "contourpy")])
def test_import_failure_cleans_partial_package(tmp_path, monkeypatch, package, dependency):
    installed(package)
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setitem(sys.modules, dependency, None)
    state = global_state()
    with pytest.raises(compat.ModelCompatibilityError, match=f"Cannot import {package}.*{dependency}"):
        with compat.model_runtime(package):
            pytest.fail("Imported with a missing dependency")
    assert not any(k.startswith(f"_sigmango_{package}_") for k in sys.modules)
    assert not any(tmp_path.iterdir())
    assert not any(str(k).startswith(str(tmp_path)) for k in sys.path_importer_cache)
    assert global_state() == state


def test_pyqz_missing_multivariate_kde_stops_before_fitting(tmp_path, monkeypatch):
    installed("pyqz")
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setitem(sys.modules, "statsmodels.api", None)
    with pytest.warns(UserWarning, match="Statsmodels module not found"):
        with pytest.raises(compat.ModelCompatibilityError, match="statsmodels.api"):
            with compat.model_runtime("pyqz"):
                pytest.fail("Missing multivariate KDE")
    assert not any(tmp_path.iterdir())
    assert not any(k.startswith("_sigmango_pyqz_") for k in sys.modules)


def test_pyqz_pinned_grid_and_seeded_estimate():
    source = installed("pyqz")
    before = snapshot(source)
    state = np.random.get_state()
    try:
        with compat.model_runtime("pyqz") as qz:
            assert qz.__version__ == "0.8.4"
            path = Path(qz.__file__).parent
            assert Path(qz.pyqzm.pyqz_grid_dir) == path / "ref_data"
            diagnostic = "[NII]/[SII]+;[OIII]/[SII]+"
            grid, _, _ = qz.get_grid(diagnostic, Pk=5., kappa=np.inf, struct="pp", sampling=2)
            assert grid.shape == (153, 7)
            np.random.seed(20260823)
            values, names = qz.get_global_qz(
                np.array([[0.567, 0.0284, 0.511, 0.0255, 2.38, 0.119]]),
                ["[NII]", "std[NII]", "[SII]+", "std[SII]+", "[OIII]", "std[OIII]"],
                [diagnostic], qzs=["LogQ", "gas[O]+12"], Pk=5., kappa=np.inf, struct="pp",
                sampling=2, error_pdf="normal", srs=80, KDE_method="multiv",
                KDE_qz_sampling=101j, KDE_do_singles=True, verbose=False, nproc=1,
            )
            record = dict(zip(names, values[0], strict=True))
            assert record["<LogQ{KDE}>"] == pytest.approx(7.370267749, abs=1e-8)
            assert record["<gas[O]+12{KDE}>"] == pytest.approx(8.374295773, abs=1e-8)
            assert record["flag"] == 13 and record["rs_offgrid"] == 0
    finally:
        np.random.set_state(state)
    assert not path.exists() and snapshot(source) == before


def test_nebulabayes_pinned_hii_fit_preserves_host():
    source = installed("NebulaBayes")
    before = snapshot(source)
    state = global_state()
    with compat.model_runtime("NebulaBayes") as nb:
        assert nb.__version__ == "0.9.9"
        path = Path(nb.__file__).parent
        model = compat.make_hii_model(nb, LINES, interpd_grid_shape=(40, 20, 160))
        assert model.Interpd_grids.shape == (40, 20, 160)
        result = model([1., .55, 2.86, .45, .35, .30], [.05, .04, .10, .035, .03, .03],
                       list(LINES), norm_line="Hbeta", deredden=False, prior="Uniform",
                       likelihood_lines=None, verbosity="ERROR")
        modes = result.Posterior.DF_estimates["Estimate"]
        assert modes["12 + log O/H"] == pytest.approx(8.274195, abs=1e-6)
        assert modes["log U"] == pytest.approx(-3.384615, abs=1e-6)
        assert modes["log P/k"] == pytest.approx(6.747369, abs=1e-6)
        assert np.isfinite(result.Posterior.best_model["chi2"])
        # Probe the upstream upper-limit branch that used to force divide="warn".
        # The spatial six-line batch itself requires positive finite fluxes.
        with np.errstate(divide="raise"):
            model([1., .55, 2.86, .45, .35, -np.inf], [.05, .04, .10, .035, .03, .03],
                  list(LINES), norm_line="Hbeta", deredden=False, prior="Uniform",
                  likelihood_lines=None, verbosity="ERROR")
            assert np.geterr()["divide"] == "raise"
        assert global_state() == state
    assert global_state() == state
    assert not path.exists() and snapshot(source) == before
