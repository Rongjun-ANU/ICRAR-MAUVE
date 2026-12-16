"""Load the pinned model code and grids in disposable, private Python packages."""

from contextlib import contextmanager
from hashlib import sha256
from importlib import metadata, util
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from uuid import uuid4

from . import _pyqz_compat


class ModelCompatibilityError(RuntimeError):
    """The selected model cannot run with the installed code or data."""


VERSIONS = {"pyqz": "0.8.4.0", "NebulaBayes": "0.9.9"}
PYQZ_GRID = "ref_data/MVgrid_QZ_pp_GCZO_Pk50_kinf_samp_2.csv"
NB_GRID = "grids/NB_HII_grid.fits.gz"
NB_AXES = ("log U", "log P/k", "12 + log O/H")

# Only files used by the MAUVE recipes. Never copy installed bytecode or
# execute an unverified neighbouring module from the distribution.
FILES = {
    "pyqz": {
        "__init__.py": "654bcee91a4abc68dbbcd2d36887d88a6852811a91e9da6c0ca44d47400b8207",
        "pyqz.py": "71fac51534eac1d32b40a068bfad9491f0c4754cc222b8b2b93d84938efe9cdb",
        "pyqz_metadata.py": "d7fe6c5ae1b54e8f9f1038f9b465621565e903ddeaa54a266283707a9119c9c8",
        "pyqz_tools.py": "2deb6a665831e51505d2538e18163e5a331402aa88a924e9f24f0dac9151755b",
        PYQZ_GRID: "fce11b7545de8396957250ed51d30d9eb12ca37aeaafa35ee6f22bd12668d42a",
    },
    "NebulaBayes": {
        "__init__.py": "3f9e4a200240aad3058f41a48fcd185ca805cf77891b9d679718024e2689a66e",
        "_compat.py": "60b591b33634ed38d42c8a63bdf51256a8857a95204d4abe489f4b269a17928b",
        "_version.py": "5aa641ba01895cf2eb7b745692cd76bf29afc86ca257c831601013d3c1a461be",
        "dereddening.py": "d60a463893eaa3aa49183b3ddb9f5c8e98ab3bb1600b1a9ffc35bfb8e41ea794",
        "NB0_Main.py": "629aeb3f2a6638689c84cda56a7770132b1c40b9e263a4147b543ee825296935",
        "NB1_Process_grids.py": "762688d16d7581e8b0146ddcd92ffd858f06e66d36ff6137bd7b31b7b1d388eb",
        "NB2_Prior.py": "0dfcf17f06bf67e32263e4fac840abefb372e08f848ca57fc330831f241f222f",
        "NB3_Bayes.py": "cf61afa5c7a3bf8cece2ff3614124ec7c8edc5b6e3c1c72cedf17180e4653c96",
        "NB4_Plotting.py": "a2355cd9aabda293ecf4744f1ea4e2824e9568c7b3373d7e0e0e3dca2940c142",
        NB_GRID: "78a400412888ca56a81bc35c9abda12a8192829a2a3db1d5b5cb06373cb4bc81",
    },
}


def _verified_files(package):
    if package not in VERSIONS:
        raise ValueError(f"Unsupported model package {package!r}")
    version = VERSIONS[package]
    try:
        dist = metadata.distribution(package)
    except metadata.PackageNotFoundError as exc:
        raise ModelCompatibilityError(f"{package}=={version} is not installed") from exc
    if dist.version != version:
        raise ModelCompatibilityError(f"Expected {package}=={version}, found {package}=={dist.version}")
    root = Path(dist.locate_file(package))
    files = {}
    for name, expected in FILES[package].items():
        try:
            data = (root / name).read_bytes()
        except OSError as exc:
            raise ModelCompatibilityError(f"{package} file missing or unreadable: {root / name}") from exc
        actual = sha256(data).hexdigest()
        if actual != expected:
            raise ModelCompatibilityError(
                f"{package} SHA-256 mismatch for {name}, expected {expected}, found {actual}"
            )
        files[name] = data
    return files


def _patch_nebulabayes(name, source):
    # Share a standalone logger across the four modules. The upstream setup
    # changes the root level and adds a handler on every import.
    if name == "__init__.py":
        # The module docstring contains a literal TeX citation.
        source = "r" + source.replace(
            "from .NB0_Main import NB_Model, NB_logger",
            "import logging\nNB_logger = logging.Logger(__name__, logging.WARNING)\n"
            "from .NB0_Main import NB_Model",
        )
    if name == "NB0_Main.py":
        source = source.replace(r"\%", "%")
        source = source.replace("NB_logger = _configure_logging()", "from . import NB_logger")
    else:
        source = source.replace('NB_logger = logging.getLogger("NebulaBayes")', "from . import NB_logger")
    if name == "NB3_Bayes.py":
        # All three Simpson calls pass dx and axis by keyword.
        source = source.replace(
            "from scipy.integrate import cumtrapz, simps",
            "from scipy.integrate import cumulative_trapezoid as cumtrapz, simpson as simps",
        )
        source = source.replace(
            'np.seterr(divide="ignore")\n'
            '                log_line_contribution = np.log(line_contribution)  # log base e\n'
            '                np.seterr(divide="warn")',
            'with np.errstate(divide="ignore"):\n'
            '                    log_line_contribution = np.log(line_contribution)',
        )
    aliases = {"float": "float", "int": "int", "str": "str", "product": "np.prod", "trapz": "np.trapezoid"}
    return re.sub(r"\bnp\.(float|int|str|product|trapz)\b", lambda m: aliases[m[1]], source)


@contextmanager
def model_runtime(package):
    """Yield pyqz or NebulaBayes for a batch. Keep all calls inside the context."""
    files = _verified_files(package)
    patch = _pyqz_compat.patch if package == "pyqz" else _patch_nebulabayes
    with TemporaryDirectory(prefix=f"sigmango-{package}-") as tmp:
        directory = Path(tmp) / package
        for name, data in files.items():
            target = directory / name
            target.parent.mkdir(parents=True, exist_ok=True)
            if name.endswith(".py"):
                data = patch(name, data.decode("utf-8")).encode("utf-8")
            target.write_bytes(data)

        # Relative imports use this unique package name, even inside nested
        # runs or a notebook that already imported the public package.
        key = f"_sigmango_{package}_{uuid4().hex}"
        spec = util.spec_from_file_location(key, directory / "__init__.py")
        if spec is None or spec.loader is None:
            raise ModelCompatibilityError(f"Cannot locate the private {package} runtime")
        module = util.module_from_spec(spec)
        sys.modules[key] = module
        try:
            try:
                spec.loader.exec_module(module)
            except Exception as exc:
                raise ModelCompatibilityError(f"Cannot import {package}=={VERSIONS[package]}: {exc}") from exc
            if package == "pyqz" and not hasattr(module, "sm"):
                raise ModelCompatibilityError("pyqz needs statsmodels.api for multivariate KDE")
            yield module
        finally:
            for name in tuple(sys.modules):
                if name == key or name.startswith(key + "."):
                    del sys.modules[name]
            sys.path_importer_cache.pop(str(directory), None)


def make_hii_model(nebula, line_list, *, interpd_grid_shape, interp_order=1, grid_error=0.10):
    """Construct the HII model from table HDU 1 with the original float64 axes."""
    from astropy.table import Table

    path = Path(nebula.__file__).parent / NB_GRID
    grid = Table.read(path, hdu=1).to_pandas()
    for axis in NB_AXES:
        grid[axis] = grid[axis].astype("float64")
    return nebula.NB_Model(grid, grid_params=list(NB_AXES), line_list=list(line_list),
                           interpd_grid_shape=list(interpd_grid_shape), interp_order=interp_order,
                           grid_error=grid_error)
