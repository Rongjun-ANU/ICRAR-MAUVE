# Install the local candidate

Use CPython 3.13. The reference and local tests use 3.13.3 on macOS
arm64. Other Python minors and platforms have no test evidence here.
Start in the unpacked source archive, set VIRTUAL_ENV_ROOT to an
unused absolute path outside the source and create a new environment.

```sh
python3.13 -m venv "$VIRTUAL_ENV_ROOT/sigmango-rc1"
. "$VIRTUAL_ENV_ROOT/sigmango-rc1/bin/activate"
python -m pip install -e .
python -m pip check
sigmango --version
sigmango --help
example="$PWD/examples/synthetic_run.py"
cd "$VIRTUAL_ENV_ROOT"
python "$example" synthetic
```

For a wheel, set DIST to the directory containing the local file and
use a separate fresh environment.
For offline installation, make the pinned build backend, editable helper
and dependency wheels available via PIP_FIND_LINKS with PIP_NO_INDEX=1.

```sh
python3.13 -m venv "$VIRTUAL_ENV_ROOT/sigmango-wheel"
. "$VIRTUAL_ENV_ROOT/sigmango-wheel/bin/activate"
python -m pip install "$DIST/sigmango-0.1.0rc1-py3-none-any.whl"
python -m pip check
cd "$VIRTUAL_ENV_ROOT"
python -m sigmango.synthetic_run wheel-demo
```

Both commands create a new artificial IC0000 workspace and print the
manifest path. The two pixels in bin 0 share mean observed Hα flux 4.
Bin 5 has flux 10. A flat continuum of 2 per Å in the same scaled units
gives **2, 2, 5 Å**. The example checks the reopened flux, continuum,
EW and **30, 30, 15** sample counts. Expect one IC0000_ewha.fits beside
manifest.json. Timestamps and checksums can differ between builds.

```sh
m=wheel-demo/work/builds/demo/v3tk_v7.6.8_7000_SIGMAnGO/IC0000/manifest.json
sigmango validate "$m" --module ewha
sigmango inspect "$m" --module ewha
```

## D13 and the Python API

The import graph starts with Galaxy, FITS I/O, survey selection and
workflow planning. They import NumPy 2.2.6, Astropy 7.0.2 and PyYAML 6.0.2.
PyNeb runs inside the plasma calculation. Stellar templates use SciPy
and pPXF, photometry uses speclite and grid solvers load separately.
The base also runs continuum EW. No survey path or model is needed to import.
The wheel carries products.yaml and the two D10 YAML contracts. Settings
are Python defaults in sigmango.config. Each real fit supplies its own CONFIG.

```python
from sigmango import Galaxy, Layout, Run, RunPlan, plan_run, build_run
from sigmango import load_schema, read_fresh, export_region
from sigmango.config import StellarSettings, GasSettings
assert load_schema().version == "0.1"
```

See [recipes](recipes.md) for file selection, read_fresh and Galaxy.export.
Galaxy reads ARCHIVE-1. For plans from Python pass the resource directory
as the third argument of Layout.from_workspace. For calculations install
the appropriate extras from an unpacked candidate using
`python -m pip install '.[stellar]'` or
`python -m pip install '.[plasma,grids]'` in a separate environment.
Gas needs both plasma and grids. Pins follow the ICRAR runtime inventory
20261214-v1. A clean base install does not qualify scientific calculations.

## Local resources and permissions

Use only authorised copies. No listed resource is distributed.
The full P0 reference set can be checked before use with
`sigmango resources "$INVENTORY" --resources "$SIGMANGO_RESOURCES"`.
Use the trusted legacy-pipeline 20261214-v1 inventory.csv with its
independent SHA256SUMS. The check compares file bytes including each
template and both redshift aliases. It skips the diagnostic PNG.
Plan checks presence for the selected subset. Build records input hashes.
A changed table requires a new reviewed inventory and comparison.

| Input | Permitted local source and identity | Licence evidence |
| --- | --- | --- |
| E-MILES, BaSTI+Chabrier.dat, lsf_MILES, lsf_MUSE-WFM-MILES | P0 snapshot above, per-file SHA-256. CONFIG selects library and both LSF names | Redistribution unconfirmed |
| new_redshifts and .txt, MAUVE_Inclination.dat | Same P0 inventory, dimensionless z and degrees | Private survey tables |
| PyNeb lookup and Peng2026 interpolation FITS | Same inventory, atomic data and model_dependencies.json in runtime 20261214-v1 | Redistribution unconfirmed |
| pyqz 0.8.4.0 and NebulaBayes 0.9.9 | Installed distributions, grid and code hashes in sigmango.models.compatibility.FILES | Package metadata says GNU GPL and MIT respectively. Separate grid rights unverified |
| Bessell R and PyNeb data | speclite 0.20 and PyNeb 1.1.30, runtime model_dependencies.json and atomic_data.csv | speclite metadata says BSD. Data redistribution unconfirmed |
| Native inputs, wiki catalogue and member segmentation | Authorised survey workspace. Match run and manifest digests, use D10 source records for survey tables | Private, excluded. D10 assembly stays in the development checkout |

For local maintenance run `python -m pytest -q -rs` in the full development
checkout with ICRAR. In a separate tooling environment run
`python -m build` and `python -m twine check dist/*` with a new output
directory. Verify contents and rerun both examples before replacing a candidate.
