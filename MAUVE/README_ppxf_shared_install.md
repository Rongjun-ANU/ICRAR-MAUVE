# Using standalone pPXF on Setonix

Project **pawsey1308** · 18 December 2026 · Python 3.11.18 · pPXF 9.6.2 · CapFit 3.0.2

Use `ppxfenv1308` for standalone fits. Existing MAUVE nGIST jobs continue to use `ngistenv1308` with pPXF 9.4.5. Record the wrapper and package versions with your results. The [pPXF changelog](https://pypi.org/project/ppxf/9.6.2/#changelog) explains the changed default linear solver and LOSVD penalty.

## 1. Start here

On Setonix, use a Bash login shell. Add the export to your Bash startup file if you want it in future sessions. The wrapper loads `pawseyenv/2026.11 singularity/4.3.5-slurm`.

```bash
export PATH=/software/projects/pawsey1308/bin:$PATH
mkdir -p "/scratch/pawsey1308/$USER/ppxf-work"
cd "/scratch/pawsey1308/$USER/ppxf-work"
command -v ppxfenv1308
ppxfenv1308 python -c 'import ppxf; print(ppxf.__version__, ppxf.__file__)'
```

Expect `9.6.2` under `/ppxfenv1308/lib/python3.11/site-packages/ppxf/`. No personal installation is required. Use login nodes for setup and light checks. Submit spectral workloads through Slurm.

| Goal | Command |
|---|---|
| Start Python | `ppxfenv1308 python` |
| Enter the activated environment | `ppxfenv1308 shell` |
| Run a script in the current scratch folder | `ppxfenv1308 python -u fit.py` |
| Check dependencies | `ppxfenv1308 python -m pip check` |
| Save a version inventory | `ppxfenv1308 python -m pip list --format=freeze > versions.txt` |
| Read the installed test | `cat /software/projects/pawsey1308/ppxf/check_ppxf.py` |

In the shell the prompt can say `Singularity>`. Use `which python` to identify the interpreter and `exit` to leave. The following imports are ordinary Python.

```python
import ppxf
import ppxf.ppxf_util as util
import ppxf.sps_util as lib
from ppxf.ppxf import ppxf as fit
print(ppxf.__version__)
```

## 2. File locations

| Host path | Inside the wrapper |
|---|---|
| `/software/projects/pawsey1308` | `/work` (read-only bind) |
| `/scratch/pawsey1308` | Same path, subject to normal permissions |
| `containers/ppxf-9.6.2.sqfs` under the project | `/ppxfenv1308` (read-only environment) |
| `/software/projects/pawsey1308/$USER/ppxf-9.6.2` | `/personal` in personal mode only |
| `/scratch/pawsey1308/$USER/ppxf-9.6.2` | Container home, cache and temporary directories |

Work from scratch. Use absolute paths for data. The wrapper uses a clean environment and a scratch HOME. Pass settings on the command line or with `ppxfenv1308 env MY_SETTING=value python fit.py`. New files default to private permissions. Save important results and environment records in persistent storage before scratch expiry. Matplotlib uses the Agg backend. Use `plt.savefig("fit.png")`.

## 3. First fit and a Slurm check

The installed test is a complete executable example. Copy it to your own scratch directory for experiments. The supplied Slurm job runs two concurrent copies of the original test.

```bash
B=/software/projects/pawsey1308
cp -n "$B/ppxf/check_ppxf.py" example_fit.py
sbatch "$B/ppxf/verify.slurm"
```

Inspect `slurm-JOBID.out` and `sacct -j JOBID --format=JobID,State,ExitCode` using the returned number. Expect two `PASS` lines and a successful exit. The test creates two artificial absorption templates, combines them with weights 0.65 and 0.35 and fits a separate gas line. The velocity scale is 30 km/s per pixel. Stars have (V, σ) = (120, 90) km/s and gas has (−60, 60) km/s. The test also checks the integrated line, FITS readback, logarithmic rebinning and plotting. It writes no permanent science products.

For your own file, save this as `fit.slurm` in the same directory as `example_fit.py`.

```bash
#!/bin/bash -l
#SBATCH --account=pawsey1308
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --output=fit-%j.out
set -eo pipefail
export PATH=/software/projects/pawsey1308/bin:$PATH
cd "$SLURM_SUBMIT_DIR"
srun -n 1 -c 4 ppxfenv1308 python -u example_fit.py
```

Run `sbatch fit.slurm`. For production select an appropriate partition, time and memory after benchmarking. Match the step CPU request to the allocation. The wrapper sets OpenMP, MKL and OpenBLAS to one thread. A single fit does not distribute independent spectra over CPUs. For multiple spectra, size your worker pool to the allocation and measure peak memory. Use distinct output files per task.

## 4. An observed SDSS spectrum and stellar templates

The package includes the NGC 3522 spectrum and upstream examples. The E-MILES grid used by the example is a separate download. Some upstream scripts try to write to the installed package directory. Keep the model in your own writable directory. Review [the pPXF data repository](https://github.com/micappe/ppxf_data) and model attribution requirements before using it.

Run these steps from a fresh scratch work directory on a login node. The only edit to the example redirects its model path.

```bash
pkg=$(ppxfenv1308 python -c 'import pathlib,ppxf; print(pathlib.Path(ppxf.__file__).parent)')
ppxfenv1308 cat "$pkg/examples/ppxf_example_kinematics_sdss.py" > sdss-original.py
sed "s@ppxf_dir / 'sps_models' / basename@__import__('pathlib').Path(basename)@" sdss-original.py > sdss.py
curl -fLsS --retry 2 -o spectra_emiles_9.0.npz https://raw.githubusercontent.com/micappe/ppxf_data/main/spectra_emiles_9.0.npz
echo '6a1b1a70db4d95f67afe0adbe254f111eb2b50412b9f311714c54ffba18c6f0e  spectra_emiles_9.0.npz' | sha256sum -c -
```

If the checksum differs, verify the model revision before proceeding. Replace `example_fit.py` with `sdss.py` in the job above. Compare with `ppxfenv1308 cat "$pkg/examples/ppxf_python_reference_output.txt"`. The reported velocity is relative to the example's initial redshift.

For population fits, inspect `ppxf_example_population_gas_sdss.py` in the same examples directory. Prepare your own model path as above. A typical template preparation step is

```python
import numpy as np
import ppxf.sps_util as lib
sps = lib.sps_lib("spectra_emiles_9.0.npz", velscale, fwhm_gal)
reg_dim = sps.templates.shape[1:]
templates = sps.templates.reshape(sps.templates.shape[0], -1)
```

Here `velscale` and `fwhm_gal` must come from your spectrum. Match the instrumental resolution, wavelength frame, sampling and noise treatment to your data. Supply the template and galaxy wavelength grids to the fit and mask invalid pixels. Retain `reg_dim` for the population grid. Separate gas columns before reshaping stellar weights. Check the SSP normalization and mass convention before deriving masses. The synthetic weights test has no physical M/L calibration.

## 5. Personal extensions (D2)

D1 remains available whenever you call `ppxfenv1308 python`. For D2 choose one of the following. Creation needs a personal project directory owned by you and, for Conda, package download access. Create on the login node. Names start with a letter or digit and may include underscores or hyphens.

```bash
# Small venv using the shared interpreter and system packages
ppxfenv1308 create analysis

# Or a genuine Conda prefix with its own matching Python and pip
ppxfenv1308 create-conda research
```

The venv uses `--system-site-packages`. Conda uses a `.pth` file to append the shared Python 3.11 packages after its own. The Conda solver does not track the inherited scientific stack. Keep the interpreter fixed. Both modes use the same pPXF files until a personal package shadows them.

```bash
ppxfenv1308 run research python -m pip install colorama==0.4.6
ppxfenv1308 run research python -c 'import sys,colorama,ppxf; print(sys.prefix,colorama.__file__,ppxf.__file__)'
ppxfenv1308 run research python -m pip check
ppxfenv1308 run research shell
```

Use `exit` to return. Substitute `analysis` to use the venv. In Slurm replace the final command with `srun -n 1 -c 4 ppxfenv1308 run research python -u example_fit.py`. Re-enter with the wrapper every time so that `/personal` and the shared packages are mounted. A personal Conda prefix is real but depends on the shared image for inherited packages. Use a fully independent environment for incompatible Python, NumPy, CapFit or pPXF versions. Avoid installing packages into D1.

## 6. Troubleshooting

- **Command missing** — restore PATH and use a Bash login shell. Check the project group with `id -nG`.
- **Permission denied** — check project membership, your scratch root and personal directory ownership. Ask the maintainer to check image and directory access. Keep the production image read-only.
- **Wrong version** — print `sys.executable` and `ppxf.__file__`. Check for a local `ppxf.py` and personal overrides.
- **Read-only filesystem** — save plots, templates and outputs in scratch. Use a personal environment for extra packages.
- **Slurm CPU mismatch** — specify the same CPU count explicitly in the batch request and `srun`. Inspect the allocation if memory changed the effective CPU count.
- **Environment already exists** — run it with `run NAME` or choose a fresh name. Creation refuses to overwrite an existing prefix.
- **Missing templates** — stage the model before submitting and change the example path. A working import does not install every SSP model.

## 7. Fit the existing nGIST templates without downloading models

Use `ppxf_Setonix_shared_templates.ipynb` and `ppxf_notebook.slurm` in the project docs. The first Markdown cell explains kernel activation. The shared scientific image has no Jupyter kernel. Once per user, create a personal extension and install the notebook tools. Skip these two commands if you already have this extension.

```bash
ppxfenv1308 create ppxfnotebook
ppxfenv1308 run ppxfnotebook python -m pip install ipykernel==7.4.0 nbclient==0.11.0 nbformat==5.11.1
```

Run from a fresh scratch directory. The Slurm script activates the extension automatically. For an interactive session use `ppxfenv1308 run ppxfnotebook shell` and a frontend launched inside that environment on an allocated node. Always check `sys.executable` in the kernel.

```bash
mkdir -p "/scratch/pawsey1308/$USER/ppxf-work"
cd "/scratch/pawsey1308/$USER/ppxf-work"
docs=/software/projects/pawsey1308/docs
cp -n "$docs/ppxf_Setonix_shared_templates.ipynb" .
sbatch "$docs/ppxf_notebook.slurm"
```

Open `ppxf-executed-JOBID.ipynb` after the job completes. The test uses a mock galaxy and 40 real SSP spectra from `/work/ngist_supplementary_public/ngistTutorial/spectralTemplates/` inside the wrapper.

| Directory | SSP files and age × metallicity grid |
|---|---|
| `EMILES_baseFe` | 636 (53 × 12) |
| `EMILES_baseFe_safe` | 477 (53 × 9) |
| `EMILES_baseFe_EMLINES` | 40 (10 × 4) |
| `MILES` | 583 (53 × 11) |
| `MILES_safe` | 477 (53 × 9) |
| `MILES_EMLINES` | 40 (10 × 4) |

The MILES files span 3540.5–7409.6 Å. E-MILES spans 1680.2–49999.4 Å. Both sample at 0.9 Å. These limits describe stored wavelengths. Resolution and model reliability depend on the fitted region. For a range extending to 8900 Å choose E-MILES.

The reduced folders contain subsets of the parent spectra. `EMLINES` provides stellar continua for line fitting. Gas lines require their own templates. Read the FITS spectra with Astropy, match the instrumental resolution, log-rebin and pass the resulting columns to pPXF. The `sps_lib` example in section 4 uses an NPZ archive with model metadata. Download that archive only when you specifically need that model product or want to reproduce that example.

For the build record, see `20261218 Setonix Shared pPXF Installation Guide.md` beside this guide.
