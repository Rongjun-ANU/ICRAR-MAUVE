# Model package compatibility

The [loader](../src/sigmango/models/compatibility.py) prepares one
private runtime for a batch of spectra. The [regular gas module](combined-models.md)
uses both packages. Stellar mass and EW can run independently of them.

| Distribution | Files checked with SHA-256 | Grid used by SIGMAnGO |
| --- | --- | --- |
| `pyqz==0.8.4.0` | Four Python files and one CSV | MAPPINGS V, plane parallel, Pk 5.0, infinite κ, sampling 2 |
| `NebulaBayes==0.9.9` | Nine Python files and one compressed FITS file | Built-in HII table, HDU 1, with float64 axes in the order log U, log P/k, 12 + log O/H |

The loader checks the distribution version before reading any model
code. The pyqz module itself reports `0.8.4`. The extra zero belongs
to its distribution version. If a file is missing or a digest changes,
the error names the package and file. A different release or local
patch needs a new reference comparison before changing the pins.

The runtime uses the bytes it checked. It copies only those files and
loads them under a unique module name. Existing public imports and
the Python search path stay intact. Leaving the context removes the
temporary package and its module registrations, including when a fit
raises an exception. Keep the package and any models it creates inside
the context.

- The [pyqz transformations](../src/sigmango/models/_pyqz_compat.py)
  adapt Python 2 syntax, imports, NumPy types and contour extraction.
  The four adapted files match the frozen P0 runtime byte for byte.
  The multivariate KDE requires `statsmodels.api`.
- The NebulaBayes copy calls the current NumPy and SciPy integration
  functions locally. It has a private logger. An upper-limit calculation
  restores the caller's division warning policy. The original adapter
  changed shared NumPy and SciPy symbols and the root logger.
- The pyqz grid and the NebulaBayes HII grid match the P0 digests.
  The nine NebulaBayes source hashes were first pinned in P5.19 and
  checked against the installed distribution record.

## Using the runtime

With the ICRAR environment active and `src` on the Python path, the
following reads the two grids. Open each runtime once per batch.

```python
from sigmango.models.compatibility import make_hii_model, model_runtime

with model_runtime("pyqz") as qz:
    grid, columns, metadata = qz.get_grid(
        "[NII]/[SII]+;[OIII]/[SII]+", Pk=5., kappa=float("inf"),
        struct="pp", sampling=2,
    )
    assert grid.shape == (153, 7)

lines = ["Hbeta", "OIII5007", "Halpha", "NII6583", "SII6716", "SII6731"]
with model_runtime("NebulaBayes") as nebula:
    model = make_hii_model(nebula, lines, interpd_grid_shape=(40, 20, 160))
    assert model.Interpd_grids.shape == (40, 20, 160)
```

## IC3392 comparison

The [comparison script](../scripts/check_model_compatibility.py) uses
the saved [six-line inputs](model-inputs.md) from P5.18. Both models use
corrected fluxes and errors and include bins outside HII and SF.
The original inference and result extraction routines stay fixed so
the comparison measures the effect of changing the package loader.

For pyqz the comparison uses the historical bins first and the remaining
bins second. Each band runs in one seeded pass with 800 realisations,
seed 20260823 and one process. The reference is the full P5.18 result
in execution order. The test checks the bin IDs and random state too.

For NebulaBayes the check runs the original adapter in a separate Python
process. Both fits use the same Hβ normalisation, no second dereddening,
a uniform prior, linear interpolation and 0.10 grid error. The 19 fields
include the marginal means, sampled modes, 68% interval bounds, flags,
reliability indicators, local maxima and chi-square.

| IC3392 comparison | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Eligible bins | 3,700 | 3,990 |
| Bins outside the historical selection | 1,227 | 1,311 |
| Exact pyqz fields | 9 of 9 | 9 of 9 |
| pyqz `VALID=1` | 3,684 | 3,953 |
| pyqz `VALID=0` | 16 | 37 |
| Exact NebulaBayes fields | 19 of 19 | 19 of 19 |
| Finite NebulaBayes means and modes | 3,700 | 3,990 |
| O/H passes its reliability check | 3,698 | 3,990 |
| log U passes its reliability check | 3,252 | 3,402 |
| log P/k passes its reliability check | 2,404 | 2,638 |
| All three parameters pass | 1,956 | 2,050 |
| Open lower 68% limit on log P/k | 882 | 891 |
| Open upper 68% limit on log U | 1 | 0 |

NebulaBayes `VALID` checks means and modes. The original adapter also
requires finite bounds and a mode outside the grid edge zone for each
parameter's reliability flag. Version 0.9.9 includes the first three
and last four samples of each interpolated axis in that zone. For
example, at 7000 Å the pressure mode lies in this zone for 1,296 bins.
Only 882 of those bins have an open lower pressure bound.

An independent check matched the mode to its axis index and reconstructed
the signed flag from the three edge tests (bits 1, 2 and 4 for O/H,
log U and log P/k) and any open 68% bound (bit 8). The check also
reproduced the per-parameter reliability indicators. The single open
upper log U bound at 7000 Å occurs in a bin with an open lower pressure
bound. Counts of open limits can therefore overlap.

Exact comparisons require the same shape, precision, finite values,
signed zeros, NaN locations and signs of infinities. Neither model
raised a bin exception. The pyqz flags retained their signed 32-bit
values. All 61 files in the two installed package trees retained their
contents and modification times. This step adds no production FITS
extensions. The [pyqz comparison](pyqz.md) and the [NebulaBayes
comparison](nebulabayes.md) check spatial and integrated inference
separately in P5.20A and P5.20B.

## Verification

From the SIGMAnGO directory, use a writable scratch directory for
`TMPDIR`. Run the unit tests for missing, damaged and unsupported
packages, nested contexts, import and fit failures, and real fits.
The private comparisons also require the P0 runtime record and
`P518-IC3392-20261214-v1` in the workspace.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B -m pytest -q tests/unit/test_model_compatibility.py
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_MODEL_RUNTIME_DIR="$(mktemp -d "${TMPDIR%/}/p519-check-XXXXXXXX")"
for band in 7000 8900; do
    for package in pyqz NebulaBayes; do
        python -B -m scripts.check_model_compatibility \
            --workspace "$SIGMANGO_WORKSPACE" --band "$band" --package "$package" \
            --output "$SIGMANGO_MODEL_RUNTIME_DIR/$band-$package.json"
    done
done
python -B -m pytest -q tests/regression/test_runtime_comparisons.py
```

Each comparison creates a new report and refuses to overwrite an
existing one. The regression tests recheck input digests, runtime
identities, bin order and comparison counts without rerunning the fits.

To check the saved comparison, use the same source revision and set
`SIGMANGO_MODEL_RUNTIME_DIR="$SIGMANGO_WORK/P519-IC3392-20261214-v1"`
before the regression command. The private directory also contains
`summary.json`, `SHA256SUMS`, the independent interval checks and their
replay script. The script reads reports from a scratch directory. Copy
the two NebulaBayes reports there to repeat the interval check.
