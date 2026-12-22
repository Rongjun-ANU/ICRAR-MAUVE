# Spatial model inputs

The private gas build prepares two sets of six-line spectra. Each row
represents one spatial `BINID`, even when a bin contains pixels in both
HII and SF. The two existing input masks and the gas manifest describe
the eligible pixels and bin counts. The private comparison files retain
the numerical inputs. The P5.18 files contain the input masks. The
[P5.20D files](combined-models.md) also contain the fitted parameters
and their flags.

## Eligibility and line order

The [input routines](../src/sigmango/models/inputs.py) use the following
column order for both fluxes and 1σ errors in 10⁻²⁰ erg s⁻¹ cm⁻².

| Index | Native line | Model line |
| ---: | --- | --- |
| 0 | `HB4861` | Hβ |
| 1 | `OIII5006` | [O III] 5007 |
| 2 | `HA6562` | Hα |
| 3 | `NII6583` | [N II] 6583 |
| 4 | `SII6716` | [S II] 6716 |
| 5 | `SII6730` | [S II] 6731 |

Each pixel must satisfy `KEEP` and `VALID_BIN` and have finite positive
fluxes and errors in all six lines. No additional S/N, BPT or region
selection enters the full aperture. The SFR-only Hα substitution has
no role here.

- `MODEL_CORR_INPUT_OK` uses the Calzetti-corrected pairs for pyqz and
  NebulaBayes. The pyqz adapter sums [S II] and combines the errors in
  quadrature. The NebulaBayes adapter receives the lines separately and
  normalises to Hβ with its denominator uncertainty.
- `MODEL_RAW_INPUT_OK` uses observed pairs for JY22. With these inputs
  the two log ratios involving [N II] and [S II] share an Hα error
  contribution. The [O III]/Hβ ratio uses a separate denominator.

Since gas schema 0.6, the [writer and reader](../src/sigmango/io/fresh.py)
recover both masks from the full signed status images. The corrected
selection must equal both `NB_VALID != -99` and `PYQZ_VALID != -99`.
The observed selection must equal `JY22_VALID != -99`. The models can
disagree about success. Status 0 still counts as eligible. The writer
compares every pixel with the independent checks before writing and
after reopening. A partial comparison file retains the input mask for
any selection that lacks a status image. Earlier files use their stored
masks. Use `gas.masks[name]` in all cases.

The [native measurement stage](../src/sigmango/nebular/lines.py) computes
the bin means once on `spatial_binning.BINID`. It preserves individual
missing samples and applies the spatial mask. The model stage checks the
remaining pixels against the first eligible pixel in row-major order,
with the original relative and absolute tolerances of 10⁻¹⁰ and 10⁻¹².
A discrepancy identifies the line, flux or error and BINID. The input
error describes the binned measurement and receives no further scaling
by pixel count.

## Preserving the historical calculation

The canonical inputs have strictly ascending bin IDs, including zero
where available. The row map gives the spectrum index at each eligible
pixel and −1 elsewhere. The historical selection intersects each input
mask with `HII | SF`. A bin with any historical pixels qualifies once.
The full and historical pixel counts remain separate.

The original pyqz adapter initialises the random generator once per
batch. A global sort of the expanded sample would move historical bins
along that sequence. `inputs.for_method("pyqz")` returns the ascending
historical IDs followed by the ascending additional IDs. The adapter
receives both groups in one pass, using seed 20260823, 800 draws and one
process. The row map changes with the order. The other two adapters use
the ascending canonical order.

`batch.broadcast(results)` returns one map per result, including the
native signed flag width. Unevaluated pixels carry NaN for measurements
and −99 for integer diagnostics. A model can evaluate a bin and return
`VALID=0`. A missing pixel within that bin still retains the unevaluated
fill. Use `VALID` and the input mask to identify the attempted fits.

## IC3392 results

| Quantity | 7000 | 8900 |
| --- | ---: | ---: |
| Eligible pixels | 91,418 | 91,232 |
| Historical HII or SF pixels | 18,321 | 18,029 |
| Additional pixels | 73,097 | 73,203 |
| Eligible bins | 3,700 | 3,990 |
| Historical bins | 2,473 | 2,679 |
| Additional bins | 1,227 | 1,311 |
| Historical bins displaced by a single global sort | 2,113 | 2,255 |

For these two runs the raw and corrected selections have identical
support. Their flux and error columns differ. The independent synthetic
tests include distinct raw and corrected selections, shared bins, empty
apertures, sparse IDs, partial pixel loss and large signed flags.

Both runs passed 22 full and historical comparisons per input type.
These include each column restored to its eligible pixels. The original
NebulaBayes ratios and uncertainties and the JY22 ratios and covariance
were identical on their historical subsets. On these two cubes every
eligible bin lies entirely within the historical selection or entirely
outside it. Other cubes can contain bins that cross that boundary.

For the original selection the pyqz adapter reported finite estimates
and errors for 2,468 of 2,473 bins at 7000 and 2,667 of 2,679 at 8900.
Five and twelve bins respectively had `VALID=0`. No adapter exception
occurred in either historical batch. The eligibility masks recovered all
six archived evaluation selections per band, covering HII and SF for
each of the three methods.

The two expanded pyqz batches reproduced all nine fields exactly on
every historical bin, including the unsuccessful fits. The fields are
O/H, log q, log U, their three errors, the raw flag, the validity code
and the percentage of off-grid draws. Table entries below count bins.

| pyqz result | 7000 | 8900 |
| --- | ---: | ---: |
| Historical bins with finite estimates and errors | 2,468 | 2,667 |
| Additional bins with finite estimates and errors | 1,216 | 1,286 |
| Additional bins with `VALID=0` | 11 | 25 |
| Total with finite estimates and errors | 3,684 | 3,953 |
| Total with `VALID=0` | 16 | 37 |

Neither expanded batch raised a bin exception. A finite result records
numerical availability. Scientific use still depends on line quality,
the relevant region and the model assumptions. The comparison with the
older archived FITS files preserved coverage and flags. Floating-point
differences in the pyqz fields reached 7.11 × 10⁻¹⁵ at 7000 and
4.45 × 10⁻¹⁵ at 8900 in their stored units.

## Reading the private checks

Set `SIGMANGO_P5_BUILD=P518-IC3392-20261214-v1` with the
[gas environment](calculations.md#build-one-cube). The saved
`models.json` and comparison arrays sit beside the main report.

```python
import os
from pathlib import Path
import numpy as np
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
build = os.environ["SIGMANGO_P5_BUILD"]
layout = Layout.from_workspace(Run("IC3392", "7000"), root)
gas = read_fresh(layout.build_dir(build) / "manifest.json", "gas")
summary = gas.metadata["model_inputs"]
eligible = gas.masks["MODEL_CORR_INPUT_OK"]
previous = eligible & (gas.masks["HII"] | gas.masks["SF"])
folder = root / "work" / build
with np.load(folder / "7000-inputs.npz", allow_pickle=False) as table:
    ids = table["corrected_bin_ids"]
    rows = table["corrected_rows"]
    hb = table["corrected_fluxes"][:, 0]
    hb_map = np.full(rows.shape, np.nan)
    hb_map[eligible] = hb[rows[eligible]]
np.testing.assert_equal(hb_map[eligible], gas.images["HB4861_FLUX_CORR"][eligible])
```

The `<band>-inputs.npz` files store the line names, sorted bin IDs, flux
and error matrices, pixel counts, historical counts and row maps under
the `corrected_` and `raw_` prefixes. The `<band>-pyqz.npz` files record
a private control calculation in **execution order**. Join them by BINID
before comparing rows. They use the original package adapter. The
P5.18 checks for NebulaBayes and JY22 cover their input transformations.
The [P5.19 comparison](model-compatibility.md) reuses the corrected
spectra to check the pyqz and NebulaBayes runtimes. The [native pyqz
driver](pyqz.md) preserves the historical order of random draws.
[NebulaBayes](nebulabayes.md) uses corrected spectra and [JY22](jy22.md)
uses raw spectra, both in ascending BINID order. The
[regular gas build](combined-models.md) writes their shared maps and
records the independent summed spectra.

## Verification

The [comparison script](../scripts/check_model_inputs.py) checks the
pinned source identities, runs the original six-line selection on captured
raw and corrected maps and compares with a fresh read of the native
inputs. It checks every eligible line and error value on the spatial
grid, both historical subsets, the normalised NebulaBayes inputs and
JY22 ratios and covariance. It compares a seeded historical pyqz run
with the corresponding bins in the expanded run. It also checks the
regional evaluation masks against the archive and all existing images
against P5.16. Archived floating-point discrepancies are reported
separately from same-runtime checks.

To reproduce the comparison on the P5.18 source revision, use an
existing scratch directory outside the checkout and workspace. Choose
a new output directory. This runs the original pyqz adapter four times.
For the current build use the [combined check](combined-models.md#verification).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -B -m scripts.check_model_inputs --workspace "$SIGMANGO_WORKSPACE" \
    --build "$SIGMANGO_P5_BUILD" --scratch "$TMPDIR" --output "$TMPDIR/p518-check"
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_MODEL_REPORT="$TMPDIR/p518-check/models.json"
python -B -m pytest -q tests/regression/test_model_products.py
```

For the saved evidence on the P5.18 source revision, set
`SIGMANGO_MODEL_REPORT="$SIGMANGO_WORK/$SIGMANGO_P5_BUILD/models.json"`
before running the regression tests. These tests require the exact
source inventory of the original build. On the P5.19 revision use the
[runtime checks](model-compatibility.md#verification) for the same inputs.
