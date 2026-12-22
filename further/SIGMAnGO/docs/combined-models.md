# The three photoionisation models in the gas product

Run the [regular gas build](calculations.md#build-one-cube) with
`--module gas`. It fits each eligible spatial bin once per method,
writes one set of maps and fits two summed spectra independently.
`--module ewha` alone bypasses the models. The SFH16 refit remains
a stellar-only calculation.

## Select a result

After the primary HDU, the gas file starts with the [selections and
quality information](quality.md). Ten signed model flags and the Boolean
`PYQZ_EXCEPTION` mask precede the measurement section. The 35 model
measurements include the fitted parameters, uncertainties,
interval endpoints and diagnostic statistics. `NB_NLOCALMAX` is a count
in the measurement section. Each field has a single image shared by
HII, SF and any other spatial selection.

| Method | Eligible pixels | Signed quality images | Reading the result |
| --- | --- | --- | --- |
| [pyqz](pyqz.md) | `MODEL_CORR_INPUT_OK` | `PYQZ_FLAG`, `PYQZ_VALID` | Inspect the signed 32-bit package code and the fraction of off-grid draws alongside the finite solution. |
| [NebulaBayes](nebulabayes.md) | `MODEL_CORR_INPUT_OK` | `NB_FLAG`, `NB_VALID`, `NB_OH_RELIABLE`, `NB_LOGU_RELIABLE`, `NB_LOGPK_RELIABLE` | Apply the reliability flag for the parameter being analysed. An open limit retains its signed infinity in FITS. |
| [JY22](jy22.md) | `MODEL_RAW_INPUT_OK` | `JY22_FLAG`, `JY22_VALID`, `JY22_FIT_OK` | The local fit check requires minimum χ² ≤ 25. Check edge bits 1 and 2 separately. |

Boolean selections are in `gas.masks`. Full gas files from schema 0.6
recover [eligibility](model-inputs.md#eligibility-and-line-order) from
the corresponding `*_VALID != -99`, including status 0. Signed model fields
are in `gas.images`. For a valid solution compare the flag with 1. Casting it to
Boolean would also select the missing code −99. A regional view applies
the region to each model field and preserves missing values as −99 for
integers and NaN for floating-point fields. Apply the desired quality
criteria separately. For a missing pyqz package code, use
`MODEL_CORR_INPUT_OK` and `PYQZ_EXCEPTION` to identify attempted
fits and raised exceptions. The manifest lists the failed bins and reasons.

The example uses the saved 7000 Å run. Set the workspace variables as
in the [build instructions](calculations.md#build-one-cube).

```python
import os
from pathlib import Path
import numpy as np
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
layout = Layout.from_workspace(Run("IC3392", "7000"), root)
manifest = layout.build_dir("P525-IC3392-20261215-v1") / "manifest.json"
gas = read_fresh(manifest, "gas")

abundance = gas.images["O_H_NEBULABAYES"]
hii_abundance = gas.view("O_H_NEBULABAYES", "HII")
usable = (gas.masks["HII"] & (gas.images["NB_VALID"] == 1)
          & (gas.images["NB_OH_RELIABLE"] == 1) & np.isfinite(abundance))
selected = abundance[usable]
jy22_sf_flags = gas.view("JY22_FLAG", "SF")
```

These are pixel selections. For statistics with equal weight per bin,
use the matched nGIST spatial `BINID` and count each selected bin once.

## Integrated spectra

The [calculation](../src/sigmango/models/gas.py) intersects each region
with the common raw six-line footprint. It sums the fluxes of the selected
pixels and adds errors in quadrature. Repeated pixels of a bin contribute
once per pixel, as in the original pipeline. The formal errors therefore
ignore correlations between pixels that share a bin. The manifest records
both pixel and distinct bin counts.

JY22 takes the raw sums. For pyqz and NebulaBayes the code derives the
Balmer correction from the summed spectrum and applies it once. Taking
the mean of the spatial abundances or adding the individually corrected
spectra would answer different questions. HII and SF can overlap. Treat
them as separate apertures.

```python
lines = gas.metadata["model_inputs"]["lines"]
hii = gas.metadata["integrated"]["HII"]
fluxes, errors = hii["raw"]
corrected_fluxes, corrected_errors = hii["corrected"]
fits = hii["models"]
pyqz_recovery = fits["pyqz"]["recovery_reason"]
pressure = fits["nebulabayes"]["results"]
jy22 = fits["jy22"]["results"]
```

The two rows of each spectrum follow `lines` and use the flux unit
in `gas.metadata["model_inputs"]["flux_unit"]`. Each nonempty aperture
has an entry for every method with usable inputs. An empty aperture
has zero counts, status `empty` and an empty `models` dictionary.
Invalid corrected sums can still leave a usable raw fit. Check for
the method before looking up its results. JSON preserves open bounds
as `"-inf"` and `"+inf"` and encodes missing values as `null`.

Each method's entry under `gas.metadata["models"]` records the recipe,
input type, spatial counts, bin failures and integrated warnings.
The aperture entry records individual results, exceptions and recovery
reasons. JY22 also records its three ratios and covariance. These values
remain available to the planned galaxy catalogue.

## Inputs and provenance

Both regular bands cover the [six required lines](model-inputs.md).
The build takes the Peng grid from
`Peng2026/photoionization_models/photoionization_grid_interpolated.fits`
under the selected resource root. It verifies its SHA-256 digest before
fitting and reuses the grid for the spatial and integrated JY22 fits.
The [isolated package loader](model-compatibility.md) verifies pyqz
0.8.4.0 and NebulaBayes 0.9.9, including the grids. The build reads
native science inputs. Earlier products are needed only for verification.

The command reports model progress on standard error and prints the
completed manifest path on standard output. Keep the manifest beside
the FITS file. Its metadata digest appears in the primary header.

## IC3392 results

The private build `P525-IC3392-20261215-v1` contains the two regular
gas and continuum EW products. Each gas file has a primary header,
then the following images. The model fields are included in these totals.

| Band | Quality images | Measurements | Eligible bins | Valid pyqz | Finite NebulaBayes | Finite JY22 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7000 | 156 | 102 | 3,700 | 3,684 | 3,700 | 3,700 |
| 8900 | 181 | 118 | 3,990 | 3,953 | 3,990 | 3,990 |

The spatial drivers recorded no bin exceptions. All 53 invalid pyqz
fits have an off-grid centre. All three NebulaBayes reliability tests
passed in 1,956 and 2,050 bins respectively. The empirical JY22 fit
check passed in 777 and 874 bins. The methods use different criteria,
so the counts do not rank their scientific performance.

Outside the union of HII and SF, 71,793 and 71,711 pixels have
valid pyqz fits. Both NebulaBayes and JY22 have finite estimates in
73,097 pixels at 7000 Å and 73,203 at 8900 Å. These counts measure
numerical coverage. The [quality guide](quality.md#gas-classifications)
shows where the region and six-line selections differ.

| Band | Aperture | Pixels | Bins | JY22 minimum χ² |
| --- | --- | ---: | ---: | ---: |
| 7000 | HII | 15,031 | 2,207 | 442,462 |
| 7000 | SF | 18,321 | 2,473 | 247,746 |
| 8900 | HII | 14,845 | 2,404 | 385,111 |
| 8900 | SF | 18,029 | 2,679 | 214,129 |

Each of these four spectra required [adaptive pyqz recovery](pyqz.md#integrated-calculation).
The 8900 HII fit hit a contour exception and the other three returned
nonfinite estimates. The replay reused each aperture's random draws.
All four NebulaBayes fits retained code 12 and an open lower pressure
bound. The JY22 estimates are finite, with flag 32 and minimum χ² far
above 25. Keep those fits for diagnostics. The [JY22 tests](jy22.md#ic3392-results)
explain the narrow intervals and poor fits.

## Verification

The [combined check](../scripts/check_combined_models.py) verifies the
P5.18 inputs and the receipts for P5.20A, B and C. It places saved
per-bin results on the original pixel grid, tests every shared field
and regional view and compares each integrated fit with the independent
calculations. It also checks the previous gas and EW images, placement,
types, units, coordinate grids and the residuals against the older archive.
The [gas and EW check](calculations.md#verify-ic3392) supplies the report
for the same build. Use a new output path for each verification.

For IC3392 all 405 gas images from P5.18 and eight EW images were unchanged.
The combined files reproduced all 45 model fields per band, 180 HII
and SF views and all 45 integrated outputs per aperture. Signed flags,
finite support and open-limit directions agreed with the archive.
Of the 180 archived model views, 96 had floating-point differences.
The largest absolute difference was 2.73 × 10⁻¹² in JY22 minimum χ².
Every residual matched its standalone comparison.

The [quality comparison](quality.md#reproduce-the-inventory) includes
all 495 P5.20D gas images and eight EW images. It verifies the
additional 30 and 32 quality images against the original selections,
the plasma controls and the spatial model exception records.

The private report directory under `work/P525-IC3392-20261215-v1`
contains `report.json` for the gas, EW and archive comparisons,
`models.json` for the three solvers, `quality.json` for all seven
quality sections, `masks.json` for the reconstruction and solver checks,
`summary.json` for the run and file identities and `SHA256SUMS` for
the five reports.

```bash
export SIGMANGO_COMBINED_REPORT="$TMPDIR/p525-models.json"
python -B -m scripts.check_combined_models --workspace "$SIGMANGO_WORKSPACE" \
  --build "$SIGMANGO_P5_BUILD" --fresh "$SIGMANGO_P5_REPORT" \
  --report "$SIGMANGO_COMBINED_REPORT"
python -B -m pytest -q tests/regression/test_combined_models.py
```

For the saved P5.25 run, use the environment below after loading
`.env.local`. The tests require the matching production source inventory.

```bash
export PYTHONPATH=src
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_P5_BUILD=P525-IC3392-20261215-v1
export SIGMANGO_P5_REPORT="$SIGMANGO_WORK/$SIGMANGO_P5_BUILD/report.json"
export SIGMANGO_COMBINED_REPORT="$SIGMANGO_WORK/$SIGMANGO_P5_BUILD/models.json"
python -B -m pytest -q tests/regression/test_fresh_products.py \
  tests/regression/test_combined_models.py
```
