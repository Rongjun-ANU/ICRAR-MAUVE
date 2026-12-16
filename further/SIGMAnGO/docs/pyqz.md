# Native pyqz inference

The [SIGMAnGO driver](../src/sigmango/models/pyqz.py) fits one spectrum
per eligible spatial bin. HII and SF select pixels from those same
measurements. The [runtime loader](model-compatibility.md) verifies pyqz
and its MAPPINGS V grid. Only the verification scripts call the original
MAUVE adapters.

P5.20A saves per-bin results and integrated checks in the private
workspace. Its FITS test adds the nine shared images to a temporary
copy of the P5.18 gas product. The [regular gas build](combined-models.md)
now calculates all nine maps and stores integrated fits in the manifest.

## Spatial calculation

Call `pyqz.fit_spatial(inputs)` with the [two prepared sets of spectra](model-inputs.md).
The driver takes the corrected set, including all eligible bins outside
HII and SF. The historical bins run first in ascending BINID order,
then the additional bins in ascending order. Both groups share a single
random sequence. Do not sort or split this batch before fitting.

The six-line input requires positive finite fluxes and uncertainties.
The diagnostic uses [N II] 6583, [O III] 5007 and the sum of [S II] 6716
and 6731. It combines the two [S II] errors in quadrature. Both ratios
share the same [S II] realisation. The recipe treats the line errors as
independent after the dust correction. In particular, this does not
propagate the covariance induced by the common Balmer decrement.

| Setting | Fixed value |
| --- | --- |
| Grid | MAPPINGS V, plane parallel, Pk 5.0, infinite κ, sampling 2 |
| Diagnostic | `[NII]/[SII]+;[OIII]/[SII]+` |
| Random sampling | 800 draws from positive truncated normals, seed 20260823, one process per band |
| Density estimate | Multivariate kernel density estimate, 101 × 101 samples, individual estimates enabled |
| Reported estimate | Mean of the selected combined contour vertices at 0.61 of peak density |
| Reported uncertainty | Maximum absolute displacement of those vertices from their mean on that axis |

The output contains one array per field in execution order.
`fit.images()` uses the corresponding row map to broadcast each field
only to eligible pixels. A bin can have both eligible and excluded pixels.

| Field | Meaning |
| --- | --- |
| `PYQZ_FLAG` | Signed 32-bit package code, −99 when unavailable |
| `PYQZ_VALID` | Signed 16-bit state. 1 for finite O/H, log q and both contour errors, 0 for an attempted fit without all four, −99 outside the input mask |
| `PYQZ_RS_OFFGRID` | Percentage of random draws outside the grid, when reported |
| `O_H_PYQZ`, `O_H_PYQZ_ERR` | Gas-phase 12 + log₁₀(O/H) and contour error in dex |
| `LOG_Q_PYQZ`, `LOG_Q_PYQZ_ERR` | log₁₀ q for q in cm/s and contour error in dex |
| `LOG_U_PYQZ`, `LOG_U_PYQZ_ERR` | log₁₀ U = log₁₀ q − 10.47712125472, with the same error as log q |

The first two fields belong to the quality section. Use the existing
`MODEL_CORR_INPUT_OK` mask to distinguish unattempted pixels from a
failed fit. Missing floating-point values carry NaN. A failed bin can
retain partial estimates, a native code or an exception recorded by
BINID in `fit.failures`. An empty input produces empty arrays and filled
maps. If a nonempty spatial batch yields no valid fits, the driver
stops, as in the original pipeline.

### Interpreting the flags

The package concatenates decimal digits. For this single diagnostic,
the scatter across direct diagnostics is zero. Comparing against that
scatter contributes digits 1 and 3 to the finite fits. Consequently
`PYQZ_FLAG == 0` would reject every finite IC3392 result.

- Digits 2 and 4 mark discrepancies larger than twice the KDE contour
  error for log q and oxygen abundance respectively.
- The leading digit 9 indicates multiple contour paths. A code such as
  `91234` requires the full 32-bit field.
- Code 8 identifies a central ratio pair outside the grid for this
  recipe. Those fits retain the native failure status. The off-grid
  percentage is a separate diagnostic and may be unavailable.

## Integrated calculation

`pyqz.fit_integrated(spectra)` takes a `BinSpectra` with one corrected
spectrum per nonempty aperture. For the comparison, each region uses
a common set of eligible pixels for all six raw lines. Sum the raw
fluxes, add the raw uncertainties in quadrature, then apply a single
Calzetti correction using the integrated Hα/Hβ ratio with a floor of
2.86. The original uncertainty prescription treats repeated pixels
as independent. Pixels sharing a bin can be correlated, so these formal
errors need separate review before scientific use.

Each aperture starts at seed 20260823. For a failed or non-finite
estimate other than code 8, [the recovery routine](../src/sigmango/models/_pyqz_recovery.py)
replays the same draws on a 257 × 257 local mesh. It pads each axis by
six bandwidths within the model limits. Recovery requires on-grid
central ratios, at least three joint finite draws, positive bandwidths
and one contour enclosing the peak. A failed replay retains the native
outcome. Spatial fits never use this recovery. Both entry points
restore the caller's NumPy random state on exit.

## IC3392 results

The private comparison uses both regular runs. The SFH16 variant
provides a stellar fit only.

| Result | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Eligible bins | 3,700 | 3,990 |
| Finite solutions | 3,684 | 3,953 |
| Finite solutions beyond the historical selection | 1,216 | 1,286 |
| Off-grid central ratios | 16 | 37 |
| Finite fits with at least half the draws outside the grid | 152 | 144 |
| Largest reported off-grid percentage | 76.2 | 77.0 |

The half-draw count describes the distribution. It imposes no cut.
For scientific use, combine region, input quality and model applicability
with the fit diagnostics.

| Band | Aperture | Pixels | Bins | 12 + log₁₀(O/H) | log₁₀ U |
| --- | --- | ---: | ---: | ---: | ---: |
| 7000 Å | HII | 15,031 | 2,207 | 8.73775 | −3.32364 |
| 7000 Å | SF | 18,321 | 2,473 | 8.73447 | −3.31895 |
| 8900 Å | HII | 14,845 | 2,404 | 8.73629 | −3.32828 |
| 8900 Å | SF | 18,029 | 2,679 | 8.73303 | −3.32363 |

The standard 101 × 101 grid failed to resolve the four narrow integrated
distributions. Both 7000 Å apertures and the 8900 Å SF aperture returned
non-finite estimates with code 1234. For 8900 Å HII, pyqz raised
`UnboundLocalError` while selecting a contour. Both drivers recovered
all four on the local mesh with final code 13. The private records
retain full precision, warnings and recovery reasons.

All nine fields matched the reference exactly for every spatial bin
and each integrated aperture. No spatial fit used the local mesh.
Reading the temporary FITS files back confirmed that the 183 and 222
existing images were unchanged. Adding the nine pyqz images brought
the totals to 192 and 231, with `PYQZ_FLAG` and `PYQZ_VALID` at
extensions 19 and 20 in both files.

All 18 HII and SF views per band matched the original routines exactly
in the same environment. Against the archived FITS files, pixel coverage
and signed flags agreed exactly. The largest absolute differences in
floating-point values were 7.11 × 10⁻¹⁵ at 7000 Å and 4.44 × 10⁻¹⁵
at 8900 Å.

## Reading the private results

The two `<band>-spatial.npz` files contain bin IDs, the nine fields and a
record of the inputs, software and method. Use the bin IDs when joining
other results. The `<band>-check.json` files contain integrated values,
aperture counts, the FITS checks and the separate archive comparisons.
In each integrated pair of six-line arrays, row 0 holds fluxes and
row 1 holds errors in the [input line order](model-inputs.md#eligibility-and-line-order).

```python
import json
import os
from pathlib import Path
import numpy as np

folder = Path(os.environ["SIGMANGO_WORK"]) / "P520A-IC3392-20261214-v1"
with np.load(folder / "7000-spatial.npz", allow_pickle=False) as data:
    finite_fit = data["valid"] == 1
    ids = data["bin_ids"][finite_fit]
    abundance = data["o_h"][finite_fit]
    offgrid_pct = data["rs_offgrid"][finite_fit]
report = json.loads((folder / "7000-check.json").read_text())
integrated_hii = report["integrated"]["HII"]["results"]
```

## Verification

Use the ICRAR environment with the private reference workspace mounted.
Run from the SIGMAnGO checkout with a writable scratch directory in
`TMPDIR`. The [spatial command](../scripts/pyqz_spatial.py) rebuilds
the corrected inputs from nGIST measurements and checks the fitted
arrays against P5.18. The [verification command](../scripts/check_pyqz.py)
checks the measured ratios by direct interpolation, exercises the FITS
writer and reader in scratch, and compares the integrated fits to the
pinned original routines. It also compares the reconstructed HII and SF
selections to both the original selection code and the archived FITS.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_PYQZ_DIR="$(mktemp -d "${TMPDIR%/}/pyqz-check-XXXXXXXX")"
for band in 7000 8900; do
    python -B -m scripts.pyqz_spatial --workspace "$SIGMANGO_WORKSPACE" \
        --band "$band" --output "$SIGMANGO_PYQZ_DIR/$band-spatial.npz"
    python -B -m scripts.check_pyqz --workspace "$SIGMANGO_WORKSPACE" \
        --band "$band" --spatial "$SIGMANGO_PYQZ_DIR/$band-spatial.npz" \
        --output "$SIGMANGO_PYQZ_DIR/$band-check.json"
done
python -B -m pytest -q tests/unit/test_pyqz.py tests/regression/test_pyqz_products.py
```

To check the existing files with the same code and installation,
set `SIGMANGO_PYQZ_DIR="$SIGMANGO_WORK/P520A-IC3392-20261214-v1"`
and run the pytest command. The regression check reads the saved fits
without repeating the Monte Carlo calculation.
