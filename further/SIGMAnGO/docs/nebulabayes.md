# Native NebulaBayes inference

The [driver](../src/sigmango/models/nebulabayes.py) fits the corrected
spectrum of each eligible spatial bin once. For each of the three
parameters it returns the marginal posterior mean, sampled mode and
interval endpoints. A fit may constrain oxygen abundance while leaving
pressure poorly determined. Use the flag for the parameter you need.

P5.20B saves the per-bin results and integrated checks in the private
workspace. Its FITS verification uses temporary files. The
[regular gas build](combined-models.md) writes all 19 shared fields.

## Fit and units

`fit_spatial(inputs)` takes the corrected [six-line batch](model-inputs.md)
in ascending BINID order. `fit_integrated(spectra)` takes one corrected
spectrum per nonempty aperture. Both use the [verified package and grid](model-compatibility.md).

| Setting | P5.20B recipe |
| --- | --- |
| Model | NebulaBayes 0.9.9, built-in HII grid |
| Grid axes and samples | log U (40), log P/k (20), 12 + log O/H (160) |
| Interpolation and prior | Linear interpolation, uniform prior |
| Likelihood | All six lines, fractional grid error 0.10 |
| Line order | Hβ, [O III] 5007, Hα, [N II] 6583, [S II] 6716, [S II] 6731 |
| Dust | External Calzetti correction, internal dereddening disabled |

For a corrected line flux Fᵢ with uncertainty σᵢ, the original
normalisation gives Rᵢ = Fᵢ/Fβ and
σ(Rᵢ) = Rᵢ √[(σᵢ/Fᵢ)² + (σβ/Fβ)²]. This convention also supplies a
positive uncertainty for the Hβ row, whose predicted and observed
ratios both equal one. It omits the covariance from the shared Hβ
denominator and the common dust correction.

For integrated spectra the comparison uses the same pixels for all
six raw lines, sums flux, adds errors in quadrature and applies a
single correction using the integrated Balmer decrement with a floor
of 2.86. Pixels sharing a fitted bin can be correlated. The formal
errors assume independence and need review before scientific use.

## Shared FITS fields

There are 19 shared images. The five signed integer flags sit in the
quality section. Apply the existing `HII` or `SF` mask to the same fit.
`MODEL_CORR_INPUT_OK` identifies pixels eligible for the fit.

| Quality field | Meaning |
| --- | --- |
| `NB_VALID` | All three marginal means and sampled modes are finite |
| `NB_OH_RELIABLE` | Finite oxygen abundance mean and both 68% bounds, mode away from either edge |
| `NB_LOGU_RELIABLE` | Same check for log U |
| `NB_LOGPK_RELIABLE` | Same check for log P/k |
| `NB_FLAG` | Bit mask. Add 1 for an abundance edge, 2 for log U, 4 for log P/k, 8 for any open interval and 16 for a fit exception |

These reliability tests describe the grid and marginal interval.
Scientific selections still need to consider the applicability of
an HII model to the chosen spectra. The package tests the first three
and last four grid samples for an edge. Check eligibility before testing
individual bits, because every signed integer field uses −99 outside
the fitted footprint. Fit exceptions retain code 16, zero validity and
reliability, −99 peaks and NaN measurements. A nonempty spatial batch
with no valid fit stops the run.

| Measurement | Meaning |
| --- | --- |
| `O_H_NEBULABAYES` | Mean of 12 + log₁₀(O/H) |
| `LOG_U_NEBULABAYES` | Mean of log₁₀ U |
| `LOG_PK_NEBULABAYES` | Mean of log₁₀[(P/k)/(K cm⁻³)] |
| `_MODE` on each of the above | Grid sample at the peak of that one-dimensional marginal |
| `_CI68_LOW`, `_CI68_HIGH` on each | Outward-rounded equal-tailed 68% limits. Open bounds retain −∞ and +∞. Missing measurements use NaN |
| `NB_CHI2_RED` | Reduced χ² at the combination of the three sampled marginal modes. Uses observational errors alone |
| `NB_NLOCALMAX` | Largest number of local peaks in any of the three one-dimensional marginals |

The driver computes each mean by trapezoidal integration of x p(x)
divided by the integral of p(x). The sampled modes need not coincide
with the means or the joint posterior peak. The peak count includes
strict endpoint maxima and carries no threshold for peak prominence.

## IC3392 results

These counts describe the two regular runs. SFH16 supplies a stellar fit only.

| Spatial bins | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Eligible, all means and modes finite | 3,700 | 3,990 |
| Outside the original HII or SF union | 1,227 | 1,311 |
| O/H passes its reliability check | 3,698 | 3,990 |
| log U passes | 3,252 | 3,402 |
| log P/k passes | 2,404 | 2,638 |
| All three pass | 1,956 | 2,050 |
| Open lower pressure bound | 882 | 891 |
| Open upper log U bound | 1 | 0 |

| Band | Aperture | Pixels | Bins | 12 + log₁₀(O/H) | log₁₀ U | log₁₀ P/k | Reduced χ² |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7000 Å | HII | 15,031 | 2,207 | 8.89592 | −2.88769 | 4.85832 | 19,091 |
| 7000 Å | SF | 18,321 | 2,473 | 8.87053 | −2.90803 | 4.85781 | 16,929 |
| 8900 Å | HII | 14,845 | 2,404 | 8.89266 | −2.89397 | 4.85446 | 18,391 |
| 8900 Å | SF | 18,029 | 2,679 | 8.86723 | −2.91463 | 4.85562 | 15,174 |

The table gives posterior means. **Pressure is poorly constrained
in all four integrated fits.** Its sampled mode is at the minimum
log P/k of 4.2. The 68% lower bound is open and the upper bound is
5.58947. All four return `NB_FLAG=12`, `NB_VALID=1` and
`NB_LOGPK_RELIABLE=0`. Oxygen abundance and log U pass their individual
checks.

The formal ratio errors are small compared with the model residuals.
At the three marginal modes [N II] contributes 83–87% of the reported
reduced χ² in SF. In HII, [N II] and the [S II] doublet together
contribute about 95%. The reported statistic divides the sum of the
six squared residuals in observational error units by two degrees
of freedom. The likelihood uses a different variance, adding
(0.10 × predicted ratio)². With that variance the largest absolute
individual residual across the four spectra is 1.52 standard deviations.
This comparison helps interpret the large χ². It leaves the package
statistic and the reliability flags unchanged.

All 19 fields reproduced the original adapter exactly in every spatial
bin and integrated aperture. The independent calculation from the PDFs
matched all 15 discrete and interval fields exactly. Across the spatial
fits, alternative summation orders changed the means and reduced χ² by
at most 1.78 × 10⁻¹⁴. In the integrated fits the largest absolute
difference in reduced χ² was 7.28 × 10⁻¹².

The temporary FITS products retained the 183 and 222 existing images
and held 202 and 241 images after adding NebulaBayes. All 38 HII and SF
views per band reproduced the original selections exactly in the same
runtime. Relative to the archived files, flags, support and the signs of
open bounds agreed. The largest absolute changes in floating-point values
were 2.13 × 10⁻¹⁴ and 1.95 × 10⁻¹⁴ respectively.

## Reading the private comparison

The `<band>-spatial.npz` files contain native bin IDs, all 19 fields and
a JSON record of the inputs, software and settings. Join by BINID.
The `<band>-control.npz` files retain the independent original run.
The `<band>-check.json` files include both integrated spectra, their fits
and the image comparisons. JSON uses the strings `"-inf"` and `"+inf"`
for open limits and `null` for missing values. The NPZ arrays and FITS
images preserve IEEE floating-point values.

```python
import json
import os
from pathlib import Path
import numpy as np

folder = Path(os.environ["SIGMANGO_WORK"]) / "P520B-IC3392-20261214-v1"
with np.load(folder / "7000-spatial.npz", allow_pickle=False) as data:
    use_oh = (data["valid"] == 1) & (data["o_h_reliable"] == 1)
    bin_ids = data["bin_ids"][use_oh]
    oxygen = data["o_h"][use_oh]
    pressure_open = np.isneginf(data["log_pk_ci68_low"])
report = json.loads((folder / "7000-check.json").read_text())
hii = report["integrated"]["HII"]
```

To reproduce the line contributions saved in `summary.json`, use
the following example in the same environment.

```python
import numpy as np
from sigmango.models import nebulabayes as nb

def residuals(runtime, corrected, record):
    """Check the six residuals at the combination of the three marginal modes."""
    model = nb.make_hii_model(runtime, nb.LINES, **nb.GRID)
    flux, error = np.asarray(corrected)
    observed = flux / flux[0]
    sigma = np.hypot(error / flux[0], observed * error[0] / flux[0])
    result = model(observed, sigma, list(nb.LINES), **nb.OPTIONS, verbosity="ERROR")
    table = result.Posterior.best_model["table"].loc[list(nb.LINES)]
    for key, (param, _) in nb.PARAMETERS.items():
        assert result.Posterior.DF_estimates.loc[param, "Estimate"] == record[key + "_mode"]
    predicted = table["Model"].to_numpy()
    offset = observed - predicted
    terms = (offset / sigma)**2 / 2
    np.testing.assert_allclose(terms.sum(), record["chi2_red"], rtol=1.e-12)
    scale = np.hypot(sigma, nb.GRID["grid_error"] * predicted)
    return {line: dict(observed=float(observed[i]), sigma=float(sigma[i]), predicted=float(predicted[i]),
                       chi2_red_term=float(terms[i]), residual_over_total_sigma=float(offset[i]/scale[i]))
            for i, line in enumerate(nb.LINES)}

with nb.model_runtime("NebulaBayes") as runtime:
    terms = residuals(runtime, hii["corrected"], hii["results"])
```

## Verification

The [original adapter](../scripts/nebulabayes_control.py) runs in its
own interpreter on the verified P5.18 spectra. The [native spatial
run](../scripts/nebulabayes_spatial.py) reconstructs the input spectra
from nGIST and compares all 19 arrays exactly. The [product check](../scripts/check_nebulabayes.py)
runs the original regional selections, confirms the aperture sums
and compares the integrated fits separately. The [independent PDF
calculation](../scripts/nebulabayes_marginals.py) extracts estimates
from the marginal densities without using the package estimates table.
It samples the model grid at the three modes to reconstruct reduced χ².
The regrouped χ² and the three quadrature means allow a relative
difference of 128 times float64 machine epsilon. The remaining 15
fields must match exactly.

Run from the checkout in the ICRAR environment with writable temporary
storage and the private workspace mounted.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_NB_DIR="$(mktemp -d "${TMPDIR%/}/nb-check-XXXXXXXX")"
for band in 7000 8900; do
    python -B -m scripts.nebulabayes_control --workspace "$SIGMANGO_WORKSPACE" \
        --band "$band" --output "$SIGMANGO_NB_DIR/$band-control.npz"
    python -B -m scripts.nebulabayes_spatial --workspace "$SIGMANGO_WORKSPACE" \
        --band "$band" --control "$SIGMANGO_NB_DIR/$band-control.npz" \
        --output "$SIGMANGO_NB_DIR/$band-spatial.npz"
    python -B -m scripts.check_nebulabayes --workspace "$SIGMANGO_WORKSPACE" \
        --band "$band" --folder "$SIGMANGO_NB_DIR"
done
python -B -m pytest -q tests/unit/test_nebulabayes.py tests/regression/test_nebulabayes_products.py
```

To verify the saved files without repeating inference, set
`SIGMANGO_NB_DIR="$SIGMANGO_WORK/P520B-IC3392-20261214-v1"` and
run the pytest command with the matching checkout and installation.
