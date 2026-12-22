# Plasma and photoionisation flags in native gas files

**P11.1 · 20 December 2026** · [Exact HDU names and positions](native-hdus.md)

Which bins can support a measurement? Read the input selection, the
returned value, the uncertainty and the method-specific diagnostics
separately. In particular, the meaning of `VALID` changes by method.

The tables count distinct nonnegative spatial `BINID` values in the
two saved IC3392 gas products, using the matched nGIST bin maps.
A bin contributes when at least one spaxel satisfies the full condition
in that row. There is no HII or SF cut. These counts illustrate the
saved flags before the December 18 extinction change. They measure
selection effects and leave physical calibration for a later review.

## Plasma diagnostics

| Test on the same spaxel | 7000 Å bins | 8900 Å bins |
|---|---:|---:|
| Finite `NE_SII` anywhere | 3,746 | 4,059 |
| `SII_DENSITY_VALID` and finite `NE_SII` | 2,722 | 2,984 |
| Finite `TE_NII` anywhere | 2,040 | 2,157 |
| `NII_TE_VALID` | 111 | 121 |
| `NII_TE_VALID` and finite `TE_NII` | 64 | 67 |
| `NII_K25_VALID` and finite `O_H_NII_K25` | 2 | 0 |
| `NII_OII7325_VALID` | absent | 4 |
| `NII_OII7325_VALID` and finite `O_H_NII_OII7325` | absent | 1 |

**An absent method differs from a method with zero accepted bins.**
The short run lacks the red oxygen lines. The long run contains the
K25 map, yet no detected temperature in this example falls within its
adopted interval.

The four bins passing `NII_OII7325_VALID` illustrate the distinction.
One has a finite oxygen abundance. Two have finite `TE_NII` but the
inferred intermediate sulphur temperature exceeds 30,000 K, leaving
`TE_OIII_NII_CHAIN` missing. The fourth has `TE_NII_SOLVER_FLAG=8`
and no retained nitrogen temperature. All three incomplete cases
have `O_DPLUS_NII_OII7325_SOLVER_FLAG=−99`.

### What the density value 20 means

The [density solver](../src/sigmango/metallicity/direct_method.py)
uses the corrected [S II] ratio at a fixed temperature of 10,000 K.
The raw **DETECTED** tests on the individual components determine
`SII_DENSITY_VALID`. Three routes can place 20 cm⁻³ in a map.

| Indicator | Affected field | Interpretation |
|---|---|---|
| `NE_SII_FIXED20` | `NE_SII` | At the low-density limit or below the density minimum. This assignment forces zero formal error. |
| `NE_SII_FLOOR` | `NE_SII` | Saturation of the lookup without the explicit fix. The perturbed ratios can still give an error. |
| `NE_SII_FILLED` | `NE_SII_ALL` | Substitution for a missing or undetected result on finite stellar velocity support. The temperature solver receives `NE_SII`. |

The first two flags refer to the central inversion. The third refers
to a separate image and can overlap either. For an analysis of
well-constrained densities, report how many detections are at the
boundary. Check `NE_SII_ERR_MISSING`, `NE_SII_ERR_FALLBACK` and
`NE_SII_FIXED20` before weighting by an uncertainty. The half-difference
of two substituted endpoints can also be zero.

### Solver codes

All solver images are signed integers. **−99** means missing or
unusable central inputs. **0** means none of the recorded events
occurred. Check the selection and output finiteness even for code 0.
A positive code combines the following bits. Reject negative codes
before interpreting any bits. Low and high refer to input perturbations.

| Bit | `NE_SII_SOLVER_FLAG` | `TE_NII_SOLVER_FLAG`, `O_PLUS_SOLVER_FLAG`, `O_DPLUS_NII_OII7325_SOLVER_FLAG` |
|---:|---|---|
| 1 | Central exact inversion raised | Central vector call retried as scalar calls |
| 2 | Low exact inversion raised | Central scalar call raised |
| 4 | High exact inversion raised | Attempted central result nonfinite or nonpositive |
| 8 | Low exact solve failed, including invalid returns | Positive central temperature outside 1,000–30,000 K. Temperature only |
| 16 | High exact solve failed, including invalid returns | A central input error is missing for a valid solution |
| 32 | Low endpoint replaced by 20 | At least one requested low perturbation gave no finite result |
| 64 | High endpoint replaced by 20 | At least one requested high perturbation gave no finite result |
| 128 | Unused | At least one perturbation needed scalar retries |
| 256 | Unused | At least one scalar perturbation raised |

For example, **96** records two substituted density endpoints in the
density flag. In a temperature or ion flag it records missing results
on both sides of the perturbation calculation. A formal error may
survive from other terms. Inspect the input errors as well.

`NE_SII_EXACT_HIDEN` marks an attempt when the interpolant is
nonfinite or ≥10⁴ cm⁻³. `NE_SII_EXACT_FAILED` captures a central
exception **or** invalid return. Bit 1 captures only an exception.
A failed inversion can retain a finite interpolant.

### Temperature and abundance

1. `COMMON_TE` requires detections of Hα, Hβ, [S II] 6716 and 6730
   plus finite `NE_SII`. `NII_TE_VALID` adds [N II] 5754 and the
   6548 + 6583 sum. The error of a sum can use a subset of finite
   terms. Check the individual errors when completeness matters.
2. Require finite `TE_NII`. The solver retains central temperatures
   from 1,000 to 30,000 K. K25 has a narrower 8,000–13,000 K
   calibration interval. `NII_K25_VALID` combines this interval with
   the detection gate. It applies only to the K25 estimate.
3. `NII_OII7325_VALID` adds the red [O II] and [O III] sum detections
   to the nitrogen gate. The inferred `TE_OIII_NII_CHAIN` uses two
   temperature relations. The intermediate inferred [S III] temperature
   is internal. Check finite temperatures, each ion and the final
   abundance. Inspect the nitrogen and both ionic solver flags.
4. Preserve `OIIEXPR` and the manifest's atomic-data identity. The
   development recipe uses four distinct [O II] transitions. The
   historical integer-wavelength recipe repeated two transitions.
   Keep both identities in later comparisons. The formal errors omit
   covariance from shared extinction, Hβ, temperature, density and
   tied line amplitudes. See [plasma calculations](plasma.md).

### Longer wavelengths

Neither saved band contains [S III] 9069. The following names come
from [coverage](../src/sigmango/coverage.py) and
[calculation code](../src/sigmango/metallicity/direct_method.py).
They have no positions in the [saved HDU index](native-hdus.md).

| Conditional names | Meaning |
|---|---|
| `SIII9068_GOOD`, `SIII9068_BAD`, `SIII9068_DETECTED`, `SIII9068_FAILED`, `SIII9068_UNUSABLE` | The five raw-line states if the line is available. The input alias SIII9069 resolves to SIII9068. |
| `SIII9068_FLUX_CORR`, `SIII9068_FLUX_ERR_CORR` | Corrected line and uncertainty produced in memory. |
| `SIII_TE_VALID`, `TE_SIII_BR24_SOLVER_FLAG` | COMMON_TE plus the two [S III] detections, and the temperature solver code. |
| `TE_SIII_BR24`, `TE_SIII_BR24_ERR` | Temperature from [S III] 6312 and 3.5 times the 9069 line, and its formal error. |
| `BR24_DIRECT_VALID`, `O_DPLUS_BR24_SOLVER_FLAG` | The oxygen input gate plus sulphur temperature eligibility, and the O²⁺ solver code. O⁺ shares `O_PLUS_SOLVER_FLAG`. |
| `TE_OIII_BR24`, `TE_OIII_BR24_ERR` | Temperature inferred from the sulphur temperature, and its uncertainty. |
| `O_PLUS_BR24`, `O_PLUS_BR24_ERR`, `O_DPLUS_BR24`, `O_DPLUS_BR24_ERR` | Linear ionic abundances and errors. O⁺ uses the same nitrogen-temperature solve as the red oxygen pathway. |
| `O_H_BR24_DIRECT`, `O_H_BR24_DIRECT_ERR` | Oxygen abundance from the ionic sum and its error. |

**Open layout issue.** The two configured line lists in
[products.yaml](../schemas/products.yaml) end before 9069 Å. A
9300 Å coverage probe selects the BR24 fields but the current
[layout](../src/sigmango/io/development.py) has no measurement slots
for the corrected 9068 pair. The [writer](../src/sigmango/io/fresh.py)
checks for unassigned fields. Verify an end-to-end longer-wavelength
file before offering that branch. The existing synthetic solver
exercise and the saved 7000/8900 files cover different cases.

## Photoionisation models

**Input eligibility → returned fit → reliability of the requested
parameter → scientific selection.** The [input masks](../src/sigmango/models/inputs.py)
require KEEP, VALID_BIN and six finite positive fluxes and errors.
They impose no region, S/N or measured-decrement cut. The required
lines are Hβ, [O III] 5006, Hα, [N II] 6583, [S II] 6716 and 6730.
The corrected input mask can include assumed-zero attenuation in
current builds. Use BALMER separately when a measured decrement matters.

| Distinct eligible bins or subset | 7000 Å | 8900 Å |
|---|---:|---:|
| `MODEL_CORR_INPUT_OK` | 3,700 | 3,990 |
| `PYQZ_VALID == 1` | 3,684 | 3,953 |
| Of those, `PYQZ_FLAG == 0` | 0 | 0 |
| `NB_VALID == 1` | 3,700 | 3,990 |
| NebulaBayes O/H reliable | 3,698 | 3,990 |
| NebulaBayes log U reliable | 3,252 | 3,402 |
| NebulaBayes log(P/k) reliable | 2,404 | 2,638 |
| All three NebulaBayes parameters reliable | 1,956 | 2,050 |
| `MODEL_RAW_INPUT_OK` | 3,700 | 3,990 |
| `JY22_VALID == 1` | 3,700 | 3,990 |
| Also `JY22_FIT_OK == 1` | 777 | 874 |
| Also clear of both JY22 edge bits | 732 | 823 |

All three methods return **signed status images**, with −99 outside
their input support. Compare each status to 1 explicitly. Only
`MODEL_CORR_INPUT_OK`, `MODEL_RAW_INPUT_OK` and `PYQZ_EXCEPTION`
are Boolean masks in this family. A [regional view](../src/sigmango/io/fresh.py)
selects the requested region and leaves model acceptance to the caller.

### pyqz

[pyqz](../src/sigmango/models/pyqz.py) takes corrected lines. After
the six-line input check, its diagnostic uses [N II] and [O III]
relative to the summed [S II] doublet. `PYQZ_VALID=1` requires finite
KDE estimates **and errors** for both O/H and log q. The saved FITS
comment mentions only the estimates. The log U conversion carries
the same error as log q.

| `PYQZ_FLAG` | Meaning for the pinned single-diagnostic recipe |
|---|---|
| −99 | No package code. Check input eligibility and PYQZ_EXCEPTION. The gas manifest records exceptions by bin. |
| 0 | No diagnostic raised. Requiring this would discard every finite fit in the two saved examples. |
| 8 | Central ratios outside the grid. The off-grid percentage can be missing. |
| Leading 9 | Multiple contour paths. Inspect the ambiguity. |
| Digits 1 and 3 | Direct-scatter comparisons fail for log q and abundance respectively. The single diagnostic gives zero scatter. |
| Digits 2 and 4 | Discrepancy tests against twice the contour error fail for log q and abundance respectively. |

Read decimal digits in order. For example, **134** combines the two
single-diagnostic scatter warnings and the abundance contour-error
warning. **913** adds multiple contours to the two scatter warnings.
`PYQZ_RS_OFFGRID` is a percentage of 800 random draws. Spatial fits
have no adaptive retry. The separate [summed-spectrum recovery](pyqz.md)
belongs to the aperture results. A scientific cut on off-grid draws
or contour ambiguity remains a separate decision.

### NebulaBayes

[NebulaBayes](../src/sigmango/models/nebulabayes.py) uses corrected
line ratios normalised to Hβ. `NB_VALID=1` requires all three marginal
means and sampled modes to be finite. The method reports each mean,
mode and the two endpoints of its equal-tailed 68% interval separately.
An open lower or upper limit is −∞ or +∞ respectively. NaN indicates a
missing value.

| `NB_FLAG` bit | Meaning |
|---:|---|
| 1 | O/H marginal mode near an edge |
| 2 | log U marginal mode near an edge |
| 4 | log(P/k) marginal mode near an edge |
| 8 | At least one nonfinite interval endpoint |
| 16 | Model exception |

For the pinned package an edge mode occupies the first three or
last four grid samples. Each parameter's `RELIABLE` flag requires its
own mean and interval endpoints to be finite and its own mode away
from the edges. For O/H, check `NB_OH_RELIABLE`. Use
`NB_LOGU_RELIABLE` for log U and `NB_LOGPK_RELIABLE` for log(P/k).
For example, **12** means a pressure edge and at least one nonfinite
bound. Inspect the bounds to identify the parameter with the open limit.

Reliability leaves goodness of fit and multimodality open.
`NB_CHI2_RED` evaluates the separate marginal modes using measurement
errors. The likelihood also includes grid error. `NB_NLOCALMAX` is
the largest peak count across the three marginals. A count of −99
means no result, including an exception. It is a **count** in the
measurement section even though its stored SCALE is `code`.
See [the grid and estimates](nebulabayes.md).

### JY22

[JY22](../src/sigmango/models/jy22.py) uses raw N2, S2 and R3 log
ratios. Their covariance includes the common Hα denominator of N2
and S2. `JY22_VALID` records finite summaries. `JY22_FIT_OK` requires
a solution with minimum χ² ≤ 25 in these files. This threshold is a
recipe choice. It does not reject edge solutions.

| `JY22_FLAG` bit | Meaning |
|---:|---|
| 1 | Abundance marginal peaks at an edge or a reported percentile reaches the corresponding edge |
| 2 | Same test for log U |
| 4 | Invalid posterior or nonfinite inference |
| 8 | Invalid ratio or covariance input, including failed positive-definiteness check |
| 16 | Inference exception |
| 32 | Minimum χ² exceeds JY22CUT |

For example, **34** records a log U edge and poor χ². The residuals
are observed minus model at the minimum-χ² node. The residual norm
is unweighted. The reported means and 16th and 84th percentiles are
marginal summaries. The gas-phase abundance subtracts 0.22 dex from
the pre-depletion abundance for each summary. See [JY22](jy22.md).

### Example selections

The following expressions operate on one reopened `FRESH-1` gas
product. Add HII, SF or another scientific selection as needed.
The JY22 example shows an optional stricter selection without edges.

```python
import numpy as np

x = gas.images
te = x["NII_TE_VALID"] & np.isfinite(x["TE_NII"])
k25 = x["NII_K25_VALID"] & np.isfinite(x["O_H_NII_K25"])
qz = (x["PYQZ_VALID"] == 1) & ~x["PYQZ_EXCEPTION"]
nb_oh = ((x["NB_VALID"] == 1) & (x["NB_OH_RELIABLE"] == 1)
         & np.isfinite(x["O_H_NEBULABAYES"]))
jy = (x["JY22_VALID"] == 1) & (x["JY22_FIT_OK"] == 1)
flags = x["JY22_FLAG"]
jy_interior = jy & (flags >= 0) & ((flags & 3) == 0)
```

### What to settle before v0.1

1. Label detection-only masks such as `NII_TE_VALID` explicitly.
   Decide whether to add a separate finite-solution mask or document
   that users should construct it. Preserve the three density boundary
   indicators and solver events independently.
2. Expose model input type, signed missing codes, exception records,
   interval direction and fit statistics. Expand the pyqz validity
   comment and describe the NebulaBayes peak count as a count.
3. Review the [model grids and assumptions](combined-models.md),
   reliable parameter ranges, shared errors, atomic inputs and
   calibration choices before adopting science cuts. Revisit the
   resolved Balmer change in the later numerical checks. Integrated
   fits continue to use separately summed spectra.
