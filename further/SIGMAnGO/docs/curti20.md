# C20 oxygen abundances

The six diagnostics use corrected lines available in both the 7000
and 8900 fits. Calculate their solutions before selecting a region.

## Individual solutions under review

Use the closed interval 7.6 ≤ Z ≤ 8.9 with Z = 12 + log₁₀(O/H).
The [individual calculation](../src/sigmango/metallicity/curti20.py)
uses 8.69 only to evaluate the published polynomial at x = Z − 8.69.
It takes no D16 input and has no preferred metallicity. See
[Curti et al. (2020), section 2.3 and table 2](https://academic.oup.com/mnras/article/491/1/944/5638748).

```python
from sigmango.metallicity import curti20

solutions = curti20.solve("S2", -0.60)  # log10(([S II] 6717 + 6731) / Hα)
print(solutions.count, solutions.abundances)  # 2, [8.45958901, 8.81408435]
# For all six ratios pass a dictionary of corrected (flux, error) map pairs.
# solutions_by_method = curti20.calculate(corrected)
```

The inversion splits each polynomial at its turning point, if present,
and searches each monotonic segment separately. A shared turning point
counts once. Ratios within 10⁻¹⁴ dex of a segment endpoint are treated
as equal to that endpoint to handle floating-point roundoff. Missing
ratios give −1, no exact solution gives 0 and one or two distinct roots
give 1 or 2. The first axis lists the candidates in ascending abundance
with unused entries set to NaN. This ordering assigns no probabilities.

The candidates describe the exact measured ratio. Near a turnover, a
broad range of abundances can reproduce the ratio within its uncertainty.
`curti20.report_individual` applies the
[N2 and S2 rules](#individual-n2-and-s2) and the [other four rules](#remaining-individual-diagnostics).
After branch selection, apply the [shared abundance cut](gas-hdu-review.md#shared-abundance-cut).
Keep 7.63 ≤ Z ≤ 8.9 for individual C20 pairs. Reject both the abundance
and error outside the interval. Preserve all mathematical roots, include
only accepted pairs in the weighted mean and keep the full calibration
interval for the uncertainty calculation.

```python
masks = {k + "_DETECTED": qc.detected for k, qc in regions.quality.items()}
masks["BALMER"] = regions.masks["BALMER"]
reports = curti20.report_individual(corrected, masks, raw=observed, settings=settings)
```

Each entry contains `.solutions` (all candidates and the original count),
`.value` and `.error`. Supply aligned raw and corrected (flux, error)
pairs on the same grid, with the settings used for the correction.
Each ratio requires positive finite corrected fluxes, raw detections and
a finite positive [propagated measurement error](#shared-reddening-uncertainty).
The corrected flux errors play no role in individual reporting.
Rejected estimates have NaN for both outputs. Each accepted abundance has one
[symmetric error](#individual-uncertainties) in dex.

The following check used the saved `HII` spaxels with at least one
in-range solution for the indicated diagnostic. Spaxels can share bins.
The separations are medians among spaxels with two distinct roots.

| Galaxy | Band | N2 with two roots | Separation (dex) | S2 with two roots | Separation (dex) |
| --- | --- | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 79 / 14,594 | 0.050 | 14,506 / 14,827 | 0.434 |
| IC3392 | 8900 | 35 / 14,345 | 0.031 | 14,402 / 14,632 | 0.428 |
| NGC4321 | 7000 | 7,682 / 433,925 | 0.043 | 361,052 / 374,573 | 0.342 |
| NGC4321 | 8900 | 8,480 / 435,853 | 0.043 | 365,542 / 378,995 | 0.342 |

The other four diagnostics had no double solutions in these selections.
Only O3S2 is monotonic over the entire adopted interval. A unique S2
root falls below Z ≈ 8.2775 except at the exact turnover (Z ≈ 8.6595).
Keeping only unique values therefore selects a particular range in Z.

## Individual N2 and S2

`curti20.report_n2_s2(corrected, masks, raw=observed, settings=settings)`
returns just these two entries.
An unavailable measurement or zero roots gives NaN for both outputs.
A single S2 root requires no R3 measurement. For two N2 roots keep the
lower abundance by convention.

For two S2 roots, require detected [O III] 5007 and Hβ with usable
errors and log₁₀ R3 ≤ 0.5. Use the C20 forward polynomials for
S2 = ([S II] 6717 + 6731)/Hα and R3 = [O III] 5007/Hβ.
Let **d** be the two residuals in log₁₀ S2 and log₁₀ R3. Compute
χ² = **d**ᵀ **C**⁻¹ **d** with the [measurement covariance](#shared-reddening-uncertainty)
from the raw fluxes. Add the squared Table 2 ratio scatters to the
diagonal of **C** using 0.11 dex for S2 and 0.09 dex for R3.
This assumes independent calibration residuals.

Minimise χ² separately on both sides of the S2 maximum at Z ≈ 8.65947.
Use the polynomial derivative to locate the turnover and evaluate
each branch at its endpoints and all real stationary points of χ².
`reports["S2"].branch_chi2` holds both minima in ascending branch
order. Both are NaN where no comparison was possible or needed.

Accept the original S2 root on the better branch only when
**min χ² ≤ 4 and Δχ² ≥ 2 ln(10)**. This is a SIGMAnGO choice.
The second cut compares peak likelihoods under jointly Gaussian
errors. It gives no calibrated probability of a correct branch.
Missing R3, an excluded R3 plateau, a poor fit or insufficient preference
leaves both S2 value and error NaN. Keep the root count of two.
R3 helps choose the branch, so the selected S2 abundance depends on R3.

For a selected S2 root, propagate the S2 measurement within the chosen
branch. R3 determines the branch only. The error is conditional on that
choice and omits the possibility that the other branch is correct.

The [branch tests](../tests/unit/test_curti20_branches.py) cover both
outcomes, unavailable R3, the plateau, the exact thresholds and dense
scans of both branches. In the four reference HII selections the
denominator below requires two S2 roots and detected S2 lines with
usable errors. It includes spaxels without R3. The last column is a
subset of the selected spaxels. Spaxels can share bins.

| Galaxy | Band | Eligible S2 | Usable R3 | Selected S2 | Lower branch |
| --- | --- | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 14,465 | 13,217 | 11,469 | 0 |
| IC3392 | 8900 | 14,328 | 12,812 | 11,049 | 0 |
| NGC4321 | 7000 | 352,764 | 283,010 | 250,013 | 87 |
| NGC4321 | 8900 | 357,942 | 287,058 | 256,340 | 0 |

Compared with treating corrected errors as independent, some spaxels
passed or failed the cuts for the first time. Within a run, every pair
accepted by both calculations retained its branch. The 87 lower-branch
spaxels in NGC4321 repeat two distinct measurements (40 and 47 spaxels).
At zero-based (x, y) = (823, 875), corrected R3 is 1.0755 at 7000 Å
and 0.3405 at 8900 Å. The two fits select different S2 roots, 8.58082
and 8.75946 respectively. Check the underlying spectra and spatial bins
before interpreting this difference.

## Remaining individual diagnostics

O3S2 is monotonic. R3, RS32 and O3N2 each have a low-metallicity
turnover. The following limits come from the forward polynomials on
7.6–8.9. Each lower limit admits two roots and the maximum counts once.
The numbers are rounded for display. Use the solver for comparisons.

| Diagnostic | Z at maximum | Lower log₁₀ ratio for two roots | Maximum log₁₀ ratio |
| --- | ---: | ---: | ---: |
| R3 | 8.00261 | 0.592990 | 0.783461 |
| RS32 | 7.99934 | 0.587762 | 0.788207 |
| O3N2 | 7.63951 | 2.780239 | 2.783781 |

| Diagnostic | Approved individual rule |
| --- | --- |
| O3N2 | Take the higher abundance if there are two solutions. |
| O3S2 | Take the unique solution when one exists. |
| RS32 | Require exactly one solution. Leave both outputs NaN for a pair. |
| R3 | Require log₁₀ R3 ≤ 0.5. This excludes all pairs and part of the single-root range. |

The R3 cut applies to the standalone estimate and to S2 branch selection.
O3N2, O3S2 and RS32 continue to use their own calibrations when [O III]
is detected above the R3 plateau threshold. No saved HII spaxel in the
four files had log₁₀ R3 > 0.5. The [synthetic tests](../tests/unit/test_curti20_branches.py)
cover the plateau boundary, O3N2 and RS32 pairs and missing inputs.

## Individual uncertainties

**Approved for all six diagnostics.** Report one symmetric
`O_H_<method>_C20_ERR` in dex. The individual calculation in
[`report_individual`](../src/sigmango/metallicity/curti20.py) uses
the full polynomial on the selected branch.

1. Select the central abundance Z from the measured log₁₀ ratio y.
   Leave both outputs NaN if there is no accepted solution.
2. Intersect [y − σᵧ, y + σᵧ] with the ratios reachable on the
   selected branch within 7.6–8.9. The standalone R3 interval also
   stops at log₁₀ R3 = 0.5. These limits apply to the excursions only.
3. Invert both endpoints on that same branch. Order the two results
   by abundance to obtain Z_low and Z_high. A ratio interval crossing
   a peak ends at the turnover. When the central solution is exactly
   at a shared peak, consider both adjoining segments.
4. Use the larger of Z − Z_low and Z_high − Z as the measurement
   contribution. Add the [Table 2 abundance scatter](#six-inversions)
   once in quadrature. The ratio scatters used in S2 selection are
   separate from this step.

The resulting error is a symmetric summary around the chosen solution.
It can extend beyond the calibrated interval and has no assigned coverage
probability. A missing or rejected central measurement stays missing.

At IC3392 7000 Å pixel (288, 153), zero-based (x, y), log₁₀ N2 is
−0.33329472 ± 0.00733576 with the shared correction. The upper end
of this interval exceeds the calibration maximum of −0.33328181.
The lower branch therefore ends at the turnover, Z = 8.87102.
The selected abundance is 8.86955 and its measurement interval is
[8.83521, 8.87102]. The larger excursion is 0.03434 dex. Adding
0.10 dex in quadrature gives **0.10573 dex**.

Treating the saved corrected errors as independent gave 0.09084 dex
in log₁₀ N2, 0.16606 dex in abundance with the same excursion rule
and 5.17 dex with the inverse slope. The [tests](../tests/unit/test_curti20_branches.py)
check the excursion calculation against dense forward scans on all six curves.

The following fractions count reported HII spaxels for which the
measured log₁₀ ratio plus one propagated measurement error reaches or
exceeds the maximum of the calibration curve. Spaxels can share bins.
These counts use the shared reddening correction.

| Galaxy | Band | N2 | S2 |
| --- | --- | ---: | ---: |
| IC3392 | 7000 | 141 / 14,537 | 35 / 11,713 |
| IC3392 | 8900 | 154 / 14,345 | 28 / 11,279 |
| NGC4321 | 7000 | 9,752 / 433,925 | 3,421 / 263,519 |
| NGC4321 | 8900 | 10,604 / 435,853 | 3,135 / 269,770 |

No reported R3, O3N2 or RS32 value reached its turnover in this check.
O3S2 has no turnover in the adopted interval.

## Shared reddening uncertainty

**Implemented for the six resolved individual diagnostics.** Evaluate
the ratios from corrected fluxes. Propagate independent raw fit errors
through the Balmer decrement and the ratio in one calculation. A change
in Hα can affect both E(B−V) and the denominator of a ratio. Combine
these signed responses before squaring. Adding a separate E(B−V) error
would count the same measurement twice.

For the example above, the observed Hα/Hβ is 7.8702, above the 2.86
floor. With raw fluxes N, A and B for [N II], Hα and Hβ, respectively,
the corrected log₁₀ N2 is log₁₀(N/A) + q log₁₀((A/B)/2.86), where
q = (k_N − k_A)/(k_B − k_A) ≈ −0.01057 for the adopted Calzetti law.
The derivatives with respect to the three log fluxes are 1, q − 1
and −q. The corrections for [N II] 6583 and Hα nearly cancel.

For each raw flux F, use σ(log₁₀ F) = σ(F) / (F ln 10).
Multiply the derivative of each log ratio by that uncertainty. The
sum of squared contributions gives its measurement variance. The sum
of products of corresponding contributions gives the covariance
between two ratios. This is first-order propagation.

* For S2, weight each [S II] component by its share of the corrected
  doublet flux, including in the effective attenuation coefficient.
* For log₁₀ O3N2 and log₁₀ O3S2, take the difference of the responses
  of log₁₀ R3 and log₁₀ N2 or log₁₀ S2. For log₁₀ RS32, weight the
  responses by the shares of R3 and S2 in their corrected linear sum.
* Use the same S2 and R3 measurement covariance in the branch comparison.
  The individual abundance scatter enters only after inversion.

When `BALMER` is false or the observed decrement is at or below the
intrinsic value (default 2.86), hold E(B−V) fixed at zero. Direct
line errors still propagate. If the mask is omitted, reconstruct it
from the two raw Balmer pairs with the configured cuts. This local
approximation omits crossings of the detection and decrement thresholds.
Any covariance already present in the original line fits is unknown.

The [numerical tests](../tests/unit/test_curti20_covariance.py) perturb
each observed flux and repeat the resolved correction. In the four
reference HII selections, 46,236 distinct spectra counted across runs
had all six detections away from the tested boundaries. All six log-ratio
errors agreed with finite differences to within 5.2 × 10⁻¹¹ dex.
An independent scan of both branches for 319 spectra reproduced both
χ² minima to within 2.1 × 10⁻⁷. All mathematical roots were unchanged.

## Two combined estimates under review

For both estimators retain the MAUVE Calzetti correction, intrinsic
Hα/Hβ = 2.86 and existing line detections. The seven approved images
apply to the next gas schema. Automatic branch identification remains
under review.

| Abundance HDU | Calculation |
| --- | --- |
| `O_H_COMBINED_C20` | Fit one oxygen abundance directly to the available corrected ratios using the C20 forward calibrations. |
| `O_H_COMBINED_C20_WEIGHTED` | Average the accepted individual abundances in dex with weights 1/σ². The diagnostics share lines, so their count exceeds the number of independent ratios when all six contribute. |

In schemas 0.9 through 0.23 and the reference files, `O_H_COMBINED_C20` still means
the weighted estimate. A change in meaning needs a new schema and a
recipe label. The reader must preserve the interpretation of earlier files.

### Published joint fit

[Curti et al. (2020), section 2.3, tables 2–3 and equation 1](https://academic.oup.com/mnras/article/491/1/944/5638748)
give the coefficients, scatter and line combinations. Neither MAUVE
band covers the blue [O II] doublet. Table 3 includes three cases
that need no blue [O II]. Use R3, N2 and S2 together, N2 and S2 when
[O III] is unavailable, or R3 and N2 when [S II] is unavailable.
For log₁₀ R3 > 0.5 omit standalone R3 and use the applicable composite
diagnostics in Table 3 (O3N2 and, where available, O3S2). RS32 has
a calibration in Table 2 but no role in these Table 3 combinations.

For a trial abundance Z, compare each measured log ratio with its
polynomial at Z − 8.69. In the log-ratio interpretation of equation 1,
sum the squared residuals divided by the respective measurement variance
plus the squared ratio RMS. The RMS values for R3, N2 and S2 are 0.09,
0.16 and 0.11 dex. Search both sides of every turnover over 7.6–8.9.
Even an ambiguous individual S2 ratio can constrain the joint fit.
The individual branch selections enter only the weighted estimate.

The paper describes Gaussian perturbations, minimisation at each step,
the median abundance and the 16th and 84th percentiles. It leaves the
exact perturbation variable (flux or ratio), correlations between draws of
different lines and sampling settings insufficiently specified for exact
numerical replication. Equation 1 uses scalar variances. A full covariance
matrix in the objective would change the published statistic.

### MAUVE feasibility check

With SIGMAnGO's existing detection flags, the saved HII spaxels below
match one of those three line combinations. Both [S II] components must
pass. These are input counts before fitting. Spaxels can share bins.

| Galaxy | Band | R3, N2, S2 | N2, S2 only | R3, N2 only | Any listed combination / HII |
| --- | --- | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 13,538 | 1,375 | 0 | 14,913 / 15,088 |
| IC3392 | 8900 | 13,149 | 1,622 | 58 | 14,829 / 14,845 |
| NGC4321 | 7000 | 330,351 | 134,951 | 1,055 | 466,357 / 488,183 |
| NGC4321 | 8900 | 333,620 | 134,699 | 789 | 469,108 / 489,907 |

At IC3392 7000 Å (288, 153), the six revised individual abundances
gave a weighted mean of 8.7596. An in-memory trial on the same spaxel
gave a joint minimum at 8.7346. For 8,192 Gaussian draws of the six raw
fluxes (NumPy default_rng seed 4201, BPT_LINES order), the 16th, 50th
and 84th percentiles were 8.7206, 8.7348 and 8.7488. Each draw used a
single shared Calzetti correction with intrinsic Hα/Hβ = 2.86, the same
three diagnostics, fixed nominal variances and a 0.0002 dex search grid.
Calibration RMS entered the weights. The interval measures the response
to flux noise alone. The trial sets no production uncertainty rule.

[Section 2.1](https://academic.oup.com/mnras/article/491/1/944/5638748)
uses Cardelli et al. extinction, intrinsic Hα/Hβ = 2.87 and a sample cut
at E(B−V) = 0.8. With that law and an assumed R_V = 3.1, this spaxel
gives E(B−V) ≈ 1.02 and would fail the cut. The MAUVE measurements
retain this spaxel.

### Measurement covariance in the joint fit

**Approved for the joint estimator.** Use the shared measurement
covariance and direct Monte Carlo refitting with NumPy. Equation 1 uses
a sum of squared residuals with separate variances. The SIGMAnGO
extension uses χ² = **d**ᵀ **C**⁻¹ **d** for the
vector of log-ratio residuals. Both versions use the same marginal
measurement errors and the C20 ratio RMS. The extension includes the
off-diagonal measurement terms from the [raw flux derivatives](#shared-reddening-uncertainty).
For example, N2 and S2 share Hα even when the reddening correction is zero.
For R3, N2 and S2 in that order, use

    C = J diag(σ²raw) Jᵀ + diag(0.09², 0.16², 0.11²)

Here J differentiates the corrected log ratios with respect to the raw
fluxes. Select the rows and columns for the diagnostics used. Assume
independent raw fit errors and independent calibration residuals.
Table 2 gives the individual calibration scatters but no correlation
matrix. The experiment changes only the off-diagonal measurement terms.

Across the four HII selections above, the 965,207 eligible spaxels
represented 52,177 distinct sets of raw fluxes and errors counted within
runs. For each set we minimised both objectives at the measured ratios,
checking all real stationary points and both ends of 7.6–8.9. The absolute
abundance shift had median 0.000004 dex, 95th percentile 0.000055 dex
and maximum 0.000874 dex. These are shifts in the minima before resampling.
None of these spectra required the composite replacements above the R3
plateau. A dense grid check covered up to 65 spectra per run for each
objective, including the 15 largest shifts in each run.

For the same 8,192 IC3392 draws above, continuous minimisation gave the
following results. The interval describes measurement noise with fixed
calibration weights. The [joint error](#symmetric-error-for-the-joint-estimate)
also includes calibration scatter.

| Measurement terms in χ² | Median Z | Half of the 84th–16th percentile span (dex) |
| --- | ---: | ---: |
| Diagonal | 8.73475 | 0.01408 |
| With shared terms | 8.73478 | 0.01407 |

An independent Monte Carlo draw perturbs each raw line once, applies
one Balmer correction and refits a single abundance. This works with
NumPy. The paper describes resampling and refitting under the name MCMC.
Sampling a posterior for Z with [emcee](https://emcee.readthedocs.io/en/stable/tutorials/line/)
would answer a different statistical question.

### Calibration scatter in the joint error

**Approved for the joint fit.** Include one calibration residual per
selected diagnostic in each draw, retain the RMS in the χ² weights
and apply no further calibration floor to `O_H_COMBINED_C20_ERR`.
The calibration RMS
already contributes to the weight of each diagnostic and the width of
the χ² curve. A Monte Carlo refit keeps only the location of the minimum
for each draw. If the fluxes alone vary, the spread of those locations
describes sensitivity to measurement noise. Holding the fluxes fixed
gives identical minima even with nonzero calibration RMS in the weights.

[Curti et al. (2020), section 2.3 and table 2](https://academic.oup.com/mnras/article/491/1/944/5638748)
distinguish the RMS in log ratio at fixed abundance from the dispersion
in abundance for a single diagnostic. They describe perturbations based
on measurement errors. The SIGMAnGO extension draws a calibration
residual for each selected log ratio as well. For each realisation,
perturb the raw fluxes once, repeat the shared correction and shift each
forward curve by one residual held fixed across the abundance search.
Refit using the same covariance. The resulting spread includes both
sources under this model. Appending a further calibration floor or
combining this spread with the χ² width would count scatter twice.

For IC3392 7000 Å (288, 153), use the same 8,192 raw flux draws and a
second NumPy default_rng (seed 4202) for independent Gaussian offsets
in log R3, N2 and S2, in order, with standard deviations 0.09, 0.16
and 0.11 dex. Hold the diagnostic set and weight matrix fixed.

| Quantities varied | Half of the 84th–16th percentile span in Z (dex) |
| --- | ---: |
| Neither | 0 |
| Observed fluxes | 0.01407 |
| Calibration residuals | 0.02290 |
| Both | 0.02694 |

As a separate check, the original χ² curve reached Δχ² = 1 near
8.70711 and 8.76048, a half-width of 0.02669 dex. Local linear
propagation gave 0.02648 dex. Agreement here concerns one spaxel.
The calibration correlations are unknown. The trial treats the Table 2
RMS as independent predictive scatter and excludes any common abundance
zero-point uncertainty.

[`curti20.joint_draws`](../src/sigmango/metallicity/curti20.py) refits
one spectrum at a time. Supply an array with one row per realisation
and one column per selected diagnostic. Each row contains log₁₀ ratios
from a common draw of raw fluxes after reddening correction. Supply the
nominal measurement covariance in dex² in the same order. The routine
adds the calibration variance to the weights, samples the offsets with
the supplied generator and compares every real stationary point with
both endpoints. Nonfinite input rows give NaN in place. The
[tests](../tests/unit/test_curti20_joint.py) compare the fits to an
independent grid search.

```python
z = curti20.joint_draws(
    ("R3", "N2", "S2"), log_ratio_draws, measurement_covariance,
    rng=np.random.default_rng(4202),
)
```

### Symmetric error for the joint estimate

**Approved for the joint estimate.** Use the median for
`O_H_COMBINED_C20` and max(P50 − P16, P84 − P50) for
`O_H_COMBINED_C20_ERR` in dex. This is the smallest symmetric interval
around the median containing both percentiles. Add no further floor.

`curti20.summarize_joint(z)` takes one spectrum's fitted draws. Use
`value` and `error` for the reported pair. The summary keeps `p16`,
`median`, `p84` and `raw_error` before the [boundary rule](#joint-calibration-boundaries).
It uses linear interpolation between ordered finite draws. With no finite
draws all six values are NaN. The internal counts `n_valid`, `n_lower`
and `n_upper` record the number used and the numbers fitted exactly
at 7.6 and 8.9. Comparisons use unrounded values.

The examples below use three IC3392 7000 Å HII spectra, identified by
zero-based (x, y) coordinates. Each trial uses the 8,192-draw protocol
above with both seeds restarted per spectrum. The first two use R3, N2
and S2. The third uses N2 and S2. Detection masks and the nominal
covariance determine the inputs before the trial. The draw count and
seeds describe this comparison only.

| Pixel | P16 | P50 | P84 | Half-span (dex) | Larger distance (dex) | Draws at 8.9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (288, 153) | 8.7070 | 8.7355 | 8.7609 | 0.0269 | 0.0285 | 0 |
| (160, 284) | 8.8870 | 8.9000 | 8.9000 | 0.0065 | 0.0130 | 5,058 |
| (199, 210) | 8.4037 | 8.8775 | 8.9000 | 0.2482 | 0.4738 | 2,584 |

At (160, 284), the half-span covers only half the measured distance
from the median down to P16. At (199, 210), the realisations separate
into two groups. Neither symmetric summary conveys this structure.
Review branch ambiguity separately from the calibration boundaries.

### Joint calibration boundaries

**Approved for the joint estimate.** Search the full closed interval
7.6 ≤ Z ≤ 8.9 in each realisation. Include endpoint minima when
computing the percentiles. Dropping these draws moves the estimated
median inward. The [C20 calibration range](https://academic.oup.com/mnras/article/491/1/944/5638748)
sets the domain of the search. Apply the following rule to the
SIGMAnGO joint estimate before rounding or writing the images.

* If 7.63 ≤ P50 < 8.9, keep the median and the larger excursion.
  Record any contact of P16 or P84 with an endpoint internally. That
  tail is truncated. The symmetric error can extend beyond the domain
  even when both percentiles are inside it. Do not extrapolate the curves
  or shorten the error to fit the domain.
* If P50 equals either calibration endpoint or falls below the shared
  reporting floor of 7.63, report NaN for both the abundance and error.
  Preserve the unrounded percentiles and endpoint counts internally.
  This rejection gives a method count of zero.

In a separate trial, each of 2,203 distinct eligible IC3392 7000 Å HII
spectra received 8,192 draws. They represented 14,913 spaxels. The
following three possible rejection criteria are nested. No fit reached
7.6 in this trial.

| Rejection criterion | Spectra excluded | Spaxels excluded |
| --- | ---: | ---: |
| Any draw reaches 8.9 | 757 (34.36%) | 5,896 (39.54%) |
| P84 reaches 8.9 | 63 (2.86%) | 496 (3.33%) |
| P50 reaches 8.9 (adopted) | 16 (0.73%) | 116 (0.78%) |

Requiring every draw to be interior makes the selection depend strongly
on the number of draws. Requiring both outer percentiles to be interior
would remove 47 additional spectra. The following examples all used R3,
N2 and S2. Coordinates are zero-based (x, y).

| Pixel | P16 | P50 | P84 | Raw error (dex) | Draws at 8.9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| (204, 232) | 8.8633 | 8.8834 | 8.9000 | 0.0201 | 1,617 |
| (160, 284) | 8.8874 | 8.9000 | 8.9000 | 0.0126 | 5,054 |
| (195, 242) | 8.9000 | 8.9000 | 8.9000 | 0.0000 | 7,479 |

At (160, 284), discarding the endpoint draws would shift the median
to 8.8897. At (195, 242), the spread below the 16th percentile is
invisible to the symmetric summary. Two spectra covering 15 spaxels
had this zero error. Both were excluded by the median rule. Repeating
the trial with the [reporting code](../src/sigmango/metallicity/curti20.py)
retained 2,187 spectra covering 14,797 spaxels, including all 47 spectra
where only P84 touched the boundary.

For this trial, form distinct rows of raw (flux, error) pairs in
`BPT_LINES` order with `np.unique(..., axis=0)` across all HII spaxels.
Use the zero-based row index i before diagnostic selection. The NumPy
generators use seeds [4201, i] for fluxes and [4202, i] for calibration
residuals, giving different streams from the comparison above. Repeat
the resolved correction for each draw with the diagnostic set and
measurement covariance fixed from the observations. Of 18,046,976
realisations, 19 had nonfinite selected ratios and were omitted. These
settings describe this trial only. The FITS writer still uses v1.

### Bimodal joint fits

**Threshold and single-diagnostic fallback approved. Branch identification remains open.**
The joint fit can have two distinct minima even
when the median and both outer percentiles lie inside the calibration
range. The same measured line ratios can favour either side of the
S2 turnover after perturbation. A single median and error can then
span a region with very few refits.

For the IC3392 7000 Å trial above, evaluate χ² at the measured ratios
with the nominal covariance, including calibration variance. Compare
stationary points and endpoints over 7.6–8.9. A second search on a
0.0001 dex grid recovered the same number of minima in every spectrum
and their positions to within 0.00005 dex. Among 2,203 eligible spectra,
33 had two minima. All 33 used N2 and S2 without R3 and passed the
median boundary rule. All had two interior minima separated by
0.215–0.460 dex. The other 2,170 had one minimum each.

In the examples below the upper minimum gives the smaller χ².
The peak likelihood ratio is exp[(χ²_low − χ²_high)/2] for fixed
Gaussian errors. Split the fitted draws at the intervening local
maximum of the measured χ² curve. Fractions count how often the
refitted abundance fell on either side. They measure sensitivity to
perturbations. They do not give posterior probabilities.

| Pixel (x, y) | Lower / upper minimum | Split at Z | Peak ratio | Lower / upper refits | Full P50 ± error (dex) |
| --- | --- | ---: | ---: | --- | --- |
| (172, 308) | 8.494 / 8.853 | 8.692 | 1.23 | 47.3% / 52.7% | 8.791 ± 0.346 |
| (199, 210) | 8.434 / 8.894 | 8.682 | 6.94 | 33.9% / 66.1% | 8.879 ± 0.474 |
| (201, 233) | 8.479 / 8.879 | 8.670 | 13.27 | 25.7% / 74.3% | 8.869 ± 0.406 |

At (172, 308), the branch medians were 8.471 and 8.865. Only 164
of 8,192 refits fell in 8.60 ≤ Z < 8.75. At (201, 233), the measured
ratios favour the upper peak by more than 10 to 1, yet the lower
branch wins 2,103 refits. The individual S2 likelihood criterion and
a test of branch stability in the joint fit address different questions.

[Curti et al. (2020), section 2.3](https://academic.oup.com/mnras/article/491/1/944/5638748)
excluded galaxies with metallicity uncertainties above 0.3 dex.
This is a precision cut on their sample. For comparison, applying
0.3 dex to our larger excursion would exclude 30 of the 33 spectra
with two minima (393 spaxels). Applying it to half the P16–P84 span
would exclude none. These comparisons do not reproduce the C20 sample
selection. The adopted noise model and error convention matter.

For two genuine branches, treat the full fit as unresolved when the
smaller group contains at least 16% of finite refits. This SIGMAnGO
threshold follows the P16–P84 interval. How to distinguish two groups
from a broad single solution remains open.

The smaller group held 18.4–47.3% of refits across these 33 spectra.
Using the two measured minima to identify branches would flag all 33
(426 spaxels) out of the 106 spectra with N2 and S2 alone. A peak ratio below 10 alone would
remove 30 (389 spaxels). This comparison tests competing minima in the
measured fit. A shallow maximum can divide a broad peak, and refits
can develop two groups even when the measured curve has a single
minimum. No ambiguity cut or extra HDU has been implemented.

#### Dropping a diagnostic

In all 33 cases, [O III] 5007 failed the detection criteria. R3,
O3N2, O3S2 and RS32 were unavailable. Each S2 ratio had two roots
and each N2 ratio had one. The individual N2 value lay between the two
joint minima in every case. At (172, 308), N2 alone gave 8.604 ± 0.100
dex. Its value and error remain available in the individual N2 pair.

Another 65 spectra (822 spaxels) in the same N2 and S2 subset had two
S2 roots but one joint minimum. Removing every double-valued S2 input
before fitting would lose those joint fits as well.

Try the full combination first. For an unresolved fit, review which
ratio can be removed and reassess any reduced [C20 combination](#published-joint-fit).
R3 and N2 are a listed pair. R3 and S2 alone are absent from Table 3.

### Single-diagnostic fallback and count

**Approved for the revised combined maps.** If one valid diagnostic
remains, copy its individual abundance and error directly to
`O_H_COMBINED_C20` and `O_H_COMBINED_C20_ERR`. Apply no additional
scatter. Keep `COMBINED_C20_NMETHOD` as a signed 16-bit count of
the distinct diagnostics used in the reported result.

| Count | Meaning |
| ---: | --- |
| 0 | No reported abundance. Both science images are NaN. |
| 1 | One valid individual pair, including a replacement after an ambiguous fit. |
| ≥2 | Number of log ratios in the final accepted fit, after any removals. |

The count excludes discarded diagnostics. Multiple roots, shared lines
and Monte Carlo repetitions do not increment it. A boundary rejection
alone never triggers a fallback.

[`curti20.joint_images`](../src/sigmango/metallicity/curti20.py) accepts the
two aligned fit images, `used=` Boolean masks for the final selection
and `individual=` results from `report_individual`. It constructs all
three maps together. Branch identification and diagnostic selection
precede this step. The schema 0.23 writer and reader retain the original
weighted meaning of the count.

For a test using the IC3392 7000 Å spectra above, explicitly select N2
alone in the 33 two-minimum cases. The counts 0, 1, 2 and 3 occurred
in 16, 33, 73 and 2,081 spectra respectively. All 33 individual pairs
were copied exactly. The other 2,170 results were unchanged. The three
images passed an in-memory FITS round trip. These are tests of reporting
with supplied selections. The automatic ambiguity rule remains open.

### Seven combined images

Use `curti20.joint_and_weighted_images(fit_value, fit_error, used=used, individual=reports)`
with the six individual reports to assemble all seven maps. The
[weighted fields](gas-hdu-review.md#weighted-c20-maps) use the existing
inverse-variance calculation on the revised individual estimates.
Store the weighted RMS and the total error combining that RMS with
the inverse-variance error in quadrature. This calculation omits
covariance between the individual abundance estimates.

At IC3392 7000 Å pixel (288, 153), the joint fit used three ratios
and the weighted mean used six individual abundances. The two counts
differed for 2,170 of the 2,203 eligible spectra in the trial above.
All seven images passed an in-memory FITS round trip with checksums.
Both counts were signed 16-bit integers. The independent weighted
calculation agreed within 10⁻¹⁴ dex.

## Existing scalar products

The [FITS builder](../src/sigmango/nebular/maps.py) and catalogue scripts
explicitly call `calculate_v1` for the existing scalar products. Their
branch choices and weighted combination below remain reproducible while
we discuss joint inference and the HDU layout.
The name `recipe_v1` identifies the original description. The prior-free
calculation above does not emit a combined abundance or a new FITS file.

## Definition of O3S2

The development recipe `MAUVE-C20-HA-1` uses
`log10(([O III]5007 / Hβ) / ([S II]6717,6731 / Hα))`, with the sum of
both sulphur lines. This follows [Curti et al. (2020), Section 2 and
Table 2](https://academic.oup.com/mnras/article/491/1/944/5638748).
The FITS primary records `C20RECP` and `O3S2DEN=HA6562`. The manifest
also records the coefficients, scatters, prior and branch interval.

The original [SFR+Z.py](../SFR+Z.py) divides both line groups by Hβ.
Hβ cancels in that ratio, while the original uncertainty counts both
Hβ terms. The [comparison](../scripts/check_curti20.py) reproduces that
behaviour with `o3s2_balmer="HB4861"`. The archive reader continues to
return the original values. In the fresh reader, `legacy=True` applies
the acceptance masks to the stored recipe. It does not change the recipe.

## Six inversions

Here O, N and S denote [O III] 5007, [N II] 6584 and the sum of the
[S II] doublet. All logarithms are base ten. The final column gives the
constant term added in quadrature to the propagated error in dex.

| Index | Method | Logarithm argument | Scatter |
| ---: | --- | --- | ---: |
| 0 | O3N2 | (O/Hβ) / (N/Hα) | 0.09 |
| 1 | O3S2 | (O/Hβ) / (S/Hα) | 0.11 |
| 2 | RS32 | O/Hβ + S/Hα | 0.08 |
| 3 | R3 | O/Hβ | 0.07 |
| 4 | N2 | N/Hα | 0.10 |
| 5 | S2 | S/Hα | 0.06 |

The [v1 solver](../src/sigmango/metallicity/curti20.py) inverts each
polynomial in `x = 12 + log10(O/H) − 8.69`. The MAUVE branch rule
keeps solutions in the closed interval [−0.7, 0.3]. Imaginary parts
up to 10⁻⁸ count as real. If none pass, the closest to real may be
retained up to 10⁻⁶. Apply the interval after that test. Multiple
solutions use the nearest D16 abundance when D16 lies in [7.63, 9.23],
otherwise the nearest to 8.69. Ties follow the original solver order.
There is no clipping to a branch boundary. Identical line ratios share
a polynomial solve and retain a separate prior decision at each pixel.

Positive finite fluxes are required for each constituent line. A solution
can survive a missing line error. The leading validity flag preserves
the original error requirements. O3N2, O3S2 and RS32 require finite
errors and a nonzero slope. R3, N2 and S2 require strictly positive
finite errors. An undefined inverse derivative leaves the error missing.
The [input masks](quality.md#abundances-and-plasma) record the flux
and error requirements before inversion. O3S2 and RS32 share
`C20_O3S2_RS32_INPUT_OK` for the Hα recipe. Their root counts and
accepted solutions remain independent.

The line error propagation treats the corrected inputs as independent.
RS32 adds the linear ratios and propagates their absolute errors before
taking the log. For each method, divide the log-ratio error by the
absolute polynomial slope and include the tabulated scatter above.
Near a turning point the propagated error can be large.

## Reading the product

Run the [build commands](calculations.md#build-one-cube) or set
`SIGMANGO_P5_BUILD=P525-IC3392-20261215-v1` for the current saved products.
All C20 arrays match the earlier `P515-IC3392-20261214-v1` build.

```python
import os
from pathlib import Path
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
build = os.environ["SIGMANGO_P5_BUILD"]
layout = Layout.from_workspace(Run("IC3392", "7000"), root)
gas = read_fresh(layout.build_dir(build) / "manifest.json", "gas")
z = gas.images["O_H_COMBINED_C20"]
z_hii = gas.view("O_H_COMBINED_C20", "HII")
dz_hii = gas.view("O_H_COMBINED_C20_ERR", "HII")
n = gas.images["COMBINED_C20_NMETHOD"]
multi_s2 = gas.images["C20_S2_NROOT"] > 1
```

Since schema 0.9, gas files store four combined maps, `O_H_COMBINED_C20`,
`O_H_COMBINED_C20_ERR`, `COMBINED_C20_SCATTER` and
`COMBINED_C20_NMETHOD`. The reader recomputes all 13 combined fields
from the six individual pairs, verifies those four and exposes the
other nine by name. Earlier files retain the original images.

Gas schema 0.10 retains all six individual abundance and uncertainty
pairs. The reader recovers all 17 [individual quality fields](gas-hdu-review.md#individual-c20-diagnostics)
by name from the full-precision corrected line fluxes, errors and
`O_H_D16` used in the original calculation. Schema 0.11 writes NaN for
D16 results outside 7.63–9.23. The original C20 calculation already
uses 8.69 for both missing and out-of-range D16, so its branch choice
is unchanged. With [schema 0.12](gas-hdu-review.md#d16-calibration-range)
the displayed D16 range changes to 7.76–9.24. The original solver still
receives the unmasked D16 input. The reader and the Hβ comparison script
recover it from the corrected fluxes before applying the original
interval. The revised solver has no D16 input.

| Image or pattern | Meaning |
| --- | --- |
| `C20_<method>_NROOT` | Signed count. −1 for an unavailable ratio, 0 for no allowed solution, positive for the number of candidate roots. |
| `C20_<method>_INPUT_OK` | Input check for each ratio. O3S2 and RS32 share `C20_O3S2_RS32_INPUT_OK`. |
| `O_H_<method>_C20_VALID` | Boolean mask for an accepted solution, independent of HII or SF. |
| `COMBINED_C20_NMETHOD` | Leading count of contributors with a finite abundance and a positive finite error. |
| `COMBINED_C20_METHOD` | Index of the largest weight. −1 for none. Equal weights use the first index above. |
| `O_H_COMBINED_C20_VALID` | Finite combined abundance. Available through `gas.masks` as well as `gas.images`. |
| `O_H_<method>_C20`, `O_H_<method>_C20_ERR` | One numerical abundance and its uncertainty. The same naming applies to COMBINED. |
| `C20_<method>_WEIGHT` | Fraction of total inverse variance, zero for a non-contributor. |
| `COMBINED_C20_SCATTER` | Weighted RMS spread between methods in dex. |
| `COMBINED_C20_IVAR_ERR` | Inverse-variance component of the combined uncertainty in dex. The reader also accepts the historical name `COMBINED_C20_FORMAL_ERR`. |

The MAUVE combination averages the abundances in dex with weights
`1 / σ²`. The inverse-variance term is `1 / sqrt(sum(weights))`. Add it in
quadrature to the weighted RMS about that mean. With one contributor
the RMS is zero. With none, the result and both error components are
NaN. Shared lines and Balmer attenuation introduce covariance that this
preserved combination omits. The method count does not measure the
number of independent observations.

## Verification

[Run the IC3392 comparison](calculations.md#verify-ic3392) in fresh
scratch space. The verification uses two separate controls.

1. Replay the original O3S2 and combination against the frozen driver.
   Compare this recipe to the archived arrays, including the method code.
2. In a disposable copy of the pinned driver, change only the sulphur
   denominator, its input checks and error to Hα. Compare against the
   new FITS files. Check the forward polynomials, root counts, contributor
   weights and reconstructed mean and total error on the reopened images.

The report separates `controls`, `c20.legacy_controls`, `archive`,
`c20.published_vs_archive` and `c20.published_minus_legacy`. Each paired
difference uses spaxels with both estimates and counts gained and lost
solutions separately. The reported medians are spatial statistics.
The [survey catalogue](survey-catalogue.md#spectra-and-uncertainties)
infers integrated abundances from aperture spectra.

In the saved IC3392 build all 59 C20 comparisons per recipe and band
agreed exactly. The forward log-ratio residual was below 6 × 10⁻¹⁵
for all six methods. The correction preserved combined coverage and
the dominant method in both bands. O3S2 itself gained and lost some
solutions at the branch limits. Relative to the archived Hβ products
the Hβ replay differed by at most 1.25 × 10⁻¹⁴ dex in abundance and
4.04 × 10⁻¹¹ dex in uncertainty. The largest error residual occurs
in N2 near a turning point with two admissible roots.

## NGC4567 and NGC4568

The optional [pair check](../scripts/check_pair_c20.py) reads the
7000 inherited gas products, spatial binning from the SFH16 file,
the original spatial mask and the photometric segmentation in `further`.
It tests the original recipe on the corrected lines already in the
file. It does not require an nGIST rerun.

```bash
python -B -m scripts.check_pair_c20 --further .. --report "$TMPDIR/pair-c20.json"
```

Use the primary image of `NGC4567_8_photometric_segmentation_7000.fits`
only to define integrated member apertures. Keep the spatial C20 maps
and validity flags on the shared cube grid.
Labels 1 and 2 identify NGC4567 and NGC4568, 0 is mixed and NaN is
outside. The generating code and FITS cards give a 20–80% mixing
interval. The 32–68% notebook text is stale. The unsuffixed file has
a different footprint even where the WCS agrees. Check the requested
mask and the native grid before any 8900 comparison.

The integrated MZR notebook assigns spaxels. The Ke01 notebook takes
only bins wholly assigned to one member. A bin can span a member and
mixed spaxels. Keep these selections distinct when measuring each
member, the mixed region and the whole cube.
