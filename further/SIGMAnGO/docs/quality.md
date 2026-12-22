# Reading the leading quality images

The primary header is HDU 0. Each `FRESH-1` file places all its
`SECTION=quality` images next, before the measurements. Select fields
by name. The available lines and therefore the positions change with
the run. The manifest lists the ordered names in `products[family].quality`.
For IC3392 use `P525-IC3392-20261215-v1` for gas and EW and
`P5B-IC3392-20261214-v1` for the three stellar fits. The P525 gas quality
section contains the information needed to reconstruct the 146 named
Boolean images in the [driver control](../scripts/fresh_control.py)
before spatial model fitting. Each derived property still has one
shared measurement image across regions.

## Storage and missing values

| Class of image | FITS type | How to select |
| --- | --- | --- |
| Stored Boolean selections in `gas.masks` or `stellar.masks` | uint8 | 1 satisfies the named condition, 0 otherwise. The reader converts them to Boolean arrays. |
| Individual `<LINE>_FLAG` images since gas schema 0.8 | float32 | 1 detected, 0 usable non-detection, NaN missing or invalid. Test equality to 1 to select detections. |
| Independent `NII_BPT` and `SII_BPT` | int16 | −1 means non-detection or invalid input, 0 means unclassified, 1 to 3 are stable classes. |
| BPT centre, offsets and common offset classes (internal since 0.7) | int16 | 0 means no class at that position or no common offset class. Values 1 to 3 describe the diagram geometry before detection cuts. |
| `PG16_LOG_INF` | int16 | −1 for negative infinity, 1 for positive infinity, 0 otherwise, including NaN. |
| [Plasma solver flags](#plasma-solver-flags) | int16 | −99 for missing central input. Interpret the bits only on nonnegative values. |
| Native `NII_HA_BPT` and `SII_HA_BPT` in earlier files | float64 | Since schema 0.7 use the matched [nGIST maps](../src/sigmango/nebular/lines.py) with their own code conventions. |
| C20 method and counts | int16 | Use the specific conventions below. |
| Ten [model flags](combined-models.md#select-a-result) | int16 except int32 for `PYQZ_FLAG` | −99 means no code. Compare each state explicitly. Inspect the model input mask and any recorded exceptions. |
| EW `CONT_HA_NPIX` | int32 or int64 | Zero for no counted samples. Positive counts are repeated across the bin. |

The new signed diagnostics use −99 outside a requested regional view.
Boolean masks use false there. The on-disk images cover the full grid.
Counts in a FITS image are counts of pixels. To count independent
fitted spectra, count distinct eligible spatial `BINID` values.

## Gas footprint and detection

Since gas schema 0.2, `KEEP` and `VALID_BIN` are internal. To inspect them,
use the matched nGIST spatial mask and spatial `BINID` listed in the
manifest. The 0.1 gas files include both masks in `gas.masks`.

[Spatial binning and mask alignment](../src/sigmango/nebular/lines.py)
precede the [line tests](../src/sigmango/regions.py). The Boolean
conditions below use the stored `CUT_SN` and `NOISE` values, respectively
3 and 20 in the comparison files. The flux unit is 10⁻²⁰ erg s⁻¹ cm⁻².

Since schema 0.8 the five individual line masks below share one float32
image. The detection decision uses the observed line before the dust
correction. A missing or invalid uncertainty gives NaN. A finite
nonpositive flux with a finite positive error gives 0.

```python
import numpy as np

flag = gas.view("HA6562_FLAG")
detected = flag == 1
non_detected = flag == 0
unusable = np.isnan(flag)
```

For earlier files, `gas.view` derives the flag from DETECTED and
UNUSABLE. Across versions, use `gas.masks["HA6562_GOOD"]` for the
original raw comparison. The [reader](../src/sigmango/io/line_flags.py)
uses the manifest's optional `line_comparison_exceptions` to restore
raw GOOD or BAD comparisons that were true at a NaN flag. The values
are zero-based flat indices in row-major order. This preserves both
comparisons for BPT cases and the Balmer selection. Use the separate
summed-line tests when the diagnostic requires a sum.

| Name or suffix | Expression or source |
| --- | --- |
| `KEEP` | Native MASKFILE row equals zero, reshaped in row-major order. |
| `VALID_BIN` | Finite spatial BINID ≥ 0. Bin zero is valid. |
| `<line>_GOOD` | Raw F/σ ≥ 3 and F ≥ 20. |
| `<line>_BAD` | Raw F/σ < 3 or F < 20. With NaN, both GOOD and BAD can be false. |
| `<line>_UNUSABLE` | Nonfinite F or σ, or σ ≤ 0. |
| `<line>_DETECTED`, `<line>_FAILED` | Usable and GOOD, or usable and failing GOOD, respectively. |
| `MODEL_RAW_INPUT_OK`, `MODEL_CORR_INPUT_OK` | KEEP and VALID_BIN with all six fluxes and errors positive and finite in the specified [input set](model-inputs.md). No region or S/N selection. |
| `PYQZ_EXCEPTION` | The spatial pyqz call raised an exception for this eligible BINID. The manifest records the reason. For NebulaBayes and JY22, test bit 16 of their nonnegative flags. |

Since gas schema 0.6, the reader restores the two model selections from
the full signed status images. Use `NB_VALID != -99` or `PYQZ_VALID != -99`
for corrected inputs and `JY22_VALID != -99` for raw inputs. Status 0
means the input passed and the model failed to produce a valid solution.
Direct lookup in `gas.masks` works across versions. Iterating over the
keys lists the stored masks only.

## Gas classifications

The [two-diagram selection](../src/sigmango/regions.py) uses corrected
ratios. For each diagram the centre and four axis offsets at ±1σ
give five classes. Nitrogen classes 1, 2, 3 denote HII, composite and
AGN regions of the diagram. Sulphur classes denote HII, LINER and
Seyfert regions. A positive diagram code needs finite coordinates and
errors and agreement of all five classes. Each diagram requires its
own raw lines to pass DETECTED in schema 0.23 and GOOD in earlier
files. A zero fit error can pass GOOD but fails DETECTED.

The joint schemes in the [original driver](../SFR+Z.py) use different
conditions. Let `n` and `s` denote central classes. Let `ns` and `ss`
be the common class of the four offsets or zero when they disagree.
`pair` means that all nitrogen offsets lie in classes 1 or 2. `cases`
requires BALMER and a defined GOOD or BAD outcome for each of [N II]
6583 and [O III] 5006. Define the two classification domains as

```text
classified1 = cases AND (pair OR ns = 3) AND n > 0 AND ss > 0 AND s > 0
classified2 = ((pair AND n in {1, 2}) OR ns = 3) AND ss > 0
```

| Name | Selection |
| --- | --- |
| `BALMER` | Both Hα and Hβ pass GOOD. |
| `HII+COMP` (alias `SF`) | classified1, n in {1, 2} and s = 1. |
| `HII` | cases, pair, n = 1 and ss = 1. |
| `NONSF`, `NONHII` (internal) | classified1 excluding HII+COMP, or classified2 excluding HII. |
| `UNCLASSIFIED1`, `UNCLASSIFIED2` (internal) | BALMER outside the respective classification domain. |
| `SFR_UPPER` | Treat every finite SFR_HA outside HII as an upper limit. Includes unclassified spaxels and Balmer non-detections. |
| `UPPER` (internal) | Hα BAD, or Hα GOOD and Hβ BAD. Can overlap NONHII. |
| `SUBSTITUTED` (internal) | Outside BALMER with a finite Hα input after taking the larger of the raw flux and the noise floor. Applies only to SFR. |

Since gas schema 0.3, files store `HII+COMP` for scheme 1. Earlier files
store `SF`. Both names work with `read_fresh`. Gas schema 0.23 keeps
`NONSF`, `NONHII`, `UNCLASSIFIED1` and `UNCLASSIFIED2` internal.
Use them as region arguments to `gas.view`. The reader computes the
two domains independently or uses stored masks in earlier files.

Missing SFR gives zero in `SFR_UPPER`. Require finite SFR for either
sample. Among flagged spaxels, `BALMER` identifies those with measured
decrements. The flag carries no confidence level. Use
`gas.view("SFR_UPPER")` across all native versions and
`gas.view("UPPER")` for the older raw Balmer selection alone.

At positive reddening, schema 0.20 gives corrected Hα and Hβ a
[shared fractional error](gas-hdu-review.md#corrected-flux-uncertainties).
For measured zero colour excess, schema 0.21 uses [paired draws](gas-hdu-review.md#detections-at-zero-reddening)
with the decrement floor applied in each draw. For positive reddening,
schema 0.22 computes the [BPT offsets](gas-hdu-review.md#bpt-ratio-uncertainties)
using raw fit errors and the shared decrement. Schema 0.23 adds
[paired draws for the three BPT ratios](gas-hdu-review.md#exact-bpt-reconstruction)
at detected zeroes. Use the file's own schema to reconstruct earlier
selections. The manifest contains one list per axis, in row order
over the detected measurements with both Balmer lines detected and
zero reddening. Keep the manifest with the FITS file.

Use `gas.bpt_ratios()["nii"]` for the measured log₁₀([N II]/Hα)
and its error in dex. The keys `sii` and `oiii` give the [S II]
doublet over Hα and [O III] over Hβ in the same format. An unavailable
ratio and its error are NaN. The independent diagram code is −1 if
either required axis is unavailable. Code 0 denotes a measured point
without a stable class.

The four stored BPT fields are `NII_BPT`, `SII_BPT`, `HII` and
`HII+COMP`. The [reader](../src/sigmango/io/fresh.py) reconstructs
the 14 diagnostics below using the same [diagram calculation](../src/sigmango/regions.py)
as the builder. Use `gas.images[name]` or `gas.view(name, "HII")` to
inspect a diagnostic. Iterating over `gas.images` lists the physical
extensions. A geometric class can survive a non-detection
or an incomplete ratio because the original inequalities test the
coordinates separately. A diagram class alone cannot identify the
physical ionising source.

| Internal diagnostic | Expression in the original selection |
| --- | --- |
| `NII_BPT_CENTRE`, `SII_BPT_CENTRE` | `n` and `s` from `apply_bpt_masks(x,y)`, with x the corrected log line ratio to Hα and y the corrected log [O III]/Hβ. |
| `NII_BPT_LEFT`, `RIGHT`, `DOWN`, `UP` and corresponding `SII_BPT_*` | The same inequalities at (x−σₓ,y), (x+σₓ,y), (x,y−σᵧ) and (x,y+σᵧ). One signed code replaces three class indicators at each position. |
| `NII_BPT_STABLE`, `SII_BPT_STABLE` | `ns` and `ss` from the four offsets alone. The independent BPT images also require agreement with the centre. |
| `NII_BPT_PAIR` | `mask_classified1_N2_HII_Comp`. All four offsets lie in HII or composite. They may straddle that boundary. |
| `BPT_CASES` | `BALMER & (NII6583_GOOD OR NII6583_BAD) & (OIII5006_GOOD OR OIII5006_BAD)`. Sulphur uses the doublet GOOD test and its complement. |

The [mask index](../schemas/legacy_masks.csv) gives each original name,
its assignment in `SFR+Z.py` and the equivalent expression in the
reader. The names refer to Boolean masks or signed codes as returned by
`read_fresh`. For direct FITS access, convert uint8 masks to Boolean before
using `~`. The [index generator](../scripts/mask_index.py) uses the same
[original_states function](../scripts/check_masks.py) as the comparison.
It reconstructs both classification schemes,
each diagram separately, the joint `both` and `either` alternatives,
the Balmer cases, the individual raw comparisons and the calibration
masks. For example, with the [gas reader](calculations.md#select-a-map)
the HII selection follows directly from four internal diagnostics.

```python
import numpy as np

m = gas.images
hii = (m["BPT_CASES"] & m["NII_BPT_PAIR"] &
       (m["NII_BPT_CENTRE"] == 1) & (m["SII_BPT_STABLE"] == 1))
np.testing.assert_array_equal(hii, gas.masks["HII"])
sf_sfr = gas.view("SFR_HA", "SF")
```

For IC3392, selecting both signed codes equal to 1 misses part of
HII. Selecting nitrogen code 1 or 2 and sulphur code 1 also misses
part of SF. Both intersections are strict subsets in these runs.
Use the named selection first and then choose the diagnostics needed
for the analysis. The last column counts the pixels retained for
the raw six-line aperture.

| Band | Selection | Selected pixels | Missed by code intersection | Aperture pixels |
| --- | --- | ---: | ---: | ---: |
| 7000 | HII | 15,088 | 2,766 | 15,031 |
| 7000 | SF | 18,378 | 4,938 | 18,321 |
| 8900 | HII | 14,845 | 2,989 | 14,845 |
| 8900 | SF | 18,029 | 5,283 | 18,029 |

The same 57 pixels drop out of both 7000 Å apertures. They belong
to spatial BINID 2775. The [S II] doublet sum is positive, but the
individual `SII6730` flux is zero. The joint classification uses the sum.
The model inputs require each component to be positive.

NONHII overlaps UPPER in 20,960 and 18,488 pixels respectively.
These selections cannot be summed as disjoint populations.

## Abundances and plasma

Since gas schema 0.11 the seven non-C20 strong-line maps store NaN on
rejection. Each `_VALID` selection matches the finite pixels of its own
map. The reader uses the corrected fluxes to recover the PG16 flags,
input checks and ratio limits, including where the abundance is missing.
All 19 checks remain accessible by name. Schema 0.12 introduced the
[D16 interval](gas-hdu-review.md#d16-calibration-range) and schema 0.13
the [PG16 S interval](gas-hdu-review.md#pg16-calibration-range). Use only
`O_H_PG16_SCAL` and `O_H_PG16_SCAL_VALID` in the reader for all versions.

Since gas schema 0.10 the six individual C20 root counts, five input
checks and six validity masks are internal. Use their original names
in `gas.images`, for example `gas.images["C20_N2_NROOT"]`. The Boolean
checks also work in `gas.masks`. The reader reconstructs the original
selections from full-precision corrected measurements. From schema 0.12
it recomputes the original unmasked D16 input to C20 from those fluxes.

In schema 0.17, [7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23](gas-hdu-review.md#shared-abundance-cut)
is a final requirement for all resolved strong-line abundances. Apply
this after the individual checks below. A rejected abundance can still
have a valid index, valid inputs and a mathematical solution.

| Images | Conditions |
| --- | --- |
| `PG16_UPPER`, `PG16_LOWER` | Finite log₁₀(1.34 [N II] 6583 / Hβ) ≥ −0.6 or < −0.6, respectively. |
| `PG16_LOG_INF` | The original `upper_mask` is `PG16_UPPER OR (PG16_LOG_INF == 1)`. For `lower_mask` use `PG16_LOWER OR (PG16_LOG_INF == -1)`. NaN passes neither comparison. |
| `<diagnostic>_IN_RANGE` | [M13 and PP04 intervals](calculations.md#what-the-maps-contain) on the finite log index. From 0.15, M13 requires −1.1 < O3N2 < 1.7 or −1.6 < N2 < −0.2. Earlier files include the M13 endpoints. From 0.16, PP04 requires −1 < O3N2 < 1.9 or −2.5 < N2 < −0.3. Earlier files use O3N2 ≤ 1.9 or −2.5 ≤ N2 ≤ −0.3. |
| `N2S2_N06_INPUT_OK` | From schema 0.14 require finite positive corrected [N II] λ6583 and each [S II] line. Earlier files also require finite positive Hα. |
| `O_H_N2S2_N06_VALID` | Require eligible inputs and a finite root. From schema 0.14 apply [7.05 < 12 + log₁₀(O/H) < 9.25](gas-hdu-review.md#n2s2-n06-calibration-range). Both endpoints are excluded. |
| `N2_M13_INPUT_OK`, `N2_PP04_INPUT_OK`, `O3N2_M13_INPUT_OK`, `O3N2_PP04_INPUT_OK` | Require finite positive corrected [N II] and Hα, plus [O III] and Hβ for O3N2, with the corresponding index in range. |
| `O_H_O3N2_M13_VALID`, `O_H_N2_M13_VALID` | Require eligible inputs and a finite result. Schemas 0.15–0.16 omit the abundance cut. [N2 saturation near −0.4](gas-hdu-review.md#m13-calibration-ranges) reduces sensitivity. Keep measurements below the upper index limit of −0.2. |
| `O_H_O3N2_PP04_VALID`, `O_H_N2_PP04_VALID` | Require eligible inputs and a finite result. Only schema 0.16 omits the abundance cut. Use the [cubic N2 calibration](gas-hdu-review.md#pp04-calibration-ranges). |
| `O_H_<method>_VALID` for [D16 and PG16_SCAL](../src/sigmango/metallicity/strong_lines.py) | D16 uses [7.76, 9.24] from 0.12 and PG16_SCAL uses [7.12, 8.72] from 0.13. Earlier versions of each used [7.63, 9.23]. |
| `C20_<method>_NROOT` | −1 for missing input, 0 for no allowed root, positive for the number of allowed roots. |
| `C20_<method>_INPUT_OK` | Positive finite constituent fluxes and finite errors, with positive errors for R3, N2 and S2. The Hα recipe uses `C20_O3S2_RS32_INPUT_OK` for both O3S2 and RS32. Roots depend on fluxes alone. |
| `O_H_<method>_C20_VALID` | [C20 inversion](../src/sigmango/metallicity/curti20.py) found a finite root with finite input errors. R3, N2 and S2 require positive errors. O3N2, O3S2 and RS32 require an invertible slope. Check the output error separately. |
| `COMBINED_C20_NMETHOD` | Number of contributing methods (0–6). Use this stored count to identify single-method results. |
| `COMBINED_C20_METHOD`, `O_H_COMBINED_C20_VALID` | Since schema 0.9 the reader recovers the [largest weight index](curti20.md#reading-the-product) from 0 to 5 or −1 for none and tests whether the combined abundance is finite. |
| `SII_DENSITY_VALID`, `NE_SII_FILLED` | Both sulphur lines detected. The second flag marks a substitution of 20 in `NE_SII_ALL` on the finite velocity footprint when detection or a finite density is missing. |
| `NE_SII_FIXED20`, `NE_SII_FLOOR` | Explicit low-density assignment with zero formal error, or low-density saturation of the lookup without the explicit assignment. |
| `NE_SII_EXACT_HIDEN`, `NE_SII_EXACT_FAILED` | A positive finite ratio with a missing interpolant or density ≥ 10⁴ cm⁻³ triggered exact inversion. The second flag marks failed attempts, which keep the interpolant. |
| `NE_SII_ERR_FALLBACK`, `NE_SII_ERR_MISSING` | With a finite central ratio, at least one perturbed endpoint was replaced by 20, or the ratio error was nonfinite. |
| `COMMON_TE` | Detected Balmer and [S II] lines and finite measured density. |
| `NII6548_6583_DETECTED`, `OII7325_DETECTED`, `OIII4959_5007_DETECTED` | Detection of the raw sum with finite errors added in quadrature. No finite errors gives NaN. The latter two groups are needed for the red oxygen method. |
| `NII_TE_VALID`, `NII_K25_IN_RANGE`, `NII_K25_VALID` | COMMON_TE with detected [N II] 5754 and a detected nebular sum. The temperature interval 8000 ≤ Tₑ ≤ 13000 K is tested independently. K25 validity requires both conditions. |
| `NII_OII7325_VALID` | NII_TE_VALID plus detections of both oxygen sums. Check each finite ionic result separately. |

The [plasma solver](../src/sigmango/metallicity/direct_method.py)
omits the red oxygen group at 7000 Å and the [S III] 9069 group in
both regular runs. Its [guide](plasma.md) describes the retained
synthetic long-wavelength tests. Model exception records live beside
the model recipes in the gas manifest. Each aperture has its own
fit and recovery record.

At 7000 and 8900 Å, zero corrected Hβ gives a positive infinite PG16
diagnostic in 1,813 and 1,824 pixels. The original upper comparison
includes these pixels. None passes `O_H_PG16_SCAL_VALID`. The K25 temperature
interval contains 9,698 and 9,649 pixels respectively. Applying the
line detections reduces those counts to 14 and zero.

## Plasma solver flags

Check `flag >= 0` before testing a bit. A zero flag records an evaluation
without any of the events below. Also check the detection masks, the
finite result and the calibration range. The original density floor,
fill and exact-inversion flags remain separate.

| `NE_SII_SOLVER_FLAG` bit | Event |
| --- | --- |
| 1, 2, 4 | Exact [S II] inversion raised at the central, low or high ratio, respectively. `NE_SII_EXACT_FAILED` covers all central failures, including a returned NaN. |
| 8, 16 | Low or high exact inversion failed, including a nonpositive or nonfinite return. A finite interpolant may remain. |
| 32, 64 | Low or high endpoint replaced by 20 cm⁻³. Missing uncertainty can set both bits and give a zero error. |

The temperature and ionic solvers use the following convention.
`TE_NII_SOLVER_FLAG` is present in both bands. Only 8900 Å includes
`O_PLUS_SOLVER_FLAG` and `O_DPLUS_NII_OII7325_SOLVER_FLAG`. With longer
coverage `TE_SIII_BR24_SOLVER_FLAG` and `O_DPLUS_BR24_SOLVER_FLAG`
follow their methods. Both oxygen chains share the same O⁺ solve.

| Bit | Event |
| --- | --- |
| 1, 2 | Central vector call retried as scalar calls, or this scalar call raised, respectively. |
| 4 | Central result nonfinite or nonpositive after an attempted solve. |
| 8 | Positive finite temperature outside 1,000–30,000 K. |
| 16 | At least one input uncertainty missing for a valid central result. |
| 32, 64 | At least one requested low or high perturbation gave no finite result. |
| 128, 256 | A perturbation required scalar retries, or a scalar perturbation raised, respectively. |

Multiple events add their bits. The formal error uses the finite
quadrature terms that remain. For instance, a finite temperature with
bit 32 can still have a finite error from another input. Test for
missing terms before weighting results by their formal uncertainty.

## Stellar and EW products

In [stellar schema 0.2](stellar.md#what-the-images-measure) the five
stellar checks below run internally. They appear as HDUs only in the
earlier reference files. Use finite `LOG_MSTAR` for mass support and
check error coverage separately.

| Image | Source and meaning |
| --- | --- |
| `PHOT_VALID`, `PHOT_BIN_VALID` | Finite observed R magnitude, then membership in a valid spatial bin as well. |
| `PHOT_USE_STAT` | The [bin photometry](../src/sigmango/stellar/photometry.py) uses a finite nonnegative STAT error from the contributing subset. Schema 0.2 leaves the photometric error missing if no usable variance exists. |
| `STELLAR_EBV_ERR_USED`, `STELLAR_MASS_VALID` | The [mass calculation](../src/sigmango/stellar/mass.py) has finite corrected photometry and a finite reddening error, or a finite positive mass, respectively. |
| `CONT_HA_NPIX` | [EW](../src/sigmango/ew.py) counts finite continuum samples in the Hα window. A positive count can still give a zero mean continuum. |

## Reproduce the inventory

The seven IC3392 files contain 354 leading quality images. Read the
ordered list from the manifest. The following indices apply to this
private run and start after HDU 0.

| Product | Boolean images | Codes or counts | Quality HDUs | Measurement HDUs |
| --- | ---: | ---: | --- | --- |
| 7000 gas | 119 | 37 | 1–156 | 157–258 |
| 8900 gas | 142 | 39 | 1–181 | 182–299 |
| Both EW files, each | 0 | 1 | 1 | 2–4 |
| Regular 7000, 7000 SFH16 and 8900 stellar, each | 5 | 0 | 1–5 | 6–18 |

Neither regular stellar run nor the SFH16 fit supplied a reddening
uncertainty for propagation. In each file the photometric mask contains
95,621 pixels. Requiring bin membership retains 94,891 pixels in both
7000 fits and 94,575 at 8900. All contributing bins used STAT errors.
The two EW files use the respective regular bin grids. All bins had
continuum samples and a finite velocity.

The [inventory script](../scripts/quality_inventory.py) verifies the
manifest, checksums and HDU positions for each file. It reports the
stored type and pixel counts by code. For the continuum count it
reports the number of zeros and the maximum.

The [mask comparison](../scripts/check_masks.py) uses the pinned
`SFR+Z.py` with the development Hα denominator for O3S2. It compares
all 146 two-dimensional Boolean arrays at the end of the two region
selections in each run. The [gas controls](calculations.md#verify-ic3392)
also test the original Hβ denominator. The [independent PyNeb
calculation](../scripts/check_solver_flags.py) reads the verified
P5.20D lines, densities and temperatures. It recomputes all six supported
solver flag maps, grouping identical inputs including uncertainties.
Unexpected vector failures stop this comparison. Synthetic tests
exercise the retry and exception paths.

Use a fresh scratch directory outside the checkout and workspace for the
following commands. The scripts refuse to replace an existing report.

```bash
. ./.env.local
export PYTHONPATH=src
export SIGMANGO_P5_BUILD=P525-IC3392-20261215-v1
python -B -m scripts.quality_inventory \
  --workspace "$SIGMANGO_WORKSPACE" --build "$SIGMANGO_P5_BUILD" \
  --stellar P5B-IC3392-20261214-v1 --output "$TMPDIR/quality.json"
python -B -m scripts.check_masks --workspace "$SIGMANGO_WORKSPACE" \
  --build "$SIGMANGO_P5_BUILD" --scratch "$TMPDIR" --report "$TMPDIR/masks.json"
python -B -m scripts.mask_index | diff - schemas/legacy_masks.csv
```

The saved [report set](combined-models.md#verification) includes the
per-mask counts, solver distributions, HDU positions and input digests.
Point the regression tests at this complete set to check the recorded
results against the files.

```bash
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_QUALITY_REPORT="$SIGMANGO_WORK/$SIGMANGO_P5_BUILD/quality.json"
python -B -m pytest -q tests/regression/test_quality_inventory.py
```
