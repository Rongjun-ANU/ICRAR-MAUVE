# SIGMAnGO native HDU index

**FRESH-1 · schema 0.1 · 20 December 2026 · P11.1 review**

[Stellar](#stellar) · [Hα EW](#equivalent-width) · [Gas selections](#gas-selections) · [Individual line masks](#individual-line-masks) · [Diagnostic flags](#diagnostic-flags) · [Gas measurements](#gas-measurements) · [Photoionisation](#photoionisation) · [Plasma](#plasma) · [Coverage and omissions](#coverage-and-omissions)

The tables give the order on disk for **seven IC3392 files**. Each row
maps one exact field name to its zero-based HDU index in each applicable
run. The two gas columns share one row where the names match.
`PRIMARY` labels the header at index 0. It has no image or EXTNAME.
A dash in an index column means absent. Look up images by EXTNAME.
The [plasma and model review](plasma-model-review.md) decodes the flags
and shows how many distinct fitted bins survive each selection.

| File | Mask images | Other quality images | Measurements | HDUs including primary |
|---|---:|---:|---:|---:|
| Stellar, each regular run and 7000 SFH16 | 5 | 0 | 13 | 19 |
| Hα EW, each regular run | 0 | 1 | 3 | 5 |
| Gas, 7000 | 119 | 37 | 102 | 259 |
| Gas, 8900 | 142 | 39 | 118 | 300 |

### Reading a row

- **Mask** means `uint8` with `MASKTRUE=1`. One satisfies the named
  condition. For a failure or substitution mask, one marks the problem.
  Zero means the condition is false and can include pixels outside the
  footprint. Convert bytes to Boolean before using `~`.
- **Status** is a signed integer. Compare with `== 1` for yes and
  `== 0` for no. A missing `−99` is truthy in Python. For **Bits**,
  test only nonnegative values. Multiple events add. **Digits** are
  decimal diagnostics. **Class**, **Code** and **Count** have their own
  conventions below. A zero is meaningful in many of them.
- **Units** show the stored scale and physical unit, including cases
  where `BUNIT=1` and `PHYSUNIT` and `SCALE` carry the interpretation.
  Flux unit **F** is 10⁻²⁰ erg s⁻¹ cm⁻². **Z** denotes 12 + log₁₀(O/H).
  **dex** labels log errors or residuals. Check finite values and
  uncertainties separately. Missing floating values usually use NaN.
  Signed infinities in NebulaBayes bounds carry direction.
- **Quality** is the leading section after the primary. Measurement
  sections also contain statistics, interval endpoints and one peak
  count. The role column describes the quantity independently of its
  FITS section. Bin fits repeat across contributing spaxels. Count
  independent fits with the matched upstream spatial `BINID`.
- The listed indices refer to full images. `read_fresh(...).images`
  retains them. The reader converts Boolean masks and exposes them in
  `.masks` too. A regional `.view()` fills exterior masks with false,
  signed diagnostics recognised by the reader with −99, and other
  fields with NaN. Some measurements receive additional legacy cuts.
  See [reader logic](../src/sigmango/io/fresh.py) and [quality definitions](quality.md).

### Reference and recipe

The three stellar products come from `P5B-IC3392-20261214-v1`. Gas
and EW come from `P525-IC3392-20261215-v1`. The 626 positions below
cover 354 quality images, 265 measurement images and seven primaries.
The seven NGC4321 P72 layouts and the NGC4698 P72 7000 EW layout
also match their corresponding IC3392 names, positions and field
metadata. Coverage and the available upstream maps can change a layout.

**December 18 change.** The saved gas references predate `EBVND`.
Their raw Balmer decrement can give positive E(B−V) for weak lines.
The current [resolved correction](../src/sigmango/nebular/extinction.py)
uses `EBVND=0` when BALMER fails and Hα, Hβ or stellar velocity is
finite. The error is NaN and corrected lines retain the observed flux
and error. Without any of those footprint indicators the extinction
is missing. A detected pair at or below the intrinsic ratio gives a
measured zero with its propagated error where available. The integrated
path still corrects summed fluxes. These recipes share extension names.
The primary and manifest identify the build.

## Stellar

The table records the **saved 0.1 layout**. The current writer uses
[stellar schema 0.2](stellar.md#what-the-images-measure), with 14 HDUs
or 15 when Monte Carlo M/L errors are available.

All three fits have the same indices. Regular 7000 and 8900 use their
own inputs. SFH16 uses regular 7000 spatial bins and its own SFH maps,
weights and CONFIG. The primary marks `EBVERR=ABSENT` in all three
reference files. Formal errors omit M/L, distance and geometry
uncertainties. See [photometry](../src/sigmango/stellar/photometry.py),
[templates](../src/sigmango/stellar/templates.py) and
[mass](../src/sigmango/stellar/mass.py).

| Index | Name | Role | Storage | Unit | Meaning |
|---:|---|---|---|---|---|
| 0 | `PRIMARY` | Header | header | — | Header only. Identifies the fit, template normalisation, photometry, IMF, attenuation law, EBVERR, distance, pixel area and inclination factor. |
| 1 | `PHOT_VALID` | Mask | uint8 | — | The original spaxel gives a finite observed R magnitude after the ≥90% filter support cut. Includes unbinned spaxels. |
| 2 | `PHOT_BIN_VALID` | Mask | uint8 | — | PHOT_VALID and finite spatial BINID ≥ 0. These spaxels contribute to the bin mean. |
| 3 | `PHOT_USE_STAT` | Mask | uint8 | — | The bin uses STAT errors from its finite subset. Marks all contributing members. A 0 inside PHOT_BIN_VALID denotes the scatter fallback. |
| 4 | `STELLAR_EBV_ERR_USED` | Mask | uint8 | — | Corrected R magnitude and stellar E(B−V) error are both finite. A 0 can indicate missing error or missing photometry. |
| 5 | `STELLAR_MASS_VALID` | Mask | uint8 | — | R luminosity times ML_R is positive and finite. No requirement on the mass error. |
| 6 | `FLUX_R_CORR` | Value | float64 | nanomaggies | Stellar dust-corrected R flux per contributing spaxel from MAGNITUDE_R. |
| 7 | `FLUX_R_CORR_ERR` | Error | float64 | nanomaggies | Formal flux error from MAGNITUDE_R_ERR via the AB flux derivative. |
| 8 | `ML_R` | Value | float64 | M☉/L☉,R | Stellar mass per solar R luminosity in the selected SFH bin. LIGHT weights use the prepared template normalisations and BaSTI R photometry. No M/L error HDU. |
| 9 | `LOGMSTAR` | Value | float64 | log₁₀(Msol) | log₁₀(L_R × ML_R) per valid spaxel. Sum 10 raised to this value across contributing spaxels to obtain a total. |
| 10 | `LOGMASS_SURFACE_DENSITY` | Value | float64 | log₁₀(Msol/kpc2) | log₁₀ of stellar mass per spaxel divided by AREAKPC2 and multiplied by INCLFACT. Projected if inclination is unavailable. |
| 11 | `LOGMSTAR_ERR` | Error | float64 | dex | 0.4 × MAGNITUDE_R_ERR on STELLAR_MASS_VALID. Holds M/L and distance fixed. |
| 12 | `LOGMASS_SURFACE_DENSITY_ERR` | Error | float64 | dex | Formal log-density error from the stellar mass error with geometry fixed. |
| 13 | `MAGNITUDE_R` | Value | float64 | AB mag | R AB magnitude after subtracting Calzetti attenuation at 0.64 μm using stellar E(B−V) from the matching SFH fit. |
| 14 | `MAGNITUDE_R_UNCORRECTED` | Value | float64 | AB mag | Observed Bessell R AB magnitude of the mean flux per contributing spaxel. Shared across the bin. |
| 15 | `MAGNITUDE_R_ERR` | Error | float64 | AB mag | Quadrature of available photometric and stellar attenuation errors. NaN if neither is available. See STELLAR_EBV_ERR_USED. |
| 16 | `MAGNITUDE_R_UNCORRECTED_ERR` | Error | float64 | AB mag | Uncertainty of that magnitude from STAT or the sample standard error of the mean. A singleton fallback gives zero. |
| 17 | `L_R` | Value | float64 | L☉,R | Corrected R luminosity per contributing spaxel from MAGNITUDE_R, the distance modulus and the adopted solar R magnitude. |
| 18 | `L_R_ERR` | Error | float64 | L☉,R | Formal luminosity error from MAGNITUDE_R_ERR with distance fixed. |

## Equivalent width

These regular-run products use the continuum cube and the observed
Hα flux. They are independent of the stellar refit. The
[EW module](../src/sigmango/ew.py) can promote the count to int64.
Both examples store int32. A positive count establishes sample
availability only.

| Index | Name | Role | Storage | Unit | Meaning |
|---:|---|---|---|---|---|
| 0 | `PRIMARY` | Header | header | — | Header only. Identifies the regular run, redshift and maximum continuum sample count. The EW image is PROXY_EWHA at index 4. |
| 1 | `CONT_HA_NPIX` | Count | int32 | count | Number of finite continuum samples across wavelength and spaxels in each bin, repeated on its grid. Zero means no samples or no bin. Check the continuum separately. |
| 2 | `OBS_HA6562_FLUX` | Value | float64 | F | Mean finite observed Hα line flux in the spatial bin before dust correction or the SFR floor. See flux_to_cgs in the EW manifest. |
| 3 | `CONT_HA_MEAN` | Value | float64 | erg s⁻¹ cm⁻² Å⁻¹ | Mean finite rest-frame continuum flux density in the bin over 6557.6–6571.6 Å in vacuum, with the bin velocity and systemic redshift applied. |
| 4 | `PROXY_EWHA` | Value | float64 | Å | Observed Hα flux converted to cgs divided by CONT_HA_MEAN. Requires finite flux and a finite positive continuum. Negative line flux can give negative EW. |

## Gas selections

These tables preserve the saved 0.1 names and positions. In
[gas schema 0.23](gas-hdu-review.md), `SF` is stored as `HII+COMP`.
`KEEP`, `VALID_BIN`, `NONHII`, `NONSF`, `UNCLASSIFIED1` and
`UNCLASSIFIED2` remain internal. New files store `SFR_UPPER` for
every finite SFR outside `HII`. Reference HDUs 12–15 and 250 / 291
remain available through the reader. Full gas files recover the
[two input selections](model-inputs.md#eligibility-and-line-order)
from the signed model statuses.

For BPT, new files retain only `NII_BPT`, `SII_BPT`, `HII` and
`HII+COMP`. The reader calculates the [14 intermediate diagnostics](gas-hdu-review.md#approved--bpt-images-and-diagnostics)
from the stored line measurements, comparisons and manifest. Original positions
16–17 refer to nGIST images available in the matched input file.

For [combined C20](gas-hdu-review.md#combined-c20-estimate), new files
store the abundance, total error, scatter and number of contributors.
Reference positions 18, 145 and 251–257 at 7000 Å (18, 168 and 292–298
at 8900 Å) are now available by name through the reader.

For [individual C20](gas-hdu-review.md#individual-c20-diagnostics),
schema 0.10 stores six abundance and uncertainty pairs. The reader
recovers positions 93–98 and 134–144 at 7000 Å (114–119 and 157–167
at 8900 Å) from the inputs to the original calculation.

Since schema 0.11 [seven other strong-line abundances](gas-hdu-review.md#other-strong-line-metallicities)
contain NaN wherever the individual method rejects the result. Original
positions 111 and 116–133 at 7000 Å (132 and 139–156 at 8900 Å)
are available through the reader. The maps described below as
retaining extrapolations refer to the saved files. From schema 0.12 onward, the writer uses
[7.76–9.24 for D16](gas-hdu-review.md#d16-calibration-range). The
`O_H_D16` header gives both limits in `D16MIN` and `D16MAX`.
Schema 0.13 adopts [7.12–8.72 for the PG16 S calibration](gas-hdu-review.md#pg16-calibration-range).
Use `O_H_PG16_SCAL` and `O_H_PG16_SCAL_VALID` in the reader for all versions.
Schema 0.14 applies [strict N06 limits](gas-hdu-review.md#n2s2-n06-calibration-range)
of 7.05 and 9.25. The resolved N06 input selection now requires only
finite positive corrected [N II] λ6583, [S II] λ6716 and [S II] λ6730.
Schema 0.15 applies [strict M13 index limits](gas-hdu-review.md#m13-calibration-ranges)
without the 7.63–9.23 abundance cut. See `M13MIN` and `M13MAX` in
each abundance header and the N2 saturation caveat in `O_H_N2_M13`.
Schema 0.16 applies [strict PP04 index limits](gas-hdu-review.md#pp04-calibration-ranges)
without the extra abundance cut. Both PP04 headers record `PP04MIN`
and `PP04MAX`. The N2 map uses the cubic fit.
Schema 0.17 applies the [shared abundance cut](gas-hdu-review.md#shared-abundance-cut)
after each method's own limits. The primary and strong-line abundance
headers record `SLZMIN = 7.63` and `SLZMAX = 9.23`, both inclusive.
Schema 0.18 renames the [first two measurements](gas-hdu-review.md#measurement-order)
to `GAS_E_BV` and `GAS_E_BV_ERR`. Use these names in `read_fresh` even
when reading files with the former `_BD` names.
Schema 0.19 places [each corrected flux immediately before its error](gas-hdu-review.md#corrected-lines)
in wavelength order after the two reddening measurements.
Schema 0.20 uses a [shared fractional error](gas-hdu-review.md#corrected-flux-uncertainties)
for corrected Hα and Hβ where `GAS_E_BV` is positive.
Schema 0.21 uses [paired Monte Carlo draws](gas-hdu-review.md#detections-at-zero-reddening)
for those two errors where `BALMER = 1` and `GAS_E_BV = 0`.
The primary records the draw count `BDNMC` and seed `BDSEED`.
Schema 0.22 propagates the [three BPT ratio errors](gas-hdu-review.md#bpt-ratio-uncertainties)
through the shared decrement for positive reddening. Both diagrams
retain the four offsets and the existing signed class codes.
Schema 0.23 uses [paired Monte Carlo errors](gas-hdu-review.md#exact-bpt-reconstruction)
at detected zero reddening. Keep the three sparse lists in the existing
manifest. Each independent classification requires `DETECTED` for its
own lines. The earlier `GOOD` tests continue to define the region schemes.
The tables below identify the physical HDUs of the original files.

The regular gas files begin with the following selections, classifications
and method flags. [Spatial alignment](../src/sigmango/nebular/lines.py)
uses the spatial bins before applying KEEP and preserves missing
gas samples. The following definitions follow [regions.py](../src/sigmango/regions.py).

For the [N II] and [S II] diagrams let `n` and `s` be the centre
classes, `ns` and `ss` their four-offset STABLE codes, and `pair`
the NII_BPT_PAIR mask. The two classified domains are intermediate
expressions. Only their named selections are stored.

```text
scheme 1 = BPT_CASES AND (pair OR ns = 3) AND n > 0 AND ss > 0 AND s > 0
scheme 2 = ((pair AND n in {1, 2}) OR ns = 3) AND ss > 0
SF       = scheme 1 AND n in {1, 2} AND s = 1
HII      = BPT_CASES AND pair AND n = 1 AND ss = 1
```

HII and SF overlap. NONHII can overlap UPPER.
The signed BPT classes use the corrected log ratios at the centre
and four axis offsets. The diagrams use the same y coordinate,
log₁₀([O III] 5006/Hβ). The x coordinate uses [N II] 6583/Hα or
the sum of [S II] 6716 and 6730 over Hα, in log₁₀. These codes classify
locations on the diagrams. They do not establish an ionising source.

**Keep the two sulphur conventions separate.** For a point on the
non-star-forming branch, the
[nGIST 7.6.8 gas wrapper](https://github.com/geckos-survey/ngist/blob/0db35a7b3d516e9eabf9effe0566512718f2b6aa/ngistPipeline/emissionLines/ppxf_gas_wrapper.py#L327-L405)
assigns `SII_HA_BPT=2` above y = 1.89x + 0.76 and 3 below.
Its comments and [viewer](https://github.com/geckos-survey/ngist/blob/0db35a7b3d516e9eabf9effe0566512718f2b6aa/ngistPipeline/mapviewer/plotData.py#L134-L142)
label 2 LINER and 3 Seyfert. SIGMAnGO assigns `SII_BPT=2` below
that line and 3 on or above it after its own tests. The inherited
image preserves the native values. Both saved sulphur maps match
their nGIST inputs exactly. In each band, every pixel coded 2 in the
inherited map lies above the upstream split and every pixel coded 3
lies below it. The coordinates, boundaries and eligibility criteria
also differ, so swapping codes alone cannot reproduce the new classes.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 0 | 0 | `PRIMARY` | Header | header | — | Header only. Records line coverage, dust law, CUT_SN, NOISE, geometry, abundance recipes, plasma settings and model configuration. The saved examples predate EBVND. |
| 1 | 1 | `KEEP` | Mask | uint8 | — | The nGIST spatial mask is zero after alignment. A 1 here means keep, even if the spatial bin identifier is missing. |
| 2 | 2 | `VALID_BIN` | Mask | uint8 | — | Spatial BINID is finite and ≥ 0. Bin zero is valid. This is independent of KEEP and of gas BIN_ID. |
| 3 | 3 | `BALMER` | Mask | uint8 | — | Both HA6562_GOOD and HB4861_GOOD. The resolved attenuation gate uses these two raw comparisons alone. |
| 4 | 4 | `NII_BPT` | Class | int16 | — | −1 if any of Hα, Hβ, [O III] 5006 or [N II] 6583 fails the raw GOOD test, or if a corrected log ratio or its uncertainty is nonfinite. Otherwise 0 unclassified, 1 H II, 2 composite, 3 AGN. A positive code requires centre and four-offset agreement. |
| 5 | 5 | `SII_BPT` | Class | int16 | — | −1 if any of Hα, Hβ, [O III] 5006, [S II] 6716 or [S II] 6730 fails the raw GOOD test, or if a corrected log ratio or its uncertainty is nonfinite. Otherwise 0 unclassified, 1 H II, 2 LINER, 3 Seyfert. A positive code requires centre and four-offset agreement. |
| 6 | 6 | `HII` | Mask | uint8 | — | BPT_CASES and NII_BPT_PAIR and NII_BPT_CENTRE = 1 and SII_BPT_STABLE = 1. Scheme 2. Can overlap SF. |
| 7 | 7 | `SF` | Mask | uint8 | — | Scheme 1 classified, with nitrogen centre 1 or 2 and sulphur centre 1. See the two classification domains. |
| 8 | 8 | `NONHII` | Mask | uint8 | — | Inside the scheme 2 classified domain and outside HII. Can include UPPER pixels. |
| 9 | 9 | `NONSF` | Mask | uint8 | — | Inside the scheme 1 classified domain and outside SF. Excludes pixels outside that domain. |
| 10 | 10 | `UNCLASSIFIED1` | Mask | uint8 | — | BALMER passes but the scheme 1 classified domain fails. Distinct from the single-diagram code 0. |
| 11 | 11 | `UNCLASSIFIED2` | Mask | uint8 | — | BALMER passes but the scheme 2 classified domain fails. Distinct from the single-diagram code 0. |
| 12 | 12 | `UPPER` | Mask | uint8 | — | HA6562_BAD, or HA6562_GOOD with HB4861_BAD. Legacy selection without a confidence level. Check SUBSTITUTED separately. |
| 13 | 13 | `SUBSTITUTED` | Mask | uint8 | — | BALMER fails and the SFR-only max(raw Hα, NOISE) is finite. Can be 1 even when the floor leaves the raw value unchanged. |
| 14 | 14 | `MODEL_CORR_INPUT_OK` | Mask | uint8 | — | KEEP and VALID_BIN with six finite positive corrected fluxes and six finite positive errors. Input to pyqz and NebulaBayes. No BPT, S/N or BALMER cut. |
| 15 | 15 | `MODEL_RAW_INPUT_OK` | Mask | uint8 | — | KEEP and VALID_BIN with six finite positive observed fluxes and six finite positive errors. Input to JY22 and to the model aperture sums. No BPT or S/N cut. |
| 16 | 16 | `NII_HA_BPT` | Class | float64 | blank | Aligned nGIST nitrogen code. 0 unassigned, 1 star-forming, 2 composite, 3 AGN, NaN missing. Retains the upstream calculations. |
| 17 | 17 | `SII_HA_BPT` | Class | float64 | blank | Aligned nGIST sulphur code. 0 unassigned, 1 star-forming, 2 above the sloping split, 3 below it on the non-SF side, NaN missing. The inequalities for 2 and 3 differ from SII_BPT. |
| 18 | 18 | `COMBINED_C20_METHOD` | Code | int16 | — | Largest inverse-variance weight. −1 none, 0 O3N2, 1 O3S2, 2 RS32, 3 R3, 4 N2, 5 S2. First wins ties. The estimate includes all contributors. |
| 19 | 19 | `PYQZ_FLAG` | Digits | int32 | — | Decimal package code. −99 unavailable, 0 no alert, 8 off-grid centre, leading 9 multiple contours, digits 1/3 direct scatter and 2/4 contour error tests for log q and O/H respectively. See the decoder. |
| 20 | 20 | `PYQZ_VALID` | Status | int16 | — | 1 when all four KDE outputs for log q, O/H and their two errors are finite. 0 otherwise on eligible pixels. Inspect PYQZ_FLAG and PYQZ_EXCEPTION. −99 outside input support. |
| 21 | 21 | `NB_FLAG` | Bits | int16 | — | −99 outside input support. 1 O/H mode near edge, 2 log U edge, 4 log(P/k) edge, 8 any nonfinite interval bound, 16 exception. Test the reliability of the requested parameter. |
| 22 | 22 | `NB_OH_RELIABLE` | Status | int16 | — | 1 for finite 12 + log₁₀(O/H) mean, both own 68% bounds finite and own mode away from grid edges. 0 otherwise on fitted inputs. No χ² or peak-count test. −99 outside input support. |
| 23 | 23 | `NB_LOGU_RELIABLE` | Status | int16 | — | 1 for finite log₁₀ U mean, both own 68% bounds finite and own mode away from grid edges. 0 otherwise on fitted inputs. No χ² or peak-count test. −99 outside input support. |
| 24 | 24 | `NB_LOGPK_RELIABLE` | Status | int16 | — | 1 for finite log₁₀(P/k) in K cm⁻³ mean, both own 68% bounds finite and own mode away from grid edges. 0 otherwise on fitted inputs. No χ² or peak-count test. −99 outside input support. |
| 25 | 25 | `NB_VALID` | Status | int16 | — | 1 if all three posterior marginal means and modes are finite. 0 for failure or incomplete estimates. Open limits and grid edges can pass. −99 outside input support. |
| 26 | 26 | `JY22_FLAG` | Bits | int16 | — | −99 outside input support. 1 abundance edge, 2 log U edge, 4 invalid posterior, 8 invalid ratios or covariance, 16 exception, 32 minimum χ² > JY22CUT. |
| 27 | 27 | `JY22_FIT_OK` | Status | int16 | — | 1 for a finite solution with minimum χ² ≤ JY22CUT (25 here), 0 otherwise on eligible pixels. Check edge bits 1 and 2 separately. −99 outside input support. |
| 28 | 28 | `JY22_VALID` | Status | int16 | — | 1 when all reported numerical summaries are finite, including fits with poor χ² or edge warnings. 0 on an attempted failure. −99 outside input support. |
| 29 | 29 | `NE_SII_FIXED20` | Mask | uint8 | — | Corrected ratio at or above the PyNeb low-density limit or inferred density below 20. Forces NE_SII = 20 cm⁻³ and NE_SII_ERR = 0. |
| 30 | 30 | `NE_SII_EXACT_HIDEN` | Mask | uint8 | — | Attempted exact central inversion because the positive finite ratio gave no finite interpolant or a density ≥ 10⁴ cm⁻³. Check EXACT_FAILED. |
| — | 31 | `NII_OII7325_VALID` | Mask | uint8 | — | NII_TE_VALID and both OII7325_DETECTED and OIII4959_5007_DETECTED. Check finite temperatures, both ions and the requested abundance separately. |
| 31 | 32 | `NII_K25_VALID` | Mask | uint8 | — | NII_TE_VALID and NII_K25_IN_RANGE. Use for O_H_NII_K25. Check its error separately. |

## Individual line masks

The table lists the five Boolean images in the saved files. Gas schema
0.8 replaces each group with one [float32 flag](gas-hdu-review.md#individual-lines)
called `<LINE>_FLAG`. Values are 1 for detected, 0 for a usable
non-detection and NaN for missing or invalid input. All five names
below remain available through the reader.

Here F denotes raw flux and σ its raw error. `CUT_SN=3` and `NOISE=20`
in the reference gas files. GOOD and BAD are literal comparisons.
DETECTED, FAILED and UNUSABLE partition the grid. A missing comparison
can leave GOOD and BAD both false. A positive flux divided by zero
can satisfy GOOD and UNUSABLE together.
[Line labels](../src/sigmango/coverage.py) follow nGIST even where
the conventional wavelength differs.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 32 | 33 | `HB4861_GOOD` | Mask | uint8 | — | Raw Hβ with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 33 | 34 | `HB4861_BAD` | Mask | uint8 | — | Raw Hβ with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 34 | 35 | `HB4861_DETECTED` | Mask | uint8 | — | Raw Hβ with finite F, finite σ > 0, and GOOD for this line. |
| 35 | 36 | `HB4861_FAILED` | Mask | uint8 | — | Raw Hβ with finite F and finite σ > 0 but below at least one raw threshold. |
| 36 | 37 | `HB4861_UNUSABLE` | Mask | uint8 | — | Raw Hβ with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 37 | 38 | `OIII4958_GOOD` | Mask | uint8 | — | Raw [O III] 4959 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 38 | 39 | `OIII4958_BAD` | Mask | uint8 | — | Raw [O III] 4959 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 39 | 40 | `OIII4958_DETECTED` | Mask | uint8 | — | Raw [O III] 4959 with finite F, finite σ > 0, and GOOD for this line. |
| 40 | 41 | `OIII4958_FAILED` | Mask | uint8 | — | Raw [O III] 4959 with finite F and finite σ > 0 but below at least one raw threshold. |
| 41 | 42 | `OIII4958_UNUSABLE` | Mask | uint8 | — | Raw [O III] 4959 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 42 | 43 | `OIII5006_GOOD` | Mask | uint8 | — | Raw [O III] 5007 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 43 | 44 | `OIII5006_BAD` | Mask | uint8 | — | Raw [O III] 5007 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 44 | 45 | `OIII5006_DETECTED` | Mask | uint8 | — | Raw [O III] 5007 with finite F, finite σ > 0, and GOOD for this line. |
| 45 | 46 | `OIII5006_FAILED` | Mask | uint8 | — | Raw [O III] 5007 with finite F and finite σ > 0 but below at least one raw threshold. |
| 46 | 47 | `OIII5006_UNUSABLE` | Mask | uint8 | — | Raw [O III] 5007 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 47 | 48 | `NII5754_GOOD` | Mask | uint8 | — | Raw [N II] 5755 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 48 | 49 | `NII5754_BAD` | Mask | uint8 | — | Raw [N II] 5755 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 49 | 50 | `NII5754_DETECTED` | Mask | uint8 | — | Raw [N II] 5755 with finite F, finite σ > 0, and GOOD for this line. |
| 50 | 51 | `NII5754_FAILED` | Mask | uint8 | — | Raw [N II] 5755 with finite F and finite σ > 0 but below at least one raw threshold. |
| 51 | 52 | `NII5754_UNUSABLE` | Mask | uint8 | — | Raw [N II] 5755 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 52 | 53 | `OI6300_GOOD` | Mask | uint8 | — | Raw [O I] 6300 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 53 | 54 | `OI6300_BAD` | Mask | uint8 | — | Raw [O I] 6300 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 54 | 55 | `OI6300_DETECTED` | Mask | uint8 | — | Raw [O I] 6300 with finite F, finite σ > 0, and GOOD for this line. |
| 55 | 56 | `OI6300_FAILED` | Mask | uint8 | — | Raw [O I] 6300 with finite F and finite σ > 0 but below at least one raw threshold. |
| 56 | 57 | `OI6300_UNUSABLE` | Mask | uint8 | — | Raw [O I] 6300 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 57 | 58 | `SIII6312_GOOD` | Mask | uint8 | — | Raw [S III] 6312 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 58 | 59 | `SIII6312_BAD` | Mask | uint8 | — | Raw [S III] 6312 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 59 | 60 | `SIII6312_DETECTED` | Mask | uint8 | — | Raw [S III] 6312 with finite F, finite σ > 0, and GOOD for this line. |
| 60 | 61 | `SIII6312_FAILED` | Mask | uint8 | — | Raw [S III] 6312 with finite F and finite σ > 0 but below at least one raw threshold. |
| 61 | 62 | `SIII6312_UNUSABLE` | Mask | uint8 | — | Raw [S III] 6312 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 62 | 63 | `OI6363_GOOD` | Mask | uint8 | — | Raw [O I] 6363 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 63 | 64 | `OI6363_BAD` | Mask | uint8 | — | Raw [O I] 6363 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 64 | 65 | `OI6363_DETECTED` | Mask | uint8 | — | Raw [O I] 6363 with finite F, finite σ > 0, and GOOD for this line. |
| 65 | 66 | `OI6363_FAILED` | Mask | uint8 | — | Raw [O I] 6363 with finite F and finite σ > 0 but below at least one raw threshold. |
| 66 | 67 | `OI6363_UNUSABLE` | Mask | uint8 | — | Raw [O I] 6363 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 67 | 68 | `NII6548_GOOD` | Mask | uint8 | — | Raw [N II] 6548 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 68 | 69 | `NII6548_BAD` | Mask | uint8 | — | Raw [N II] 6548 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 69 | 70 | `NII6548_DETECTED` | Mask | uint8 | — | Raw [N II] 6548 with finite F, finite σ > 0, and GOOD for this line. |
| 70 | 71 | `NII6548_FAILED` | Mask | uint8 | — | Raw [N II] 6548 with finite F and finite σ > 0 but below at least one raw threshold. |
| 71 | 72 | `NII6548_UNUSABLE` | Mask | uint8 | — | Raw [N II] 6548 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 72 | 73 | `HA6562_GOOD` | Mask | uint8 | — | Raw Hα with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 73 | 74 | `HA6562_BAD` | Mask | uint8 | — | Raw Hα with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 74 | 75 | `HA6562_DETECTED` | Mask | uint8 | — | Raw Hα with finite F, finite σ > 0, and GOOD for this line. |
| 75 | 76 | `HA6562_FAILED` | Mask | uint8 | — | Raw Hα with finite F and finite σ > 0 but below at least one raw threshold. |
| 76 | 77 | `HA6562_UNUSABLE` | Mask | uint8 | — | Raw Hα with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 77 | 78 | `NII6583_GOOD` | Mask | uint8 | — | Raw [N II] 6583 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 78 | 79 | `NII6583_BAD` | Mask | uint8 | — | Raw [N II] 6583 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 79 | 80 | `NII6583_DETECTED` | Mask | uint8 | — | Raw [N II] 6583 with finite F, finite σ > 0, and GOOD for this line. |
| 80 | 81 | `NII6583_FAILED` | Mask | uint8 | — | Raw [N II] 6583 with finite F and finite σ > 0 but below at least one raw threshold. |
| 81 | 82 | `NII6583_UNUSABLE` | Mask | uint8 | — | Raw [N II] 6583 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 82 | 83 | `SII6716_GOOD` | Mask | uint8 | — | Raw [S II] 6716 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 83 | 84 | `SII6716_BAD` | Mask | uint8 | — | Raw [S II] 6716 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 84 | 85 | `SII6716_DETECTED` | Mask | uint8 | — | Raw [S II] 6716 with finite F, finite σ > 0, and GOOD for this line. |
| 85 | 86 | `SII6716_FAILED` | Mask | uint8 | — | Raw [S II] 6716 with finite F and finite σ > 0 but below at least one raw threshold. |
| 86 | 87 | `SII6716_UNUSABLE` | Mask | uint8 | — | Raw [S II] 6716 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| 87 | 88 | `SII6730_GOOD` | Mask | uint8 | — | Raw [S II] 6731 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| 88 | 89 | `SII6730_BAD` | Mask | uint8 | — | Raw [S II] 6731 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| 89 | 90 | `SII6730_DETECTED` | Mask | uint8 | — | Raw [S II] 6731 with finite F, finite σ > 0, and GOOD for this line. |
| 90 | 91 | `SII6730_FAILED` | Mask | uint8 | — | Raw [S II] 6731 with finite F and finite σ > 0 but below at least one raw threshold. |
| 91 | 92 | `SII6730_UNUSABLE` | Mask | uint8 | — | Raw [S II] 6731 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| — | 93 | `OII7318_GOOD` | Mask | uint8 | — | Raw [O II] 7318.92 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| — | 94 | `OII7318_BAD` | Mask | uint8 | — | Raw [O II] 7318.92 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| — | 95 | `OII7318_DETECTED` | Mask | uint8 | — | Raw [O II] 7318.92 with finite F, finite σ > 0, and GOOD for this line. |
| — | 96 | `OII7318_FAILED` | Mask | uint8 | — | Raw [O II] 7318.92 with finite F and finite σ > 0 but below at least one raw threshold. |
| — | 97 | `OII7318_UNUSABLE` | Mask | uint8 | — | Raw [O II] 7318.92 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| — | 98 | `OII7319_GOOD` | Mask | uint8 | — | Raw [O II] 7319.99 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| — | 99 | `OII7319_BAD` | Mask | uint8 | — | Raw [O II] 7319.99 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| — | 100 | `OII7319_DETECTED` | Mask | uint8 | — | Raw [O II] 7319.99 with finite F, finite σ > 0, and GOOD for this line. |
| — | 101 | `OII7319_FAILED` | Mask | uint8 | — | Raw [O II] 7319.99 with finite F and finite σ > 0 but below at least one raw threshold. |
| — | 102 | `OII7319_UNUSABLE` | Mask | uint8 | — | Raw [O II] 7319.99 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| — | 103 | `OII7329_GOOD` | Mask | uint8 | — | Raw [O II] 7329.67 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| — | 104 | `OII7329_BAD` | Mask | uint8 | — | Raw [O II] 7329.67 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| — | 105 | `OII7329_DETECTED` | Mask | uint8 | — | Raw [O II] 7329.67 with finite F, finite σ > 0, and GOOD for this line. |
| — | 106 | `OII7329_FAILED` | Mask | uint8 | — | Raw [O II] 7329.67 with finite F and finite σ > 0 but below at least one raw threshold. |
| — | 107 | `OII7329_UNUSABLE` | Mask | uint8 | — | Raw [O II] 7329.67 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |
| — | 108 | `OII7330_GOOD` | Mask | uint8 | — | Raw [O II] 7330.73 with F/σ ≥ CUT_SN and F ≥ NOISE. A zero error can pass. |
| — | 109 | `OII7330_BAD` | Mask | uint8 | — | Raw [O II] 7330.73 with F/σ < CUT_SN or F < NOISE. With missing values both GOOD and BAD can be 0. |
| — | 110 | `OII7330_DETECTED` | Mask | uint8 | — | Raw [O II] 7330.73 with finite F, finite σ > 0, and GOOD for this line. |
| — | 111 | `OII7330_FAILED` | Mask | uint8 | — | Raw [O II] 7330.73 with finite F and finite σ > 0 but below at least one raw threshold. |
| — | 112 | `OII7330_UNUSABLE` | Mask | uint8 | — | Raw [O II] 7330.73 with nonfinite F, nonfinite σ or σ ≤ 0. Check before using S/N. |

## Diagnostic flags

C20 uses corrected linear ratios R3 = [O III] 5006/Hβ, N2 ratio =
[N II] 6583/Hα and S2 = summed [S II]/Hα. The strong-line N2 index is
the log₁₀ of the N2 ratio and O3N2 is log₁₀(R3/N2 ratio). For C20
the prior is D16 when finite in [7.63, 9.23] and 8.69 otherwise.
See [strong-line masks](../src/sigmango/metallicity/strong_lines.py)
and [C20 roots and weights](../src/sigmango/metallicity/curti20.py).
The `*_DETECTED` sums use finite error terms in quadrature.
If every term is missing, the sum error is NaN.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 92 | 113 | `COMBINED_C20_NMETHOD` | Count | int16 | — | Number of methods with finite abundance and finite positive uncertainty, from 0 to 6. |
| 93 | 114 | `C20_O3N2_NROOT` | Count | int16 | — | O3N2 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 94 | 115 | `C20_O3S2_NROOT` | Count | int16 | — | O3S2 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 95 | 116 | `C20_RS32_NROOT` | Count | int16 | — | RS32 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 96 | 117 | `C20_R3_NROOT` | Count | int16 | — | R3 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 97 | 118 | `C20_N2_NROOT` | Count | int16 | — | N2 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 98 | 119 | `C20_S2_NROOT` | Count | int16 | — | S2 roots with abundance offset from 8.69 in [−0.7, 0.3]. −1 missing log ratio, 0 no root, positive count otherwise. Errors do not enter. |
| 99 | 120 | `NII_BPT_CENTRE` | Class | int16 | — | NII diagram class at (x, y) before detection cuts. 0 for no class, 1 H II, 2 composite, 3 AGN. |
| 100 | 121 | `NII_BPT_LEFT` | Class | int16 | — | NII diagram class at (x − σₓ, y) before detection cuts. 0 for no class, 1 H II, 2 composite, 3 AGN. |
| 101 | 122 | `NII_BPT_RIGHT` | Class | int16 | — | NII diagram class at (x + σₓ, y) before detection cuts. 0 for no class, 1 H II, 2 composite, 3 AGN. |
| 102 | 123 | `NII_BPT_DOWN` | Class | int16 | — | NII diagram class at (x, y − σᵧ) before detection cuts. 0 for no class, 1 H II, 2 composite, 3 AGN. |
| 103 | 124 | `NII_BPT_UP` | Class | int16 | — | NII diagram class at (x, y + σᵧ) before detection cuts. 0 for no class, 1 H II, 2 composite, 3 AGN. |
| 104 | 125 | `NII_BPT_STABLE` | Class | int16 | — | NII diagram class shared by all four offsets, excluding the centre before detection cuts. 0 for disagreement or no common class, 1 H II, 2 composite, 3 AGN. |
| 105 | 126 | `SII_BPT_CENTRE` | Class | int16 | — | SII diagram class at (x, y) before detection cuts. 0 for no class, 1 H II, 2 LINER, 3 Seyfert. |
| 106 | 127 | `SII_BPT_LEFT` | Class | int16 | — | SII diagram class at (x − σₓ, y) before detection cuts. 0 for no class, 1 H II, 2 LINER, 3 Seyfert. |
| 107 | 128 | `SII_BPT_RIGHT` | Class | int16 | — | SII diagram class at (x + σₓ, y) before detection cuts. 0 for no class, 1 H II, 2 LINER, 3 Seyfert. |
| 108 | 129 | `SII_BPT_DOWN` | Class | int16 | — | SII diagram class at (x, y − σᵧ) before detection cuts. 0 for no class, 1 H II, 2 LINER, 3 Seyfert. |
| 109 | 130 | `SII_BPT_UP` | Class | int16 | — | SII diagram class at (x, y + σᵧ) before detection cuts. 0 for no class, 1 H II, 2 LINER, 3 Seyfert. |
| 110 | 131 | `SII_BPT_STABLE` | Class | int16 | — | SII diagram class shared by all four offsets, excluding the centre before detection cuts. 0 for disagreement or no common class, 1 H II, 2 LINER, 3 Seyfert. |
| 111 | 132 | `PG16_LOG_INF` | Code | int16 | — | Sign of infinite PG16 branch diagnostic. −1 for −∞, +1 for +∞, 0 for finite or NaN. The two finite branch masks exclude infinities. |
| 112 | 133 | `NE_SII_SOLVER_FLAG` | Bits | int16 | — | −99 no usable central ratio. 1/2/4 central/low/high exact exception, 8/16 low/high exact failure, 32/64 low/high endpoint replaced. Check NE_SII_EXACT_FAILED separately. |
| 113 | 134 | `TE_NII_SOLVER_FLAG` | Bits | int16 | — | [N II] temperature solver. −99 no usable central inputs. 1/2 central retry/exception, 4 invalid centre, 8 temperature outside bounds, 16 missing error, 32/64 bad low/high perturbation, 128/256 perturbation retry/exception. |
| — | 135 | `O_PLUS_SOLVER_FLAG` | Bits | int16 | — | O⁺ solver. −99 no usable central inputs. 1/2 central retry/exception, 4 invalid centre, 16 missing error, 32/64 bad low/high perturbation, 128/256 perturbation retry/exception. |
| — | 136 | `O_DPLUS_NII_OII7325_SOLVER_FLAG` | Bits | int16 | — | O²⁺ solver. −99 no usable central inputs. 1/2 central retry/exception, 4 invalid centre, 16 missing error, 32/64 bad low/high perturbation, 128/256 perturbation retry/exception. |
| 114 | 137 | `BPT_CASES` | Mask | uint8 | — | BALMER and an explicit GOOD or BAD outcome for each of NII6583 and OIII5006. No sulphur detection required here. |
| 115 | 138 | `NII_BPT_PAIR` | Mask | uint8 | — | Every nitrogen offset lies in class 1 or 2. Offsets may disagree across the H II and composite boundary. Excludes the centre test. |
| 116 | 139 | `PG16_UPPER` | Mask | uint8 | — | Finite log₁₀(1.34 [N II] 6583 / Hβ) ≥ −0.6. Selects the upper PG16 branch. |
| 117 | 140 | `PG16_LOWER` | Mask | uint8 | — | Finite log₁₀(1.34 [N II] 6583 / Hβ) < −0.6. Selects the lower PG16 branch. |
| 118 | 141 | `O_H_D16_VALID` | Mask | uint8 | — | Finite D16 abundance in [7.63, 9.23]. No separate line detection requirement. |
| 119 | 142 | `O_H_PG16_VALID` | Mask | uint8 | — | Finite PG16 abundance in [7.63, 9.23]. No separate line detection requirement. |
| 120 | 143 | `N2S2_N06_INPUT_OK` | Mask | uint8 | — | [N II] 6583, Hα and both [S II] fluxes are finite and positive. The legacy gate includes Hα even though the ratio uses nitrogen and sulphur. |
| 121 | 144 | `O_H_N2S2_N06_VALID` | Mask | uint8 | — | N2S2_N06_INPUT_OK and a finite solution. No abundance interval cut. |
| 122 | 145 | `O3N2_M13_IN_RANGE` | Mask | uint8 | — | Finite O3N2 in [−1.1, 1.7] for M13. |
| 123 | 146 | `O3N2_M13_INPUT_OK` | Mask | uint8 | — | O3N2_M13_IN_RANGE and finite positive fluxes for [N II] 6583, Hα, [O III] 5006 and Hβ. |
| 124 | 147 | `O_H_O3N2_M13_VALID` | Mask | uint8 | — | O3N2_M13_INPUT_OK and a finite abundance in [7.63, 9.23]. |
| 125 | 148 | `N2_M13_IN_RANGE` | Mask | uint8 | — | Finite N2 in [−1.6, −0.2] for M13. |
| 126 | 149 | `N2_M13_INPUT_OK` | Mask | uint8 | — | N2_M13_IN_RANGE and finite positive fluxes for [N II] 6583 and Hα. |
| 127 | 150 | `O_H_N2_M13_VALID` | Mask | uint8 | — | N2_M13_INPUT_OK and a finite abundance in [7.63, 9.23]. |
| 128 | 151 | `O3N2_PP04_IN_RANGE` | Mask | uint8 | — | Finite O3N2 ≤ 1.9 with no lower cut for PP04. |
| 129 | 152 | `O3N2_PP04_INPUT_OK` | Mask | uint8 | — | O3N2_PP04_IN_RANGE and finite positive fluxes for [N II] 6583, Hα, [O III] 5006 and Hβ. |
| 130 | 153 | `O_H_O3N2_PP04_VALID` | Mask | uint8 | — | O3N2_PP04_INPUT_OK and a finite abundance in [7.63, 9.23]. |
| 131 | 154 | `N2_PP04_IN_RANGE` | Mask | uint8 | — | Finite N2 in [−2.5, −0.3] for PP04. |
| 132 | 155 | `N2_PP04_INPUT_OK` | Mask | uint8 | — | N2_PP04_IN_RANGE and finite positive fluxes for [N II] 6583 and Hα. |
| 133 | 156 | `O_H_N2_PP04_VALID` | Mask | uint8 | — | N2_PP04_INPUT_OK and a finite abundance in [7.63, 9.23]. |
| 134 | 157 | `C20_O3N2_INPUT_OK` | Mask | uint8 | — | Positive finite fluxes and finite errors for [O III] 5006, Hβ, [N II] 6583 and Hα. |
| 135 | 158 | `O_H_O3N2_C20_VALID` | Mask | uint8 | — | C20_O3N2_INPUT_OK and a finite O3N2 root with nonzero absolute slope. Check error finiteness separately. |
| 136 | 159 | `C20_O3S2_RS32_INPUT_OK` | Mask | uint8 | — | Positive finite fluxes and finite errors for [O III] 5006, Hβ, both [S II] components and Hα for both diagnostics. |
| 137 | 160 | `O_H_O3S2_C20_VALID` | Mask | uint8 | — | C20_O3S2_RS32_INPUT_OK and a finite O3S2 root with nonzero absolute slope. Check error finiteness separately. |
| 138 | 161 | `O_H_RS32_C20_VALID` | Mask | uint8 | — | C20_O3S2_RS32_INPUT_OK and a finite RS32 root with nonzero absolute slope. Check error finiteness separately. |
| 139 | 162 | `C20_R3_INPUT_OK` | Mask | uint8 | — | Positive finite fluxes and finite positive errors for [O III] 5006 and Hβ. |
| 140 | 163 | `O_H_R3_C20_VALID` | Mask | uint8 | — | C20_R3_INPUT_OK and a finite R3 root. Check error finiteness separately. |
| 141 | 164 | `C20_N2_INPUT_OK` | Mask | uint8 | — | Positive finite fluxes and finite positive errors for [N II] 6583 and Hα. |
| 142 | 165 | `O_H_N2_C20_VALID` | Mask | uint8 | — | C20_N2_INPUT_OK and a finite N2 root. Check error finiteness separately. |
| 143 | 166 | `C20_S2_INPUT_OK` | Mask | uint8 | — | Positive finite fluxes and finite positive errors for both [S II] components and Hα. |
| 144 | 167 | `O_H_S2_C20_VALID` | Mask | uint8 | — | C20_S2_INPUT_OK and a finite S2 root. Check error finiteness separately. |
| 145 | 168 | `O_H_COMBINED_C20_VALID` | Mask | uint8 | — | Finite combined abundance. A single contributor is allowed. |
| 146 | 169 | `SII_DENSITY_VALID` | Mask | uint8 | — | Both raw [S II] components pass DETECTED. Check that NE_SII is finite and inspect the boundary flags. |
| 147 | 170 | `NE_SII_FILLED` | Mask | uint8 | — | Finite stellar velocity but missing detection or nonfinite NE_SII. Only NE_SII_ALL receives 20 cm⁻³ as a substitute. |
| 148 | 171 | `NE_SII_FLOOR` | Mask | uint8 | — | Ratio reaches or exceeds the maximum tabulated ratio without FIXED20. Lookup saturates at 20 cm⁻³. Error can be nonzero. |
| 149 | 172 | `NE_SII_EXACT_FAILED` | Mask | uint8 | — | Central exact inversion raised or returned a nonpositive or nonfinite value. The initial interpolant is retained, possibly NaN. |
| 150 | 173 | `NE_SII_ERR_FALLBACK` | Mask | uint8 | — | Finite ratio with at least one invalid or sub-20 perturbation endpoint replaced by 20 cm⁻³. See solver bits 32 and 64. |
| 151 | 174 | `NE_SII_ERR_MISSING` | Mask | uint8 | — | Finite central ratio but nonfinite ratio uncertainty. Both endpoints can default to 20 and yield a zero error. |
| 152 | 175 | `NII6548_6583_DETECTED` | Mask | uint8 | — | Raw sum of NII6548 and NII6583 passes DETECTED using quadrature of the available component errors. |
| 153 | 176 | `COMMON_TE` | Mask | uint8 | — | Raw Hα, Hβ and both [S II] lines pass DETECTED and NE_SII is finite. A density at the floor can pass. |
| 154 | 177 | `NII_K25_IN_RANGE` | Mask | uint8 | — | 8000 ≤ TE_NII ≤ 13000 K, independent of the detection tests. |
| — | 178 | `OII7325_DETECTED` | Mask | uint8 | — | Raw sum of OII7318, OII7319, OII7329 and OII7330 passes DETECTED, with available errors in quadrature. |
| — | 179 | `OIII4959_5007_DETECTED` | Mask | uint8 | — | Raw sum of OIII4958 and OIII5006 passes DETECTED using available errors in quadrature. The name uses conventional line wavelengths. |
| 155 | 180 | `NII_TE_VALID` | Mask | uint8 | — | COMMON_TE and NII5754_DETECTED and NII6548_6583_DETECTED. This tests the inputs. Require finite TE_NII separately. |
| 156 | 181 | `PYQZ_EXCEPTION` | Mask | uint8 | — | The spatial pyqz call raised on this eligible bin. See the exception record in the manifest. Zero alone also includes unevaluated pixels. |

## Gas measurements

The full [gas maps](../src/sigmango/nebular/maps.py) retain results
where the method can run. Apply selections and calibration masks to
answer a particular question. The [SFR calculation](../src/sigmango/nebular/sfr.py)
takes its input from a separate image near the end of the file.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 157 | 182 | `GAS_E_BV_BD` | Value | float64 | mag | Calzetti colour excess from Hα/Hβ floored at 2.86. In builds with EBVND = 0, use BALMER to separate a measured zero from an assumed zero. |
| 158 | 183 | `GAS_E_BV_BD_ERR` | Error | float64 | mag | First-order decrement error from both Balmer lines. In builds with EBVND = 0 an assumed zero has NaN error. A measured zero may have a finite error. |
| 159 | 184 | `HB4861_FLUX_CORR` | Value | float64 | F | Hβ flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 160 | 185 | `OIII4958_FLUX_CORR` | Value | float64 | F | [O III] 4959 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 161 | 186 | `OIII5006_FLUX_CORR` | Value | float64 | F | [O III] 5007 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 162 | 187 | `NII5754_FLUX_CORR` | Value | float64 | F | [N II] 5755 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 163 | 188 | `OI6300_FLUX_CORR` | Value | float64 | F | [O I] 6300 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 164 | 189 | `SIII6312_FLUX_CORR` | Value | float64 | F | [S III] 6312 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 165 | 190 | `OI6363_FLUX_CORR` | Value | float64 | F | [O I] 6363 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 166 | 191 | `NII6548_FLUX_CORR` | Value | float64 | F | [N II] 6548 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 167 | 192 | `HA6562_FLUX_CORR` | Value | float64 | F | Hα flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 168 | 193 | `NII6583_FLUX_CORR` | Value | float64 | F | [N II] 6583 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 169 | 194 | `SII6716_FLUX_CORR` | Value | float64 | F | [S II] 6716 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 170 | 195 | `SII6730_FLUX_CORR` | Value | float64 | F | [S II] 6731 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| — | 196 | `OII7318_FLUX_CORR` | Value | float64 | F | [O II] 7318.92 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| — | 197 | `OII7319_FLUX_CORR` | Value | float64 | F | [O II] 7319.99 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| — | 198 | `OII7329_FLUX_CORR` | Value | float64 | F | [O II] 7329.67 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| — | 199 | `OII7330_FLUX_CORR` | Value | float64 | F | [O II] 7330.73 flux after the gas Balmer correction, before any SFR substitution. In new builds a failed BALMER test inside the footprint retains the observed flux. |
| 171 | 200 | `HB4861_FLUX_ERR_CORR` | Error | float64 | F | Hβ flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 172 | 201 | `OIII4958_FLUX_ERR_CORR` | Error | float64 | F | [O III] 4959 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 173 | 202 | `OIII5006_FLUX_ERR_CORR` | Error | float64 | F | [O III] 5007 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 174 | 203 | `NII5754_FLUX_ERR_CORR` | Error | float64 | F | [N II] 5755 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 175 | 204 | `OI6300_FLUX_ERR_CORR` | Error | float64 | F | [O I] 6300 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 176 | 205 | `SIII6312_FLUX_ERR_CORR` | Error | float64 | F | [S III] 6312 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 177 | 206 | `OI6363_FLUX_ERR_CORR` | Error | float64 | F | [O I] 6363 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 178 | 207 | `NII6548_FLUX_ERR_CORR` | Error | float64 | F | [N II] 6548 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 179 | 208 | `HA6562_FLUX_ERR_CORR` | Error | float64 | F | Hα flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 180 | 209 | `NII6583_FLUX_ERR_CORR` | Error | float64 | F | [N II] 6583 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 181 | 210 | `SII6716_FLUX_ERR_CORR` | Error | float64 | F | [S II] 6716 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 182 | 211 | `SII6730_FLUX_ERR_CORR` | Error | float64 | F | [S II] 6731 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| — | 212 | `OII7318_FLUX_ERR_CORR` | Error | float64 | F | [O II] 7318.92 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| — | 213 | `OII7319_FLUX_ERR_CORR` | Error | float64 | F | [O II] 7319.99 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| — | 214 | `OII7329_FLUX_ERR_CORR` | Error | float64 | F | [O II] 7329.67 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| — | 215 | `OII7330_FLUX_ERR_CORR` | Error | float64 | F | [O II] 7330.73 flux uncertainty with the first-order attenuation term in quadrature. New builds retain the raw error on in-footprint Balmer non-detections. |
| 183 | 216 | `L_HA` | Value | float64 | erg/s | Hα luminosity per spaxel from HA_SFR_INPUT and 4πD². Carries the same substitutions as SFR_HA. |
| 184 | 217 | `SFR_HA` | Value | float64 | M☉ yr⁻¹ | Hα star formation rate per spaxel using the configured IMF coefficient. Select regions explicitly and inspect SUBSTITUTED. |
| 185 | 218 | `LOG_SIGMA_SFR` | Value | float64 | log₁₀(M_sun/yr/kpc2) | Base-10 logarithm of SIGMA_SFR. Check finiteness, region and SFR substitution before interpretation. |
| 186 | 219 | `O_H_D16` | Value | float64 | Z | D16 oxygen abundance from [N II]/[S II] and [N II]/Hα. Full map. Apply O_H_D16_VALID for the adopted interval. |
| 187 | 220 | `O_H_PG16` | Value | float64 | Z | PG16 S-calibration oxygen abundance from [N II], [S II] and [O III] relative to Hβ. See PG16_UPPER, PG16_LOWER and PG16_LOG_INF. |
| 188 | 221 | `O_H_N2S2_N06` | Value | float64 | Z | N06 abundance from the first real root for log₁₀([N II] 6583 / summed [S II]). See O_H_N2S2_N06_VALID. |
| 189 | 222 | `O_H_O3N2_M13` | Value | float64 | Z | M13 oxygen abundance from O3N2. Numerical extrapolations are retained. Apply O_H_O3N2_M13_VALID. |
| 190 | 223 | `O_H_N2_M13` | Value | float64 | Z | M13 oxygen abundance from N2. Numerical extrapolations are retained. Apply O_H_N2_M13_VALID. |
| 191 | 224 | `O_H_O3N2_PP04` | Value | float64 | Z | PP04 oxygen abundance from O3N2. Numerical extrapolations are retained. Apply O_H_O3N2_PP04_VALID. |
| 192 | 225 | `O_H_N2_PP04` | Value | float64 | Z | PP04 oxygen abundance from N2. Numerical extrapolations are retained. Apply O_H_N2_PP04_VALID. |
| 193 | 226 | `O_H_O3N2_C20` | Value | float64 | Z | C20 O3N2 oxygen abundance from log₁₀(([O III]/Hβ)/([N II]/Hα)). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_O3N2_C20_VALID. |
| 194 | 227 | `O_H_O3S2_C20` | Value | float64 | Z | C20 O3S2 oxygen abundance from log₁₀(([O III]/Hβ)/([S II]/Hα)). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_O3S2_C20_VALID. |
| 195 | 228 | `O_H_RS32_C20` | Value | float64 | Z | C20 RS32 oxygen abundance from log₁₀(R3 + S2). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_RS32_C20_VALID. |
| 196 | 229 | `O_H_R3_C20` | Value | float64 | Z | C20 R3 oxygen abundance from log₁₀([O III] 5006/Hβ). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_R3_C20_VALID. |
| 197 | 230 | `O_H_N2_C20` | Value | float64 | Z | C20 N2 oxygen abundance from log₁₀([N II] 6583/Hα). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_N2_C20_VALID. |
| 198 | 231 | `O_H_S2_C20` | Value | float64 | Z | C20 S2 oxygen abundance from log₁₀(summed [S II]/Hα). Select the allowed root closest to the D16 prior or 8.69 fallback. See O_H_S2_C20_VALID. |
| 199 | 232 | `O_H_O3N2_C20_ERR` | Error | float64 | dex | Propagated O3N2 log-ratio error divided by the absolute local slope, combined in quadrature with 0.09 dex scatter. |
| 200 | 233 | `O_H_O3S2_C20_ERR` | Error | float64 | dex | Propagated O3S2 log-ratio error divided by the absolute local slope, combined in quadrature with 0.11 dex scatter. |
| 201 | 234 | `O_H_RS32_C20_ERR` | Error | float64 | dex | Propagated RS32 log-ratio error divided by the absolute local slope, combined in quadrature with 0.08 dex scatter. |
| 202 | 235 | `O_H_R3_C20_ERR` | Error | float64 | dex | Propagated R3 log-ratio error divided by the absolute local slope, combined in quadrature with 0.07 dex scatter. |
| 203 | 236 | `O_H_N2_C20_ERR` | Error | float64 | dex | Propagated N2 log-ratio error divided by the absolute local slope, combined in quadrature with 0.10 dex scatter. |
| 204 | 237 | `O_H_S2_C20_ERR` | Error | float64 | dex | Propagated S2 log-ratio error divided by the absolute local slope, combined in quadrature with 0.06 dex scatter. |
| 205 | 238 | `O_H_COMBINED_C20` | Value | float64 | Z | Inverse-variance mean of the contributing C20 oxygen abundances. See COMBINED_C20_NMETHOD and individual weights. |
| 206 | 239 | `O_H_COMBINED_C20_ERR` | Error | float64 | dex | Quadrature of COMBINED_C20_FORMAL_ERR and COMBINED_C20_SCATTER. Correlations between diagnostics are omitted. |

## Photoionisation

The six required inputs are HB4861, OIII5006, HA6562, NII6583, SII6716
and SII6730 with their errors. The [adapters](../src/sigmango/models/gas.py)
broadcast each fit onto eligible members of a spatial bin. The HII
and SF aperture fits are separate manifest records. The
[model review](plasma-model-review.md#photoionisation-models)
gives the input, output and reliability checks for each method.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 207 | 240 | `O_H_PYQZ` | Value | float64 | Z | Gas oxygen abundance from the selected combined KDE contour of corrected [N II]/[S II] and [O III]/[S II]. See PYQZ_VALID and PYQZ_FLAG. |
| 208 | 241 | `O_H_PYQZ_ERR` | Error | float64 | dex | Maximum absolute abundance displacement of the selected contour vertices from their mean at 0.61 of peak density. |
| 209 | 242 | `LOG_Q_PYQZ` | Value | float64 | log₁₀(cm/s) | Mean log₁₀ q coordinate of the selected combined KDE contour vertices. q is in cm/s. |
| 210 | 243 | `LOG_Q_PYQZ_ERR` | Error | float64 | dex | Maximum absolute log q displacement of the selected contour vertices from their mean at 0.61 of peak density. |
| 211 | 244 | `LOG_U_PYQZ` | Value | float64 | log₁₀(U) | LOG_Q_PYQZ minus 10.47712125472, using c = 3 × 10¹⁰ cm/s. |
| 212 | 245 | `LOG_U_PYQZ_ERR` | Error | float64 | dex | Same uncertainty in dex as LOG_Q_PYQZ_ERR. The conversion holds c fixed. |
| 213 | 246 | `PYQZ_RS_OFFGRID` | Statistic | float64 | % | Percentage of random draws off the grid, on a 0–100 scale, rounded to 0.1 percentage point. Can be missing for an off-grid centre. |
| 214 | 247 | `O_H_NEBULABAYES` | Value | float64 | Z | Marginal posterior mean for 12 + log₁₀(O/H). Inspect NB_VALID and NB_OH_RELIABLE. |
| 215 | 248 | `O_H_NEBULABAYES_CI68_LOW` | Bound | float64 | Z | Lower equal-tailed 68% bound, −∞ if open, for 12 + log₁₀(O/H). Inspect NB_VALID and NB_OH_RELIABLE. |
| 216 | 249 | `O_H_NEBULABAYES_CI68_HIGH` | Bound | float64 | Z | Upper equal-tailed 68% bound, +∞ if open, for 12 + log₁₀(O/H). Inspect NB_VALID and NB_OH_RELIABLE. |
| 217 | 250 | `O_H_NEBULABAYES_MODE` | Mode | float64 | Z | Sampled marginal posterior mode for 12 + log₁₀(O/H). Inspect NB_VALID and NB_OH_RELIABLE. |
| 218 | 251 | `LOG_U_NEBULABAYES` | Value | float64 | log₁₀(U) | Marginal posterior mean for log₁₀ U. Inspect NB_VALID and NB_LOGU_RELIABLE. |
| 219 | 252 | `LOG_U_NEBULABAYES_CI68_LOW` | Bound | float64 | log₁₀(U) | Lower equal-tailed 68% bound, −∞ if open, for log₁₀ U. Inspect NB_VALID and NB_LOGU_RELIABLE. |
| 220 | 253 | `LOG_U_NEBULABAYES_CI68_HIGH` | Bound | float64 | log₁₀(U) | Upper equal-tailed 68% bound, +∞ if open, for log₁₀ U. Inspect NB_VALID and NB_LOGU_RELIABLE. |
| 221 | 254 | `LOG_U_NEBULABAYES_MODE` | Mode | float64 | log₁₀(U) | Sampled marginal posterior mode for log₁₀ U. Inspect NB_VALID and NB_LOGU_RELIABLE. |
| 222 | 255 | `LOG_PK_NEBULABAYES` | Value | float64 | log₁₀(K cm-3) | Marginal posterior mean for log₁₀(P/k) in K cm⁻³. Inspect NB_VALID and NB_LOGPK_RELIABLE. |
| 223 | 256 | `LOG_PK_NEBULABAYES_CI68_LOW` | Bound | float64 | log₁₀(K cm-3) | Lower equal-tailed 68% bound, −∞ if open, for log₁₀(P/k) in K cm⁻³. Inspect NB_VALID and NB_LOGPK_RELIABLE. |
| 224 | 257 | `LOG_PK_NEBULABAYES_CI68_HIGH` | Bound | float64 | log₁₀(K cm-3) | Upper equal-tailed 68% bound, +∞ if open, for log₁₀(P/k) in K cm⁻³. Inspect NB_VALID and NB_LOGPK_RELIABLE. |
| 225 | 258 | `LOG_PK_NEBULABAYES_MODE` | Mode | float64 | log₁₀(K cm-3) | Sampled marginal posterior mode for log₁₀(P/k) in K cm⁻³. Inspect NB_VALID and NB_LOGPK_RELIABLE. |
| 226 | 259 | `NB_CHI2_RED` | Statistic | float64 | 1 | Package reduced χ² at the three marginal modes. Excludes the grid variance included in the likelihood. Separate from NB_VALID. |
| 227 | 260 | `NB_NLOCALMAX` | Count | int16 | — | Largest number of local peaks in any one of the three marginal distributions. Counts strict endpoint maxima. −99 on exception or no input. Stored among measurements with SCALE=code. |
| 228 | 261 | `O_H_JY22` | Value | float64 | Z | JY22 marginal mean of gas abundance after subtracting JY22OFF (0.22 dex). Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 229 | 262 | `O_H_JY22_16` | Bound | float64 | Z | JY22 16th marginal percentile of gas abundance after subtracting JY22OFF (0.22 dex). Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 230 | 263 | `O_H_JY22_84` | Bound | float64 | Z | JY22 84th marginal percentile of gas abundance after subtracting JY22OFF (0.22 dex). Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 231 | 264 | `O_H_JY22_PREDEP` | Value | float64 | Z | JY22 marginal mean of abundance before depletion. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 232 | 265 | `O_H_JY22_PREDEP_16` | Bound | float64 | Z | JY22 16th marginal percentile of abundance before depletion. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 233 | 266 | `O_H_JY22_PREDEP_84` | Bound | float64 | Z | JY22 84th marginal percentile of abundance before depletion. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 234 | 267 | `LOG_U_JY22` | Value | float64 | log₁₀(U) | JY22 marginal mean of log₁₀ U. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 235 | 268 | `LOG_U_JY22_16` | Bound | float64 | log₁₀(U) | JY22 16th marginal percentile of log₁₀ U. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 236 | 269 | `LOG_U_JY22_84` | Bound | float64 | log₁₀(U) | JY22 84th marginal percentile of log₁₀ U. Check JY22_VALID, JY22_FIT_OK and the relevant edge bit. |
| 237 | 270 | `JY22_CHI2_MIN` | Statistic | float64 | 1 | Minimum covariance-weighted χ² over the raw-ratio grid. This is the unreduced minimum used by JY22_FIT_OK. |
| 238 | 271 | `JY22_RESID_N2` | Residual | float64 | dex | Observed minus model log₁₀([N II] 6583/Hα) at the minimum χ² grid node. Raw lines. |
| 239 | 272 | `JY22_RESID_S2` | Residual | float64 | dex | Observed minus model log₁₀(summed [S II]/Hα) at the minimum χ² grid node. Raw lines. |
| 240 | 273 | `JY22_RESID_R3` | Residual | float64 | dex | Observed minus model log₁₀([O III] 5006/Hβ) at the minimum χ² grid node. Raw lines. |
| 241 | 274 | `JY22_RESID_NORM` | Statistic | float64 | dex | Unweighted Euclidean norm of the three log-ratio residuals in dex. JY22_CHI2_MIN separately uses their covariance. |

## Plasma

The [plasma implementation](../src/sigmango/metallicity/direct_method.py)
calculates before the regional cuts. See the
[solver and selection review](plasma-model-review.md#plasma-diagnostics)
for the distinctions between detection, a numerical solution, the
adopted calibration range and usable uncertainty.

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 242 | 275 | `NE_SII` | Value | float64 | cm⁻³ | Electron density from corrected [S II] 6716/6730 at 10,000 K. Includes weak ratios, explicit fixes and lookup saturation. This is the density supplied to temperature solves. |
| 243 | 276 | `NE_SII_ALL` | Value | float64 | cm⁻³ | On finite V_STARS2, detected finite NE_SII or 20 cm⁻³ where NE_SII_FILLED. NaN elsewhere. Excluded from temperature calculations. |
| 244 | 277 | `NE_SII_ERR` | Error | float64 | cm⁻³ | Half the absolute difference of the perturbed density estimates. Check FIXED20, ERR_MISSING and ERR_FALLBACK before interpreting a zero. |
| 245 | 278 | `TE_NII` | Value | float64 | K | Electron temperature from corrected [N II] 5754/(6548 + 6583) and NE_SII. Central solution retained from 1000 to 30000 K. Use NII_TE_VALID. |
| — | 279 | `TE_OIII_NII_CHAIN` | Value | float64 | K | Inferred [O III] temperature from TE_NII through an intermediate inferred [S III] temperature. No [O III] auroral line measurement. |
| 246 | 280 | `TE_NII_ERR` | Error | float64 | K | Quadrature of available temperature shifts from changing the corrected nitrogen ratio and density separately. Inspect TE_NII_SOLVER_FLAG. |
| — | 281 | `TE_OIII_NII_CHAIN_ERR` | Error | float64 | K | Error propagated through both temperature relations including coefficient terms and intrinsic scatter. Inspect TE_NII_ERR. |
| — | 282 | `O_PLUS_NII_OII7325` | Value | float64 | ion/H+ | Linear O⁺/H⁺ from the four corrected red [O II] transitions relative to Hβ, TE_NII and NE_SII. See O_PLUS_SOLVER_FLAG. |
| — | 283 | `O_PLUS_NII_OII7325_ERR` | Error | float64 | ion/H+ | Available O⁺ perturbations in the line ratio, TE_NII and NE_SII combined in quadrature. See O_PLUS_SOLVER_FLAG. |
| — | 284 | `O_DPLUS_NII_OII7325` | Value | float64 | ion/H+ | Linear O²⁺/H⁺ from corrected [O III] 4958 + 5006 relative to Hβ, TE_OIII_NII_CHAIN and NE_SII. |
| — | 285 | `O_DPLUS_NII_OII7325_ERR` | Error | float64 | ion/H+ | Available O²⁺ perturbations in line ratio, inferred temperature and NE_SII combined in quadrature. See O_DPLUS_NII_OII7325_SOLVER_FLAG. |
| — | 286 | `O_H_NII_OII7325` | Value | float64 | Z | 12 + log₁₀ of the positive finite sum of the two ionic abundances. Apply NII_OII7325_VALID and inspect both ion solutions. |
| 247 | 287 | `O_H_NII_K25` | Value | float64 | Z | K25 estimate 9.68 − 1.19 × TE_NII / 10000. Full numerical map. Apply NII_K25_VALID for the adopted range and detections. |
| — | 288 | `O_H_NII_OII7325_ERR` | Error | float64 | dex | Quadrature of both ionic errors divided by ln(10) times their abundance sum. Shared line, density and temperature covariance omitted. |
| 248 | 289 | `O_H_NII_K25_ERR` | Error | float64 | dex | K25 uncertainty from TE_NII_ERR and the adopted slope and intercept errors. Shares the K25 selection. |

### Remaining SFR and C20 images

| 7000 | 8900 | Name | Role | Storage | Unit | Meaning |
|---:|---:|---|---|---|---|---|
| 249 | 290 | `SIGMA_SFR` | Value | float64 | M☉ yr⁻¹ kpc⁻² | SFR_HA × INCLFACT / AREAKPC2 in linear units. Projected if inclination is unavailable. |
| 250 | 291 | `HA_SFR_INPUT` | Value | float64 | F | Hα flux used only for the SFR chain. Corrected Hα for BALMER, otherwise max(NOISE, raw Hα). Missing raw Hα stays missing. |
| 251 | 292 | `C20_O3N2_WEIGHT` | Weight | float64 | 1 | O3N2 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 252 | 293 | `C20_O3S2_WEIGHT` | Weight | float64 | 1 | O3S2 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 253 | 294 | `C20_RS32_WEIGHT` | Weight | float64 | 1 | RS32 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 254 | 295 | `C20_R3_WEIGHT` | Weight | float64 | 1 | R3 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 255 | 296 | `C20_N2_WEIGHT` | Weight | float64 | 1 | N2 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 256 | 297 | `C20_S2_WEIGHT` | Weight | float64 | 1 | S2 fraction of the combined inverse-variance weight. Zero if excluded or no methods contribute. |
| 257 | 298 | `COMBINED_C20_FORMAL_ERR` | Error | float64 | dex | Reciprocal square root of the sum of unnormalised inverse-variance weights. Missing with no contributors. |
| 258 | 299 | `COMBINED_C20_SCATTER` | Statistic | float64 | dex | Weighted RMS of individual abundances about the combined result. Zero for one contributor and NaN for none. |

## Coverage and omissions

- **Conditional gas fields.** In the saved files the long run adds 41 positions. Four
  red [O II] lines add 20 line masks and eight corrected measurements.
  The oxygen pathway adds five quality fields and eight measurements.
  For the same coverage schema 0.23 adds 25 positions, with four
  individual line flags replacing the 20 original masks.
  A complete flux/error pair and the wavelength limits determine
  coverage. A present but empty input can yield empty maps. Both
  regular reference files lack [S III] 9069. See the
  [conditional names](plasma-model-review.md#longer-wavelengths).
- **Upstream references.** The [archive dictionary](data-dictionary.md)
  also covers stellar `BINID`, `FLUX`, `SNR`, `SNRBIN`, `XBIN`, `YBIN`,
  gas `BIN_ID`, `V_STARS2`, `SIGMA_STARS2`, `CHI2_TOT` and raw gas
  line flux/error images. Use the matched nGIST files. Spatial
  `BINID` and gas `BIN_ID` have different roles. The saved reference
  files also contain copies of the two nGIST classifications. Gas
  schema 0.7 leaves these in the upstream file.
- **Reconstructed views.** HII and SF share measurement images. The
  reader can mask these on request. The stellar files store logarithmic
  mass and surface density. Recover linear values by exponentiating
  base 10. Stellar E(B−V) comes from the selected SFH maps.
- **Optional EW outputs.** Supplying regular uncorrected R photometry
  to `compute_ew` can add `OBS_R_FLUX` (mean observed R flux),
  `CONT_HA_RBAND` (R-based continuum estimate) and `PSEUDO_EWHA`
  (Hα flux divided by this estimate). These have no index in the
  standard native files here.
- **Manifest.** The FITS primary identifies the run and records
  settings. Its companion manifest carries input identities, full
  recipes, integrated values, model exceptions and aperture results.
  The [reader](../src/sigmango/io/fresh.py) uses both files.

### Decisions for v0.1

Keep selections, status codes, solver diagnostics and continuous fit
statistics distinguishable. Preserve the original nGIST classes with
an explicit upstream label. Decide whether the spatial BINID should
travel in the native file so users can count independent bins from
FITS alone. Group each measurement with its error or interval when
reviewing the target order. The current indices above describe the
saved products. The [design discussion](native-fits.md) remains open.
