# Gas FITS review · P11.1

**Gas schema 0.23 implements the decisions on HDUs 1–18,
the BPT diagnostics, `HA_SFR_INPUT`, the [individual line flags](#individual-lines),
[individual C20 storage](#individual-c20-diagnostics) and
[seven other strong-line maps](#other-strong-line-metallicities).** The writer
still uses the original C20 calculation and four combined images.
The revised individual solver and [seven combined maps](#combined-c20-estimate)
are approved for a later switch. The [D16](#d16-calibration-range),
[PG16 S](#pg16-calibration-range), [N2S2_N06](#n2s2-n06-calibration-range),
[M13](#m13-calibration-ranges) and [PP04](#pp04-calibration-ranges)
selections are implemented. Apply the [shared abundance cut](#shared-abundance-cut)
last. The [Balmer decrement pair](#balmer-decrement-pair) opens the
measurement section, followed by [corrected line pairs](#corrected-lines).
The Balmer errors are approved for [positive reddening](#corrected-flux-uncertainties)
and [detections at zero reddening](#detections-at-zero-reddening).
The [BPT ratio uncertainties](#bpt-ratio-uncertainties) include the
shared decrement at positive reddening. The [detected zeroes](#bpt-ratios-at-zero-reddening)
and [incomplete detections](#incomplete-bpt-detections) calculations use
the [existing manifest](#exact-bpt-reconstruction) to restore the Monte
Carlo offsets. Review [Hα luminosity and SFR](#star-formation-and-strong-lines) next.
The tables use the current reddening and PG16 S names with the original numbering of
the [saved products](native-hdus.md#gas-selections). I checked all names
and positions against the FITS files and manifests for IC3392 (P525)
and NGC4321 (P72). The two galaxies have the same layout in each band.
The index columns are zero-based and include the primary. A dash means
the HDU is absent. The count changes with line coverage.

| Reference positions and proposed changes | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Saved reference HDUs | 259 | 300 |
| Current gas schema 0.23, for the same coverage | 140 | 165 |
| Keep, including the primary and renamed fields | 121 | 142 |
| Delete, including the 72 approved removals | 78 | 78 |
| Replace the five images per line · approved | 60 | 80 |
| Add the approved SFR interpretation mask | 1 | 1 |
| Add one flag per line · approved | 12 | 16 |
| Expand the four combined C20 maps to seven · approved | 3 | 3 |
| Add four formal Hα and SFR errors, after validation | 4 | 4 |
| Add seven strong-line errors, after validation | 7 | 7 |
| **Projected HDUs if all proposals are adopted** | **148** | **173** |

[Selections](#selections-and-classes) · [Line flags](#individual-lines) ·
[Diagnostics](#diagnostics) · [Measurements](#reddening-and-corrected-fluxes) ·
[SFR and abundances](#star-formation-and-strong-lines) ·
[Photoionisation](#photoionisation) · [Plasma](#plasma) ·
[Final block](#remaining-sfr-and-c20-fields) · [Additions](#proposed-additions)

### Review progress

At D61, about **71%** of the gas HDU decisions are approved. Count
each saved position marked approved and each approved addition once
within a band. These fractions measure review coverage. They do not
estimate remaining implementation or validation time.

| Band | Saved positions approved | Additions approved | Total approved | Remaining |
| --- | ---: | ---: | ---: | ---: |
| 7000 Å | 186 / 259 | 16 / 27 | 202 / 286 (70.6%) | 84 |
| 8900 Å | 214 / 300 | 20 / 31 | 234 / 331 (70.7%) | 97 |

The remaining entries cover the four Hα and SFR maps, four proposed
errors on these maps, seven proposed strong-line errors, photoionisation,
plasma diagnostics and the primary header. Both bands share decisions.

### Measurement order

The review groups each measurement with its quality checks. This brings
the metallicity discussion forward because the saved files place those
checks near the front. In the FITS files the first measurements are the
gas colour excess and its uncertainty. Corrected line fluxes and their
errors follow. The abundance maps come later.

| Block | Saved 7000 Å | Saved 8900 Å | Schema 0.23 7000 Å | Schema 0.23 8900 Å |
| --- | ---: | ---: | ---: | ---: |
| Quality images | 1–156 | 1–181 | 1–45 | 1–54 |
| Gas E(B−V) and error | 157–158 | 182–183 | 46–47 | 55–56 |
| Corrected fluxes and errors | 159–170, 171–182 | 184–199, 200–215 | 48–71 paired | 57–88 paired |
| `L_HA`, `SFR_HA`, `LOG_SIGMA_SFR` | 183–185 | 216–218 | 72–74 | 89–91 |
| First abundance, `O_H_D16` | 186 | 219 | 75 | 92 |

The saved IC3392 and NGC4321 files place the fluxes together, then the
errors. Synthetic schema 0.23 files with the same 12 or 16 lines put
Hβ at 48–49 and Hα at 64–65 for 7000 Å, or Hβ at 57–58 and Hα at
73–74 for 8900 Å. Use the extension names when coverage changes.

### Approved · HDUs 1 and 2

HDU 1 `KEEP` follows the aligned nGIST spatial mask. HDU 2 `VALID_BIN`
requires finite spatial `BINID` ≥ 0, including bin zero. The two tests
are independent in [the code](../src/sigmango/regions.py). Their stored
maps agree pixel for pixel in all four reference files. Since gas schema
0.2 both tests run internally. Inspect the matched upstream spatial mask and
spatial `BINID` when needed. The gas `BIN_ID` cannot replace spatial `BINID`.

### Approved · HDU 3

Keep `BALMER` as a standalone mask and `EBVND = 0.0` in the primary
header. The mask is HDU 3 in the reference files and HDU 1 since gas
schema 0.2. Under the [resolved recipe](native-fits.md#resolved-gas-attenuation),
it distinguishes a zero derived from the Balmer decrement from an
assumed zero. The four reference files predate `EBVND`. The integrated
decrement continues to use summed fluxes.

### Approved · HDU 4

Keep `NII_BPT` as a standalone signed classification image. The
[classification](../src/sigmango/regions.py) distinguishes non-detection
or invalid inputs (−1) from unclassified points (0). H II-like (1),
composite (2) and AGN-like (3) require agreement at the centre and
all four one-sigma offsets in the corrected log ratios.

### Approved · HDU 5

Keep `SII_BPT` as a standalone signed classification image. It uses
the same stability test and codes −1, 0 and 1 as `NII_BPT`.
Its other classes are LINER-like (2) and Seyfert-like (3).
Each [S II] line must pass the raw quality cuts individually.
The horizontal ratio uses the sum of their corrected fluxes over
corrected Hα. Both diagrams use corrected [O III]/Hβ vertically.

### Approved · HDU 6

The [scheme 2 selection](../src/sigmango/regions.py) uses `BPT_CASES`,
`NII_BPT_PAIR`, `NII_BPT_CENTRE = 1` and `SII_BPT_STABLE = 1`.
It allows the [N II] offsets to cross into the composite region and
allows a failed [O III] quality cut. Keep the selection available
as a standalone mask so users can reproduce the original aperture.

In the saved IC3392 7000 Å file, 15,088 spaxels pass `HII`. Of these,
12,322 have class 1 in both diagrams, 1,216 have `NII_BPT = 0` and
`SII_BPT = 1`, and 1,550 have −1 in both diagrams. All 1,550 fail the
raw [O III] test. The final two class maps alone cannot recover `HII`.

### Approved · HDU 7

Keep the standalone [scheme 1 mask](native-hdus.md#gas-selections).
The name `HII+COMP` describes the allowed [N II] centre
classes. The mask alone cannot establish the source of ionisation.
It requires `BPT_CASES`, an H II-like or composite [N II] centre and an
H II-like [S II] centre. The four [N II] offsets must all lie within
the H II-like and composite regions or all have class 3. The four
[S II] offsets must agree on a positive class. These tests use the
corrected ratios and their uncertainties.

In the saved IC3392 7000 Å file, `SF` selects all 15,088 `HII` spaxels
and 3,290 more. All 3,290 have a composite [N II] centre. Selecting final
`NII_BPT` codes 1 or 2 and `SII_BPT` code 1 would recover only 13,440
of the 18,378 `SF` spaxels.

Use the existing scheme 1 calculation. Combining `HII` with the final
`NII_BPT = 2` class would miss 2,162 selected spaxels and add 242 others
in this file. The extension header gives both diagram criteria.
Since gas schema 0.3, files store one `HII+COMP` image. The reader accepts both
`HII+COMP` and `SF` in `gas.images`, `gas.masks` and `gas.view` across
all nine layouts. Direct FITS access uses the stored name. The
integrated aperture key in the manifest remains `SF`.

The [FITS standard](https://fits.gsfc.nasa.gov/standard40/fits_standard40aa-le.pdf#page=21)
defines `EXTNAME` as a [string](https://fits.gsfc.nasa.gov/standard40/fits_standard40aa-le.pdf#page=13),
which permits `+`. A temporary two-mask file passed `fitsverify`.
Astropy and CFITSIO read both images by name and reproduced every pixel.

### Approved · HDU 8

Omit `NONHII` from new native files and retain the calculation
internally for legacy comparisons. It selects spaxels
inside the [scheme 2 classified domain](../src/sigmango/regions.py)
that fall outside `HII`. A spaxel outside that domain has both masks
set to zero. Only the `HII` subset requires `BPT_CASES`, so `NONHII`
can include Balmer non-detections.

The saved IC3392 7000 Å file predates `EBVND`. Of its 39,425 scheme 2
spaxels, 15,088 pass `HII` and 24,337 pass `NONHII`. Among the latter,
20,960 also pass `UPPER` and 3,377 pass `BALMER`. Of those 3,377,
3,290 (97.4%) also pass the scheme 1 `SF` selection. This mixture
limits the value of `NONHII` as a separate physical category.

### Approved · HDU 9

Keep `NONSF` internal for the same reason. It selects classified
scheme 1 spaxels outside `HII+COMP`. This selection alone cannot
establish an absence of star formation. Scheme 1 requires `BALMER`,
so the selection excludes Balmer non-detections and also excludes
`UNCLASSIFIED1`. The reader can select this region in all nine layouts.

```python
sigma_sfr_nonsf = gas.view("SIGMA_SFR", "NONSF")
```

The saved IC3392 maps contain 87 such spaxels at 7000 Å and 148 at
8900 Å. The NGC4321 maps contain 6,177 and 5,155 respectively. None
overlap `UPPER`. The reader still supports `NONHII` and `NONSF` as
region arguments. Both reconstructed selections matched the stored
masks pixel for pixel in all four files.

### Approved · HDUs 10 and 11

Both masks require `BALMER`. `UNCLASSIFIED1` marks spaxels outside
the scheme 1 classified domain used for `HII+COMP`. `UNCLASSIFIED2`
does the same for scheme 2, used for `HII`. The
[two domains](native-hdus.md#gas-selections) use both diagrams and
their uncertainty offsets. Code 0 in `NII_BPT` concerns only [N II].
Offsets crossing the H II–composite boundary can still pass scheme 1.

| Saved file | `UNCLASSIFIED1` | `UNCLASSIFIED2` | `NII_BPT = 0` | Both `UNCLASSIFIED1` and `NII_BPT = 0` |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 5,194 | 5,194 | 6,004 | 3,556 |
| IC3392 8900 Å | 4,915 | 4,915 | 5,805 | 3,211 |
| NGC4321 7000 Å | 127,578 | 127,578 | 128,716 | 62,196 |
| NGC4321 8900 Å | 124,909 | 124,909 | 130,982 | 62,151 |

The masks coincide pixel for pixel in these four files. They can
diverge when a raw comparison is undefined, as demonstrated by the
[missing-input test](../tests/unit/test_regions.py). In IC3392 at
7000 Å, among spaxels with `NII_BPT = 0` and `SII_BPT = 1`, 2,387
pass `HII+COMP` and 42 fall in `UNCLASSIFIED1`. Even the two final
codes together cannot recover this distinction.

Gas schema 0.4 omits both standalone images. The reader reconstructs
the two domains independently from the BPT centres, offset stability,
nitrogen pair test and the scheme 1 case gate. All four region filters
matched the saved masks pixel for pixel in all four files. Schema 0.7
reconstructs `BPT_CASES` from the [raw comparisons](#individual-lines).

### Approved · SFR_UPPER

Gas schema 0.5 stores a single Boolean `SFR_UPPER` image in place of
`UPPER`, `SUBSTITUTED` and `HA_SFR_INPUT`. The original selections and
flux calculation remain internal. The SFR values are unchanged. Treat
every finite Hα SFR outside the scheme 2 `HII` selection as an upper limit.

```python
SFR_UPPER = np.isfinite(SFR_HA) & ~HII
```

This includes composites outside `HII`, BPT-unclassified spaxels
and Balmer non-detections with finite SFR. Every `HII` spaxel already
passes `BALMER`. A missing SFR gives zero in the mask. To select ordinary
measurements, require a finite `SFR_HA` and `HII`. The counts below
apply the rule to the saved files. Each spaxel contributes at most once.

| Saved file | Classified non-H II with BALMER | Unclassified with BALMER | Finite SFR without BALMER | SFR_UPPER |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 3,377 | 5,194 | 71,316 | 79,887 |
| IC3392 8900 Å | 3,332 | 4,915 | 71,483 | 79,730 |
| NGC4321 7000 Å | 207,305 | 127,578 | 148,534 | 483,417 |
| NGC4321 8900 Å | 214,274 | 124,909 | 141,090 | 480,273 |

The flag records a convention for treating values in an analysis.
At fixed attenuation, assigning all Hα to young stars gives the maximum
SFR contribution from that flux under the adopted calibration. The
[resolved fallback](native-fits.md#resolved-gas-attenuation) assumes
zero reddening when Hβ fails. Dust can then suppress the measured Hα
and lead to an underestimate of intrinsic SFR, as discussed by
[Calzetti](https://ned.ipac.caltech.edu/level5/Sept12/Calzetti/Calzetti1_2.html).
The floor also has no specified confidence level.

#### Faint Hα and the Balmer selection

The matched nGIST inputs show lower observed Hα fluxes for Balmer
non-detections with finite SFR. The medians below use spaxels after
spatial bin averaging and masking, before the SFR floor, in units of
10⁻²⁰ erg s⁻¹ cm⁻². The four maps represent two galaxies.

| Reference | Median Hα without BALMER | Median Hα with BALMER | Detected pairs with Hα ≤ 57.2 | Of these, zero colour excess |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 21.54 | 604.42 | 1,043 | 1,043 |
| IC3392 8900 Å | 20.57 | 628.82 | 989 | 989 |
| NGC4321 7000 Å | 54.51 | 273.77 | 2,757 | 2,757 |
| NGC4321 8900 Å | 53.64 | 272.21 | 2,268 | 2,268 |

For a detected pair the Hβ flux must reach 20. At Hα ≤ 57.2, the
observed Hα/Hβ ratio is therefore at most 2.86. The recipe floors
this ratio at 2.86, giving zero colour excess by construction.
These detections cannot independently establish the true reddening
of non-detections. Keep `EBVND = 0.0` as an explicit assumption.

#### Earlier fields

Review HDUs 12 and 13 together with 250 at 7000 Å and 291 at 8900 Å.
The [selection code](../src/sigmango/regions.py) uses the raw flux
and signal-to-noise tests on Hα and Hβ. The saved runs use thresholds
of 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻² and 3 respectively.

- `UPPER` selects a failed Hα test or a passed Hα test with a failed
  Hβ test. This historical selection assigns no statistical confidence
  level.
- `SUBSTITUTED` marks a finite fallback input when `BALMER` fails.
  The raw Hα flux can already exceed the floor and remain unchanged.
- `HA_SFR_INPUT` is the flux used for [Hα luminosity and SFR](../src/sigmango/nebular/sfr.py).
  Use corrected Hα where `BALMER` passes, otherwise the larger of raw
  Hα and `NOISE`.
  Missing Hα stays missing. The floor applies only to this calculation.

| Saved file | Both masks true | Input at the floor | Input above the floor |
| --- | ---: | ---: | ---: |
| IC3392 7000 Å | 71,316 | 30,122 | 41,194 |
| IC3392 8900 Å | 71,483 | 34,030 | 37,453 |
| NGC4321 7000 Å | 148,534 | 8,063 | 140,471 |
| NGC4321 8900 Å | 141,090 | 8,364 | 132,726 |

The two masks agree pixel for pixel in these saved files, which predate
`EBVND`. They can differ with missing data. For example, in the
[region test](../tests/unit/test_regions.py), raw Hα of 45 passes,
while missing Hβ satisfies neither GOOD nor BAD. The SFR input is 45,
`SUBSTITUTED = 1` and `UPPER = 0`. Use `gas.view("UPPER")`,
`gas.view("SUBSTITUTED")` and `gas.view("HA_SFR_INPUT")` to recover
these fields. The reader uses the stored values for earlier files.

### Approved · HDUs 14 and 15

Both [input checks](../src/sigmango/models/inputs.py) require a
retained spaxel with a valid spatial bin and finite, positive fluxes
and uncertainties for Hβ, [O III] 5007, Hα, [N II] 6583 and both
[S II] lines. There is no additional S/N, Balmer or BPT cut.
Passing a check makes the spaxel eligible for a fit. A fit can still fail.

| Reference HDU | Input | Used by | Recover from a complete spatial fit |
| --- | --- | --- | --- |
| 14 · `MODEL_CORR_INPUT_OK` | Dust-corrected fluxes and propagated errors | pyqz and NebulaBayes | `NB_VALID != -99` or equivalently `PYQZ_VALID != -99` |
| 15 · `MODEL_RAW_INPUT_OK` | Observed fluxes and errors | JY22 and the selection for [aperture sums](../src/sigmango/models/gas.py) | `JY22_VALID != -99` |

The two masks agree pixel for pixel in the four saved files. Each
selects 91,418 and 91,232 spaxels in IC3392 and 968,334 and 967,575
in NGC4321, in 7000 Å and 8900 Å order. All three status comparisons
above reproduced their respective masks exactly. Include status 0
for an attempted fit with an invalid result. For example, 1,345
eligible IC3392 spaxels at 7000 Å have `PYQZ_VALID = 0`.

Gas schema 0.6 omits both standalone HDUs from full gas files.
The checks remain independent. In a synthetic example a zero observed
[N II] error failed the raw check while the propagated reddening term
gave a positive corrected error. A shared Boolean would lose this
distinction.

The [writer](../src/sigmango/io/fresh.py) compares both selections
pixel by pixel before writing and after reopening. The corrected
statuses must agree on eligibility even when only one fit succeeds.
A missing required status or an inconsistent selection fails the build.
Partial single-model comparison files retain the mask without a status
source. Both names work in `gas.masks`, `gas.images` and `gas.view`
across all nine layouts. The 196 retained images in the synthetic
schema 0.6 build matched their schema 0.5 counterparts byte for byte.

### Approved · BPT images and diagnostics

The four BPT-related science HDUs are `NII_BPT`, `SII_BPT`, `HII`
and `HII+COMP` (original positions 4–7). Gas schema 0.7 removes all
16 additional images below. The [reader](../src/sigmango/io/fresh.py)
recovers the 14 calculated diagnostics by name in `gas.images` and
`gas.view`. The two Boolean diagnostics also work in `gas.masks`.
Use the matched nGIST file for its two original classifications.

| Original 7000 Å | Original 8900 Å | Removed images | Where the information remains |
| --- | --- | --- | --- |
| 16–17 | 16–17 | `NII_HA_BPT`, `SII_HA_BPT` | Remove both copies. Refer to the matched nGIST file for the upstream classifications. |
| 99, 105 | 120, 126 | Both `*_BPT_CENTRE` | Compute the central classes from the corrected line ratios before detection and stability tests. |
| 100–103, 106–109 | 121–124, 127–130 | Both diagrams' `LEFT`, `RIGHT`, `DOWN`, `UP` | Keep the eight ±1σ axis evaluations internal. |
| 104, 110 | 125, 131 | Both `*_BPT_STABLE` | Derive the common class of the four offsets. Zero means no common positive class. |
| 114 | 137 | `BPT_CASES` | Reconstruct from `BALMER` and the explicit GOOD and BAD comparisons of [N II] and [O III]. |
| 115 | 138 | `NII_BPT_PAIR` | Test internally whether all four offsets fall in class 1 or 2. This allows a crossing of the H II/composite boundary. |

In each of the four reference files, both inherited maps matched the
aligned [nGIST inputs](../src/sigmango/nebular/lines.py) pixel for pixel.
The [sulphur code conventions](native-hdus.md#gas-selections) differ.
The [BPT calculation](../src/sigmango/regions.py) reproduced all 14
diagnostics, both corrected classifications and all six joint region
masks exactly from the stored corrected fluxes, errors and raw comparison
flags. The reader checks the two final classes and joint selections
against this reconstruction. On reopening a newly written product,
the writer also compares each reconstructed diagnostic with the
original calculation. All 180 retained images in the synthetic build
matched schema 0.6 byte for byte.

For example, in IC3392 at 7000 Å, 1,216 `HII` spaxels have
`NII_BPT = 0`, `NII_BPT_STABLE = 0` and `NII_BPT_PAIR = 1`.
Their [N II] offsets span the H II-like and composite classes. Both
schemes allow that crossing. The final nitrogen class requires all
four offsets to agree with the centre.

Recover `BPT_CASES` with
`BALMER & (NII6583_GOOD | NII6583_BAD) & (OIII5006_GOOD | OIII5006_BAD)`.
Missing measurements can fail both comparisons. The [line flag reader](../src/sigmango/io/line_flags.py)
preserves this distinction when reconstructing the region filters.

### Review groups

Take related HDUs together, including non-adjacent fields. Use original
positions in both bands. Group each physical measurement
with its errors and associated flags. Reserve plasma and photoionisation
for their dedicated review.

### How to read the actions

- **Keep** the field in the future FITS file. Pair measurements with
  errors or bounds and place each physical family together.
- **Delete** the standalone HDU from future files only. Preserve the
  calculation, upstream reference or reconstruction in the last column.
- **Replace** each group of five individual line masks with one
  floating-point flag image. Preserve all five named selections in the reader.
- The plasma and photoionisation recommendations are provisional.
  Review [solver events, model flags and coverage](plasma-model-review.md)
  separately before accepting any removals.

## Selections and classes

The two upstream BPT images retain nGIST's own class conventions. In
particular the sulphur codes 2 and 3 use different sides of the dividing
line from SIGMAnGO. Read the matched nGIST originals for comparisons.
Do not swap labels to approximate the corrected classes. Keep non-detection
(−1) distinct from unclassified (0). See [definitions](native-hdus.md#gas-selections).

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 0 | 0 | `PRIMARY` | Keep | Record versions, wavelength coverage, calibration and error conventions. |
| 1 | 1 | `KEEP` | Delete · approved | Use the aligned nGIST spatial mask internally. |
| 2 | 2 | `VALID_BIN` | Delete · approved | Derive from the matched spatial BINID. Retain bin zero. |
| 3 | 3 | `BALMER` | Keep · approved | Standalone mask with `EBVND = 0.0` in the primary header. |
| 4 | 4 | `NII_BPT` | Keep · approved | Standalone corrected classification with the five existing signed codes. |
| 5 | 5 | `SII_BPT` | Keep · approved | Standalone corrected classification with the five existing signed codes. |
| 6 | 6 | `HII` | Keep · approved | Standalone mask with the existing scheme 2 definition. |
| 7 | 7 | `SF` | Keep · approved | Store `HII+COMP` with the existing scheme 1 definition. Accept `SF` as a reader alias. |
| 8 | 8 | `NONHII` | Delete · approved | Keep the scheme 2 complement internally for reproducibility. |
| 9 | 9 | `NONSF` | Delete · approved | Keep the scheme 1 complement within its classified population. |
| 10 | 10 | `UNCLASSIFIED1` | Delete · approved | Keep the scheme 1 domain internally. Preserve the `NONSF` filter as well. |
| 11 | 11 | `UNCLASSIFIED2` | Delete · approved | Keep the independent scheme 2 domain internally. |
| 12 | 12 | `UPPER` | Delete · approved | Keep the historical raw Hα and Hβ rule separate from the broader `SFR_UPPER` selection. |
| 13 | 13 | `SUBSTITUTED` | Delete · approved | Keep the fallback test internal. Use `BALMER` to identify the fallback among flagged SFRs. |
| 14 | 14 | `MODEL_CORR_INPUT_OK` | Delete · approved | Keep the corrected check internal. Verify recovery from both `NB_VALID != -99` and `PYQZ_VALID != -99`. |
| 15 | 15 | `MODEL_RAW_INPUT_OK` | Delete · approved | Keep the raw check internal. Verify recovery from `JY22_VALID != -99`. |
| 16 | 16 | `NII_HA_BPT` | Delete · approved | Read the unchanged nGIST class upstream. Preserve its own code definitions. |
| 17 | 17 | `SII_HA_BPT` | Delete · approved | Read the unchanged nGIST class upstream. Preserve its own code definitions. |
| 18 | 18 | `COMBINED_C20_METHOD` | Delete · approved | Recompute the largest C20 weight in the documented tie order. |
| 19 | 19 | `PYQZ_FLAG` | Keep | Preserve the native pyqz warning code. |
| 20 | 20 | `PYQZ_VALID` | Keep | Distinguish complete KDE estimates and errors from failed or skipped bins. |
| 21 | 21 | `NB_FLAG` | Keep | Preserve edge, open-bound and exception bits. |
| 22 | 22 | `NB_OH_RELIABLE` | Keep | Reliability differs by inferred parameter. |
| 23 | 23 | `NB_LOGU_RELIABLE` | Keep | Reliability differs by inferred parameter. |
| 24 | 24 | `NB_LOGPK_RELIABLE` | Keep | Reliability differs by inferred parameter. |
| 25 | 25 | `NB_VALID` | Keep | Separate numerical completion from parameter reliability. |
| 26 | 26 | `JY22_FLAG` | Keep | Preserve grid, posterior, covariance, exception and fit warnings. |
| 27 | 27 | `JY22_FIT_OK` | Keep | Keep the goodness-of-fit cut independent of grid edges. |
| 28 | 28 | `JY22_VALID` | Keep | A finite solution can still have poor fit quality. |
| 29 | 29 | `NE_SII_FIXED20` | Keep | Distinguish a forced density of 20 from a measured value. |
| 30 | 30 | `NE_SII_EXACT_HIDEN` | Keep | Record an attempted high-density inversion even if it failed. |
| — | 31 | `NII_OII7325_VALID` | Keep | Retain method eligibility. Require a finite solution separately. |
| 31 | 32 | `NII_K25_VALID` | Keep | Retain method eligibility. Require a finite solution separately. |

## Individual lines

**Approved in gas schema 0.8.** Each covered line has one `<LINE>_FLAG`
image in the quality section. Use `1` for detected, `0` for a usable
non-detection and IEEE `NaN` for a missing or invalid measurement.
The FITS type is float32 (`BITPIX = -32`). There is no −1 code.
This replaces original HDUs 32–91 at 7000 Å (12 lines) and 33–112 at
8900 Å (16 lines). The totals fall from 233 to 185 and 274 to 210 HDUs.

The [comparisons](../src/sigmango/regions.py) use observed flux F and
uncertainty σ before dust correction. The four files use `CUT_SN = 3`
and `NOISE = 20` in units of 10⁻²⁰ erg s⁻¹ cm⁻². Each flag header
records the cuts and the meaning of each value. A finite zero or
negative F with finite positive σ is a usable non-detection.

| Reader selection | Definition | Access |
| --- | --- | --- |
| `GOOD` | F/σ ≥ CUT_SN and F ≥ NOISE | Internal raw comparison |
| `BAD` | F/σ < CUT_SN or F < NOISE | Internal raw comparison |
| `DETECTED` | Usable and passes both cuts | `flag == 1` |
| `FAILED` | Usable and fails a cut | `flag == 0` |
| `UNUSABLE` | Nonfinite F or σ, or σ ≤ 0 | `np.isnan(flag)` |

Use `gas.view("HA6562_FLAG")` across versions. The [reader](../src/sigmango/io/line_flags.py)
exposes all five earlier Boolean selections by name. For usable
measurements, GOOD and BAD coincide with DETECTED and FAILED. At a NaN
flag both raw comparisons normally fail. If either comparison holds,
the manifest records its zero-based row-major positions under
`line_comparison_exceptions`. This preserves the exact Balmer and BPT
tests for zero or missing uncertainties. The FITS flag stays NaN.

All 280 reference selections, the 14 internal BPT diagnostics and
the six joint region masks were recovered exactly in the four saved
files. None required comparison exceptions. Synthetic cases verified
the exceptional positions and both threshold equalities. The 150
unchanged images in the synthetic build matched schema 0.7 byte for
byte. Summed lines retain their independent tests.

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 32 | 33 | `HB4861_GOOD` | Replace · approved | `HB4861_FLAG` · internal raw comparison |
| 33 | 34 | `HB4861_BAD` | Replace · approved | `HB4861_FLAG` · internal raw comparison |
| 34 | 35 | `HB4861_DETECTED` | Replace · approved | `HB4861_FLAG` · value 1 |
| 35 | 36 | `HB4861_FAILED` | Replace · approved | `HB4861_FLAG` · value 0 |
| 36 | 37 | `HB4861_UNUSABLE` | Replace · approved | `HB4861_FLAG` · NaN |
| 37 | 38 | `OIII4958_GOOD` | Replace · approved | `OIII4958_FLAG` · internal raw comparison |
| 38 | 39 | `OIII4958_BAD` | Replace · approved | `OIII4958_FLAG` · internal raw comparison |
| 39 | 40 | `OIII4958_DETECTED` | Replace · approved | `OIII4958_FLAG` · value 1 |
| 40 | 41 | `OIII4958_FAILED` | Replace · approved | `OIII4958_FLAG` · value 0 |
| 41 | 42 | `OIII4958_UNUSABLE` | Replace · approved | `OIII4958_FLAG` · NaN |
| 42 | 43 | `OIII5006_GOOD` | Replace · approved | `OIII5006_FLAG` · internal raw comparison |
| 43 | 44 | `OIII5006_BAD` | Replace · approved | `OIII5006_FLAG` · internal raw comparison |
| 44 | 45 | `OIII5006_DETECTED` | Replace · approved | `OIII5006_FLAG` · value 1 |
| 45 | 46 | `OIII5006_FAILED` | Replace · approved | `OIII5006_FLAG` · value 0 |
| 46 | 47 | `OIII5006_UNUSABLE` | Replace · approved | `OIII5006_FLAG` · NaN |
| 47 | 48 | `NII5754_GOOD` | Replace · approved | `NII5754_FLAG` · internal raw comparison |
| 48 | 49 | `NII5754_BAD` | Replace · approved | `NII5754_FLAG` · internal raw comparison |
| 49 | 50 | `NII5754_DETECTED` | Replace · approved | `NII5754_FLAG` · value 1 |
| 50 | 51 | `NII5754_FAILED` | Replace · approved | `NII5754_FLAG` · value 0 |
| 51 | 52 | `NII5754_UNUSABLE` | Replace · approved | `NII5754_FLAG` · NaN |
| 52 | 53 | `OI6300_GOOD` | Replace · approved | `OI6300_FLAG` · internal raw comparison |
| 53 | 54 | `OI6300_BAD` | Replace · approved | `OI6300_FLAG` · internal raw comparison |
| 54 | 55 | `OI6300_DETECTED` | Replace · approved | `OI6300_FLAG` · value 1 |
| 55 | 56 | `OI6300_FAILED` | Replace · approved | `OI6300_FLAG` · value 0 |
| 56 | 57 | `OI6300_UNUSABLE` | Replace · approved | `OI6300_FLAG` · NaN |
| 57 | 58 | `SIII6312_GOOD` | Replace · approved | `SIII6312_FLAG` · internal raw comparison |
| 58 | 59 | `SIII6312_BAD` | Replace · approved | `SIII6312_FLAG` · internal raw comparison |
| 59 | 60 | `SIII6312_DETECTED` | Replace · approved | `SIII6312_FLAG` · value 1 |
| 60 | 61 | `SIII6312_FAILED` | Replace · approved | `SIII6312_FLAG` · value 0 |
| 61 | 62 | `SIII6312_UNUSABLE` | Replace · approved | `SIII6312_FLAG` · NaN |
| 62 | 63 | `OI6363_GOOD` | Replace · approved | `OI6363_FLAG` · internal raw comparison |
| 63 | 64 | `OI6363_BAD` | Replace · approved | `OI6363_FLAG` · internal raw comparison |
| 64 | 65 | `OI6363_DETECTED` | Replace · approved | `OI6363_FLAG` · value 1 |
| 65 | 66 | `OI6363_FAILED` | Replace · approved | `OI6363_FLAG` · value 0 |
| 66 | 67 | `OI6363_UNUSABLE` | Replace · approved | `OI6363_FLAG` · NaN |
| 67 | 68 | `NII6548_GOOD` | Replace · approved | `NII6548_FLAG` · internal raw comparison |
| 68 | 69 | `NII6548_BAD` | Replace · approved | `NII6548_FLAG` · internal raw comparison |
| 69 | 70 | `NII6548_DETECTED` | Replace · approved | `NII6548_FLAG` · value 1 |
| 70 | 71 | `NII6548_FAILED` | Replace · approved | `NII6548_FLAG` · value 0 |
| 71 | 72 | `NII6548_UNUSABLE` | Replace · approved | `NII6548_FLAG` · NaN |
| 72 | 73 | `HA6562_GOOD` | Replace · approved | `HA6562_FLAG` · internal raw comparison |
| 73 | 74 | `HA6562_BAD` | Replace · approved | `HA6562_FLAG` · internal raw comparison |
| 74 | 75 | `HA6562_DETECTED` | Replace · approved | `HA6562_FLAG` · value 1 |
| 75 | 76 | `HA6562_FAILED` | Replace · approved | `HA6562_FLAG` · value 0 |
| 76 | 77 | `HA6562_UNUSABLE` | Replace · approved | `HA6562_FLAG` · NaN |
| 77 | 78 | `NII6583_GOOD` | Replace · approved | `NII6583_FLAG` · internal raw comparison |
| 78 | 79 | `NII6583_BAD` | Replace · approved | `NII6583_FLAG` · internal raw comparison |
| 79 | 80 | `NII6583_DETECTED` | Replace · approved | `NII6583_FLAG` · value 1 |
| 80 | 81 | `NII6583_FAILED` | Replace · approved | `NII6583_FLAG` · value 0 |
| 81 | 82 | `NII6583_UNUSABLE` | Replace · approved | `NII6583_FLAG` · NaN |
| 82 | 83 | `SII6716_GOOD` | Replace · approved | `SII6716_FLAG` · internal raw comparison |
| 83 | 84 | `SII6716_BAD` | Replace · approved | `SII6716_FLAG` · internal raw comparison |
| 84 | 85 | `SII6716_DETECTED` | Replace · approved | `SII6716_FLAG` · value 1 |
| 85 | 86 | `SII6716_FAILED` | Replace · approved | `SII6716_FLAG` · value 0 |
| 86 | 87 | `SII6716_UNUSABLE` | Replace · approved | `SII6716_FLAG` · NaN |
| 87 | 88 | `SII6730_GOOD` | Replace · approved | `SII6730_FLAG` · internal raw comparison |
| 88 | 89 | `SII6730_BAD` | Replace · approved | `SII6730_FLAG` · internal raw comparison |
| 89 | 90 | `SII6730_DETECTED` | Replace · approved | `SII6730_FLAG` · value 1 |
| 90 | 91 | `SII6730_FAILED` | Replace · approved | `SII6730_FLAG` · value 0 |
| 91 | 92 | `SII6730_UNUSABLE` | Replace · approved | `SII6730_FLAG` · NaN |
| — | 93 | `OII7318_GOOD` | Replace · approved | `OII7318_FLAG` · internal raw comparison |
| — | 94 | `OII7318_BAD` | Replace · approved | `OII7318_FLAG` · internal raw comparison |
| — | 95 | `OII7318_DETECTED` | Replace · approved | `OII7318_FLAG` · value 1 |
| — | 96 | `OII7318_FAILED` | Replace · approved | `OII7318_FLAG` · value 0 |
| — | 97 | `OII7318_UNUSABLE` | Replace · approved | `OII7318_FLAG` · NaN |
| — | 98 | `OII7319_GOOD` | Replace · approved | `OII7319_FLAG` · internal raw comparison |
| — | 99 | `OII7319_BAD` | Replace · approved | `OII7319_FLAG` · internal raw comparison |
| — | 100 | `OII7319_DETECTED` | Replace · approved | `OII7319_FLAG` · value 1 |
| — | 101 | `OII7319_FAILED` | Replace · approved | `OII7319_FLAG` · value 0 |
| — | 102 | `OII7319_UNUSABLE` | Replace · approved | `OII7319_FLAG` · NaN |
| — | 103 | `OII7329_GOOD` | Replace · approved | `OII7329_FLAG` · internal raw comparison |
| — | 104 | `OII7329_BAD` | Replace · approved | `OII7329_FLAG` · internal raw comparison |
| — | 105 | `OII7329_DETECTED` | Replace · approved | `OII7329_FLAG` · value 1 |
| — | 106 | `OII7329_FAILED` | Replace · approved | `OII7329_FLAG` · value 0 |
| — | 107 | `OII7329_UNUSABLE` | Replace · approved | `OII7329_FLAG` · NaN |
| — | 108 | `OII7330_GOOD` | Replace · approved | `OII7330_FLAG` · internal raw comparison |
| — | 109 | `OII7330_BAD` | Replace · approved | `OII7330_FLAG` · internal raw comparison |
| — | 110 | `OII7330_DETECTED` | Replace · approved | `OII7330_FLAG` · value 1 |
| — | 111 | `OII7330_FAILED` | Replace · approved | `OII7330_FLAG` · value 0 |
| — | 112 | `OII7330_UNUSABLE` | Replace · approved | `OII7330_FLAG` · NaN |

## Combined C20 estimate

**Seven HDUs approved for the next schema.** Use `O_H_COMBINED_C20_WEIGHTED`
for the inverse-variance mean and `O_H_COMBINED_C20` for the joint
fit to observed ratios. Both estimators retain the Calzetti correction,
intrinsic Hα/Hβ = 2.86 and the existing line detections. The approved
[joint χ²](curti20.md#measurement-covariance-in-the-joint-fit) includes
shared measurement covariance and uses direct Monte Carlo refitting.
Include [calibration residuals](curti20.md#calibration-scatter-in-the-joint-error)
in each draw and the calibration RMS in the weights. Apply no extra
floor. The approved [symmetric joint error](curti20.md#symmetric-error-for-the-joint-estimate)
uses the median for the abundance and the larger of P50 − P16 and
P84 − P50 for `O_H_COMBINED_C20_ERR`. Apply the [boundary rule](curti20.md#joint-calibration-boundaries)
to the unrounded median, then the [shared abundance cut](#shared-abundance-cut).
Require 7.63 ≤ P50 < 8.9. Keep accepted medians even if P16 or P84
reaches a calibration endpoint.
The [single-diagnostic fallback and count](curti20.md#single-diagnostic-fallback-and-count)
are approved. Keep `COMBINED_C20_NMETHOD` for the reported joint result
in the new schema. Use 0 for no result and 1 for an individual pair
copied with its error. Otherwise count the final fitted diagnostics.
The 16% secondary-branch threshold is approved. Automatic identification
of ambiguous fits remains open. Preserve the weighted meaning of the
unsuffixed abundance and count in older files.

### Weighted C20 maps

**Approved.** The [combined image builder](../src/sigmango/metallicity/curti20.py)
returns the three joint images above and these four weighted images.
Use separate signed 16-bit counts. An accepted ratio can constrain the
joint fit even when its individual abundance is unavailable.

| Weighted HDU | Meaning |
| --- | --- |
| `O_H_COMBINED_C20_WEIGHTED` | Inverse-variance mean of accepted individual abundances. |
| `O_H_COMBINED_C20_WEIGHTED_ERR` | Total uncertainty of the weighted estimate. |
| `COMBINED_C20_WEIGHTED_SCATTER` | Weighted RMS about that mean, in dex. |
| `COMBINED_C20_WEIGHTED_NMETHOD` | Count of accepted individual pairs with finite abundance and positive finite error, from 0 to 6. |

### Existing weighted combination

**Approved in gas schema 0.9.** Keep four maps and recover nine internally.
This reconstruction describes the original weighted calculation, which
remains in the writer until the seven approved maps replace it.
The [combination](../src/sigmango/metallicity/curti20.py) uses every
finite abundance with a positive finite error. `COMBINED_C20_METHOD`
identifies the largest inverse-variance weight. It cannot show how
many methods contributed. In the four reference files, between 99.83%
and 99.97% of finite combined estimates used at least two methods.

| Original 7000 Å | Original 8900 Å | Fields | Approved action |
| --- | --- | --- | --- |
| 205–206 | 238–239 | `O_H_COMBINED_C20`, `O_H_COMBINED_C20_ERR` | Keep the abundance and its total uncertainty. |
| 92 | 113 | `COMBINED_C20_NMETHOD` | Keep the number of contributing methods (0–6). |
| 258 | 299 | `COMBINED_C20_SCATTER` | Keep the weighted RMS of the contributing abundances in dex. |
| 257 | 298 | `COMBINED_C20_FORMAL_ERR` | Remove the image. Compute the inverse-variance term from the contributing errors. |
| 18 | 18 | `COMBINED_C20_METHOD` | Remove the largest-weight code. Derive it from the six individual errors and eligible abundances. |
| 145 | 168 | `O_H_COMBINED_C20_VALID` | Remove the mask. Select finite combined abundances. |
| 251–256 | 292–297 | Six `C20_*_WEIGHT` images | Remove the stored fractions. Recover them from the six individual estimates and errors. |

All 13 fields matched the four saved files exactly when recomputed from
the six individual abundance and error pairs. For IC3392 at 7000 Å,
68 spaxels had one contributor and 92,926 had two or more. Only the
first group has zero scatter by construction. These counts describe
the saved spaxels before region selection.

The [reader](../src/sigmango/io/fresh.py) checks the four stored fields
against the six full-precision pairs and reconstructs the other nine.
The writer compares each recovered map with the original calculation.
`COMBINED_C20_IVAR_ERR` is the internal name for `1 / sqrt(sum(w))`,
with `w = 1 / σ²`. The old name remains a lookup alias. The total error
combines this term and the weighted RMS in quadrature. It omits covariance
between methods. All 147 retained images in the small synthetic test
matched schema 0.8 byte for byte.

## Individual C20 diagnostics

**Approved in gas schema 0.10.** Keep six abundance images and six
symmetric uncertainty images. Compute all 17 quality fields internally.
The [revised inversion](curti20.md#individual-solutions-under-review)
uses 7.6–8.9 without D16 or a solar fallback. The [N2 and S2 rules](curti20.md#individual-n2-and-s2)
are implemented separately. Choose the lower N2 root. For two S2
solutions require usable R3, min χ² ≤ 4 and Δχ² ≥ 2 ln(10) or leave
both the abundance and error NaN. A single S2 solution needs no R3.
For the [other four diagnostics](curti20.md#remaining-individual-diagnostics)
take the higher O3N2 root, require unique O3S2 and RS32 solutions and
exclude standalone log₁₀ R3 > 0.5. The [individual uncertainties](curti20.md#individual-uncertainties)
use the larger excursion on the selected branch and the abundance scatter
in quadrature. Use corrected ratios and [propagate the raw errors](curti20.md#shared-reddening-uncertainty)
through the shared Balmer correction, including the S2 and R3 covariance
for branch selection.
Apply the [shared abundance cut](#shared-abundance-cut) after choosing
the root. A rejected root leaves the abundance and error NaN.

| Original 7000 Å | Original 8900 Å | Fields | Approved action |
| --- | --- | --- | --- |
| 193–198 | 226–231 | Six `O_H_<method>_C20` maps | Keep each abundance. |
| 199–204 | 232–237 | Six `O_H_<method>_C20_ERR` maps | Keep one symmetric error per diagnostic. |
| 93–98 | 114–119 | Six `C20_<method>_NROOT` counts | Count the roots internally. |
| 135, 137–138, 140, 142, 144 | 158, 160–161, 163, 165, 167 | Six `O_H_<method>_C20_VALID` masks | Keep the final selection for each diagnostic internally. |
| 134, 136, 139, 141, 143 | 157, 159, 162, 164, 166 | Five `C20_*_INPUT_OK` masks | Keep the input checks internally. O3S2 and RS32 share one. |

Schema 0.10 changes storage only. The reader recovers the 17 fields
by name using the full-precision corrected measurements and the D16 map
required by the original calculation. The writer checks them against the
calculated fields. The revised solver has no D16 dependency.

In a synthetic comparison with schema 0.9 all 130 retained image arrays
matched byte for byte. All 17 reconstructed fields and 36 individual
views matched. The 17 fields also matched at 4,093 positions sampled
across the four saved files.

For the revised recipe, a root count records an unavailable ratio (−1),
no solution in 7.6–8.9 (0), one solution (1) or two (2) before the line
cuts and branch selection. The count alone cannot tell whether the
abundance was accepted. A NaN alone cannot explain a rejection either.

A check of the HII selections from IC3392 and NGC4321 in both bands
used 52,749 distinct input rows counted within runs. Recomputing the
six root counts from corrected fluxes without errors reproduced every
count. Only N2 and S2 had double roots in this sample. For all six
methods, a finite reported abundance coincided with a positive finite
error. Line flags, usable corrected ratios and the R3 plateau cut
matched the input gates here. Retain the explicit propagated-error
checks in the calculation. The comparison does not guarantee that
flags alone can recover every input failure with other data.

Under the previous recipe, the corrected measurements reproduced all five
input masks exactly. Every finite S2 solution had two allowed roots.
For N2, 4,074 of 23,107 finite solutions in IC3392 at 7000 Å had two.
The solver chooses the root nearest the D16 abundance when it lies in
[7.63, 9.23], otherwise the one nearest 8.69.

In that same file 341 finite N2 and 485 finite S2 abundances failed
their final selection. All six selections matched the presence of a
finite positive abundance error in all four files. The two criteria
can still differ. For example, R3, N2 and S2 accept an in-range solution
with positive finite input errors even if a zero polynomial slope
prevents assigning a propagated error.

## Other strong-line metallicities

**Approved in gas schema 0.11.** Write NaN for a rejected abundance and
keep all 19 checks internal. Apply each method's own cuts independently
of the region. The seven methods are D16, PG16_SCAL, N2S2_N06, O3N2_M13, N2_M13,
O3N2_PP04 and N2_PP04. The [current selections](quality.md#abundances-and-plasma)
can reject a finite abundance. In NGC4321 at 7000 Å, 15,317 of the
488,183 H II spaxels with finite `O_H_N2_PP04` failed its validity cut
(3.14%). In every case log₁₀([N II] λ6583 / Hα) exceeded the current
upper limit of −0.3. All 488,183 abundances passed the original
7.63–9.23 cut.

| Original 7000 Å | Original 8900 Å | Fields | Approved action |
| --- | --- | --- | --- |
| 186–192 | 219–225 | Seven `O_H_<method>` images | Store accepted values and NaN elsewhere. |
| 111, 116–117 | 132, 139–140 | Three PG16 branch and infinity flags | Compute internally. |
| 118–133 | 141–156 | Five `_INPUT_OK`, four `_IN_RANGE` and seven `_VALID` masks | Compute all 16 internally. |

After applying these cuts in memory, all 19 checks matched at every
pixel in the four reference files. A synthetic 0.10 to 0.11 comparison
preserved all 21 default views across the seven methods and all 104
other stored images. The seven proposed errors need separate validation.

### Choosing calibration limits

**Approved.** Follow the original paper's abundance limits. Apply its
line-index limits directly when the paper constrains an index. If no
explicit limits are given, use the reference sample or model grid for
that calibration. Apply the [shared abundance cut](#shared-abundance-cut)
to every reported strong-line abundance after those checks.

### D16 calibration range

**Approved in gas schema 0.12.** Keep 7.76 ≤ 12 + log₁₀(O/H) ≤ 9.24.
The `O_H_D16` header records the inclusive limits in `D16MIN` and
`D16MAX`. The interval applies to the resolved D16 output only.

The [current calculation](../src/sigmango/metallicity/strong_lines.py)
uses corrected fluxes and [Dopita et al. (2016), equations 1 and 3](https://arxiv.org/pdf/1601.01337#page=4).
The quoted near-linearity to 9.05 applies to equation 2. The authors
give no hard rejection interval for their fifth-order fit. Their
[model grid](https://arxiv.org/pdf/1601.01337#page=3) spans 0.1–3 times
a reference abundance of 8.77, nominally 7.77–9.25 in 12 + log₁₀(O/H).
The points plotted in [Figure 3](https://arxiv.org/pdf/1601.01337#page=5)
span approximately 7.76–9.24. SIGMAnGO adopts these plotted limits.

The [original MAUVE script](../SFR+Z.py#L2108) uses 7.63–9.23 inclusive.
[Li et al. (2023)](https://academic.oup.com/mnras/article/518/1/286/6767610)
use the same equation and cut. The [Kewley et al. (2019) review](https://arxiv.org/pdf/1910.09730#page=33)
discusses D16 in equation 13. Its tables 2–3 give different intervals
for different calibrations.

| Reference file | Finite D16 in H II | Rejected at 7.63–9.23 | Rejected at 7.76–9.24 |
| --- | ---: | ---: | ---: |
| IC3392 7000 Å | 15,088 | 0 | 0 |
| IC3392 8900 Å | 14,845 | 0 | 0 |
| NGC4321 7000 Å | 488,183 | 164 | 130 |
| NGC4321 8900 Å | 489,907 | 155 | 123 |

All exclusions in these selections are at the upper end. Synthetic
tests check both endpoints and the immediately adjacent values. The
original C20 reader and comparison script now recompute the unmasked
D16 solution from corrected fluxes before applying the original v1
branch rule. The revised C20 solver remains independent of D16.

### PG16 calibration range

**Approved in gas schema 0.13.** Use `O_H_PG16_SCAL` for the abundance
and `O_H_PG16_SCAL_VALID` for the internal check. The reader accepts
only these names, including when opening earlier files. The abundance
header records `PG16MIN = 7.12` and `PG16MAX = 8.72`. Keep both endpoints
and write NaN outside this interval. The original positions are 187 at
7000 Å and 220 at 8900 Å. The [implementation](../src/sigmango/metallicity/strong_lines.py)
uses the S calibration of [Pilyugin & Grebel (2016), equations 6–7](https://academic.oup.com/mnras/article/457/4/3678/2589035).
The indices are corrected doublet fluxes divided by Hβ. The code uses
1.34 × [N II] λ6583 for the nitrogen doublet, 1.33 × [O III] λ5007
for the oxygen doublet and the measured [S II] sum. Both equations
and the branch choice reproduced the four saved maps. Use the upper
branch at log₁₀ N₂ ≥ −0.6 and the lower branch below. This threshold
selects the equation. The overlap of the branches requires no exclusion.
Earlier files used 7.63–9.23. Reading a saved file preserves its selection.

The paper gives no hard abundance cut for the full S calibration. I
read the centres of the 313 individual grey markers in [Figure 3b1](https://arxiv.org/pdf/1601.08217#page=5)
using the linear 7–9 axes. The reference Tₑ abundances span about
7.12–8.72 and the fitted S estimates span about 7.05–8.70. Panels a1
and c1 reproduce those respective coordinates to within 0.002 dex.
These are approximate readings from the plotted data. The adopted
inclusive **7.12–8.72** range follows the independent reference scale.

| Reference file | H II accepted at 7.63–9.23 | Additional H II rejections | Additional H II+COMP rejections | Additional rejections across the full map |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 15,088 | 0 | 194 | 43,574 |
| IC3392 8900 Å | 14,845 | 0 | 157 | 46,780 |
| NGC4321 7000 Å | 488,173 | 20 | 23,961 | 179,224 |
| NGC4321 8900 Å | 489,907 | 26 | 27,083 | 177,463 |

Counts compare each selection separately against the earlier interval.
No previously rejected spaxels return in these files. The ten
lower-branch H II spaxels in NGC4321 at 7000 Å remain below both cuts.
The large full-map difference includes locations outside either
selection. The calibration sample consists of H II regions.

### N2S2 N06 calibration range

**Approved in gas schema 0.14.** `O_H_N2S2_N06` is HDU 188 at 7000 Å
and 221 at 8900 Å in the saved files. Require finite positive corrected
[N II] λ6583, [S II] λ6716 and [S II] λ6730. Hα still contributes to the
shared reddening correction when available. The N06 input check uses only
the three lines in the ratio. Earlier files additionally required positive
finite Hα and applied no abundance limit.

[Nagao, Maiolino & Marconi (2006), section 3](https://www.aanda.org/articles/aa/pdf/2006/43/aa5216-06.pdf#page=5)
give **7.05 < 12 + log₁₀(O/H) < 9.25**. Their [Table 5](https://arxiv.org/pdf/astro-ph/0603580#page=26)
gives the coefficients used in [the code](../src/sigmango/metallicity/strong_lines.py).
For R = [N II] λ6583 / ([S II] λ6716 + [S II] λ6730) and
x = 12 + log₁₀(O/H) − 8.69,

    log₁₀ R = −0.25214 + 0.74100 x + 0.58181 x² + 0.17963 x³

The derivative is positive throughout, so each ratio has one real
solution. The abundance limits correspond to approximately 0.202 < R < 2.381.
The authors warn of large uncertainties at R ≲ 0.3.

The FITS header records the exclusive `N06MIN` and `N06MAX` bounds.
Check the same limits in ratio space to guard against rounding at
the roots. Keep the low-ratio warning in the documentation. Write
NaN for rejected solutions. Keep `N2S2_N06_INPUT_OK` and
`O_H_N2S2_N06_VALID` internal.

| Reference file | Previously accepted H II | H II rejected | H II+COMP rejected | Full map rejected |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 15,031 | 0 | 64 | 4,425 |
| IC3392 8900 Å | 14,845 | 0 | 0 | 3,068 |
| NGC4321 7000 Å | 488,183 | 1,906 | 2,501 | 15,937 |
| NGC4321 8900 Å | 489,907 | 1,960 | 2,960 | 18,293 |

These counts apply the approved selection in memory to the original maps.
All exclusions are at the upper end. Removing the separate Hα check
adds no spaxels in these files. No accepted ratio is at or below 0.3.
The three selections overlap and their counts should be read separately.

### M13 calibration ranges

**Approved in gas schema 0.15.** Both [implemented equations](../src/sigmango/metallicity/strong_lines.py)
match the direct Tₑ fits in Marino et al. (2013). With corrected fluxes
define N2 = log₁₀([N II] λ6583 / Hα) and O3N2 = log₁₀([O III] λ5006 / Hβ) − N2.
Let Z denote 12 + log₁₀(O/H).

| Original 7000 / 8900 Å | HDU | Calibration | Adopted index window | Implied Z range |
| --- | --- | --- | --- | --- |
| 189 / 222 | `O_H_O3N2_M13` | [Eq. 2](https://arxiv.org/pdf/1307.5316#page=8) · Z = 8.533 − 0.214 O3N2 | −1.1 < O3N2 < 1.7 | 8.1692–8.7684 |
| 190 / 223 | `O_H_N2_M13` | [Eq. 4](https://arxiv.org/pdf/1307.5316#page=9) · Z = 8.743 + 0.462 N2 | −1.6 < N2 < −0.2 | 8.0038–8.6506 |

Earlier files included the index endpoints and also checked 7.63–9.23
in Z. Both linear fits lie entirely inside that abundance interval.
The paper gives the Tₑ O3N2 span as −1.1 to 1.7 and uses strict
inequalities for its parallel CALIFA-ONS fit. It explicitly gives an
open interval for Tₑ N2. SIGMAnGO excludes both endpoints for each
resolved diagnostic. The original aperture recipe keeps inclusive endpoints.

Require finite positive corrected fluxes for each diagnostic's own lines.
The `M13MIN` and `M13MAX` cards record its index limits. Apply no further
abundance cut and retain all six checks internally. The authors
[report N2 saturation around −0.4](https://arxiv.org/pdf/1307.5316#page=9).
At higher N2 the ratio is less sensitive to changes in abundance.
Keep −0.4 ≤ N2 < −0.2 and record the caveat in the N2 header.

| Reference file | H II spaxels | Outside O3N2 window | Outside N2 window | Accepted N2 with N2 ≥ −0.4 |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 15,088 | 0 | 0 | 2,242 (14.9%) |
| IC3392 8900 Å | 14,845 | 20 | 0 | 2,255 (15.2%) |
| NGC4321 7000 Å | 488,183 | 335 | 0 | 182,536 (37.4%) |
| NGC4321 8900 Å | 489,907 | 461 | 53 | 179,111 (36.6%) |

The final column gives the fraction of accepted H II N2 measurements.
All H II index exclusions already occur in the current maps. O3N2
exclusions are below −1.1 and N2 exclusions above −0.2. Across all four
full maps, the equations and six checks reproduced the original values.
No index equalled an endpoint and the extra abundance cut rejected no
eligible measurement. The new selection changed zero spaxels.

### PP04 calibration ranges

**Approved in gas schema 0.16.** The two Pettini & Pagel (2004) diagnostics use the same
corrected indices as [M13](#m13-calibration-ranges). The equations
below match the current calculations. Z denotes 12 + log₁₀(O/H).

| Original 7000 / 8900 Å | HDU | Earlier index window | Approved index window | Implied Z range |
| --- | --- | --- | --- | --- |
| 191 / 224 | `O_H_O3N2_PP04` | O3N2 ≤ 1.9 | −1 < O3N2 < 1.9 | 8.122–9.050 |
| 192 / 225 | `O_H_N2_PP04` | −2.5 ≤ N2 ≤ −0.3 | −2.5 < N2 < −0.3 | 7.170–8.866 |

**O3N2.** The abstract highlights the upper bound. In [section 3, equation 3](https://arxiv.org/pdf/astro-ph/0401128#page=4)
the fit uses both limits and gives Z = 8.73 − 0.32 O3N2.
The earlier Z ceiling of 9.23 allowed O3N2 down to −1.5625.
The strict lower bound removes that extrapolation. The authors
note that four model-based measurements strongly influence the high-Z end.

**N2.** SIGMAnGO uses the [cubic fit in equation 2](https://arxiv.org/pdf/astro-ph/0401128#page=3),
Z = 9.37 + 2.03 N2 + 1.26 N2² + 0.32 N2³. Equation 1 is a separate
linear calibration. The cubic is increasing over the stated interval.
The earlier Z floor of 7.63 could reject valid low-N2 solutions.
For example, N2 = −2.4 gives Z = 7.33192. N2 loses sensitivity
near and above solar metallicity.

Both maps require finite positive corrected line fluxes, a strictly
in-range index and a finite result. Each header records the exclusive
index limits in `PP04MIN` and `PP04MAX`. Schema 0.16 omitted the earlier
abundance cut. Schema 0.17 adds the common final selection. Retain the
six checks internally and write NaN on rejection.
Earlier files and the original aperture recipe retain their selections.

| Reference file | O3N2 H II previously accepted | O3N2 additional H II exclusions | O3N2 H II retained | N2 H II retained |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 15,088 | 17 | 15,071 | 14,991 |
| IC3392 8900 Å | 14,843 | 18 | 14,825 | 14,750 |
| NGC4321 7000 Å | 488,139 | 461 | 487,678 | 472,866 |
| NGC4321 8900 Å | 489,754 | 597 | 489,157 | 474,832 |

These counts compare the approved selections in memory with the
original validity masks. All new O3N2 exclusions fall below −1.
No measured index equalled an endpoint. The N2 selection changed
zero spaxels across all four full maps.

### Shared abundance cut

**Approved in gas schema 0.17.** After each calibration's own tests,
require **7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23** for every resolved strong-line
abundance. Apply the cut independently to each map, in every region.
Write NaN for a rejected value and its paired uncertainty where present.
Keep index, input and root checks independent of this final selection.
The primary header and each abundance HDU record the inclusive bounds
in `SLZMIN` and `SLZMAX`. No extra image is needed.

| Diagnostic | Effective reporting limits |
| --- | --- |
| D16 | 7.76 ≤ Z ≤ 9.23 |
| PG16_SCAL | 7.63 ≤ Z ≤ 8.72 |
| N2S2_N06 | 7.63 ≤ Z ≤ 9.23 with the three positive finite lines |
| M13 and PP04 | Keep each strict index interval and require 7.63 ≤ Z ≤ 9.23. Only the low end of cubic N2_PP04 is further restricted. |
| Original C20 | All possible individual and weighted values already lie within 7.99–8.99. |
| Revised C20 | Solve over 7.6–8.9. Require 7.63 ≤ Z ≤ 8.9 for individual results and 7.63 ≤ P50 < 8.9 for a joint fit. Use accepted pairs for the weighted mean and single-method fallback. |

Here Z denotes 12 + log₁₀(O/H). Use the full calibration for C20
uncertainties, branch selection and Monte Carlo draws. Apply the cut
to the central estimate only. A missing combined result has count zero.
Earlier schemas, integrated recipes, direct-method and photoionisation
outputs keep their own selections.

Kewley, Nicholls & Sutherland (2019) show five model abundances from
7.63 to 9.23 in [Figure 7](https://arxiv.org/pdf/1910.09730#page=19).
[Table 1](https://arxiv.org/pdf/1910.09730#page=51) gives ionisation
parameter fits. [Table 2](https://arxiv.org/pdf/1910.09730#page=52)
gives separate validity intervals for their abundance fits, including
8.23–8.93 for O3N2 and 7.63–8.53 for [N II]/Hα. These limits describe
the corresponding models. SIGMAnGO uses the full grid span as a
conservative reporting choice. The narrower model-specific intervals
do not apply to the other calibrations.

The table counts additional H II spaxels rejected by a shared cut,
relative to those accepted by each method in schema 0.16. The last column counts
spaxels that would lose at least one of seven valid estimates. This
in-memory comparison covers the seven non-C20 methods. All additional
exclusions in the four files were above 9.23 and affected D16 or N06.

| Reference file | D16 lost / accepted | N2S2_N06 lost / accepted | Lost / valid in all seven |
| --- | ---: | ---: | ---: |
| IC3392 7000 Å | 0 / 15,088 | 26 / 15,031 | 26 / 14,934 |
| IC3392 8900 Å | 0 / 14,845 | 16 / 14,845 | 16 / 14,738 |
| NGC4321 7000 Å | 34 / 488,053 | 2,296 / 486,277 | 2,278 / 470,624 |
| NGC4321 8900 Å | 32 / 489,784 | 2,447 / 487,947 | 2,418 / 472,336 |

For the 2,278 affected NGC4321 spaxels with all seven estimates at
7000 Å, the medians are 9.237 for N2S2_N06, 9.027 for D16 and 8.608
for O3N2_M13. Only N2S2_N06 would be removed at those locations.
The different [abundance scales](https://arxiv.org/abs/0801.1849)
make this selection sensitive to the calibration. At the low end,
the PP04 example above would also fail the shared cut.

For comparisons, select spaxels where both reported methods are valid.
All 19 internal checks matched after applying the shared cut in memory
to these four reference maps. All seven original C20 abundance maps in
each file already satisfy the limits. The saved products are unchanged.

## Diagnostics

Apply the seven strong-line selections before writing the abundances.
Run the intermediate tests internally. Preserve the
method-specific diagnostics needed to distinguish solver failure,
missing uncertainty and measurements near a boundary. See
[diagnostic definitions](native-hdus.md#diagnostic-flags).

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 92 | 113 | `COMBINED_C20_NMETHOD` | Keep · approved | Show how many diagnostics contribute, especially single-method results. |
| 93 | 114 | `C20_O3N2_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 94 | 115 | `C20_O3S2_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 95 | 116 | `C20_RS32_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 96 | 117 | `C20_R3_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 97 | 118 | `C20_N2_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 98 | 119 | `C20_S2_NROOT` | Delete · approved | Recover the number of mathematical roots from corrected fluxes. |
| 99 | 120 | `NII_BPT_CENTRE` | Delete · approved | Recompute the central class from the corrected ratios. |
| 100 | 121 | `NII_BPT_LEFT` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 101 | 122 | `NII_BPT_RIGHT` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 102 | 123 | `NII_BPT_DOWN` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 103 | 124 | `NII_BPT_UP` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 104 | 125 | `NII_BPT_STABLE` | Delete · approved | Reconstruct the common class from the four offsets. |
| 105 | 126 | `SII_BPT_CENTRE` | Delete · approved | Recompute the central class from the corrected ratios. |
| 106 | 127 | `SII_BPT_LEFT` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 107 | 128 | `SII_BPT_RIGHT` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 108 | 129 | `SII_BPT_DOWN` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 109 | 130 | `SII_BPT_UP` | Delete · approved | Retain this offset internally for the BPT stability test. |
| 110 | 131 | `SII_BPT_STABLE` | Delete · approved | Reconstruct the common class from the four offsets. |
| 111 | 132 | `PG16_LOG_INF` | Delete · approved | Recompute the sign from the corrected PG16 inputs when debugging. |
| 112 | 133 | `NE_SII_SOLVER_FLAG` | Keep | Solver retries, invalid solutions and missing perturbations affect interpretation. |
| 113 | 134 | `TE_NII_SOLVER_FLAG` | Keep | Solver retries, invalid solutions and missing perturbations affect interpretation. |
| — | 135 | `O_PLUS_SOLVER_FLAG` | Keep | Solver retries, invalid solutions and missing perturbations affect interpretation. |
| — | 136 | `O_DPLUS_NII_OII7325_SOLVER_FLAG` | Keep | Solver retries, invalid solutions and missing perturbations affect interpretation. |
| 114 | 137 | `BPT_CASES` | Delete · approved | Derive from BALMER and the raw [N II] and [O III] comparison bits. |
| 115 | 138 | `NII_BPT_PAIR` | Delete · approved | Derive the joint H II or composite test from the four nitrogen offsets. |
| 116 | 139 | `PG16_UPPER` | Delete · approved | Rebuild the finite PG16 branch from corrected [N II] and Hβ. |
| 117 | 140 | `PG16_LOWER` | Delete · approved | Rebuild the finite PG16 branch from corrected [N II] and Hβ. |
| 118 | 141 | `O_H_D16_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 119 | 142 | `O_H_PG16_SCAL_VALID` | Delete · approved | Recover the internal check from the accepted map under its new name. |
| 120 | 143 | `N2S2_N06_INPUT_OK` | Delete · approved | Use corrected lines and method thresholds internally. |
| 121 | 144 | `O_H_N2S2_N06_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 122 | 145 | `O3N2_M13_IN_RANGE` | Delete · approved | Use corrected lines and method thresholds internally. |
| 123 | 146 | `O3N2_M13_INPUT_OK` | Delete · approved | Use corrected lines and method thresholds internally. |
| 124 | 147 | `O_H_O3N2_M13_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 125 | 148 | `N2_M13_IN_RANGE` | Delete · approved | Use corrected lines and method thresholds internally. |
| 126 | 149 | `N2_M13_INPUT_OK` | Delete · approved | Use corrected lines and method thresholds internally. |
| 127 | 150 | `O_H_N2_M13_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 128 | 151 | `O3N2_PP04_IN_RANGE` | Delete · approved | Use corrected lines and method thresholds internally. |
| 129 | 152 | `O3N2_PP04_INPUT_OK` | Delete · approved | Use corrected lines and method thresholds internally. |
| 130 | 153 | `O_H_O3N2_PP04_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 131 | 154 | `N2_PP04_IN_RANGE` | Delete · approved | Use corrected lines and method thresholds internally. |
| 132 | 155 | `N2_PP04_INPUT_OK` | Delete · approved | Use corrected lines and method thresholds internally. |
| 133 | 156 | `O_H_N2_PP04_VALID` | Delete · approved | Write NaN on rejection and recover validity from the accepted map. |
| 134 | 157 | `C20_O3N2_INPUT_OK` | Delete · approved | Recover the input checks from corrected fluxes and errors. |
| 135 | 158 | `O_H_O3N2_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 136 | 159 | `C20_O3S2_RS32_INPUT_OK` | Delete · approved | Recover the input checks from corrected fluxes and errors. |
| 137 | 160 | `O_H_O3S2_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 138 | 161 | `O_H_RS32_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 139 | 162 | `C20_R3_INPUT_OK` | Delete · approved | Recover the input checks from corrected fluxes and errors. |
| 140 | 163 | `O_H_R3_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 141 | 164 | `C20_N2_INPUT_OK` | Delete · approved | Recover the input checks from corrected fluxes and errors. |
| 142 | 165 | `O_H_N2_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 143 | 166 | `C20_S2_INPUT_OK` | Delete · approved | Recover the input checks from corrected fluxes and errors. |
| 144 | 167 | `O_H_S2_C20_VALID` | Delete · approved | Recover the original method selection from the inputs. |
| 145 | 168 | `O_H_COMBINED_C20_VALID` | Delete · approved | Use finite O_H_COMBINED_C20. |
| 146 | 169 | `SII_DENSITY_VALID` | Keep | Raw doublet detection is distinct from finite density. |
| 147 | 170 | `NE_SII_FILLED` | Keep | Separate filled or saturated densities from measured values. |
| 148 | 171 | `NE_SII_FLOOR` | Keep | Separate filled or saturated densities from measured values. |
| 149 | 172 | `NE_SII_EXACT_FAILED` | Keep | An attempted exact inversion may retain an interpolated value. |
| 150 | 173 | `NE_SII_ERR_FALLBACK` | Keep | Identify replaced or missing terms even for a finite density error. |
| 151 | 174 | `NE_SII_ERR_MISSING` | Keep | Identify replaced or missing terms even for a finite density error. |
| 152 | 175 | `NII6548_6583_DETECTED` | Keep | Detection of a sum differs from detection of each component. |
| 153 | 176 | `COMMON_TE` | Delete | Rebuild from Balmer and [S II] detections plus finite density. |
| 154 | 177 | `NII_K25_IN_RANGE` | Delete | Use 8000–13000 K inclusive on TE_NII. Keep final K25 eligibility. |
| — | 178 | `OII7325_DETECTED` | Keep | These sums have their own uncertainty and detection tests. |
| — | 179 | `OIII4959_5007_DETECTED` | Keep | These sums have their own uncertainty and detection tests. |
| 155 | 180 | `NII_TE_VALID` | Keep | Keep temperature eligibility independent of solver success. |
| 156 | 181 | `PYQZ_EXCEPTION` | Keep | A raised exception differs from a missing or off-grid result. |

## Reddening and corrected fluxes

### Balmer decrement pair

**Approved in gas schema 0.18.** Retain both images in magnitudes.
Rename `GAS_E_BV_BD` to `GAS_E_BV` and `GAS_E_BV_BD_ERR` to
`GAS_E_BV_ERR`. The reader translates earlier files on import.
Keep the pair [first among measurements](#measurement-order), before
the corrected lines and all metallicity maps.
When `BALMER` passes, use the Calzetti law with the observed Hα/Hβ
ratio floored at 2.86. A zero excess can still carry a finite propagated
uncertainty. In IC3392 at 7000 Å, all 2,010 such zeroes among 23,659
Balmer detections have finite uncertainty. When `BALMER` fails inside
the footprint, new products use `EBVND = 0.0` and a NaN uncertainty.
This fallback postdates the saved reference products.

### Corrected lines

**Approved in gas schema 0.19.** Keep `<LINE>_FLUX_CORR` immediately
followed by `<LINE>_FLUX_ERR_CORR` for each covered line in wavelength
order after the reddening pair. Preserve the names, units and measured
Hα before the SFR-only substitution. The line flag records the detection
decision separately. The reader accepts the separate blocks in 0.18.
All 303 stored arrays in the two synthetic 0.19 files matched 0.18
byte for byte by name.

The 8900 Å reference adds four red [O II] transitions. Their 20 masks
and eight corrected flux and error maps account for 28 of the 41 extra
positions. The oxygen pathway adds five diagnostics and eight measurements.
Neither file covers [S III] 9069. The [longer wavelength fields](plasma-model-review.md#longer-wavelengths)
remain outside these counts pending a complete layout and end-to-end test.

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 157 | 182 | `GAS_E_BV` | Keep · approved | First measurement. Use BALMER and EBVND to interpret a zero. |
| 158 | 183 | `GAS_E_BV_ERR` | Keep · approved | Follow the colour excess with its uncertainty. An assumed zero has NaN error. |
| 159 | 184 | `HB4861_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 160 | 185 | `OIII4958_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 161 | 186 | `OIII5006_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 162 | 187 | `NII5754_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 163 | 188 | `OI6300_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 164 | 189 | `SIII6312_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 165 | 190 | `OI6363_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 166 | 191 | `NII6548_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 167 | 192 | `HA6562_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 168 | 193 | `NII6583_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 169 | 194 | `SII6716_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 170 | 195 | `SII6730_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| — | 196 | `OII7318_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| — | 197 | `OII7319_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| — | 198 | `OII7329_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| — | 199 | `OII7330_FLUX_CORR` | Keep · approved | Store the corrected line before any SFR-only Hα substitution. |
| 171 | 200 | `HB4861_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 172 | 201 | `OIII4958_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 173 | 202 | `OIII5006_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 174 | 203 | `NII5754_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 175 | 204 | `OI6300_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 176 | 205 | `SIII6312_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 177 | 206 | `OI6363_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 178 | 207 | `NII6548_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 179 | 208 | `HA6562_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 180 | 209 | `NII6583_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 181 | 210 | `SII6716_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| 182 | 211 | `SII6730_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| — | 212 | `OII7318_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| — | 213 | `OII7319_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| — | 214 | `OII7329_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |
| — | 215 | `OII7330_FLUX_ERR_CORR` | Keep · approved | Place this error beside its corrected line. |

### Corrected flux uncertainties

**Approved in gas schema 0.20.** The [resolved calculation](../src/sigmango/nebular/extinction.py)
propagates the two raw Balmer measurements together for positive colour
excess. Hα and Hβ themselves determine the reddening. For a detected
decrement above 2.86, increasing observed Hα raises the correction.
Increasing observed Hβ lowers it. Omitting these cross terms understates
the Hα uncertainty and overstates the Hβ uncertainty.

Let $f_i$ and $F_i$ denote the observed and corrected fluxes, and let
$q_i=k_i/(k_\beta-k_\alpha)$. When $f_\alpha/f_\beta>2.86$ and
`BALMER` passes, $F_i=f_i[(f_\alpha/f_\beta)/2.86]^{q_i}$. Since
$q_\beta=1+q_\alpha$, the corrected ratio is fixed at 2.86. The two
corrected fluxes are perfectly correlated on this branch. With independent
raw fit errors, [first-order propagation](https://www.nist.gov/pml/nist-technical-note-1297/nist-tn-1297-appendix-law-propagation-uncertainty)
gives the same fractional error for both.

$$
\frac{\sigma(F_\alpha)}{F_\alpha}
=\frac{\sigma(F_\beta)}{F_\beta}
=\sqrt{q_\beta^2\left(\frac{\sigma(f_\alpha)}{f_\alpha}\right)^2
+q_\alpha^2\left(\frac{\sigma(f_\beta)}{f_\beta}\right)^2}.
$$

The table gives median fractional errors over spaxels with `BALMER = 1`
and positive colour excess. The 0.20 column uses the original
nGIST fluxes and fit errors averaged on the spatial bin grid. Spaxels
in a common bin can share a fit.

| Galaxy | Band (Å) | Spaxels | Earlier Hα | Earlier Hβ | 0.20 for both |
| --- | ---: | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 21,649 | 9.03% | 12.91% | 9.20% |
| IC3392 | 8900 | 21,206 | 9.55% | 13.63% | 9.73% |
| NGC4321 | 7000 | 805,352 | 8.03% | 11.44% | 8.22% |
| NGC4321 | 8900 | 810,239 | 7.81% | 11.13% | 7.98% |

The earlier calculation reproduced the saved reddening, Hα, Hβ and
[O III] 5006 maps and errors on this selection. Centred finite differences
of the corrected fluxes agreed with the 0.20 Balmer errors and the
current [O III] error away from selection boundaries. Individual metal-line
errors retain their current form under the independent raw error assumption.
Line ratios require the shared correction terms, as in the
[revised C20 calculation](curti20.md#shared-reddening-uncertainty).

The two error HDUs document this rule. Flux values, reddening images
and raw detection tests are unchanged. The [BPT stability tests](../src/sigmango/regions.py)
still combine the individual corrected errors in quadrature. Holding
that calculation fixed, I reproduced the saved classifications for
Balmer detections and then substituted the new Hα and Hβ errors.
The following spaxels changed class or mask membership. The central
ratios and the `HII` selection were unchanged in all four comparisons.

| Galaxy | Band (Å) | NII_BPT changes | SII_BPT changes | HII+COMP losses | HII+COMP gains |
| --- | ---: | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 35 | 0 | 18 | 0 |
| IC3392 | 8900 | 25 | 63 | 14 | 0 |
| NGC4321 | 7000 | 1,681 | 411 | 566 | 0 |
| NGC4321 | 8900 | 1,119 | 905 | 644 | 0 |

These are in-memory checks of the error change alone. The integrated
recipe is unchanged, although a new regional mask can select different
spaxels for summation. Catalogue reconstruction uses the error rule of
the source product. In synthetic files the new inputs also affected
the original C20 weighting, some NebulaBayes results and some oxygen
errors at 8900 Å. Review covariance in derived line ratios separately.

### Detections at zero reddening

**Approved in gas schema 0.21.** Both Balmer lines pass the detection tests, but their measured
ratio is at or below 2.86. Keep the observed fluxes and the existing
`GAS_E_BV_ERR`. The earlier flux error included the full linear reddening
term even where the correction stays at zero under small perturbations.
Using raw fit errors alone describes the locally flat part of the
correction. It misses realisations that cross the floor.

With independent raw fit errors the signed distance below the threshold
in standard deviations is

$$
z=\frac{2.86 f_\beta-f_\alpha}
{\sqrt{\sigma(f_\alpha)^2+2.86^2\sigma(f_\beta)^2}}.
$$

| Galaxy | Band (Å) | Detected with zero excess | Within 1σ of 2.86 | More than 3σ below |
| --- | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 2,010 | 659 | 516 |
| IC3392 | 8900 | 1,886 | 446 | 726 |
| NGC4321 | 7000 | 17,714 | 8,169 | 3,110 |
| NGC4321 | 8900 | 18,851 | 9,206 | 2,618 |

**Calculation for the two Balmer errors.** Hold the detection decision
fixed. Draw independent raw Hα and Hβ fluxes with Gaussian fit errors
and apply the 2.86 floor in each realisation. This follows the
[Monte Carlo approach to nonlinear propagation](https://www.bipm.org/documents/20126/2071204/JCGM_101_2008_E.pdf/325dcaad-c15a-407c-1105-8b7f322d651c#page=7).
Keep the nominal corrected flux $F_0$ and use the larger excursion
$\max(F_0-P_{16},P_{84}-F_0)$ in the single error image. This symmetric
summary can hide skew and does not measure the probability of physical
dust. No extra reddening term enters the draws.

The [resolved routine](../src/sigmango/nebular/extinction.py) uses
32,768 standard normal pairs from NumPy's `default_rng(741)` with shape
`(2, 32768)`. The primary header records `BDNMC` and `BDSEED`.
Reuse the standardised draws for each distinct fit and scale them by
its measured errors. Exclude a draw from both lines if either sampled
flux is nonpositive. Repeated spaxels in a bin receive the same result.

The table gives median fractional errors for IC3392 at 7000 Å.
Each entry gives Hα followed by Hβ. All draws in this example were
positive. The threshold distances only describe the sample.

| Selection | Spaxels | 0.20 (%) | Raw fit only (%) | 0.21 Monte Carlo (%) |
| --- | ---: | ---: | ---: | ---: |
| All detected zeroes | 2,010 | 29.45 / 41.39 | 3.56 / 10.44 | 5.08 / 12.02 |
| Within 1σ | 659 | 31.05 / 44.12 | 3.12 / 11.34 | 17.09 / 20.47 |
| More than 3σ below | 516 | 20.78 / 29.14 | 3.56 / 6.97 | 3.56 / 6.96 |

A repeat with 65,536 draws and seed 1222026 changed these Monte Carlo
medians by at most 0.25 percentage points.

This change preserves individual metal-line errors, the positive
reddening rule, Balmer non-detections and the summed-spectrum recipe.
On the four sets of detected Balmer measurements, the change from
0.20 to 0.21 left `HII` unchanged. The net gains in `HII+COMP` were
60 and 67 spaxels for IC3392, and 980 and 872 for NGC4321, in 7000 Å
and 8900 Å order. These counts use the existing BPT error calculation.

### BPT ratio uncertainties

**Approved in gas schema 0.22 for positive reddening.** The
[two diagrams](../src/sigmango/regions.py) use three
logarithmic ratios. Both share [O III] 5006/Hβ on the vertical axis.
The horizontal axes are [N II] 6583/Hα and ([S II] 6716 + 6730)/Hα.
Schema 0.21 treats the corrected flux errors as independent, including
the two sulphur lines. This loses the cancellation of common reddening
between nearby wavelengths discussed by
[Belfiore et al. (2016)](https://arxiv.org/pdf/1605.07189#page=4).

Keep the corrected ratios, the four axis offsets in each diagram and
both region definitions. [Propagate each ratio](../src/sigmango/nebular/bpt.py)
directly from independent raw fits, as for [C20](curti20.md#shared-reddening-uncertainty).
For a sum of corrected numerator fluxes $F_j$ over Balmer denominator
$F_d$, write $w_j=F_j/\sum_i F_i$, $u_i=\sigma(f_i)/f_i$ for raw
measurements and $q=(\sum_j w_j k_j-k_d)/(k_\beta-k_\alpha)$.
For a single numerator, its weight is one. The signed responses of the
two raw Balmer measurements include the direct denominator.

$$
\sigma^2\!\left(\log_{10}\frac{\sum_j F_j}{F_d}\right)
=\frac{\sum_j w_j^2 u_j^2
+(q-\mathbf{1}_{d=\alpha})^2 u_\alpha^2
+(-q-\mathbf{1}_{d=\beta})^2 u_\beta^2}{(\ln 10)^2}.
$$

The [N II] coefficient is −0.01057. For [O III] it is −0.10489.
The sulphur coefficient ranges from −0.08273 to −0.07599 for positive
components. Test the two axes separately. A stable classification
requires all four offsets to agree with the centre.

**In-memory comparison.** Each row uses spaxels with positive reddening
and six detected raw lines to compare all three ratios on the same
sample. This restriction applies only to the comparison. Each pair
gives the median error in dex for 0.21 and 0.22. The final two
columns give the number moving from code 0 to a stable class.

| Galaxy | Band (Å) | Spaxels | [N II]/Hα | [S II]/Hα | [O III]/Hβ | NII_BPT | SII_BPT |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 17,687 | 0.0502 → 0.0075 | 0.0450 → 0.0123 | 0.0801 → 0.0489 | 3,490 | 1,280 |
| IC3392 | 8900 | 17,131 | 0.0523 → 0.0077 | 0.0466 → 0.0128 | 0.0829 → 0.0503 | 3,567 | 1,289 |
| NGC4321 | 7000 | 528,382 | 0.0389 → 0.0056 | 0.0346 → 0.0088 | 0.0558 → 0.0305 | 98,566 | 51,078 |
| NGC4321 | 8900 | 528,326 | 0.0379 → 0.0055 | 0.0338 → 0.0087 | 0.0544 → 0.0302 | 99,585 | 46,900 |

The revised errors added 794, 853, 24,168 and 23,408 spaxels to
`HII+COMP`, respectively. The `HII` mask and all central ratios stayed
fixed in these samples. Numerical derivatives of the corrected ratios
agreed with the calculation for distinct fits with E(B−V) > 0.0001 mag.

**Reader check.** At positive reddening the reddening error gives
$V=u_\alpha^2+u_\beta^2$ after multiplying its variance by
$[(k_\beta-k_\alpha)\ln(10)/2.5]^2$. The shared corrected fractional
variance gives $W=q_\beta^2u_\alpha^2+q_\alpha^2u_\beta^2$ using
the individual line coefficients above. Solve the two equations for
the raw Balmer variances. Subtract the known dust variance from each
metal line's corrected variance to recover its fit contribution.
In all four sets of Balmer detections, including weak metal lines,
reconstruction from the native float64 measurements agreed with
propagation from the raw fits to within $2\times10^{-15}$ dex for
finite errors. All 14 intermediate diagnostics, final classes and
region masks agreed exactly between the two calculations. Relative
to 0.21, `HII` stayed fixed and `HII+COMP` changed at 1,682, 1,650,
44,139 and 44,094 spaxels, respectively. Earlier files retain their
original offsets. There are no new HDUs.

### BPT ratios at zero reddening

**Option B implemented in gas schema 0.23.** Select `GAS_E_BV = 0` with detections of both
Balmer lines. Exclude assumed zeroes and unusable fits. For these detections
the measured decrement is at or below 2.86. The measured log ratios
therefore equal the observed log ratios. An upward fluctuation in
Hα/Hβ can still give a positive correction. Schema 0.22 combined
individual corrected errors in quadrature here.

**A.** Propagate the raw fit errors to first order, holding E(B−V) at
zero. This ignores draws that cross the floor.

**B (adopted).** Reuse the [paired Balmer draws](#detections-at-zero-reddening)
and sample independent Gaussian errors for the other raw lines.
Keep each measured detection decision fixed. Reject nonpositive draws
for the lines needed by that ratio. Recalculate the shared decrement
and apply its floor once per draw. Correct each sulphur component before
adding them. For each log ratio $r$, keep the measured centre and use
$\max(r-P_{16},P_{84}-r)$ in dex for the two offsets along its axis.

For IC3392 at 7000 Å, 2,010 spaxels had detected Balmer lines and zero
reddening. The table gives median errors in dex for each eligible
diagram. Spaxels can share the same fitted fluxes.

| Ratio | Diagram | Spaxels | Distinct fits | 0.22 | A | B |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| [N II]/Hα | [N II] | 1,287 | 56 | 0.1310 | 0.0188 | 0.0188 |
| [S II]/Hα | [S II] | 277 | 15 | 0.0920 | 0.0226 | 0.0234 |
| [O III]/Hβ | [N II] | 1,287 | 56 | 0.1858 | 0.0622 | 0.0619 |
| [O III]/Hβ | [S II] | 277 | 15 | 0.1601 | 0.0573 | 0.0594 |

The trial used 32,768 draws with seed 741 in the order Hα, Hβ,
[N II], [O III], [S II] 6716, [S II] 6730. Counts below are per
diagram in [N II] / [S II] order. Every change from 0.22 to B was
from code 0 to a stable class. The repeat used 65,536 draws with
seed 1222026. A few classifications near a boundary varied with sampling.

| Galaxy | Band (Å) | Eligible | 0.22 to B | A and B differ | B and repeat differ |
| --- | ---: | ---: | ---: | ---: | ---: |
| IC3392 | 7000 | 1,287 / 277 | 659 / 70 | 0 / 0 | 0 / 0 |
| IC3392 | 8900 | 1,175 / 303 | 479 / 90 | 27 / 0 | 0 / 0 |
| NGC4321 | 7000 | 6,838 / 4,370 | 2,392 / 1,287 | 0 / 0 | 0 / 0 |
| NGC4321 | 8900 | 7,570 / 4,823 | 2,723 / 1,780 | 26 / 0 | 26 / 5 |

[The numerical calculation](../src/sigmango/nebular/bpt.py) uses B
for each available ratio, even if the other axis is incomplete. In
the four zero-reddening samples above, `HII` stayed fixed while
`HII+COMP` gained 92, 93, 1,139 and 1,563 spaxels, respectively.
The region definitions are unchanged. The [manifest](#exact-bpt-reconstruction)
preserves the three sets of offsets.

### Incomplete BPT detections

**Approved.** Assess each diagram independently. Require Hα, Hβ and
[O III] for both. The nitrogen diagram also needs [N II], and the
sulphur diagram needs both [S II] lines. Keep the signed class code
−1 for a failed required line or an invalid coordinate or uncertainty.
Use NaN for the unavailable numerical ratio and its error in a
detection-selected view. Keep code 0 for measured, unstable cases and
1–3 for stable classes. Preserve usable measurements and the other
diagram. The [new calculation](../src/sigmango/regions.py) uses
`DETECTED` for the reported axes and standalone diagrams. This excludes
zero fit errors that can pass the older `GOOD` comparisons. Keep those
comparisons for the internal region definitions.

Keep the internal geometry for both region schemes. A weak line can
still enter their comparison cases. In IC3392 at 7000 Å, 1,010 of
the 1,287 eligible nitrogen spaxels at zero reddening lacked a complete
sulphur diagram. Across all Balmer detections at 7000 Å, requiring six
detected lines would remove 1,550 of 15,088 `HII` spaxels in IC3392
and 157,832 of 488,183 in NGC4321. Retain the existing internal
offset for a weak axis without a measured Monte Carlo error. This
offset is never reported as a detected measurement.

### Exact BPT reconstruction

**Option A implemented in gas schema 0.23.** Keep the four BPT images.
At positive reddening the reader
can [recover the raw variances](#bpt-ratio-uncertainties). At the
floor the measured fluxes are unchanged, but `GAS_E_BV_ERR` constrains
only the sum of the two squared fractional Balmer errors. The two
corrected errors are maximum excursions from clipped draws. They
do not obey the common fractional error equation used above. The
draw count and seed alone cannot supply the raw errors.

For example, in a detected IC3392 fit at 7000 Å, Hα/Hβ = 2.85355.
The raw Hα and Hβ errors were 2.635 and 3.072 in native flux units.
The corrected errors were 27.572 and 9.583. Using all raw fit errors
gives 0.01448 dex for log₁₀([N II]/Hα). Feeding the corrected errors
back into the same draws instead gives 0.13145 dex.

The [manifest entry](../src/sigmango/io/bpt_errors.py) is
`products.gas.metadata.bpt_floor_errors_dex`. It holds three lists
of finite float64 errors in dex, one per axis. Start with both Balmer
lines detected and zero measured colour excess. Within that set,
read the `nii`, `sii` and `oiii` lists in row-major order for their
own detected numerators. Require both sulphur lines for `sii`. A
missing measurement consumes no entry. Keep an empty list for an
axis with no eligible pixels. Assumed zeroes consume no entries.

Keep the manifest with its FITS product. The [reader](../src/sigmango/io/fresh.py)
checks `METASHA`, the keys, the lengths and the numerical values. It
reconstructs the ratios from the corrected measurements. Access each
measured log ratio and uncertainty with `gas.bpt_ratios()`. Missing
measurements give NaN. Reopening requires no new draws or HDUs.
Earlier products retain their original error and classification rules.

| Sample | Detected zeroes | Spaxels with ≥1 ratio | JSON trial (bytes) | FITS table (bytes) |
| --- | ---: | ---: | ---: | ---: |
| IC3392 7000 Å | 2,010 | 1,889 | 117,218 | 63,360 |
| IC3392 8900 Å | 1,886 | 1,782 | 112,893 | 60,480 |
| NGC4321 7000 Å | 17,714 | 17,714 | 1,097,850 | 570,240 |
| NGC4321 8900 Å | 18,851 | 18,851 | 1,185,642 | 607,680 |

The JSON size includes a minimal indented manifest wrapper. The
table size includes FITS padding and excludes the primary. Both
round trips recovered every numerical error and missing position.
Using the recovered errors and decoded line flags reproduced the
14 diagnostics, both classifications and region selections exactly.
The binary table was a comparison trial only. With the implemented
manifest code, all 74,770 available errors over 40,461 detected
zeroes agreed exactly in memory. Synthetic native tests covered
empty lists, missing lines, tampered metadata, reconstruction without
sampling and a classification that changes from 0 to 1. The two
reference-coverage fixtures retained 140 and 165 HDUs.

## Star formation and strong lines

**Open.** Review `L_HA`, `SFR_HA`, `SIGMA_SFR` and `LOG_SIGMA_SFR`
together. The table below preserves the original four-image proposal.
At the reference coverage, schema 0.23 stores them at 72, 73, 138,
74 for 7000 Å and 89, 90, 163, 91 for 8900 Å, respectively.

The [SFR calculation](../src/sigmango/nebular/sfr.py) uses
`HA_SFR_INPUT`, including [substitutions](#earlier-fields) outside
`BALMER`. As a result, `L_HA` can be a proxy. In the IC3392 7000 Å
reference, 30,122 substituted spaxels take the Hα floor of 20.
The SFR-only substitution must never change the Hα map used for line ratios.

One option is to keep `SFR_HA` and `SIGMA_SFR` adjacent and recover the
other two through the reader. Recomputing `L_HA` from `HA_SFR_INPUT`
and distance, and taking log₁₀ of `SIGMA_SFR`, reproduced both images
exactly in the four saved files. Dividing `SFR_HA` by its conversion
factor introduced small floating-point differences. Decide the four
value images before reviewing the [proposed errors](#proposed-additions).

Apply the [shared abundance cut](#shared-abundance-cut) after each
of the calibration checks listed below. See
[gas measurements](native-hdus.md#gas-measurements).

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 183 | 216 | `L_HA` | Keep | Use the same internal Hα input as for SFR. |
| 184 | 217 | `SFR_HA` | Keep | Retain the per-spaxel SFR and identify proxy values. |
| 185 | 218 | `LOG_SIGMA_SFR` | Keep | Provide log surface density for direct viewing. |
| 186 | 219 | `O_H_D16` | Keep · approved | Write NaN wherever this method fails its selection. |
| 187 | 220 | `O_H_PG16_SCAL` | Keep · approved | Use the S calibration name only. The calibration interval is 7.12–8.72 inclusive. |
| 188 | 221 | `O_H_N2S2_N06` | Keep · approved | Require the three lines in the ratio. The calibration interval is 7.05 < 12 + log₁₀(O/H) < 9.25. |
| 189 | 222 | `O_H_O3N2_M13` | Keep · approved | Require −1.1 < O3N2 < 1.7. |
| 190 | 223 | `O_H_N2_M13` | Keep · approved | Require −1.6 < N2 < −0.2. Sensitivity decreases near −0.4. |
| 191 | 224 | `O_H_O3N2_PP04` | Keep · approved | Require −1 < O3N2 < 1.9. |
| 192 | 225 | `O_H_N2_PP04` | Keep · approved | Require −2.5 < N2 < −0.3. Use the cubic calibration. |
| 193 | 226 | `O_H_O3N2_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 194 | 227 | `O_H_O3S2_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 195 | 228 | `O_H_RS32_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 196 | 229 | `O_H_R3_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 197 | 230 | `O_H_N2_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 198 | 231 | `O_H_S2_C20` | Keep · approved | The individual C20 abundances show which diagnostics disagree. |
| 199 | 232 | `O_H_O3N2_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 200 | 233 | `O_H_O3S2_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 201 | 234 | `O_H_RS32_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 202 | 235 | `O_H_R3_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 203 | 236 | `O_H_N2_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 204 | 237 | `O_H_S2_C20_ERR` | Keep · approved | One symmetric error with the maximum excursion and calibration scatter in quadrature. |
| 205 | 238 | `O_H_COMBINED_C20` | Keep · approved | Keep the combined estimate and error beside the contributor count. |
| 206 | 239 | `O_H_COMBINED_C20_ERR` | Keep · approved | Keep the combined estimate and error beside the contributor count. |

## Photoionisation

pyqz and NebulaBayes use corrected inputs. JY22 uses raw inputs.
Keep confidence limits, model flags and continuous fit statistics
distinct. Any removal proposed here needs a [model review](plasma-model-review.md#photoionisation-models).

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 207 | 240 | `O_H_PYQZ` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 208 | 241 | `O_H_PYQZ_ERR` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 209 | 242 | `LOG_Q_PYQZ` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 210 | 243 | `LOG_Q_PYQZ_ERR` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 211 | 244 | `LOG_U_PYQZ` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 212 | 245 | `LOG_U_PYQZ_ERR` | Keep | Keep pyqz estimates and paired errors together for model comparison. |
| 213 | 246 | `PYQZ_RS_OFFGRID` | Keep | The off-grid fraction quantifies grid support beyond a binary flag. |
| 214 | 247 | `O_H_NEBULABAYES` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 215 | 248 | `O_H_NEBULABAYES_CI68_LOW` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 216 | 249 | `O_H_NEBULABAYES_CI68_HIGH` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 217 | 250 | `O_H_NEBULABAYES_MODE` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 218 | 251 | `LOG_U_NEBULABAYES` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 219 | 252 | `LOG_U_NEBULABAYES_CI68_LOW` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 220 | 253 | `LOG_U_NEBULABAYES_CI68_HIGH` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 221 | 254 | `LOG_U_NEBULABAYES_MODE` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 222 | 255 | `LOG_PK_NEBULABAYES` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 223 | 256 | `LOG_PK_NEBULABAYES_CI68_LOW` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 224 | 257 | `LOG_PK_NEBULABAYES_CI68_HIGH` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 225 | 258 | `LOG_PK_NEBULABAYES_MODE` | Keep | Group each posterior mean, 68% limits and mode. Preserve open limits. |
| 226 | 259 | `NB_CHI2_RED` | Keep | Goodness of fit is independent of interval coverage. |
| 227 | 260 | `NB_NLOCALMAX` | Keep | Retain evidence for multimodal marginal posteriors. |
| 228 | 261 | `O_H_JY22` | Keep | Group the gas-phase estimate and its 16th and 84th percentiles. |
| 229 | 262 | `O_H_JY22_16` | Keep | Group the gas-phase estimate and its 16th and 84th percentiles. |
| 230 | 263 | `O_H_JY22_84` | Keep | Group the gas-phase estimate and its 16th and 84th percentiles. |
| 231 | 264 | `O_H_JY22_PREDEP` | Delete | Recover the pre-depletion result by adding JY22OFF in dex. Check rounding. |
| 232 | 265 | `O_H_JY22_PREDEP_16` | Delete | Recover the pre-depletion result by adding JY22OFF in dex. Check rounding. |
| 233 | 266 | `O_H_JY22_PREDEP_84` | Delete | Recover the pre-depletion result by adding JY22OFF in dex. Check rounding. |
| 234 | 267 | `LOG_U_JY22` | Keep | Group the ionisation parameter with its percentile bounds. |
| 235 | 268 | `LOG_U_JY22_16` | Keep | Group the ionisation parameter with its percentile bounds. |
| 236 | 269 | `LOG_U_JY22_84` | Keep | Group the ionisation parameter with its percentile bounds. |
| 237 | 270 | `JY22_CHI2_MIN` | Keep | Retain the continuous fit statistic alongside the flag. |
| 238 | 271 | `JY22_RESID_N2` | Keep | The signed residuals identify the ratios driving a poor fit. |
| 239 | 272 | `JY22_RESID_S2` | Keep | The signed residuals identify the ratios driving a poor fit. |
| 240 | 273 | `JY22_RESID_R3` | Keep | The signed residuals identify the ratios driving a poor fit. |
| 241 | 274 | `JY22_RESID_NORM` | Delete | Recover the Euclidean norm from the three signed residuals. |

## Plasma

Inspect detection, solver success and error coverage separately.
Density values of 20 cm⁻³ can arise from a physical limit, a lookup
boundary or a substituted value. See [plasma diagnostics](plasma-model-review.md#plasma-diagnostics).

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 242 | 275 | `NE_SII` | Keep | Retain the [S II] density supplied to the temperature solver. |
| 243 | 276 | `NE_SII_ALL` | Keep | Label this filled map explicitly and retain NE_SII_FILLED. |
| 244 | 277 | `NE_SII_ERR` | Keep | Pair with NE_SII and inspect missing and fallback error terms. |
| 245 | 278 | `TE_NII` | Keep | Pair [N II] temperature and error with detection and solver flags. |
| — | 279 | `TE_OIII_NII_CHAIN` | Keep | Label the [O III] temperature as inferred from [N II]. |
| 246 | 280 | `TE_NII_ERR` | Keep | Pair [N II] temperature and error with detection and solver flags. |
| — | 281 | `TE_OIII_NII_CHAIN_ERR` | Keep | Label the [O III] temperature as inferred from [N II]. |
| — | 282 | `O_PLUS_NII_OII7325` | Keep | Keep the ionic abundance and its uncertainty for diagnosing the sum. |
| — | 283 | `O_PLUS_NII_OII7325_ERR` | Keep | Keep the ionic abundance and its uncertainty for diagnosing the sum. |
| — | 284 | `O_DPLUS_NII_OII7325` | Keep | Keep the ionic abundance and its uncertainty for diagnosing the sum. |
| — | 285 | `O_DPLUS_NII_OII7325_ERR` | Keep | Keep the ionic abundance and its uncertainty for diagnosing the sum. |
| — | 286 | `O_H_NII_OII7325` | Keep | Pair each abundance with its own uncertainty and selection. |
| 247 | 287 | `O_H_NII_K25` | Keep | Pair each abundance with its own uncertainty and selection. |
| — | 288 | `O_H_NII_OII7325_ERR` | Keep | Pair each abundance with its own uncertainty and selection. |
| 248 | 289 | `O_H_NII_K25_ERR` | Keep | Pair each abundance with its own uncertainty and selection. |

## Remaining SFR and C20 fields

For [C20](../src/sigmango/metallicity/curti20.py), use inverse variance
only for a finite abundance and a positive finite error. Other estimates
receive zero weight. Normalise by the sum, with all fractions zero when
no method contributes. Use the first largest weight in the order O3N2,
O3S2, RS32, R3, N2, S2 and return −1 when none contributes. Preserve
all contributors to the combined estimate.

| 7000 | 8900 | Current HDU | Proposal | Reason or replacement |
| ---: | ---: | --- | --- | --- |
| 249 | 290 | `SIGMA_SFR` | Keep | Keep the linear surface density beside its logarithmic form. |
| 250 | 291 | `HA_SFR_INPUT` | Delete · approved | Retain the input internally. Document the Hα floor and the resolved attenuation assumption. |
| 251 | 292 | `C20_O3N2_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 252 | 293 | `C20_O3S2_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 253 | 294 | `C20_RS32_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 254 | 295 | `C20_R3_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 255 | 296 | `C20_N2_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 256 | 297 | `C20_S2_WEIGHT` | Delete · approved | Reconstruct the fraction from finite abundance and positive finite error. |
| 257 | 298 | `COMBINED_C20_FORMAL_ERR` | Delete · approved | Reconstruct the inverse-variance term from the contributing errors. |
| 258 | 299 | `COMBINED_C20_SCATTER` | Keep · approved | Rename to `COMBINED_C20_WEIGHTED_SCATTER` in the next schema. |

## Proposed additions

The approved `SFR_UPPER` mask has been stored since schema 0.5. The line flags
replace current images. The uncertainty maps are new
calculations. Keep the latter conditional on an agreed estimator and
validation of the propagation.

| New HDU | Coverage | Intended meaning |
| --- | --- | --- |
| `SFR_UPPER` | Both | Approved. Treat every finite Hα SFR outside `HII` as an upper limit, including unclassified spaxels. |
| `HB4861_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OIII4958_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OIII5006_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `NII5754_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OI6300_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `SIII6312_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OI6363_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `NII6548_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `HA6562_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `NII6583_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `SII6716_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `SII6730_FLAG` | Both | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OII7318_FLAG` | 8900 | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OII7319_FLAG` | 8900 | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OII7329_FLAG` | 8900 | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `OII7330_FLAG` | 8900 | Approved. 1 detected, 0 usable non-detection, NaN missing or invalid. |
| `O_H_COMBINED_C20_WEIGHTED` | Both | Approved. Preserve the weighted mean alongside the joint estimate. |
| `O_H_COMBINED_C20_WEIGHTED_ERR` | Both | Approved. Weighted total error in dex. |
| `COMBINED_C20_WEIGHTED_NMETHOD` | Both | Approved. Weighted contributor count. |
| `L_HA_ERR` | Both | Formal uncertainty in Hα luminosity [erg s⁻¹] |
| `SFR_HA_ERR` | Both | Formal uncertainty in Hα SFR [M☉ yr⁻¹] |
| `SIGMA_SFR_ERR` | Both | Formal SFR surface density uncertainty [M☉ yr⁻¹ kpc⁻²] |
| `LOG_SIGMA_SFR_ERR` | Both | Formal log SFR surface density uncertainty [dex] |
| `O_H_D16_ERR` | Both | Formal abundance uncertainty for `O_H_D16` [dex] |
| `O_H_PG16_SCAL_ERR` | Both | Abundance uncertainty for `O_H_PG16_SCAL` [dex] |
| `O_H_N2S2_N06_ERR` | Both | Formal abundance uncertainty for `O_H_N2S2_N06` [dex] |
| `O_H_O3N2_M13_ERR` | Both | Formal abundance uncertainty for `O_H_O3N2_M13` [dex] |
| `O_H_N2_M13_ERR` | Both | Formal abundance uncertainty for `O_H_N2_M13` [dex] |
| `O_H_O3N2_PP04_ERR` | Both | Formal abundance uncertainty for `O_H_O3N2_PP04` [dex] |
| `O_H_N2_PP04_ERR` | Both | Formal abundance uncertainty for `O_H_N2_PP04` [dex] |

Use the Hα errors for supported measurements. Leave errors on substituted
SFR proxies missing unless a censoring model is specified. Track shared
Balmer-line and attenuation terms once. State which terms each estimator
includes, including any calibration scatter. For nonlinear or multi-root
diagnostics, check branch changes and out-of-range draws. C20 already
includes its adopted scatter terms.

At the primary-header review, document the intrinsic decrement, dust law,
flux floor, S/N threshold, SFR conversion, geometry and interpretation of
the errors. Keep matched raw fluxes, `BINID` and `BIN_ID` upstream.
The separate Hα EW FITS file has its own review.
