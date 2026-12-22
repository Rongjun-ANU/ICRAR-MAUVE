# SIGMAnGO handoff · 22 December 2026

**P11.1 is active. The stellar design is approved and implemented.**
Review the [four Hα and SFR maps](gas-hdu-review.md#star-formation-and-strong-lines)
next. About [71% of gas HDU entries](gas-hdu-review.md#review-progress)
have approved decisions, including proposed additions.
The seven combined C20 HDUs are approved for a later writer update.
Gas schema 0.23 implements the decisions on HDUs 1–18, the BPT diagnostics,
the Hα SFR input, individual line flags, storage of the original C20
results, the seven other strong-line maps, reddening, corrected line pairs
and the Balmer errors for positive and zero reddening. All three BPT
ratios include the shared decrement at positive reddening. The
[current plan](superpowers/plans/2026-12-12-sigmango.md#current-work)
holds the only task checklist.

## Agreed direction

1. **Build SIGMAnGO.** The priority for v0.1 is deciding what properties
   the software derives, checking the calculations and defining the contents,
   order and interpretation of the native FITS HDUs.
2. **Consider a first GitHub release.** After P11, review the software,
   documentation and portable examples for v0.1. P10 retains its historical
   number. No publication decision has been made.
3. **Use SIGMAnGO on CANFAR.** P12 covers the MAUVE-MUSE filesystem,
   permissions, batch processing, catalogue assembly and notebook migration.
   Retain the [operations work](operations.md). Use real experience to
   identify package improvements and prepare useful MAUVE example scripts
   for a separately reviewed GitHub update.

For example, pairing the SFH16 fit with the correct spatial bins affects
the scientific calculation. Locating those files on CANFAR belongs to the
survey workflow. The same distinction applies to calculating a quantity
inside a supplied aperture and choosing the MAUVE sample or segmentation.

## Where the evidence ends

P0–P9 have local evidence. All five P11 tasks remain open. The frozen
0.1.0rc1 package is a baseline. Its clean installation test covered a
synthetic EW calculation and optional module imports. A complete clean
scientific run remains open. See [installation](installation.md) and
[known limitations](known-limitations.md).

The index describes the 626 HDU positions in the seven IC3392 P5B
stellar and P525 gas and EW files. The same layouts occur in the
corresponding P72 NGC4321 files and the NGC4698 EW case. See the
[archive dictionary](data-dictionary.md) for inherited products.
The current review checked header metadata, mask and code meanings,
and example bin selections. The target v0.1 layout remains open.

The [December 18 change](native-fits.md#resolved-gas-attenuation)
affects resolved maps. The saved examples and frozen package predate
it. Keep the integrated decrement unchanged. Preserve the original
drivers, notebooks, archived files and dated results.

## Questions to bring back to Rongjun

- Which derived quantities are essential for v0.1? Which intermediate
  quantities and quality layers should be stored, reconstructed or
  referenced upstream? What must be usable from a FITS file alone?
- Within the current quality-first design, should errors and confidence
  intervals sit beside each measurement or in parallel blocks? Should
  continuous fit statistics accompany a model or its quality flags?
- Which SFR and abundance errors can the inputs support? Identify
  propagated terms, intrinsic scatter and omissions, as for stellar mass.
- Which integrated measurements belong in the reusable API? Review
  repeated-bin covariance for any advertised integrated uncertainties.
  The survey catalogue and its wiki joins can wait.
- Which recipes should v0.1 advertise? Revisit D15 (C20 O3S2 denominator)
  and D16 (red [O II] transitions), preserving the historical comparisons.
  Keep failed fits and missing measurements distinguishable.

## Stellar FITS · closed

Rongjun approved the [stellar schema 0.2 layout](stellar.md#what-the-images-measure)
and [primary keywords](stellar.md#primary-header). It uses 14 HDUs or
15 with usable Monte Carlo weights. Keep the five original masks
internal and obtain `BINID` and stellar `EBV` from nGIST. The current
writer pairs values with errors and places the observed magnitude
before the corrected magnitude. Keep both `VARIANT` and `RUN_ID`.
Keep `PROFILE`, `BUILD`, `PROVSHA` and `METASHA` in the manifest only.

MUSE STAT supplies photometric errors. Propagate available reddening
and M/L terms into both logarithmic mass errors. The MC estimator uses
the half-width of the 16th–84th percentile interval in R-band M/L with
at least two usable draws per bin. The six reference fits have no MC
weights. The [19-HDU index](native-hdus.md#stellar) records the preserved
earlier files. `read_fresh` accepts both layouts.

Three temporary IC3392 builds matched the 39 retained arrays and the
integrated values exactly. All six earlier stellar files reopened.
Synthetic MC tests covered the optional image and both propagated
errors. The [verification notes](stellar.md#verify-the-three-fits)
describe the checks. The saved products and frozen candidate are intact.

## Gas FITS · next discussion

Gas schema 0.23 keeps `KEEP` and `VALID_BIN` as independent internal
checks and omits them from new FITS files. Keep `BALMER` as a standalone
mask and `EBVND = 0.0` in the primary header. Keep `NII_BPT` and `SII_BPT`
as standalone images with their existing five codes. Keep `HII` (scheme 2)
and `HII+COMP` (scheme 1) as standalone masks with their existing definitions.
The reader accepts `SF` and `HII+COMP` across versions. The manifest
still uses `SF` for integrated apertures. Keep `NONHII`, `NONSF`,
`UNCLASSIFIED1` and `UNCLASSIFIED2` internal. The reader reconstructs
the four region filters using the independent scheme definitions.
All four filters matched the reference masks in both galaxies and bands.

Keep `GAS_E_BV` and `GAS_E_BV_ERR` as the [first two measurements](gas-hdu-review.md#measurement-order).
They precede corrected emission lines and strong-line abundances. The
reader translates the former `GAS_E_BV_BD` and `GAS_E_BV_BD_ERR` names
in earlier files. Units, propagation and the non-detection rule are unchanged.
Keep the names of all [corrected lines](gas-hdu-review.md#corrected-lines).
Each flux immediately precedes its error. For positive reddening, the
[two corrected Balmer fluxes](gas-hdu-review.md#corrected-flux-uncertainties)
share a fractional uncertainty from the raw Hα and Hβ errors.
For [detected zeroes](gas-hdu-review.md#detections-at-zero-reddening),
apply the floor in each of 32,768 paired draws with seed 741. Use the
larger excursion from the measured flux to P16 or P84. Metal-line
uncertainties and the summed-spectrum calculation are unchanged.
Use the source file's error prescription for catalogue reconstruction.
For positive reddening, propagate [all three BPT errors](gas-hdu-review.md#bpt-ratio-uncertainties)
from the raw fits through the shared decrement. Preserve the four
offsets and both schemes. The reader recovered all 14 diagnostics from
the stored quantities in comparisons on all four Balmer samples.
For [detected zeroes](gas-hdu-review.md#bpt-ratios-at-zero-reddening)
use paired Monte Carlo draws and the larger excursion from the measured
log ratio. Use −1 for an [incomplete diagram](gas-hdu-review.md#incomplete-bpt-detections)
and NaN for an unavailable numerical ratio and error. Preserve weak-line
geometry for the two region schemes. Schema 0.23 stores the three sets
of errors in [the existing manifest](gas-hdu-review.md#exact-bpt-reconstruction)
under `products.gas.metadata.bpt_floor_errors_dex`. Keep the manifest
with the FITS product. Use `gas.bpt_ratios()` to recover the numerical
ratios and errors without resampling. Earlier files retain their original rules.

`SFR_UPPER` replaces `UPPER` (12), `SUBSTITUTED` (13) and
`HA_SFR_INPUT` (250 / 291). Treat every finite SFR outside `HII` as
an upper limit, including unclassified spaxels and Balmer non-detections.
The original fields remain available through `gas.view`. The flag
records the analysis convention. The assumption `EBVND = 0.0` and
the SFR calculation are unchanged.

The independent corrected and raw checks (14–15) remain internal.
The signed model statuses reproduce both masks exactly in all four
saved files. Full gas files omit both images. The writer checks
eligibility before writing and after reopening. Use both names in
`gas.masks`. Status 0 still counts as eligible.

The [BPT group](gas-hdu-review.md#approved--bpt-images-and-diagnostics)
is closed. Schema 0.7 removes all 16 additional HDUs. The reader
reconstructs the 14 internal diagnostics from corrected fluxes, errors,
raw comparisons and the manifest. The original nGIST maps remain upstream.

Schema 0.8 replaces HDUs 32–91 at 7000 Å and 33–112 at 8900 Å with
one float32 `<LINE>_FLAG` per covered line. Values are 1 detected,
0 usable non-detection and NaN missing or invalid. Keep GOOD and BAD
internal. The reader recovers all five earlier selections, using
manifest positions only for raw comparisons that pass at a NaN flag.
All 280 reference masks matched.

Schema 0.23 keeps four [combined C20 maps](gas-hdu-review.md#combined-c20-estimate).
They give the abundance, total error, weighted scatter and contributor count.
The reader recovers the largest-weight method, validity, six weight maps
and `COMBINED_C20_IVAR_ERR` from the six individual pairs. The historical
name `COMBINED_C20_FORMAL_ERR` still works. All 13 maps matched in each of
the four reference files.

For [individual C20](gas-hdu-review.md#individual-c20-diagnostics), keep
the six abundances and their six errors. The reader reconstructs the
six root counts, five input checks and six validity masks.

For the [other seven strong-line maps](gas-hdu-review.md#other-strong-line-metallicities),
write NaN on rejection and recover all 19 checks internally. Use
7.76–9.24 inclusive for resolved D16. Follow the approved
[calibration hierarchy](gas-hdu-review.md#choosing-calibration-limits).
Use `O_H_PG16_SCAL` and `O_H_PG16_SCAL_VALID` throughout.
The [PG16 S calibration](gas-hdu-review.md#pg16-calibration-range)
uses 7.12–8.72 inclusive from the Tₑ reference sample. The reader
provides no alias for the previous name. Resolved [N2S2_N06](gas-hdu-review.md#n2s2-n06-calibration-range)
accepts only 7.05 < 12 + log₁₀(O/H) < 9.25. Require finite positive
corrected [N II] and both [S II] lines. The shared dust correction
is unchanged. Resolved [M13](gas-hdu-review.md#m13-calibration-ranges)
requires −1.1 < O3N2 < 1.7 or −1.6 < N2 < −0.2 for the relevant
diagnostic. Document reduced sensitivity
around N2 = −0.4. Resolved [PP04](gas-hdu-review.md#pp04-calibration-ranges)
requires −1 < O3N2 < 1.9 or −2.5 < N2 < −0.3, respectively. Retain
the cubic N2 fit. Then require [7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23](gas-hdu-review.md#shared-abundance-cut)
for every resolved strong-line result, including C20. Use the full
calibration for roots and errors. Apply no narrower Kewley intervals.
With the reference coverage, schema 0.23 gives
140 HDUs at 7000 Å and 165 at 8900 Å
including the primary. The saved files are unchanged.

The individual solver now uses the published interval 7.6–8.9 without
D16 or a solar fallback. `curti20.report_individual` implements all six
rules. Take the higher O3N2 and lower N2 roots. O3S2 and RS32 require
one root. Exclude standalone log₁₀ R3 > 0.5.
Require R3 only for two S2 roots. Keep the S2 root on the preferred
branch if min χ² ≤ 4 and Δχ² ≥ 2 ln(10). An unresolved pair gives
NaN for both S2 abundance and error. Keep one symmetric
[maximum-excursion error](curti20.md#individual-uncertainties) per diagnostic.
Pass `raw=` with the original nGIST measurements. Use corrected fluxes
for the ratios and [propagate the raw errors](curti20.md#shared-reddening-uncertainty)
through the shared correction. Include the S2 and R3 measurement covariance
in χ². The four reference selections retained every mathematical root.
Some S2 pairs changed acceptance. The two fits at NGC4321 (823, 875)
favour opposite branches. The writer still uses the v1 calculation.
Resolve automated branch identification before switching recipes.

The [gas review](gas-hdu-review.md) lists each HDU in both regular
bands with its proposed action. The [native index](native-hdus.md#gas-selections)
gives units and definitions. IC3392 and NGC4321 each have 259 HDUs
at 7000 Å and 300 at 8900 Å. Review the separate EW file later.

Discuss which maps a user needs in CARTA and which checks belong
inside SIGMAnGO. Keep distinct non-detection, unclassified results,
substitutions and failed fits. Reserve a dedicated [plasma and model
review](plasma-model-review.md) for their flags, fit statistics and
the longer-wavelength coverage gap. General numerical verification,
release work and CANFAR remain deferred.

## Resume prompt

> Resume SIGMAnGO P11.1 with the gas FITS files. Read docs/gas-hdu-review.md
> and docs/native-hdus.md. The stellar review is closed. HDUs 1 and 2
> are internal. HDU 3 stays with EBVND = 0.0 in the primary header.
> HDUs 4 and 5 retain their standalone five-code classifications.
> HDUs 6 and 7 retain their standalone selections as HII and HII+COMP.
> SF is a reader alias. HDUs 8–11 are internal.
> SFR_UPPER covers every finite SFR outside HII, including unclassified
> spaxels. HDUs 14–15 are internal and recoverable from signed model
> statuses. Only four BPT-related HDUs remain. Each line now has one
> 1, 0, NaN flag. The existing combined C20 recipe stores four maps.
> The revised individual inversion has no D16 or solar fallback and
> uses 7.6–8.9. The N2 lower-root and S2 branch decisions are implemented
> separately. For two S2 roots require R3, peak likelihood ratio ≥ 10
> and min χ² ≤ 4. Otherwise both outputs are NaN for that pair.
> O3N2 uses the higher root. O3S2 and RS32 require unique solutions.
> Exclude log₁₀ R3 > 0.5 for standalone R3 and the S2 branch test.
> The six individual errors use the maximum excursion and calibration
> scatter in quadrature. Keep one symmetric _ERR per diagnostic.
> Use corrected ratios and propagate independent raw fit errors through
> the shared Balmer correction. This includes the S2 and R3 covariance
> for branch selection. Rongjun proposed keeping both the joint fit as
> O_H_COMBINED_C20 and the weighted mean as O_H_COMBINED_C20_WEIGHTED.
> Both estimators retain Calzetti, intrinsic Hα/Hβ = 2.86 and the existing
> line detections. The joint χ² includes shared measurement covariance.
> Use direct Monte Carlo refitting with NumPy. Read docs/curti20.md.
> curti20.joint_draws includes one calibration residual per diagnostic
> in each realisation and retains the calibration RMS in the weights.
> Add no further calibration floor. curti20.summarize_joint uses the
> median and max(P50 − P16, P84 − P50) for the single joint error.
> Require 7.63 ≤ P50 < 8.9 for multi-ratio fits. Accepted medians
> retain full errors even when P16 or P84 hits a calibration endpoint.
> The 16% secondary-branch threshold is approved for genuine pairs.
> If one valid diagnostic remains, copy its abundance and uncertainty.
> curti20.joint_images counts the final selected ratios in
> COMBINED_C20_NMETHOD. A missing result has count 0 and a single
> diagnostic has count 1. curti20.joint_and_weighted_images returns
> all seven approved maps, including COMBINED_C20_WEIGHTED_NMETHOD.
> The 12 individual C20 images are approved. Keep their 17 checks internal.
> The seven other strong-line maps use NaN on rejection. All 19 checks
> are internal. Resolved D16 uses 7.76–9.24. Follow the approved
> hierarchy. Use only O_H_PG16_SCAL for the S calibration, with
> 7.12–8.72 inclusive. N2S2_N06 has strict limits of 7.05 and 9.25
> and no additional Hα requirement. M13 and PP04 use strict index
> limits. Retain the cubic N2_PP04 fit. Apply 7.63–9.23 inclusive
> after each resolved strong-line calibration, including C20.
> Skip the narrower Kewley intervals. GAS_E_BV and GAS_E_BV_ERR
> open the measurement section. Keep all corrected flux and error
> names in adjacent pairs, at 48–71 / 57–88 for the reference coverage.
> The resolved Hα and Hβ errors share the measured decrement for
> positive reddening. Keep the individual metal-line errors unchanged.
> At detected zeroes propagate through the floor with paired draws
> and take the larger excursion from the measured flux to P16 or P84.
> Use the shared decrement for all three BPT errors at positive
> reddening. Keep the four-offset test and both schemes. Adopt paired
> Monte Carlo errors at detected zeroes and −1 for incomplete diagrams.
> Unavailable ratios and errors are NaN. Store the three sets of
> zero-reddening errors in the manifest. Keep integrated recipes unchanged.
> Review L_HA, SFR_HA, SIGMA_SFR and LOG_SIGMA_SFR together next.
> Automatic branch identification and the writer migration remain open.
> Schema 0.23 retains the original weighted estimate and count.
> Preserve the reference files and use their original numbering.
