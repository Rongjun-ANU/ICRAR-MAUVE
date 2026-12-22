# Unreleased · 2026-12-22

Gas schema 0.23 stores [BPT errors at detected zero reddening](docs/gas-hdu-review.md#exact-bpt-reconstruction)
in the existing gas manifest. The reader restores the three sets of
Monte Carlo errors without resampling or additional HDUs. Use
`gas.bpt_ratios()` for detected ratios and uncertainties in dex.
Incomplete diagrams retain −1 and missing measurements use NaN.
Earlier schemas retain their original offsets and detection rules.

Gas schema 0.22 propagates the [three BPT ratio errors](docs/gas-hdu-review.md#bpt-ratio-uncertainties)
from independent raw fits through the shared Balmer decrement at
positive reddening. The four offsets and both region definitions
stay fixed. Classifications and selected samples can change. The
reader recovers the offsets from existing measurements and retains
the original calculation for earlier files. No new HDUs are needed.

Gas schema 0.21 uses paired Monte Carlo draws for the two [Balmer
flux errors at zero reddening](docs/gas-hdu-review.md#detections-at-zero-reddening)
when both lines pass detection. Apply the floor per draw and report
the larger excursion from the measured flux to P16 or P84. The primary
records `BDNMC` and `BDSEED`. Earlier files retain their original
errors and catalogue selection rules. No HDUs were added.

Gas schema 0.20 propagates [resolved Hα and Hβ errors](docs/gas-hdu-review.md#corrected-flux-uncertainties)
together for positive reddening. The corrected Balmer fluxes then share
a fractional uncertainty. Flux values, metal-line errors, reddening maps,
non-detections and the summed-spectrum calculation are unchanged.
New BPT offsets and quantities weighted by these errors can change.
Catalogue reconstruction uses the original error rule for earlier files.

Gas schema 0.19 places each [corrected flux beside its uncertainty](docs/gas-hdu-review.md#corrected-lines)
in wavelength order after the two reddening images. Names, units,
values and line coverage are unchanged. Earlier files retain their
original layout. The reader checks pair order in new files.

Gas schema 0.18 renames the [reddening pair](docs/gas-hdu-review.md#balmer-decrement-pair)
from `GAS_E_BV_BD` and `GAS_E_BV_BD_ERR` to `GAS_E_BV` and `GAS_E_BV_ERR`.
These remain the first two measurements, before corrected fluxes and
abundances. The native reader uses the new names for earlier files.
Calculations, units and the Balmer non-detection rule are unchanged.

Gas schema 0.17 applies a [final 7.63–9.23 interval](docs/gas-hdu-review.md#shared-abundance-cut)
to all resolved strong-line abundances after each method's selections.
Both endpoints are inclusive. The primary and abundance headers record
`SLZMIN` and `SLZMAX`. No HDUs are added. Earlier files and the original
aperture recipe keep their selections. The original C20 maps already
lie inside this interval. The revised C20 routines apply the cut after
root selection or fitting, preserving all roots and Monte Carlo draws.

Gas schema 0.16 applies the [strict PP04 index limits](docs/gas-hdu-review.md#pp04-calibration-ranges)
to both resolved maps and removes their extra abundance cuts. Keep the
cubic N2 fit and linear O3N2 fit. The headers record `PP04MIN` and
`PP04MAX`. Earlier files and the original aperture recipe retain their
selections.

Gas schema 0.15 applies the [strict M13 index limits](docs/gas-hdu-review.md#m13-calibration-ranges)
and removes the additional abundance window for both resolved maps.
Their headers record `M13MIN` and `M13MAX`. The N2 header documents
reduced sensitivity near −0.4. Earlier files and the original aperture
recipe retain their selections.

Gas schema 0.14 applies [strict N06 limits](docs/gas-hdu-review.md#n2s2-n06-calibration-range)
of 7.05 and 9.25. The resolved N06 input check uses [N II] and both
[S II] lines without an independent Hα cut. Earlier files keep their
original selection. The aperture calculation again resolves the PG16 S
calibration to its integrated catalogue ID `PG16`.

Gas schema 0.13 adopts [7.12–8.72 for the PG16 S calibration](docs/gas-hdu-review.md#pg16-calibration-range).
Use `O_H_PG16_SCAL` for the map and `O_H_PG16_SCAL_VALID` for its
internal check. The reader accepts only the new names and preserves
the original selection in older files. The new header records both
inclusive bounds.

Gas schema 0.12 adopts [7.76–9.24 for resolved D16](docs/gas-hdu-review.md#d16-calibration-range).
The abundance image records both inclusive limits. The original C20
reader and comparison script recover their unmasked D16 input from
corrected lines. Earlier files and integrated measurements retain
their existing definitions.

Gas schema 0.11 applies each of the seven non-C20 strong-line selections
before writing the resolved abundances. Rejected values become NaN.
The reader recovers the 19 checks from the corrected fluxes and accepted
maps. Earlier files retain their original contents. This storage change
preserved the intervals used in 0.10.

Gas schema 0.10 keeps the 12 individual C20 abundance and uncertainty
images. The reader reconstructs the six root counts, five input checks
and six validity masks by name. The writer verifies them against the
original calculation. Schema 0.9 remains readable.

`curti20.joint_and_weighted_images` assembles the seven approved maps
from final joint selections and six individual reports. The joint and
weighted estimates have separate contributor counts. The scatter image
belongs to the weighted estimate. The writer still uses the original
weighted calculation until automated branch selection is resolved.

`curti20.joint_draws` refits preselected Monte Carlo log ratios with
shared measurement covariance, one calibration offset per diagnostic
per draw and the ratio RMS in the χ² weights. `curti20.summarize_joint`
reports the median and the larger excursion to P16 or P84 without an
extra calibration floor. Its `value` and `error` are both NaN when the
median falls below 7.63 or reaches 8.9. An outer percentile alone can touch a limit
without losing the measurement. Raw percentiles, error and endpoint
counts remain available. Given final diagnostic masks, `curti20.joint_images`
assembles the abundance, error and `COMBINED_C20_NMETHOD` images. It
copies the individual pair when one valid diagnostic remains and
reports zero contributors for a missing result. Automatic branch
selection for the joint fit is still under review. The FITS and catalogue
writers retain v1.

Individual C20 inversions use 7.6–8.9 without a branch prior.
`curti20.solve` accepts one diagnostic and log ratio, and
`curti20.calculate` accepts corrected line pairs. They return the
candidate abundances and counts. `curti20.report_individual` applies all
six branch rules. It selects the higher O3N2 root and lower N2 root,
requires a unique O3S2 or RS32 solution and excludes log₁₀ R3 > 0.5
for standalone R3 and S2 branch selection. For two S2 roots it compares both branches
using S2 and R3, requiring a peak likelihood ratio of at least 10
and minimum χ² ≤ 4. An unresolved pair gives NaN for both S2 abundance
and error. For each accepted abundance, the larger excursion on the
selected calibration branch combines in quadrature with the abundance
scatter to give one symmetric error. Both `report_individual` and
`report_n2_s2` now require `raw=` alongside the corrected measurements.
The six ratios use corrected fluxes. Their measurement errors propagate
from the raw fluxes through the shared Balmer correction. The S2 branch
test includes the measurement covariance with R3. The scalar FITS and
catalogue paths still use `calculate_v1` and `recipe_v1` pending review
of the joint estimate.

Native gas schema 0.9 stores four combined C20 images. The abundance,
total error, weighted scatter and contributor count retain their values.
The reader reconstructs the six weights, largest-weight index, validity
mask and inverse-variance error from the six individual pairs. Both
`COMBINED_C20_IVAR_ERR` and the earlier `COMBINED_C20_FORMAL_ERR` resolve
to the same component. The archived products retain their original HDUs.

Native gas schema 0.8 stores one float32 `<LINE>_FLAG` per covered
emission line. Values are 1 for detected, 0 for a usable non-detection
and NaN for missing or invalid input. The five former Boolean selections
remain available by name. The reader provides the same flag through
`gas.view` for older files. The calculations still use the original raw
comparison rules. Model, solver and summed-line flags are unchanged.

Native gas schema 0.7 retains four BPT-related science images,
`NII_BPT`, `SII_BPT`, `HII` and `HII+COMP`. It omits the two inherited
nGIST classifications and 14 intermediate diagnostics. The builder
and reader use the same corrected fluxes, errors and raw line tests
to compute the diagnostics and the independent region selections.
Earlier products retain their original images. Line flag storage is unchanged.

Native gas schema 0.6 omits `MODEL_CORR_INPUT_OK` and `MODEL_RAW_INPUT_OK`
from full gas files. The writer checks the independent input selections
against the signed model statuses before writing and after reopening.
Both names remain available in `gas.masks`, `gas.images` and `gas.view`.
Status 0 counts as an attempted fit. Earlier files retain their stored masks.

Native gas schema 0.5 replaces `UPPER`, `SUBSTITUTED` and
`HA_SFR_INPUT` with `SFR_UPPER`. Treat every finite `SFR_HA` outside
`HII` as an upper limit, including unclassified spaxels and Balmer
non-detections. SFR values are unchanged. The reader can still provide
the three earlier fields through `gas.view`.

Native gas schema 0.4 omits the standalone `UNCLASSIFIED1` and
`UNCLASSIFIED2` masks. Both schemes retain their independent definitions.
The reader still applies all four legacy region filters and reads earlier
layouts with their saved masks.

Native gas schema 0.3 stores the existing scheme 1 mask as `HII+COMP`.
`read_fresh` accepts either `SF` or `HII+COMP` for new and earlier files.
The integrated aperture key stays `SF`. The classified complements
`NONHII` and `NONSF` remain internal and available as region filters.

Native gas schema 0.2 omits `KEEP` and `VALID_BIN` from the FITS images
and manifest image lists. Both checks still run independently. The reader
continues to expose both masks for earlier files. See the
[gas review](docs/gas-hdu-review.md).

Stellar schema 0.2 pairs measurements with errors and keeps five
validation masks internal. New files use MUSE STAT variance throughout.
Monte Carlo SFH weights can supply `ML_R_ERR` and contribute to both
logarithmic mass errors. The stellar primary adds software versions,
calibration, geometry and uncertainty information. Build identifiers
and provenance fingerprints live in the manifest. The reader supports
the previous stellar layout and measurement aliases. See the
[stellar guide](docs/stellar.md#what-the-images-measure).

## 2026-12-18

Resolved gas maps and catalogue reconstructions now assume zero
attenuation when either Balmer line fails selection. The extinction
error is NaN and the line errors retain their measured values.
New gas headers record `EBVND = 0.0`. The Hα SFR floor and integrated
decrement calculation are unchanged. See [native FITS](docs/native-fits.md#resolved-gas-attenuation).

# 0.1.0rc1 local candidate · 2026-12-15

First packaged reader, console entry point and synthetic continuum EW
example. Python support is limited to 3.13. The base follows the ICRAR
NumPy, Astropy and PyYAML versions. Stellar, plasma and grid dependencies
are optional. Install the stellar extra with capfit 2.6.6 for pPXF 9.4.2.

- Source runs retain checkout resources by default. The CLI now honours
  SIGMANGO_RESOURCES unless --resources is given. Set one for wheel runs.
  No automatic downloads or searches in the current directory.
- ARCHIVE-1 and FRESH-1 retain product schema 0.1, the only prior local
  schema supported. Galaxy opens the former and read_fresh the latter.
  FRESH-1 now rejects a different manifest schema or disagreeing SCHEMAV.
  New manifests include runtime.sigmango and installed source hashes.
  Older records without the software key remain readable. No fields removed.
- D10-1 and detail tables version 1 remain separate catalogue contracts.
  Use the full checkout for their builders. Recipe identity comes from
  settings, input and code hashes, calibration IDs and model metadata.
  Schema compatibility alone cannot establish recipe equivalence.
  Preserve the inherited recipes separately from the current Hα O3S2
  and four-transition red [O II] calculations. No numerical defaults changed.
- Preserve shared FITS images, native wide continuum counts and current
  execution order. No general resume. See [recipes](docs/recipes.md)
  for old wrapper arguments and [recovery](docs/troubleshooting.md)
  for incompatible products.
