# Native FITS review for v0.1

SIGMAnGO derives physical quantities from nGIST inputs and records them
with the information needed to interpret each measurement. For each
derived property, a user should be able to find the input requirements,
calculation, units, uncertainty, valid pixels and associated HDUs without
knowing how MAUVE stores files on CANFAR.

The [current stellar product](stellar.md#what-the-images-measure)
uses schema 0.2. The reference inventory below describes the original
files. See the [gas review](gas-hdu-review.md) for the proposals for
both wavelength ranges.

## What the saved products contain

Use the [native HDU index](native-hdus.md) for every EXTNAME, position,
type, unit and selection rule in the seven reference files. The
[plasma and model review](plasma-model-review.md) decodes the signed
flags and shows which input selections still admit missing solutions
or poorly constrained fits.

The following counts come from the IC3392 FITS headers and matching
manifest order on 16 December 2026. The stellar files are the P5B
reference and the gas and EW files are the P525 reference. Counts
include the primary HDU at index 0. The ranges use Python indexing
and include both endpoints.

| Product | Run | Quality HDUs | Measurement HDUs | Total |
| --- | --- | --- | --- | ---: |
| Stellar | 7000 regular, 7000 SFH16 and 8900 regular, each | 1–5 | 6–18 | 19 |
| Gas | 7000 regular | 1–156 | 157–258 | 259 |
| Gas | 8900 regular | 1–181 | 182–299 | 300 |
| Hα EW | 7000 and 8900 regular, each | 1 | 2–4 | 5 |

These are observations of seven saved files. Line coverage changes
the available fields. Use EXTNAME for access. The existing
[data dictionary](data-dictionary.md) describes the inherited archive
and its migration rules. It cannot serve as a complete native HDU list.

## Resolved gas attenuation

New native gas files identify the resolved fallback with `EBVND = 0.0`
in the primary header. Earlier files without this keyword can contain
positive colour excesses from weak Hβ. The archive dictionary retains
the historical recipe.

Use `BALMER` to select measured decrements. Hα and Hβ must each pass
the raw S/N and flux comparisons (`CUT_SN` and `NOISE`, by default 3
and 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻²). Other BPT lines play no role.
For a passing pair, a decrement at or below 2.86 gives zero colour
excess with a propagated uncertainty.

If either line fails and at least one Balmer flux or the stellar
velocity is finite, `GAS_E_BV` is zero by assumption and
`GAS_E_BV_ERR` is NaN. The corrected line HDUs retain the observed
fluxes and errors. Only the internal `HA_SFR_INPUT` applies the Hα flux floor.
Where all three inputs are missing, both extinction HDUs remain NaN.
Integrated measurements still use the decrement of the summed raw fluxes.

Gas schema 0.5 stores `SFR_UPPER` for all finite SFR outside `HII`,
including unclassified spaxels and Balmer non-detections. The
[gas review](gas-hdu-review.md) gives the counts and explains how the
Hβ selection affects the interpretation of low reddening at faint Hα.

## First design choice for line masks

The [individual line masks](native-hdus.md#individual-line-masks) in
the reference files occupy 60 HDUs at 7000 Å and 80 at 8900 Å. The
[current logic](../src/sigmango/regions.py)
uses the following identities on Boolean arrays.

```python
detected = good & ~unusable
failed = ~good & ~unusable
```

Both identities reproduced every pixel in all 24 and 32 corresponding
images in the two IC3392 gas files. Keep GOOD, BAD and UNUSABLE distinct.
Missing raw values can leave GOOD and BAD both false. A zero error
can give GOOD and UNUSABLE together. For direct FITS access, compare
the stored bytes with 1 before applying these expressions.

**Approved in gas schema 0.8.** The [line flag](gas-hdu-review.md#individual-lines)
uses 1 for detections, 0 for usable non-detections and NaN for missing
or invalid input. A float32 image stores the NaNs directly. The reader
retains all five names, including the original raw comparisons. Sum detections,
solver events, substitutions and model diagnostics have separate definitions.

**Approved in gas schema 0.9.** The [combined C20 maps](gas-hdu-review.md#combined-c20-estimate)
store the abundance, total error, weighted scatter and contributor count.
The reader recovers the nine other diagnostics from the individual
abundances and errors. For the reference coverage this reduces the totals
from 185 to 176 HDUs at 7000 Å and from 210 to 201 at 8900 Å.

**Approved in gas schema 0.10.** Store the six [individual C20 pairs](gas-hdu-review.md#individual-c20-diagnostics).
The reader recovers six root counts, five input checks and six validity
masks. The original calculation still supplies the measurements. This
brings the totals to 159 and 184 HDUs for the same coverage.

**Approved in gas schema 0.11.** The [other seven strong-line methods](gas-hdu-review.md#other-strong-line-metallicities)
store accepted abundances and NaN elsewhere, independently of region.
All 19 checks remain available by name. The reference coverage now
gives 140 and 165 HDUs, including the primary.

**Approved in gas schema 0.12.** Keep resolved [D16 abundances](gas-hdu-review.md#d16-calibration-range)
from 7.76 through 9.24. Record both limits in the measurement header.
The HDU count is unchanged. Apply the [calibration hierarchy](gas-hdu-review.md#choosing-calibration-limits)
to each remaining method.

**Approved in gas schema 0.13.** The [PG16 S calibration](gas-hdu-review.md#pg16-calibration-range)
uses `O_H_PG16_SCAL` and the internal `O_H_PG16_SCAL_VALID` check.
The reader accepts only these names. Keep 7.12 through 8.72 and record
the inclusive limits in `PG16MIN` and `PG16MAX`. The HDU count is unchanged.

**Approved in gas schema 0.14.** Use the [N2S2_N06 calibration](gas-hdu-review.md#n2s2-n06-calibration-range)
only for 7.05 < 12 + log₁₀(O/H) < 9.25. The `O_H_N2S2_N06` header
records the exclusive limits in `N06MIN` and `N06MAX`. Require positive
finite corrected [N II] and both [S II] lines. Retain the input and validity
checks internally. This leaves the HDU count unchanged.

**Approved in gas schema 0.15.** For the [M13 maps](gas-hdu-review.md#m13-calibration-ranges),
require −1.1 < O3N2 < 1.7 and −1.6 < N2 < −0.2 respectively. Record
the index bounds in `M13MIN` and `M13MAX`. Remove the additional abundance
cut. Retain N2 ≥ −0.4 within the interval and note the reduced sensitivity
in the N2 header. All six checks remain internal.

**Approved in gas schema 0.16.** For the [PP04 maps](gas-hdu-review.md#pp04-calibration-ranges),
require −1 < O3N2 < 1.9 and −2.5 < N2 < −0.3 respectively. Retain the
cubic N2 calibration. Record the index limits in `PP04MIN` and `PP04MAX`.
Omit the additional abundance cuts and keep all six checks internal.

**Approved in gas schema 0.17.** Apply the [shared abundance cut](gas-hdu-review.md#shared-abundance-cut)
after all individual selections. Keep 7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23 for
resolved strong-line abundances, including C20. Store the inclusive
bounds as `SLZMIN` and `SLZMAX` in the primary and abundance headers.
Keep each calibration's own bounds separately. No HDUs are added.

**Approved in gas schema 0.18.** Store `GAS_E_BV` and `GAS_E_BV_ERR`
in magnitudes as the [first two measurements](gas-hdu-review.md#measurement-order).
Keep both calculations and the resolved fallback unchanged. The native
reader translates `GAS_E_BV_BD` and `GAS_E_BV_BD_ERR` from older files.

**Approved in gas schema 0.19.** Follow the reddening pair with one
[`<LINE>_FLUX_CORR`, `<LINE>_FLUX_ERR_CORR` pair](gas-hdu-review.md#corrected-lines)
per covered line in wavelength order. Keep the names and units.

**Approved in gas schema 0.20.** For positive reddening, propagate the
[corrected Hα and Hβ errors](gas-hdu-review.md#corrected-flux-uncertainties)
jointly from both observed lines. Keep the individual metal-line errors
and the summed-spectrum calculation.

**Approved in gas schema 0.21.** For [Balmer detections at zero
reddening](gas-hdu-review.md#detections-at-zero-reddening), sample
both raw fluxes and apply the decrement floor for every pair. Use
the larger excursion from the measured flux to P16 or P84 for the
individual Hα and Hβ errors. The primary records `BDNMC = 32768`
and `BDSEED = 741`. Preserve the colour excess uncertainty, the
observed fluxes and the separate non-detection rule.

**Approved in gas schema 0.22.** For positive reddening, propagate
the [three BPT ratio uncertainties](gas-hdu-review.md#bpt-ratio-uncertainties)
from raw fit errors through the shared decrement. Retain the four
offsets, both classification schemes and the existing HDU inventory.
Recover the offsets from the corrected line pairs and the two
reddening images at full precision. Earlier files keep their own
error calculation.

**Approved in gas schema 0.23.** Store the three [BPT Monte Carlo
errors](gas-hdu-review.md#exact-bpt-reconstruction) at detected zeroes
under `products.gas.metadata.bpt_floor_errors_dex` in the existing
manifest. No new HDUs. The signed BPT images require detections for
the lines of their own diagram. Missing lines retain code −1.
The two region schemes keep their original comparison rules.

## Decisions for the first software release

1. **What should be derived?** Inventory the stellar, gas and EW outputs
   from the calculations. Identify which are new measurements, original
   input references, quality diagnostics or views reconstructed from a
   shared map. Record omissions, including quantities without an error
   estimate. Include reusable integrated quantities where the software
   promises them. Keep survey joins and sample selection separate.
2. **How should users navigate a file?** Keep primary metadata first,
   followed by selections, classes and flags. Review measurement groups
   by physical quantity. In the 7000 gas example, L_HA, SFR_HA and
   LOG_SIGMA_SFR occupy 183–185, while SIGMA_SFR and HA_SFR_INPUT
   occupy 249–250. C20 estimates and errors occupy 193–206 and the
   weights and scatter diagnostics occupy 251–258. Review whether to
   place each family together and how to pair values with errors.
   Distinguish a quality flag from a continuous fit statistic explicitly.
3. **How is the order guaranteed?** The [layout](../src/sigmango/io/development.py)
   starts from archive fields, the [pipeline](../src/sigmango/pipeline.py)
   adds native fields and the [writer](../src/sigmango/io/fresh.py)
   appends additional Boolean masks in calculation order. Define one
   ordered native specification independent of the order in which
   calculations finish. Generate the native dictionary from it.
4. **What makes a file readable?** Specify the role of the primary
   header, companion manifest and upstream nGIST references. Document
   EXTNAME, unit, physical unit, scale, dtype, missing codes, mask
   polarity, WCS, recipe and uncertainty links. State which operations
   work from the FITS alone. Preserve a path to reading existing builds.
5. **What proves the implementation?** Compare reopened files against
   independent expectations for individual quantities and the complete
   ordered layout. Change input dictionary order, omit unavailable lines
   and deliberately introduce wrong units, flags and misplaced HDUs.
   Checking agreement with a manifest from the same writer alone cannot
   detect a shared mistake. Use synthetic fixtures for distributable
   tests and selected private references for scientific comparison.

## Where the software ends

The package needs a way to accept explicit inputs, scientific settings
and output locations. Correct pairing of SFH16 weights with regular
spatial bins affects the calculation. The directory names used to find
those files on a particular service belong in a survey adapter.
Likewise, summing a supplied aperture is a reusable operation. Choosing
the MAUVE membership, segmentation files and wiki columns is a survey
decision. Preserve those workflows in [operations](operations.md)
and [survey catalogue](survey-catalogue.md). Use real deployment
experience to propose later software changes with small test cases.
