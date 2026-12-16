# SIGMAnGO FITS data dictionary

Trial schema **0.1** covers the **further-ic3392-1** archive.
Regenerate this file and the [migration table](../schemas/legacy_hdus.csv)
from [products.yaml](../schemas/products.yaml) with the
[schema checks](../README.md#check-the-fits-design).

## Scope

| Run | Product | HDUs | Keep | Reference | View | References with unresolved units |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 7000 | gas | 371 | 220 | 90 | 61 | 65 |
| 7000 | stellar | 18 | 12 | 6 | 0 | 5 |
| 7000 | ewha | 7 | 7 | 0 | 0 | 0 |
| 7000_SFH16 | stellar | 18 | 12 | 6 | 0 | 5 |
| 8900 | gas | 423 | 228 | 118 | 77 | 85 |
| 8900 | stellar | 18 | 12 | 6 | 0 | 5 |
| 8900 | ewha | 7 | 7 | 0 | 0 | 0 |

The inherited gas block includes one augmented primary header per run.
Each additional [O II] line at 8900 contributes seven native images,
two corrected images and four regional views.

The CSV preserves FITS spelling, blank primary names and zero-based HDU indices.
Look up a field by run, product, legacy version, case-insensitive EXTNAME
and effective EXTVER (1 when absent). Resolve the named EW primary as an image.
A new line set, method, version or repeated name requires explicit review.

- **Keep** preserves the values, support and precision. A region in a kept name
  describes the original calculation. Preserve all its flags and failure codes.
- **Reference** points to the same-run nGIST file and HDU. Check the input hash,
  image identity, type, units, shape and grid before use. Stop on a missing or
  different input. Leave missing native BUNIT cards empty. The flux scale
  labelled recipe is the interpretation used by the paired gas calculation.
  Treat all other undeclared quantities as native values without conversion.
- **View** applies the named mask to one image, filling the exterior with NaN.
  The uncertainty image has its own support. Never infer a mask from finite values.

CSV test IDs join the plan step, run, family and field. The consumer codes
identify the gas and EW drivers (gas, ew), Paper II (paper), resolved SFMS
(rs), Ke01 (ke) and integrated metallicity (mz). An empty search result
leaves other uses possible. No field is retired in this trial.

## Coordinates and selections

Spatial bins use the regular run’s spatial_binning BINID, including the
7000 SFH16 refit. The gas fit uses gas_bin BIN_ID. Keep both references
even when their images agree. Read MASKFILE[MASK] from the matching mask
table. Require a single binary value per pixel, reshaped in C order to
the spatial grid. Compare shape and celestial WCS before combining maps.
Preserve missing frame cards explicitly, including on the EW primary.

A spatial-bin quantity is a two-dimensional image on the pixel grid.
Average the finite raw gas flux and error samples separately within each
valid spatial bin. Preserve each input’s missing pixels before applying KEEP.
Stellar photometry uses a mean flux per valid pixel. Its bin-mean uncertainty
uses STAT when available, with a sample error fallback. The EW estimator
broadcasts each mean to the bin. Repeated values share a measurement.

### Legacy two-diagram decisions

Use the raw flux and error with the archived inclusive S/N and flux
thresholds (3 and 20). Good requires both comparisons to pass. Bad means
either falls below its threshold. Missing data can satisfy neither.
Strict detections additionally require finite flux and finite positive error.
Test corrected ratios at the centre and four single-axis 1σ offsets.
A full diagram with finite coordinates and errors receives a positive code
only if its central class survives all offsets. Code 0 marks ambiguity,
and −1 marks missing detections or invalid coordinates.

The regional decisions group the NII HII and composite offsets. The SII
offsets must agree on one class. The joint case test requires BALMER and
a good or bad outcome for each of NII and OIII. Both SII outcomes, including
the complement of doublet detection, enter the regional decision. Hence
a missing diagram code can coexist with a selected pixel.

| Condition | Classification 1 | Classification 2 |
| --- | --- | --- |
| Case test passes, stable HII on SII, central NII HII with grouped stability | SF | HII |
| Same with central NII composite | SF | NONHII |
| Both diagrams classify, outside the positive selection | NONSF | NONHII |
| BALMER and unresolved under the relevant scheme | UNCLASSIFIED1 | UNCLASSIFIED2 |
| Failed Balmer comparison, stable classification 2 | UPPER | NONHII and UPPER |

Classification 1 includes the case test in its classified domain.
Classification 2 tests stability independently for that domain and applies
the case test to HII. The exact definitions live in
[regions.py](../src/sigmango/regions.py). The private view check records
every observed combination, including substitutions and the footprint.

Each selection below has its own uint8 image with 0 false and 1 true.
The regional decisions use two distinct stability tests. A pixel can be
both NONHII and UPPER. No confidence level is assigned to the SFR substitution.

| Mask | Meaning |
| --- | --- |
| `KEEP` | Original spatial mask equals zero after row-major reconstruction. |
| `VALID_BIN` | Finite, nonnegative spatial BINID. |
| `BALMER` | Both Balmer lines pass the legacy raw comparisons. |
| `HII` | Classification 2 requires central NII HII with stable HII or composite offsets and HII at all four SII offsets, subject to the line cases. |
| `SF` | Classification 1 accepts HII or composite on NII and HII on SII. |
| `NONHII` | Stable classification 2 outside HII. May overlap UPPER. |
| `NONSF` | Classified under scheme 1 outside SF. |
| `UNCLASSIFIED1` | Both Balmer lines pass and classification 1 remains unresolved. |
| `UNCLASSIFIED2` | Both Balmer lines pass and classification 2 remains unresolved. |
| `UPPER` | Raw Hα fails or Hα passes and Hβ fails. Missing measurements can satisfy neither comparison. |
| `SUBSTITUTED` | Balmer gate failed and the replacement Hα flux used for SFR is finite. |

## Additional gas images

| Name | Quantity | Type | Definition |
| --- | --- | --- | --- |
| `SIGMA_SFR` | linear M_sun/yr/kpc2 | float64 | Divide SFR_HA by projected area in kpc² then multiply by the applied inclination factor. |
| `HA_SFR_INPUT` | linear 1e-20 erg s-1 cm-2 | float64 | Corrected Hα where BALMER passes. Else use maximum of raw Hα and NOISE, preserving NaN. |

Pixel area uses the two projected WCS pixel scales in radians times distance
in kpc. Multiply the resulting lengths. The legacy gas inclination factor
is sqrt((1 − q₀²) cos² i + q₀²), with q₀ = 0.2, or 1 when disabled or missing.
Carry the applied factor and area at full precision. Preserve the original log
map independently. A regional HALPHA_SFR_CORR request always uses surface density.

### Method masks and open science checks

Keep model flags even when a fit fails. In the regional VALID images for
pyqz, NebulaBayes and JY22, −99 means unevaluated, 0 failed and 1 valid.
The first two use positive corrected inputs and errors, while JY22 uses
positive raw inputs and errors. Temperature-method VALID images record
eligible inputs only. A valid input can still give a missing abundance.
Each bound, uncertainty, reliability flag and fit decision retains its own image.

Review these potential scientific changes separately from storage compatibility.

- Quantify the effects of stricter raw error checks and alternative handling of
  nonfinite Balmer decrements before changing any classification or SFR proxy.
- Evaluate covariance from shared Balmer lines and calibrations before revising
  flux, line-ratio or combined C20 uncertainties.
- Establish support and repeatability for each model and auroral-line method
  before sharing regional estimates. Empty intersections provide no value test.

## Provenance

Record portable logical IDs and hashes. Keep filesystem paths in the private
build record. Input identifiers distinguish the two bands and the SFH16 variant.

| Required key | Meaning |
| --- | --- |
| `schema_version` | Exact SIGMAnGO schema version. |
| `software_version` | Version of the SIGMAnGO build. |
| `source_sha256` | Digest of the source manifest, including uncommitted inputs. |
| `recipe_sha256` | Digest of the resolved settings, thresholds and methods. |
| `input_sha256` | Logical input identifiers and SHA-256 of stored bytes, including config for the nGIST CONFIG. |
| `resource_sha256` | Logical resource identifiers and SHA-256 of tables, templates or grids. |
| `resource_versions` | Version for each resource ID. Use the content hash for an unversioned resource. |
| `cube` | Base cube ID including both components for a combined cube. |
| `run` | Wavelength branch and stellar variant. |
| `product` | Product family for the selected run. |
| `build` | Local build identifier. |
| `created_utc` | ISO 8601 timestamp ending in Z. |
| `seed` | Nonnegative random seed from the recipe. |
| `geometry` | Projected area_kpc2, distance_mpc and applied inclination_factor. |
| `dust_law` | Attenuation law identifier. |
| `imf` | Stellar initial mass function identifier. |
| `calibrations` | Ordered list of calibration IDs active in the product. |
| `flags_version` | Version of the quality and selection definitions. |

## Field index

Entries common to several runs appear once per product. See the CSV for
individual runs, legacy BUNIT, required inputs, readers and test IDs.
Scale and physical quantity refer to the stored measurement. The fill
column describes the legacy missing or exterior convention. A zero in a
binary image is a false value. A count of zero means no samples.

### gas

| Legacy name | Action and target | Selection | Domain | Scale and quantity | Type and fill | Definition | Validity | Uncertainty |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `PRIMARY` | Keep `PRIMARY` | — | file | header | uint8, none | Preserve augmented gas metadata including dust, classification, calibration and model settings. | Header only | none |
| `BIN_ID` | Reference `BIN_ID` | — | pixel | code identifier | float64, upstream | Native gas fit bin ID. Keep distinct from spatial BINID. | Native gas grid | none |
| `V_STARS2` | Reference `V_STARS2` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `SIGMA_STARS2` | Reference `SIGMA_STARS2` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `CHI2_TOT` | Reference `CHI2_TOT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `NII_HA_BPT` | Reference `NII_HA_BPT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `SII_HA_BPT` | Reference `SII_HA_BPT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `HB4861_FLUX` | Reference `HB4861_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed HB4861 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OIII4958_FLUX` | Reference `OIII4958_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OIII4958 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OIII5006_FLUX` | Reference `OIII5006_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OIII5006 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII5754_FLUX` | Reference `NII5754_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII5754 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OI6300_FLUX` | Reference `OI6300_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OI6300 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SIII6312_FLUX` | Reference `SIII6312_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SIII6312 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OI6363_FLUX` | Reference `OI6363_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OI6363 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII6548_FLUX` | Reference `NII6548_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII6548 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `HA6562_FLUX` | Reference `HA6562_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed HA6562 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII6583_FLUX` | Reference `NII6583_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII6583 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SII6716_FLUX` | Reference `SII6716_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SII6716 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SII6730_FLUX` | Reference `SII6730_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SII6730 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `HB4861_FLUX_ERR` | Reference `HB4861_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported HB4861 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OIII4958_FLUX_ERR` | Reference `OIII4958_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OIII4958 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OIII5006_FLUX_ERR` | Reference `OIII5006_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OIII5006 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII5754_FLUX_ERR` | Reference `NII5754_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII5754 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OI6300_FLUX_ERR` | Reference `OI6300_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OI6300 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SIII6312_FLUX_ERR` | Reference `SIII6312_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SIII6312 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OI6363_FLUX_ERR` | Reference `OI6363_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OI6363 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII6548_FLUX_ERR` | Reference `NII6548_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII6548 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `HA6562_FLUX_ERR` | Reference `HA6562_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported HA6562 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII6583_FLUX_ERR` | Reference `NII6583_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII6583 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SII6716_FLUX_ERR` | Reference `SII6716_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SII6716 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SII6730_FLUX_ERR` | Reference `SII6730_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SII6730 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `HB4861_VEL` | Reference `HB4861_VEL` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_VEL` | Reference `OIII4958_VEL` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_VEL` | Reference `OIII5006_VEL` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_VEL` | Reference `NII5754_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_VEL` | Reference `OI6300_VEL` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_VEL` | Reference `SIII6312_VEL` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_VEL` | Reference `OI6363_VEL` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_VEL` | Reference `NII6548_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_VEL` | Reference `HA6562_VEL` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_VEL` | Reference `NII6583_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_VEL` | Reference `SII6716_VEL` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_VEL` | Reference `SII6730_VEL` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_SIGMA` | Reference `HB4861_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_SIGMA` | Reference `OIII4958_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_SIGMA` | Reference `OIII5006_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_SIGMA` | Reference `NII5754_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_SIGMA` | Reference `OI6300_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_SIGMA` | Reference `SIII6312_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_SIGMA` | Reference `OI6363_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_SIGMA` | Reference `NII6548_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_SIGMA` | Reference `HA6562_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_SIGMA` | Reference `NII6583_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_SIGMA` | Reference `SII6716_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_SIGMA` | Reference `SII6730_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_SIGMA_CORR` | Reference `HB4861_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_SIGMA_CORR` | Reference `OIII4958_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_SIGMA_CORR` | Reference `OIII5006_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_SIGMA_CORR` | Reference `NII5754_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_SIGMA_CORR` | Reference `OI6300_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_SIGMA_CORR` | Reference `SIII6312_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_SIGMA_CORR` | Reference `OI6363_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_SIGMA_CORR` | Reference `NII6548_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_SIGMA_CORR` | Reference `HA6562_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_SIGMA_CORR` | Reference `NII6583_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_SIGMA_CORR` | Reference `SII6716_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_SIGMA_CORR` | Reference `SII6730_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_VEL_ERR` | Reference `HB4861_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HB4861. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII4958_VEL_ERR` | Reference `OIII4958_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII4958. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII5006_VEL_ERR` | Reference `OIII5006_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII5006. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII5754_VEL_ERR` | Reference `NII5754_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII5754. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6300_VEL_ERR` | Reference `OI6300_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6300. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SIII6312_VEL_ERR` | Reference `SIII6312_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SIII6312. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6363_VEL_ERR` | Reference `OI6363_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6363. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6548_VEL_ERR` | Reference `NII6548_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6548. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HA6562_VEL_ERR` | Reference `HA6562_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HA6562. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6583_VEL_ERR` | Reference `NII6583_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6583. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6716_VEL_ERR` | Reference `SII6716_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6716. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6730_VEL_ERR` | Reference `SII6730_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6730. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HB4861_SIGMA_ERR` | Reference `HB4861_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HB4861. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII4958_SIGMA_ERR` | Reference `OIII4958_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII4958. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII5006_SIGMA_ERR` | Reference `OIII5006_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII5006. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII5754_SIGMA_ERR` | Reference `NII5754_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII5754. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6300_SIGMA_ERR` | Reference `OI6300_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6300. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SIII6312_SIGMA_ERR` | Reference `SIII6312_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SIII6312. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6363_SIGMA_ERR` | Reference `OI6363_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6363. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6548_SIGMA_ERR` | Reference `NII6548_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6548. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HA6562_SIGMA_ERR` | Reference `HA6562_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HA6562. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6583_SIGMA_ERR` | Reference `NII6583_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6583. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6716_SIGMA_ERR` | Reference `SII6716_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6716. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6730_SIGMA_ERR` | Reference `SII6730_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6730. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `GAS_E_BV_BD` | Keep `GAS_E_BV_BD` | — | spatial bin | colour excess mag | float64, NaN | Nebular colour excess with Hα/Hβ floored at 2.86. A nonfinite decrement becomes 2.86 where V_STARS2 is finite. | Balmer decrement recipe | none |
| `GAS_E_BV_BD_ERR` | Keep `GAS_E_BV_BD_ERR` | — | spatial bin | colour excess mag | float64, NaN | Nebular colour excess uncertainty. | Finite positive Balmer fluxes and finite nonnegative errors | First-order 1σ |
| `HB4861_FLUX_CORR` | Keep `HB4861_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected HB4861 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OIII4958_FLUX_CORR` | Keep `OIII4958_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OIII4958 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OIII5006_FLUX_CORR` | Keep `OIII5006_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OIII5006 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `NII5754_FLUX_CORR` | Keep `NII5754_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected NII5754 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OI6300_FLUX_CORR` | Keep `OI6300_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OI6300 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `SIII6312_FLUX_CORR` | Keep `SIII6312_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected SIII6312 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OI6363_FLUX_CORR` | Keep `OI6363_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OI6363 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `NII6548_FLUX_CORR` | Keep `NII6548_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected NII6548 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `HA6562_FLUX_CORR` | Keep `HA6562_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected HA6562 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `NII6583_FLUX_CORR` | Keep `NII6583_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected NII6583 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `SII6716_FLUX_CORR` | Keep `SII6716_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected SII6716 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `SII6730_FLUX_CORR` | Keep `SII6730_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected SII6730 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `HB4861_FLUX_ERR_CORR` | Keep `HB4861_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled HB4861 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OIII4958_FLUX_ERR_CORR` | Keep `OIII4958_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OIII4958 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OIII5006_FLUX_ERR_CORR` | Keep `OIII5006_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OIII5006 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `NII5754_FLUX_ERR_CORR` | Keep `NII5754_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled NII5754 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OI6300_FLUX_ERR_CORR` | Keep `OI6300_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OI6300 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `SIII6312_FLUX_ERR_CORR` | Keep `SIII6312_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled SIII6312 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OI6363_FLUX_ERR_CORR` | Keep `OI6363_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OI6363 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `NII6548_FLUX_ERR_CORR` | Keep `NII6548_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled NII6548 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `HA6562_FLUX_ERR_CORR` | Keep `HA6562_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled HA6562 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `NII6583_FLUX_ERR_CORR` | Keep `NII6583_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled NII6583 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `SII6716_FLUX_ERR_CORR` | Keep `SII6716_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled SII6716 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `SII6730_FLUX_ERR_CORR` | Keep `SII6730_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled SII6730 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `HB4861_FLUX_CORR_HII` | View `HB4861_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HB4861 flux in HII. | Selection and own source support | none |
| `HB4861_FLUX_CORR_SF` | View `HB4861_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HB4861 flux in SF. | Selection and own source support | none |
| `OIII4958_FLUX_CORR_HII` | View `OIII4958_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII4958 flux in HII. | Selection and own source support | none |
| `OIII4958_FLUX_CORR_SF` | View `OIII4958_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII4958 flux in SF. | Selection and own source support | none |
| `OIII5006_FLUX_CORR_HII` | View `OIII5006_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII5006 flux in HII. | Selection and own source support | none |
| `OIII5006_FLUX_CORR_SF` | View `OIII5006_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII5006 flux in SF. | Selection and own source support | none |
| `NII5754_FLUX_CORR_HII` | View `NII5754_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII5754 flux in HII. | Selection and own source support | none |
| `NII5754_FLUX_CORR_SF` | View `NII5754_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII5754 flux in SF. | Selection and own source support | none |
| `OI6300_FLUX_CORR_HII` | View `OI6300_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6300 flux in HII. | Selection and own source support | none |
| `OI6300_FLUX_CORR_SF` | View `OI6300_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6300 flux in SF. | Selection and own source support | none |
| `SIII6312_FLUX_CORR_HII` | View `SIII6312_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SIII6312 flux in HII. | Selection and own source support | none |
| `SIII6312_FLUX_CORR_SF` | View `SIII6312_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SIII6312 flux in SF. | Selection and own source support | none |
| `OI6363_FLUX_CORR_HII` | View `OI6363_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6363 flux in HII. | Selection and own source support | none |
| `OI6363_FLUX_CORR_SF` | View `OI6363_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6363 flux in SF. | Selection and own source support | none |
| `NII6548_FLUX_CORR_HII` | View `NII6548_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6548 flux in HII. | Selection and own source support | none |
| `NII6548_FLUX_CORR_SF` | View `NII6548_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6548 flux in SF. | Selection and own source support | none |
| `HA6562_FLUX_CORR_HII` | View `HA6562_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HA6562 flux in HII. | Selection and own source support | none |
| `HA6562_FLUX_CORR_SF` | View `HA6562_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HA6562 flux in SF. | Selection and own source support | none |
| `NII6583_FLUX_CORR_HII` | View `NII6583_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6583 flux in HII. | Selection and own source support | none |
| `NII6583_FLUX_CORR_SF` | View `NII6583_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6583 flux in SF. | Selection and own source support | none |
| `SII6716_FLUX_CORR_HII` | View `SII6716_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6716 flux in HII. | Selection and own source support | none |
| `SII6716_FLUX_CORR_SF` | View `SII6716_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6716 flux in SF. | Selection and own source support | none |
| `SII6730_FLUX_CORR_HII` | View `SII6730_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6730 flux in HII. | Selection and own source support | none |
| `SII6730_FLUX_CORR_SF` | View `SII6730_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6730 flux in SF. | Selection and own source support | none |
| `HB4861_FLUX_ERR_CORR_HII` | View `HB4861_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HB4861 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `HB4861_FLUX_ERR_CORR_SF` | View `HB4861_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HB4861 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OIII4958_FLUX_ERR_CORR_HII` | View `OIII4958_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII4958 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OIII4958_FLUX_ERR_CORR_SF` | View `OIII4958_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII4958 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OIII5006_FLUX_ERR_CORR_HII` | View `OIII5006_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII5006 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OIII5006_FLUX_ERR_CORR_SF` | View `OIII5006_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OIII5006 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `NII5754_FLUX_ERR_CORR_HII` | View `NII5754_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII5754 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `NII5754_FLUX_ERR_CORR_SF` | View `NII5754_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII5754 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OI6300_FLUX_ERR_CORR_HII` | View `OI6300_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6300 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OI6300_FLUX_ERR_CORR_SF` | View `OI6300_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6300 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `SIII6312_FLUX_ERR_CORR_HII` | View `SIII6312_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SIII6312 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `SIII6312_FLUX_ERR_CORR_SF` | View `SIII6312_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SIII6312 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OI6363_FLUX_ERR_CORR_HII` | View `OI6363_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6363 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OI6363_FLUX_ERR_CORR_SF` | View `OI6363_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OI6363 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `NII6548_FLUX_ERR_CORR_HII` | View `NII6548_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6548 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `NII6548_FLUX_ERR_CORR_SF` | View `NII6548_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6548 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `HA6562_FLUX_ERR_CORR_HII` | View `HA6562_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HA6562 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `HA6562_FLUX_ERR_CORR_SF` | View `HA6562_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected HA6562 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `NII6583_FLUX_ERR_CORR_HII` | View `NII6583_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6583 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `NII6583_FLUX_ERR_CORR_SF` | View `NII6583_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected NII6583 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `SII6716_FLUX_ERR_CORR_HII` | View `SII6716_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6716 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `SII6716_FLUX_ERR_CORR_SF` | View `SII6716_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6716 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `SII6730_FLUX_ERR_CORR_HII` | View `SII6730_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6730 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `SII6730_FLUX_ERR_CORR_SF` | View `SII6730_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected SII6730 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `NII_BPT` | Keep `NII_BPT` | — | pixel | code 1 | int16, -1 | −1 unknown, 0 unclassified, 1 HII, 2 composite, 3 AGN. | Full NII diagram detections | none |
| `SII_BPT` | Keep `SII_BPT` | — | pixel | code 1 | int16, -1 | −1 unknown, 0 unclassified, 1 HII, 2 LINER, 3 Seyfert. | Full SII diagram detections | none |
| `HALPHA_LUMINOSITY_CORR` | Keep `L_HA` | — | pixel | linear erg/s | float64, NaN | Hα luminosity including Balmer substitutions. | Finite SFR proxy | none |
| `HALPHA_SFR_CORR` | Keep `SFR_HA` | — | pixel | linear M_sun/yr | float64, NaN | Hα-equivalent SFR per pixel with the archived IMF and coefficient. | Finite Hα luminosity | none |
| `LOGSFR_SURFACE_DENSITY` | Keep `LOG_SIGMA_SFR` | — | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Base-10 log of the inclination-adjusted SFR surface density. | Preserve original log support | none |
| `LOGSFR_SURFACE_DENSITY_HII` | View `LOG_SIGMA_SFR` | HII | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in HII. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_SF` | View `LOG_SIGMA_SFR` | SF | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in SF. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_NONHII` | View `LOG_SIGMA_SFR` | NONHII | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in NONHII. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_NONSF` | View `LOG_SIGMA_SFR` | NONSF | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in NONSF. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_UNCLASSIFIED2` | View `LOG_SIGMA_SFR` | UNCLASSIFIED2 | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in UNCLASSIFIED2. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_UNCLASSIFIED1` | View `LOG_SIGMA_SFR` | UNCLASSIFIED1 | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in UNCLASSIFIED1. | Selection and original log support | none |
| `LOGSFR_SURFACE_DENSITY_UPPER` | View `LOG_SIGMA_SFR` | UPPER | pixel | log10 M_sun/yr/kpc2 | float64, NaN | Log surface density in UPPER. | Selection and original log support | none |
| `HALPHA_SFR_CORR_HII` | View `SIGMA_SFR` | HII | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in HII. | Selection and linear surface-density support | none |
| `HALPHA_SFR_CORR_SF` | View `SIGMA_SFR` | SF | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in SF. | Selection and linear surface-density support | none |
| `HALPHA_SFR_CORR_NONHII` | View `SIGMA_SFR` | NONHII | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in NONHII. | Selection and linear surface-density support | none |
| `HALPHA_SFR_CORR_NONSF` | View `SIGMA_SFR` | NONSF | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in NONSF. | Selection and linear surface-density support | none |
| `HALPHA_SFR_CORR_UNCLASSIFIED2` | View `SIGMA_SFR` | UNCLASSIFIED2 | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in UNCLASSIFIED2. | Selection and linear surface-density support | none |
| `HALPHA_SFR_CORR_UNCLASSIFIED1` | View `SIGMA_SFR` | UNCLASSIFIED1 | pixel | linear M_sun/yr/kpc2 | float64, NaN | Linear SFR surface density in UNCLASSIFIED1. | Selection and linear surface-density support | none |
| `O_H_D16_HII` | Keep `O_H_D16_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_D16_SF` | Keep `O_H_D16_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_PG16_HII` | Keep `O_H_PG16_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_PG16_SF` | Keep `O_H_PG16_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2S2_N06_HII` | Keep `O_H_N2S2_N06_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2S2_N06_SF` | Keep `O_H_N2S2_N06_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_O3N2_M13_HII` | Keep `O_H_O3N2_M13_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_O3N2_M13_SF` | Keep `O_H_O3N2_M13_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2_M13_HII` | Keep `O_H_N2_M13_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2_M13_SF` | Keep `O_H_N2_M13_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_O3N2_PP04_HII` | Keep `O_H_O3N2_PP04_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_O3N2_PP04_SF` | Keep `O_H_O3N2_PP04_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2_PP04_HII` | Keep `O_H_N2_PP04_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in HII using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_N2_PP04_SF` | Keep `O_H_N2_PP04_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Strong-line oxygen abundance in SF using the named calibration. | Calibration-specific line detections and range | none |
| `O_H_O3N2_C20_HII` | Keep `O_H_O3N2_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of O3N2 in HII. | Accepted C20 solution | none |
| `O_H_O3N2_C20_SF` | Keep `O_H_O3N2_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of O3N2 in SF. | Accepted C20 solution | none |
| `O_H_O3S2_C20_HII` | Keep `O_H_O3S2_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of O3S2 in HII. | Accepted C20 solution | none |
| `O_H_O3S2_C20_SF` | Keep `O_H_O3S2_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of O3S2 in SF. | Accepted C20 solution | none |
| `O_H_RS32_C20_HII` | Keep `O_H_RS32_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of RS32 in HII. | Accepted C20 solution | none |
| `O_H_RS32_C20_SF` | Keep `O_H_RS32_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of RS32 in SF. | Accepted C20 solution | none |
| `O_H_R3_C20_HII` | Keep `O_H_R3_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of R3 in HII. | Accepted C20 solution | none |
| `O_H_R3_C20_SF` | Keep `O_H_R3_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of R3 in SF. | Accepted C20 solution | none |
| `O_H_N2_C20_HII` | Keep `O_H_N2_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of N2 in HII. | Accepted C20 solution | none |
| `O_H_N2_C20_SF` | Keep `O_H_N2_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of N2 in SF. | Accepted C20 solution | none |
| `O_H_S2_C20_HII` | Keep `O_H_S2_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of S2 in HII. | Accepted C20 solution | none |
| `O_H_S2_C20_SF` | Keep `O_H_S2_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 calibration of S2 in SF. | Accepted C20 solution | none |
| `O_H_O3N2_C20_HII_ERR` | Keep `O_H_O3N2_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for O3N2 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_O3N2_C20_SF_ERR` | Keep `O_H_O3N2_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for O3N2 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_O3S2_C20_HII_ERR` | Keep `O_H_O3S2_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for O3S2 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_O3S2_C20_SF_ERR` | Keep `O_H_O3S2_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for O3S2 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_RS32_C20_HII_ERR` | Keep `O_H_RS32_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for RS32 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_RS32_C20_SF_ERR` | Keep `O_H_RS32_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for RS32 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_R3_C20_HII_ERR` | Keep `O_H_R3_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for R3 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_R3_C20_SF_ERR` | Keep `O_H_R3_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for R3 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_N2_C20_HII_ERR` | Keep `O_H_N2_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for N2 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_N2_C20_SF_ERR` | Keep `O_H_N2_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for N2 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_S2_C20_HII_ERR` | Keep `O_H_S2_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for S2 in HII. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_S2_C20_SF_ERR` | Keep `O_H_S2_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for S2 in SF. | Finite C20 uncertainty | Legacy C20 calibration and line error |
| `O_H_COMBINED_C20_HII` | Keep `O_H_COMBINED_C20_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | C20 inverse-variance weighted oxygen abundance in HII. | At least one finite method with positive finite uncertainty | none |
| `O_H_COMBINED_C20_SF` | Keep `O_H_COMBINED_C20_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | C20 inverse-variance weighted oxygen abundance in SF. | At least one finite method with positive finite uncertainty | none |
| `O_H_COMBINED_C20_HII_ERR` | Keep `O_H_COMBINED_C20_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Combined C20 uncertainty in HII. | Finite combined uncertainty | Formal variance plus weighted method scatter |
| `O_H_COMBINED_C20_SF_ERR` | Keep `O_H_COMBINED_C20_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Combined C20 uncertainty in SF. | Finite combined uncertainty | Formal variance plus weighted method scatter |
| `COMBINED_C20_METHOD` | Keep `COMBINED_C20_METHOD` | — | spatial bin | code 1 | int16, -1 | Dominant weight index. −1 none, 0 O3N2, 1 O3S2, 2 RS32, 3 R3, 4 N2, 5 S2. Several methods may contribute. | Finite combined result | none |
| `O_H_PYQZ_HII` | Keep `O_H_PYQZ_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | pyqz oxygen abundance in HII. | Own pyqz solution | none |
| `O_H_PYQZ_SF` | Keep `O_H_PYQZ_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | pyqz oxygen abundance in SF. | Own pyqz solution | none |
| `O_H_PYQZ_HII_ERR` | Keep `O_H_PYQZ_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | pyqz oxygen abundance uncertainty in HII. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `O_H_PYQZ_SF_ERR` | Keep `O_H_PYQZ_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | pyqz oxygen abundance uncertainty in SF. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `LOG_Q_PYQZ_HII` | Keep `LOG_Q_PYQZ_HII` | HII | spatial bin | log10 cm/s | float64, NaN | pyqz log q in HII. | Own pyqz solution | none |
| `LOG_Q_PYQZ_SF` | Keep `LOG_Q_PYQZ_SF` | SF | spatial bin | log10 cm/s | float64, NaN | pyqz log q in SF. | Own pyqz solution | none |
| `LOG_Q_PYQZ_HII_ERR` | Keep `LOG_Q_PYQZ_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | pyqz log q uncertainty in HII. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `LOG_Q_PYQZ_SF_ERR` | Keep `LOG_Q_PYQZ_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | pyqz log q uncertainty in SF. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `LOG_U_PYQZ_HII` | Keep `LOG_U_PYQZ_HII` | HII | spatial bin | log10 U | float64, NaN | pyqz log U in HII. | Own pyqz solution | none |
| `LOG_U_PYQZ_SF` | Keep `LOG_U_PYQZ_SF` | SF | spatial bin | log10 U | float64, NaN | pyqz log U in SF. | Own pyqz solution | none |
| `LOG_U_PYQZ_HII_ERR` | Keep `LOG_U_PYQZ_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | pyqz log U uncertainty in HII. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `LOG_U_PYQZ_SF_ERR` | Keep `LOG_U_PYQZ_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | pyqz log U uncertainty in SF. | Finite pyqz contour extent | Maximum half-extent of the peak-normalised 0.61 KDE contour |
| `PYQZ_FLAG_HII` | Keep `PYQZ_FLAG_HII` | HII | spatial bin | code 1 | int32, -99 | Raw signed pyqz flag for HII. Preserve package codes and −99 for unevaluated pixels. | Preserve failures | none |
| `PYQZ_FLAG_SF` | Keep `PYQZ_FLAG_SF` | SF | spatial bin | code 1 | int32, -99 | Raw signed pyqz flag for SF. Preserve package codes and −99 for unevaluated pixels. | Preserve failures | none |
| `PYQZ_RS_OFFGRID_HII` | Keep `PYQZ_RS_OFFGRID_HII` | HII | spatial bin | linear % | float64, NaN | Percentage of random draws outside the pyqz grid. | Evaluated pyqz draws | none |
| `PYQZ_RS_OFFGRID_SF` | Keep `PYQZ_RS_OFFGRID_SF` | SF | spatial bin | linear % | float64, NaN | Percentage of random draws outside the pyqz grid. | Evaluated pyqz draws | none |
| `PYQZ_VALID_HII` | Keep `PYQZ_VALID_HII` | HII | spatial bin | code 1 | int16, -99 | Finite oxygen abundance and log q in HII. 1 yes, 0 no, −99 outside gate. | pyqz input gate | none |
| `PYQZ_VALID_SF` | Keep `PYQZ_VALID_SF` | SF | spatial bin | code 1 | int16, -99 | Finite oxygen abundance and log q in SF. 1 yes, 0 no, −99 outside gate. | pyqz input gate | none |
| `O_H_NEBULABAYES_HII` | Keep `O_H_NEBULABAYES_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes posterior mean oxygen abundance in HII. | Finite marginal summary | none |
| `O_H_NEBULABAYES_SF` | Keep `O_H_NEBULABAYES_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes posterior mean oxygen abundance in SF. | Finite marginal summary | none |
| `O_H_NEBULABAYES_HII_CI68_LOW` | Keep `O_H_NEBULABAYES_HII_CI68_LOW` | HII | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes CI68_LOW for oxygen abundance in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `O_H_NEBULABAYES_HII_CI68_HIGH` | Keep `O_H_NEBULABAYES_HII_CI68_HIGH` | HII | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes CI68_HIGH for oxygen abundance in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `O_H_NEBULABAYES_SF_CI68_LOW` | Keep `O_H_NEBULABAYES_SF_CI68_LOW` | SF | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes CI68_LOW for oxygen abundance in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `O_H_NEBULABAYES_SF_CI68_HIGH` | Keep `O_H_NEBULABAYES_SF_CI68_HIGH` | SF | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes CI68_HIGH for oxygen abundance in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `O_H_NEBULABAYES_HII_MODE` | Keep `O_H_NEBULABAYES_HII_MODE` | HII | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes sampled marginal mode of oxygen abundance in HII. | Finite marginal mode | none |
| `O_H_NEBULABAYES_SF_MODE` | Keep `O_H_NEBULABAYES_SF_MODE` | SF | spatial bin | 12+log10 O/H | float64, NaN | NebulaBayes sampled marginal mode of oxygen abundance in SF. | Finite marginal mode | none |
| `LOG_U_NEBULABAYES_HII` | Keep `LOG_U_NEBULABAYES_HII` | HII | spatial bin | log10 U | float64, NaN | NebulaBayes posterior mean log U in HII. | Finite marginal summary | none |
| `LOG_U_NEBULABAYES_SF` | Keep `LOG_U_NEBULABAYES_SF` | SF | spatial bin | log10 U | float64, NaN | NebulaBayes posterior mean log U in SF. | Finite marginal summary | none |
| `LOG_U_NEBULABAYES_HII_CI68_LOW` | Keep `LOG_U_NEBULABAYES_HII_CI68_LOW` | HII | spatial bin | log10 U | float64, NaN | NebulaBayes CI68_LOW for log U in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_U_NEBULABAYES_HII_CI68_HIGH` | Keep `LOG_U_NEBULABAYES_HII_CI68_HIGH` | HII | spatial bin | log10 U | float64, NaN | NebulaBayes CI68_HIGH for log U in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_U_NEBULABAYES_SF_CI68_LOW` | Keep `LOG_U_NEBULABAYES_SF_CI68_LOW` | SF | spatial bin | log10 U | float64, NaN | NebulaBayes CI68_LOW for log U in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_U_NEBULABAYES_SF_CI68_HIGH` | Keep `LOG_U_NEBULABAYES_SF_CI68_HIGH` | SF | spatial bin | log10 U | float64, NaN | NebulaBayes CI68_HIGH for log U in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_U_NEBULABAYES_HII_MODE` | Keep `LOG_U_NEBULABAYES_HII_MODE` | HII | spatial bin | log10 U | float64, NaN | NebulaBayes sampled marginal mode of log U in HII. | Finite marginal mode | none |
| `LOG_U_NEBULABAYES_SF_MODE` | Keep `LOG_U_NEBULABAYES_SF_MODE` | SF | spatial bin | log10 U | float64, NaN | NebulaBayes sampled marginal mode of log U in SF. | Finite marginal mode | none |
| `LOG_PK_NEBULABAYES_HII` | Keep `LOG_PK_NEBULABAYES_HII` | HII | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes posterior mean log(P/k) in HII. | Finite marginal summary | none |
| `LOG_PK_NEBULABAYES_SF` | Keep `LOG_PK_NEBULABAYES_SF` | SF | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes posterior mean log(P/k) in SF. | Finite marginal summary | none |
| `LOG_PK_NEBULABAYES_HII_CI68_LOW` | Keep `LOG_PK_NEBULABAYES_HII_CI68_LOW` | HII | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes CI68_LOW for log(P/k) in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_PK_NEBULABAYES_HII_CI68_HIGH` | Keep `LOG_PK_NEBULABAYES_HII_CI68_HIGH` | HII | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes CI68_HIGH for log(P/k) in HII. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_PK_NEBULABAYES_SF_CI68_LOW` | Keep `LOG_PK_NEBULABAYES_SF_CI68_LOW` | SF | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes CI68_LOW for log(P/k) in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_PK_NEBULABAYES_SF_CI68_HIGH` | Keep `LOG_PK_NEBULABAYES_SF_CI68_HIGH` | SF | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes CI68_HIGH for log(P/k) in SF. | Own finite bound | Equal-tailed 68% interval endpoint |
| `LOG_PK_NEBULABAYES_HII_MODE` | Keep `LOG_PK_NEBULABAYES_HII_MODE` | HII | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes sampled marginal mode of log(P/k) in HII. | Finite marginal mode | none |
| `LOG_PK_NEBULABAYES_SF_MODE` | Keep `LOG_PK_NEBULABAYES_SF_MODE` | SF | spatial bin | log10 K cm-3 | float64, NaN | NebulaBayes sampled marginal mode of log(P/k) in SF. | Finite marginal mode | none |
| `NB_CHI2_RED_HII` | Keep `NB_CHI2_RED_HII` | HII | spatial bin | linear 1 | float64, NaN | NebulaBayes package χ² at the separate marginal modes, excluding the grid error term. | Successful evaluation | none |
| `NB_CHI2_RED_SF` | Keep `NB_CHI2_RED_SF` | SF | spatial bin | linear 1 | float64, NaN | NebulaBayes package χ² at the separate marginal modes, excluding the grid error term. | Successful evaluation | none |
| `NB_NLOCALMAX_HII` | Keep `NB_NLOCALMAX_HII` | HII | spatial bin | code 1 | int16, -99 | Maximum local peak count among the NebulaBayes marginals. | Evaluated marginals | none |
| `NB_NLOCALMAX_SF` | Keep `NB_NLOCALMAX_SF` | SF | spatial bin | code 1 | int16, -99 | Maximum local peak count among the NebulaBayes marginals. | Evaluated marginals | none |
| `NB_FLAG_HII` | Keep `NB_FLAG_HII` | HII | spatial bin | code 1 | int16, -99 | NebulaBayes bits 1, 2 and 4 flag O/H, log U and log(P/k) grid edges, 8 open interval, 16 exception. | Preserve failures | none |
| `NB_FLAG_SF` | Keep `NB_FLAG_SF` | SF | spatial bin | code 1 | int16, -99 | NebulaBayes bits 1, 2 and 4 flag O/H, log U and log(P/k) grid edges, 8 open interval, 16 exception. | Preserve failures | none |
| `NB_OH_RELIABLE_HII` | Keep `NB_OH_RELIABLE_HII` | HII | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_OH_RELIABLE_SF` | Keep `NB_OH_RELIABLE_SF` | SF | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_LOGU_RELIABLE_HII` | Keep `NB_LOGU_RELIABLE_HII` | HII | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_LOGU_RELIABLE_SF` | Keep `NB_LOGU_RELIABLE_SF` | SF | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_LOGPK_RELIABLE_HII` | Keep `NB_LOGPK_RELIABLE_HII` | HII | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_LOGPK_RELIABLE_SF` | Keep `NB_LOGPK_RELIABLE_SF` | SF | spatial bin | code 1 | int16, -99 | Finite mean and 68% interval with the corresponding edge bit clear. 1 yes, 0 no, −99 outside gate. | NebulaBayes input gate | none |
| `NB_VALID_HII` | Keep `NB_VALID_HII` | HII | spatial bin | code 1 | int16, -99 | Finite NebulaBayes means and sampled modes. Individual parameters have separate reliability flags. | NebulaBayes input gate | none |
| `NB_VALID_SF` | Keep `NB_VALID_SF` | SF | spatial bin | code 1 | int16, -99 | Finite NebulaBayes means and sampled modes. Individual parameters have separate reliability flags. | NebulaBayes input gate | none |
| `O_H_JY22_HII` | Keep `O_H_JY22_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 posterior mean post-depletion oxygen abundance in HII. | Finite marginal summary | none |
| `O_H_JY22_SF` | Keep `O_H_JY22_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 posterior mean post-depletion oxygen abundance in SF. | Finite marginal summary | none |
| `O_H_JY22_HII_16` | Keep `O_H_JY22_HII_16` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 16 for post-depletion oxygen abundance in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_HII_84` | Keep `O_H_JY22_HII_84` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 84 for post-depletion oxygen abundance in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_SF_16` | Keep `O_H_JY22_SF_16` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 16 for post-depletion oxygen abundance in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_SF_84` | Keep `O_H_JY22_SF_84` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 84 for post-depletion oxygen abundance in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_PREDEP_HII` | Keep `O_H_JY22_PREDEP_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 posterior mean native pre-depletion oxygen abundance in HII. | Finite marginal summary | none |
| `O_H_JY22_PREDEP_SF` | Keep `O_H_JY22_PREDEP_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 posterior mean native pre-depletion oxygen abundance in SF. | Finite marginal summary | none |
| `O_H_JY22_PREDEP_HII_16` | Keep `O_H_JY22_PREDEP_HII_16` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 16 for native pre-depletion oxygen abundance in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_PREDEP_HII_84` | Keep `O_H_JY22_PREDEP_HII_84` | HII | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 84 for native pre-depletion oxygen abundance in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_PREDEP_SF_16` | Keep `O_H_JY22_PREDEP_SF_16` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 16 for native pre-depletion oxygen abundance in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `O_H_JY22_PREDEP_SF_84` | Keep `O_H_JY22_PREDEP_SF_84` | SF | spatial bin | 12+log10 O/H | float64, NaN | JY22 percentile 84 for native pre-depletion oxygen abundance in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `LOG_U_JY22_HII` | Keep `LOG_U_JY22_HII` | HII | spatial bin | log10 U | float64, NaN | JY22 posterior mean log U in HII. | Finite marginal summary | none |
| `LOG_U_JY22_SF` | Keep `LOG_U_JY22_SF` | SF | spatial bin | log10 U | float64, NaN | JY22 posterior mean log U in SF. | Finite marginal summary | none |
| `LOG_U_JY22_HII_16` | Keep `LOG_U_JY22_HII_16` | HII | spatial bin | log10 U | float64, NaN | JY22 percentile 16 for log U in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `LOG_U_JY22_HII_84` | Keep `LOG_U_JY22_HII_84` | HII | spatial bin | log10 U | float64, NaN | JY22 percentile 84 for log U in HII. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `LOG_U_JY22_SF_16` | Keep `LOG_U_JY22_SF_16` | SF | spatial bin | log10 U | float64, NaN | JY22 percentile 16 for log U in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `LOG_U_JY22_SF_84` | Keep `LOG_U_JY22_SF_84` | SF | spatial bin | log10 U | float64, NaN | JY22 percentile 84 for log U in SF. | Own finite percentile | Equal-tailed 68% interval endpoint |
| `JY22_CHI2_MIN_HII` | Keep `JY22_CHI2_MIN_HII` | HII | spatial bin | linear 1 | float64, NaN | JY22 minimum χ². | Finite best fit | none |
| `JY22_CHI2_MIN_SF` | Keep `JY22_CHI2_MIN_SF` | SF | spatial bin | linear 1 | float64, NaN | JY22 minimum χ². | Finite best fit | none |
| `JY22_RESID_N2_HII` | Keep `JY22_RESID_N2_HII` | HII | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_N2_SF` | Keep `JY22_RESID_N2_SF` | SF | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_S2_HII` | Keep `JY22_RESID_S2_HII` | HII | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_S2_SF` | Keep `JY22_RESID_S2_SF` | SF | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_R3_HII` | Keep `JY22_RESID_R3_HII` | HII | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_R3_SF` | Keep `JY22_RESID_R3_SF` | SF | spatial bin | log10 residual dex | float64, NaN | Observed minus model log ratio at the JY22 best fit. | Finite best fit | none |
| `JY22_RESID_NORM_HII` | Keep `JY22_RESID_NORM_HII` | HII | spatial bin | log10 residual dex | float64, NaN | Euclidean norm of the three JY22 log residuals. | All three residuals | none |
| `JY22_RESID_NORM_SF` | Keep `JY22_RESID_NORM_SF` | SF | spatial bin | log10 residual dex | float64, NaN | Euclidean norm of the three JY22 log residuals. | All three residuals | none |
| `JY22_FLAG_HII` | Keep `JY22_FLAG_HII` | HII | spatial bin | code 1 | int16, -99 | JY22 bits 1 and 2 flag O/H and log U edges, 4 invalid posterior, 8 invalid covariance, 16 exception, 32 χ² above 25. | Preserve failures | none |
| `JY22_FLAG_SF` | Keep `JY22_FLAG_SF` | SF | spatial bin | code 1 | int16, -99 | JY22 bits 1 and 2 flag O/H and log U edges, 4 invalid posterior, 8 invalid covariance, 16 exception, 32 χ² above 25. | Preserve failures | none |
| `JY22_FIT_OK_HII` | Keep `JY22_FIT_OK_HII` | HII | spatial bin | code 1 | int16, -99 | Valid JY22 solution passing the empirical χ² ≤ 25 cut. | JY22 input gate | none |
| `JY22_FIT_OK_SF` | Keep `JY22_FIT_OK_SF` | SF | spatial bin | code 1 | int16, -99 | Valid JY22 solution passing the empirical χ² ≤ 25 cut. | JY22 input gate | none |
| `JY22_VALID_HII` | Keep `JY22_VALID_HII` | HII | spatial bin | code 1 | int16, -99 | Finite JY22 summaries and residuals, including poor fits. | JY22 input gate | none |
| `JY22_VALID_SF` | Keep `JY22_VALID_SF` | SF | spatial bin | code 1 | int16, -99 | Finite JY22 summaries and residuals, including poor fits. | JY22 input gate | none |
| `NE_SII` | Keep `NE_SII` | — | spatial bin | linear cm-3 | float64, NaN | [S II] electron density evaluated at 10000 K with a floor of 20 cm⁻³. | Valid [S II] doublet and solver result or floor | none |
| `NE_SII_ALL` | Keep `NE_SII_ALL` | — | spatial bin | linear cm-3 | float64, NaN | [S II] density with missing values filled at 20 cm⁻³ where V_STARS2 is finite. | Finite V_STARS2 | none |
| `NE_SII_ERR` | Keep `NE_SII_ERR` | — | spatial bin | linear cm-3 | float64, NaN | [S II] electron density uncertainty, zero where fixed at 20. | Finite propagated uncertainty | Legacy perturbed ratio |
| `TE_NII_HII` | Keep `TE_NII_HII` | HII | spatial bin | linear K | float64, NaN | [N II] electron temperature in HII. | Own temperature solution | none |
| `TE_NII_SF` | Keep `TE_NII_SF` | SF | spatial bin | linear K | float64, NaN | [N II] electron temperature in SF. | Own temperature solution | none |
| `TE_SIII_BR24_HII` | Keep `TE_SIII_BR24_HII` | HII | spatial bin | linear K | float64, NaN | BR24 [S III] temperature using 6312/(9069+9532) with 9532 estimated as 2.5 times 9069 in HII. | Own temperature solution | none |
| `TE_SIII_BR24_SF` | Keep `TE_SIII_BR24_SF` | SF | spatial bin | linear K | float64, NaN | BR24 [S III] temperature using 6312/(9069+9532) with 9532 estimated as 2.5 times 9069 in SF. | Own temperature solution | none |
| `TE_OIII_BR24_HII` | Keep `TE_OIII_BR24_HII` | HII | spatial bin | linear K | float64, NaN | BR24 inferred [O III] temperature in HII. | Own temperature solution | none |
| `TE_OIII_BR24_SF` | Keep `TE_OIII_BR24_SF` | SF | spatial bin | linear K | float64, NaN | BR24 inferred [O III] temperature in SF. | Own temperature solution | none |
| `TE_OIII_NII_CHAIN_HII` | Keep `TE_OIII_NII_CHAIN_HII` | HII | spatial bin | linear K | float64, NaN | [O III] temperature inferred through the [N II] chain in HII. | Own temperature solution | none |
| `TE_OIII_NII_CHAIN_SF` | Keep `TE_OIII_NII_CHAIN_SF` | SF | spatial bin | linear K | float64, NaN | [O III] temperature inferred through the [N II] chain in SF. | Own temperature solution | none |
| `TE_NII_HII_ERR` | Keep `TE_NII_HII_ERR` | HII | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_NII_SF_ERR` | Keep `TE_NII_SF_ERR` | SF | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_SIII_BR24_HII_ERR` | Keep `TE_SIII_BR24_HII_ERR` | HII | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_SIII_BR24_SF_ERR` | Keep `TE_SIII_BR24_SF_ERR` | SF | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_OIII_BR24_HII_ERR` | Keep `TE_OIII_BR24_HII_ERR` | HII | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_OIII_BR24_SF_ERR` | Keep `TE_OIII_BR24_SF_ERR` | SF | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_OIII_NII_CHAIN_HII_ERR` | Keep `TE_OIII_NII_CHAIN_HII_ERR` | HII | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `TE_OIII_NII_CHAIN_SF_ERR` | Keep `TE_OIII_NII_CHAIN_SF_ERR` | SF | spatial bin | linear K | float64, NaN | Uncertainty on the corresponding temperature. | Own finite uncertainty | Legacy propagated temperature error |
| `O_PLUS_BR24_HII` | Keep `O_PLUS_BR24_HII` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ in HII from the named temperature chain. | Own ionic solution | none |
| `O_PLUS_BR24_SF` | Keep `O_PLUS_BR24_SF` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ in SF from the named temperature chain. | Own ionic solution | none |
| `O_PLUS_NII_OII7325_HII` | Keep `O_PLUS_NII_OII7325_HII` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ in HII from the named temperature chain. | Own ionic solution | none |
| `O_PLUS_NII_OII7325_SF` | Keep `O_PLUS_NII_OII7325_SF` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ in SF from the named temperature chain. | Own ionic solution | none |
| `O_PLUS_BR24_HII_ERR` | Keep `O_PLUS_BR24_HII_ERR` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ uncertainty in HII. | Own finite uncertainty | Legacy propagated ionic error |
| `O_PLUS_BR24_SF_ERR` | Keep `O_PLUS_BR24_SF_ERR` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ uncertainty in SF. | Own finite uncertainty | Legacy propagated ionic error |
| `O_PLUS_NII_OII7325_HII_ERR` | Keep `O_PLUS_NII_OII7325_HII_ERR` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ uncertainty in HII. | Own finite uncertainty | Legacy propagated ionic error |
| `O_PLUS_NII_OII7325_SF_ERR` | Keep `O_PLUS_NII_OII7325_SF_ERR` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O+/H+ uncertainty in SF. | Own finite uncertainty | Legacy propagated ionic error |
| `O_DPLUS_BR24_HII` | Keep `O_DPLUS_BR24_HII` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ in HII from the named temperature chain. | Own ionic solution | none |
| `O_DPLUS_BR24_SF` | Keep `O_DPLUS_BR24_SF` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ in SF from the named temperature chain. | Own ionic solution | none |
| `O_DPLUS_NII_OII7325_HII` | Keep `O_DPLUS_NII_OII7325_HII` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ in HII from the named temperature chain. | Own ionic solution | none |
| `O_DPLUS_NII_OII7325_SF` | Keep `O_DPLUS_NII_OII7325_SF` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ in SF from the named temperature chain. | Own ionic solution | none |
| `O_DPLUS_BR24_HII_ERR` | Keep `O_DPLUS_BR24_HII_ERR` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ uncertainty in HII. | Own finite uncertainty | Legacy propagated ionic error |
| `O_DPLUS_BR24_SF_ERR` | Keep `O_DPLUS_BR24_SF_ERR` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ uncertainty in SF. | Own finite uncertainty | Legacy propagated ionic error |
| `O_DPLUS_NII_OII7325_HII_ERR` | Keep `O_DPLUS_NII_OII7325_HII_ERR` | HII | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ uncertainty in HII. | Own finite uncertainty | Legacy propagated ionic error |
| `O_DPLUS_NII_OII7325_SF_ERR` | Keep `O_DPLUS_NII_OII7325_SF_ERR` | SF | spatial bin | linear ion/H+ | float64, NaN | Linear O++/H+ uncertainty in SF. | Own finite uncertainty | Legacy propagated ionic error |
| `O_H_BR24_DIRECT_HII` | Keep `O_H_BR24_DIRECT_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in HII. | Own finite abundance solution | none |
| `O_H_BR24_DIRECT_SF` | Keep `O_H_BR24_DIRECT_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in SF. | Own finite abundance solution | none |
| `O_H_NII_OII7325_HII` | Keep `O_H_NII_OII7325_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in HII. | Own finite abundance solution | none |
| `O_H_NII_OII7325_SF` | Keep `O_H_NII_OII7325_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in SF. | Own finite abundance solution | none |
| `O_H_NII_K25_HII` | Keep `O_H_NII_K25_HII` | HII | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in HII. | Own finite abundance solution | none |
| `O_H_NII_K25_SF` | Keep `O_H_NII_K25_SF` | SF | spatial bin | 12+log10 O/H | float64, NaN | Oxygen abundance from the indicated temperature method in SF. | Own finite abundance solution | none |
| `O_H_BR24_DIRECT_HII_ERR` | Keep `O_H_BR24_DIRECT_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `O_H_BR24_DIRECT_SF_ERR` | Keep `O_H_BR24_DIRECT_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `O_H_NII_OII7325_HII_ERR` | Keep `O_H_NII_OII7325_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `O_H_NII_OII7325_SF_ERR` | Keep `O_H_NII_OII7325_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `O_H_NII_K25_HII_ERR` | Keep `O_H_NII_K25_HII_ERR` | HII | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `O_H_NII_K25_SF_ERR` | Keep `O_H_NII_K25_SF_ERR` | SF | spatial bin | log10 error dex | float64, NaN | Uncertainty for the corresponding oxygen abundance. | Own finite uncertainty | Legacy propagated abundance error |
| `NE_SII_FIXED20` | Keep `NE_SII_FIXED20` | — | spatial bin | boolean 1 | int16, 0 | Density fixed at the adopted floor of 20 cm⁻³. | All pixels | none |
| `NE_SII_EXACT_HIDEN` | Keep `NE_SII_EXACT_HIDEN` | — | spatial bin | boolean 1 | int16, 0 | Exact PyNeb high-density fallback used. | All pixels | none |
| `BR24_DIRECT_VALID_HII` | Keep `BR24_DIRECT_VALID_HII` | HII | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in HII. The abundance may still be unavailable. | Method input selection | none |
| `BR24_DIRECT_VALID_SF` | Keep `BR24_DIRECT_VALID_SF` | SF | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in SF. The abundance may still be unavailable. | Method input selection | none |
| `NII_OII7325_VALID_HII` | Keep `NII_OII7325_VALID_HII` | HII | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in HII. The abundance may still be unavailable. | Method input selection | none |
| `NII_OII7325_VALID_SF` | Keep `NII_OII7325_VALID_SF` | SF | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in SF. The abundance may still be unavailable. | Method input selection | none |
| `NII_K25_VALID_HII` | Keep `NII_K25_VALID_HII` | HII | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in HII. The abundance may still be unavailable. | Method input selection | none |
| `NII_K25_VALID_SF` | Keep `NII_K25_VALID_SF` | SF | spatial bin | boolean 1 | int16, 0 | Input gate for the indicated method in SF. The abundance may still be unavailable. | Method input selection | none |
| `PRIMARY` | Keep `PRIMARY` | — | file | header | uint8, none | Preserve augmented gas metadata including dust, classification, calibration and model settings. | Header only | none |
| `BIN_ID` | Reference `BIN_ID` | — | pixel | code identifier | float64, upstream | Native gas fit bin ID. Keep distinct from spatial BINID. | Native gas grid | none |
| `V_STARS2` | Reference `V_STARS2` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `SIGMA_STARS2` | Reference `SIGMA_STARS2` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `CHI2_TOT` | Reference `CHI2_TOT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `NII_HA_BPT` | Reference `NII_HA_BPT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `SII_HA_BPT` | Reference `SII_HA_BPT` | — | gas bin | native undeclared | float64, upstream | Native stellar kinematics, fit statistic or nGIST BPT output. Preserve separately from corrected BPT classes. | Native gas grid | none |
| `HB4861_FLUX` | Reference `HB4861_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed HB4861 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OIII4958_FLUX` | Reference `OIII4958_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OIII4958 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OIII5006_FLUX` | Reference `OIII5006_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OIII5006 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII5754_FLUX` | Reference `NII5754_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII5754 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OI6300_FLUX` | Reference `OI6300_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OI6300 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SIII6312_FLUX` | Reference `SIII6312_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SIII6312 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OI6363_FLUX` | Reference `OI6363_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OI6363 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII6548_FLUX` | Reference `NII6548_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII6548 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `HA6562_FLUX` | Reference `HA6562_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed HA6562 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `NII6583_FLUX` | Reference `NII6583_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed NII6583 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SII6716_FLUX` | Reference `SII6716_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SII6716 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `SII6730_FLUX` | Reference `SII6730_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed SII6730 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OII7318_FLUX` | Reference `OII7318_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OII7318 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OII7319_FLUX` | Reference `OII7319_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OII7319 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OII7329_FLUX` | Reference `OII7329_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OII7329 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `OII7330_FLUX` | Reference `OII7330_FLUX` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Observed OII7330 flux. Use the frozen gas recipe scale only for the paired inputs. | Native gas grid | none |
| `HB4861_FLUX_ERR` | Reference `HB4861_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported HB4861 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OIII4958_FLUX_ERR` | Reference `OIII4958_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OIII4958 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OIII5006_FLUX_ERR` | Reference `OIII5006_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OIII5006 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII5754_FLUX_ERR` | Reference `NII5754_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII5754 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OI6300_FLUX_ERR` | Reference `OI6300_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OI6300 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SIII6312_FLUX_ERR` | Reference `SIII6312_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SIII6312 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OI6363_FLUX_ERR` | Reference `OI6363_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OI6363 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII6548_FLUX_ERR` | Reference `NII6548_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII6548 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `HA6562_FLUX_ERR` | Reference `HA6562_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported HA6562 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `NII6583_FLUX_ERR` | Reference `NII6583_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported NII6583 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SII6716_FLUX_ERR` | Reference `SII6716_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SII6716 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `SII6730_FLUX_ERR` | Reference `SII6730_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported SII6730 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OII7318_FLUX_ERR` | Reference `OII7318_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OII7318 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OII7319_FLUX_ERR` | Reference `OII7319_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OII7319 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OII7329_FLUX_ERR` | Reference `OII7329_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OII7329 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `OII7330_FLUX_ERR` | Reference `OII7330_FLUX_ERR` | — | gas bin | linear 1e-20 erg s-1 cm-2 (recipe) | float64, upstream | Reported OII7330 flux error on the same scale as its native flux. | Native gas grid | Native fit error |
| `HB4861_VEL` | Reference `HB4861_VEL` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_VEL` | Reference `OIII4958_VEL` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_VEL` | Reference `OIII5006_VEL` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_VEL` | Reference `NII5754_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_VEL` | Reference `OI6300_VEL` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_VEL` | Reference `SIII6312_VEL` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_VEL` | Reference `OI6363_VEL` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_VEL` | Reference `NII6548_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_VEL` | Reference `HA6562_VEL` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_VEL` | Reference `NII6583_VEL` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_VEL` | Reference `SII6716_VEL` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_VEL` | Reference `SII6730_VEL` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7318_VEL` | Reference `OII7318_VEL` | — | gas bin | native undeclared | float64, upstream | Native OII7318 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7319_VEL` | Reference `OII7319_VEL` | — | gas bin | native undeclared | float64, upstream | Native OII7319 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7329_VEL` | Reference `OII7329_VEL` | — | gas bin | native undeclared | float64, upstream | Native OII7329 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7330_VEL` | Reference `OII7330_VEL` | — | gas bin | native undeclared | float64, upstream | Native OII7330 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_SIGMA` | Reference `HB4861_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_SIGMA` | Reference `OIII4958_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_SIGMA` | Reference `OIII5006_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_SIGMA` | Reference `NII5754_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_SIGMA` | Reference `OI6300_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_SIGMA` | Reference `SIII6312_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_SIGMA` | Reference `OI6363_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_SIGMA` | Reference `NII6548_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_SIGMA` | Reference `HA6562_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_SIGMA` | Reference `NII6583_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_SIGMA` | Reference `SII6716_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_SIGMA` | Reference `SII6730_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7318_SIGMA` | Reference `OII7318_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OII7318 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7319_SIGMA` | Reference `OII7319_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OII7319 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7329_SIGMA` | Reference `OII7329_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OII7329 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7330_SIGMA` | Reference `OII7330_SIGMA` | — | gas bin | native undeclared | float64, upstream | Native OII7330 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_SIGMA_CORR` | Reference `HB4861_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native HB4861 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII4958_SIGMA_CORR` | Reference `OIII4958_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OIII4958 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OIII5006_SIGMA_CORR` | Reference `OIII5006_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OIII5006 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII5754_SIGMA_CORR` | Reference `NII5754_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII5754 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6300_SIGMA_CORR` | Reference `OI6300_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OI6300 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SIII6312_SIGMA_CORR` | Reference `SIII6312_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SIII6312 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OI6363_SIGMA_CORR` | Reference `OI6363_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OI6363 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6548_SIGMA_CORR` | Reference `NII6548_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII6548 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HA6562_SIGMA_CORR` | Reference `HA6562_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native HA6562 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `NII6583_SIGMA_CORR` | Reference `NII6583_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native NII6583 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6716_SIGMA_CORR` | Reference `SII6716_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SII6716 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `SII6730_SIGMA_CORR` | Reference `SII6730_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native SII6730 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7318_SIGMA_CORR` | Reference `OII7318_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OII7318 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7319_SIGMA_CORR` | Reference `OII7319_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OII7319 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7329_SIGMA_CORR` | Reference `OII7329_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OII7329 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `OII7330_SIGMA_CORR` | Reference `OII7330_SIGMA_CORR` | — | gas bin | native undeclared | float64, upstream | Native OII7330 fit parameter or dispersion correction. The FITS BUNIT is absent. | Native gas grid | none |
| `HB4861_VEL_ERR` | Reference `HB4861_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HB4861. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII4958_VEL_ERR` | Reference `OIII4958_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII4958. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII5006_VEL_ERR` | Reference `OIII5006_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII5006. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII5754_VEL_ERR` | Reference `NII5754_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII5754. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6300_VEL_ERR` | Reference `OI6300_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6300. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SIII6312_VEL_ERR` | Reference `SIII6312_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SIII6312. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6363_VEL_ERR` | Reference `OI6363_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6363. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6548_VEL_ERR` | Reference `NII6548_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6548. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HA6562_VEL_ERR` | Reference `HA6562_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HA6562. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6583_VEL_ERR` | Reference `NII6583_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6583. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6716_VEL_ERR` | Reference `SII6716_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6716. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6730_VEL_ERR` | Reference `SII6730_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6730. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7318_VEL_ERR` | Reference `OII7318_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7318. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7319_VEL_ERR` | Reference `OII7319_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7319. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7329_VEL_ERR` | Reference `OII7329_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7329. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7330_VEL_ERR` | Reference `OII7330_VEL_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7330. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HB4861_SIGMA_ERR` | Reference `HB4861_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HB4861. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII4958_SIGMA_ERR` | Reference `OIII4958_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII4958. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OIII5006_SIGMA_ERR` | Reference `OIII5006_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OIII5006. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII5754_SIGMA_ERR` | Reference `NII5754_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII5754. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6300_SIGMA_ERR` | Reference `OI6300_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6300. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SIII6312_SIGMA_ERR` | Reference `SIII6312_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SIII6312. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OI6363_SIGMA_ERR` | Reference `OI6363_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OI6363. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6548_SIGMA_ERR` | Reference `NII6548_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6548. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `HA6562_SIGMA_ERR` | Reference `HA6562_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for HA6562. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `NII6583_SIGMA_ERR` | Reference `NII6583_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for NII6583. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6716_SIGMA_ERR` | Reference `SII6716_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6716. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `SII6730_SIGMA_ERR` | Reference `SII6730_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for SII6730. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7318_SIGMA_ERR` | Reference `OII7318_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7318. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7319_SIGMA_ERR` | Reference `OII7319_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7319. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7329_SIGMA_ERR` | Reference `OII7329_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7329. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7330_SIGMA_ERR` | Reference `OII7330_SIGMA_ERR` | — | gas bin | native undeclared | float64, upstream | Reported nGIST fit error for OII7330. Preserve missing BUNIT. | Native gas grid | Native fit error |
| `OII7318_FLUX_CORR` | Keep `OII7318_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OII7318 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OII7319_FLUX_CORR` | Keep `OII7319_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OII7319 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OII7329_FLUX_CORR` | Keep `OII7329_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OII7329 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OII7330_FLUX_CORR` | Keep `OII7330_FLUX_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Dust-corrected OII7330 diagnostic flux. Detection is a separate test. | Own finite pixels | none |
| `OII7318_FLUX_ERR_CORR` | Keep `OII7318_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OII7318 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OII7319_FLUX_ERR_CORR` | Keep `OII7319_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OII7319 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OII7329_FLUX_ERR_CORR` | Keep `OII7329_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OII7329 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OII7330_FLUX_ERR_CORR` | Keep `OII7330_FLUX_ERR_CORR` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Scaled OII7330 error and the E(B−V) contribution added in quadrature. | Own finite pixels | Propagated 1σ |
| `OII7318_FLUX_CORR_HII` | View `OII7318_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7318 flux in HII. | Selection and own source support | none |
| `OII7318_FLUX_CORR_SF` | View `OII7318_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7318 flux in SF. | Selection and own source support | none |
| `OII7319_FLUX_CORR_HII` | View `OII7319_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7319 flux in HII. | Selection and own source support | none |
| `OII7319_FLUX_CORR_SF` | View `OII7319_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7319 flux in SF. | Selection and own source support | none |
| `OII7329_FLUX_CORR_HII` | View `OII7329_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7329 flux in HII. | Selection and own source support | none |
| `OII7329_FLUX_CORR_SF` | View `OII7329_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7329 flux in SF. | Selection and own source support | none |
| `OII7330_FLUX_CORR_HII` | View `OII7330_FLUX_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7330 flux in HII. | Selection and own source support | none |
| `OII7330_FLUX_CORR_SF` | View `OII7330_FLUX_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7330 flux in SF. | Selection and own source support | none |
| `OII7318_FLUX_ERR_CORR_HII` | View `OII7318_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7318 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OII7318_FLUX_ERR_CORR_SF` | View `OII7318_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7318 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OII7319_FLUX_ERR_CORR_HII` | View `OII7319_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7319 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OII7319_FLUX_ERR_CORR_SF` | View `OII7319_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7319 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OII7329_FLUX_ERR_CORR_HII` | View `OII7329_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7329 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OII7329_FLUX_ERR_CORR_SF` | View `OII7329_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7329 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |
| `OII7330_FLUX_ERR_CORR_HII` | View `OII7330_FLUX_ERR_CORR` | HII | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7330 flux uncertainty in HII. | Selection and own error support | Propagated 1σ |
| `OII7330_FLUX_ERR_CORR_SF` | View `OII7330_FLUX_ERR_CORR` | SF | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Corrected OII7330 flux uncertainty in SF. | Selection and own error support | Propagated 1σ |

### stellar

| Legacy name | Action and target | Selection | Domain | Scale and quantity | Type and fill | Definition | Validity | Uncertainty |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `PRIMARY` | Keep `PRIMARY` | — | file | header | uint8, none | Preserve augmented stellar primary metadata and original header identity. | Header only | none |
| `BINID` | Reference `BINID` | — | pixel | code identifier | float64, upstream | Spatial assignment for the matching wavelength run. SFH16 inherits regular 7000 assignments. | Finite nonnegative spatial bin | none |
| `FLUX` | Reference `FLUX` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `SNR` | Reference `SNR` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `SNRBIN` | Reference `SNRBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `XBIN` | Reference `XBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `YBIN` | Reference `YBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `FLUX_R_corr` | Keep `FLUX_R_CORR` | — | pixel | linear nanomaggies | float64, NaN | Attenuation-corrected synthetic R flux per pixel from the bin mean. | Bin member with valid cube photometry | none |
| `FLUX_R_corr_ERR` | Keep `FLUX_R_CORR_ERR` | — | pixel | linear nanomaggies | float64, NaN | Corrected R flux uncertainty. | Finite propagated uncertainty | Legacy propagated 1σ |
| `ML_R` | Keep `ML_R` | — | stellar bin | linear Msol/Lsol_R | float64, NaN | Stellar R mass-to-light ratio for the selected fit and light normalisation. | Matched SFH weights and template grid | none |
| `LOGMSTAR` | Keep `LOGMSTAR` | — | pixel | log10 Msol | float64, NaN | Stellar mass per valid pixel from bin-mean R luminosity and stellar M/L. | Positive finite stellar mass | none |
| `LOGMASS_SURFACE_DENSITY` | Keep `LOGMASS_SURFACE_DENSITY` | — | pixel | log10 Msol/kpc2 | float64, NaN | Stellar mass per projected pixel area with the applied inclination correction. | Positive finite stellar surface density | none |
| `LOGMSTAR_ERR` | Keep `LOGMSTAR_ERR` | — | pixel | log10 error dex | float64, NaN | Uncertainty on the corresponding logarithmic stellar quantity. | Finite propagated uncertainty | Photometry and attenuation only, excluding M/L, distance and geometry systematics |
| `LOGMASS_SURFACE_DENSITY_ERR` | Keep `LOGMASS_SURFACE_DENSITY_ERR` | — | pixel | log10 error dex | float64, NaN | Uncertainty on the corresponding logarithmic stellar quantity. | Finite propagated uncertainty | Photometry and attenuation only, excluding M/L, distance and geometry systematics |
| `MAGNITUDE_R` | Keep `MAGNITUDE_R` | — | pixel | magnitude mag_AB | float64, NaN | Synthetic AB magnitude of the mean R flux per valid pixel. UNCORRECTED supplies the R-band EW comparison. | Finite magnitude | none |
| `MAGNITUDE_R_UNCORRECTED` | Keep `MAGNITUDE_R_UNCORRECTED` | — | pixel | magnitude mag_AB | float64, NaN | Synthetic AB magnitude of the mean R flux per valid pixel. UNCORRECTED supplies the R-band EW comparison. | Finite magnitude | none |
| `MAGNITUDE_R_ERR` | Keep `MAGNITUDE_R_ERR` | — | pixel | magnitude mag_AB | float64, NaN | AB magnitude uncertainty for the corresponding R image. | Finite uncertainty | Legacy propagated 1σ in mag |
| `MAGNITUDE_R_UNCORRECTED_ERR` | Keep `MAGNITUDE_R_UNCORRECTED_ERR` | — | pixel | magnitude mag_AB | float64, NaN | AB magnitude uncertainty for the corresponding R image. | Finite uncertainty | Legacy propagated 1σ in mag |
| `PRIMARY` | Keep `PRIMARY` | — | file | header | uint8, none | Preserve augmented stellar primary metadata and original header identity. | Header only | none |
| `BINID` | Reference `BINID` | — | pixel | code identifier | float64, upstream | Spatial assignment for the matching wavelength run. SFH16 inherits regular 7000 assignments. | Finite nonnegative spatial bin | none |
| `FLUX` | Reference `FLUX` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `SNR` | Reference `SNR` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `SNRBIN` | Reference `SNRBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `XBIN` | Reference `XBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |
| `YBIN` | Reference `YBIN` | — | spatial binning | native undeclared | float64, upstream | Original spatial flux, signal-to-noise or bin coordinates. Preserve native units and nulls. | Native grid and signed bin convention | none |

### ewha

| Legacy name | Action and target | Selection | Domain | Scale and quantity | Type and fill | Definition | Validity | Uncertainty |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `OBS_HA6562_FLUX` | Keep `OBS_HA6562_FLUX` | — | spatial bin | linear 1e-20 erg s-1 cm-2 | float64, NaN | Legacy primary image of per-bin observed Hα, broadcast over the bin. Preserve primary cards. | Finite observed Hα | none |
| `CONT_HA_MEAN` | Keep `CONT_HA_MEAN` | — | spatial bin | linear erg s-1 cm-2 Angstrom-1 | float64, NaN | Mean rest-frame flux density over the Hα window shifted by galaxy redshift and gas velocity. | Finite continuum samples | none |
| `CONT_HA_NPIX` | Keep `CONT_HA_NPIX` | — | spatial bin | linear count | int16, 0 | Count of finite spatial and wavelength samples in the bin and shifted window. | Nonnegative count | none |
| `OBS_R_FLUX` | Keep `OBS_R_FLUX` | — | spatial bin | linear nanomaggies | float64, NaN | R flux from the matching regular MAGNITUDE_R_UNCORRECTED. | Finite regular uncorrected photometry | none |
| `CONT_HA_RBAND` | Keep `CONT_HA_RBAND` | — | spatial bin | linear erg s-1 cm-2 Angstrom-1 | float64, NaN | R-based spectral flux density at the legacy Hα reference wavelength. | Finite R continuum | none |
| `PROXY_EWHA` | Keep `PROXY_EWHA` | — | spatial bin | linear Angstrom | float64, NaN | Observed Hα divided by the measured spectral continuum. | Finite observed Hα and finite positive spectral continuum | none |
| `PSEUDO_EWHA` | Keep `PSEUDO_EWHA` | — | spatial bin | linear Angstrom | float64, NaN | Legacy Hα EW estimate from synthetic R photometry. | Finite observed Hα and finite positive R-based continuum | none |
