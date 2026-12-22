# SIGMAnGO

**Stellar and Ionised Gas properties from the MAUVE-MUSE Analysis of nGIST Outputs**

SIGMAnGO is a Python pipeline in development for producing value-added maps and
integrated measurements of stellar mass, star formation, dust attenuation
and ionised gas properties from MAUVE-MUSE observations.

## Building SIGMAnGO for v0.1

The current priority is to define what SIGMAnGO derives from nGIST
and how users find and interpret each result in a FITS file. Start with
the [native FITS review](docs/native-fits.md) and
[calculation guide](docs/calculations.md). The first proposed release
is a software release on GitHub. The frozen local candidate provides
a comparison point while the native format is under review.

New [stellar schema 0.2](docs/stellar.md#what-the-images-measure) files
have 14 HDUs, or 15 when nGIST Monte Carlo weights support an R-band M/L
uncertainty. `read_fresh` also opens the earlier 19-HDU stellar products.

For the **local 0.1.0rc1 candidate**, start with the
[clean installation and synthetic EW example](docs/installation.md).
The [worked recipes](docs/recipes.md) cover private builds, integrated
spectra and regional export. See [recovery](docs/troubleshooting.md)
and [compatibility](CHANGELOG.md) before using a saved build.
The remaining development workflows use the full checkout.

## Using SIGMAnGO for MAUVE-MUSE

The sections below describe project workflows and validation evidence.
We will revisit CANFAR deployment and prepare reusable usage examples
after the first software release attempt.

See [local operations](docs/operations.md) for original nGIST retrieval,
verified private backups and single regional exports. The offline
transfer helper lives in the checkout and requires a reviewed receipt
before copying files.

## Check local validation coverage

Use the [validation matrix](docs/validation.md) to find the evidence
for a cube, wavelength, fit and module. Read inherited maps, archive
conversions and native calculations separately. Each has independent
input, schema, numerical, consumer and scientific checks. The D10 links
identify integrated measurements and the selected EW runs.

The [NGC4698 recount](docs/validation.md#ngc4698-continuum-counts)
confirms signed 16-bit overflow in the inherited EW sample counts.
The fresh continuum mean and proxy EW agree exactly with the archive.
Use wide counts verified against the original continuum for quality cuts.

The [spatial comparison](docs/spatial-validation.md) follows fluxes,
uncertainties, classifications and model quality across the inherited
7000 Å maps. It also compares the seven native IC3392 products with
their historical references. The difference maps separate changes in
the C20 and red [O II] calculations from numerical residuals.

The separate [NGC4321 comparison](docs/validation.md#ngc4321-native-comparison)
uses the fixed PHANGS observation. All eight EW images match the
archive. The stellar mass maps preserve the finite footprint of each
fit. Both gas inputs have empty `NII5754` fields.

The [Paper II and Ke01 comparisons](docs/validation.md#native-notebook-comparisons)
preserve the selected pixels, profile weights and BPT classifications
in IC3392 and NGC4321 at 7000 Å. Small numerical differences remain.
See [known limitations](docs/known-limitations.md) for implications
for uncertainty estimates, model quality and selection.

## Read the local integrated results

The [survey catalogue](docs/survey-catalogue.md) combines adopted
redshifts, wiki properties and integrated results in a 19-column
`integrated.dat`. The 40 survey rows use inherited 7000 Å products.
Three additional IC3392 rows link the native stellar and gas builds.
Use the [full-precision index](docs/catalogue.md) and
[line and result tables](docs/catalogue-tables.md) for calculations.

NGC4567 and NGC4568 have separate integrated measurements. Apply the
photometric segmentation **only for integration**. Keep all maps,
quality images and bin IDs on the shared `NGC4567_8` grid.

## Plan a local run

The first working command selects the inputs for one cube and checks the
proposed destinations. It prints the plan and leaves the workspace unchanged.
The [private Hα trial](#build-and-read-the-private-trial) also writes
and reopens a small IC3392 gas product. The [seven-file archive build](docs/migration.md)
adds the Python reader, regional exports and wavelength checks for both
regular runs and the 7000 SFH16 stellar fit. The private calculation build
derives [stellar mass and R-band luminosity](docs/stellar.md), [gas and Hα
equivalent width](docs/calculations.md) directly from native inputs.
The [density and temperature guide](docs/plasma.md) explains how to
select detections and distinguish measured, fixed and filled values.

From this directory with the IC3392 reference workspace mounted, run

```bash
conda activate ICRAR
. ./.env.local
PYTHONPATH=src python -B -m sigmango plan IC3392 --band 7000 --build trial-01
PYTHONPATH=src python -B -m sigmango plan IC3392 --band 7000 --variant SFH16 --build trial-01
PYTHONPATH=src python -B -m sigmango plan IC3392 --band 8900 --module gas --build trial-01 --json
```

For another workspace, pass `--workspace PATH` in place of setting
`SIGMANGO_WORKSPACE`. The planner expects `ngist/<run>/<cube>/` and
`cubes/v3tk/` under that path. `--resources PATH` selects an alternative
to the tables, LSFs and templates in this checkout. The planner uses
Astropy and PyYAML. The tests also use pytest.

| Module | Files selected in addition to CONFIG and native spatial binning |
| --- | --- |
| `stellar` | Observed MUSE DATA and STAT, SFH maps and weights, optional SFH MC weights, R-band photometry table, inclination table, LSFs and templates |
| `gas` | Original gas BIN measurements, mask, inclination table, pinned [S II] density lookup and Peng grid. Fitting also requires the [verified model packages](docs/model-compatibility.md). |
| `ewha` | Original gas BIN measurements, continuum cube and redshift table for continuum Hα EW |

Repeat `--module` to select a subset. A regular `plan` defaults to all three
modules. A `build` requires explicit modules. For a stellar build, also
specify `--variant regular` or `--variant SFH16`. SFH16 uses its own
CONFIG, LOGFILE, maps and weights, plus the ordinary 7000 CONFIG and
spatial bins. It produces only the refitted stellar product.
Use the shared cube ID `NGC4567_8` for the pair. Supply `--keyword` only
when it is part of the nGIST RUN_ID. The planner never searches legacy
`*_further.fits` files for a missing input.

A zero exit status means file selection passed. Exit 1 lists blocking
inputs or occupied destinations. Exit 2 reports invalid arguments or paths.
The planner checks the selected CONFIG and stellar weight metadata. Pixel
values, WCS alignment and scientific calibration require later checks.

The same planner is available in Python with `src` on the import path.

```python
import os
from pathlib import Path
from sigmango import Layout, Run, plan_run

run = Run("IC3392", "7000")
layout = Layout.from_workspace(run, Path(os.environ["SIGMANGO_WORKSPACE"]))
plan = plan_run(layout, "trial-01", modules=["gas", "ewha"])
print(plan.outputs if plan.ready else plan.issues)
```

See the [directory layout](docs/superpowers/plans/2026-12-12-sigmango.md#local-product-layout)
for the two `_SIGMAnGO` branches and the private build directory.

## Build and read the private trial

The [trial builder](scripts/build_halpha.py) supports the regular IC3392
7000 Å run with inventory `IC3392-20261214-v1`. It creates a restricted
working product under `work/builds`. The release directories stay empty.
Choose a fresh build ID for each run. The builder refuses an occupied path.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src
export TRIAL_BUILD="halpha-$(date +%Y%m%d-%H%M%S)"
python -B -m scripts.build_halpha --workspace "$SIGMANGO_WORKSPACE" --build "$TRIAL_BUILD"
```

Under `work/builds/$TRIAL_BUILD/v3tk_v7.6.8_7000_SIGMAnGO/IC3392/`,
the output directory contains `IC3392_gas.fits`, `comparison.json` and
`manifest.json`. The writer stages the files on the destination filesystem.
It reopens the FITS, verifies the stored images and reconstructs the
withheld regional targets before publishing the completion manifest last.
The reader verifies the manifest, file hashes, FITS checksums, provenance,
grid, units, flags and precision. The following example uses the same shell
settings. To inspect an existing trial, set `TRIAL_BUILD` to its ID and
omit the build command.

```python
import os
import numpy as np
from sigmango import Layout, Run
from sigmango.io.reader import open_build
from sigmango.io.schema import load_schema

layout = Layout.from_workspace(Run("IC3392", "7000"), os.environ["SIGMANGO_WORKSPACE"])
schema = load_schema()
trial = open_build(layout.build_dir(os.environ["TRIAL_BUILD"]), schema)
maps = trial.images
ha_hii = np.where(maps["HII"], maps["HA6562_FLUX_CORR"], np.nan)
ha_sf_err = trial.legacy_view("HA6562_FLUX_ERR_CORR_SF", schema)
sigma_sfr_sf = np.where(maps["SF"], maps["SIGMA_SFR"], np.nan)
```

The `HALPHA-1` profile has a primary header, 13 masks and classifications,
then seven measurement images. It is a subset of the full development layout.

- The raw line measurements, spatial bins and mask come from nGIST.
  The trial uses the unselected archived corrected lines for the BPT ratios,
  Hα flux and propagated error. Two implementations replay the selection rules.
- `HA_SFR_INPUT` holds the Hα value used for luminosity and SFR. Where the
  Balmer gate fails, the original recipe substitutes the larger of raw Hα
  and the noise floor, retaining NaNs. Use `SUBSTITUTED` and `UPPER` to
  identify these cases. A finite proxy alone does not establish star formation.
- `L_HA`, `SFR_HA` and `SIGMA_SFR` follow the recorded distance, IMF, pixel
  area and inclination. `LOG_SIGMA_SFR` retains the archived precision.
  The legacy upper view exists only for the logarithmic density.
- The four regional flux and error images and 13 density views remain
  external comparison targets. This tests storage and selection. Independent
  dust correction and full-field model fits belong to the science modules.

To repeat the real-data test in temporary storage, run

```bash
SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE" python -B -m pytest -q -rs \
    -p no:cacheprovider tests/integration/test_line_views.py tests/regression/test_ic3392.py
```

Without `SIGMANGO_REGRESSION_ROOT`, pytest skips the private-data case.
See the [numerical reference procedure](docs/reference.md#calculation-and-storage-references)
for the separate legacy reruns.

## Development FITS layout

**Store each distinct flag or measurement once.** The primary header comes
first, followed by selections, classifications and method flags. The remaining
images hold the quantities, uncertainties and diagnostics. A region selects
pixels from a shared image. The same rule applies to flags and measurements.

| Old regional requests | Single image | To select a region |
| --- | --- | --- |
| `PYQZ_FLAG_HII`, `PYQZ_FLAG_SF` | `PYQZ_FLAG` (signed int32) | Apply `HII` or `SF`. The old fill is −99. |
| `PYQZ_VALID_HII`, `PYQZ_VALID_SF` | `PYQZ_VALID` (signed int16) | Apply the same mask. −99 means unevaluated, 0 means evaluated without a valid result. |
| `O_H_JY22_HII_84`, `O_H_JY22_SF_84` | `O_H_JY22_84` | Apply the mask to the 84th percentile. |
| `HALPHA_SFR_CORR_HII`, `HALPHA_SFR_CORR_SF` | `SIGMA_SFR` | Apply the mask to the surface density in M☉ yr⁻¹ kpc⁻². |

The archived unsuffixed `HALPHA_SFR_CORR` measures SFR per pixel in M☉ yr⁻¹.
It becomes `SFR_HA`. The archived logarithmic density becomes `LOG_SIGMA_SFR`.
Recomputing that logarithm changes some of the least significant bits.

The [archive preview HDU index](schemas/development_hdus.csv) gives the physical order,
units and types for the seven IC3392 layouts. The [layout code](src/sigmango/io/development.py)
generates it. After changing the layout, run
`PYTHONPATH=src python -B -m scripts.development_index > schemas/development_hdus.csv`.

| Gas file | Primary | Masks, classes and flags | Measurements |
| --- | --- | --- | --- |
| 7000 | 0 | 1–91 | 92–185 |
| 8900 | 0 | 1–112 | 113–222 |

The independent `FRESH-1` builds include additional diagnostics.
See the [quality guide](docs/quality.md#reproduce-the-inventory) for
the seven private IC3392 files. The saved gas files place 156 and
181 quality images before the measurements at 7000 and 8900 Å.
With the same coverage, gas schema 0.23 writes 45 and 54 quality images
respectively, for totals of 140 and 165 HDUs including the primary.
The [first two measurements](docs/gas-hdu-review.md#measurement-order)
are `GAS_E_BV` and `GAS_E_BV_ERR` in magnitudes. Use those names with
`read_fresh` for all gas versions. The [corrected lines](docs/gas-hdu-review.md#corrected-lines)
follow in wavelength order. Each `<LINE>_FLUX_CORR` is immediately
followed by `<LINE>_FLUX_ERR_CORR` since schema 0.19. For positive
reddening, [corrected Hα and Hβ](docs/gas-hdu-review.md#corrected-flux-uncertainties)
share a fractional error propagated from the two observed lines.
For [detected pairs with zero reddening](docs/gas-hdu-review.md#detections-at-zero-reddening),
apply the decrement floor to each paired Monte Carlo draw. The error
for each Balmer line is the larger excursion from its measured flux
to P16 or P84. Balmer non-detections retain the raw fit errors.
At positive reddening, all three [BPT ratio errors](docs/gas-hdu-review.md#bpt-ratio-uncertainties)
include the covariance from the shared decrement. The four offsets
and both region definitions are unchanged.
At detected zero reddening, the [gas manifest](docs/gas-hdu-review.md#exact-bpt-reconstruction)
stores the Monte Carlo errors for the three ratios. Keep it with the
FITS product. Use `gas.bpt_ratios()` for the measured log ratios and
uncertainties in dex. Missing measurements give NaN.
The [seven other strong-line maps](docs/gas-hdu-review.md#other-strong-line-metallicities)
use NaN for rejected values. The reader recovers all 19 checks by name.
The [D16 calibration interval](docs/gas-hdu-review.md#d16-calibration-range)
is 7.76–9.24 inclusive. The [PG16 S calibration](docs/gas-hdu-review.md#pg16-calibration-range)
uses `O_H_PG16_SCAL` with inclusive limits of 7.12–8.72. Use this name
in the reader for every version. Resolved [N2S2_N06](docs/gas-hdu-review.md#n2s2-n06-calibration-range)
requires positive finite corrected [N II] λ6583 and both [S II] lines
and accepts only 7.05 < 12 + log₁₀(O/H) < 9.25.
The resolved [M13 maps](docs/gas-hdu-review.md#m13-calibration-ranges)
require −1.1 < O3N2 < 1.7 or −1.6 < N2 < −0.2 for their respective
indices. The N2 map retains values near saturation at N2 ≳ −0.4.
The resolved [PP04 maps](docs/gas-hdu-review.md#pp04-calibration-ranges)
require −1 < O3N2 < 1.9 for the linear fit or −2.5 < N2 < −0.3 for
the cubic fit. After each calibration, require
[7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23](docs/gas-hdu-review.md#shared-abundance-cut)
for all resolved strong-line estimates, including C20. The primary and
abundance headers record these limits in `SLZMIN` and `SLZMAX`.
The file retains the six [individual C20 abundances](docs/gas-hdu-review.md#individual-c20-diagnostics)
and their errors. The reader recovers all 17 individual quality fields.
The [BPT calculation](docs/quality.md#gas-classifications) uses the centre
and all four error offsets. The FITS file stores `NII_BPT`, `SII_BPT`,
`HII` and `HII+COMP`. The reader reconstructs all 14 intermediate
diagnostics. Use the matched nGIST file for `NII_HA_BPT` and `SII_HA_BPT`.
Look up each driver name in the
[original mask index](schemas/legacy_masks.csv). Check each method's
inputs, calibration and solver flags separately.

**Check coverage before calculating a property.** Each required line must
fall within the inclusive `GAS.LMIN` and `GAS.LMAX` limits and have a native
flux and error image. A missing line removes that method's measurements,
uncertainties and flags. A weak line can still have both images. The method
then remains available even when every pixel fails its quality cuts.

For IC3392, [O II] λ7325 requires all four red components. Only 8900 has
them. Neither run has [S III] λ9069 (`SIII9068` in nGIST), so neither
produces the direct BR24 group. Both retain [N II] temperature and K25.
The [coverage rules](src/sigmango/coverage.py) apply before the
[temperature solvers](src/sigmango/metallicity/direct_method.py) run.
The [migration guide](docs/migration.md) describes the supported fields,
the independent calculation check and the limits of archive coverage.

New gas files retain `KEEP` and `VALID_BIN` as independent internal checks.
Use the [matched nGIST inputs](docs/quality.md#gas-footprint-and-detection)
to inspect them. The first images are `BALMER`, `NII_BPT`, `SII_BPT`,
`HII`, `HII+COMP` and `SFR_UPPER`. Use names to select HDUs. The original classifications
keep their signed codes. New Boolean images use 1 for true and 0 for false.

Treat every finite Hα SFR outside `HII` as an upper limit. This includes
unclassified spaxels and Balmer non-detections. `SFR_UPPER` is zero for
missing SFR. Require a finite `SFR_HA` as well as `HII` when selecting
ordinary measurements. The [gas review](docs/gas-hdu-review.md)
explains the selection and the zero-reddening assumption.

The [scheme 1 mask](docs/quality.md#gas-classifications) has a single
FITS name, `HII+COMP` since schema 0.3 and `SF` in earlier files. With
`read_fresh`, both names select the same pixels in all layouts.
The integrated aperture key remains `SF`. The reader reconstructs
`NONHII`, `NONSF`, `UNCLASSIFIED1` and `UNCLASSIFIED2` as needed
for region filters such as `gas.view("SIGMA_SFR", "UNCLASSIFIED1")`.

- `MODEL_CORR_INPUT_OK` and `MODEL_RAW_INPUT_OK` identify retained pixels in
  valid bins with positive finite fluxes and errors in all six model lines.
  They describe where a fit can be attempted, independently of `HII` and `HII+COMP`.
  Since gas schema 0.6, `gas.masks` recovers these selections from the signed
  status images. Use `NB_VALID != -99` or `PYQZ_VALID != -99` for corrected
  inputs and `JY22_VALID != -99` for observed inputs. Both include status 0.
  The [six-line input check](docs/model-inputs.md) explains shared bins,
  the order of pyqz random draws and the private comparison arrays.
  The [model package guide](docs/model-compatibility.md) shows how to
  load the verified pyqz and NebulaBayes grids in disposable runtimes.
  The [pyqz](docs/pyqz.md) and [NebulaBayes](docs/nebulabayes.md)
  drivers fit all eligible bins and treat integrated apertures separately.
  NebulaBayes keeps independent reliability flags for oxygen abundance,
  ionisation parameter and pressure. [JY22](docs/jy22.md) fits raw
  line ratios and propagates the shared Hα error. It retains finite
  solutions even when the empirical fit check fails. The regular
  [gas build](docs/combined-models.md) writes 45 shared model images,
  including ten signed quality flags, plus a Boolean `PYQZ_EXCEPTION`
  mask for failed spatial calls. Its manifest retains the fits to
  the HII and SF aperture sums. The archive reader preserves the
  outcomes of the historical calculations.
- Each covered emission line has one [detection flag](docs/quality.md#gas-footprint-and-detection).
  Use `gas.view("HA6562_FLAG")` for Hα. Values are 1 for a detection,
  0 for a usable non-detection and NaN for missing or invalid measurements.
  The reader preserves all five earlier Boolean selections, including the
  raw `GOOD` and `BAD` tests used in the Balmer and BPT calculations.
- The [combined C20 estimate](docs/curti20.md#reading-the-product) has
  four stored images, `O_H_COMBINED_C20`, `O_H_COMBINED_C20_ERR`,
  `COMBINED_C20_SCATTER` and `COMBINED_C20_NMETHOD`. The reader recovers
  the nine other diagnostics from the six individual abundance and error pairs.

The science modules evaluate each property wherever the required
inputs permit, independently of region. Select regions and apply
quality and calibration cuts when using the maps.

The **archive preview** uses an unselected source image when available
(`SOURCE`) or replays a calculation from archived inputs (`REPLAY`).
For quantities available only in regional images, it checks both images
on the overlap, rejects conflicting values and writes their union once.
`SIGMCOV=HII_OR_SF` marks these images. Outside that union the preview
keeps the original fill, including 0 for binary method gates. A fresh
calculation is needed to determine outcomes there. The preview leaves
inherited nGIST measurements in their source files and carries both
native BPT classifications alongside the corrected ones.

To rehearse the layout in the ICRAR environment, point `--scratch` at an
existing private temporary directory with at least 1 GiB free for IC3392.
The command writes and reopens one temporary file at a time. It checks the
stored values and reconstructs every supported regional image from the saved maps and
masks, then removes the temporary file. The originals remain unchanged.

```bash
. ./.env.local
export PYTHONPATH=src
python -B -m scripts.check_development --workspace "$SIGMANGO_WORKSPACE" \
    --inventory IC3392-20261214-v1 --scratch /Volumes/Toshiba1TB/Codex/tmp/SIGMAnGO
```

## Check the FITS design

The [data dictionary](docs/data-dictionary.md) and [migration table](schemas/legacy_hdus.csv)
describe all seven archived IC3392 products. [products.yaml](schemas/products.yaml)
defines the P2 archive comparison schema, selections, units and provenance.
Use `development_layout` for the physical HDUs in the new files. Both
lookups work without survey data.

```python
from sigmango.io.development import development_layout
from sigmango.io.schema import load_schema

schema = load_schema()
field = schema.resolve("7000", "gas", "HA6562_FLUX_ERR_CORR_SF")
assert (field.target, field.selection) == ("HA6562_FLUX_ERR_CORR", "SF")
assert schema.resolve("7000", "gas", "HALPHA_SFR_CORR_HII").target == "SIGMA_SFR"
gas = development_layout(schema, "7000", "gas")
assert gas.targets["PYQZ_FLAG_HII"] == gas.targets["PYQZ_FLAG_SF"] == "PYQZ_FLAG"
assert "PYQZ_FLAG" in gas.quality and "PYQZ_FLAG_SF" not in gas.order
assert "O_H_JY22_84" in gas.measurements
```

Run the tests from this checkout in the ICRAR environment. The tests use
synthetic data and the checked-in schema files.

```bash
python -B -m pytest -p no:cacheprovider -q tests
```

With the private IC3392 workspace mounted, run the following read-only checks.

```bash
. ./.env.local
export PYTHONPATH=src
id=IC3392-20261214-v1
python -B -m scripts.build_schema --workspace "$SIGMANGO_WORKSPACE" --inventory "$id"
python -B -m scripts.check_views --workspace "$SIGMANGO_WORKSPACE" --inventory "$id"
python -B -m scripts.compare_regions --workspace "$SIGMANGO_WORKSPACE" --inventory "$id"
```

- `build_schema` checks the archived metadata and reader inventory in both
  directions. After editing the schema, add `--write` to regenerate the CSV
  and dictionary together.
- `check_views` compares the bin IDs, mask, BPT classes, regional selections,
  Hα luminosity, SFR and every proposed masked view. It also reports whether
  recomputing the logarithm would be lossless. That alternative fails on
  IC3392. Use `--require-derived-log` to make that result return exit 1.
- `compare_regions` compares each HII/SF pair on the intersection and tests
  model and temperature input gates. It reports pairs with no finite evidence
  separately. Both comparison commands accept `--json` for private reports.

These checks and the private Hα trial use archived corrected emission lines.
Use [the calculation build](docs/calculations.md) for fresh line corrections,
star formation, strong-line metallicities and continuum EW.

## Development

Use the [living implementation plan](docs/superpowers/plans/2026-12-12-sigmango.md)
to track the project from the first IC 3392 comparison through release.

- [Current work and milestones](docs/superpowers/plans/2026-12-12-sigmango.md#current-work)
- [Verify or refresh the private validation matrix](docs/validation.md#verify-the-saved-report)
- [Inspect the spatial distributions and difference maps](docs/spatial-validation.md#verification)
- [IC3392 reference inventory and verification](docs/reference.md)
- [Notebook loader comparisons](docs/migration.md#notebook-comparisons)
- [Build and verify all three stellar fits](docs/stellar.md)
- [Read the integrated stellar preview](docs/stellar.md#integrated-stellar-preview)
- [Read the integrated catalogue and recover a full-precision measurement](docs/catalogue.md)
- [Trace a fit to its raw and corrected spectrum, coverage and uncertainties](docs/catalogue-tables.md)
- [Read the total strong-line abundances and verify the integrated Balmer correction](docs/integrated-strong-lines.md)
- [Trace total, HII and SF measurements from the drivers to the MZR notebook](docs/integrated.md)
- [Calculate and read native gas and continuum EW maps](docs/calculations.md)
- [Read the six C20 maps, their combination and the O3S2 recipe change](docs/curti20.md)
- [Select electron densities, temperatures and ionic abundances](docs/plasma.md)
- [Read the six-line spectra and check spatial model inputs](docs/model-inputs.md)
- [Use the shared model maps and independent aperture fits](docs/combined-models.md)
- [Identify the leading masks and signed codes in each product](docs/quality.md)
- [Check pyqz and NebulaBayes package compatibility](docs/model-compatibility.md)
- [Run and verify spatial and integrated pyqz fits](docs/pyqz.md)
- [Verify NebulaBayes means, modes, intervals and flags](docs/nebulabayes.md)
- [Check the JY22 grid, ratio covariance and fit diagnostics](docs/jy22.md)
- [IC3392 reference pairings](docs/reference.md#p04-reference-pairings)
- [IC3392 FITS inventory and selection counts](docs/reference.md#p05-fits-inventory)
- [Pipeline and reader file dependencies](docs/reference.md#p06-file-dependencies)
- [Decisions to make](docs/superpowers/plans/2026-12-12-sigmango.md#decision-register)
- [Proposed FITS design](docs/superpowers/plans/2026-12-12-sigmango.md#fits-design)
- [Validation criteria](docs/superpowers/plans/2026-12-12-sigmango.md#validation-criteria)
- [Change history](docs/superpowers/plans/2026-12-12-sigmango.md#change-history)

Keep survey data, derived products, run logs and private validation reports
outside the source repository. Access to SIGMAnGO products is by request.
