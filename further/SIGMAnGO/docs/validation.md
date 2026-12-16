# Local validation matrix

P7.1 records the evidence available for each spatial product. Open
`matrix.csv` in the private report directory for the run list.
`summary.md` gives the denominators. `report.json` records the checks,
missing paths, exclusions, selected builds, input hashes and links to
[integrated measurements](survey-catalogue.md). Keep these files and
their `SHA256SUMS` outside the checkout.

Follow the [local case checks](#local-case-checks) for the P7.2
examples and the [P7.3 spatial comparison](spatial-validation.md)
for distributions, matched residuals and separate recipe changes.
The [NGC4321 builds](#ngc4321-native-comparison), [NGC4698 recount](#ngc4698-continuum-counts)
and [native notebook comparisons](#native-notebook-comparisons) follow
those snapshots. See [known limitations](known-limitations.md) before
selecting measurements for analysis.

## Read a row

The unique key is `cube, band, variant, module`. The
[run definitions](../src/sigmango/surveys/mauve.py) and
[module dependencies](../src/sigmango/workflow.py) give seven supported
combinations per cube.

| Upper wavelength | Fit | Modules |
| --- | --- | --- |
| 7000 Å | regular | stellar, gas, ewha |
| 7000 Å | SFH16 | stellar |
| 8900 Å | regular | stellar, gas, ewha |

The SFH16 fit requires its own CONFIG, maps, weights and log, with
the regular 7000 CONFIG and spatial bins. Shared gas and EW maps
stay on their regular row. Other SFH16 combinations fall outside
the supported set. The denominator includes missing observations.
It describes local coverage independently of the science sample.

Each row has three independent sets of five checks. Read the status
and reason together. The JSON includes the evidence under the same
origin name.

| Origin | Input | Schema | Numerical | Consumer |
| --- | --- | --- | --- | --- |
| `inherited` | Existing `*_further.fits[.gz]`. Identical copies count once. Conflicting copies require review. | Reopen against the [legacy index](../schemas/legacy_hdus.csv) and [schema](../schemas/products.yaml). Check FITS structure, HDU order, names, versions, types, units and image dimensions, including EW's primary image. | The inherited image supplies a reference. An independent calculation needs its own evidence. | Integrated notebook results appear under D10. |
| `conversion` | Archive map and upstream files needed to interpret it | The [Galaxy reader](migration.md) verifies the completed `ARCHIVE-1` manifest and selected product, including the layout and leading masks. | Compare each retained target against the original at stored precision, with separate support, infinity signs, signed zero and fill codes. | Open the requested module through `Galaxy.legacy` and reconstruct its retained fields. Saved notebook evidence has its own report ID. |
| `native` | Plan each module on each input tree separately. For a workspace build, match the module inputs against its manifest. | Reopen the completed `FRESH-1` product, check hashes, HDU checksums, grid, metadata, units, types and [quality sections](quality.md). | Match saved calculation controls to the selected manifest and FITS digest. Keep the archive comparison separate. | Downstream spatial replay requires a dedicated check. The FITS reader supplies schema evidence. |

**Scientific review** is the fifth check for each origin. It remains
open for every available map. Each analysis requires its own calibration,
selections, uncertainty model and finite support. Deployment is deferred.

- `complete`, `incomplete`, `missing` and `invalid` describe input
  supply. The JSON lists each planner's selected paths, missing roles,
  invalid files and unresolved names. Without a stellar CONFIG, the
  planner cannot identify the required LSFs and stellar library.
  File selection alone leaves the data values untested.
- `pass` and `fail` refer to the check named in the reason.
  `partial` retains successful comparisons alongside missing finite
  evidence. `no_coverage` means that no finite comparison was possible.
  `untested` records the absence of a check. `pending` flags an open
  scientific review.
- The gas method columns list only supported plasma pathways. Inspect
  `coverage.methods` for missing raw flux or error HDUs and wavelength
  exclusions. A covered line can still lack a detection. For the 7000 Å
  survey archive the available SFH16 CONFIG supplies the wavelength
  limits. The regular archive CONFIG remains unavailable. The planner
  requires the actual regular CONFIG for a native run. Inherited raw
  flux units with blank BUNIT retain the [P6 assumption](survey-catalogue.md#inputs-and-coverage).

## Trace the evidence

[Discovery](../scripts/matrix_inputs.py) combines the live wiki and
redshift roster, the survey run folders beside the checkout, the
workspace's `references/further` and `ngist` trees and spatial build
manifests. Only the exact run and module can supply a candidate.
The IC3392 validation targets are `P4-IC3392-20261214-v1` for conversions,
`P5B-IC3392-20261214-v1` for stellar fits and
`P525-IC3392-20261215-v1` for gas and EW. Earlier candidates remain
listed. A missing selected build cannot fall back to an older one.
A single new candidate can be checked structurally. Its numerical
comparison needs a matching reviewed record.

[Spatial checks](../scripts/matrix_products.py) use the current readers.
The [saved controls](../scripts/matrix_evidence.py) retain their
original calculation and runtime identities. `same_sources` compares
the recorded native source inventory with the current one. A successful
comparison applies to the identified saved artifact. The stellar files
predate changes to the pipeline. For native gas, retain the distinction
between [C20 recipes](curti20.md) and the [two oxygen expressions](plasma.md).
The historical EW comparison also includes the optional regular R
photometry. `archive_comparison` reports deviations separately in the
units of each field.

The D10 columns link to P6 by alias, build and digest. P6 archive
manifests describe sources. Each native EW alias is a provenance link.
The numerical log comparisons and MZR reader tests belong to integrated
measurements. Keep a printed regular mass in `regular_log` separate from
a measured mass map and from an SFH16 member mass.

**NGC4567_8 has one spatial grid.** Leave BINID, leading masks,
classifications, signed flags and measurements shared. Only the
[integrated apertures](survey-catalogue.md#the-shared-pair) use the
photometric labels for NGC4567 and NGC4568. The report checks the
segmentation digest and the saved partition and sums. The matrix
creates no member maps. Keep HII and SF separate even on overlapping
pixels. Count each model aperture once across displayed stellar fits.

## Local results on 15 December 2026

These counts describe the P7.1 snapshot, when only IC3392 had native
spatial builds. Later work added the observed NGC4321 cube and a
separate fitted continuum and EW inputs for NGC4698.

The matrix contains 273 rows for 39 cubes. The survey archive supplies
gas, EW and SFH16 stellar maps at 7000 Å for every cube. IC3392 adds a
regular 7000 Å stellar reference and all three 8900 Å references.
The 121 distinct inherited maps pass the legacy layout checks.
Seven archive conversions and seven native products have verified
schemas. All fourteen belong to IC3392. For the other 38 cubes,
the snapshot included masks and SFH16 files but lacked the regular CONFIGs,
native spatial bins, gas BIN inputs, continuum and observed cubes
required by the respective native modules.

| Spatial row | Inherited FITS | Conversions | Native files |
| --- | ---: | ---: | ---: |
| 7000 regular stellar | 1 | 1 | 1 |
| 7000 SFH16 stellar | 39 | 1 | 1 |
| 7000 regular gas | 39 | 1 | 1 |
| 7000 regular EW | 39 | 1 | 1 |
| 8900 regular stellar | 1 | 1 | 1 |
| 8900 regular gas | 1 | 1 | 1 |
| 8900 regular EW | 1 | 1 | 1 |

All seven conversions passed the reader check. The 573 retained
targets include 569 exact comparisons and four empty ones. For the
native products, 871 calculation checks matched their controls and
six had no finite samples. A single measurement can contribute to
several checks through different selections or recipes.
The later [notebook checks](#native-notebook-comparisons) cover selected
7000 Å consumers separately.

Against the historical archive, 418 of 739 checks differed numerically,
317 were exact and four lacked finite coverage. The differences
comprise 15 stellar fields, 397 gas fields and six optional R-based
EW comparisons. Their finite support agreed. Inspect the individual
residuals in `native.control.archive_comparison.differences` before
selecting a reference for a scientific analysis.

The IC3392 gas files support the red [O II] chain only at 8900 Å.
Both bands lack [S III] λ9069. Neither band supplies the direct BR24
branch. The [N II] K25 inputs exist at 8900 Å, but the legacy selection
leaves the abundance and error empty. The two legacy checks and four
regional checks therefore provide no finite K25 comparison. The archive
conversion has the same four empty regional views. Both numerical
checks for the 8900 Å gas combination are partial.

The [D10 survey results](survey-catalogue.md#verification) link 78
inherited and seven native module runs to this matrix. Across 86
integrated model apertures, pyqz required 80 recoveries and returned
four off-grid centres. Thirty-three lower pressure bounds were open.
All 86 JY22 fits failed the χ² check despite returning finite values.
The spatial fit flags refer to individual bins. Repeated-bin covariance
and the wiki units and class definitions remain open.

## Verify the saved report

From the checkout, load the ICRAR environment and the local workspace.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src
export SIGMANGO_P7_REPORT="$SIGMANGO_WORKSPACE/work/P71-matrix-20261215-v1"
python -B -m scripts.run_matrix --verify "$SIGMANGO_P7_REPORT"
python -B -m pytest -q -rs -p no:cacheprovider tests/regression/test_run_matrix.py
```

The [command](../scripts/run_matrix.py) verifies the three report
hashes and reconstructs the keys, totals, CSV and summary from JSON.
The [regression tests](../tests/regression/test_run_matrix.py) include
synthetic failure cases. With `SIGMANGO_P7_REPORT` set they also check
the dated real-data snapshot, source and manifest hashes, links,
method exclusions and model exceptions. A skipped private test gives
no survey evidence.

Use the following example to inspect the 8900 Å exception alongside
the other native gas runs. `coverage.methods` gives the reason for
each omitted method. An empty mapping means the method has all its
required lines and errors.

```bash
python -B - <<'PY'
import os
from pathlib import Path
from scripts.run_matrix import verify

rows = verify(Path(os.environ["SIGMANGO_P7_REPORT"]))["rows"]
for row in rows:
    if row["module"] != "gas" or row["native"]["schema"]["state"] != "pass":
        continue
    native = row["native"]
    print(row["cube"], row["band"], native["numerical"])
    print(native["coverage"]["methods"])
PY
```

To rescan the live files, use a new private directory. The following
example uses an existing writable scratch parent in `TMPDIR`. Allow
time for full input hashing. The reader never invokes the science
builders or executes a notebook.

```bash
target="$TMPDIR/P71-$(date +%Y%m%d-%H%M%S)"
python -B -m scripts.run_matrix --workspace "$SIGMANGO_WORKSPACE" \
  --as-of 2026-12-15 --output "$target"
python -B -m scripts.run_matrix --verify "$target"
```

Use the actual scan date of the local inventory for a new
snapshot. The command defaults to today's date. `--project` selects a
different survey parent with its two wiki tables, archive branches
and notebook inputs. A report can contain gaps or failed checks.
Inspect the gate counts, `evidence_issues` and `omitted_manifests`
before using it. A successful write establishes report integrity.

## Local case checks

P7.2 adds evidence for the [test cases](superpowers/plans/2026-12-12-sigmango.md#test-cases)
in a separate report, `P72-cases-20261215-v1`. The original matrix
remains a record of P7.1. The 39 cube IDs describe the existing
7000 Å survey products on the Mac. At the time of P7.1 and P7.2,
the private workspace contained one observed MUSE cube, IC3392.
The nGIST continuum cubes for that galaxy are fitted products.
No data download is part of either check.

### Inherited EW sample counts

**Do not use inherited `CONT_HA_NPIX` for quality cuts without checking
the original continuum.** The [legacy writer](../proxy_EWHa.py) casts
a sample count to signed 16-bit integers. The count is repeated across
the bin. In the 15 December snapshot, 20 of 39 maps contain negative
counts on 469,216 pixels in 108 distinct cube and BINID pairs. This
is a lower bound on the affected area. A wrapped count may be positive.
The [native EW code](../src/sigmango/ew.py) writes signed 32- or
64-bit counts. The synthetic tests include a bin with 32,768 samples.

In NGC4698, all 3,239 pixels of BINID 14007 carry −29,907. The original
continuum was missing from the snapshot. The [later recount](#ngc4698-continuum-counts)
establishes how many samples contributed. The intact and deliberately
truncated fixtures use the same EW reader. Damage beyond the Hα window
stops the operation before it calculates the ratio.

The [archive check](../scripts/case_archive.py) tests the EW values
independently on all 39 grids. It averages finite observed Hα fluxes
within the inherited spatial BINIDs, broadcasts those means across
the valid bins and divides by the stored positive continuum. It uses
the [D10 assumption](survey-catalogue.md#inputs-and-coverage) of
`1e-20 erg s-1 cm-2` for blank gas units. All 39 `PROXY_EWHA` arrays
match exactly. Every pixel with a negative count has finite EW.
This checks the ratio and support. Reconstructing the mean continuum
and its sample count requires the original spectral planes.

The gas, continuum and proxy share the FK5 grid. The archival EW
primary resolves to ICRS. Its flux array matches the binned Hα values
by pixel index. Preserve the [separate frames](migration.md) and
avoid a combined sky export. No header or pixel was changed.

### Native IC3392

The [reference check](../scripts/case_reference.py) verifies the
selected input hashes and reopens all seven products. It starts with
corrected Hα flux and error, including HII and SF, then checks the
full line inventory, mask identities, diagnostics, shared grids and
stellar and EW fields. SFH16 uses the regular 7000 Å binning and its
own CONFIG, maps, weights and log. Its mass comparison uses only the
SFH16 reference. The two standalone EW products contain four images
each. The three R-based checks per band use regular stellar photometry.

The 739 comparisons reproduce every historical result. All 418
differences are floating-point fields with unchanged support. The
stellar comparisons match the P0 difference counts and maxima for
each fit. The gas and EW residuals match the P5.20D and P5.25 records,
including the first differing pixel and the 95th percentile and
maximum absolute differences. The report stores field units and
distinguishes reconstructed P4 masks from inherited images. It uses
the historical Hβ denominator for C20 and the old [O II] aliases
for these comparisons. The [current recipes](calculations.md)
remain separate. The largest historical discrepancy in the 8900 Å
selected [O II] chain abundance error is 2.82 × 10⁻⁶ dex. No new
tolerance has been adopted. The P5B source revision, stellar
reddening errors, fixed M/L and geometry still limit interpretation.

| IC3392 [N II] support | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Bins meeting input cuts | 111 | 121 |
| Bins with finite temperature after cuts | 64 | 67 |
| Bins within 8,000–13,000 K after cuts | 2 | 0 |

All 67 finite temperatures at 8900 Å exceed 13,000 K. The other
54 eligible bins lack finite temperatures. The K25 abundance and
error therefore have no selected finite comparison in that band.
The 7000 Å positive control covers 14 pixels in two bins. In the
integrated spectra, both HII and SF temperatures exceed the upper
limit at both wavelengths.

Only the 8900 Å file has all four red [O II] lines and errors.
The selected total oxygen abundance has 11 finite pixels in a
single bin common to HII and SF. The integrated report keeps both
recipes. Neither file has [S III] λ9069. Omit its temperature and
the direct BR24 branch. Retain separate HII and SF masks. In each
region the six-line model input cuts exclude 57 pixels at 7000 Å
and none at 8900 Å. The P6 covariance and model qualifications
[above](#local-results-on-15-december-2026) apply.

### Other real cases and gaps

- For NGC4254, NGC4321 and NGC4535 the regular and SFH16 mass logs
  agree on the fixed, compressed PHANGS file that was loaded.
  The synthetic checks cover native fallback, fixed precedence,
  both compression choices and unit conversion. The observed cubes
  were absent at P7.2, so these tests could not verify their units.
  NGC4254 preserves 91234 on 23 pixels in each of the HII and SF
  signed 32-bit pyqz flags. The synthetic export preserves 91234
  and −99.
- NGC4567_8 retains one 1059 × 971 grid. The check reads the mask,
  BINID, BPT and signed flags before loading the segmentation.
  Only integrated apertures use the two member labels. The redshifts
  are 0.007495 and 0.007446. The shared EW convention uses their
  mean. The projected area calculation retains the inclination
  fallback of 1. All 15 rate aperture identities, areas and 30
  extensive sums agree, including mixed and outside contributions.
  The 8900 Å pair remains unavailable.
- The [NGC4501 pilot](../scripts/case_benchmark.py) reads the six
  inherited raw line pairs and the SFH16 BINIDs on the original grid.
  Of 69,393 valid bins, 68,378 have finite positive fluxes and errors
  in all six lines. A deterministic sample of 64 evenly spaced rows
  in sorted eligible BINID order tests the JY22 solver. Each input
  row represents one bin. Three passed the χ² screen. This sampling
  does not estimate the survey fit fraction. A new process reopened
  the first 32 rows and completed the rest. All 20 arrays matched
  byte for byte, including IDs, covariance, flags and fit statistics.
  The private summary gives elapsed time, wall time, process peak
  RSS and output bytes by stage. A full native run and its restart
  still need the corresponding nGIST inputs.

### Reproduce the case checks

From the checkout with the ICRAR environment active, use a local
temporary directory that supports symlinks for the synthetic tests.
The report destination must be new and outside the source trees.

```bash
. ./.env.local
export PYTHONPATH=src MPLBACKEND=Agg
export SIGMANGO_P72_REPORT="$SIGMANGO_WORKSPACE/work/P72-cases-20261215-v1"
python -B -m scripts.check_cases --verify "$SIGMANGO_P72_REPORT"
python -B -m pytest -q -rs -p no:cacheprovider \
  tests/regression/test_validation_cases.py tests/regression/test_case_report.py
```

The [case runner](../scripts/check_cases.py) pins the P7.1 receipt.
The [snapshot tests](../tests/regression/test_case_report.py) require
`SIGMANGO_P72_REPORT`. They check the synthetic test IDs, source and
receipt hashes, per-field residuals, empty selections and case totals.
The [fixture tests](../tests/regression/test_validation_cases.py)
run without private data. To repeat the live reads and measurements
on the same snapshot, choose an unused private destination.
The P7.2 runner checks its recorded missing inputs. After adding the
NGC4321 and NGC4698 inputs, use `--verify` for the old report. A live P7.2 rerun now
requires an updated inventory and case definitions. Preserve the
new inputs and the dated reports.

```bash
target="$SIGMANGO_WORKSPACE/work/P72-cases-$(date +%Y%m%d-%H%M%S)"
python -B -m scripts.check_cases --workspace "$SIGMANGO_WORKSPACE" --output "$target"
python -B -m scripts.check_cases --verify "$target"
```

Keep `cases.json`, `summary.md` and `SHA256SUMS` together. The JSON
records test names, matched control results, file hashes, timing,
per-bin exceptions and missing native inputs. A changed source or a
new observed cube requires a fresh matrix and review of its references
before updating the pinned snapshot.

## Spatial distributions and residuals

The [P7.3 report](spatial-validation.md) retains counts, denominators
and spatial bins for each region. Use `fluxes.csv` to distinguish
missing lines from missing errors, `models.csv` for the different
model checks and `families.csv` as the index to the difference maps.
The [reproduction commands](spatial-validation.md#verification)
use the saved P7.1 and P7.2 sources. Later inputs stay separate.

## NGC4321 inputs

The separate `NGC4321-20261215` transfer brings the fixed PHANGS
observation, 24 nGIST files and seven inherited references into the
private workspace. The 32 files total 79,618,982,425 bytes. Each local
readback matched a separately calculated Pawsey SHA-256 digest.
Source sizes and modification times agreed before and after the copy.
The nine files shared with the Mac survey have matching hashes.
The original Mac files and the three dated P7 reports remain in place.

The three nGIST CONFIGs and run logs identify the uncompressed fixed
FITS file. The older mass logs recorded a gzip path. No comparison of
those two representations was made. The [input check](../scripts/check_phangs_inputs.py)
reads all 26 FITS files (1,360 HDUs), checks for truncation and
conflicting header cards, checks the seven reference layouts, and
resolves the seven supported native module plans without launching
them. The three stellar fits use degrees 12, 16 and 23 for regular
7000, SFH16 and regular 8900 respectively. SFH16 reuses the regular
7000 spatial bins and has no gas or EW module.

The observed DATA and STAT arrays have 3,761 planes from 4700 to
9400 Å on the same 999 × 1231 sky grid. Their explicit units agree
with 10⁻²⁰ erg s⁻¹ cm⁻² Å⁻¹ and its square. Their wavelength grids
match. The fitted continua have 1,769 and 3,297 planes on that sky
grid. The gas maps leave their line units blank. The reader records
the assumed scale of 10⁻²⁰ erg s⁻¹ cm⁻².

| Gas input after binning and masking | 7000 Å | 8900 Å |
| --- | ---: | ---: |
| Hα pixels with finite flux and error | 971,600 | 970,180 |
| Distinct bins for those pixels | 43,768 | 43,850 |
| Finite `NII5754` flux and error pairs | 0 | 0 |
| Red [O II] lines with finite pairs | Outside band | All four |

Read `support` alongside `coverage` in `readiness.json`. Both runs
name [N II] λ5755 (`NII5754`) but provide no finite flux or error for it. They
cannot test finite [N II] temperatures, K25 abundances or the
temperature-dependent red oxygen chain. Both gas fits exclude
[S III] 9069, even though the observation extends farther redward.
Omit its temperature and the direct BR24 branch. The input report
records availability. See the [native comparison](#ngc4321-native-comparison)
for the new calculations.

In the ICRAR environment, the following commands verify the transfer
records, repeat the structural checks and compare against the stored
input report. Add `--rehash` to the Python input check for a new full
read of all 79.6 GB. The saved `rehashed` field is false because the
structural check followed the separate full readback in the manifest.

```bash
. ./.env.local
export PYTHONPATH=src
export SIGMANGO_NGC4321_TRANSFER="$SIGMANGO_WORKSPACE/references/NGC4321-20261215"
(cd "$SIGMANGO_NGC4321_TRANSFER" && shasum -a 256 -c CHECKS.sha256)
python -B -m scripts.check_phangs_inputs --cube NGC4321 \
  --workspace "$SIGMANGO_WORKSPACE" --transfer "$SIGMANGO_NGC4321_TRANSFER" \
  | cmp - "$SIGMANGO_NGC4321_TRANSFER/readiness.json"
python -B -m pytest -q -p no:cacheprovider \
  tests/regression/test_spatial_distributions.py -k ngc4321_transfer
```

With `--rehash`, omit the `cmp` pipe because the output then records
the additional read. The transfer `SHA256SUMS` uses paths relative
to the private workspace. `CHECKS.sha256` covers the four records
inside the transfer directory.

## NGC4321 native comparison

The private case report `work/P72-NGC4321-20261215-v1` follows the
[NGC4321 transfer](#ngc4321-inputs). Each comparison names its own
native manifest and inherited reference. The three earlier validation
snapshots and the P6 catalogue retain their original samples.

The [stellar runner](../scripts/phangs_stellar.py) projects the fixed
PHANGS observation through the Bessell R filter once. It checks the
sky grids, then applies each fit's binning, weights and attenuation
independently. It reuses the observation digest from the verified
transfer after checking the path, file size and modification time.
Rehash if the underlying file may have changed. The three fits share
the observation, so their photometry is correlated. The formal mass
errors omit stellar reddening errors and hold M/L and geometry fixed.

The [comparison](../scripts/check_phangs_case.py) reopens each native
product and checks the corresponding archive fields pixel by pixel.
It uses the exact D08 criterion. It compares every stellar reference
image and each of the four EW images per band. For EW it compares
the ICRS primary by array index and checks the FK5 grid separately
for the other images. It widens the archived counts before subtraction.

The gas comparison samples the Balmer lines, attenuation, Hα SFR,
density, BPT classes, temperature diagnostics and model values and flags.
It compares HII and SF separately using the support of their archived
corrected Hβ maps. It leaves out C20 and does not repeat the complete
IC3392 recipe comparison. Empty fields give no test of finite values.

| Comparison | Exact | Different | No finite coverage |
| --- | ---: | ---: | ---: |
| Stellar, three fits | 18 | 15 | 0 |
| EW, both bands | 8 | 0 | 0 |
| Gas, 7000 Å | 25 | 19 | 6 |
| Gas, 8900 Å | 25 | 27 | 8 |

All 61 differences were in float64 values. The largest absolute
differences in log stellar mass and the selected oxygen abundances
were about 8.9 × 10⁻¹⁶ and 3.6 × 10⁻¹⁴ dex respectively. No comparison
changed finite support, a region mask, a class or a quality code.
The EW count maxima of 6,545 and 8,008 fit the historical signed
16-bit range. This result applies only to NGC4321.

The quality flags still limit scientific use. Of 43,710 and 43,807
eligible bins in band order, pyqz reported off-grid centres in 1,857
and 2,207. JY22 returned finite results for all eligible bins, with
4,890 and 4,742 passing χ² ≤ 25. The four summed HII and SF spectra
all required pyqz recovery, had open lower NebulaBayes pressure limits
and failed the JY22 χ² test. Their formal errors omit covariance
between pixels repeating the same bin. The [notebook comparisons](#native-notebook-comparisons)
cover selected 7000 Å map consumers. Scientific review of the summed fits
remains open.

The private `bin_quality.json` counts distinct eligible spatial BINIDs
by flag. The per-fit files retain the comparison details and summed
spectra. The two gas builds each took about three hours in parallel.
One stellar projection took 99 minutes, followed by 40 seconds for
the three fits together. See `timing.json` for the process measurements.

### Reproduce the NGC4321 case

For a quick check, open `summary.md` and the relevant per-fit JSON
in the private case report. Run the following from the checkout in the
ICRAR environment to repeat a comparison without fitting the models.
Choose `7000` or `8900` and `gas`, `ewha` or `stellar`. Use `SFH16`
only for the separate 7000 Å stellar fit. Supply a new output path.

```bash
. ./.env.local
export PYTHONPATH=.:src
transfer="$SIGMANGO_WORKSPACE/references/NGC4321-20261215"
band=7000
module=gas
variant=regular
out=$(mktemp -d)
python -B -m scripts.check_phangs_case --workspace "$SIGMANGO_WORKSPACE" \
  --transfer "$transfer" --cube NGC4321 --band "$band" --variant "$variant" \
  --module "$module" --build "P72-NGC4321-$module-20261215-v1" \
  --output "$out/$band.$variant.$module.json"
```

Only a new calculation requires the following build commands. Use a
fresh tag. The stellar command writes all three fits. The ordinary
builder writes one gas or EW fit per call. The timing measurements
used one numerical thread per process, with the two gas runs overlapping.

```bash
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
tag=$(date +%Y%m%d-%H%M%S)
python -B -m scripts.phangs_stellar --workspace "$SIGMANGO_WORKSPACE" \
  --transfer "$transfer" --cube NGC4321 --build "P72-NGC4321-stellar-$tag"
for module in ewha gas; do
  for band in 7000 8900; do
    python -B -m sigmango build NGC4321 --band "$band" --variant regular \
      --module "$module" --build "P72-NGC4321-$module-$tag"
  done
done
```

The [focused tests](../tests/integration/test_phangs_stellar.py) compare
the shared projection with independent fits using two bin arrangements,
exercise signed count overflow and check the wavelength and region choices.

## NGC4698 continuum counts

**BINID 14007 has 35,629 finite continuum samples.** Each of its 3,239
pixels contributes 11 planes, indices 1413–1423 starting at zero. The
native `int32` count is 35,629 throughout the bin. Storing it in signed
16 bits gives 35,629 − 65,536 = −29,907. This is the sole overflow in
the regular 7000 Å NGC4698 map. The count storage error leaves the EW
values and coverage unchanged.

The private receipt `references/NGC4698-EW-20261215` covers the four
missing nGIST inputs from the regular v3tk v7.6.8 run on Setonix.
CONFIG, spatial binning, gas BIN and the fitted continuum matched
the source SHA-256 digests on local readback. Source sizes and times
were stable. The [input check](../scripts/check_ew_counts.py) read
the complete FITS extents of all 99 HDUs and found no conflicting cards.
The damaged copy described in the 6 October diagnosis had the same
5,106,657,600 bytes. The Setonix file starts with a valid SIMPLE card.
Its first 5,760 bytes and the 64 KiB blocks at offsets 100,000,
1,000,000 and 10,000,000 all contain nonzero data. This distinguishes
the two copies. The origin of the earlier damage remains unknown.

The 1,766 × 1,189 × 608 air-wavelength DATA cube matches the archived
name, object, grid, units, plane count and run log. The input spatial
BINID matches the shared binning in the inherited SFH16 map. Hα flux
and velocity match the augmented regular gas file exactly. Their
missing unit cards imply the driver's assumed 10⁻²⁰ erg s⁻¹ cm⁻²
and km s⁻¹ scales. The local redshift table and CONFIG agree on 0.003366.

The [independent calculation](../scripts/check_ew_counts.py) sorts
pixels by spatial BINID, averages the finite velocities and shifts
the archived rest-air edges. It uses the spectral WCS to find the
inclusive window of each bin and counts finite samples per pixel
before summing by bin. The windows span 29 planes in total. All
3,969,698 selected samples were finite. Counts agree with the fresh
build in all 22,547 bins and with the signed archive after applying
the 16-bit wrap over the full image, including the zero background.

Observed Hα flux, mean continuum and proxy EW match exactly, each
with 353,515 finite pixels. The ICRS primary comparison uses array
indices. The continuum, proxy and gas checks use the FK5 grid.
The match establishes the EW inputs and numerical result for this
window. There is no historical digest for a byte comparison with
the original processing host. The R-band pseudo-EW and counts in
other survey cubes are outside this recount.

### Reproduce the NGC4698 check

From the checkout in the ICRAR environment, use the existing private
build and write to a new report directory. The saved report is
`work/P72-NGC4698-20261215-v1`. Its `bins.csv` lists the window,
pixel and sample counts and both stored values for each spatial bin.

```bash
. ./.env.local
export PYTHONPATH=.:src
root="$SIGMANGO_WORKSPACE"
receipt="$root/references/NGC4698-EW-20261215/transfer.json"
tag=P72-NGC4698-20261215-v1
out=$(mktemp -d)
python -B -m scripts.check_ew_counts --workspace "$root" --receipt "$receipt" \
  --build "$tag" --report "$out/recount"
(cd "$root/work/$tag" && shasum -a 256 -c SHA256SUMS)
cmp "$out/recount/bins.csv" "$root/work/$tag/bins.csv"
cmp "$out/recount/report.json" "$root/work/$tag/report.json"
```

The input check uses the receipt, file sizes and modification times.
The comparison checks the build's full input digests against that
receipt. For a new full readback run
`(cd "$root" && shasum -a 256 -c references/NGC4698-EW-20261215/SHA256SUMS)`.
To calculate EW again, first run the input check without `--build`
or `--report`. Choose an unused build ID and run
`python -B -m sigmango build NGC4698 --band 7000 --variant regular --module ewha --build "$new_tag" --workspace "$root"`.
Compare the bin table across builds. Manifest and product identities
change with the build ID.

## Native notebook comparisons

The [P7.8 comparison](../scripts/check_native_notebooks.py) ran the
reviewed code from two live notebooks in memory. Each galaxy had two
isolated input trees. One exposed the matched inherited products.
The other exposed disposable FITS views of the reopened native
products. Both used SFH16 for stellar mass and `SNR_POSTFIT`, with
regular 7000 Å gas, spatial bins, mask and continuum EW. The original
notebooks, maps and earlier reports remain unchanged.

The adapter reads raw fields from the matched nGIST inputs, resolves
derived fields through the schema and applies the native regional
masks. It checks the WCS and the gas settings, including the supported
two-diagram `BPTMODE=both` and the FITS precision of the SFR coefficient.
It checks HII and SF independently against the finite support of the
respective archived corrected Hβ maps. Both signed BPT maps match
everywhere, including −1 for missing or undetected lines and 0 for
unclassified pixels.

### Paper II spatial selection and profile

Cells 2–4 of `20261021_plot_paper_2.ipynb` use inclination < 80°,
the spatial mask, finite mass and gas bin ID, and stellar
`SNR_POSTFIT > 25`. The notebook's SF sample needs a finite HII SFR,
EW > 6 Å and intrinsic Hα dispersion strictly between 0 and 45 km s⁻¹.
ND fails the raw Balmer test. NSF contains the remaining usable pixels.
The two gas selections below refer to the full grid before these
notebook cuts.

| Pixel selection | IC3392 | NGC4321 |
| --- | ---: | ---: |
| Gas HII | 15,088 | 488,183 |
| Gas SF | 18,378 | 689,311 |
| Paper II usable | 63,036 | 808,604 |
| Paper II SF | 13,908 | 382,825 |
| ND | 39,377 | 98,261 |
| NSF | 9,751 | 327,518 |
| NSF with common line support | 5,045 | 200,146 |

All masks and ordered pixel IDs agree. The largest absolute residuals
in log stellar mass and SFR surface density are 1.78 × 10⁻¹⁵ and
4.44 × 10⁻¹⁶ dex, respectively. In each 0.15 dex mass bin containing
at least ten SF spaxels, cell 4 averages the linear SFR surface
densities with equal weight per spaxel and takes the logarithm.
The second profile adds ND and NSF upper-limit proxies. Every spaxel
keeps its bin. One of 13 IC3392 SF means differs by 2.22 × 10⁻¹⁶ dex.
Two of 19 NGC4321 means including upper limits differ by at most
1.11 × 10⁻¹⁶ dex. All other means in the two profiles agree exactly.

### Corrected BPT ratios and matched pixels

The [Ke01 reader](../scripts/ke01_check.py) uses selected code from
cells 2, 4, 7, 8, 18 and 27 of
`20261211_MAUVE_Ke01_BPT_pairs_and_delta_fits.ipynb`. It applies raw
line detection cuts and computes log ratios from corrected bin means.
The largest absolute ratio residual is 2.50 × 10⁻¹⁵ dex. Detection
masks, curve sides, pair identities, anchor and reference pixels and
spaxel weights all agree. The notebook emitted matrix multiplication
warnings. A separate `einsum` calculation matched all 47,518 finite
tangent-plane centroids in both input trees.

| Ke01 comparison | IC3392 | NGC4321 |
| --- | ---: | ---: |
| Unmasked gas bins | 3,750 | 43,768 |
| Finite [N II]/Hα | 3,630 | 43,679 |
| Finite [S II] doublet/Hα | 2,722 | 40,157 |
| Finite [O III]/Hβ | 2,514 | 35,133 |
| Mutual pairs | 80 | 2,801 |
| Strict pairs with a reference below both curves | 40 | 1,377 |
| Anchor pixels | 742 | 22,557 |
| Reference pixels | 662 | 21,761 |

Across 34 map checks, 67 Paper II arrays and 96 Ke01 arrays per
galaxy, IC3392 has 150 exact comparisons and 47 float64 differences.
NGC4321 has 151 exact comparisons and 46 float64 differences. No
comparison changed finite support. D08 retains every numerical
difference. These tests cover the selected readers and calculations
through a temporary interface. They exclude plot generation and
direct conversion of user notebooks.

The [P6 integrated MZR check](survey-catalogue.md#verification) supplies
the catalogue comparison. Its saved code digest still matches the
live notebook. All 13 selections retained their members and all ten
fit coefficients agreed within 10⁻¹² at log precision. The pair uses
one NGC4567_8 spatial grid. Only the integrated measurements use the
photometric segmentation. The MZR scaled member masses remain estimates.

### Reproduce the notebook checks

The two private reports are `work/P78-IC3392-20261215-v1` and
`work/P78-NGC4321-20261215-v1`. Each `report.json` contains input and
source identities, signed class counts and per-array comparisons.
`selected.npz` holds paired selections, measurements, profile
values, ratios, pixel IDs and weights. The NGC4321 inputs reuse the
verified transfer hashes where file sizes and timestamps agree.

For a quick readback of the three closing reports, run the following
in the ICRAR environment. The tests read the saved tables and arrays
without running a model or scanning the survey.

```bash
. ./.env.local
export PYTHONPATH=.:src MPLBACKEND=Agg
export SIGMANGO_P7_WORK="$SIGMANGO_WORKSPACE/work"
python -B -m pytest -q -p no:cacheprovider tests/regression/test_ew_counts.py \
  tests/regression/test_native_notebooks.py tests/regression/test_p7_closeout.py
```

To repeat a notebook comparison, select either galaxy and a new
scratch directory. The FITS views use scratch. Temporary symlinks
use the local filesystem.

```bash
cube=IC3392
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B -m scripts.check_native_notebooks --workspace "$SIGMANGO_WORKSPACE" \
  --scratch "$out" --cube "$cube" --report "$out/replay"
cmp "$out/replay/report.json" "$SIGMANGO_P7_WORK/P78-$cube-20261215-v1/report.json"
```
