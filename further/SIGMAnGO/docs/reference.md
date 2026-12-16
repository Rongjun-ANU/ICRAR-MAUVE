# IC3392 reference inventory

Use [P0.3 in the implementation plan](superpowers/plans/2026-12-12-sigmango.md#p0-reference-products)
to track the reference set. The inventory compares files on disk with the
transfer record. It does not run the legacy drivers or load science arrays.
Keep the reports with the restricted data. Only the code, synthetic tests
and these instructions belong in the checkout.

## Run the audit

From the SIGMAnGO root, activate the existing Conda environment. The local
`.env.local` defines `SIGMANGO_WORKSPACE`. For another installation, set
that variable to the directory containing `ngist`, `cubes` and `references`.
Confirm that the intended volume is mounted before writing a report.

```bash
conda activate ICRAR
. ./.env.local
python -B -m pytest -p no:cacheprovider -q tests/integration/test_inventory.py
```

For a new capture choose an unused directory. The example below leaves the
original report intact. The command also works with `conda run -n ICRAR`
in place of activation.

```bash
out="$SIGMANGO_WORKSPACE/references/inventory/IC3392-check-$(date +%Y%m%d-%H%M%S)"
python -B scripts/inventory.py \
    --workspace "$SIGMANGO_WORKSPACE" \
    --transfer IC3392-20261214 --cube IC3392 --output "$out"
```

An exit code of 0 means every row passed. Exit code 1 with a complete
report means some rows need attention. Inspect `gaps.csv`. A missing
checksum list, an inconsistent transfer record or a command error means
the report cannot be used. The command refuses an occupied destination
and writes the checksum list last.

To verify a saved capture and compare the stable records of two runs,
use these commands after setting `out` as above.

```bash
saved="$SIGMANGO_WORKSPACE/references/inventory/IC3392-20261214-v1"
(cd "$saved" && shasum -a 256 -c SHA256SUMS)
(cd "$out" && shasum -a 256 -c SHA256SUMS)
cmp "$saved/manifest.json" "$out/manifest.json"
```

## Scope and identity

The input list comes from `references/<transfer>/manifest.json` and its
`SHA256SUMS`. The transfer covers one cube. The two records must agree on
the relative paths and digests. The script also looks for the expected
roles in the input directories, so deleting a role from the transfer list
cannot hide its absence. It reports additional candidates without choosing
a winner.

| Run | Variant | nGIST and archived product directory | Expected SFH MDEG |
| --- | --- | --- | ---: |
| 7000 | regular | `v3tk_v7.6.8_7000/<cube>` | 12 |
| 7000 | SFH16 | `v3tk_v7.6.8_7000/<cube>_SFH16` | 16 |
| 8900 | regular | `v3tk_v7.6.8/<cube>` | 23 |

Run folders are relative to `ngist/` for original inputs and
`references/further/` for legacy comparison products. One observed
cube under `cubes/v3tk/` serves all three cases. Its row is marked
`shared`. The checks use this particular MAUVE layout and its SFH
settings. They do not define the public run schema.

| File role | Expected use |
| --- | --- |
| Observed cube and original spatial binning | Mass photometry and spatial bins. The SFH16 fit shares the regular 7000 binning. |
| SFH maps, weights and CONFIG | Mass calculations use the matching fit. The inventory checks GENERAL.RUN_ID, SFH.LMAX and SFH.MDEG. |
| LOGFILE | Run provenance. The SFH16 mass launcher checks its presence and size. The inventory hashes the file as opaque bytes. |
| Gas BIN and optional mask | Ordinary SFR and metallicity calculations. Earlier gas measurements can also supply the EW inputs. |
| Continuum cube | The ordinary EW calculation uses the matching continuum. |
| Gas SPAXEL and kinematics | Additional nGIST context. Neither substitutes for a missing gas BIN map. |
| Regular mass, gas and EW references | Archived comparisons. The gas and EW stages use regular mass, and EW prefers the corresponding derived gas file. |
| SFH16 mass reference | Separate mass comparison. The refit has no separate gas or EW stage. |

An optional or contextual file can have an integrity issue even when a
specific calculation can proceed. Use the `use` and `consumer` columns to
judge the affected stage. P0.4 records the exact reference pairings.

## Read the outputs

| File | Contents |
| --- | --- |
| `manifest.json` | Stable transfer identity, input-record hashes, counts, file rows and repeated FITS keywords |
| `inventory.csv` | One row per file or missing role with source, consumer, filename keyword, stored size, SHA-256, expected values and status |
| `gaps.csv` | Every row whose status differs from `ok`. A header alone means there are no file issues. |
| `repeated_keywords.csv` | Repeated header keys per file and zero-based HDU, with counts and classification. Header values stay in the FITS files. |
| `SHA256SUMS` | Digests of the four report files |

All data paths are relative to the workspace. Source labels come from
the transfer manifest, including mixed CANFAR and Pawsey copies.
The digest covers the stored bytes, including compression. Only a
recorded matching path and hash can verify a copy. The transfer record
retains the original source paths and any mixed-transfer receipts.

| Status | Interpretation |
| --- | --- |
| `ok` | The file matched the transfer record and passed the checks for its role. |
| `missing` | A listed path or expected role was absent. |
| `empty` | A present file contained zero bytes. |
| `unreadable` | A file could not be read, was a link or another non-regular entry, or failed a format check. |
| `mismatched` | Size, digest, source group or configuration differed, or the file changed during inspection. |
| `ambiguous` | Multiple candidates for a role were found. All are retained for review. |
| `unverified` | The file has no transfer record or its role is unknown. |
| `review` | Header warnings or repeated non-commentary cards need inspection. |

The `issues` column preserves coexisting findings. CSV lists use a
vertical bar. A filename keyword is the optional text between a run ID
and a product suffix. An empty keyword is valid. Case variants of gas
BIN, the two SFH weight spellings and compressed counterparts are
grouped by role. Matching two files to a role and keyword is reported
even if both have identical contents. The inventory makes no precedence
decision.

FITS header repetition is a separate check. Repeated COMMENT, HISTORY
and blank keywords are normal commentary. Other repetitions are classified
as identical or conflicting within each HDU. The scanner reads complete
headers and skips the padded data blocks. It checks gzip readability
through the end of the stream. It does not evaluate pixel values, WCS
agreement, or the scientific equivalence of archived and recalculated maps.
P0.5 and [P0.7–P0.9](#calculation-and-storage-references) cover those checks.

## P0.4 reference pairings

The pairing record fixes the files for seven archived comparisons. It
covers each driver's direct data inputs and comparison target. It links
the P0.1 source and resource snapshot and P0.2 recipe for shared tables,
model grids and runtime settings. The [comparison rules](#calculation-and-storage-references)
specify which reference applies to each comparison.

| Comparison | Direct inputs in this reference | Archived target |
| --- | --- | --- |
| Regular mass, 7000 or 8900 | Shared observed cube, same-run spatial binning, CONFIG, SFH maps and weights | Ordinary spatial binning maps with the added mass fields |
| SFH16 mass | Same observed cube and original 7000 spatial binning. Use the refit's own CONFIG, SFH maps and weights. | SFH16 spatial binning maps with the added mass fields |
| Gas, 7000 or 8900 | Original gas BIN measurements, the matching regular mass file's `BINID` and the available spatial mask | Same-run derived gas BIN maps |
| EW, 7000 or 8900 | Same-run regular mass and derived gas files plus the original continuum cube | Same-run EW product, including both continuum definitions |

The gas driver reads the spatial bin IDs from the mass product. Its
`BINID` and the gas product's inherited `BIN_ID` are different fields.
The EW driver reads observed H-alpha flux and velocity from the regular
derived gas product. It groups the measurements by regular mass
`BINID`. The continuum-based EW uses the spectral continuum. The
separate pseudo-EW uses `MAGNITUDE_R_UNCORRECTED` from the regular
mass product. The selected EW products name the derived gas source,
so the raw gas fallback is outside this comparison.

### Rebuild the pairing record

Start in the checkout with the workspace variables set as above.
Use an unused output directory. The following command generates the
pairings without running the mass, gas or EW drivers.

```bash
out="$SIGMANGO_WORKSPACE/references/pairings/IC3392-check-$(date +%Y%m%d-%H%M%S)"
conda run --no-capture-output -n ICRAR python -B -m scripts.reference_pairs \
    --workspace "$SIGMANGO_WORKSPACE" --inventory IC3392-20261214-v1 \
    --snapshot 20261214-v1 --legacy-root .. --output "$out"
(cd "$out" && shasum -a 256 -c SHA256SUMS)
saved="$SIGMANGO_WORKSPACE/references/pairings/IC3392-20261214-v1"
(cd "$saved" && shasum -a 256 -c SHA256SUMS)
cmp "$saved/pairings.yaml" "$out/pairings.yaml"
```

Use `--legacy-root ..` only when the parent is the original `further`
workspace. Omit it to leave that location unchecked. The script examines
the presence and size of the expected processing records. It never
reads their contents. The nGIST `LOGFILE` beside each CONFIG records a
different processing stage. An SFH16 `LOGFILE` is also a prerequisite
for the mass launcher.

The command uses the verified P0.3 file identities. It checks paths and
sizes against the transfer and inventory records, reads the pinned
configuration and checks the selected FITS fields. If the files may have
changed, rebuild the P0.3 inventory first and use its directory ID.
Checking a report's own `SHA256SUMS` verifies the report files only.

| Output | How to use it |
| --- | --- |
| `pairings.yaml` | Resolve each input and target ID through `files`. The observed cube has one entry. Each pair records its driver, wrapper, run record and FITS evidence. |
| `dependencies.csv` | Follow one row per direct data or CONFIG dependency. Each row gives full workspace-relative paths to disambiguate identical basenames. |
| `processing_records.csv` | Distinguish the nGIST run record from the expected processing log. A present candidate has unverified contents. An absent candidate refers only to the checked directory. |
| `SHA256SUMS` | Verify the three pairing files before reuse. |

### Interpret the checks

- Each mass target must preserve the original spatial `BINID` array and
  the matching CONFIG digest in `ML_R`. The weight header must agree with
  the selected SFH settings, including MDEG. Check the bin sequence,
  weight row count, template vector length, grid size and EBV footprint.
- The gas check compares the inherited gas bin IDs, observed H-alpha
  flux, error and velocity pixel by pixel. The regular mass and mask
  associations follow the driver and directory layout. The mask check
  covers the table dimensions.
- The EW check reads the source filenames and HDU names, reconstructs
  the finite per-bin H-alpha and R-band inputs, and compares them with
  the archived primary image and `OBS_R_FLUX`. It records the R-band
  residuals without setting a science tolerance. The continuum check
  covers the selected filename, HDU and spatial shape.
- Several files have the same basename across runs. Historical filenames,
  matching shapes or shared photometry alone cannot prove which file a
  past job opened. Keep the archived targets and current recipe separate
  until the numerical comparisons are complete.


## P0.5 FITS inventory

The FITS inventory reads the P0.3 manifest and its matching P0.4 pairings.
It streams the selected FITS files read-only, checks each file's SHA-256
against the stored bytes, including gzip compression, and checks the HDU
count. It reopens selected maps for the gas calculations and checks their
array hashes. It leaves the legacy drivers and the science products untouched.

### Rebuild the inventory

Activate `ICRAR` and set the workspace as in the first section. Confirm the
volume is mounted. Choose a new directory on private storage. The run reads
the full observed cube and both continuum cubes. It processes large image
arrays in chunks and keeps the two-dimensional finite masks in memory.

```bash
python -B -m pytest -p no:cacheprovider -q tests/integration/test_hdu_inventory.py
id=IC3392-20261214-v1
saved="$SIGMANGO_WORKSPACE/references/hdus/$id"
out="$SIGMANGO_WORKSPACE/references/hdus/IC3392-check-$(date +%Y%m%d-%H%M%S)"
conda run --no-capture-output -n ICRAR python -B -m scripts.hdu_inventory \
    --workspace "$SIGMANGO_WORKSPACE" --inventory "$id" --output "$out"
(cd "$out" && shasum -a 256 -c SHA256SUMS)
(cd "$saved" && shasum -a 256 -c SHA256SUMS)
(cd "$saved" && shasum -a 256 -c "$out/SHA256SUMS")
```

The last command compares the saved files with the checksums of the
regenerated tables and JSON documents. The saved reference also includes
a human review in `overview.md`. Keep these files private. Headers can
contain processing history, paths and observation metadata.

### Read the report

| File | Interpretation |
| --- | --- |
| `summary.json` | File IDs, relative paths, checksums, input record identities, counts by run, classification differences and selection overlaps. |
| `hdus.csv` | One row per HDU including index zero. Read the original `extname` and `extver` alongside the effective version, occurrence, NumPy shape, FITS storage and image counts. Empty version means absent. The matching default is 1. |
| `headers.json` | Astropy FITS header strings in file and HDU order. Recover with `fits.Header.fromstring(headers[file_id][index])`. Consult the primary header as well as the measurement header for method settings. |
| `grids.json` | WCS keywords and sampled sky coordinates compared by grid signature. The comparison uses each axis at the corners, edge midpoints, centre and first grid's reference pixel. It checks native coordinates to 1e-10 degree, without transforming frames. |
| `columns.csv` | Binary-table column formats, dimensions, units, scaling and null cards. Counts include individual elements within vector columns. The HDU shape for a table gives rows by bytes per row. |
| `codes.csv`, `bin_ids.csv` | Observed code frequencies, including the original floating-point nGIST BPT classes, the gas flags, pixel counts, data quality and mask columns. Bin identifiers have a separate frequency table. |
| `detections.csv`, `gas_codes.csv` | Raw flux and error gates per available line, and counts for each stored integer gas code overall and inside HII and SF. |
| `support.csv` | Finite pixels in every two-dimensional image inside each independently computed selection. For a given selection subtract the inside count from the full finite count to obtain the outside count. |
| `line_support.csv` | Missing and extra finite pixels for each regional corrected line or error relative to its own unselected map intersected with that region. |
| `comparisons.csv`, `gas_difference.csv` | Match names case-insensitively by effective version and occurrence. Compare regular runs, the 7000 fit and refit, and input fields against derived products. The gas table isolates additions and losses and checks each against the same-run gas BIN input. |
| `duplicates.csv` | Images with the same unpadded array bytes, shape, BITPIX, scaling and blank value. Check units, WCS, method and support separately. Even unrelated all-NaN arrays can match. |

### Interpret pixel counts

Count finite values, NaNs, each infinity sign and integer `BLANK`
separately. Blank count cells indicate a table or an HDU without image
data. A finite flag can encode exclusion or a failed fit. Read the flag
frequencies and method-specific validity fields before using a count as
measurement coverage. The scanner supports the fixed-width numeric
tables and ordinary images used in this reference.

For each regular run the gas selection uses the matching mass `BINID`.
Average the finite gas BIN fluxes and errors separately, retain missing
pixels, then apply `MASKFILE[MASK] == 0` in row-major order. The
`detected`, `failed` and `unusable` counts partition the pixels under
the strict line gate. The historical BPT `good` and `bad` comparisons
operate directly on the raw ratios and fluxes. NaNs can satisfy neither
comparison. Use `CUT_SN` and `NOISE` from the archived gas header.

Use the archived unselected corrected fluxes and errors to replay
the two BPT diagrams, including the four one-axis error offsets.
The independent exact classes require full detections. The driver
constructs the HII and SF selections separately and permits some weak
non-Balmer lines. Regular 7000 selections give the spatial comparison
for SFH16. Only stellar products belong to that refit.

A zero in `class_disagreements` confirms agreement with the archived
integer class maps. Zero missing and extra pixels confirm the finite
footprint of a regional map. Comparing its numerical values, resolving
the historical baseline and deciding whether a field can be removed
remain separate tasks.


## P0.6 file dependencies

Use this report to decide where an input belongs and what a loader must
provide. It maps the three pipeline drivers and four P4 notebooks to the
current file layout. The command parses notebook source without executing
cells. It reads the existing schema, pairing and recipe records. It never
opens science products or log files.

### Rebuild the dependency tables

From the SIGMAnGO root with the intended external volume mounted and
`SIGMANGO_WORKSPACE` set, use a new private report directory.

```bash
conda activate ICRAR
. ./.env.local
python -B -m pytest -q -p no:cacheprovider tests/integration/test_consumer_trace.py
id=IC3392-20261214-v1
out="$SIGMANGO_WORKSPACE/references/consumers/check-$(date +%Y%m%d-%H%M%S)"
python -B -m scripts.consumer_trace --workspace "$SIGMANGO_WORKSPACE" \
    --inventory "$id" --legacy-root .. --output "$out"
(cd "$out" && shasum -a 256 -c SHA256SUMS)
```

### Use the tables for the new layout

1. Start with `sources.json` for the stage inputs, targets and source
   identities. `path_rules.csv` records search order and file aliases.
   The `mixed` route combines 7000 SFH16 mass and SFH with regular 7000
   gas, EW and mask. Paper II searches independently per product.
   `regular_first` models a complete regular directory. The CANFAR
   comparison explicitly requests the refit for its 7000 stellar inputs.
2. Filter `dependencies.csv` by consumer and route. Each access records
   the file ID, workspace-relative path, selector, actual index and name,
   access type, condition and fallback. `#0` means the primary HDU.
   `3D` means the first three-dimensional image. A vertical bar separates
   alternatives. Notebook locations use one-based cell and line numbers.
   A repeated access can have a different purpose or call site.
3. Use `coverage.csv` to find upstream copies. Check the originating file,
   WCS and units before replacing a copied HDU with an input reference.
   Keep gas `BIN_ID` and spatial `BINID` distinct. A blank reader list
   means no explicit read was found in this scope. It cannot establish
   that a field is safe to remove.
4. `resources.csv` describes non-map dependencies such as CONFIG, templates
   and model inputs. `auxiliary.csv` lists external catalogues, conditional
   component files, their selectors and table columns. `log_fields.csv`
   records the existing parser patterns and producer locations for the
   future integrated catalogue. It contains no logged measurements.
5. `notebook_io.csv` indexes direct file-open calls. The reviewed rules in
   `scripts/consumer_rules.py` expand dynamic field names and indirect reads.
   Review those rules if the source changes. Notebook fingerprints cover
   code and cell positions, excluding saved output.

The report describes the legacy interface. Separate design decisions
determine the file names, required upstream references and export schema.

## Calculation and storage references

Use the transfer-matched IC3392 archive for a FITS rewrite and the frozen
ICRAR driver with its verified inputs for a fresh calculation. Preserve the
two identities and report any difference between them. They answer different
questions. A storage comparison tests whether an existing value survives.
A calculation comparison tests whether the same inputs and recipe reproduce it.

| Comparison | Reference and pass condition |
| --- | --- |
| File identity | Match the selected cube, run, role, CONFIG, input and resource hashes. For inventory replay require byte equality for all four reports and their checksum list. |
| FITS storage | Require the specified shape, order, type, unit, scale and celestial grid. Check FITS checksums then compare values exactly, including signed zero, NaNs and signed infinities. |
| Masks, BPT, flags and counts | Require exact membership and integer values at every pixel, including failed, unknown, unclassified and unevaluated codes. Test missing uncertainty separately from missing flux. |
| Hα, reddening, density and EW | Compare each covered image with the matching deterministic rerun in its stored units. Start with exact equality. Keep the archived logarithm for lossless reconstruction. |
| Mass | Compare every image with its own regular or refit run. Check the provenance differences separately. See the [mass replay](mass-reference.md). |
| Spatial pyqz | Repeat the first eight eligible spectra in ascending BINID order with seed `20260823`, 800 realisations and one process. Require the same results, flags and input order. Preserve these draws when extending coverage. |
| Other model, temperature and integrated fields | Only the existing structure, gates and archived views have been checked where available. Establish individual fresh references before claiming numerical equivalence. |

For the deterministic repeat on this runtime, both absolute and relative
tolerances are zero. A changed floating-point value stays in the difference
report. For future cross-platform acceptance, justify field-specific tolerances
in the correct linear or logarithmic units in advance. Report all-empty
comparisons separately. Matching missing values gives no evidence about a
method's finite output.

### Repeat the gas and EW calculations

Use the frozen ICRAR environment and an unused temporary directory outside
the data workspace and checkout. The gas check runs an instrumented copy of
the verified `SFR+Z.py` up to its first spatial pyqz call. It uses the original
line corrections, uncertainties, two classifications and SFR expressions.
It limits pyqz to the first eight spectra and stops before the remaining
models and the legacy output writer. The EW check runs the complete verified
`proxy_EWHa.py` against the paired gas, mass and continuum inputs and the
frozen redshift table. Each calculation runs in two new interpreter processes.
Only the comparison reports remain after temporary data cleanup.
The separate [P5.18 comparison](model-inputs.md#verification) extends the
seeded spatial check from the eight-bin reference sample to the complete
historical selection and the expanded sample for both regular bands.
The [P5.19 comparison](model-compatibility.md#ic3392-comparison) checks
the package loaders using those same corrected spectra and grids.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src
id=IC3392-20261214-v1
scratch=$(mktemp -d "${TMPDIR:-/tmp}/sigmango-reference-XXXXXXXX")
for stage in gas ew; do
    for band in 7000 8900; do
        python -B -m scripts.check_baseline --workspace "$SIGMANGO_WORKSPACE" \
            --inventory "$id" --scratch "$scratch" --run "$band" --stage "$stage" || exit 1
    done
done
python -B -m scripts.check_roundoff --workspace "$SIGMANGO_WORKSPACE" > "$scratch/roundoff.json"
```

Inspect `repeat` and `archive` separately in the four JSON files.
The [rounding diagnostic](../scripts/check_roundoff.py) replays the Hα
and broad-band EW arithmetic. It evaluates the logarithm and powers of
ten with 70 decimal digits, converting each result back to float64 before
continuing. This locates sensitivity to elementary functions without
changing the pipeline or assigning a cause to any particular library.

### Verify inventory repeatability

Use the [inventory command](#run-the-audit) in two fresh directories.
Check every `SHA256SUMS` and compare both directories with
`references/inventory/IC3392-20261214-v1`. Require identical `manifest.json`,
`inventory.csv`, `gaps.csv`, `repeated_keywords.csv` and `SHA256SUMS`.
The [synthetic tests](../tests/integration/test_inventory.py) change a
same-length file and exercise missing, duplicate and compressed inputs.
Never change a reference input to test detection.
