# Integrated catalogue schema

**D10-1 · 2026-12-15.** Read `integrated.dat` for a quick comparison
and use `integrated.json` for calculations. Each table row represents
one galaxy with one choice of stellar, gas and EW runs. The adopted
redshift and wiki properties belong to that galaxy. A gas measurement
can serve two rows when only the stellar fit changes.

Use the [survey catalogue](survey-catalogue.md#read-the-catalogue)
for the combined sample and the two measured pair members. The
five-row examples below document earlier steps in the schema checks.

The [line and result tables](catalogue-tables.md) add a spectrum lookup
and typed measurements to this same index. Use `results.ecsv` for
full-precision quantities, errors and diagnostics. Follow the spectrum
ID to `lines.ecsv` for the raw and corrected sums and their support.
The [P6.4 example](integrated-strong-lines.md#read-a-total) adds the
total strong-line abundances and fills `OH_M13` for IC3392.

The [schema](../schemas/integrated.yaml) fixes the identities, method
names, allowed apertures, display order and units. The
[checker](../scripts/catalogue_schema.py) verifies the table against
the index. The [measurement inventory](integrated.md) gives the
expressions, uncertainties and limitations of each calculation.

## Read a measurement

From the checkout in the ICRAR environment, set `SIGMANGO_WORKSPACE`
to the private workspace and run the example below. The five-row
example uses the accepted IC3392 products and the two pair members'
catalogue data. The only available stellar refit is at 7000 Å.

```bash
export PYTHONPATH=src
python -B - <<'PY'
import os
from pathlib import Path
from scripts.catalogue_schema import read, resolve
from sigmango.io.provenance import digest

work = Path(os.environ["SIGMANGO_WORKSPACE"]) / "work"
table, index = read(work / "P62-IC3392-20261215-v1")
row, = table[(table["galaxy"] == "IC3392") & (table["stellar_run"] == "S16")]
mass = resolve(index, row, "logMstar")
rate = resolve(index, row, "logSFR_HII")
assert digest(work / mass["manifest"]) == mass["run"]["manifest_sha256"]
assert digest(work / rate["manifest"]) == rate["run"]["manifest_sha256"]
print(mass["value"], mass["recipe"]["name"], mass["run"]["variant"])
print(rate["value"], rate["aperture"]["n_spax"], rate["aperture"]["n_bin"])
for member in table[table["cube"] == "NGC4567_8"]:
    print(member["galaxy"], resolve(index, member, "z")["value"])
PY
```

`resolve` follows the row key and column name. A science measurement
returns its unrounded value, result, quantity, recipe, aperture, run
and manifest path relative to `work/`. A galaxy property returns its
source value, galaxy, original field and file hashes. For an
undisplayed field use `measurement(index, result_id, quantity)` from
the same module. The ID is a key of `index["results"]` and the
quantity is a key of that result's `values`.

## Display columns

The aligned space-delimited ECSV file uses `""` for a masked cell.
Astropy reads it with `format="ascii.ecsv"`. The header names the
companion file and includes its SHA-256. Keep the two files together.
Only the display rounds numbers. A single result ID serves all
references to the same measurement across the index and detail tables.

| Columns in order | Display and meaning |
| --- | --- |
| `galaxy`, `cube`, `band` | Physical galaxy, parent cube and wavelength branch in Å |
| `stellar_run`, `gas_run`, `ew_run` | Short local aliases for the selected module runs. A blank slot has no selected product |
| `z` | Adopted signed redshift of the individual galaxy, six decimals |
| `logMstar` | Direct stellar mass in log₁₀(M⋆/M☉), four decimals |
| `logSFR`, `logSFR_HII`, `logSFR_SF` | Log₁₀ of the linear Hα rate in M☉ yr⁻¹ for total, HII and SF, four decimals. The total includes upper-limit substitutions |
| `OH_M13` | Total O3N2–M13 abundance, 12 + log₁₀(O/H), four decimals |
| `wiki_logMstar`, `wiki_logSFR`, `wiki_logMHI`, `wiki_logMH2`, `wiki_DMS` | Input catalogue values, four decimals |
| `wiki_vel`, `wiki_class` | Input catalogue values displayed as integers |

The three aliases in the example have prefixes S, G and E. S16
denotes the SFH16 fit. S7000 and S8900 denote regular fits. Use the
run registry when combining catalogues. The [P5B preview](stellar.md#integrated-stellar-preview)
retains its original layout. The new layout keeps the two R magnitudes,
luminosity, M/L, aperture counts, linear SFRs and model results in the
index so the galaxy rows stay short.

The two [wiki tables](integrated.md#galaxy-properties) lack declared
units. Index the tables and `new_redshifts` by normalised galaxy ID,
compare the six common wiki fields, and take the updated values and
class. Retain the source dtypes in the schema. Missing SIGMAnGO
measurements stay blank even when the wiki supplies a value.
A missing run, absent result and a result with a null quantity have
different meanings. The first two return `no run` and `no result`.
The third retains its result ID and diagnostics. A measured zero
survives in the linear quantity. A zero rate has no finite logarithm.

## Keys and provenance

Use the full SHA-256 of [canonical JSON](../src/sigmango/io/provenance.py)
for each ID below. The YAML `keys` lists the fields. A row number, a
printed number or a short alias alone cannot identify a measurement.

| Index entry | Identity and retained information |
| --- | --- |
| `inputs`, `galaxies` | SHA-256 by source filename, then properties by physical galaxy ID and field. The redshift comes from the adopted list and the class from the updated wiki |
| `runs[alias]` | `run_id` hashes cube, band, fit variant, input keyword, module role, build, manifest and product hashes. `run_name` is the upstream RUN_ID. Keep branch, CONFIG and binning CONFIG hashes, spatial bin file, mask usage, pixel area and inclination where applicable |
| `observations[observation_id]` | Galaxy, cube, band and the three resolved run IDs, with explicit null for an absent run. Each science column has one result link or null |
| `apertures[aperture_id]` | Run ID, component, segmentation identity, region, support rule, shape and separate hashes of selected and contributing pixels. Counts belong here |
| `recipes[recipe_id]` | Hash the method ID, versioned recipe name and resolved settings. Preserve grid hashes, seed, attenuation law and numerical options where applicable |
| `results[result_id]` | Hash the aperture, method and recipe IDs. Keep the named values together with the source HDUs or manifest location and associated diagnostics |
| Measurement | The pair `(result_id, quantity)` identifies one scalar. Each display column specifies a unique run role, region, support rule, method, recipe name and quantity. Reject ambiguous matches |

The manifest locates the input and resource hashes, code inventory,
software versions and settings used for that specific build. Record
the catalogue schema digest independently of the FITS schema.
The example report also records the generating scripts and file hashes.
Reordering rows leaves every lookup unchanged. Replacing a build,
changing the actual support at fixed counts, or using another recipe
changes the corresponding identity.

For an SFH16 row, compare its inherited binning CONFIG and spatial
`BINID` file with the regular gas and EW inputs. Keep its own stellar
CONFIG. A stellar manifest can mention a spatial mask because the build
also produced gas maps. `mask_applied` records the use of that input
by the selected module. A missing mask hash is null. Stellar and gas
runs retain the projected pixel area in kpc², inclination angle in
degrees, applied factor and mode. `projected` records the fallback
with no angle and factor 1. An applied face-on correction can also
give 1, with an explicit angle.

## Components and support

- NGC4567 and NGC4568 are separate physical rows with cube
  `NGC4567_8`. The [7000 primary image](integrated.md#ngc4567-and-ngc4568)
  uses labels 1 and 2 respectively for integrated apertures only.
  Leave the shared maps unchanged. Store the label file digest, HDU and
  label. Keep `mixed` (0), `outside` (NaN) and `whole` as distinct
  detail apertures. None supplies a galaxy row. The whole cube has
  no segmentation cut. The 8900 pair requires separate grid validation.
- The caller verifies grid alignment before assigning components.
  Intersect each component with `total`, `HII` or `SF` and then apply
  the measurement's support rule. On a single galaxy use its own ID
  as the component. The nominal total starts with the full image.
  The two BPT regions overlap. Apply each to the shared maps separately.
- Hash both Boolean arrays as one byte per pixel in row-major order.
  `n_selected` counts the nominal selection. `n_spax` counts the
  contributing subset. `n_bin` counts distinct finite nonnegative
  spatial BINIDs in that subset, including bin zero. `n_unbinned`
  records the other contributing pixels. Projected area is
  `n_spax × area_kpc2`. Individual line footprints and error support
  remain necessary for `per_line`. Its aggregate footprint is the
  union of contributing flux pixels. `common6` uses the intersection
  of all six positive, finite raw flux and error pairs.
- `mass_proxy` identifies a component estimate from a regular
  whole-cube log mass and the fractional SFH16 mass. Require the log
  digest and one-based line, the SFH16 `LOGMSTAR` map identity and
  the member aperture. Keep the estimate in the details. Only a direct
  `stellar` result can populate `logMstar`.
- The method registry covers the 14 strong-line methods, five plasma
  summaries and three model families. Use different recipes for the
  [C20 denominator choices](curti20.md#definition-of-o3s2) and the
  [oxygen transition choices](plasma.md). Omit methods without the
  required native lines. Preserve signed open limits as `"-inf"` or
  `"+inf"` and missing numbers as null. A finite fit and a passed fit
  check are independent. Repeated-bin covariance remains outside the
  formal independent-pixel errors.

## Verify the schema

Run from the SIGMAnGO checkout. The tests use a synthetic labelled
pair and a temporary copy of the catalogue generated from saved IC3392
measurements. The map builders and the original drivers stay idle.

```bash
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
python -B -m pytest -q -p no:cacheprovider \
  tests/unit/test_catalogue_schema.py tests/regression/test_catalogue_preview.py
```

To generate another private example choose a new directory. The
[rehearsal](../scripts/check_catalogue.py) refuses an occupied destination.

```bash
PYTHONPATH=src python -B -m scripts.check_catalogue \
  --workspace "$SIGMANGO_WORKSPACE" \
  --output "$SIGMANGO_WORKSPACE/work/P62-example-01"
```

The P6.2 example matches the three stellar fits to P5B and the two
regular gas and EW products to P5.25. It checks five manifests, seven
module runs, 19 apertures and 27 result groups. All 180 model fields
survive the readback, including recovery reasons alongside the fits,
open lower pressure bounds and failed JY22 checks. The checker sums
the shared linear rate and luminosity maps on each selection.
`OH_M13` is blank in this P6.2 example.
In that example the two pair rows use the real wiki and redshift values
with empty module slots.

The [P6.3 example](catalogue-tables.md#verify-the-detail-tables) copies
both display and index byte for byte. Its two detail tables share
the same result and aperture IDs. P6.4 adds two total spectra to that
index in a new directory. The [completed P6 checks](survey-catalogue.md#verification)
cover the shared model apertures, both pair members and the live MZR readers.
