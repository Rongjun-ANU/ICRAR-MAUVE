# Integrated line and result tables

**D10-1, detail tables version 1.** Start with the 19 columns of
[`integrated.dat`](catalogue.md#display-columns). Use `results.ecsv` to
compare full-precision measurements and `lines.ecsv` to inspect the
spectra behind them. `integrated.json` holds the named sources, galaxy
properties, observation links, runs, apertures, recipes and original
scalar fields. All four files belong to one catalogue.

## Follow a fit to its spectrum

This example selects the IC3392 HII region in the 7000 Å gas run.
The two stellar fits at this wavelength share the same gas spectrum.
Run from the SIGMAnGO checkout in the ICRAR environment with
`SIGMANGO_WORKSPACE` set to the private workspace.

```bash
export PYTHONPATH=src
python -B - <<'PY'
import os
from pathlib import Path
from scripts.catalogue_schema import measurement
from scripts.catalogue_tables import read_tables
from sigmango.io.provenance import digest

work = Path(os.environ["SIGMANGO_WORKSPACE"]) / "work"
display, index, lines, results = read_tables(work / "P63-IC3392-20261215-v1")
gas = index["runs"]["G7000"]["run_id"]
aid, = [key for key, ap in index["apertures"].items()
        if ap["run_id"] == gas and ap["component"] == "IC3392"
        and ap["region"] == "HII" and ap["support"] == "common6"]
fit = results[(results["aperture_id"] == aid) & (results["method_id"] == "jy22")]
oh, = fit[fit["quantity"] == "o_h"]
spectrum = lines[lines["spectrum_id"] == oh["spectrum_id"]]
info = measurement(index, oh["result_id"], "o_h")
assert info["value"] == oh["value"] and len(spectrum) == 6
assert digest(work / info["manifest"]) == info["run"]["manifest_sha256"]
print(fit[["quantity", "value", "lower", "upper", "code"]])
print(spectrum[["line", "n_flux", "n_error", "raw", "corrected"]])
print(info["manifest"], info["result"]["source"])
PY
```

For a displayed science cell, use [`resolve`](catalogue.md#read-a-measurement)
and select its `(result_id, quantity)` in `results.ecsv`. Use the
galaxy entry for a wiki property or adopted redshift. Never join on row
position or cube name alone. NGC4567 and NGC4568 have separate galaxy
entries. Their shared cube can have its own aperture. Only the two
members' catalogue properties are available in this example.

## Line table

One row represents one native line in one summed spectrum. The key is
`(spectrum_id, line)`. A spectrum belongs to one `aperture_id`, which
identifies the run, component and segmentation, region, support rule,
grid and selected and contributing pixels. Apply HII and SF separately
to the shared maps. They can overlap.

| Columns | Meaning |
| --- | --- |
| `spectrum_id`, `aperture_id`, `line` | Keys into the spectrum metadata and the D10 aperture. Use canonical line names, e.g. `OIII5006`. |
| `wavelength`, `k_lambda` | Adopted rest wavelength in Å and dimensionless Calzetti coefficient at that wavelength. The wavelength comes from the [line registry](../src/sigmango/coverage.py). |
| `n_flux`, `n_error`, `n_both` | Contributing flux pixels, error pixels and their intersection. Error-only pixels can occur. |
| `n_bin`, `n_error_bin` | Distinct finite nonnegative spatial BINIDs for the two sets, including zero. |
| `flux_sha256`, `error_sha256` | SHA-256 of each Boolean footprint on the aperture grid, one byte per pixel in row-major order. |
| `raw`, `raw_error` | Flux sum and square root of the sum of squared errors on their respective footprints. |
| `corrected`, `corrected_error` | Flux and propagated error after one correction of the summed spectrum. All four flux columns use 10⁻²⁰ erg s⁻¹ cm⁻². |
| `ebv`, `ebv_error` | Integrated E(B−V) and formal uncertainty in mag, common to the spectrum. |
| `state`, `error_state`, `correction_state` | Raw measurement, error support and spectrum correction status. |

For `per_line`, the aperture's `n_spax` counts the union of flux
footprints. Error footprints must stay inside the selected region.
For `common6`, all six raw fluxes and errors must be finite and
positive on the same pixels. Each line inherits the aperture's counts
and footprint hash. At other wavelengths, keep the [native coverage
requirements](../src/sigmango/coverage.py). Omit unsupported methods
and lines. In particular a 7000 Å spectrum has no red [O II] chain.

`lines.meta["spectra"][spectrum_id]` records the aperture and run IDs,
ordered line names, coverage digest, law, Rᵥ, intrinsic Hα/Hβ and source.
For the saved example the source includes the native gas filename and
digest, available lines, assumed units where the HDUs lack units, gas
manifest digest and location within the manifest. The spectrum ID hashes
this metadata. The data digest covers every line value and mask.

The [Balmer calculation](integrated.md#raw-sums-and-one-dust-correction)
uses the larger of raw Hα/Hβ and the intrinsic ratio (2.86 here), with
Rᵥ = 4.05. The error uses the measured Balmer fluxes even at the floor.
The correction combines the flux and reddening terms in quadrature.
It omits covariance from the shared correction. Repeated spaxels in a
bin enter the sum separately. Independent quadrature gives √m σ for m
copies of the same error, whereas perfectly correlated copies give m σ.
The stored errors retain the former convention.

A finite sum of zero is `measured`. No contributing flux gives
`no_flux` and a masked sum. A failed sum on nonempty support gives
`invalid_raw`. Error support can be `matched`, `partial`, `absent` or
`missing` (samples exist but the error is unavailable). Keep missing
errors masked. A valid correction can retain a measured flux with a
missing error. The spectrum state is `ready`, `empty`, `invalid_raw`,
`invalid_balmer`, `invalid_corrected` or `uncorrected`. Keep usable
raw inputs when a correction fails.

## Result table

A row holds one named quantity within a method result. The
[schema](../schemas/integrated_tables.yaml) lists the quantities,
physical units, scales and uncertainty types for all 25 D10 methods.
The [inventory](integrated.md) gives the expressions and acceptance cuts.

| Columns | Meaning |
| --- | --- |
| `result_id`, `quantity` | Joint primary key. The result ID hashes `aperture_id`, `method_id` and `recipe_id`. |
| `aperture_id`, `method_id`, `recipe_id` | The D10 selection, estimator and exact settings. Follow the run to the input, product and manifest hashes. |
| `spectrum_id`, `input` | Link to a summed spectrum and its `raw`, `corrected` or `raw+corrected` inputs. Stellar and Hα map summaries use `map` and a masked spectrum ID. |
| `value`, `code` | Float64 scalar or signed int32 diagnostic. Store each flag, count, reliability indicator and validity test in its own row. |
| `unit`, `scale` | Physical unit and representation. For example, `M_sun/yr` with `log10` is log SFR. `O/H` with `12+log10` is oxygen abundance. `1` denotes dimensionless. |
| `uncertainty`, `error_unit` | Method convention and error unit. Logarithmic errors use dex. Limits are absolute endpoints on the reported scale. |
| `error`, `lower`, `upper` | Symmetric error or two endpoints. Keep fields outside the convention masked. |
| `state`, `error_state` | Availability of the quantity and of its uncertainty, separately. |

The result ID links every row to `index["results"][result_id]`, including
`source`, `diagnostics` and the original field names. The method recipe
separates choices such as the two O3S2 denominators. Recover the original
scalar dictionaries with [`decode(results)`](../scripts/catalogue_tables.py).
Errors and endpoints share their parent row. The schema lists the exact
suffixes to restore.

For Combined-C20, store each contributing `result_id` and its unnormalised
inverse-variance weight in `diagnostics.weights`, keyed by result ID.
Use the same aperture and denominator recipe throughout a combination.
The dominant index follows [the six calibrations](integrated.md#the-14-abundances-in-each-spectrum)
in order from 0 to 5. The saved example has no C20 fit yet.

| Convention | Interpretation |
| --- | --- |
| `none` | The method supplies no integrated error for this field. Includes the saved stellar and Hα summaries and the seven non-C20 strong-line abundances. |
| `c20`, `combined_c20` | Propagated error with calibration scatter, or formal combined error plus weighted RMS in quadrature. Keep `n_methods` and `dominant`. Zero contributors have index −1. |
| `pyneb`, `k25` | [Density and temperature](integrated.md#density-and-temperature) perturbations or the K25 formula. Keep a real zero error at a density floor and the two density flags. |
| `contour_061` | pyqz maximum displacement of the 0.61 peak-density contour along the relevant axis. This quantity has no Gaussian σ interpretation. |
| `ci68` | NebulaBayes 68% bounds. A signed infinity denotes an open edge. Keep the mean, mode and reliability test distinct. |
| `p16_p84` | JY22 16th and 84th percentiles. The posterior mean can lie outside a collapsed interval. |

Measured floats have state `measured`, signed diagnostics `recorded`
and unevaluated codes `not_evaluated` (−99). Preserve code zero. Use
an explicit null in the index and a masked field in ECSV for a missing
quantity. A per-quantity reason in `diagnostics.missing` takes precedence
over a solver failure or group status. Examples include `empty`,
`invalid_balmer`, `no_solution`, `out_of_range` and `zero_rate`. Use
`missing` if the cause is unknown. The uncertainty state can be `none`,
`missing`, `partial`, `finite` or `open`. Only the open lower and upper
NebulaBayes endpoints accept −∞ and +∞ respectively. The index uses
the strings `"-inf"` and `"+inf"` for these bounds.

An absent run or an unsupported method has no result row. For an
empty aperture retain the zero counts. Preserve absent model entries
when no fit ran. Where a source explicitly reports a missing scalar,
keep its named row and reason. A positive pixel count alone cannot
establish that a solver returned a measurement.

pyqz and NebulaBayes use corrected sums. JY22 uses raw sums.
`results.meta["jy22"][result_id]` retains the ordered N2, S2, R3
log ratios in dex and their 3 × 3 covariance in dex². The common Hα
denominator couples N2 and S2. This covariance covers the line-ratio
transformation only. Interpret [method codes](integrated.md#photoionisation-models)
with the linked failure, recovery reason and warnings.

## Verify the detail tables

The [private rehearsal](../scripts/check_catalogue_tables.py) verifies
the P6.2 receipt and both P5.25 gas manifests. It reads the saved
spectra and fits directly. It requires a new destination. To reproduce
the check, keep `P62-IC3392-20261215-v1` and the original builds under
the workspace's `work/` directory.

```bash
export PYTHONPATH=src
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
python -B -m pytest -q -p no:cacheprovider \
  tests/unit/test_catalogue_tables.py tests/regression/test_catalogue_tables_saved.py
python -B -m scripts.check_catalogue_tables \
  --workspace "$SIGMANGO_WORKSPACE" \
  --output "$SIGMANGO_WORKSPACE/work/P63-example-01"
```

The saved `P63-IC3392-20261215-v1` has the same five-row display and
JSON index as P6.2. Both ECSV tables store that index's SHA-256 and
the detail schema digest. `report.json` records the parent receipt,
source hashes, file hashes and counts. `SHA256SUMS` covers the four
catalogue files and report. The saved receipt digest is
`79ceb4ae28e375c0c83eedc64dd898bd7b9546e0b728974026133c16fc3a5f6e`.

- HII and SF at 7000 and 8900 Å give four spectra and 24 line rows.
  All raw sums and errors match the manifests. Applying the recorded
  Calzetti law to those sums reproduces E(B−V), corrected fluxes and
  their formal uncertainties exactly.
- The 153 result rows restore 213 scalar fields from 27 groups.
  These include 15 stellar, 18 Hα and 180 model fields. Of the 213,
  44 are integer diagnostics. All four pyqz fits required recovery
  (code 13), all four NebulaBayes fits have an open lower pressure bound
  (flag 12), and all four JY22 fits failed the empirical χ² check
  (flag 32, `valid=1`, `fit_ok=0`).
- Unequal flux and error support and failed corrections are synthetic
  tests. The P6.3 spectra use common six-line support. The
  [P6.4 example](integrated-strong-lines.md) adds the total spectra
  with per-line support and fills `OH_M13` for IC3392.
  The [survey catalogue](survey-catalogue.md) reconstructs the four
  common model apertures from pixels and adds the integrated member
  measurements. It retains a single set of shared maps for the pair.
