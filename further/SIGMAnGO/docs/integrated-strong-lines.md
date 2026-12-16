# Integrated strong lines

**P6.4 · D10-1.** The total spectrum uses the available pixels of each
raw line. Apply one Balmer correction to the sums. The [catalogue](catalogue.md)
displays the resulting O3N2–M13 abundance as `OH_M13`. The
[detail tables](catalogue-tables.md) store all 14 abundances, seven
C20 uncertainties, the number of contributors and the dominant index
for each gas run. Both stellar choices at 7000 Å use one gas result.

## Read a total

From the SIGMAnGO checkout in the ICRAR environment, set
`SIGMANGO_WORKSPACE` to the private workspace. The example selects a
displayed abundance and follows its ID to the six summed lines.
The measurement is in 12 + log₁₀(O/H). Only the display rounds it.

```bash
export PYTHONPATH=src
python -B - <<'PY'
import os
from pathlib import Path
from scripts.catalogue_schema import resolve
from scripts.catalogue_tables import read_tables
from sigmango.io.provenance import digest

work = Path(os.environ["SIGMANGO_WORKSPACE"]) / "work"
display, index, lines, results = read_tables(work / "P64-IC3392-20261215-v1")
row, = display[display["stellar_run"] == "S16"]
link = resolve(index, row, "OH_M13")
oh, = results[results["result_id"] == link["result_id"]]
spectrum = lines[lines["spectrum_id"] == oh["spectrum_id"]]
aperture = link["aperture"]
assert (aperture["region"], aperture["support"]) == ("total", "per_line")
assert oh["value"] == link["value"] and len(spectrum) == 6
assert digest(work / link["manifest"]) == link["run"]["manifest_sha256"]
print(row["OH_M13"], link["value"], link["recipe"]["name"])
print(spectrum[["line", "n_flux", "n_error", "n_bin", "raw", "corrected"]])
print(results[results["aperture_id"] == oh["aperture_id"]][["method_id", "quantity", "value", "error", "code"]])
PY
```

## Calculation

1. Verify the regular gas run, CONFIG, spatial binning, mask and
   gas-bin maps against the P5.25 manifest. The [native reader](../src/sigmango/nebular/lines.py)
   averages each flux and error over finite values within spatial
   `BINID`, preserves missing pixels and applies `MASKFILE[MASK] == 0`
   after averaging. Repeated values contribute once per retained spaxel.
2. [Sum each line](../scripts/integrated.py) over its full 2D grid,
   and sum its squared errors independently before taking the square
   root. A negative flux can contribute. The total has no BPT, common
   six-line or S/N selection. The aperture records the union of flux
   footprints. Each line retains separate flux, error and overlap counts.
3. Require positive finite summed Hα and Hβ. Use Calzetti with Rᵥ = 4.05
   and a minimum Hα/Hβ of 2.86 in this example. Keep raw errors before
   applying the [correction and error propagation](integrated.md#raw-sums-and-one-dust-correction).
   The original driver overwrites its total error variables. The catalogue
   keeps both pairs in 10⁻²⁰ erg s⁻¹ cm⁻².
4. Evaluate the [14 scalar calibrations](integrated.md#the-14-abundances-in-each-spectrum)
   on the corrected sums. The first seven omit the spatial abundance
   cut. Retain the M13 and PP04 diagnostic ranges and the N06 positivity
   test. Flag nonpositive inputs even if a ratio of two negative values
   gives a finite answer.

**C20 recipe.** `SFRZ-C20-HB-1` reproduces the original O3S2 sulphur
denominator Hβ and both Hβ terms in the propagated uncertainty. The
[development maps](curti20.md#definition-of-o3s2) keep `MAUVE-C20-HA-1`.
For the integrated calculation choose the allowed root nearest any
finite D16 estimate, otherwise nearest 8.69. Every allowed root lies
between 7.99 and 8.99. Clipping the target to the enclosing interval
[7.63, 9.23] therefore preserves the nearest root and avoids the spatial
solver's fallback for extreme priors. The diagnostics retain the original
D16 value. Combine all accepted C20 estimates with positive errors using
inverse variance. Save the individual result IDs and weights, formal error,
weighted RMS, contributor count and dominant index.

**Missing inputs.** The driver can return zero for an all-NaN sum.
D10-1 masks an absent flux or error and retains a measured zero.
A missing error can leave an M13 abundance measurable while preventing
a C20 estimate. The legacy arithmetic in this case can produce a
dust-only error. The formal errors still omit covariance both from
repeated spatial bins and from the shared Balmer correction.

## Why the order matters

The two synthetic pixels below have equal Hβ flux and different
attenuation and line ratios. Use unit errors throughout.

| Pixel | Hβ | [O III] 5006 | Hα | [N II] 6583 | [S II] 6716 | [S II] 6730 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 100 | 200 | 286 | 30 | 32 | 31 |
| 2 | 100 | 50 | 800 | 280 | 90 | 60 |

The ratio of the Hα and Hβ sums is 5.43. Correcting this one spectrum
gives **8.40136** for O3N2–M13. Correcting each pixel first gives
**8.50001** because it increases the relative contribution of the
more attenuated second pixel. The difference is 0.09865 dex for this
example. The [unit test](../tests/unit/test_apertures.py) checks both
answers and the change in summed corrected Hα.

## Verification

The private example `P64-IC3392-20261215-v1` extends P6.3 with two
total spectra. The five display rows retain the same 19 columns.
The catalogue now contains 36 line rows, 185 result rows and 259
scalar fields. Only the three IC3392 `OH_M13` cells gained values.
NGC4567 and NGC4568 retain their separate wiki properties and adopted
redshifts pending the member measurements.

- The [control](../scripts/strong_line_reference.py) checks the frozen
  [driver](../SFR+Z.py) digest before executing only the original
  functions, constants and total block at lines 5850–6088 in memory.
  For both IC3392 bands the binned inputs match pixel by pixel.
  The comparison covers all raw and corrected sums and errors, the
  decrement, reddening and its uncertainty. All 28 abundances and 14
  C20 errors agree exactly. The 7000 Å log provides another check.
  The 8900 Å comparison uses the original expressions on native inputs.
- The [regression suite](../tests/regression/test_integrated.py) compares
  256 seeded synthetic spectra with the same original expressions.
  The 2,412 finite abundances and 1,172 missing positions agree. A
  separate low-D16 example tests root selection outside the spatial range.
- A read-only check on 39 archived 7000 Å cubes recovered all 55
  missing results among 546 totals. The 491 finite values differed
  from the logs by at most 1.78 × 10⁻¹⁵ dex. The missing counts were
  8 N2-M13, 12 N2-PP04, 13 N2-C20 and 22 S2-C20. Every Combined-C20
  count and dominant label agreed. This checks whole cubes, including
  the shared pair, using inherited gas maps and SFH16 spatial bins.
  The [survey comparison](survey-catalogue.md#verification) checks the
  member apertures and strict S/N selection separately.

Run the tests and [build another example](../scripts/check_integrated.py)
in a fresh destination. The comparison requires the P6.3 parent, the
two P5.25 manifests, their native inputs and the IC3392 7000 Å log.

```bash
export PYTHONPATH=src
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
python -B -m pytest -q -p no:cacheprovider \
  tests/unit/test_apertures.py tests/regression/test_integrated.py
python -B -m scripts.check_integrated \
  --workspace "$SIGMANGO_WORKSPACE" \
  --output "$SIGMANGO_WORKSPACE/work/P64-example-01"
```

To repeat the archive comparison separately, run the following command
from the same checkout. It reads the local 7000 Å tree and hashes the
input files. The comparison uses an absolute tolerance of 10⁻¹³ dex
and requires the same missing positions and combination diagnostics.

```bash
PYTHONPATH=src python -B - <<'PY'
from pathlib import Path
from scripts.strong_line_reference import archive_totals
print(archive_totals(Path("../v3tk_v7.6.8_7000")))
PY
```

The saved receipt digest is
`5fa92d16ff60147422ba84a8004cd35e8ee5dcb26239d7114393f0ed4b9409ee`.
The archive comparison's input digest is
`ac49e5b40d5f5a46afb526bcf15a7d693f882c16170ab9af993d1109681bff71`.
