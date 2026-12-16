# Integrated survey catalogue

**P6 · D10-1 · 15 December 2026.** Open `integrated.dat` in
`work/builds/P6-catalogue-20261215-v1/` for the 19-column display.
There are 40 galaxies in the 39 inherited 7000 Å cubes. Three additional
IC3392 rows exercise the native P5 products. Select a run before counting
galaxies or fitting a relation.

| Rows | Stellar input | Gas input | EW link |
| --- | --- | --- | --- |
| One per physical galaxy, 7000 Å | `F<cube>`, inherited SFH16 map | `A<cube>`, inherited regular maps | Empty |
| IC3392, 7000 Å | `S7000` or `S16`, two native P5B fits | `G7000`, shared P5.25 gas | `E7000` |
| IC3392, 8900 Å | `S8900`, native P5B | `G8900`, P5.25 | `E8900` |

The native results retain the P6.4 identities. The inherited rows use
new integrated calculations on existing local maps. Their presence
does not establish that a fresh spatial build passed for these cubes.
The [EW driver](integrated.md#ew-and-redshift) supplies a spatial
measurement only. The EW links identify the native continuum runs.

## Read the catalogue

Run from the SIGMAnGO checkout in the ICRAR environment. The short
table carries the [display precision](catalogue.md#display-columns).
Use `resolve` to recover the recorded scalar and its provenance before
doing arithmetic. This example finds the two components on their shared
gas run and retrieves the full-cube measurement separately.

```bash
export PYTHONPATH=src
python -B - <<'PY'
import os
from pathlib import Path
from scripts.catalogue_schema import resolve, measurement
from scripts.catalogue_tables import read_tables
from scripts.survey_catalogue import BUILD, PAIR
from sigmango.io.provenance import digest

work = Path(os.environ["SIGMANGO_WORKSPACE"]) / "work"
table, index, lines, results = read_tables(work / "builds" / BUILD)
sample = table[[str(r["gas_run"]).startswith("A") for r in table]]
assert len(sample) == len(set(sample["galaxy"])) == len(index["galaxies"])
pair = sample[sample["cube"] == PAIR]
for row in pair:
    value = resolve(index, row, "OH_M13")
    assert digest(work / value["manifest"]) == value["run"]["manifest_sha256"]
    aid = value["result"]["aperture_id"]
    spectrum = lines[lines["aperture_id"] == aid]
    print(row["galaxy"], resolve(index, row, "z")["value"], value["value"])
    print(spectrum["line", "n_flux", "raw", "corrected"])
rid, = [k for k, r in index["results"].items()
        if r["method_id"] == "O3N2-M13"
        and index["recipes"][r["recipe_id"]]["name"] == "M13-1"
        and index["apertures"][r["aperture_id"]]["component"] == "whole"
        and index["apertures"][r["aperture_id"]]["region"] == "total"]
print(PAIR, measurement(index, rid, "o_h")["value"])
PY
```

The [index](catalogue.md#keys-and-provenance) connects each science cell
to a result and a quantity. Follow `aperture_id` to the contributing
pixels and `recipe_id` to the calculation. The [detail tables](catalogue-tables.md)
supply units, errors, bounds, diagnostics and raw and corrected fluxes.
`report.json` records the independent checks, model warnings, alternative
error estimates and comparisons with the live MZR notebook. `SHA256SUMS`
covers the four catalogue files and the report. The report and run index
identify each manifest by SHA-256.

## The shared pair

**Apply the photometric segmentation only when integrating.** NGC4567
and NGC4568 use the same `NGC4567_8` maps, WCS, bin IDs, leading quality
HDUs, HII and SF selections and EW product where available. Do not cut,
split, relabel or mask a map by member. The segmentation file enters the
[aperture calculation](../scripts/survey_catalogue.py) after reading the
shared images. The builder writes tables and source records only.

The 7000 Å primary image in
`../NGC4567_8_photometric_segmentation_7000.fits` matches the WCS and
1059 × 971 array of the science data. Its finite footprint matches
both the spatial mask and valid bin IDs. The SHA-256, FITS checksums,
HDU 0, photometric labels and 0.2 and 0.8 boundaries are checked before
use. Neither the unsuffixed image nor the older nine-HDU segmentation
enters this measurement. No 8900 Å pair is available for this check.

| Aperture | Label | Pixels before measurement cuts | Role |
| --- | --- | ---: | --- |
| NGC4567 | 1 | 206,168 | Physical galaxy |
| NGC4568 | 2 | 237,704 | Physical galaxy |
| Mixed | 0 | 67,211 | Separate contribution |
| Outside | NaN | 517,206 | Unassigned support |
| Whole | No label cut | 1,028,289 | Independent cube reference |

The member selections share zero pixels and zero bin IDs. Mixed pixels
share 121 bins with NGC4567 and 145 with NGC4568. Keep fractional
spatial coverage at bin boundaries. For each fixed selection use the
sum of both members, mixed and outside to check the whole. The 30 checks
cover linear mass, R flux, luminosity, SFR and six raw lines over total,
HII and SF support. The regional stellar sums in these checks are
partition controls. Displayed stellar quantities use the total aperture.
Empty contributions have zero support and a null measurement.

Each component and the whole have separate spectra and result IDs.
Recompute extinction, ratios, abundances and model fits on each
applicable spectrum. Each member's `logMstar` comes from the sum of
`10**LOGMSTAR` on its SFH16 pixels. The notebook's `mass_proxy` instead
multiplies the whole regular mass from the log by the member's fraction
of the full SFH16 mass, including mixed pixels in the denominator. It is
an estimate. The two adopted redshifts remain separate. The mean used by
the shared EW workflow stays in its own provenance.

## Inputs and coverage

- The [builder](../scripts/build_catalogue.py) verifies the P6.4 receipt,
  reopens the P5.25 gas manifests and original IC3392 nGIST inputs, and
  checks the HII, SF and raw model selections against the quality images.
  The native stellar and EW references remain linked to P5B and P5.25.
- Each inherited source manifest records the gas map, mask, SFH16
  spatial and S/N maps, SFH16 CONFIG, regular and SFH16 mass logs and
  gas log by path and SHA-256. These JSON files document inputs. They
  contain no newly built FITS products. The original regular CONFIG is
  unavailable. `regular_config` is null. For this archive only, the
  shared binning identifier and the gas `config_sha256` use the digest
  of the recorded gas header settings. `config_source` and
  `binning_config_source` identify this substitution. The SFH16 stellar
  CONFIG has its own file digest. Gas coverage uses the 7000 Å limits
  from the available CONFIG and the actual flux and error extensions.
  The inherited gas flux HDUs lack BUNIT. Their adopted native units
  are 10⁻²⁰ erg s⁻¹ cm⁻², recorded as assumed.
- Join both wiki FITS tables and `new_redshifts` by normalised galaxy
  ID. Require equal ID sets, matching common fields, finite adopted
  redshifts and unique keys. Conflicts or omissions stop the build.
  Matched masked properties remain blank. Four valid redshifts are
  negative. The wiki files do not declare units. Confirm their units
  and the class definition before scientific interpretation.
- The inherited SFH16 photometry uses corrected R light and stellar mass.
  Uncorrected integrated magnitudes and the regular stellar summaries
  survive as printed values in `report.logs.logged_photometry` with
  units, decimal places, filename, hash and one-based line. The original
  pre-binning photometry is unavailable for a full-precision replay.
  `index.archive[cube].regular_mass` also records the MZR input.
- The Hα calculation sums the linear corrected SFR and luminosity images.
  The total includes the driver's upper-limit substitutions. Apply HII
  and SF separately. They can overlap. The regional legacy SFR images
  are surface densities. No integrated rate or stellar error is inferred.

## Spectra and uncertainties

The [spectrum code](../scripts/apertures.py) stores both the selected
and contributing support. `area_kpc2` in each aperture is the projected
contributing area at the adopted distance. For a particular line use
`n_flux` or `n_error` times the run's pixel area. Inclination applies to
surface densities. A missing sum is null, a measured zero remains zero
and the log of a zero rate is missing. A failed fit keeps its status.

- [Strong lines](../scripts/catalogue_spectra.py) use separate flux and
  error footprints and one integrated Calzetti correction. Whole and
  regional sums use masked spatial-bin means. The member total and
  strict stellar `SNR_POSTFIT > 25` check read the original archive
  flux HDUs as in the notebook. O3N2–M13 requires positive inputs for
  the notebook and the calibrated index range. Each regular spectrum
  retains the historical Hβ O3S2 recipe and its independent Hα revision,
  including C20 contributors, weights and errors.
- [Model fits](../scripts/catalogue_models.py) require positive finite
  raw fluxes and errors in all six lines on the same pixels. Sum the
  observed fluxes, add the errors in quadrature and correct the totals
  once for pyqz and NebulaBayes. JY22 uses the raw sums and propagates
  the covariance of the log ratios, including their shared Hα term.
  For the four IC3392 spectra the sums, errors, corrections and support
  reproduce the saved inputs exactly. Independent analytical covariance
  differs from the saved Jacobian result by at most 5.30 × 10⁻²³ dex².
- [Plasma methods](../scripts/catalogue_plasma.py) recompute density from
  the raw summed [S II] pair on each required footprint. [N II]
  temperature uses corrected lines. K25 requires 8000–13000 K inclusive.
  The 8900 Å run supports the red [O II] chain. Retain the original
  integer wavelengths and the four-transition calculation under distinct
  recipe IDs. Omit this chain at 7000 Å and omit the uncovered direct
  [S III] pathway in both bands. Failed solutions within covered methods
  remain in the results. See the [method inventory](integrated.md#density-and-temperature)
  for the line gates, endpoint errors and calibration terms.

Repeated bin values count once per selected pixel in the legacy sum.
For `m` identical copies, the reported independent-pixel error is
`sqrt(m) × σ`. Perfect correlation within that bin gives `m × σ`.
For each common model aperture the report gives the pixel and bin
counts, projected area, maximum multiplicity, formal errors and a
sensitivity calculation that sums σ within each bin before adding
bin variances. This alternative assumes independent bins. It does not
estimate the actual covariance or change the fitted inputs.

## Verification

The saved 43 rows resolve to 85 module runs and 660 apertures. The
430 spectra supply 2,426 line rows. The 6,874 result rows restore
10,232 scalar fields in 3,502 result groups, including errors,
interval endpoints, diagnostic codes and nulls. The saved
`SHA256SUMS` digest is
`40994f0a16e936ce1216a0c2c8a28a6b5c15146811806a622786956da82cd818`.

| Native IC3392 model aperture | Pixels | Bins | Projected area (kpc²) | Hα error ratio |
| --- | ---: | ---: | ---: | ---: |
| 7000 HII | 15,031 | 2,207 | 3.8474 | 2.26 |
| 7000 SF | 18,321 | 2,473 | 4.6895 | 2.29 |
| 8900 HII | 14,845 | 2,404 | 3.7998 | 2.16 |
| 8900 SF | 18,029 | 2,679 | 4.6148 | 2.19 |

The last column divides the fully correlated within-bin sensitivity
estimate by the legacy formal error on the summed raw Hα flux.

The [log checker](../scripts/catalogue_validation.py) compared the
following inherited 7000 Å quantities with the matching processing logs.
All comparisons passed at the stated precision.

| Quantity | Check |
| --- | --- |
| SFH16 photometry | 156 values covering corrected magnitude, luminosity, mass and M/L at the printed 3 or 4 decimals |
| Hα | 117 pairs of linear and log SFRs and 78 luminosities at the driver's display precision |
| Strong lines | 1,565 finite abundances and 73 missing positions in 1,638 comparisons. Maximum absolute difference 1.78 × 10⁻¹⁵ dex. All 117 combination counts and dominant methods agree |
| Model grid | 78 HII or SF headings with pixel and bin counts, E(B−V) and its error, plus 3,510 fit fields including flags, signed bounds and missing entries |
| Plasma | 234 density, temperature and K25 measurements with their supported errors, flags and footprint counts |

The two member apertures add four HII and SF model spectra beyond the
78 whole-cube regional spectra. Of these 82 fits, pyqz required recovery
in 76 and returned an off-grid centre in four (both selections of
NGC4294 and NGC4396). The recorded runtime warning concerns division in
pyqz. All four native IC3392 spectra also required recovery and have open
lower NebulaBayes pressure bounds. Across all 86 integrated spectra, 33
have open lower pressure bounds. Every JY22 fit returned numerical values
and failed the χ² test. Keep `fit_ok` separate from `valid`.

The [MZR comparison](../scripts/check_mzr_catalogue.py) runs the pinned
readers, selections and fit cells of `20261208_initial_check_integrated_MZR.ipynb`
on a temporary copy. It compares the live readers with the catalogue at
full and log precision. Plotting and literature comparisons are excluded.
All 13 selections retain their members. All 40 galaxies retain their
masses under the notebook convention and their total and strict M13
abundances. The strict masks agree pixel by pixel, with 11,379,805
selected pixels. The largest log SFR change is 0.004797 dex because
the old logs report two decimals. At log precision all ten fitted
coefficients agree within 10⁻¹². The [older saved cell 21](integrated.md#mzr-notebook)
used a different pair normalisation. This test compares the live inputs.

## Reproduce the checks

Load the local environment from this checkout. The read-only check
reopens the saved files, resolves their manifests and checks the
measurement IDs, types and exact numeric round trip. The regression
tests also evaluate the original plasma scalars at the native sums.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
python -B -m scripts.build_catalogue --workspace "$SIGMANGO_WORKSPACE" --verify
python -B -m pytest -q -p no:cacheprovider \
  tests/unit/test_survey_apertures.py tests/unit/test_mzr_catalogue.py \
  tests/regression/test_survey_catalogue.py
```

A full reproduction needs the same local archive and wiki files beside
the checkout, the original nGIST inputs, the earlier private builds,
the P6.4 parent, the MZR notebook and the [model environment](model-compatibility.md).
Use a workspace with those inputs and an unused `work/builds/P6-catalogue-20261215-v1`
destination. Set `TMPDIR` to a writable temporary directory with enough
space for the model packages and catalogue.

```bash
python -B -m scripts.build_catalogue --workspace "$SIGMANGO_WORKSPACE" --scratch "$TMPDIR"
```

The builder checks every input, assembles a temporary catalogue, runs
the notebook comparison, verifies the candidate and copies it to a new
directory. It refuses an existing destination. Reopen the result with
`--verify`. The [validation plan](superpowers/plans/2026-12-12-sigmango.md#p7-scientific-and-numerical-validation)
reuses the integrated MZR comparison alongside representative native map checks.
