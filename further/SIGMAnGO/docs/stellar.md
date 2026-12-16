# Stellar mass from the original nGIST fits

The `stellar` module uses the observed MUSE cube, the selected SFH fit
and the original spatial bins. It writes one stellar FITS file per fit
and saves the integrated values in that fit's manifest. The other modules
can run independently. [The archive reader](migration.md) and the
[paired calculation controls](mass-reference.md) serve different checks.

## Select the fit

| Fit | Native spatial bins | SFH maps, weights and CONFIG | MDEG | Matching gas and EW |
| --- | --- | --- | ---: | --- |
| 7000 regular | 7000 regular | 7000 regular | 12 | 7000 regular |
| 7000 SFH16 | 7000 regular | 7000 SFH16 | 16 | 7000 regular |
| 8900 regular | 8900 regular | 8900 regular | 23 | 8900 regular |

Specify the variant when requesting stellar mass. The SFH16 product
records both CONFIG hashes and reads the refit's `EBV` image. The ordinary
7000 photometry supplies the optional R-based EW comparison. Continuum
EW remains independent of either mass calculation.

Run from the SIGMAnGO checkout in the ICRAR environment. Choose a new
build ID for a new calculation. Use the same ID for all three directories.
Omit `--module gas --module ewha` when building only stellar maps.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src
export SIGMANGO_P5B_BUILD=IC3392-stellar-trial
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for band in 7000 8900
do
  python -B -m sigmango build IC3392 --band "$band" --variant regular \
    --module stellar --module gas --module ewha --build "$SIGMANGO_P5B_BUILD"
done
python -B -m sigmango build IC3392 --band 7000 --variant SFH16 \
  --module stellar --build "$SIGMANGO_P5B_BUILD"
```

The writer verifies each file and then publishes the completion manifest
under `work/builds/<build>/<product branch>/<fit folder>/`. Keep the files
together. The existing nGIST products and SIGMAnGO release paths stay intact.
For the verified example set `SIGMANGO_P5B_BUILD=P5B-IC3392-20261214-v1`.

```python
import os
from pathlib import Path
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
build = os.environ["SIGMANGO_P5B_BUILD"]
run = Run("IC3392", "7000", "SFH16")
manifest = Layout.from_workspace(run, root).build_dir(build) / "manifest.json"
stellar = read_fresh(manifest, "stellar")
log_mass = stellar.images["LOGMSTAR"]
log_density = stellar.images["LOGMASS_SURFACE_DENSITY"]
valid = stellar.masks["STELLAR_MASS_VALID"]
totals = stellar.metadata["integrated"]
```

## What the images measure

The primary identifies the variant, wavelength interval, velocity scale,
IMF, filter, dust law, mass-to-light conversion and geometry. Five Boolean
images come first. Each marks membership with 1.

| Flag | Meaning |
| --- | --- |
| `PHOT_VALID` | The observed R magnitude is finite, including unbinned spaxels. |
| `PHOT_BIN_VALID` | The spaxel has usable R photometry and a nonnegative spatial BINID. |
| `PHOT_USE_STAT` | Marks every contributing spaxel in a bin whose error uses the finite STAT subset. Bins without usable STAT errors use the sample standard error. |
| `STELLAR_EBV_ERR_USED` | A finite stellar reddening uncertainty contributes to the corrected magnitude error. |
| `STELLAR_MASS_VALID` | The derived stellar mass is positive and finite. |

Thirteen measurements follow. They include the four observed and
attenuation-corrected R magnitudes and errors, corrected flux and error
in nanomaggies, `ML_R`, log stellar mass and surface density with their
errors, and the newly retained `L_R` and `L_R_ERR` in solar R luminosities.
The binned flux is a **mean per spaxel**. Sum linear stellar mass over
contributing spaxels to recover the total. Taking one spaxel per bin
would drop the bin area. Count independent fit rows separately.

### From LIGHT weights to M/L

[Template preparation](../src/sigmango/stellar/templates.py) matches
the saved GRID in age, metallicity and alpha abundance. It validates the
weights against CONFIG and records both LSF digests, the individual SSP
digests, the ordered GRID and the prepared means. For these fits the
configured velocity step is 41 km/s and the templates use half that step.
The calculation preserves the original padding, redshift-dependent LSF
floor, wavelength-dependent Gaussian convolution and logarithmic rebinning.

For template j with fitted LIGHT coefficient w, prepared mean n and
BaSTI magnitude R, its contribution is `q = w × 10^(-0.4 R) / n`.
Normalise q by its sum in each bin and take the weighted mean of the
BaSTI Chabrier R-band mass-to-light ratios. Check the fraction sum and
the limits set by the contributing populations. The stored lookup values
pass through the original float32 precision before multiplication.

### Photometry, attenuation and errors

[Photometry](../src/sigmango/stellar/photometry.py) integrates the observed
cube through the speclite Bessell R response. The 7000 Å SFH limit applies
to template preparation. It does not truncate the observed cube. The code
requires at least 90% of the transmission weight and renormalises over
available wavelengths, including gaps in AO data. It reads compressed
images sequentially and maps ordinary FITS images. DATA precedes optional
STAT. The manifest records missing unit assumptions and the STAT status.
Conflicting units or shifted grids cause an error.

[Stellar mass](../src/sigmango/stellar/mass.py) applies Calzetti attenuation
at 0.64 µm to the stellar colour excess. The distance is 16.5 Mpc and the
solar absolute R magnitude is 4.61 AB. Surface density uses projected
pixel area in kpc² and the same inclination factor as SFR, with intrinsic
thickness 0.2. The manifest records a projected-only result if the table
lacks an exact inclination entry.

The formal errors propagate independent spectral samples and spaxels.
The fallback uses the sample standard error of the bin mean, with zero
scatter assigned to a singleton. An available stellar reddening error
enters in quadrature. IC3392 has no stellar reddening error extension
in any of the three fits. Its formal log mass error is 0.4 times the
photometric magnitude error. The estimates hold M/L, distance, inclination
and area fixed. Spaxels from a common bin share the fitted quantities.

## Integrated stellar preview

The [comparison script](../scripts/check_stellar.py) also writes
`IC3392_stellar.dat` as a plain-text ECSV table. It joins the two MAUVE
wiki tables and `new_redshifts` by galaxy ID and checks all common fields.
Their source rows have different orders. The 40 IDs agree and include
separate entries for NGC4567 and NGC4568. The preview contains just the
three verified IC3392 fits. The wiki columns retain source values and
spellings with a `wiki_` prefix. Their FITS columns lack explicit units.

```python
from astropy.table import Table

table = Table.read(root / "work" / build / "IC3392_stellar.dat", format="ascii.ecsv")
print(table["galaxy", "run", "z", "wiki_logMstar", "logMstar", "ML_R", "n_spax", "n_bin"])
```

`logMstar` and `logL_R` are the base-10 logs of the linear sums.
`ML_R` is the ratio of those sums. `mag_R_obs` uses all valid cube
photometry, including unbinned pixels. `mag_R` uses the corrected
photometry on valid bin members. The [survey catalogue](survey-catalogue.md)
adds component apertures, line sums and methods. The shared pair
keeps one stellar map per fit. Only the integrated sums use member labels.

## Verify the three fits

Use the [P0 reference files](mass-reference.md) and a fresh report
directory. The comparison reads the original archived products and
the first of the two matching frozen reruns. It checks all eleven
historical derived maps per fit, the six inherited spatial arrays,
the intermediate luminosity and error, the prepared template means,
the WCS and the integrated results. It also rejects all six incorrect
CONFIG assignments without changing any input files.

```bash
python -B -m scripts.check_stellar --workspace "$SIGMANGO_WORKSPACE" \
  --build "$SIGMANGO_P5B_BUILD" --output "$SIGMANGO_WORK/$SIGMANGO_P5B_BUILD"
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
python -B -m pytest -q tests/regression/test_stellar_products.py
```

For a combined build also run the [gas and EW controls](calculations.md#verify-ic3392)
with `export SIGMANGO_P5_BUILD="$SIGMANGO_P5B_BUILD"`. The R-based EW comparison
then uses the newly calculated regular R magnitudes after checking them
against the pinned reference. The comparison commands require the source
hashes of the build under test. Use a new build for current-source
regressions. The saved P5B stellar files remain readable. Their original
gas and EW comparison predates [C20](curti20.md).

In `P5B-IC3392-20261214-v1`, all 33 historical measurement and error
maps matched the frozen local reruns exactly. All 1,431 prepared means,
18 inherited spatial arrays and six luminosity and error maps matched
their respective controls. The six incorrect CONFIG assignments failed
as expected. The archived products have the same finite coverage and
differ by at most 8.89 × 10⁻¹⁶ dex in log stellar mass. All 180 gas
and EW comparisons matched the frozen local calculations.

The two 7000 fits have identical mass coverage and corrected R luminosity
maps. Their different stellar masses follow from the fitted M/L values.
The 8900 fit has different spatial coverage. Use a common aperture for
comparisons that seek to isolate the effect of the wavelength range.
