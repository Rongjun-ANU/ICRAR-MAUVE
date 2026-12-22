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
To read the original 19-HDU example, set
`SIGMANGO_P5B_BUILD=P5B-IC3392-20261214-v1` for the reading example only.

```python
import os
import numpy as np
from pathlib import Path
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
build = os.environ["SIGMANGO_P5B_BUILD"]
run = Run("IC3392", "7000", "SFH16")
manifest = Layout.from_workspace(run, root).build_dir(build) / "manifest.json"
stellar = read_fresh(manifest, "stellar")
log_mass = stellar.view("LOG_MSTAR")
log_density = stellar.view("LOG_SIGMA_MSTAR")
valid = np.isfinite(log_mass)
totals = stellar.metadata["integrated"]
```

## What the images measure

**Stellar schema 0.2** stores a primary header and 13 measurements.
A usable nGIST Monte Carlo file adds `ML_R_ERR` immediately after
`ML_R`. The [schema](../schemas/products.yaml) gives the order and
aliases, and the [writer](../src/sigmango/io/stellar.py) checks the five
internal selections before omitting them from the file.

| Without MC | With MC | Image or pair | Unit |
| ---: | ---: | --- | --- |
| 0 | 0 | Primary header | — |
| 1–2 | 1–2 | `FLUX_R_CORR`, `FLUX_R_CORR_ERR` | nanomaggies |
| 3 | 3 | `ML_R` | M☉ / L☉,R |
| — | 4 | `ML_R_ERR` | M☉ / L☉,R |
| 4–5 | 5–6 | `LOG_MSTAR`, `LOG_MSTAR_ERR` | log₁₀(M★ / M☉), dex error |
| 6–7 | 7–8 | `LOG_SIGMA_MSTAR`, `LOG_SIGMA_MSTAR_ERR` | log₁₀(Σ★ / (M☉ kpc⁻²)), dex error |
| 8–9 | 9–10 | `MAG_R_OBS`, `MAG_R_OBS_ERR` | AB mag, mag error |
| 10–11 | 11–12 | `MAG_R_CORR`, `MAG_R_CORR_ERR` | AB mag, mag error |
| 12–13 | 13–14 | `L_R`, `L_R_ERR` | L☉,R |

Use `stellar.view(name)` with either naming convention for the measurements
that were renamed. The `images` and `masks` dictionaries reflect the file
on disk. The [saved schema 0.1 examples](native-hdus.md#stellar) retain
their 19 HDUs. New files contain no mask HDUs. Use finite `LOG_MSTAR` for
mass support. Individual unbinned photometry cannot be recovered from
the binned magnitude. Read `BINID` and stellar `EBV` from the matched nGIST
spatial and SFH maps.

The binned flux is a **mean per contributing spaxel**. Sum linear mass
over those spaxels to recover the total. Spaxels in one bin share the
same fit. Count the independent bins separately.

### Primary header

| Group | Keywords |
| --- | --- |
| Product and versions | `ORIGIN`, `SIGMVER`, `NGISTVER`, `SCHEMAV`, `DATE`, `MODULE`, `CUBEID`, `RUN` |
| nGIST fit | `VARIANT`, `RUN_ID`, `SFHMETH`, `LMIN`, `LMAX`, `VELSCALE`, `MDEG`, `REGUL`, `FIXKIN`, `SFHMASK` |
| Populations and M/L | `IMF`, `NORMTEMP`, `MLMODE`, `MLNORM`, `SSPLIB`, `MLTABLE` |
| Photometry | `FILTER`, `MAGSYS`, `MSUN_R`, `RMINCOV`, `RPHOT` |
| Attenuation | `DUSTLAW`, `R_V`, `ATTWAVE`, `K_R` |
| Geometry | `DIST_MPC`, `AREAKPC2`, `INCLDEG`, `Q0`, `INCLFACT` |
| Errors | `EBVERR`, `MLERR` and, for MC, `MLNMC` |

`NGISTVER` identifies the MAUVE input series. `SCHEMAV` matches
`products.stellar.schema` in the manifest. The shared build and archive
schema remains 0.1. The manifest carries `profile`, `provenance.build`
and the stellar product's `provsha` and `metasha`. These fingerprints
cover the provenance and the product entry excluding its own `metasha`,
respectively. Keep the manifest with its FITS file. The reader checks
the file digest, FITS checksums, header, image order, units and grid.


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
images sequentially and maps ordinary FITS images. The MUSE cube must
contain DATA followed by a matching STAT variance extension. The
manifest records missing unit assumptions and variance coverage.
Conflicting units or shifted grids cause an error.

[Stellar mass](../src/sigmango/stellar/mass.py) applies Calzetti attenuation
at 0.64 µm to the stellar colour excess. The distance is 16.5 Mpc and the
solar absolute R magnitude is 4.61 AB. Surface density uses projected
pixel area in kpc² and the same inclination factor as SFR, with intrinsic
thickness 0.2. The manifest records a projected-only result if the table
lacks an exact inclination entry.

STAT errors assume independent spectral samples and spaxels. The bin
error uses the finite STAT subset. A bin without usable variance has a
missing photometric error, including a singleton. A measured zero
variance remains zero. A supplied stellar reddening error contributes
in quadrature to the corrected magnitude error. The IC3392 fits lack
this error, recorded as `EBVERR=ABSENT`.

### Monte Carlo uncertainty in M/L

When `SFH.MC_PPXF` requests at least two draws, the planner looks for
the selected run's `_sfh-weights_mc.fits` or `_sfh_weights_mc.fits`,
including gzip variants. The [nGIST writer](https://github.com/geckos-survey/ngist/blob/038e9fa4839758e9dae53baeaf93a82bd75d8026/ngistPipeline/starFormationHistories/ppxf_sfh_wrapper.py#L717-L750)
stores one `MC_ITER_i` table with a `WEIGHTS_MC` column per draw. The
same prepared SSP means and R-band conversion apply to every draw.
The central estimate continues to use the main fit.

For each bin, retain finite, nonnegative weight vectors with positive
total weight. With at least two usable draws, take half the difference
between the 84th and 16th percentiles of the resulting M/L values,
following the [nGIST percentile convention](https://github.com/geckos-survey/ngist/blob/038e9fa4839758e9dae53baeaf93a82bd75d8026/ngistPipeline/starFormationHistories/ppxf_sfh_wrapper.py#L499-L504).
Other bins have a missing M/L error. `MLNMC` counts distinct draws used
in at least one eligible bin. `metadata.templates.mc.usable_per_bin`
records counts by weight row. With no usable file or no eligible bins,
`MLERR=ABSENT` and the product omits `ML_R_ERR` and `MLNMC`.
Conflicting fit metadata, iteration order or dimensions stop the build.

For fixed distance and geometry, the two formal logarithmic mass errors
use the same terms, with $\Upsilon_R$ the R-band mass-to-light ratio.

$$
\sigma_{\log_{10} M_\star} = \sigma_{\log_{10} \Sigma_\star}
= \sqrt{(0.4\,\sigma_{m_{R,\mathrm{corr}}})^2 +
\left(\frac{\sigma_{\Upsilon_R}}{\ln(10)\,\Upsilon_R}\right)^2}.
$$

Propagate available terms independently and leave the result missing
when all terms are missing. The M/L term affects only the two mass
errors. These formal uncertainties exclude covariance, distance,
geometry and systematic uncertainty in the population models.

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

For temporary builds in a separate workspace, pass
`--build-workspace` to `scripts.check_stellar` and set
`SIGMANGO_REGRESSION_ROOT` to that workspace. Keep `--workspace` pointing
to the frozen inputs. Use `SIGMANGO_P5B_REPORT_DIR` when the report
directory is outside the temporary workspace's default `work/<build>`.

On 20 December 2026, the temporary `P11-stellar-check` builds for
IC3392 reproduced all 13 retained maps and integrated values for
each of the three fits. All four stellar regression tests passed.
The six older IC3392 and NGC4321 files reopened with their original
19-HDU layouts. The optional 15-HDU branch was exercised with
synthetic nGIST-format MC weights. These galaxies have no MC inputs.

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
