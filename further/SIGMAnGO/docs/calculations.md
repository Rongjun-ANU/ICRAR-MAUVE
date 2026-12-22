# Calculate gas and Hα equivalent width

The private `FRESH-1` build reads the regular nGIST spatial bins and gas
maps. Choose `gas`, `ewha` or both. Both modules run independently of a
stellar mass product or an archive build. The gas module includes the
[three photoionisation models](combined-models.md). EW alone needs
only its native inputs and a redshift. See the
[stellar build](stellar.md) to calculate all three modules in one run
or to pair the regular 7000 gas and EW maps with the SFH16 stellar fit.

## Build one cube

Run from the SIGMAnGO checkout with the MAUVE workspace mounted.
Choose a new build ID. Each band gets a separate directory. An existing
run directory blocks that build.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export SIGMANGO_P5_BUILD=IC3392-native-trial
for band in 7000 8900
do
  python -B -m sigmango build IC3392 --band "$band" \
    --module gas --module ewha --build "$SIGMANGO_P5_BUILD"
done
```

Each invocation prints the path to `manifest.json` under
`work/builds/<build>/<branch>_SIGMAnGO/<cube>/`. The builder verifies the
FITS checksums, grid and values before publishing the manifest. Keep it
beside the FITS files. It records the resolved settings, input and source
digests, versions, field order, geometry, spectral coverage, assumed
units and EW window. The release directories remain unchanged.

## Select a map

The [reader](../src/sigmango/io/fresh.py) verifies one module at a time.
For the saved gas and EW build including the three model fits set
`SIGMANGO_P5_BUILD=P525-IC3392-20261215-v1`. The earlier [combined
build](stellar.md#verify-the-three-fits) predates C20.
Use [Galaxy](migration.md) for the earlier archive profile.

```python
import os
from pathlib import Path
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
layout = Layout.from_workspace(Run("IC3392", "7000"), root)
manifest = layout.build_dir(os.environ["SIGMANGO_P5_BUILD"]) / "manifest.json"
gas = read_fresh(manifest, "gas")
ew = read_fresh(manifest, "ewha")

d16 = gas.images["O_H_D16"]
hii = gas.masks["HII"]
valid = gas.masks["O_H_D16_VALID"]
d16_hii = gas.view("O_H_D16", "HII")
d16_hii_stored = gas.view("O_H_D16", "HII", legacy=False)
sigma_sfr_hii_comp = gas.view("SIGMA_SFR", "HII+COMP")
proxy = ew.images["PROXY_EWHA"]
```

The default view selects `HII & O_H_D16_VALID`. With `legacy=False` only
the HII selection applies to stored values. Earlier files include
extrapolations. Since gas schema 0.11 the seven non-C20 abundance maps
already contain NaN where a method failed its cuts. Both views then agree.
The reader recovers all 19 checks from the maps and corrected fluxes.
For a custom sample, combine the masks explicitly. FITS stores Boolean
masks as bytes with 1 for membership. Individual line flags use float32
so they can represent NaN. Use `gas.view("HA6562_FLAG") == 1` to select
Hα detections or `== 0` for usable non-detections.

For scheme 1, `gas.masks["HII+COMP"]` and `gas.masks["SF"]` return
the same array. With Astropy, use `hdus[gas.image_name("SF")]` to
select the physical extension across gas schema versions. Region filters
such as `gas.view("SIGMA_SFR", "NONSF")` still work after the removal
of the standalone complement masks. Since schema 0.4 the reader supports
`UNCLASSIFIED1` and `UNCLASSIFIED2` as independent region filters
without storing the two masks. Since schema 0.7 the reader also
reconstructs the 14 [BPT diagnostics](quality.md#gas-classifications)
from the corrected line measurements and raw comparison masks.

Since gas schema 0.9, the reader uses the six individual C20 abundance
and error pairs to check the four [combined maps](curti20.md#reading-the-product).
Use `gas.images["COMBINED_C20_IVAR_ERR"]` for the inverse-variance
component and `gas.images["O_H_COMBINED_C20_ERR"]` for the total error.

Gas schema 0.10 also reconstructs the 17 [individual quality fields](gas-hdu-review.md#individual-c20-diagnostics)
from the original v1 inputs. Use `gas.images["C20_S2_NROOT"]` for a root
count or `gas.masks["O_H_S2_C20_VALID"]` for the final v1 selection.

## What the maps contain

| Stage | Numeric domain and interpretation |
| --- | --- |
| Native inputs | Average finite measurements on the original spatial `BINID` grid before applying the spatial exclusion. Preserve missing gas samples. Keep the native gas `BIN_ID` distinct. Reject shifted grids. |
| Dust | `GAS_E_BV` and `GAS_E_BV_ERR` give the colour excess and propagated uncertainty in mag. Where `BALMER` passes, use Calzetti with Rᵥ = 4.05 and a minimum Hα/Hβ of 2.86. For positive reddening, [both corrected Balmer errors](gas-hdu-review.md#corrected-flux-uncertainties) account for the shared measurements. For [detected zeroes](gas-hdu-review.md#detections-at-zero-reddening), apply the floor to paired draws and use the larger excursion from the measured flux to P16 or P84 for each Balmer line. Individual metal lines keep their quadrature errors. Where either line fails in the footprint, assume zero attenuation and retain the observed line fluxes and measurement errors. See the [resolved fallback](native-fits.md#resolved-gas-attenuation). |
| Diagnostics | Use corrected lines for the two BPT diagrams. At positive reddening, propagate [all three ratio errors](gas-hdu-review.md#bpt-ratio-uncertainties) from raw fits through the shared decrement before testing the four offsets. At detected zeroes use [paired Monte Carlo errors from the manifest](gas-hdu-review.md#exact-bpt-reconstruction). Store the raw line quality and the final `NII_BPT`, `SII_BPT`, `HII` and `HII+COMP` images. Recover model input eligibility from the signed validity flags, including failed attempts. |
| Star formation | The SFR calculation alone uses the internal `HA_SFR_INPUT`. Failed Balmer selections take the larger of the raw Hα flux and `NOISE` (default 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻²) where defined. Use `gas.view("SFR_UPPER")` to flag all finite SFR outside `HII`, including unclassified regions. |
| Geometry | Use 16.5 Mpc, the native projected pixel area and the Chabrier coefficient `5.3e-42 * (0.63 / 0.67)`. `SFR_HA` is per pixel. `SIGMA_SFR` divides by area in kpc² and applies b/a with intrinsic thickness 0.2. A missing exact inclination entry leaves the density projected. |
| Strong lines | [Seven estimates](../src/sigmango/metallicity/strong_lines.py) use the measured corrected lines independently of region. M13 and PP04 each provide N2 and O3N2. D16, PG16 and N2S2-N06 provide one each. `PG16_UPPER` selects finite log N2 ≥ −0.6. `PG16_LOG_INF` records both infinity signs. The [quality masks](quality.md#abundances-and-plasma) distinguish diagnostic intervals, eligible inputs and final validity. |
| C20 | [Six methods and their combination](curti20.md) use the corrected lines. The development recipe divides [S II] by Hα for O3S2. Compare the original Hβ definition separately. Preserve the individual solutions even where errors prevent a weighted combination. |
| Plasma | [Density, temperature and ionic abundance](plasma.md) use PyNeb and the pinned [S II] table. Apply the detection masks and check finite solutions. The filled density never enters a temperature solve. |
| Photoionisation | Fit each eligible spatial bin once per method. The [combined product](combined-models.md) keeps the signed flags at the front, the fitted parameters in shared images and separate HII and SF aperture fits in the manifest. |
| EW | [The continuum calculation](../src/sigmango/ew.py) uses the observed Hα flux, binned velocities, explicit redshift table and rest vacuum window 6557.6–6571.6 Å. It converts the window for an air axis. `CONT_HA_NPIX` counts finite samples per bin in a signed 32- or 64-bit image. `PROXY_EWHA` is the continuum EW. The optional R-band comparison produces the separate `PSEUDO_EWHA` estimator. |

Schema 0.17 applies the [final abundance cut](gas-hdu-review.md#shared-abundance-cut)
of 7.63 ≤ 12 + log₁₀(O/H) ≤ 9.23 after the following calibration
limits. This selection includes resolved C20 maps. The original
aperture, direct-method and photoionisation calculations are separate.

Since schema 0.12, [D16](gas-hdu-review.md#d16-calibration-range)
uses 7.76 through 9.24. Since 0.13, the [PG16 S calibration](gas-hdu-review.md#pg16-calibration-range)
uses 7.12 through 8.72. Use `gas.view("O_H_PG16_SCAL")` and
`gas.masks["O_H_PG16_SCAL_VALID"]` for all versions. Earlier files
retain the 7.63–9.23 cut for each method until its range changed.
Since 0.14, [N2S2-N06](gas-hdu-review.md#n2s2-n06-calibration-range)
requires finite positive corrected [N II] and both [S II] lines.
Keep the unique real root only for 7.05 < 12 + log₁₀(O/H) < 9.25.
Earlier masks also required positive finite Hα and applied no abundance
cut. From 0.15, [M13](gas-hdu-review.md#m13-calibration-ranges)
uses −1.6 < N2 < −0.2 and −1.1 < O3N2 < 1.7.
The N2 calibration loses sensitivity near −0.4. Retain
values up to the exclusive upper limit of −0.2. Earlier files and
the original aperture calibration include the index endpoints.
From 0.16, [PP04](gas-hdu-review.md#pp04-calibration-ranges) uses
−2.5 < N2 < −0.3 for the cubic fit and −1 < O3N2 < 1.9 for the
linear fit. Earlier files and the original aperture calibration
use −2.5 ≤ N2 ≤ −0.3 or O3N2 ≤ 1.9 with an extra 7.63–9.23 cut.

The [coverage check](../src/sigmango/coverage.py) requires the wavelength
to fall inside the fitted GAS range and both native flux and error images
to exist. The four red [O II] components enter only at 8900. Neither band
has [S III] λ9069. Weak lines in the covered range keep their maps.
The [earlier temperature comparison](migration.md) uses archived inputs.
The current calculation starts with native gas measurements.
[Spatial model inputs](model-inputs.md) are prepared for every eligible
bin. The manifest records both sets of spectra by count and digest.
[pyqz](pyqz.md) and [NebulaBayes](nebulabayes.md) share corrected
inputs. [JY22](jy22.md) uses raw fluxes and errors. Each model fits
the integrated apertures independently of the spatial maps. Reproduce
the [model comparisons](combined-models.md#verification) after the
gas and EW checks below.

## Verify IC3392

[The numerical check](../scripts/check_fresh.py) uses the pinned input
inventory and `P4-IC3392-20261214-v1` for archive comparisons. It runs
the frozen gas expressions through both regional selections in scratch.
It also runs the original EW driver with the regular R photometry.
In a combined build the optional R comparison first checks the new regular
magnitude map against the archived one and then uses the new map. The
standalone EW calculation uses the regular spatial bins, gas and continuum
inputs and the redshift.
Choose scratch space outside the workspace and checkout and a new report path.

```bash
python -B -m scripts.check_fresh --workspace "$SIGMANGO_WORKSPACE" \
  --build "$SIGMANGO_P5_BUILD" --scratch "$TMPDIR" --report "$TMPDIR/p5-check.json"
export SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE"
export SIGMANGO_P5_REPORT="$TMPDIR/p5-check.json"
python -B -m pytest -q tests/regression/test_fresh_products.py
```

For the saved `P525-IC3392-20261215-v1` report set
`SIGMANGO_P5_REPORT="$SIGMANGO_WORK/$SIGMANGO_P5_BUILD/report.json"`.
The local controls below use the published O3S2 definition. A second
comparison reproduces all 59 original Hβ C20 arrays per band exactly.
The [plasma checks](plasma.md#verification) cover the full numerical maps
and the historical selections separately. The archive column uses
the original Hβ denominator and the original red [O II] expression.

| Band | Gas quality / measurement images | Exact local controls | Archive comparisons with numerical differences |
| --- | --- | --- | --- |
| 7000 | 156 / 102 | 145 of 145 plus 44 of 44 plasma checks | 183 of 322 |
| 8900 | 181 / 118 | 153 of 153 plus 87 of 87 plasma checks | 220 of 384 |

The [mask comparison](quality.md#reproduce-the-inventory) checks the
146 pre-model selections in each band and the solver states. The
quality additions leave all 495 P5.20D gas images and eight EW images
unchanged.

The [combined check](combined-models.md#verification) compares 45
additional model fields and their 90 regional views per band. Of the
archive differences above, 48 in each band are model views. Their
residuals match the separate model runs. The other 526 archive
comparisons retain their P5.18 results, including the 307 numerical
differences. The maximum absolute changes depend on the field and
its units. See the individual method guides for the corresponding scales.

The `continuity.json` saved with P5.16 compared P5.15 and P5.16.
All 164 and 192 gas images and all eight EW images were unchanged.
The plasma module added
19 images at 7000 and 30 at 8900. The P5.18 `models.json` checks
the same gas and EW images against P5.16.

Each same-recipe comparison preserved finite support. All masks, BPT classifications
and continuum EW maps agreed with the archive. All 104 gas comparisons
shared with P0 reproduced their recorded differences exactly. Across the
seven regional strong-line estimates, the largest absolute difference
from archive values was 1.78 × 10⁻¹⁵ dex. The R-based EW differs by up to
2.14 × 10⁻¹⁴ Å. The control comparison widens the legacy sample count
after checking for overflow. The maxima were 23,287 and 21,054 samples
per bin. At 138 sampled positions per file the maximum sky shift was zero.

The full D16 map has 76,597 finite pixels outside the union of HII and
SF at 7000 and 76,546 at 8900. These counts describe numerical support.
Science selections can combine region, line quality and calibration masks.
