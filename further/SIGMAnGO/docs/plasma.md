# Electron density, temperature and oxygen abundance

The regular IC3392 builds in `P516-IC3392-20261214-v1` start from the
native gas BIN measurements and their uncertainties. The [gas build
instructions](calculations.md#build-one-cube) also apply here. The gas
module requires PyNeb and the original
`pyneb_sii_6716_6731_density_lookup_te8000_13000_step1000_ne20_100000_n4096.npz`
in the selected resources directory. Use the private reference copy if
the checkout lacks this file. The build checks its content digest and
reads only the 10,000 K row. It never updates the table.

## Selecting a sample

Use the [reader](../src/sigmango/io/fresh.py) on the completed build.
The numerical images retain weak inputs. The first FITS extensions
record the selections and flags. A positive detection flag alone cannot
guarantee a finite solution. Apply an explicit finite check when counting
measurements. Pixels in a common spatial bin can repeat the same fit.
The [solver bit definitions](quality.md#plasma-solver-flags) distinguish
missing inputs, numerical failures, rejected temperatures and incomplete
error propagation. Select nonnegative codes before testing a bit.

```python
import os
from pathlib import Path
import numpy as np
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
layout = Layout.from_workspace(Run("IC3392", "8900"), root)
manifest = layout.build_dir(os.environ["SIGMANGO_P5_BUILD"]) / "manifest.json"
gas = read_fresh(manifest, "gas")
ne = gas.images["NE_SII"]
ne_detected = gas.view("NE_SII")
te = gas.images["TE_NII"]
flag = gas.images["TE_NII_SOLVER_FLAG"]
missing_error_term = (flag >= 0) & ((flag & (16 | 32 | 64)) != 0)
in_k25_range = gas.masks["NII_K25_IN_RANGE"]
te_hii = gas.view("TE_NII", "HII")
te_hii_err = gas.view("TE_NII_ERR", "HII")
te_hii_uncut = gas.view("TE_NII", "HII", legacy=False)
hii_with_both_ions = np.isfinite(gas.view("O_H_NII_OII7325", "HII"))
```

The default view applies the original input and calibration selections to
the current calculation. Omitting the region applies those cuts across
the cube. With `legacy=False` only the requested region applies. The
[archive reader](migration.md) retains the original numerical recipes.

## Density

The [density calculation](../src/sigmango/metallicity/direct_method.py)
inverts the positive corrected [S II] 6716/6731 ratio, using the native
`SII6716` and `SII6730` labels. It interpolates density linearly against
the sorted ratio grid of 4,096 densities from 20 to 100,000 cm⁻³.
All temperatures and ionic abundances use `NE_SII` and its error.
`NE_SII_ALL` is a separate legacy product.

| Image or mask | Meaning |
| --- | --- |
| `NE_SII`, `NE_SII_ERR` | Density and formal error in cm⁻³ before line or region cuts. Check both for finite values. |
| `SII_DENSITY_VALID` | Both raw lines have finite flux ≥20 in native units, positive finite error and S/N ≥3. |
| `NE_SII_FLOOR` | The ratio reaches the maximum lookup ratio, about 1.43233, without reaching the explicit low-density limit. The error can be positive. |
| `NE_SII_FIXED20` | Ratio at or above the PyNeb low-density limit, about 1.45494, or a solution below 20. Assign 20 and set the formal error to zero. |
| `NE_SII_EXACT_HIDEN`, `NE_SII_EXACT_FAILED` | Attempt an exact scalar PyNeb inversion if the interpolant is missing or ≥10,000 cm⁻³. If it fails keep the interpolant, including a missing value. These flags describe the central solve. |
| `NE_SII_ALL`, `NE_SII_FILLED` | On finite binned stellar velocities keep a detected finite density or substitute 20. The flag identifies substitutions, even where a weak numerical result is available in `NE_SII`. |
| `NE_SII_ERR_FALLBACK`, `NE_SII_ERR_MISSING` | At least one perturbed endpoint used the fallback, or the ratio uncertainty itself is unavailable, respectively. A zero error in these cases gives no evidence of high precision. |

For the formal error, perturb the corrected ratio by its propagated
uncertainty. Clamp the lower ratio at 10⁻³⁰. Invert both endpoints with
the same high-density rule, replace invalid or sub-20 endpoints with
20 and take half the absolute difference. This preserves the historical
endpoint calculation even if the central solve fails. Check finite
`NE_SII` before using the error.

## Temperatures and ionic sums

Both bands support `TE_NII` in K from corrected [N II] 5755 divided by
the 6548 + 6584 sum and the numerical [S II] density. The solver retains
solutions between 1,000 and 30,000 K inclusive. `COMMON_TE` requires
detected raw Hα, Hβ and both [S II] lines plus finite density.
`NII_TE_VALID` adds the raw auroral detection and a detection of the
nebular sum. The sum has its own error in quadrature and its own
detection mask. The same rule governs the oxygen sums.

`O_H_NII_K25` stores 9.68 − 1.19 × Tₑ([N II])/10⁴ for every finite
temperature. Use `NII_K25_VALID` to restrict the calibration to the
detected subset with 8,000 ≤ Tₑ ≤ 13,000 K. The uncertainty includes
the temperature term, a 0.14 coefficient term and a 0.15 dex term.

Only 8900 covers all four red [O II] components. Neither run contains
[S III] 9069. The [coverage rules](../src/sigmango/coverage.py) omit
the measured [S III] and direct BR24 branches in both. A synthetic
9300 Å test exercises those methods. At 8900 the N II chain first
infers Tₑ([S III]) = 1.22 Tₑ([N II]) − 2,000 K and then
`TE_OIII_NII_CHAIN` = 0.80 Tₑ([S III]) + 2,000 K. Each step checks the
temperature bounds and propagates coefficient errors and scatter
(724 and 1,270 K, respectively).

The 8900 maps `O_PLUS_NII_OII7325` and `O_DPLUS_NII_OII7325` store
linear O⁺/H⁺ and O²⁺/H⁺ from the respective corrected oxygen sums
relative to Hβ. Each ion keeps its own finite support. Only their sum
enters `O_H_NII_OII7325` as 12 + log₁₀(O/H). `NII_OII7325_VALID`
combines the nitrogen gate with raw detections of the red [O II] and
[O III] doublet sums.

The original integer wavelength labels repeat two transitions in PyNeb
1.1.30. The 8900 nGIST line list fits 7318.92, 7319.99, 7329.67 and
7330.73 Å. The development recipe uses the four distinct PyNeb level
pairs `I(5,2)+I(4,2)+I(5,3)+I(4,3)`. See the
[PyNeb API](https://morisset.github.io/PyNeb_devel/api_reference/core/pynebcore/).
The FITS primary header records `OIIEXPR`. The manifest stores the
wavelengths, atomic, collision, level and Hβ recombination file hashes.
The archived integer expression remains available in the comparison.

Temperature and ion uncertainties combine finite half-differences from
one input perturbation at a time. Missing terms can leave a partial
formal error. The calculation neglects shared uncertainty from the dust
correction, common Hβ, temperature and density, and covariance from the
tied [O II] amplitudes. Inspect the original error maps and fallback
flags before using these uncertainties as statistical weights.

## Verification

Run the [IC3392 comparison](calculations.md#verify-ic3392). The
[plasma control](../scripts/check_plasma.py) reads the raw and corrected
pairs captured from the hash-checked driver. It evaluates each bitwise
distinct input row and restores the original grid. The numerical control
relaxes detection and K25 cuts and selects the red lines by their decimal
wavelengths. The separate historical control keeps the original expressions,
detection cuts and calibration interval. It compares regional values,
errors and binary flags with the corresponding views. The archive
comparison uses the historical expression for the affected oxygen maps.

For IC3392 the numerical, legacy and regional comparisons matched at every
pixel, including missing values. At 7000 the counts were 12, 22 and 10.
At 8900 they were 20, 39 and 28. The reference table and the PyNeb 1.1.30
emissivity calculation differed at six grid samples by at most
1.67 × 10⁻¹⁶ in the ratio. The computation uses the original table.

Each entry below gives **pixels (distinct spatial BINIDs)**. Regions overlap.
Numerical support includes weak inputs and extrapolations.

| Quantity or selection | 7000 | 8900 |
| --- | ---: | ---: |
| Finite [S II] density | 93,428 (3,746) | 93,219 (4,059) |
| Finite density after raw detections | 22,500 (2,722) | 22,573 (2,984) |
| Finite [N II] temperature | 38,773 (2,040) | 38,594 (2,157) |
| [N II] input gate | 459 (111) | 458 (121) |
| Gate and finite temperature | 257 (64) | 269 (67) |
| Gate, finite temperature and HII | 244 (61) | 256 (64) |
| Gate, finite temperature and SF | 257 (64) | 269 (67) |
| K25 within the calibration interval after detections | 14 (2) | 0 (0) |
| Red oxygen input gate | unavailable | 29 (4) |
| Gate and finite O⁺/H⁺ | unavailable | 23 (3) |
| Gate and finite total oxygen abundance | unavailable | 11 (1) |

The filled density adds 72,475 pixels at 7000 and 72,002 at 8900.
Among detected densities the explicit fix accounts for 11,910 and
12,537 pixels. The lookup floor accounts for a further 1,362 and
1,453. For 64 and 30 detected pixels respectively the corrected ratio
error is missing. The high-density solver succeeded on 29 pixels
in one bin at 7000. It failed on 59 pixels in two bins at 8900.
None of these central attempts passed both raw [S II] detections.

At 8900 the four-transition recipe changes the median log₁₀(O⁺/H⁺)
by −0.132 dex over 23 selected pixels. For total 12 + log₁₀(O/H)
the change is −0.10098 dex in the sole selected bin. Its 11 pixels
belong to both HII and SF. The result describes one fitted spectrum.
The numerical maps retain 29,927 finite total abundances with unchanged
support under the two recipes.

Comparing the original recipe with the separate archive preserved every
flag and finite footprint. The maximum differences were 8.25 × 10⁻¹³
cm⁻³ for density, 4.55 × 10⁻¹² cm⁻³ for its error and 3.64 × 10⁻¹² K
for [N II] temperature. The 8900 oxygen comparison retained the earlier
[archive discrepancies](migration.md), including a maximum 2.82 × 10⁻⁶ dex
difference in the error of total O/H. The archive and local calculation
therefore do not agree bit for bit. The change of transitions above is a
separate, intentional change to the development recipe.
