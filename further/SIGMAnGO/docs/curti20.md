# C20 oxygen abundances

The private [gas calculation](calculations.md) runs six diagnostics on
the corrected line maps. All six use lines available in both the 7000
and 8900 fits. Each spaxel can have a different set of solutions.
Select a region after calculating the maps.

## Definition of O3S2

The development recipe `MAUVE-C20-HA-1` uses
`log10(([O III]5007 / Hβ) / ([S II]6717,6731 / Hα))`, with the sum of
both sulphur lines. This follows [Curti et al. (2020), Section 2 and
Table 2](https://academic.oup.com/mnras/article/491/1/944/5638748).
The FITS primary records `C20RECP` and `O3S2DEN=HA6562`. The manifest
also records the coefficients, scatters, prior and branch interval.

The original [SFR+Z.py](../SFR+Z.py) divides both line groups by Hβ.
Hβ cancels in that ratio, while the original uncertainty counts both
Hβ terms. The [comparison](../scripts/check_curti20.py) reproduces that
behaviour with `o3s2_balmer="HB4861"`. The archive reader continues to
return the original values. In the fresh reader, `legacy=True` applies
the acceptance masks to the stored recipe. It does not change the recipe.

## Six inversions

Here O, N and S denote [O III] 5007, [N II] 6584 and the sum of the
[S II] doublet. All logarithms are base ten. The final column gives the
constant term added in quadrature to the propagated error in dex.

| Index | Method | Logarithm argument | Scatter |
| ---: | --- | --- | ---: |
| 0 | O3N2 | (O/Hβ) / (N/Hα) | 0.09 |
| 1 | O3S2 | (O/Hβ) / (S/Hα) | 0.11 |
| 2 | RS32 | O/Hβ + S/Hα | 0.08 |
| 3 | R3 | O/Hβ | 0.07 |
| 4 | N2 | N/Hα | 0.10 |
| 5 | S2 | S/Hα | 0.06 |

[The solver](../src/sigmango/metallicity/curti20.py) inverts each
polynomial in `x = 12 + log10(O/H) − 8.69`. The MAUVE branch rule
keeps solutions in the closed interval [−0.7, 0.3]. Imaginary parts
up to 10⁻⁸ count as real. If none pass, the closest to real may be
retained up to 10⁻⁶. Apply the interval after that test. Multiple
solutions use the nearest D16 abundance when D16 lies in [7.63, 9.23],
otherwise the nearest to 8.69. Ties follow the original solver order.
There is no clipping to a branch boundary. Identical line ratios share
a polynomial solve and retain a separate prior decision at each pixel.

Positive finite fluxes are required for each constituent line. A solution
can survive a missing line error. The leading validity flag preserves
the original error requirements. O3N2, O3S2 and RS32 require finite
errors and a nonzero slope. R3, N2 and S2 require strictly positive
finite errors. An undefined inverse derivative leaves the error missing.
The [input masks](quality.md#abundances-and-plasma) record the flux
and error requirements before inversion. O3S2 and RS32 share
`C20_O3S2_RS32_INPUT_OK` for the Hα recipe. Their root counts and
accepted solutions remain independent.

The line error propagation treats the corrected inputs as independent.
RS32 adds the linear ratios and propagates their absolute errors before
taking the log. For each method, divide the log-ratio error by the
absolute polynomial slope and include the tabulated scatter above.
Near a turning point the propagated error can be large.

## Reading the product

Run the [build commands](calculations.md#build-one-cube) or set
`SIGMANGO_P5_BUILD=P525-IC3392-20261215-v1` for the current saved products.
All C20 arrays match the earlier `P515-IC3392-20261214-v1` build.

```python
import os
from pathlib import Path
from sigmango import Layout, Run, read_fresh

root = Path(os.environ["SIGMANGO_WORKSPACE"])
build = os.environ["SIGMANGO_P5_BUILD"]
layout = Layout.from_workspace(Run("IC3392", "7000"), root)
gas = read_fresh(layout.build_dir(build) / "manifest.json", "gas")
z = gas.images["O_H_COMBINED_C20"]
z_hii = gas.view("O_H_COMBINED_C20", "HII")
dz_hii = gas.view("O_H_COMBINED_C20_ERR", "HII")
n = gas.images["COMBINED_C20_NMETHOD"]
multi_s2 = gas.images["C20_S2_NROOT"] > 1
```

| Image or pattern | Meaning |
| --- | --- |
| `C20_<method>_NROOT` | Leading signed count. −1 for an unavailable ratio, 0 for no allowed solution, positive for the number of candidate roots. |
| `O_H_<method>_C20_VALID` | Leading Boolean mask for an accepted solution, independent of HII or SF. |
| `COMBINED_C20_NMETHOD` | Leading count of contributors with a finite abundance and a positive finite error. |
| `COMBINED_C20_METHOD` | Leading index of the largest weight. −1 for none. Equal weights use the first index above. |
| `O_H_<method>_C20`, `O_H_<method>_C20_ERR` | One numerical abundance and its uncertainty. The same naming applies to COMBINED. |
| `C20_<method>_WEIGHT` | Fraction of total inverse variance, zero for a non-contributor. |
| `COMBINED_C20_FORMAL_ERR`, `COMBINED_C20_SCATTER` | Formal uncertainty and weighted RMS spread between methods in dex. |

The MAUVE combination averages the abundances in dex with weights
`1 / σ²`. The formal error is `1 / sqrt(sum(weights))`. Add it in
quadrature to the weighted RMS about that mean. With one contributor
the RMS is zero. With none, the result and both error components are
NaN. Shared lines and Balmer attenuation introduce covariance that this
preserved combination omits. The method count does not measure the
number of independent observations.

## Verification

[Run the IC3392 comparison](calculations.md#verify-ic3392) in fresh
scratch space. The verification uses two separate controls.

1. Replay the original O3S2 and combination against the frozen driver.
   Compare this recipe to the archived arrays, including the method code.
2. In a disposable copy of the pinned driver, change only the sulphur
   denominator, its input checks and error to Hα. Compare against the
   new FITS files. Check the forward polynomials, root counts, contributor
   weights and reconstructed mean and total error on the reopened images.

The report separates `controls`, `c20.legacy_controls`, `archive`,
`c20.published_vs_archive` and `c20.published_minus_legacy`. Each paired
difference uses spaxels with both estimates and counts gained and lost
solutions separately. The reported medians are spatial statistics.
The [survey catalogue](survey-catalogue.md#spectra-and-uncertainties)
infers integrated abundances from aperture spectra.

In the saved IC3392 build all 59 C20 comparisons per recipe and band
agreed exactly. The forward log-ratio residual was below 6 × 10⁻¹⁵
for all six methods. The correction preserved combined coverage and
the dominant method in both bands. O3S2 itself gained and lost some
solutions at the branch limits. Relative to the archived Hβ products
the Hβ replay differed by at most 1.25 × 10⁻¹⁴ dex in abundance and
4.04 × 10⁻¹¹ dex in uncertainty. The largest error residual occurs
in N2 near a turning point with two admissible roots.

## NGC4567 and NGC4568

The optional [pair check](../scripts/check_pair_c20.py) reads the
7000 inherited gas products, spatial binning from the SFH16 file,
the original spatial mask and the photometric segmentation in `further`.
It tests the original recipe on the corrected lines already in the
file. It does not require an nGIST rerun.

```bash
python -B -m scripts.check_pair_c20 --further .. --report "$TMPDIR/pair-c20.json"
```

Use the primary image of `NGC4567_8_photometric_segmentation_7000.fits`
only to define integrated member apertures. Keep the spatial C20 maps
and validity flags on the shared cube grid.
Labels 1 and 2 identify NGC4567 and NGC4568, 0 is mixed and NaN is
outside. The generating code and FITS cards give a 20–80% mixing
interval. The 32–68% notebook text is stale. The unsuffixed file has
a different footprint even where the WCS agrees. Check the requested
mask and the native grid before any 8900 comparison.

The integrated MZR notebook assigns spaxels. The Ke01 notebook takes
only bins wholly assigned to one member. A bin can span a member and
mixed spaxels. Keep these selections distinct when measuring each
member, the mixed region and the whole cube.
