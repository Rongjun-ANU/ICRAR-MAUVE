# Integrated measurements

**P6 inventory · 2026-12-15.** The 7000 logs use three different meanings of
a total. Stellar mass and Hα SFR sum linear maps. Strong-line abundances
use one dust correction after summing the raw lines. Model fits also
require the same pixels for every line. Even within HII or SF these
apertures can differ. The catalogue needs the selection and the order of
operations for each measurement.

| Result | Whole cube | HII and SF separately | Source for the catalogue |
| --- | --- | --- | --- |
| [Stellar photometry and mass](#stellar-photometry-and-mass) | Five summaries per fit | No | Stellar manifest and three-row IC3392 preview |
| [Hα luminosity and SFR](#halpha-luminosity-and-sfr) | Both, including substitutions | SFR in both, luminosity printed for SF only | Linear maps, no saved integrated record in P5 |
| [Strong lines](#strong-lines) | 14 legacy abundances | 14 per selection | [P6.4 totals](integrated-strong-lines.md) for IC3392. The survey calculation adds regional spectra and the separate Hα C20 recipe |
| [Density and temperature](#density-and-temperature) | No | Five legacy summary lines per selection when enabled | Method inputs and spatial flags. The legacy integrated summaries are rounded |
| [Photoionisation models](#photoionisation-models) | No | One raw six-line spectrum per selection, three fits | Gas manifest, including fit diagnostics |
| [EW and redshift](#ew-and-redshift) | Adopted redshift, velocity and coverage | No integrated EW | Redshift source, EW metadata and spatial maps |
| [Galaxy properties](#galaxy-properties) | Separate catalogue rows for physical galaxies | No | Two wiki tables and the adopted redshift list |
| [MZR notebook](#mzr-notebook) | Total and stellar S/N selections, plus segmented components | Uses all excitation classes | Three logged quantities, maps and external inputs |

The [verification record](#verification-record) distinguishes the 7000
log comparison from the two-band IC3392 checks. The [D10-1 catalogue
schema](catalogue.md) connects each displayed field to its unrounded
measurement and provenance. The [survey catalogue](survey-catalogue.md)
records which measurements were recovered from native inputs, inherited
products or printed logs.

## Sources and apertures

Paths starting with `../` below are relative to the SIGMAnGO checkout.
Use the selected product root, `../v3tk_v7.6.8_7000/` for 7000 Å and
`../v3tk_v7.6.8/` for 8900 Å. The three wrappers put their processing
logs directly under that root.

| Driver and wrapper | Processing record | Run identity |
| --- | --- | --- |
| [Mass.py](../Mass.py) and [Mass.sh](../Mass.sh) | `mass_logs/<fit>.log` | Regular `<cube>` or 7000 `<cube>_SFH16` |
| [SFR+Z.py](../SFR+Z.py) and [SFR.sh](../SFR.sh) | `sfr_logs/<cube>.log` | Regular gas fit |
| [proxy_EWHa.py](../proxy_EWHa.py) and [proxy_EWHa.sh](../proxy_EWHa.sh) | `proxy_ewha_logs/<cube>.log` | Regular continuum and gas, with regular photometry for the R comparison |

Keep the product branch, cube, fit, input keyword, CONFIG, source and
input hashes, run settings, build and mask identity. The nGIST
`LOGFILE` belongs to the upstream fit. For a logged comparison retain
the processing log digest, completion state, line number and matched
text. Exclude running and failed attempts from completed runs. A last
match alone cannot establish that three records came from the same run.

**Shared maps.** Use the [leading masks and flags](quality.md) with
the same selection for values, errors and diagnostics. Gas inputs in
`SFR+Z.py` lines 918–951 and 1096–1212 use the mean of each finite map
within nonnegative spatial `BINID`, written back only on that map's
finite members. This applies separately to fluxes and errors. The
optional spatial mask then sets excluded pixels to NaN. Record an
absent mask explicitly. The copied raw HDUs in the legacy file come
from the input file (6094–6096, 6832–6834). A replay from those HDUs
must check the binning and mask. The gas `BIN_ID` has a separate origin.

- **Total** uses each quantity's own available footprint. The
  velocity count `sum(isfinite(V_STARS2))` is a QC count.
- **SF** uses `mask_SF`, joint BPT classification 1. Within its
  classification domain the central [N II] class is HII or composite
  and the central [S II] class is HII. **HII** uses `mask_HII`, joint
  classification 2 (3566–3699). It requires `BPT_CASES`, `NII_BPT_PAIR`,
  `NII_BPT_CENTRE == 1` and `SII_BPT_STABLE == 1`. Use the stored
  [joint selections](quality.md#gas-classifications) derived from
  corrected ratios and their offsets. Independent BPT codes lose
  some selected pixels. The regions overlap and cannot be added.
- Count the selected spaxels, contributing spaxels and distinct bins
  separately. Track the effective area and each line's actual support.
  Summing a repeated bin value once per selected spaxel preserves the
  legacy area weighting. For a common fitted uncertainty σ repeated
  on n pixels, independent quadrature gives √n σ. Perfect correlation
  would give n σ. The legacy errors omit this covariance.
- Throughout, `log` means base 10 and `ln` the natural logarithm.
  `[O/H]` here means **12 + log₁₀(O/H)** in
  dex, without subtraction of a solar reference. Formats below are
  Python print formats. `.2e` has three significant digits, `.4g` has
  four and `.3f` has three decimal places. Preserve unrounded numbers
  and signed limits when available.

## Stellar photometry and mass

[Mass.py](../Mass.py) lines 1467–1760, 1783–1858. Let Σ mean
`np.nansum` on the stated support. The observed Bessell R photometry
requires at least 90% of the transmission weight, renormalises over
retained samples and requires a finite magnitude. The bin mean flux
uses those pixels with `BINID >= 0`. Each contributing pixel receives
the mean before its stellar attenuation correction.

| Log quantity and expression | Support and units | Format | Stellar manifest → preview column |
| --- | --- | --- | --- |
| Uncorrected R, `tot_mag_uncorrected = −2.5 log(Σ flux_map / F0_ref)` | All `phot_valid_mask`, including unbinned pixels. AB mag, zero point 3631 Jy | `.3f` | `magnitude_r_uncorrected` → `mag_R_obs` |
| Corrected R, `tot_mag_corrected = 22.5 − 2.5 log(Σ FLUX_R_corr)` | Finite corrected nanomaggies on valid bin members. AB mag | `.3f` | `magnitude_r` → `mag_R` |
| R luminosity, `tot_L_R = log(Σ L_Lsun)` | Corrected R light, log₁₀(Lᵣ/L☉,ᵣ) | `.3f` | `log_l_r` → `logL_R` |
| Stellar mass (R), `tot_M_R = log(Σ M_star)` | Light with fitted M/L, log₁₀(M⋆/M☉) | `.3f` | `log_mstar` → `logMstar` |
| Integrated stellar M/L_R, `integrated_ml_r = Σ M_star / Σ L_Lsun` | Two independently summed maps, linear M☉/L☉,ᵣ | `.4f` | `ml_r` → `ML_R` |

Here `m_r_corr = m_r_binned − k(0.64 µm) EBV` uses stellar Calzetti
attenuation. `L_Lsun = 10^(−0.4 (m_r_corr − distance_modulus − 4.61))`
at 16.5 Mpc and `M_star = L_Lsun × binning_MLR`. Record the selected
SFH weight interpretation. All observed logs use `light_norm_to_r`.
The [stellar guide](stellar.md) specifies the LIGHT conversion and
the regular 7000, 7000 SFH16 and regular 8900 fit pairings. SFH16 uses
its own SFH data, weights and CONFIG with the regular 7000 bins.

**Uncertainties.** None of the five scalars has an integrated error.
The STAT error of a bin mean uses the quadrature sum divided by the
number of usable error samples. The fallback is the sample standard
error, zero for a singleton. The map adds any stellar reddening term
in quadrature and uses `σ(log M⋆) = 0.4 σ(m_r_corr)`. The three IC3392
fits lack reddening errors. M/L, distance and geometry are fixed. The
logged median `LOGMSTAR_ERR` and `LOGMASS_SURFACE_DENSITY_ERR` are
map statistics (`.4e` dex or `N/A`).

**Empty or unequal support.** A legacy all-NaN sum gives zero. A log
or ratio can therefore give an infinity or NaN. The [stellar code](../src/sigmango/stellar/mass.py)
sums positive finite corrected values, returns null for missing totals
and requires identical finite mass and luminosity masks for M/L. Under
`products.stellar.metadata.integrated`, `mass_spaxels` and `mass_bins`
supply `n_spax` and `n_bin` in the [preview](stellar.md#integrated-stellar-preview).
`photometry_spaxels` and `luminosity_spaxels` remain in the manifest.
The photometry metadata retain `total_flux_uncorrected` in erg s⁻¹ cm⁻² Hz⁻¹.

## Halpha luminosity and SFR

[SFR+Z.py](../SFR+Z.py) lines 355–378, 1082–1083, 1228–1237,
2985–3057 and 7620–7624. A Balmer detection requires **both** raw
lines to have flux/error ≥ 3 and flux ≥ 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻².
The driver uses the direct comparisons, with no separate positive-error
test here. It corrects detections per pixel with the Balmer correction
[below](#raw-sums-and-one-dust-correction). It also assigns a decrement
of 2.86 to nonfinite ratios where `V_STARS2` is finite. For a failed
Balmer test it uses `maximum(20, HA6562_FLUX)` with the **raw** Hα,
preserving NaN. This defines `HA6562_FLUX_Corr` (capital C), stored
as `HA_SFR_INPUT` in SIGMAnGO.
The ordinary `HA6562_FLUX_corr` has no such substitution.

For this input F, `HA6562_LUM = 4π D² × 10⁻²⁰ F` with D = 16.5 Mpc in
cm. `SFR_map = (5.3 × 10⁻⁴² × (0.63 / 0.67)) × HA6562_LUM` uses the
Chabrier conversion. Preserve the coefficient and the substitution
policy. The all-spaxel sum includes upper-limit substitutions and
emission outside the selected star-forming regions. The HII and SF
selections both require Balmer detection and exclude substitutions.

| Log summary | Expression | Format and units |
| --- | --- | --- |
| Total Halpha luminosity map sum | `nansum(HA6562_LUM)` | `.2e` erg s⁻¹ |
| Total corrected Halpha luminosity from SF | `nansum(HA6562_LUM[mask_SF])` | `.2e` erg s⁻¹ |
| Total Halpha SFR map sum | `nansum(SFR_map)` | Linear `.2f` M☉ yr⁻¹ and its log `.2f` dex |
| Total Halpha SFR from SF or HII | `nansum(SFR_map[mask_SF])` or `nansum(SFR_map[mask_HII])` | Same two formats, each evaluated before rounding |

The HII luminosity can be derived from the matching map. It has no
separate print line. No integrated luminosity or SFR error is supplied.
A displayed linear zero can reflect rounding, empty support or a true
zero. Check support, the unrounded sum and the logged logarithm.

**Units in the legacy file matter.** Use `HALPHA_LUMINOSITY_CORR` and
`HALPHA_SFR_CORR` for the linear maps (`L_HA` and `SFR_HA` in SIGMAnGO).
`HALPHA_SFR_CORR_HII` and `HALPHA_SFR_CORR_SF` contain **surface
densities** in M☉ yr⁻¹ kpc⁻² (3634–3637, 6904–6917, 6968–6976).
Apply each region to the shared rate map. Only densities use the pixel
area and `b/a = sqrt(0.96 cos² i + 0.04)`. Both drivers log the
inclination, cosine and factor (last two `.3f`), or a disabled/missing
fallback of 1. The shared pair has no inclination entry.

QC counts at 7596–7618 include finite stellar velocities, Hα failures,
Hα detections with Hβ failures and the four detected/failed combinations
of each of [N II] or [S II] with [O III] after Balmer detection. **Both**
sets of four use `mask_N2_unclassified1`. Keep these integer counts
separate from aperture sizes. `UPPER`, `SUBSTITUTED`, unclassified
pixels and signed BPT non-detections have [distinct definitions](quality.md#gas-classifications).

## Strong lines

### Raw sums and one dust correction

The three spectra in [SFR+Z.py](../SFR+Z.py) use the following suffixes.
Each has its own six line sums and errors. The log prints the final
abundances and two Combined-C20 diagnostics per aperture.

| Aperture | Raw expression for each line X | Scalar suffix | Driver lines |
| --- | --- | --- | --- |
| SF | `nansum(where(mask_SF, X_FLUX, nan))` | `_SF_total` | 5363–5437, 5489–5660 |
| HII | `nansum(where(mask_HII, X_FLUX, nan))` | `_HII_total` | 5443–5487, 5662–5843 |
| Total | `nansum(X_FLUX)` | `_total` | 5846–6088 |

Use `HB4861` (B), `OIII5006` (O), `HA6562` (A), `NII6583` (N),
`SII6716` and `SII6730` (sum S), in 10⁻²⁰ erg s⁻¹ cm⁻². Record raw
and corrected fluxes and their uncertainties in the same units.
`integrated_flux_error` takes `sqrt(nansum(X_FLUX_ERR²))` on the same
region, independently of finite flux support. There is no common
six-line detection cut. Each empty sum, including one with no usable
errors, can return zero. Preserve per-line flux and error counts.

With positive finite A and B, the driver computes the following scalars
(1240–1253, 1382–1427, 1494–1504). The current law is Calzetti with
Rᵥ = 4.05. Record the actual law and k values for other runs. The
decrement is dimensionless and E and its error are in mag.

```text
BD = max(A/B, 2.86)
E = 2.5 log₁₀(BD/2.86) / (kB − kA)
σE = abs(2.5 / ((kB − kA) ln 10)) × hypot(σA/A, σB/B)
cX = 10^(0.4 kX E)
Xcorr = cX X
σXcorr = hypot(cX σX, 0.4 ln(10) abs(kX Xcorr) σE)
```

The error uses the measured Balmer fluxes even at the decrement floor.
It requires finite nonnegative Balmer errors and treats flux and
reddening terms as independent. The model omits covariance from the
common correction and from each Balmer line's contribution to E.
Invalid Balmer sums leave the corrected spectrum missing. The **total**
branch overwrites `X_FLUX_ERR_total` with its corrected value or NaN
(5888–5926). Capture raw errors before this assignment. SF and HII
retain separate `X_FLUX_ERR_corr_…` variables. None of these line sums,
errors or strong-line decrements is printed in the final block.

### The 14 abundances in each spectrum

Lines 7626–7672 print `O_H_<method><suffix>` using the scalar's default
string representation, with no fixed number of decimals and no printed
abundance errors. Replace hyphens by underscores and use uppercase
`COMBINED_C20`. The total log label has no region after the method.
Below, A, B, N, O and S denote **corrected sums**. Write
`n = log(N/A)` and `o = log((O/B)/(N/A))`.

| Log method | Abundance or inversion | Acceptance and uncertainty |
| --- | --- | --- |
| D16 | `y = log(N/S) + 0.264 n`, then `8.77 + y + 0.45 (y + 0.3)⁵` | Direct scalar evaluation, no integrated error |
| PG16 | `a1 + a2 r + a3 t + (a4 + a5 r + a6 t) s` | Branch below, no integrated error |
| N2S2-N06 | `8.69 + x` for the first real root of `0.17963 x³ + 0.58181 x² + 0.74100 x − 0.25214 = log(N/S)` | N and both sulphur components finite and positive. No root restriction or integrated error |
| O3N2-M13 | `8.533 − 0.214 o` | −1.1 ≤ o ≤ 1.7, no integrated error |
| N2-M13 | `8.743 + 0.462 n` | −1.6 ≤ n ≤ −0.2, no integrated error |
| O3N2-PP04 | `8.73 − 0.32 o` | o ≤ 1.9, no integrated error |
| N2-PP04 | `9.37 + 2.03 n + 1.26 n² + 0.32 n³` | −2.5 ≤ n ≤ −0.3, no integrated error |
| O3N2-C20 | Index 0, invert `o` | Add 0.09 dex in quadrature |
| O3S2-C20 | Index 1, invert `log((O/B)/(S/B))` in the original driver | Add 0.11 dex. The development recipe uses S/A |
| RS32-C20 | Index 2, invert `log(O/B + S/A)` | Add 0.08 dex |
| R3-C20 | Index 3, invert `log(O/B)` | Add 0.07 dex |
| N2-C20 | Index 4, invert `n` | Add 0.10 dex |
| S2-C20 | Index 5, invert `log(S/A)` | Add 0.06 dex |
| Combined-C20 | Inverse-variance mean of supported C20 abundances in dex | Formal error and weighted RMS combined in quadrature |

**PG16.** Set `r = log((1.33 O/B)/(S/B))`, `t = log(1.34 N/B)` and
`s = log(S/B)`. Coefficients at 2134–2147 are
`(8.424, 0.030, 0.751, −0.349, 0.182, 0.508)` for t ≥ −0.6 and
`(8.072, 0.789, 0.726, 1.069, −0.170, 0.022)` otherwise. Record
invalid ratios separately. D16 and PG16 can propagate nonfinite
arithmetic. The first seven scalar pathways omit the spatial abundance
cut of 7.63–9.23. M13 and PP04 require finite in-range diagnostics,
returning NaN outside the stated intervals.

**C20.** Lines 1445–1491, 1517–1574 and 2305–2868 solve each
[polynomial](../src/sigmango/metallicity/curti20.py) on a 1 × 1 input
in `x = abundance − 8.69`. Keep real roots within [−0.7, 0.3] using
the [root tolerances](curti20.md#six-inversions). Choose the root
nearest the **finite integrated D16** value, falling back to 8.69.
The development spatial solver restricts its prior to [7.63, 9.23].
Keep this distinction when comparing recipes. The final C20 scalar
passes through `apply_metallicity_range`.

Each method needs positive finite input fluxes and finite errors.
R3, N2 and S2 also require positive errors. Propagate independent
fractional errors through log ratios, adding doublet errors in
quadrature. RS32 propagates the linear sum before taking the logarithm.
The original O3S2 error counts Hβ twice even though it cancels in
the ratio. Identify the [Hα recipe](curti20.md#definition-of-o3s2)
`MAUVE-C20-HA-1` separately, including in the combined result. Divide
the index error by the absolute polynomial slope before adding scatter.
A zero slope excludes the first three solutions. The last three can
retain an abundance with no usable error. Missing roots give NaN.

For finite values with finite positive errors, `w = 1/σ²`,
`Z = Σ(w Zᵢ)/Σw` and `σ²(Z) = 1/Σw + Σ(w (Zᵢ − Z)²)/Σw`.
The scatter term is zero for one contributor. Shared lines correlate
the estimates. Preserve each unprinted `_ERR`, the contributing methods
and weights. The combined line appends `_NMETHODS` (0–6) and the label
for `_METHOD`, the first largest weight in index order. No contributor
gives NaN for Z and error, count 0 and index −1 (`none`). The earlier
median, range (`.3f`) and dominant-method counts at 2961–2962 describe
the spatial map.

## Density and temperature

[SFR+Z.py](../SFR+Z.py) lines 1634–1659, 4418–4485, 4562–4586 and
4880–5357 define `TE_INTEGRATED_SF` and `TE_INTEGRATED_HII`. Each
enabled summary has an integer `n_pix` **before** the integrated solve.
A positive count can still give `nan`. A finite uncertainty prints
after `+/-` at the value's precision. Missing errors are omitted.

Start with one named region. A detection here requires finite raw
flux and error, error > 0, flux/error ≥ 3 and flux ≥ 20. Group tests
use the sum of fluxes and quadrature of available finite errors. Let
C be the region intersected with detections of both Balmer lines and
both [S II] components and a finite measured spatial `NE_SII`. Exclude
density fills. Let N add detections of `NII5754` and the
`NII6548 + NII6583` sum. Let O add detections of the four-line red
[O II] sum and `OIII4958 + OIII5006` to N.

| Legacy log field | Aperture and calculation | Unit and format |
| --- | --- | --- |
| `NE_SII` | C. Invert the **raw** summed 6716/6730 ratio at 10,000 K. Include `fixed20` and `exact_high_density` | cm⁻³, `.2f`, integer flags |
| `Te(NII)` (`TE_NII`) | N. Solve corrected 5754/(6548 + 6583) at the density recomputed on N | K, `.1f` |
| `O_H_BR24_DIRECT` | O plus detected `SIII6312` and `SIII9068`. Measure Tₛ from corrected 6312/(3.5 × 9068), then infer Tₒ | dex, `.4f` |
| `O_H_NII_OII7325` | O. Infer Tₛ = 1.22 Tₙ − 2000 K, then Tₒ | dex, `.4f` |
| `O_H_NII_K25` | N. For the **integrated** Tₙ in [8000, 13000] K use `9.68 − 1.19 t`, t = Tₙ/10⁴ K | dex, `.4f` |

`sum_raw_line` intersects each selection with finite flux and sums the
errors there. No selected flux yields two NaNs. An all-missing error
array on retained flux can still give zero. Each method recomputes its
own density, and each temperature or abundance pathway recomputes
Balmer E and corrected sums on its footprint. The raw density ratio
differs from the corrected spatial density ratio. The pixel counts
above the integrated block describe finite maps, including the spatial
K25 cut, and cannot replace these apertures.

- **Density** uses the sulphur lookup. A ratio at or above the
  low-density limit or a returned density below 20 sets `fixed20=1`
  and gives 20 ± 0 cm⁻³. Lookup saturation alone can also return 20.
  `exact_high_density` marks an attempted exact solve for a missing
  interpolant or density ≥ 10⁴ cm⁻³. The error is half the absolute
  difference at the two perturbed ratios, flooring or replacing
  unusable endpoints at 20. Two replacements can give zero error.
- **Temperatures and ions** use the PyNeb helpers at 1882–2084.
  Central temperatures must lie in [1000, 30000] K. Combine available
  half-differences from separate ±1σ ratio and density perturbations
  in quadrature, adding temperature perturbations for the ions.
  For both oxygen chains `Tₒ = 0.80 Tₛ + 2000 K`. Propagate the
  coefficient terms and 724 K and 1270 K dispersions at the respective
  N→S and S→O steps. The K25 error is
  `sqrt((1.19 σt)² + (0.14 t)² + 0.15²)`.
- **Oxygen** uses 100 times the corrected sums relative to Hβ for
  `OII7318 + OII7319 + OII7329 + OII7330` at Tₙ and the [O III] pair
  at Tₒ. Add the two ionic abundances relative to hydrogen in linear
  units to obtain q. Report `12 + log(q)` and
  `hypot(σ₊, σ₊₊)/(q ln 10)`. The original integer PyNeb labels repeat
  two transitions. Record the [four-transition recipe](plasma.md)
  separately.
- **Wavelength limits** follow the [actual line coverage](../src/sigmango/coverage.py).
  Omit the red [O II] chain at 7000 and the direct [S III] 9069
  branch at both 7000 and 8900. The historical 7000 logs print
  placeholders for both. Keep unsupported input distinct from an
  empty selected region, a failed solver or a K25 range rejection.

## Photoionisation models

For each of HII and SF, [SFR+Z.py](../SFR+Z.py) lines 3874–3936 and
4185–4412 call [integrate_line_maps](../model_grid_diagnostics.py)
(1573–1613) and fit a new spectrum. The [current implementation](../src/sigmango/models/gas.py)
uses the same pixel weighting. Intersect the region with
`MODEL_RAW_INPUT_OK`, requiring positive finite **raw fluxes and errors
for all six lines** and no further S/N cut. Sum flux and add errors
in quadrature on this common footprint. The spatial corrected-input
selection is a different test.

The [gas manifest](combined-models.md#integrated-spectra) stores
`products.gas.metadata.integrated[region]`. Read `raw` and `corrected`
as two rows each (flux, error) in `model_inputs.lines` order B, O, A,
N, SII6716, SII6730, with `model_inputs.flux_unit` as above. The
regional heading prints `pixels` and unique `bins` as integers and
`ebv` ± `ebv_error` in mag (`.5f`). The original `balmer_decrement`
can be reconstructed from the raw sums and floor. The heading omits
it and both spectra.

Each present `models[method]` contains `results`, `failure` and
`recovery_reason`. The following rows expand to **45 result fields**
per aperture (9 + 19 + 17). Suffixes apply to each listed base field.
The [original adapter](../model_grid_diagnostics.py) declares the field
sets at 64–116 and the empty records at 839–883. Keep the recipe,
package and grid identities, input type and integrated warnings from
the parent metadata.

| Method and result keys | Meaning | Log precision |
| --- | --- | --- |
| pyqz · `o_h`, `log_q`, `log_u` and each `_err` | Gas abundance, log q in cm s⁻¹ and log U = log q − 10.47712125472. The last two share the same contour error | `.5f` dex |
| pyqz · `rs_offgrid`, `flag`, `valid` | Off-grid draw percentage, signed package code, finite abundance and log q with both errors | `.2f` %, two integers. Also print the method string |
| nebulabayes · `o_h`, `log_u`, `log_pk` and each `_mode`, `_ci68_low`, `_ci68_high` | Marginal means, sampled modes and outward-rounded equal-tailed 68% limits. U is dimensionless, P/k in K cm⁻³ | `.5f` dex, signed infinities for open bounds |
| nebulabayes · `o_h_reliable`, `log_u_reliable`, `log_pk_reliable`, `flag`, `valid` | Per-parameter finite mean and bounds with mode away from edges, diagnostic bits and overall finite means and modes | Integers |
| nebulabayes · `chi2_red`, `n_localmax` | Reduced χ² at the combination of marginal modes using observational errors, maximum peak count among the marginals | `.4g` dimensionless, integer count |
| jy22 · `o_h`, `o_h_pre`, `log_u` and each `_16`, `_84` | Marginal means and equal-tailed percentiles. Subtract 0.22 dex from pre-depletion abundance and both endpoints to get gas values | `.5f` dex |
| jy22 · `chi2_min`, `resid_n2`, `resid_s2`, `resid_r3`, `resid_norm` | Minimum grid χ², observed minus model log ratios at that point and their Euclidean norm | `.4g` dimensionless, residuals and norm `.4f` dex |
| jy22 · `fit_ok`, `flag`, `valid` | Finite solution passing χ² ≤ 25, diagnostic bits and numerical validity | Integers |

- [pyqz](pyqz.md#integrated-calculation) uses corrected N/S and O/S,
  with a shared sulphur draw. Each aperture resets seed 20260823 for
  800 draws. Report the mean of the 0.61 peak-density contour vertices
  and maximum axis displacements. Preserve `native-global-KDE` or
  `adaptive-local-KDE recovery` and the reason for a replay on the
  local mesh. The [signed 32-bit code](pyqz.md#interpreting-the-flags)
  concatenates digits. Code 8 means off-grid centre. Digits 1 and 3
  can occur for a valid single diagnostic with zero scatter between
  diagnostics. Digits 2 and 4 flag deviations beyond twice the contour
  error for log q and abundance respectively. A leading 9 indicates
  multiple contour paths.
- [NebulaBayes](nebulabayes.md#fit-and-units) normalises the corrected
  spectrum to Hβ, uses the HII grid, uniform prior, 0.10 grid error
  and no internal dust correction. Both corrected-input APIs omit
  covariance induced by the common attenuation. The Hβ normalisation
  also neglects the shared denominator. Bits 1, 2, 4 denote edges in
  abundance, log U, log P/k, 8 any open interval and 16 an exception.
- [JY22](jy22.md#raw-line-ratios-and-errors) uses raw
  `ratios = log₁₀(N/A, S/A, O/B)` and `covariance = J diag(σ²) Jᵀ`
  in dex², where J is the log-ratio Jacobian. These unprinted arrays
  retain the N2–S2 covariance from Hα. There is no inflation of the
  input errors. The Peng grid uses weights proportional to
  `exp(−(χ² − χ²min)/2)`. Bits 1, 2, 4, 8, 16 and 32 denote abundance
  edge, log U edge, invalid posterior, invalid covariance, exception
  and empirical χ² failure respectively.

**Missing states.** The legacy heading reports zero valid pixels when
the corrected spectrum is unavailable, even if the raw spectrum can
support JY22. Empty legacy records start with NaNs, flag −99, zero
validity and zero reliability or fit checks where applicable. The
missing peak count is −99. A native-method label alone does not prove
that a fit ran. Check exceptions before interpreting codes. In P5,
`status` is `empty`, `invalid raw`, `invalid corrected` or `ready`.
An empty region has zero counts and no method entries. Invalid corrected
input can retain a raw fit. JSON uses null for missing floating values
and strings `"-inf"` and `"+inf"` for open limits. Test validity against
1 explicitly before using signed flags.

## EW and redshift

[proxy_EWHa.py](../proxy_EWHa.py) lines 611–663, 777–803, 1030–1061
and 1301–1325 produce spatial EW and coverage diagnostics. **There is
no integrated EW or EW error.** The fitted-continuum and optional
R-band estimates have different denominators. A mean or sum of their
pixel values has no legacy integrated counterpart.

| Record | Source and format |
| --- | --- |
| Adopted z and systemic velocity | `lookup_redshift` prints the float z. Velocity = `c ((1+z)²−1)/((1+z)²+1)` with c = 299792.458 km s⁻¹, `.3f` km s⁻¹. No errors |
| Bin redshift range | Add the finite local Hα velocity to the systemic velocity and invert the velocity relation. Otherwise retain systemic z. Print minimum and maximum over valid bin members, `.6f` |
| Window | Vacuum rest 6557.6–6571.6 Å, corresponding air window, air reference and width, selected rest limits and extrema after multiplying by 1+z, `.3f` Å. AWAV uses air |
| Counts | Integers for finite Hα velocity pixels, distinct valid-z bins (including any fallback), continuum planes in the global window, pixels with positive continuum sample count and finite proxy and pseudo EW counts |

The [input resolver](../src/sigmango/io/inputs.py) checks `new_redshifts`
against its `.txt` alias. The [EW calculation](../src/sigmango/ew.py)
records the source IDs, redshift, systemic velocity, fallback count and
window metadata. An explicit cube entry takes priority. Without one,
`NGC4567_8` uses the arithmetic mean of its two member redshifts.
Keep this value separate from both member z values, the wiki velocity
and the nGIST CONFIG redshift used for template preparation.

## Galaxy properties

[check_stellar.py](../scripts/check_stellar.py) lines 28–84 and
259–268 read `../mauve_master_wiki.fits`,
`../mauve_master_wiki_newclass.fits` and [new_redshifts](../new_redshifts).
Index by uppercase galaxy ID with spaces removed. Reject blank or
duplicate IDs and unequal ID sets. Compare the six common numeric
fields by name, accepting a mask on both sides. Keep conflicts visible.
The preview takes the common values and `class` from the updated table.

| Named source | Storage and use |
| --- | --- |
| `Galaxy` | Both FITS tables, 7A. Preview `galaxy` plus a separate stellar `run` string |
| `logMstar`, `logSFR` | FITS E, float32. The MZR notebook treats these as log₁₀ mass in M☉ and log₁₀ SFR in M☉ yr⁻¹ |
| `logMHI`, `logMH2` | D and E respectively. Used as base-10 atomic and molecular gas masses in the mass-to-gas notebook |
| `DMS`, `vel` | E and I (int16). Preserve the supplied offset and velocity. The updated velocity column reserves −32768 as null |
| `class` | Updated table only, D (float64). Notebook labels 1 pre-peak, 2 close-to-peak, 3 post-peak |
| `new_redshifts` | Galaxy and signed dimensionless z, six decimals in the current text. Parse as float64, require finite z > −1. Negative z is allowed |

Neither FITS table declares column units or provides measurement
uncertainties. Retain `wiki_` on all seven numeric wiki fields. Confirm
the source units, mass conventions, DMS definition, velocity frame and
classification criteria before scientific use. The stellar preview
`IC3392_stellar.dat` is ECSV. It retains the source numeric types,
float64 derived values and int64 counts. Its metadata point to the
report with the catalogue hashes. Preserve those identities in the
survey table. Keep missing SIGMAnGO measurements missing even when the
wiki column is populated.

## MZR notebook

Cell numbers in `../20261208_initial_check_integrated_MZR.ipynb`
start at 1 and include Markdown. The [P0 reader trace](../scripts/consumer_trace.py)
identifies three fields across two reader functions. Run selection,
the log match policy and the map fallback all affect the result.

| Cells | Input and selection |
| --- | --- |
| 2–3, 6 | Start with unique `Galaxy`, `logMstar` and `class` from HDU 1 of the updated wiki. `read_logged_abundance` takes the **last** `[O/H] O3N2-M13: Total metallicity in total region:` in the regular 7000 SFR log. Retain filename and one-based line. Missing log, absent line, unreadable or nonfinite values get separate statuses. A valid MZR point needs OK and finite wiki mass. Display mass to three decimals and abundance to four |
| 5–6 | Replace the shared cube with the [two segmented abundances](#ngc4567-and-ngc4568). Retain the two individual wiki masses |
| 8, 10–13 | The initial MZR uses the valid rows. SFMS uses finite wiki mass and `logSFR` even if abundance is missing. FMR also requires OK. Fit the SFMS to class 1 and split residuals at log mass 10.5 |
| 20–23 | Keep the valid MZR sample and abundances. `read_logged_total` takes the **last** regular `Total stellar mass (R)` and the **log10 scale** of `Total Halpha SFR map sum (detections + upper-limit substitutions)`. Missing or nonfinite totals stop the comparison. The inputs have 0.001 and 0.01 dex display steps. Reading the rounded linear rate and logging it again loses precision |
| 24–27 | Restart from all catalogue IDs. Intersect finite `SNR_POSTFIT > 25` from the aligned **7000 SFH16** `_sfh_maps.fits` with each member mask where needed. Use regular gas and all excitation classes. Recompute the four-line abundance only. Mass and SFR return to the wiki values |

Cell 25 reads `<cube>_SFH16/<cube>_SFH16_sfh_maps.fits` and
`<cube>/<cube>_gas_bin_maps_further.fits` under the 7000 product root.
Each of the four line maps must match the S/N map in shape and agree
within 0.05 arcsec at the four corners and centre.

The strict sample counts `snr_spaxels` before any line test. Sum the
four raw `_FLUX` HDUs separately in float64 with `nansum`. Cell 5
requires **all four** sums to be finite and positive. Use the same
floored BD, Calzetti E, corrected O3N2 and inclusive M13 range as above.
Cell 25 retains `balmer_decrement`, `ebv_gas`, `o3n2`,
`oxygen_abundance`, `total_region_oxygen_abundance` and the selected
minus total difference in dex. Display four decimals and integer counts.
Distinguish no S/N-selected pixels, invalid flux sums and an out-of-range
index. The strict MZR requires OK and finite mass. Its FMR also requires
finite SFR. Neither selection propagates measurement errors.

The fitted MZR is `a + b t exp(−t)` with t = log mass − 11.5.
The pre-peak SFMS is linear in log mass − 10. The FMR prediction is
`8.246 + 0.10 (log mass − 8) + 0.020 log SFR`. Residuals subtract
predictions from observations. These are unweighted analysis products.
Recompute fits from the matching inputs for each comparison.

### NGC4567 and NGC4568

Use one cube ID `NGC4567_8`, two galaxy IDs and a distinct whole-cube
aperture. Apply the member labels only to integrated measurements.
Leave all maps and quality images shared and unchanged.
The [7000 segmentation](curti20.md#ngc4567-and-ngc4568)
is the primary image of `../NGC4567_8_photometric_segmentation_7000.fits`.
Its 20–80% convention assigns 1 to NGC4567, 2 to NGC4568, 0 to mixed
pixels and NaN outside. Keep mixed and unassigned support separate.
The notebook tests equal shapes and celestial agreement at four corners
and the centre to 0.05 arcsec. Preserve the file hash, HDU and grid.
The unsuffixed segmentation, the Ke01 whole-bin rule and a future
8900 grid require separate checks.

1. **Abundance.** Cell 5 verifies the full raw four-line calculation
   against the shared log within 10⁻⁶ dex, then reruns it on each
   label. Cell 25 also intersects the strict stellar S/N mask.
   Recompute nonlinear measurements from each summed spectrum.
2. **SFR.** Cell 21 sums `HALPHA_SFR_CORR` on each label. Check
   `log(nansum(full map))` against the cube log within 0.005 dex.
   Component totals exclude the mixed contribution.
3. **Mass.** Sum `10^LOGMSTAR` over finite pixels in the regular
   `_spatial_binning_maps_further.fits` if present. Check the full
   map against the logged mass within 0.0005 dex. Otherwise estimate
   each mass as `10^logged_regular_mass × Σmember M_SFH16 / Σfull M_SFH16`.
   The denominator includes the whole aligned map. Keep the estimate,
   its two input identities and the actual SFH16 measurement distinct.
   Cell 21 requires positive component mass and SFR, takes their logs
   and displays the component results to four decimals.

### Comparison data and other readers

- Cells 8 and 10 use finite triplets from `Sanchez2017TableB1.csv`
  columns 2, 4 and 6 (log stellar mass, log SFR and O3N2-M13 in dex).
  Cells 14–19 select 16 spectra in `MAUVE_external_integrated_O3N2_lines.dat`
  by table bibcode, galaxy and reddening status. Keep the spectrum ID,
  aperture, source units and published precision. Eleven Boselli
  drift scans use observed Hα-normalised ratios. NGC4189 uses the
  dereddened Gavazzi ratios as published. The two Moustakas & Kennicutt
  drift scans and two Moustakas radial strips use foreground-corrected
  fluxes in 10⁻¹⁵ erg s⁻¹ cm⁻². The latter pairs cover NGC4321/4569
  and NGC4450/4579 respectively. Use the four positive finite published
  values `Hbeta4861`, `OIII5007`, `Halpha6563`, `NII6584`.
  Keep the published decrement, applied E (missing for Gavazzi), O3N2,
  M13 abundance and MAUVE minus literature difference. Apply one
  Balmer correction where needed. The four-decimal comparison ignores
  the tabulated errors. External spectra have their own apertures.
- The three `20260518_check_SFH_mass_*` notebooks (IC3392, NGC4383,
  NGC4419), cells 18 and 26, take the first regex match for all five
  mass summaries, weight convention, the two median errors and the
  inclination message. Absent matches become NaN. They compare
  historical fits by subtracting the same-bin result from the test fit.
- `20260525_initial_further_check.ipynb` and
  `20260529_initial_further_check_fake.ipynb`, cell 30, use the
  original wiki and first total O3N2-M13 match in top-level `sfr_logs`.
  Failure returns None. The four July 13–17 NGC4254 spiral notebooks
  check the last enabled b/a against the computed factor to 0.0005.
- `20260812_initial_check_rMZR_binned_by_mass_to_gas.ipynb`, cell 5,
  adds component wiki masses in linear units for a derived pair entry,
  with gas mass `1.36 MHI + MH2` and baryonic mass `Mstar + Mgas`.
  Its mass ratios have catalogue provenance, independent of the MUSE
  segmentation.
- `20260824_QC_IC3392_updated_model_grid_rerun.ipynb`, cell 32,
  takes the **first** nine-line model block. It reads validity and
  flags for all methods, the three reliability codes, JY22 fit status
  and minimum χ² (redisplayed `.3g`). The same day's
  `check_IC3392_new_metallicity_diagnostics` notebook, cell 22,
  displays selected log lines. The historical
  `.planning/integrated_pyqz_diagnosis_20260829/audit_all_integrated_centres.py`
  uses the last regional pyqz flag and validity and infers support from
  finite regional corrected Hβ. These historical readers have different
  paths and match policies from the current MZR reader.

## Verification record

**Snapshot on 2026-12-15.** Four sources matched both the adjacent
originals and the frozen `20261214-v1` copies byte for byte. Their
SHA-256 prefixes are `a5af64378ba5` for `Mass.py`, `36151a053bd0` for
`SFR+Z.py`, `7dff6ade5643` for `proxy_EWHa.py` and `1d5251db798d` for
`model_grid_diagnostics.py`. The historical logs record the JY22
grid hash but lack hashes of the driver scripts.
The MZR notebook hash starts with `92f7c25528c9` and the 7000 pair
segmentation file with `0949c4ea9c8f`. These checks used existing
files without writing products or executing the drivers end to end.

| Local check | Evidence and limits |
| --- | --- |
| Processing logs | 39 regular 7000 cubes, each with regular and SFH16 mass logs, one gas log and one EW log. All 156 ended with the completion message. Each MZR field matched once per regular cube. The local 8900 branch had no processing logs for this comparison |
| Stellar | All 39 SFH16 map sums matched their own log mass at three decimals. The adjacent regular mass maps were absent. Three IC3392 manifests and the named galaxy inputs reproduced all 17 preview columns for each fit. Both 7000 fits reproduced their five printed scalars |
| Hα | All 78 logged luminosities and 117 linear/log rate pairs matched the legacy maps at the displayed precision. The finite regional rate-density and corrected Hβ footprints agreed for these 78 regional selections |
| Strong lines | The replay and logs classified the same 1,565 entries as finite and 73 as NaN across 1,638 entries. Of the finite results, 19 differed by at most 1.78 × 10⁻¹⁵ dex. All 117 contributor counts and dominant labels agreed |
| Common model input | All 78 pixel and unique-bin counts matched. Requiring the six raw pairs reduced 15 HII and 16 SF footprints relative to finite regional corrected Hβ |
| Plasma | All 390 logged pixel counts agreed with the reconstructed apertures. Of 78 regions, all had finite density (six `fixed20`, none `exact_high_density`), 57 finite Tₙ and 28 finite K25. Nine had no pixels passing the [N II] cuts and 12 had selected pixels but no finite Tₙ. Both oxygen-chain placeholders had zero pixels throughout |
| Legacy model log | Of 78 regions, 72 needed pyqz recovery, two had valid native results and four had code 8. NebulaBayes reported 25 open lower pressure limits. All 78 JY22 fits had finite estimates and failed the empirical fit check (76 flag 32, two flag 34) |
| Galaxy inputs | Both wiki tables had 40 unique IDs, identical common data by ID and only two positions in common. All 40 adopted redshifts matched by ID, including four negative ones. All 39 EW logs and primary headers agreed with the adopted value or member mean. The pair's SFH16 CONFIG has less precision than the EW mean |
| Notebook | All 39 whole-cube O3N2-M13 results matched the processing logs within 1.78 × 10⁻¹⁵ dex. An independent check matched the saved strict counts, O3N2 and both displayed abundances for all 40 galaxies. The saved cell 21 pair normalisation differs from the live regular log by 0.006 dex. Both estimated component masses shift together. The saved logged-input MZR and SFMS fits also differ beyond the effect of this one change |

The 73 missing abundances occur in seven combinations of method and
aperture. Total has 22 S2-C20, 13 N2-C20, 12 N2-PP04 and eight N2-M13
missing values. SF has nine S2-C20 and two N2-C20. HII has seven
S2-C20. These counts locate missing results. The printed `nan` alone
cannot distinguish a rejected index from absent inputs or a failed
inversion.

**What was replayed.** The legacy strong-line check used the six raw
flux and error HDUs of each `_gas_bin_maps_further.fits`, inherited
7000 spatial `BINID` from the SFH16 mass file, row-major
`MASKFILE[MASK] == 0` and finite regional `HB4861_FLUX_CORR` as a
proxy for each historical region. It evaluated only the original
bin-mean helper, Calzetti law, error and calibration functions, scalar
blocks and their summary prints in memory. This checks the original
Hβ recipe against the logs. It does not independently validate each
BPT selection. The plasma check used the same binning and regional
proxy, the raw detection tests and finite measured `NE_SII`. The
7000 files lack the red [O II] and [S III] 9069 inputs. The check
compared counts and read the existing fit results without rerunning
PyNeb. The notebook comparison sums the four copied raw maps directly,
as its cell 5 does.

**Saved IC3392 checks.** Rechecked the three files in
`P5B-IC3392-20261214-v1` and five in `P525-IC3392-20261215-v1` against
their `SHA256SUMS`, then checked the five manifest digests against
the stellar report and gas summary. Use P5B only for the stellar rows
and P5.25 for regular gas and EW. The four model records each contain
the 45 named results. Both 7000 records reproduced their full model
log blocks at print precision. The 8900 check used the saved records.
All four required pyqz recovery, have NebulaBayes flag 12 with an
open lower pressure bound and have JY22 flag 32 with `valid=1` and
`fit_ok=0`. The [combined checks](combined-models.md#ic3392-results)
retain their diagnostics. The narrow JY22 intervals and formal
independent-pixel errors require particular care.

**Catalogue checks.** The [D10-1 display](catalogue.md) identifies the
galaxy, cube and three selected runs. The [detail tables](catalogue-tables.md)
retain the spectra, coverage, errors, limits and method states. The
IC3392 readback reproduced all 180 model fields and the corrections
of all four saved spectra. The [P6.4 comparison](integrated-strong-lines.md#verification)
reproduced both IC3392 totals and checked the 39 archived 7000 Å totals.
The [P6 survey checks](survey-catalogue.md#verification) cover the common
model input, aperture tests, the pair, the named join and the temporary
MZR comparison at full and displayed precision. The proxy split remains
an estimate. Wiki definitions, 8900 pair validation and a measured
covariance treatment for repeated bins remain open.

### Repeat the log census

Run this read-only check from SIGMAnGO in the ICRAR environment.
It checks the observed log layout with all three models and PyNeb
enabled. A change of format or enabled methods calls for review.
The digest covers sorted relative names and each file's SHA-256.
The snapshot digest starts with `1f5e9b6366d6`. The census reads
log text only. The map and manifest comparisons above are separate.

```bash
python -B - <<'PY'
from collections import Counter
from hashlib import sha256
from pathlib import Path
import math
import re

root = Path("../v3tk_v7.6.8_7000")
def records(kind):
    return {p.stem: p for p in (root / (kind + "_logs")).glob("*.log")
            if not p.name.endswith((".running.log", ".failed.log"))}

mass, gas, ew = map(records, ("mass", "sfr", "proxy_ewha"))
assert gas and gas.keys() == ew.keys()
assert mass.keys() == set(gas) | {g + "_SFH16" for g in gas}
paths = sorted([*mass.values(), *gas.values(), *ew.values()])
ledger = sha256()
for p in paths:
    data = p.read_bytes()
    assert "finished in" in data.decode().splitlines()[-1], p
    ledger.update(f"{sha256(data).hexdigest()}  {p.relative_to(root)}\n".encode())
for p in mass.values():
    text = p.read_text()
    for field in ("Total R-band magnitude (uncorrected)", "Total R-band magnitude (corrected)",
                  "Total R-band luminosity", "Total stellar mass (R)", "Integrated stellar M/L_R"):
        assert sum(line.startswith(field) for line in text.splitlines()) == 1, (p, field)
for p in ew.values():
    assert len(re.findall(r"^Redshift \(z\)", p.read_text(), re.M)) == 1, p

methods = ("D16 PG16 N2S2-N06 O3N2-M13 N2-M13 O3N2-PP04 N2-PP04 "
           "O3N2-C20 O3S2-C20 RS32-C20 R3-C20 N2-C20 S2-C20 Combined-C20").split()
missing, states = Counter(), Counter()
for p in gas.values():
    lines = p.read_text().splitlines()
    assert sum(s.startswith("[O/H]") for s in lines) == 3 * len(methods), p
    for key in ("Total Halpha luminosity map sum", "Total corrected Halpha luminosity from SF",
                "Total Halpha SFR map sum", "Total Halpha SFR from SF", "Total Halpha SFR from HII"):
        assert sum(s.startswith(key) for s in lines) == 1, (p, key)
    for region in ("SF", "HII", "total"):
        suffix = "" if region == "total" else " " + region
        for method in methods:
            key = f"[O/H] {method}{suffix}: Total metallicity in {region} region:"
            value, = [s[len(key):].split()[0] for s in lines if s.startswith(key)]
            assert not math.isinf(float(value)), (p, key)
            if math.isnan(float(value)):
                missing[region, method] += 1
    head = lines.index("Integrated HII/SF model-grid results (common six-line raw aperture)")
    te = lines.index("Integrated PyNeb Te-method values:")
    for j, region in enumerate(("HII", "SF")):
        label, py, nb, jy = lines[head + 1 + 4*j:head + 5 + 4*j]
        assert label.startswith(f"  {region}:") and "integrated E(B-V)=" in label
        for name, line in (("pyqz", py), ("NebulaBayes", nb), ("JY22", jy)):
            assert line.strip().startswith(name) and "valid=" in line
            states[name, int(re.search(r"flag=(-?\d+)", line)[1])] += 1
        start = te + 1 + 6*(1-j)
        assert lines[start].strip() == region + ":"
        assert [s.strip().split(":")[0] for s in lines[start+1:start+6]] == [
            "NE_SII", "Te(NII)", "O_H_BR24_DIRECT", "O_H_NII_OII7325", "O_H_NII_K25"]
print(len(paths), len(gas), ledger.hexdigest())
print(sum(missing.values()), missing, states)
PY
```
