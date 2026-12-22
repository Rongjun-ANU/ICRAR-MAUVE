# Known limitations

The [validation guide](validation.md) distinguishes the 39 inherited
7000 Å grids from the native calculations for IC3392, NGC4321 and
the NGC4698 EW case. Check the run, aperture and recipe before combining
measurements.

## Scientific interpretation

| Measurement | Consequence for analysis |
| --- | --- |
| Summed spectra | Pixels repeating a bin share a fit. The formal errors omit their covariance. Assuming perfect correlation within each bin raises the four [IC3392 aperture](survey-catalogue.md#verification) Hα errors by factors of 2.16–2.29. Use this as a sensitivity check. The actual covariance remains unknown. |
| Stellar mass | Check [`EBVERR` and `MLERR`](stellar.md#primary-header). The reference fits lack reddening errors and MC weights. Formal errors propagate available terms and exclude distance, geometry and stellar modelling systematics. Fits sharing R photometry are correlated. |
| Gas and EW | Blank raw gas units require an assumed flux scale of 10⁻²⁰ erg s⁻¹ cm⁻². Verify the scale before using absolute luminosities, SFR or EW. Require finite errors separately from fluxes. [Balmer error gaps](spatial-validation.md#line-coverage-and-uncertainty) affect 386,312 inherited pixels. |
| pyqz | Of 86 [P6 model apertures](survey-catalogue.md#verification), 80 required [adaptive recovery](pyqz.md#integrated-calculation) and four had off-grid centres. Record the recovery and exclude invalid centres. Spatial fits use no adaptive recovery. |
| NebulaBayes and JY22 | In P6, 33 of 86 lower pressure bounds are open. Preserve the bound direction and apply the [reliability flag](combined-models.md#select-a-result) for each parameter. All 86 JY22 fits returned finite values with minimum χ² above 25. Require `JY22_FIT_OK == 1` and inspect edge flags. |
| Temperatures and abundances | Check the actual [line coverage](validation.md#native-ic3392) and calibration range. The 7000 Å fit lacks red [O II]. Neither tested band covers [S III] λ9069. No IC3392 8900 Å bin passed the 8,000–13,000 K K25 cut. Both [NGC4321 fits](validation.md#ngc4321-inputs) lack finite [N II] λ5755. Treat empty methods as untested. |
| Selections | [HII and SF overlap](quality.md#gas-classifications). Report them separately. Paper II adds EW and dispersion cuts. Keep non-detections (−1) distinct from unclassified BPT pixels (0). NSF membership alone cannot identify an ionising source or establish zero star formation. SFR substitutions have no assigned confidence level. |
| Catalogue | Use [member labels](survey-catalogue.md#the-shared-pair) only for integrated measurements on the shared NGC4567_8 grid. Distinguish direct member masses from scaled MZR estimates. Confirm [wiki units and class definitions](survey-catalogue.md#inputs-and-coverage) before interpreting them. |

## Implementation and archive issues

- **EW counts and coordinates.** Signed 16-bit `CONT_HA_NPIX` can wrap
  to either sign. Use [recounted wide values](validation.md#ngc4698-continuum-counts)
  for quality cuts. Compare the legacy ICRS primary by index and keep
  the FK5 continuum and proxy coordinates separate.
- **Recipe and precision changes.** Preserve the [C20 denominator and
  red oxygen recipe](spatial-validation.md#changes-to-the-calculations)
  with each result. Numerical residuals in matched calculations remain
  recorded as differences under the exact comparison. For integrated
  work, use the [full-precision catalogue](catalogue.md) to avoid rounding
  from printed logs.
- **Notebook compatibility.** The [representative checks](validation.md#native-notebook-comparisons)
  used temporary FITS views with the upstream nGIST fields. Direct use
  of the native files in the original notebooks still requires adapting
  their field lookups and run selection.
