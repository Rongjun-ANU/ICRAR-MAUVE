# Spatial validation on the available maps

P7.3 uses the [P7.1 inventory and P7.2 cases](validation.md) from
15 December 2026. The restricted report `P73-spatial-20261215-v1`
describes 39 inherited 7000 Å maps. In this snapshot the matched
native comparison covers IC3392 alone, with three stellar fits and
both gas and EW bands. P7.3 used existing products. The subsequent
[NGC4321 builds](validation.md#ngc4321-native-comparison) have their
own comparison report.

Open `overview.png` for line fluxes, reported errors, spatial fit
quality and missing data. Use `residuals.pdf` and `families.csv`
together to inspect IC3392. The page numbers identify the corresponding
masks and exact counts. Keep the report and diagnostic arrays private.

## Inherited survey

The 39 footprints contain 14,906,067 pixels in 684,162 spatial bins.
The [survey reader](../scripts/distribution_survey.py) uses valid spatial
BINIDs from the SFH16 mass reference and the matching original mask.
It recovers the two regions independently from the finite support of
their corrected Hβ views, following the [catalogue convention](survey-catalogue.md).
In this snapshot all 4,052,334 HII pixels also belong to SF. A further
1,163,872 pixels belong to SF alone. Keep the regions separate and
never add their counts. NGC4567_8 retains one 1059 × 971 map. Member
labels apply only to integrated measurements.

### Line coverage and uncertainty

The two upper panels of the overview give each grid equal weight.
Each dot represents a median over finite footprint pixels in that grid.
The diamond marks the median across grids. The archive leaves raw
gas units blank. The comparison adopts the D10 convention of
10⁻²⁰ erg s⁻¹ cm⁻² and checks the corrected units. A flux and its
error can have different finite support.

| Corrected line | Grids with no finite flux | Grids with partial flux | Finite flux pixels | Finite flux and error pixels |
| --- | ---: | ---: | ---: | ---: |
| Hα or Hβ, each | 0 | 0 | 14,906,067 | 14,519,755 |
| [N II] 5754 | 3 | 0 | 12,363,195 | 11,977,161 |
| [O I] 6300 or 6363, each | 9 | 1 | 11,142,940 | 10,870,642 |
| [S III] 6312 | 8 | 7 | 9,199,168 | 8,992,671 |

These labels follow the FITS fields. The [line inventory](../src/sigmango/coverage.py)
uses `NII5754` for [N II] λ5755. All three PHANGS maps lack
finite values in that field, including NGC4321. NGC4548 has partial
[O I] coverage. The [S III] 6312 footprint in NGC4419 has only
12 finite flux pixels out of 181,421. A line name in the HDU list
alone cannot establish useful coverage.

The [Balmer check](../scripts/distribution_gaps.py) reproduces the
missing reddening error mask on every grid. In 34 grids, 386,312
pixels (2.592% of the footprint, 9,933 bins) have finite corrected
Hα and Hβ fluxes with missing corrected errors. After binning,
321,020 pixels have nonpositive Hβ alone, 45,497 have nonpositive
Hα alone and 19,795 have both. The input errors are finite and
nonnegative. Neither region contains these gaps. Of 111,214
pixels with raw binned Hα S/N below 3, 74,147 (66.671%) are affected.
Inspect `balmer-gaps.png` before using errors outside HII or SF.

The [signed EW count issue](validation.md#inherited-ew-sample-counts)
affects a different set of pixels. All 108 bins with negative counts
touch the footprint perimeter. They cover 469,216 pixels (3.148%),
including 30,050 shared HII and SF pixels. The largest contiguous
patches in `continuum-counts.png` are in outer bins, especially in
NGC4222, NGC4330 and NGC4607. All these pixels have finite proxy EW.
A positive inherited count can also have wrapped. Verify counts
against the original continuum before using them in a selection.
The [later NGC4698 check](validation.md#ngc4698-continuum-counts)
recounts every spatial bin in that cube.

### Class and model checks

The [statistics](../scripts/spatial_metrics.py) retain signed BPT
codes by plane and separate −1 (unknown or undetected) from 0
(unclassified). For [N II] the respective counts are 9,676,268 and
1,390,592. For [S II] they are 9,937,976 and 858,331.
The table uses the number of selected spatial pixels as denominator.
`models.csv` also records distinct BINIDs within each grid and the
fraction of pixels with a recorded result that meet each gate.

| Spatial state | HII out of 4,052,334 | SF out of 5,216,206 |
| --- | ---: | ---: |
| Recorded for each model | 4,048,432 (99.90%) | 5,212,006 (99.92%) |
| Valid pyqz with finite O/H and log q | 3,703,893 (91.40%) | 4,863,373 (93.24%) |
| pyqz code 8 | 344,509 (8.50%) | 348,603 (6.68%) |
| NebulaBayes reliable for all three parameters | 2,854,567 (70.44%) | 4,016,421 (77.00%) |
| NebulaBayes open lower pressure bound | 618,520 (15.26%) | 618,542 (11.86%) |
| JY22 valid, finite and χ² ≤ 25 | 981,187 (24.21%) | 982,141 (18.83%) |
| JY22 also clear of both grid edges | 958,956 (23.66%) | 959,910 (18.40%) |

A validity code of −99 means unrecorded. In NGC4254 one further
invalid pyqz result has code 1234 on the 30 pixels of BINID 33424,
present in both selections. The signed 32-bit code 91234 belongs to
a different, valid result in BINID 39366 (23 pixels). Inspect the
package code and validity together. Apply the [parameter-specific
NebulaBayes flags and JY22 checks](combined-models.md) appropriate
to the analysis.

These are area counts. Pixels in one bin can share a fit, and
repeated-bin covariance remains unknown. The [P6 integrated sample](survey-catalogue.md#verification)
has 80 pyqz recoveries, four off-grid centres, 33 open lower pressure
limits and 86 failed JY22 χ² checks across 86 apertures. Keep those
results separate from the spatial statistics.

## IC3392 differences

The [matched replay](../scripts/distribution_reference.py) compares
573 inherited fields and 166 P4 masks with the saved P5 products,
using the historical C20 and red [O II] expressions. It widens EW
sample counts only after checking the original storage range. The
optional R-based EW control uses regular stellar photometry.
The [exact D08 criterion](superpowers/plans/2026-12-12-sigmango.md#validation-criteria)
gives 317 exact, 418 different and four empty comparisons. All 418
differences are float64. No finite support, infinity sign, selection
or classification changed. All 226 small integer and Boolean confusion
tables are diagonal. The empty comparisons are the four regional K25
views at 8900 Å. No new tolerance was applied.

### Reading the maps

Pages 1–35 show 32 matched families and three recipe comparisons,
counting each run separately. Page 36 shows the survey EW count maps.
The left panel gives the signed residual for the member with the most
changed pixels, breaking ties by field name. The other panels count
every changed pixel in the family once. They never combine amplitudes
in different units. Rings locate sparse changes. The middle panel
identifies the inside edge of the footprint and both region edges for
gas. The right panel identifies both sides of internal bin boundaries.
The [map builder](../scripts/distribution_maps.py) uses four neighbours
and treats the frame as a boundary. The perimeter totals in the footer
refer only to the footprint. Region edges have independent CSV rows.

Gas and EW use raw binned Hα S/N < 3 with finite positive error.
No valid IC3392 pixel meets this cut in either band. Retain the empty
denominator. The gas panels therefore show a second check on Hβ at
the same cut. The stellar panels use finite `SNR_POSTFIT` ≤ 25.
Unknown S/N has a separate count. These are inspection regions and
do not change any science mask.

| Observed pattern | 7000 Å | 8900 Å |
| --- | --- | --- |
| Corrected line fluxes | 20,618 / 94,975 footprint pixels (21.71%), including 3,339 / 9,627 at low Hβ S/N (34.68%) | 28,282 / 94,575 (29.90%), including 3,728 / 10,591 at low Hβ S/N (35.20%) |
| Corrected line errors | 17,840 pixels, including 61 on the perimeter | 28,651 pixels, including 164 on the perimeter |
| R photometry | Identical residual locations in both fits, 5,488 pixels including 2,110 with low stellar S/N | 4,719 pixels including 1,454 with low stellar S/N |
| Stellar mass and uncertainty | 2,264 pixels in the regular run and 1,383 in SFH16. Large outer bins differ between the two | 2,555 pixels, including 1,200 with low stellar S/N |
| Optional R-based EW | 1,515 pixels. All four standalone images agree | 960 pixels. All four standalone images agree |

The individual line residuals occupy bins across the image. At
nonzero reference flux the largest absolute fractional difference
among corrected line fluxes is below 7 × 10⁻¹⁶. Balmer reddening
differs in only seven and thirteen bins respectively. Hα luminosity
and SFR occupy similar small central patches. Density has scattered
residuals in both bands. The 8900 Å [N II] temperature differs on
two pixels in one bin. The strong-line and model residuals follow
the selected regions, including internal bin boundaries. JY22 and
pyqz have mixed residual signs across the central region. No family
extends beyond its footprint. The map review establishes where
differences occur. The [later notebook checks](validation.md#native-notebook-comparisons)
cover representative 7000 Å selections. See the [scientific limits](known-limitations.md)
for interpretation.

### Changes to the calculations

The separate 66 comparisons of current and historical expressions
give 42 exact and 24 changed fields. The [C20 denominator correction](curti20.md)
lowers the combined SF abundance by a median of 0.00875 and
0.00876 dex among changed finite pixels at 7000 and 8900 Å.
The 8900 Å O3S2 abundance and error gain 18 HII pixels and
29 SF pixels. The regions overlap. The [four red oxygen transitions](calculations.md)
affect O⁺ on 23 pixels in three bins. The selected total abundance
falls by 0.10098 dex on 11 pixels in one bin common to HII and SF.
The matched historical abundance error differs by up to 2.82 × 10⁻⁶
dex there. The shorter band lacks these transitions. Both bands lack
[S III] λ9069 and omit its temperature and the direct BR24 branch.
The [stellar limitations](stellar.md) include missing reddening errors,
fixed M/L and geometry, and the source revision of P5B.

## Verification

Use the ICRAR environment in the checkout with the private workspace
mounted. A saved report can be verified without reading original cubes.

```bash
conda activate ICRAR
. ./.env.local
export PYTHONPATH=src MPLBACKEND=Agg
export SIGMANGO_P73_REPORT="$SIGMANGO_WORKSPACE/work/P73-spatial-20261215-v1"
python -B -m scripts.check_distributions --verify "$SIGMANGO_P73_REPORT"
python -B -m pytest -q -rs -p no:cacheprovider tests/regression/test_spatial_distributions.py
```

The [runner](../scripts/check_distributions.py) checks the receipt,
reconstructs the summary and CSVs, and recounts the saved maps. The
[tests](../tests/regression/test_spatial_distributions.py) include
synthetic failures. Four snapshot checks require the report variable.
To reproduce the measurements from the original P7.1 and P7.2 sources,
keep the dated parent reports in place and choose a new destination.

```bash
target="$SIGMANGO_WORKSPACE/work/P73-spatial-$(date +%Y%m%d-%H%M%S)"
python -B -m scripts.check_distributions --workspace "$SIGMANGO_WORKSPACE" --output "$target"
python -B -m scripts.check_distributions --verify "$target"
```

The input roster stays tied to the two parent receipts. The runner
checks source hashes and each historical comparison before writing.
It does not add later transfers to the sample. Keep the files together.

| File | Use |
| --- | --- |
| `report.json`, `summary.md`, `SHA256SUMS` | Source digests, full statistics, concise totals and receipt |
| `survey.csv`, `models.csv`, `fluxes.csv` | Per-grid counts, model gates by selection and line distributions by origin |
| `comparisons.csv`, `families.csv` | Historical and recipe comparisons, regional denominators and map page index |
| `residuals.pdf`, `overview.png`, `continuum-counts.png`, `balmer-gaps.png` | Visual review on the original grids and overview of survey distributions |
| `residuals.npz`, `count_masks.npz`, `missing_masks.npz` | Signed representative residuals, unions, region masks and survey exception masks |

Quantiles use finite values at 0, 5, 25, 50, 75, 95 and 100 percent.
Signed deltas use changed jointly finite pixels. Fractional residuals
use the absolute change divided by the absolute nonzero reference
on that subset. Use native units and absolute residuals for logarithmic
quantities. The report counts NaNs and both signs of infinity separately.
Blank rates indicate an empty denominator.
