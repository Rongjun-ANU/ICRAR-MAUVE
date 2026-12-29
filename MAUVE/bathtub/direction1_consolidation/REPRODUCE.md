# Reproducing Direction 1

This guide accompanies the [research note](direction1.md) and its [PDF](direction1.pdf). The [one-page summary](discussion.md) uses the same results. Equations, model choices, measurements and their supporting literature are in the note. The scripts regenerate the numerical tables, figures and typesetting. The prose and the rounded tables within it are reviewed snapshots.

## Inputs and environment

Run from `/Users/Igniz/Desktop/ICRAR/MAUVE/bathtub/direction1_consolidation` in the existing local tree. The [input inventory](tables/inputs.csv) lists 152 paths relative to `/Users/Igniz/Desktop/ICRAR/further`, with file sizes and UTC modification times.

- The sample uses `mauve_master_wiki_newclass.fits`, `MAUVE_effective_radii.csv`, `NGC4567_8_photometric_segmentation_7000.fits` and the saved output in `20261021_plot_paper_2.ipynb`. The plotting notebook is read as JSON. The manuscript sources `paper1.tex`, `paper2.tex` and the implementation `SFR+Z.py` are recorded as provenance.
- The 29 cube directories under `v3tk_v7.6.8_7000` supply the stellar mass map, gas-bin product, proxy equivalent width, post-fit stellar signal-to-noise and mask. Use the paths in the inventory, including the `_SFH16` variants. The extraction checks the 25 December gas refresh header, dust law, S/N, flux floor, pixel scale, WCS, distance and diagnostic definitions. The products from the shared NGC 4567/4568 cube enter the inventory once.
- Keep the sibling `../assets/20261222_*` directories in place. The scripts import the archived visibility model and use the original local and spatial solutions and six-line catalogue for checks. The [parent README](../README.md) identifies all seven analytical notes and their source files.
- The verified environment used `/opt/miniconda3/envs/ICRAR/bin/python` 3.13.3, NumPy 2.2.6, SciPy 1.15.2, pandas 2.2.3, Astropy 7.0.2, Matplotlib 3.10.3, Pandoc 3.9 and Tectonic 0.17.0. Tectonic uses its existing offline package cache, including `newtxtext`. The Python interpreter can be set with `D1_PYTHON`. Leave assertions enabled.

## Full replay

The [runner](run.sh) replaces only generated tables, figures and the two PDFs within this consolidation. It uses one disposable catalogue per galaxy in scratch. It opens FITS files read-only and never runs the science pipeline. Use an empty scratch directory. The following commands are for the verified Mac layout.

```bash
cd /Users/Igniz/Desktop/ICRAR/MAUVE/bathtub/direction1_consolidation
df -h /Volumes/Toshiba1TB
```

After checking free space, use the external volume if mounted and writable. The alternative uses the system temporary directory.

```bash
if mount | grep -Fq ' on /Volumes/Toshiba1TB (' && test -w /Volumes/Toshiba1TB/Codex
then
    mkdir -p /Volumes/Toshiba1TB/Codex/tmp/bathtub
    D1_TEMP="$(mktemp -d /Volumes/Toshiba1TB/Codex/tmp/bathtub/direction1.XXXXXX)"
else
    D1_TEMP="$(mktemp -d)"
fi
export D1_TEMP
bash run.sh
```

The [runner](run.sh) records the order and all arguments. The physical calculations alone need `scripts/sweep.py`, `scripts/joint.py` and `scripts/discs.py`, in that order, and the archived visibility module. To recompile just the two PDFs from the delivered figure files, set `D1_TEMP` as above and run `/opt/miniconda3/envs/ICRAR/bin/python -B scripts/typeset.py`. The temporary TeX sources and logs appear under `$D1_TEMP/typeset`.

For the optional, separate replay of the seven original verification scripts, leave out all plotting arguments. The seventh also reads the archived Peng grids under `further`. No new grid fitting is part of the consolidation.

```bash
for file in ../assets/20261222_*/verify*.py
do
    MPLCONFIGDIR="$D1_TEMP/mpl" /opt/miniconda3/envs/ICRAR/bin/python -B "$file" || break
done
```

## How to read the 26 tables

All tables are CSV with a header. Empty numeric fields mean undefined, unavailable or outside the tested interval. Exact masks and units take precedence over rounded display values. Time is in Gyr. Gas and metal columns are in $M_\odot\,\mathrm{pc}^{-2}$. SFR surface densities are in $M_\odot\,\mathrm{yr}^{-1}\,\mathrm{kpc}^{-2}$. Abundance shifts are base-ten logarithmic differences. Model `z` is a total metal mass fraction. In the measured catalogues `z` is M13 $12+\log_{10}(\mathrm{O/H})$. The comparison between these dex scales is conditional.

### Gas histories and chemical boundaries

[physics.py](scripts/physics.py) evaluates the surviving gas and its first time moment. `state` accepts an absolute supply mass fraction through `supply_z`, including for zero initial abundance. Use positive initial molecular mass and abundance for logarithmic comparisons. `A` is starvation, `B` adds stripping and `BA` compares B to A. For `A` and `B` a `dex_` field gives the change from onset. For `BA` it gives the log ratio at the same time. `strict` and `balmer` in the model are the illustrative line tests in the note.

| Table | Rows | Content |
|---|---:|---|
| [cases](tables/cases.csv) | 13 | Initial columns, times, stripping, loading, return, yield per locked mass, initial abundance, supply ratio, gas imbalance and chemical derivative |
| [tracks](tables/tracks.csv) | 7,826 | Both histories every 10 Myr for sustained stripping and a 0.3 Gyr episode |
| [timing](tables/timing.csv) | 78 | First SFR and absolute chemical threshold times by interpolation and last selected grid point |
| [windows](tables/windows.csv) | 1,404 | All coexisting intervals on a 1 Myr grid with and without selection. A single qualifying point has zero sampled duration |
| [visibility](tables/visibility.csv) | 8 | SFR thresholds by old stellar column, line, BPT rule and equivalent width |
| [contrast](tables/contrast.csv) | 9 | Two-sided effective missing-metal contrast limits in equation (8) |
| [case crossings](tables/case_crossings.csv) | 117 | First SFR crossings for sustained stripping with supply bounds. Blank time means no crossing by 3 Gyr |
| [grid crossings](tables/crossings.csv.gz) | 120,241 | Attained crossings only. Columns ending in `example` use a supply ratio of 0.95. The continuous bounds clip to 0–1.2, with blanks for empty intervals |
| [grid summary](tables/grid_summary.csv) | 432 | Counts by initial composition, yield, threshold, comparison and initial supply restriction |
| [joint](tables/joint.csv) | 432 | Counts at any sampled time on the 10 Myr grid. Joint requires a common time and a common supply ratio |

[sweep.py](scripts/sweep.py) uses 4,320 gas choices for each of eight chemical settings. The initial phase ratio and the supply-to-loss ratio follow from these choices. The A history repeats across the four stripping rates for bookkeeping. The first-crossing summary uses $0\le Z_\Phi/Z_{\mathrm{gas}}(0)\le1$ for `possible`. The `at_095_also_faded` count additionally requires B to have faded by the specified depth from onset. [joint.py](scripts/joint.py) imposes a lower supply ratio of 0.3 and samples whole histories. The two calculations can differ at short windows and use distinct supply ranges. The grid stores log SFR and molecular changes, gas and metal columns, abundances and visibility at each attained crossing. To evaluate other compositions apply equation (4) using `retained_A`, `retained_B`, `age_A` and `age_B`. `near_balance` restricts the initial supply to 0.5–2 times molecular consumption including outflows. Counts have no population weights.

### Spatial response

| Table | Rows | Content |
|---|---:|---|
| [original discs](tables/original_discs.csv) | 12 | Original 4 kpc ring and two changes varied separately, with local gradient in dex per kpc |
| [disc overrides](tables/disc_overrides.csv) | 18 | Changes to the common initial maps and stripping field in [discs.py](scripts/discs.py) |
| [discs](tables/discs.csv) | 6,534 | Four annuli at 121 epochs with three selection rules, both histories and their differences |

`all` uses complete annuli, `common` uses the sectors visible in B for both histories, and `own` selects each history separately. A missing half or annulus invalidates the corresponding statistic. The mean, scatter, sector contrast, covariance and mean log SFR refer to the ring centred at $0.875R_{\mathrm e}$. The gradient is in dex per effective radius. Covariances are in dex squared in all files. `area_logz` averages logarithms over the four annuli by area. `gas_logz` takes the log after dividing the summed metal mass by the summed molecular mass.

### Measurements, truncation and sensitivity

| Table | Rows | Content |
|---|---:|---|
| [inputs](tables/inputs.csv) | 152 | Local input inventory |
| [coverage](tables/coverage.csv) | 30 | Per-galaxy sample, area, unique bins, nominal resolution, errors and selected-array fingerprints |
| [galaxy profiles](tables/coverage_galaxy_profiles.csv) | 960 | Counts, eligible intervals and selected fractions in radius and stellar density |
| [stage profiles](tables/coverage_profiles.csv) | 96 | Equal-galaxy means with bootstrap limits on chemical coverage |
| [mock radial](tables/mock_radial.csv) | 8 | NGC 4254 donor, post-peak target, retention and realised expectation by annulus |
| [mock](tables/mock.csv) | 604 | Four deterministic weightings and 300 masks each at 300 and 600 pc. Includes summed line fluxes and resolved statistics |
| [support](tables/support.csv) | 1,440 | Per-galaxy statistics with block errors for two diagnostics, two block sizes and twelve axes. Formal noise columns apply to M13 alone |
| [sensitivity](tables/sensitivity.csv) | 40 | Unmatched galaxy resampling, group sizes, ideal or model-selected shifts and 80% recovery thresholds |
| [injections](tables/injections.csv) | 1,296 | Three model patterns, two selections and 24 orientations on the nine pre-peak maps |
| [recovery](tables/recovery.csv) | 30 | Per-galaxy orientation means summarised across galaxies with at least twelve usable orientations |
| [matches](tables/matches.csv) | 567 | Pair eligibility and common density intervals at three global mass tolerances |
| [sector check](tables/sector_check.csv) | 4 | NGC 4654 projected quadrant differences and jackknife errors, with and without local mass matching |
| [verification](tables/verification.csv) | 1 | Number of test histories, epochs, durations and maximum differences from numerical integration |

[coverage.py](scripts/coverage.py) treats stage 1 as pre-peak, 2 as close to peak and 3 as post-peak. `n_usable`, `n_sf`, `n_six`, `n_strict` and `n_chem` count native pixels in successive selections. `bins` counts distinct gas IDs. `n_eff` measures selected area in nominal resolution elements and is capped per gas bin. Do not sum bin counts across annuli or count repeated pixels as independent spectra. The bin catalogues are disposable intermediates. Their fields and error propagation are documented in the script.

[mock.py](scripts/mock.py) area-weights per-pixel fluxes within a gas ID and applies each calibration to the summed lines. It holds local spectra fixed in the area tests. The light tilt scales all lines together. `unit_ha` is a separate equal-Hα-per-pixel calculation. [sensitivity.py](scripts/sensitivity.py) builds the unmatched threshold from pre-peak galaxies. Its `visible_signal` includes the model mask alone. Figure 5 uses [inject.py](scripts/inject.py) and `recovery.csv` for the additional effects of measured structure and sampling. The estimated power assumes a common signed shift. [matching.py](scripts/matching.py) prints the maximum number of pairs without control reuse. [sector.py](scripts/sector.py) checks one geometry from Paper II separately.

## Acceptance checks

[verify.py](scripts/verify.py) integrates the mass budgets, checks conservation and limiting cases, compares with the earlier solutions, doubles angular sampling, verifies the per-galaxy catalogues and re-sums the six lines independently for the four deterministic masks. Numerical residuals are in [verification.csv](tables/verification.csv). [figures.py](scripts/figures.py) produces a PDF and a PNG for each of seven figures. [typeset.py](scripts/typeset.py) uses the same Markdown for the 24-page analysis with three appendix pages and the one-page discussion sheet.

For this snapshot expect 30 galaxies in 29 cubes, 9,238,414 usable pixels, 2,751,921 plotted star-forming pixels and 1,886,082 strict M13 pixels in 149,296 galaxy–bin pairs. The checks compare every galaxy and the 50 profile rows available in the notebook cache. The deterministic post-peak mask retains 9.1% of NGC 4254's selected area and shifts the two integrated abundances by +0.0098 and +0.0356 dex. A change in the original inputs requires reviewing the manuscript numbers even if a replay finishes.
