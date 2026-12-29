# Reproducing the Directions 2–4 round

The Markdown sources, scripts, figures and tables live together. The scripts read existing data. They overwrite generated files only inside this round and the chosen scratch directory. They do not run the original reduction, write FITS data or change a notebook.

## Environment and command

The verified ICRAR environment used Python 3.13.3, NumPy 2.2.6, SciPy 1.15.2, pandas 2.2.3, Astropy 7.0.2, Matplotlib 3.10.3, PyMuPDF 1.27.2.3 and Pillow 11.3.0. PDF production used Pandoc 3.9 and Tectonic 0.17 with the local package cache. The preamble in [typeset.py](scripts/typeset.py) lists the LaTeX dependencies. The driver uses the cached bundle only and requires Python assertions.

Run in a shell from the research directory. This example checks the external mount and allocates a unique work area. An existing writable absolute scratch location also works.

```bash
cd /Users/Igniz/Desktop/ICRAR/MAUVE/bathtub/directions234_exploration
export D234_PYTHON=/opt/miniconda3/envs/ICRAR/bin/python
drive=/Volumes/Toshiba1TB
base="$drive/Codex/tmp/bathtub"
df -h "$drive"
if df -P "$drive" | awk -v v="$drive" 'NR>1 && $NF==v {ok=1} END {exit !ok}' &&
   test -d "$base" && test -w "$base"; then
    D234_TEMP=$(mktemp -d "$base/rebuild234.XXXXXXXX") && export D234_TEMP
    bash run.sh full
fi
```

Choose one mode of [run.sh](run.sh) according to the available files.

| Command | What it reruns |
|---|---|
| `bash run.sh saved` | PI models, independent numerical checks on the supplied CSVs, figures, all four PDFs and page checks. Default. |
| `bash run.sh models` | Also reruns all six researcher theory scripts. Retains the observational reductions. |
| `bash run.sh full` | Also reads the local CO and MUSE products, archival figures and notebook outputs described below. |

For a PDF-only rebuild after editing text, keep the same environment and run `"$D234_PYTHON" scripts/typeset.py` followed by `"$D234_PYTHON" scripts/inspect_pdf.py`. The scratch directory holds the intermediate TeX and logs in `typeset/` and full page renders and contact sheets in `proofs/`. The final PDFs use vector figures. The Markdown versions use PNGs. PDF timestamps can vary.

## Inputs for the local data checks

Paths below are relative to `/Users/Igniz/Desktop/ICRAR`. The current tree and historical archive are distinct inputs. The curve and coverage checks contain assertions specific to this snapshot. If products change, investigate the difference before updating any reference values.

* [2B optical support](researchers/2b/footprint.py) reads `CO/products_v0.3/` for IC 3392 and NGC 4654, using the strict 7 m plus total-power CO(2–1) moments and uncertainties. [The existing manifest](../direction1_consolidation/tables/inputs.csv) identifies mass, mask, SFH, gas and EW files relative to `further/`. The beam test checks the WCS, line thresholds and M13 calibration. It does not infer a CO mass, establish survey release provenance or measure a temporal flux.
* [3B Paper I reconstruction](researchers/3b/paper1.py) uses the 13 eligible galaxy sets in `extended/`, the two copies of `20260413_Plot_Paper_1_EW.ipynb`, the two plotted PDF files, `further/paper1.tex`, the manuscript PDF and ZIP in `MAUVE/MAUVE Rongjun Zgas-Sigma_SFR paper/` and its `MAUVE_MUSE_Zgas_SigmaSFR/` release directory. It checks the TeX against the ZIP and plotting cells against each other. Counts and vector coordinates are separate tests. The original array set used for the manuscript curve remains uncertain.
* [4B summed spectra](researchers/4b/line_test.py) reuses the read-only map functions in [coverage.py](../direction1_consolidation/scripts/coverage.py), the archived [coverage table](../direction1_consolidation/tables/coverage.csv), `further/MAUVE_effective_radii.csv` and the listed 7000 Å products. The experiment changes the weights of real, corrected six-line spectra. It does not estimate a population regression.
* A separate online check is optional. After the local Figure 5 extraction, run `"$D234_PYTHON" -B researchers/3b/compare_public.py` to retrieve [Paper I](https://arxiv.org/pdf/2605.31412#page=11) in memory and refresh [the six public vertices and PDF hash](researchers/3b/public_arxiv.csv). The three standard modes compare against that saved extraction. A change of arXiv version or pagination can invalidate the extraction.

## Where to find the numbers

| Calculation | Source and outputs |
|---|---|
| Supply intervals, history constraints and order | [2A](researchers/2a/verify.py) writes [intervals](researchers/2a/intervals.csv), [bounds](researchers/2a/bounds.csv), [order tests](researchers/2a/ranks.csv) and supporting histories. [2B](researchers/2b/histories.py) writes [matched histories](researchers/2b/histories.csv). The [beam grid](researchers/2b/beam_grid.csv) gives [support counts](researchers/2b/support.csv). |
| Stationarity and molecular clock | [PI physics](scripts/physics.py) writes [supply tests](tables/stationarity.csv), [periodic states](tables/period.csv), [covariances](tables/driver_checks.csv), [curves](tables/clock_curves.csv) and [sensitivity](tables/clock_sensitivity.csv). The parameter grid describes sensitivity, with no probability weights. |
| Finite response and correlated fluctuations | [3A](researchers/3a/route_a.py) writes the [baseline](researchers/3a/baseline.csv), [phase counterexample](researchers/3a/phase_witness.csv), [delay roots](researchers/3a/lag_roots.csv) and [sensitivity](researchers/3a/sensitivity.csv). |
| Retained gas and observed ranks | [3B model](researchers/3b/component_ranks.py) writes [pair tests](researchers/3b/pair_check.csv) and [examples](researchers/3b/counterexamples.csv). The map check writes [Figure 5](researchers/3b/figure5.csv), [curves](researchers/3b/profiles.csv), [selection](researchers/3b/selection.csv), [host terms](researchers/3b/contributions.csv) and [interpolated crossings](researchers/3b/crossings.csv). |
| Ideal regulator, history and age | [4A](researchers/4a/regulator.py) gives [populations](researchers/4a/population.csv), [formal roots](researchers/4a/roots.csv) and [age bounds](researchers/4a/history_bounds.csv). [PI global checks](scripts/global_checks.py) separately compute [ideal derivatives](tables/ideal_sign.csv), [coherent examples](tables/coherence.csv) and [disc integrals](tables/disc_quadrature.csv). |
| Structure and weighting | [4B](researchers/4b/disc.py) gives [geometry](researchers/4b/geometry.csv), [conditional limits](researchers/4b/bounds.csv) and [finite correlation lengths](researchers/4b/coherence.csv). See also [six-line sums](researchers/4b/line_sums.csv) and [slopes](researchers/4b/line_slopes.csv). |

[PI audit](scripts/audit.py) reports each independent numerical check, sample size, residual and tolerance in [audit.csv](tables/audit.csv). The script checks the inputs and consequences of the proofs within the stated examples. Passing those tolerances cannot validate the physical closures. [Figures](scripts/figures.py) are drawn from the saved numerical results. [Page checks](tables/pdf_check.csv) cover text, equation tags, links counted and page geometry. [Assessment](tables/assessment.csv) follows the PI synthesis.

See [the handoff](HANDOFF.md) for the original questions, source notes, parameter records, individual reports, reciprocal reviews and interpretation limits.
