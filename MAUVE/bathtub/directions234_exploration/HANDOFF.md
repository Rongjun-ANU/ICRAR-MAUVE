# PI handoff · MAUVE Directions 2–4 · 29 December 2026

**One round complete. Stop for scientific review.** No second round, model tuning or publication has been initiated. Direction 1 remains closed.

## Reading order

Start with [the PI synthesis](SYNTHESIS.pdf) and [its assessment table](tables/assessment.csv). The [supply note](direction2/direction2.pdf) defines the molecular budget and conditional mean. The [resolved note](direction3/direction3.pdf) derives the finite response and distinguishes a rank measurement from a physical slope. The [integrated note](direction4/direction4.pdf) tests the regulator against ages and the disc calculation against weighting. [Reproduction instructions](REPRODUCE.md) map the numerical results to scripts and tables.

## Roles, independent work and reciprocal review

The PI coordinated the requested Ultra role. The session did not expose an independently verifiable Ultra model setting for the PI. Six explicit researcher launches used the available `gpt-6.3-astra` model with `max` reasoning effort. All six ran concurrently in one wave with the PI. Max denotes the selected effort. No separately named Max model was used. The [shared brief](researchers/PROTOCOL.md) restricted initial work to separate directories. The same six researchers were recalled in pairs after the independent reports were available. Each review below was written by the researcher in that row about its paired assignment.

| Researcher | Question | Inputs before comparison | Independent analysis | Reciprocal review |
|---|---|---|---|---|
| 1 · r1_supply | 2A · Inversion and bounds | [Inputs](researchers/2a/freeze.md) | [Report](researchers/2a/report.md) | [Review of 2B](researchers/2a/review.md) |
| 2 · r2_histories | 2B · Histories and CO support | [Inputs](researchers/2b/freeze.md) | [Report](researchers/2b/report.md) | [Review of 2A](researchers/2b/review.md) |
| 3 · r3_fluctuations | 3A · Response and clocks | [Inputs](researchers/3a/freeze.md) | [Report](researchers/3a/report.md) | [Review of 3B](researchers/3a/review.md) |
| 4 · r4_ranks | 3B · Rank ordering and Paper I | [Inputs](researchers/3b/freeze.md) | [Report](researchers/3b/report.md) | [Review of 3A](researchers/3b/review.md) |
| 5 · r5_global | 4A · Global regulator | [Inputs](researchers/4a/freeze.md) | [Report](researchers/4a/report.md) | [Review of 4B](researchers/4a/review.md) |
| 6 · r6_disc | 4B · Disc and spectra | [Inputs](researchers/4b/freeze.md) | [Report](researchers/4b/report.md) | [Review of 4A](researchers/4b/review.md) |

The [PI input record](references/PI_freeze.md) covers the excess oxygen budget, the conversion clock, coherence and the structure comparison. The benchmarks were known in advance. They were held out of the independent trials. Importing Paper I into the disc calculation is explicitly conditional. Changing weights or imposing histories to prove existence has no evidential value for a fitted scale. The [PI audit](tables/audit.csv) checks six assignments independently of their reported conclusions.

## Original programme and reference material

* [December programme, §§2–4](../20261219%20MAUVE%20Bathtub%20Model.md) and [the early metallicity–SFR question](../20251109%20The%20origin%20of%20correlation%20between%20metallicity%20and%20SFR.md).
* [August molecular supply definitions](../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md), [FMR derivation](../20260831_FMR_Derivation_and_High_Mass_Inversion.md) and [comparison of analytical models](../20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md).
* [Direction 1 consolidation](../direction1_consolidation/direction1.md) and [discussion](../direction1_consolidation/discussion.md) for the existing measurement definitions, coverage and cautions on selection.
* [Paper I TeX](../../../further/paper1.tex), [published Figure 5](https://arxiv.org/pdf/2605.31412#page=11) and [Paper II TeX](../../../further/paper2.tex). Paper I’s pooled ensemble uses a different operation from the individual residual maps. Paper II’s Virgo stages do not define a stationary gas ensemble.
* The physical scaling inputs and uncertainties are linked at their point of use in the notes and input records. The [integrated comparison](https://arxiv.org/html/2608.24826v1#S3) depends on galaxy selection and diagnostic. Its observational high-mass branch can be nearly flat.

## Decisions after cross-examination

**2A and 2B.** A shape for supply over a window and an independent tracer mean determine a rate only if the implied gas history stays nonnegative. Freeing that shape admits matched positive histories even with a common starting state. The oxygen bounds use independent initial limits and restrictions on past rates. The stationary population result has a different domain. It does not determine an individual derivative.

**3A and 3B.** Retaining a finite starting state and integrating past fluctuations describe compatible budgets. Imposing symmetry on surviving and new material in a stationary population with common survival makes the two normalized factors identical. The nontrivial symmetric rank result requires a different ensemble. The published trend and current reconstruction agree in direction, with measurable changes under selection. Unavailable original arrays prevent an exact historical rerun.

**4A and 4B.** The ideal sign theorem assumes a specific history. Eight of nine formal roots fail even at paired gas medians. The spatial calculation allows inhomogeneous response and changing line weights. It supplies a conditional mapping and a counterexample to necessity. The missing independent local threshold prevents a fully independent integrated prediction. Reweighting real spectra establishes sensitivity, without measuring a galaxy population slope.

## Question held for review

Can oxygen-independent CO and SFR covariance, matched in resolution and corrected for shared errors and selection, constrain the missing gas–SFR lag tightly enough to distinguish the proposed clocks? The existing data can test necessary conditions and the aperture control. A snapshot alone does not measure a temporal cross-covariance. No further work on that question has been started.
