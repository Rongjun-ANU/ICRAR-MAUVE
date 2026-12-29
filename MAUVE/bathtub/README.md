# MAUVE bathtub model

## Directions 2–4 · One research round · 29 December 2026

**Can the same gas cycle produce both inversions?** Yes, under specific conditions on timing and spatial coherence. A stationary population constrains mean supply even when individual rates remain ambiguous. The molecular gas contribution to the local oxygen–SFR covariance is negative in the stationary one-way model. Efficiency fluctuations can reverse it. Spatial averaging can also reverse the sign while all local slopes stay negative. Neither transition scale follows independently from the available inputs.

* [PI synthesis and assessment](directions234_exploration/SYNTHESIS.pdf) · [Markdown](directions234_exploration/SYNTHESIS.md)
* [2 · Molecular gas supply](directions234_exploration/direction2/direction2.pdf) · [Markdown](directions234_exploration/direction2/direction2.md)
* [3 · Resolved inversion and Paper I ranks](directions234_exploration/direction3/direction3.pdf) · [Markdown](directions234_exploration/direction3/direction3.md)
* [4 · Integrated inversion and spatial averaging](directions234_exploration/direction4/direction4.pdf) · [Markdown](directions234_exploration/direction4/direction4.md)
* [Reproduction instructions](directions234_exploration/REPRODUCE.md) · [Research reports, reviews and stopping point](directions234_exploration/HANDOFF.md)

## Direction 1 · Final consolidation · 29 December 2026

**The environmental response of gas-phase metallicity in Virgo spirals** · [Research note](direction1_consolidation/direction1.md) · [Typeset PDF](direction1_consolidation/direction1.pdf) · [One page for Barbara and Luca](direction1_consolidation/discussion.pdf) · [Summary source](direction1_consolidation/discussion.md)

**Can the SFR fall while metallicity hardly changes?** Yes, under identifiable conditions. Exact constancy with positive production and supply requires a special initial gas ratio and abundance. A finite tolerance allows a range of chemical contrasts. In one matched pair at 1 Gyr, stripping adds 0.315 dex of SFR suppression and 0.049 dex of enrichment relative to starvation. The stripped region has enriched by 0.142 dex since onset. Lowering the supplied metal fraction from 95% to 50% of the initial value raises the matched enrichment to 0.127 dex. The duration, initial gas imbalance and prompt yield matter. The frequency of these conditions in Virgo remains unknown.

**Which spatial signal survives?** Nearly equal shifts in the mean can accompany opposite changes in gradient, scatter and fixed-radius covariance. Injections into pre-peak maps retain a 0.029 dex aligned abundance contrast but only 0.0035 dex of the ideal 0.0168 dex scatter increase. A directional test needs independent H I evidence for the side losing supply and surviving H II emission on both sides. NGC 4654 shows why compression alone is ambiguous.

**Paper III should first predict the effect of the changing H II footprint.** In the current 30-galaxy sample, the median fraction of reliable area with strict O3N2 measurements falls from 36.1% through 28.6% to 3.0% across inferred stages. Giving NGC 4254 the post-peak radial coverage raises the integrated estimate by 0.010 dex with M13 and 0.036 dex with D16 while preserving every local line ratio. Test for a remaining difference on matched support, giving each galaxy equal weight. Matched controls are scarce. These feasibility tests establish no population enrichment or stripping age.

[Reproduce the analysis](direction1_consolidation/REPRODUCE.md) · [Scripts](direction1_consolidation/scripts/) · [Seven figures](direction1_consolidation/figures/) · [Results tables](direction1_consolidation/tables/) · [Input inventory](direction1_consolidation/tables/inputs.csv) · [Per-galaxy coverage](direction1_consolidation/tables/coverage.csv) · [Numerical checks](direction1_consolidation/tables/verification.csv)

The theoretical consolidation closes Direction 1. The observational tests remain proposals for Paper III. The other three directions and the diagnostic methods in calculations 6–7 remain separate.

## Programme and earlier analytical notes

**Original programme** · [Four directions for analytical work, 19 December 2026](20261219%20MAUVE%20Bathtub%20Model.md) · [PDF](20261219%20MAUVE%20Bathtub%20Model.pdf) · [Original discussion](https://chatgpt.com/c/6b1cd2dd-f3b0-83ec-aea5-be38f8d5d1f0)

Can the gas cycle in a single region explain how metallicity responds to stripping, why its correlation with star formation changes sign across a disc, and how that sign changes when we integrate over a galaxy?

**Direction 1 · 22 December 2026** · [Gas-phase metallicity after H I stripping](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md) · [PDF](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.pdf) · [Figure](assets/20261222_direction1/trajectories.png) · [Verification script](assets/20261222_direction1/verify_and_plot.py)

The first calculation combines the [Paper I metal budget, §4](../MAUVE%20Rongjun%20Zgas-Sigma_SFR%20paper/MAUVE_Rongjun_Zgas_Sigma_SFR_paper.pdf) with the 20 October Paper II gas histories. Equations (10), (11) and (13) give the abundance for unequal removal rates, equal rates and zero supply, with arbitrary initial gas columns and enrichment. Sections 6–10 derive how much initial enrichment survives, when the abundance stays constant as star formation fades and which extremum comes first. Sections 11–12 compare stripping with starvation alone.

**Direction 1 · Spatial evolution · 22 December 2026** · [Spatial metallicity evolution under H I stripping](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md) · [PDF](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.pdf) · [Two discs](assets/20261222_spatial_metallicity/spatial_response.png) · [Metal and molecular columns](assets/20261222_spatial_metallicity/metal_columns.png) · [Verification script](assets/20261222_spatial_metallicity/verify_spatial.py)

Both calculations use $\Sigma_Z$ for the metal mass surface density in the star-forming reservoir. Equations (9)–(10), (16) and (18) of the spatial note give the radial gradient, azimuthal variance and local metallicity–SFR covariance for arbitrary initial maps. Equations (26)–(31) isolate the first changes due to stripping. Equation (34) bounds the covariance when only the stripping rate varies around a ring and the supply starts no richer than the molecular gas. Figure 1 shows how initial chemical structure can reverse all three spatial responses. Figure 2 compares variations in the stripping rate with variations in the initial H I column.

**Direction 1 · Timing · 22 December 2026** · [When does the metallicity scatter peak?](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.md) · [PDF](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.pdf) · [Disc A and remaining star formation](assets/20261222_metallicity_peaks/disc_a_timing.png) · [Reversed ordering](assets/20261222_metallicity_peaks/three_rates.png) · [Verification script](assets/20261222_metallicity_peaks/verify_peaks.py)

Equations (10) and (13) give the two timing conditions with arbitrary initial maps. Sections 5–8 prove that the covariance minimum follows the scatter maximum in a ring with two stripping rates, common positive gas columns and yield, supply initially no richer than the molecular gas and faster H I removal throughout. Sections 9–12 show all three orderings and how much star formation remains. Equation (43) gives limiting time estimates under the assumptions in §§13–14. Section 18 identifies when a finite ring has no finite covariance minimum.

**Direction 1 · Chemical visibility · 22 December 2026** · [How long are the chemical signatures visible?](20261222%20Observable%20lifetime%20of%20chemical%20signatures%20under%20HI%20stripping.md) · [PDF](20261222%20Observable%20lifetime%20of%20chemical%20signatures%20under%20HI%20stripping.pdf) · [Observable intervals](assets/20261222_chemical_visibility/visibility_windows.png) · [Old stellar column](assets/20261222_chemical_visibility/old_stellar_column.png) · [Selected area and total Hα](assets/20261222_chemical_visibility/selected_moments.png) · [Verification script](assets/20261222_chemical_visibility/verify_visibility.py)

Sections 1–8 derive entry and exit under the Paper II young-star and HOLMES model, including an initial SFR rise. Sections 9–11 compare the two chemical extrema with line detection and complete H II coverage in the synthetic Disc A ring. Sections 12–14 add a conditional precision calculation. Sections 15–17 separate the effects of incomplete coverage, total Hα as an SFR tracer and excitation on the metallicity diagnostic. The fixed component spectra alone leave the lifetime of a measurable abundance signal undetermined.

**Direction 1 · Covariance and excitation · 22 December 2026** · [What drives the metallicity–SFR covariance?](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md) · [PDF](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.pdf) · [Identical O3N2 and Hα](assets/20261222_covariance_separation/same_observables.png) · [Leakage bounds](assets/20261222_covariance_separation/leakage_bounds.png) · [Covariance contributions and coverage](assets/20261222_covariance_separation/covariance_budget.png) · [Verification script](assets/20261222_covariance_separation/verify_separation.py)

Equations (3), (9), (16) and (19) distinguish a physical change due to H I stripping from changes in how the lines trace metallicity and SFR. Sections 8–10 derive a local two-ratio estimate and a finite inversion for an illustrative spectral response. Sections 11–12 show why the same O3N2 and Hα can hide opposite signs and how to bound the physical covariance with uncertain leakage. Sections 13–19 derive the early time dependence and test the separate effects of excitation, inherited structure, spatial selection and shared errors.

**Direction 1 · Metallicity estimator · 22 December 2026** · [An excitation-insensitive metallicity estimator for MUSE](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md) · [PDF](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.pdf) · [Disc A](assets/20261222_muse_estimator/mixture_test.png) · [Shared errors](assets/20261222_muse_estimator/precision.png) · [MAUVE coverage](assets/20261222_muse_estimator/muse_support.png) · [Galaxy counts](assets/20261222_muse_estimator/muse_support.csv) · [Estimators](assets/20261222_muse_estimator/muse_estimator.py) · [Verification script](assets/20261222_muse_estimator/verify_estimator.py) · [Line availability script](assets/20261222_muse_estimator/check_muse_support.py)

Equations (10)–(15) eliminate the HOLMES and leaked young-star light fractions at each trial composition without imposing initial equilibrium. Equations (29)–(30) give local weights for calibrated spectra. Equations (22) and (32) use illustrative responses. Only 43.9 per cent of Paper II spaxels passing all six individual line cuts have central ratios inside that example at any composition. Sections 14–18 derive how [O I] can test the predicted spectrum and how shared Balmer errors enter the covariance. Sections 19–22 give the MAUVE measurements, calibration requirements and reproduction steps.

**Direction 1 · Identifiability and review · 22 December 2026** · [When can MUSE separate the four quantities?](20261222%20When%20MUSE%20can%20separate%20metallicity%2C%20ionization%20parameter%2C%20HOLMES%20and%20leakage.md) · [PDF](20261222%20When%20MUSE%20can%20separate%20metallicity%2C%20ionization%20parameter%2C%20HOLMES%20and%20leakage.pdf) · [Two solutions](assets/20261222_muse_identifiability/two_solutions.png) · [Density](assets/20261222_muse_identifiability/density.png) · [Light fractions](assets/20261222_muse_identifiability/fading.png) · [Galaxy counts](assets/20261222_muse_identifiability/doublet_support.csv) · [Verification](assets/20261222_muse_identifiability/verify_identifiability.py) · [Read-only selection](assets/20261222_muse_identifiability/check_doublet_support.py)

Equations (11)–(15) eliminate the two fractions of light for each candidate composition and compact H II ionization parameter. Equation (23) tests whether their effects can be separated locally. Sections 12–13 give two solutions with identical ratios and opposite possible covariance signs in a controlled example. Sections 14–20 examine the stellar constraint, the [S II] doublet, the MAUVE measurements and time-dependent sensitivity.

**Review of the seven calculations.** Sections 21–22 on pages 22–23 of the seventh note bring the seven calculations together. A stripping interpretation needs a matched comparison under starvation alone, a known spatial selection and a check that all acceptable spectral solutions support the claimed chemical result. The examples do not assign stripping ages or corrected metal mass fractions to MAUVE galaxies.

For new derivations, write out the physical quantities, derivatives and fractions in full. Show substitutions on separate lines and define each assumption where it enters.

## Project guide

The project starts with the December working note. The three groups below contain 15 earlier notes and 14 companion PDFs. Each title opens its local Markdown copy. The 28 October 2025 fragment was only available in Markdown.

| Group | Contents | Location |
|---|---|---|
| A | Five core derivations and reviews, organised by the four questions below | Alongside the December note |
| B | Five early calculations leading to Paper I | [Early derivations](early_derivations/) |
| C | Five extensions covering disc structure, pressure and gas loss | [References](references/) |

## Group A · Core theory and the four research questions

### 1. How does the environment change the abundance?

**[20 October 2026 · Paper II gas evolution and fading emission lines](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md) · [PDF](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.pdf)**

Sections 2–3 solve for atomic gas, molecular gas and star formation after external supply stops. Stripping acts directly on the atomic gas alone. Use this as the baseline to ask when star formation can fade with little chemical change.

### 2. Can we infer the molecular gas supply rate?

**[31 August 2026 · Molecular gas supply and observational inference](20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md) · [PDF](20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.pdf)**

Sections 2, 5 and 9 separate formation, dissociation and net supply. Start with two regions that have the same molecular column. Which additional measurement would order their present supply rates? What would set the absolute rates?

### 3. What sets the stellar surface density of the resolved inversion?

**[9 November 2025 · The origin of the correlation between metallicity and star formation rate](20251109%20The%20origin%20of%20correlation%20between%20metallicity%20and%20SFR.md) · [PDF](20251109%20The%20origin%20of%20correlation%20between%20metallicity%20and%20SFR.pdf)**

The original derivation separates the abundance that would give zero instantaneous change from the abundance the gas actually reaches. Use its time response to revisit the sign of the correlation at fixed stellar surface density.

**[13 August 2026 · Analytical models of the fundamental metallicity relation](20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md) · [PDF](20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.pdf)**

Sections 6 and 8–10 compare supply and efficiency fluctuations and connect local and integrated models. A change in which fluctuation dominates can reverse the sign. Predicting the density of the crossing still requires a physical dependence on stellar surface density.

### 4. What sets the integrated inversion mass and scatter?

**[31 August 2026 · Gas flow and the high-mass inversion](20260831_FMR_Derivation_and_High_Mass_Inversion.md) · [PDF](20260831_FMR_Derivation_and_High_Mass_Inversion.pdf)**

Sections 3–4 and 7 derive the single-reservoir solution and its sign at fixed final stellar mass. Compare it with the two-zone calculation in §4.2 of the December note. Which weights and correlations between regions allow a local sign change to survive integration?

## Group B · Early derivations

The October and November 2025 calculations trace the assumptions behind Paper I. The 9 November synthesis appears in Group A.

| Note | What to recover |
|---|---|
| [26 October · Offset relation](early_derivations/20251026%20Offset%20Relation%20Derivation.md) · [PDF](early_derivations/20251026%20Offset%20Relation%20Derivation.pdf) | The equilibrium approximation behind the abundance offsets. |
| [27 October · Numerical bathtub](early_derivations/20251027%20Numerical%20Bathtub.md) · [PDF](early_derivations/20251027%20Numerical%20Bathtub.pdf) | Constant and sinusoidal inputs for testing an analytical solution. |
| [28 October · Bathtub fragment](early_derivations/20251028%20Bathtub.md) | An unfinished restatement of the gas and metal budgets. |
| [2 November · Anticorrelation in the Dayal, Ferrara and Dunlop model](early_derivations/20251102%20Only%20Anticorrelation%20in%20DFD13.md) · [PDF](early_derivations/20251102%20Only%20Anticorrelation%20in%20DFD13.pdf) | Which assumptions tie inflow to star formation? The closing question concerns comparisons at fixed stellar mass. |
| [5 November · Metallicity perturbations](early_derivations/20251105%20Derivation%20of%20Metallicity%20Perturbation%20Without%20Equilibrium%20Assumption.md) · [PDF](early_derivations/20251105%20Derivation%20of%20Metallicity%20Perturbation%20Without%20Equilibrium%20Assumption.pdf) | The derivation retains the time derivative initially. Step 6 uses a quasi-equilibrium approximation for the offsets. |

## Group C · Analytical extensions

| Note | Where it helps |
|---|---|
| [6 June 2026 · Carton formalism, part 3](references/20260606%20Analytic%20Local%20Metallicity%20Models%20and%20the%20Carton%202015%20Formalism%203.md) · [PDF](references/20260606%20Analytic%20Local%20Metallicity%20Models%20and%20the%20Carton%202015%20Formalism%203.pdf) | Connect a disc profile to the mean abundance relation and distinguish that relation from the MAUVE residuals. |
| [7 June 2026 · Total galaxy properties](references/20260607%20Total%20property%20in%20rMZR%20and%20rFMR.md) · [PDF](references/20260607%20Total%20property%20in%20rMZR%20and%20rFMR.pdf) | Examine how the stellar mass of the host might enter a resolved relation. |
| [30 August 2026 · Ram pressure and local star formation](references/20260830_RPS_Local_Star_Formation_Theory_and_Toy_Models.md) · [PDF](references/20260830_RPS_Local_Star_Formation_Theory_and_Toy_Models.pdf) | Sections 8–9 introduce pressure, gas removal and a time-dependent pulse. |
| [29 September 2026 · Detailed gas and emission-line derivation](references/20260929_Detailed_Resolved_Gas_and_Emission_Line_Derivation.md) · [PDF](references/20260929_Detailed_Resolved_Gas_and_Emission_Line_Derivation.pdf) | Sections 2.3–2.4 allow direct molecular gas loss and rates that vary along the orbit. |
| [2 October 2026 · Model 0](references/20261002_Model0_Gas_Fading_and_HOLMES_Derivation.md) · [PDF](references/20261002_Model0_Gas_Fading_and_HOLMES_Derivation.pdf) | Appendix I checks equal rates and the initial response of star formation to changes in atomic supply. |

## Figures and calculations

- The December note uses [the stripping figure](20261219_bathtub_figures/stripping.png). The [main assets folder](assets/) holds the [November 2025 figures](assets/20251102_DFD13/), the [13 August model figure](assets/20260813_FMR_driver_competition_toy_model.png) and [scan](assets/20260813_FMR_driver_competition_scan.csv), the [high-mass inversion calculation](assets/20260831_fmr_derivation/) and the [molecular supply calculation](assets/20260831_molecular_gas_supply/).
- Group C keeps its [supporting files](references/assets/) beside the notes so relative links inside the original PDFs still resolve. These include the [pressure models](references/assets/20260830_rps_sf/), [shared line profiles](references/assets/20260914_resolved_RPS_academic_model/), [September gas model](references/assets/20260929_detailed_gas_line_derivation/), [October gas and emission-line model](references/assets/20261002_Model0_Derivation/) and [atomic gas asymmetry calculation](references/assets/20261003_Atomic_Spatial_Response/).
- The two June notes are in Chinese. Their Markdown copies use the numbered citation links from the corresponding PDFs. A Markdown viewer with Mermaid support can render their three flowcharts.

## Related work in MAUVE

Keep the manuscript and its earlier versions with Paper I. The [July 2025 review](../20250709%20The%20Self-Regulation%20Model%20and%20the%20Fundamental%20Metallicity%20Relation%20in%20Galaxies.md), [PhD proposal](../Rongjun_PhD_Research_Proposal.pdf) and [presentation](../Rongjun_rFMR_Virgo_Mauve_Presentation.pdf) give the background. The [2 June turnover plots](../20260602%20Turnover%20Galaxies%20in%20OH%20SFR%20Space.md) and [8 December integrated comparison](../20261208%20GM%20Be%20There%20Or%20Be%20Square.md) are observational checks. Neither determines the inversion scale analytically.

The [23 August stripping derivation](../20260823%20Finite-Thickness%20Arbitrary-Orientation%20Ram%20Pressure%20Stripping%20-%20Full%20Derivation.md) and the [December integrated notebook](../../further/20261208_initial_check_integrated_MZR.ipynb) remain in the wider ICRAR workspace. The September and October scripts also check original inputs there before running.

The project copies were assembled on 22 December 2026. The original notes remain in [MAUVE](../). The PDFs retain their original contents and links. The consolidation reran the seven December verification scripts without regenerating their archived figures. All new calculations are in [direction1_consolidation](direction1_consolidation/).
