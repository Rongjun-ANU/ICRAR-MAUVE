# Can one gas cycle explain both metallicity inversions?

### PI synthesis  /  MAUVE Directions 2–4  /  29 December 2026

**Yes, as a physical possibility. The present observations and conservation laws do not select a common origin or either numerical transition independently.** We can now test the connection without first constructing a map of the instantaneous supply.

## 1   The common physical result

Let $G$ be molecular gas column, $S$ the SFR surface density, $\Phi$ one-way supply and $Z$ linear oxygen fraction. Let the input fraction $Z_\Phi$, oxygen yield $y$ per mass locked, prompt return $R$ and loss coefficient $a=1-R+\eta$ be common. Define $K=y(1-R)/a$ and $U=G(Z-Z_\Phi)/K$. Subtracting the oxygen carried at the input composition from the total oxygen budget gives

$$
\dot G=\Phi-aS,\qquad
\dot U=aS(1-U/G).
\tag{1}
$$

The input cancels from the second equation. Oxygen in excess of the donor composition records the discrepancy between the present gas and its history. Three consequences follow.

**Supply.** A full stationary population has $\mathbb E[\Phi\mid G]=a\,\mathbb E[S\mid G]$. Oxygen extends this to conditional means at specified $G,U$ through Direction 2 equation (16). Neither mean assigns a rate to an individual region. Two histories with the same initial and final states and the same recent mean SFR have present supply rates differing by a factor of three.

**Local sign.** Around balance define $g,s,e$ as log fluctuations of $G,S,S/G$, and $z=\delta Z/K$. Stationarity gives $\operatorname{Cov}(z,s)=\operatorname{Cov}(z,e)-\operatorname{Var}(z)$. This is a sign test with no supply map. Efficiency fluctuations must overcome a definite negative gas contribution. Even perfect instantaneous measurements of the two drivers leave their temporal phase free.

**Integrated sign.** Summing (1) makes the SFR-weighted abundance determine how fast the total excess oxygen mass changes. The mass-weighted abundance differs from it by an efficiency–abundance covariance. Fluctuations can also cancel on summation. In a four-zone test, local slopes of $-1/6$ give an integrated slope of $+1/6$ when efficiency is coherent, but $-7/18$ when supply is coherent.

The yield, phase and mixing hypotheses matter. Reverse exchange makes gross input the dilution term while net input sets molecular growth.

<!-- page -->

## 2   What survives numerical comparison?

### The resolved scale

[Paper I, Figure 5](https://arxiv.org/pdf/2605.31412#page=11) contains an upward sign change. Its archived curve crosses at 7.578 by straight-line interpolation. Current extended products give 7.599 using the pooled plotting code. Requiring two secure H II flags moves it to 7.404. The first two numbers locate drawn segments, with no implication of millidex precision.

The independent atomic-to-molecular transition is a tempting dimensional anchor. In the PI conversion-clock model it maximizes the negative response. Equal driver amplitudes give a formal upward root at 9.984, far outside the intended comparison. In a separate dynamical-clock calculation a rapid-cycling model crosses at **7.872 in the wrong direction**. The other baseline trials have no crossing over 7–9.

The retained and later-supplied components can produce the observed direction during a finite episode. The December exchange-symmetry theorem is correct. Its symmetric factors become identical in an unselected stationary ensemble with common survival, so the abundance rank then degenerates. A finite starting event or a different distribution is essential.

### The integrated scale

With constant inflow from empty reservoirs a rising SFR implies $T>M_\star/[(1-R)\psi]$. At log stellar mass 10.5 the independent gas-population reference requires over **45 Gyr**. A formal wind-driven crossing at 10.352 also fails the age test. Relaxing the inflow history gives sharp oxygen bounds, but the mean age of the surviving gas remains free.

![Conditional propagation of the local scale](figures/geometry.png)

**Figure 1.** The baseline exponential disc with equal physical slope amplitudes and no baseline abundance contrast gives 9.555–10.267 for a local input of 7.75, or 9.983–10.695 for 8.00. The limits are independent patches and coherent forcing. The dotted global comparison comes after fixing the model. The local threshold, amplitude ratio and spatial covariance all remain material. These are conditional bounds for this family.

<!-- page -->

## 3   Assessment of the thirteen targets

**E** means ESTABLISHED. **C** means ESTABLISHED UNDER EXPLICIT CONDITIONS. **P** means PARTIALLY RESOLVED. **N** means NOT IDENTIFIABLE UNDER THE CURRENT ASSUMPTIONS. **O** means OPEN. Each equation number refers to the corresponding direction's note. Conditional mechanisms describe sufficient physics. Evidence that a mechanism operates in the sample is a separate question.

### Direction 2  /  Present molecular supply

| Target | Status | Decisive result |
|---|:---:|---|
| 2.1 Absolute local rate | N | Equations (11)–(12), same endpoints and rates 3 and 9 |
| 2.2 Spatial variation | N | Swap histories in §4. Equations (9)–(10) need shared inputs |
| 2.3 Ordering or bounds | C | Equations (13)–(14) separate independently timed regions |

No unconditional finite upper limit exists for an interior snapshot with arbitrarily short exposure. A known temporal shape and independent SFR moment suffice under (8). Equation (16) identifies population moments under stationarity.

### Direction 3  /  Resolved reversal

| Target | Status | Decisive result |
|---|:---:|---|
| 3.1 Negative branch | C | Equation (8), fixed efficiency with chemical fluctuations |
| 3.2 Positive branch | C | Equations (8) and (19), efficiency or retained gas |
| 3.3 Analytical condition | C | Equations (6) and (21), lag covariance or rank criterion |
| 3.4 Numerical density | N | Equation (12) reverses sign with identical driver maps in law |
| 3.5 Paper I statistic | P | §§12–13 recover the curve and quantify selection dependence |

The missing step is a prediction of the selected joint distribution. A Gaussian rank formula does not by itself predict the ranks of a mixture of hosts.

### Direction 4  /  Integrated reversal

| Target | Status | Decisive result |
|---|:---:|---|
| 4.1 Negative branch | C | Equations (3)–(5) and ordered gas distributions |
| 4.2 Positive branch | C | Equations (6), (10), (14) and (22) allow distinct causes |
| 4.3 Analytical condition | C | Equation (14) includes redistribution and covariance |
| 4.4 Numerical mass | N | Equations (7), (9), (17) and (19) leave no unique scale |
| 4.5 Local to global | P | Conditional transfer works. Equation (22) breaks necessity |

The two inversions can coexist or separate. A fixed-mass integrated regression under matched selection is needed to assess which explanation applies to real galaxies.

<!-- page -->

## 4   The next decision

### Which problem is closest to a predictive theory?

**Direction 3 is closest to an independent sign prediction.** Under independent exponentially correlated forcing, the molecular column and SFR covariance matrix fixes the efficiency response and the supply contribution to gas variance. Only the supply coherence time relative to replenishment remains in the sign test. The more general model needs a lag-weighted covariance. Direction 4 offers the strongest numerical transfer conditional on a local measurement.

### The first three observational tests

**1. Predict the local sign before examining oxygen.** Match MUSE and ALMA beams. Use an oxygen-independent CO conversion in the primary test, estimate shared noise and retain non-detections. Measure the gas–SFR covariance and efficiency variance at fixed stellar density. Infer the supply coherence time required by Direction 3 equation (14). Compare with independently motivated clocks. MeerKAT can test phase balance after convolution to the H I beam. A phase ratio alone supplies no clock.

**2. Test whether the same regions carry the inversion.** Compare the nominal and secure H II masks, both O3N2 prescriptions and the nitrogen–sulphur diagnostic on common support. Repeat at common physical resolution. In NGC 4654 only 33 of 162 eligible CO centres have at least 90% strict optical beam weight. A chemical cut can omit most of the gas sample. Estimate population uncertainty with galaxies as independent units.

**3. Test the spatial prediction on spectra.** Measure the high-density SFR fraction and how it covaries with total SFR at fixed mass. Sum line fluxes in matched apertures. In NGC 4254 reversing the imposed radial redistribution at fixed local ratios gives slopes of $\pm0.0144$ with M13 and $\pm0.0433$ with D16. Check that any physical explanation predicts the remaining signal after this control. The [reported integrated sign](https://arxiv.org/html/2608.24826v1#S4) depends on sample and diagnostic.

### Priority and potential papers

The priority is to constrain **the lag of molecular gas relative to present star formation as a function of stellar density**. First establish whether the gas-only inequality can exclude plausible clocks. An ensemble of single-epoch observations does not directly measure temporal lag.

A theoretical paper could develop conditional supply recovery, the stationary covariance identities and the limits on transferring a local response to a disc. An observational paper could test rank selection, gas covariance and fixed-spectrum redistribution together, with a larger matched sample for the integrated population claim. These are candidate contributions subject to a focused novelty check. The present round ends here.
