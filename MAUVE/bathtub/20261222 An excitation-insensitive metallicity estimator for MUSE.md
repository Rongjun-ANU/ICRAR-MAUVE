# An excitation-insensitive metallicity estimator for MUSE

**MAUVE · Direction 1** | Analytical working note | 22 December 2026

## What the three ratios can tell us

A region can move in both BPT diagrams as its H II regions fade, even if its gas composition stays the same. Can we measure the change in metallicity that survives after allowing both the contribution from hot low-mass evolved stars (HOLMES) and the fraction of young photons absorbed outside compact H II regions to change?

**Yes, conditional on the spectra of the three components.** At any trial gas-phase metal mass fraction, mixing the three spectra fills a triangle in the space of three linear line ratios. A change in either light fraction moves a point along the plane of that triangle. The part of the spectral change perpendicular to the plane measures metallicity if the plane moves in that direction as the composition changes.

This gives two estimators.

- **For finite changes**, vary the trial metallicity until the measured point lies in the triangle. Equations (10)–(14) give the construction and the test for a unique local solution. Equations (21)–(23) give a closed solution for the example in the [previous note](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md).
- **For small changes**, combine the three log line ratios so that each of the two changes in excitation has zero first derivative. The coefficients depend on the spectrum at which we evaluate them. An optional fourth ratio can test the predicted spectrum or improve the precision.

**The main observational result** concerns where the estimator is applicable. Of 2,043,376 Paper II spaxels passing the six individual line cuts, only 43.9 per cent have central ratios inside the illustrative family at any metallicity. At a signal-to-noise ratio of at least ten in every line the fraction is 44.9 per cent. These counts test the adopted spectra. They do not measure how much of the disc contains any particular ionizing source.

For MAUVE I would start with [N II]/Hα, the [S II] doublet over Hα and [O III]/Hβ. I would reserve [O I]/Hα for a prediction test wherever it can be measured. The numerical weights below illustrate the derivation. A calibrated relation between the component spectra and gas composition is still needed to measure $Z_{\mathrm{gas}}$.

## 1. Allow the gas and the metals to evolve from any initial state

### Step 1. Specify which metal fraction the lines should trace

Follow the local star-forming reservoir of [Paper I, §4](https://arxiv.org/html/2605.31412v1#S4) and the declining atomic supply of [Paper II](../../further/paper2.tex). In each area define

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)&=\frac{\Sigma_Z(t)}{\Sigma_{\mathrm{H_2}}(t)},\\
\Sigma_Z(0)&=Z_{\mathrm{gas}}(0)\Sigma_{\mathrm{H_2}}(0),\\
\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
 \exp\!\left[-\left(\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}}\right)t\right].
\end{aligned}
\tag{1}
$$

Here $\Sigma_Z$ is the mass of metals per unit area in the star-forming reservoir. We assume the line-emitting gas samples its composition. The last line uses constant conversion and stripping rates after external accretion stops. Each initial column, timescale and rate can vary with position. The spectral argument also works for other supply histories.

### Step 2. Subtract the gas losses from the metal losses

Use the promptly returned fraction $R$, outflow mass loading $\eta$, yield $y$ per unit mass locked up and supplied metal fraction $Z_\Phi$. With well-mixed losses,

$$
\begin{aligned}
\frac{d\Sigma_{\mathrm{H_2}}}{dt}
 &=\Sigma_\Phi-(1-R+\eta)\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{dep}}},\\
\frac{d\Sigma_Z}{dt}
 &=Z_\Phi\Sigma_\Phi+y(1-R)\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{dep}}}
 -(1-R+\eta)\frac{\Sigma_Z}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{2}
$$

Apply the product rule to $\Sigma_Z=Z_{\mathrm{gas}}\Sigma_{\mathrm{H_2}}$. Subtract $Z_{\mathrm{gas}}$ times the first line of (2) from the second. The two terms proportional to $(1-R+\eta)\Sigma_Z$ cancel.

$$
\begin{aligned}
\frac{dZ_{\mathrm{gas}}}{dt}
 &=\frac{1}{\Sigma_{\mathrm{H_2}}}\left(
 \frac{d\Sigma_Z}{dt}-Z_{\mathrm{gas}}\frac{d\Sigma_{\mathrm{H_2}}}{dt}\right)\\
 &=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
 +\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}(Z_\Phi-Z_{\mathrm{gas}}).
\end{aligned}
\tag{3}
$$

At onset, $\Sigma_\Phi/\Sigma_{\mathrm{H_2}}=\Sigma_{\mathrm{HI}}(0)/[\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)]$. Neither derivative in (2) nor the derivative in (3) has to vanish.

## 2. Separate the two ways the ionizing population changes

### Step 3. Measure the HOLMES contribution in Balmer light

In the [Paper II emission model](../../further/paper2.tex) let $C_\alpha$ convert young-star Hα luminosity to star formation rate, $q_{\mathrm{H,HOLMES}}$ give ionizing photons per unit time and old stellar mass, and $\epsilon_\alpha$ give Hα energy per absorbed ionizing photon. With local absorption and attenuation-corrected luminosity per unit area,

$$
\begin{aligned}
\mathcal L_\alpha^{\mathrm{young}}(t)&=\frac{\Sigma_{\mathrm{SFR}}(t)}{C_\alpha},\\
\mathcal L_\alpha^{\mathrm{HOLMES}}(t)&=\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}(t),\\
w_{\mathrm{HOLMES}}(t)&=\frac{\mathcal L_\alpha^{\mathrm{HOLMES}}(t)}
{\mathcal L_\alpha^{\mathrm{young}}(t)+\mathcal L_\alpha^{\mathrm{HOLMES}}(t)} .
\end{aligned}
\tag{4}
$$

At constant old luminosity and constant conversion factors, differentiating this fraction and substituting (2) gives

$$
\begin{aligned}
\frac{dw_{\mathrm{HOLMES}}}{dt}
 &=-w_{\mathrm{HOLMES}}(1-w_{\mathrm{HOLMES}})
 \frac{1}{\Sigma_{\mathrm{SFR}}}\frac{d\Sigma_{\mathrm{SFR}}}{dt}\\
 &=-w_{\mathrm{HOLMES}}(1-w_{\mathrm{HOLMES}})
 \left[\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
 -\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\right].
\end{aligned}
\tag{5}
$$

The old fraction can initially fall as star formation rises. Recombination physics in the conversion of photons to light imposes no initial chemical or gas equilibrium.

### Step 4. Split the young-star light

Use Paper II’s leakage extension to distinguish compact H II regions from gas ionized by leaked young photons absorbed within the area. Let $f_{\mathrm{leak}}$ be the fraction of **young** Balmer light from the second component. Its history is free. The fractions of **total** light are

$$
\begin{aligned}
w_{\mathrm{leak}}&=(1-w_{\mathrm{HOLMES}})f_{\mathrm{leak}},\\
w_{\mathrm{HII}}&=(1-w_{\mathrm{HOLMES}})(1-f_{\mathrm{leak}})\\
 &=1-w_{\mathrm{HOLMES}}-w_{\mathrm{leak}}.
\end{aligned}
\tag{6}
$$

Photons leaving the aperture or entering from elsewhere require a separate photon budget for the local SFR. The line-ratio mixture below only needs the fractions of light actually emitted within the aperture.

## 3. Mix the line fluxes before taking logarithms

### Step 5. Form three ratios from six observed lines

Use matched spatial resolution, apertures and velocities. Let $F$ denote the attenuation-corrected flux. In the notation below each named ratio refers to the full fraction on its right.

$$
\begin{aligned}
\mathcal R_{\mathrm{N2}}&=\frac{F_{[\mathrm{N\,II}]\,6583}}{F_{\mathrm{H}\alpha}},
&\mathcal R_{\mathrm{S2}}&=\frac{F_{[\mathrm{S\,II}]\,6716}+F_{[\mathrm{S\,II}]\,6731}}{F_{\mathrm{H}\alpha}},\\
\mathcal R_{\mathrm{O3}}&=\frac{F_{[\mathrm{O\,III}]\,5007}}{F_{\mathrm{H}\beta}},
&\mathcal R_{\mathrm{O1}}&=\frac{F_{[\mathrm{O\,I}]\,6300}}{F_{\mathrm{H}\alpha}}\quad\text{(optional)}.
\end{aligned}
\tag{7}
$$

The local FITS labels for 6731 and 5007 are SII6730 and OIII5006. The longer wavelength [N II] line is NII6583. N2 and O3 here are linear ratios. The empirical O3N2 index is $\log_{10}(\mathcal R_{\mathrm{O3}}/\mathcal R_{\mathrm{N2}})$.

### Step 6. Establish when the same fractions apply to every ratio

For each component assume the same intrinsic Hα/Hβ of 2.86 and use a common attenuation correction. Dividing each component Hα flux and the total by 2.86 preserves its fraction of Hβ. For example,

$$
\begin{aligned}
\frac{F_{\mathrm{H}\beta}^{\mathrm{HOLMES}}}{F_{\mathrm{H}\beta}}
&=\frac{F_{\mathrm{H}\alpha}^{\mathrm{HOLMES}}/2.86}{F_{\mathrm{H}\alpha}/2.86}
=w_{\mathrm{HOLMES}} .
\end{aligned}
\tag{8}
$$

Assume all components sample one composition. For each ratio in (7), divide the sum of the numerator fluxes by the sum of its Balmer fluxes. Substitute (6) and collect the terms multiplying each fraction.

$$
\begin{aligned}
\mathcal R_{\ell}^{\mathrm{mixed}}(t)
={}&\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}}(t))\\
&+w_{\mathrm{HOLMES}}(t)
 \left[\mathcal R_\ell^{\mathrm{HOLMES}}(Z_{\mathrm{gas}}(t))
 -\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}}(t))\right]\\
&+w_{\mathrm{leak}}(t)
 \left[\mathcal R_\ell^{\mathrm{leak}}(Z_{\mathrm{gas}}(t))
 -\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}}(t))\right].
\end{aligned}
\tag{9}
$$

Different intrinsic decrements or different attenuations break (8) in general. Then mix the component line fluxes including their own attenuation before constructing the ratios. The common triangle in (9) need no longer describe the measurements.

## 4. Eliminate both light fractions at a trial metallicity

### Step 7. Find which combination is unchanged by either source

At a trial value $Z_{\mathrm{trial}}$ read off the three ratios of each component from a spectral model. Every component ratio on this page is evaluated at that same trial value. Seek three coefficients whose weighted sum of the two differences in (9) vanishes separately. The first condition is

$$
\begin{aligned}
0={}&a_{\mathrm{N2}}\left(\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}\right)
 +a_{\mathrm{S2}}\left(\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}\right)\\
 &+a_{\mathrm{O3}}\left(\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}\right).
\end{aligned}
\tag{10}
$$

The second condition replaces HOLMES by leaked light in each term. Multiply (10) by the leaked O3 difference. Multiply the second condition by the HOLMES O3 difference and subtract. The O3 coefficient disappears. This fixes the relative N2 and S2 coefficients. Eliminate N2 in the same way to obtain the third coefficient.

### Step 8. Write all three coefficients explicitly

One common normalization of the result is

$$
\begin{aligned}
a_{\mathrm{N2}}={}&
 (\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{O3}}^{\mathrm{leak}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}})\\
 &-(\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}),\\[3pt]
a_{\mathrm{S2}}={}&
 (\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})\\
 &-(\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{O3}}^{\mathrm{leak}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}),\\[3pt]
a_{\mathrm{O3}}={}&
 (\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})\\
 &-(\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}).
\end{aligned}
\tag{11}
$$

Substitution in (10) produces six products. Each appears twice with opposite signs. The same cancellation holds for the second condition. This construction avoids dividing by a particular contrast, which may be zero.

When all three coefficients vanish, the two spectral differences are parallel or one vanishes. Only one independent excitation change, or none, is visible in these ratios. Remove the redundant change and test whether composition can still be measured. The two fractions cannot then be recovered independently from these three ratios.

## 5. Solve for the chemical composition

### Step 9. Use the plane through the three component spectra

Subtract the trial compact ratio from each measurement, multiply by (11) and add. Retain the dependence of the coefficients on trial metallicity. Define the signed residual by

$$
\begin{aligned}
\mathcal E(Z_{\mathrm{trial}})={}&
 a_{\mathrm{N2}}(Z_{\mathrm{trial}})
 [\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}(Z_{\mathrm{trial}})]\\
 &+a_{\mathrm{S2}}(Z_{\mathrm{trial}})
 [\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}(Z_{\mathrm{trial}})]\\
 &+a_{\mathrm{O3}}(Z_{\mathrm{trial}})
 [\mathcal R_{\mathrm{O3}}^{\mathrm{measured}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}(Z_{\mathrm{trial}})] .
\end{aligned}
\tag{12}
$$

For noiseless data at the true composition, (9) turns this expression into $w_{\mathrm{HOLMES}}$ times (10) plus $w_{\mathrm{leak}}$ times the other zero sum. Hence $\mathcal E(Z_{\mathrm{gas}})=0$ for **any** allowed fractions, including finite changes between observations.

### Step 10. Check that the point lies inside the triangle

Find all roots of (12) in the calibrated abundance interval. At each root choose two ratios with a nonzero two-by-two determinant. For example, using N2 and S2, multiply the N2 difference by the leaked S2 difference and subtract the S2 difference times the leaked N2 difference. Equation (11) gives

$$
\begin{aligned}
w_{\mathrm{HOLMES}}={}&
 \frac{(\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})}
 {a_{\mathrm{O3}}}\\
 &-\frac{(\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})}
 {a_{\mathrm{O3}}},\\
w_{\mathrm{leak}}={}&
 \frac{\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}
 -w_{\mathrm{HOLMES}}(\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})}
 {\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}}.
\end{aligned}
\tag{13}
$$

Use another row if the final denominator vanishes. Verify all three ratios, $w_{\mathrm{HOLMES}}\geq0$, $w_{\mathrm{leak}}\geq0$ and $w_{\mathrm{HOLMES}}+w_{\mathrm{leak}}\leq1$. A single feasible root gives $\widehat Z_{\mathrm{gas}}$. Multiple feasible roots give distinct possible compositions. No feasible root calls for an error and model check. A point outside the triangle should never be assigned the nearest noiseless composition by clipping its fractions.

## 6. Check the response to enrichment and to time

### Step 11. Differentiate the estimator, including its coefficients

Hold the observations fixed and differentiate (12) with respect to $\log_{10}Z_{\mathrm{trial}}$. To evaluate the coefficient derivatives, differentiate (10), which is zero at every trial composition. For the three ratios in (12),

$$
\begin{aligned}
&\sum_\ell
 \frac{da_\ell}{d\log_{10}Z_{\mathrm{trial}}}
 (\mathcal R_\ell^{\mathrm{HOLMES}}-\mathcal R_\ell^{\mathrm{HII}})\\
&\qquad=-\sum_\ell a_\ell
 \left(\frac{\partial\mathcal R_\ell^{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{trial}}}
 -\frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}Z_{\mathrm{trial}}}\right).
\end{aligned}
$$

Repeat for leakage. At a feasible root insert both identities into the derivative of (12), using (9) for the measured differences. The result is

$$
\begin{aligned}
\left.\frac{d\mathcal E}{d\log_{10}Z_{\mathrm{trial}}}\right|_{Z_{\mathrm{gas}}}
=-\sum_\ell a_\ell\Bigg[&
 w_{\mathrm{HII}}\frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 +w_{\mathrm{HOLMES}}\frac{\partial\mathcal R_\ell^{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
 &+w_{\mathrm{leak}}\frac{\partial\mathcal R_\ell^{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}\Bigg].
\end{aligned}
\tag{14}
$$

A nonzero derivative makes the root locally unique. When changing the composition moves the spectrum along the mixing plane, the derivative vanishes. The fixed spectra in Paper II have no abundance derivative at all. The gas equations alone cannot supply these missing spectral derivatives.

### Step 12. Follow the same root as the gas evolves

In (12) the changing observations add $\sum_\ell a_\ell\,d\mathcal R_\ell^{\mathrm{mixed}}/dt$. Differentiate (9). All terms multiplying $dw_{\mathrm{HOLMES}}/dt$ and $dw_{\mathrm{leak}}/dt$ vanish by (10) and its leakage counterpart. What remains is minus (14) times $d\log_{10}Z_{\mathrm{gas}}/dt$. Set the total derivative of the residual to zero and divide by the nonzero derivative in (14).

$$
\boxed{\begin{aligned}
\frac{d\log_{10}\widehat Z_{\mathrm{gas}}}{dt}
&=\frac{d\log_{10} Z_{\mathrm{gas}}}{dt}\\
&=\frac{1}{Z_{\mathrm{gas}}\ln(10)}
 \left[\frac{y(1-R)}{\tau_{\mathrm{dep}}}
 +\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}(Z_\Phi-Z_{\mathrm{gas}})\right].
\end{aligned}}
\tag{15}
$$

This is a statement about a smooth, correctly calibrated, noiseless branch. It holds even when excitation and composition change together after stripping.

## 7. Work through the earlier spectral example

### Step 13. Specify all the composition responses

Use the [4 October emission notebook](../../further/20261004_Numerical_Simple_Gas_Fading_and_BPT_Model.ipynb) for the young and HOLMES spectra at the reference point. Interpret the young spectrum as the compact H II component. The [previous calculation, §9](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md) adds an illustrative spectrum for leaked radiation and places the reference at $Z_{\mathrm{gas}}=0.014$. Adopt its three compact ratios,

$$
\begin{aligned}
\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})
 &=10^{-1}\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{1/0.428},\\
\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})
 &=10^{-1.2}\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{1/0.428},\\
\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}(Z_{\mathrm{gas}})
 &=10^{-0.5}\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{-1/0.428}.
\end{aligned}
\tag{16}
$$

The choice $0.428=2\times0.214$ makes the diagnostic with the [Marino et al. (2013) O3N2 slope](https://repositorio.uam.es/bitstream/handle/10486/662692/o3n2_marino_aa_2013.pdf#page=6) respond one for one to $\log_{10}Z_{\mathrm{gas}}$ for the compact component by construction. Their H II region calibration concerns an elemental abundance and spans $-1.1<\mathrm{O3N2}<1.7$. The proportionality to a total gas-phase metal fraction and all three individual slopes in (16) are assumptions of this experiment.

### Step 14. Divide by the compact ratio at the current composition

Take the HOLMES ratios to be $10^{1.25}$, $10^{1.40}$ and $10$ times the corresponding compact ratios. For leaked radiation use factors $1.8$, $4$ and $1.2$. Hold those factors fixed with composition. Divide each line of (9) by its compact prediction and subtract one.

$$
\begin{aligned}
\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}}{\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}-1
 &=(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}},\\
\frac{\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}}{\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}-1
 &=(10^{1.40}-1)w_{\mathrm{HOLMES}}+3w_{\mathrm{leak}},\\
\frac{\mathcal R_{\mathrm{O3}}^{\mathrm{measured}}}{\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}-1
 &=9w_{\mathrm{HOLMES}}+0.2w_{\mathrm{leak}} .
\end{aligned}
\tag{17}
$$

The right sides now depend only on the light fractions. This special choice allows us to eliminate them before solving explicitly for the composition.

## 8. Derive a closed solution from the three measured ratios

### Step 15. Multiply each line of (17) and add

Apply (11) to the normalized differences of (17). The three multipliers in line order are

$$
\begin{aligned}
(10^{1.40}-1)\times0.2-9\times3 &=-22.176227137,\\
9\times0.8-(10^{1.25}-1)\times0.2 &=3.843441180,\\
(10^{1.25}-1)\times3-(10^{1.40}-1)\times0.8 &=31.053290849 .
\end{aligned}
\tag{18}
$$

The displayed numbers are rounded. The sum of the three right sides of (17) with these multipliers vanishes. Move the three constant terms on the left to the right. In (19)–(24), each ratio without a superscript denotes the measured value in (7).

$$
\begin{aligned}
&-22.176227137\frac{\mathcal R_{\mathrm{N2}}}{\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}
+3.843441180\frac{\mathcal R_{\mathrm{S2}}}{\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}\\
&\qquad+31.053290849\frac{\mathcal R_{\mathrm{O3}}}{\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}(Z_{\mathrm{gas}})}
=12.720504892 .
\end{aligned}
\tag{19}
$$

### Step 16. Substitute the compact predictions and clear the fractions

Insert (16) and multiply through by $(Z_{\mathrm{gas}}/0.014)^{1/0.428}$. The first two powers cancel and the O3 term acquires twice the exponent.

$$
\begin{aligned}
&\frac{31.053290849}{10^{-0.5}}\mathcal R_{\mathrm{O3}}
 \left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{2/0.428}
 -12.720504892\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{1/0.428}\\
&\qquad-\frac{22.176227137}{10^{-1}}\mathcal R_{\mathrm{N2}}
 +\frac{3.843441180}{10^{-1.2}}\mathcal R_{\mathrm{S2}}=0 .
\end{aligned}
\tag{20}
$$

Divide by $31.053290849/10^{-0.5}$ to obtain a quadratic in the positive power of metallicity.

$$
\begin{aligned}
&\mathcal R_{\mathrm{O3}}\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{2/0.428}
 -0.1295378601\left(\frac{Z_{\mathrm{gas}}}{0.014}\right)^{1/0.428}\\
&\qquad-2.2582916575\,\mathcal R_{\mathrm{N2}}
 +0.6203154641\,\mathcal R_{\mathrm{S2}}=0 .
\end{aligned}
\tag{21}
$$

The plus sign on the S2 term is essential. S2 rises particularly rapidly in the illustrative leaked spectrum. It supplies information about changes in the young-star component that O3N2 discards.

## 9. Choose the root and test whether a mixture exists

### Step 17. Prove which sign of the square root is physical

The doublet-to-nitrogen flux ratio of a mixture is a weighted mean of the component ratios, with **[N II] flux** as the weight. In units of $10^{-0.2}$ its component values are $1$, $10^{0.15}$ and $4/1.8$. All feasible spectra have $\mathcal R_{\mathrm{S2}}/\mathcal R_{\mathrm{N2}}\leq 1.40213$ approximately. Thus the constant term of (21) is negative. For positive O3 the two roots have opposite signs. Take the positive root, raise it to $0.428$ and restore the reference metal fraction.

$$
\boxed{
\widehat Z_{\mathrm{gas}}=0.014
 \left[
 \frac{0.1295378601+
 \sqrt{\begin{aligned}
 &0.1295378601^2+4\mathcal R_{\mathrm{O3}}\\[-2pt]
 &{}\times(2.2582916575\,\mathcal R_{\mathrm{N2}}-0.6203154641\,\mathcal R_{\mathrm{S2}})
 \end{aligned}}}
 {2\mathcal R_{\mathrm{O3}}}
 \right]^{0.428}}
\tag{22}
$$

Use (13) to check the light fractions before accepting this solution. A positive root alone can correspond to negative component light. Equation (22) is an exact solution of the example with the unrounded constants. It has no empirical zero point for MAUVE.

### Step 18. Test the spectra without assigning a metallicity

Two combinations have no dependence on gas composition in (16)–(17). Dividing S2 by N2 and multiplying N2 by O3 give

$$
\begin{aligned}
\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}
 &=\frac{\mathcal R_{\mathrm{S2}}/\mathcal R_{\mathrm{N2}}}{10^{-0.2}}
 =\frac{1+(10^{1.40}-1)w_{\mathrm{HOLMES}}+3w_{\mathrm{leak}}}
 {1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}},\\
\frac{\mathcal R_{\mathrm{N2}}\mathcal R_{\mathrm{O3}}}{10^{-1.5}}
 &=[1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}]\\
 &\quad\times[1+9w_{\mathrm{HOLMES}}+0.2w_{\mathrm{leak}}].
\end{aligned}
\tag{23}
$$

Retain $1\leq\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}\leq4/1.8$. Solve the first line for the leaked fraction.

$$
\begin{aligned}
w_{\mathrm{leak}}={}&\frac{\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}-1}
 {3-0.8\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}}\\
 &+\frac{(10^{1.25}-1)\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}-(10^{1.40}-1)}
 {3-0.8\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}}w_{\mathrm{HOLMES}} .
\end{aligned}
\tag{24}
$$

The slope in (24) increases from about $-3.335$. Both factors in the product in (23) therefore increase with $w_{\mathrm{HOLMES}}$. Start at zero HOLMES and stop at the largest allowed HOLMES fraction, where the leaked or compact fraction is zero. The measured product must lie between its values at these endpoints. This is sufficient too, since a continuous product takes every intermediate value and the N2 amplitude then fixes a positive metallicity.

## 10. Derive a local estimator for general component spectra

### Step 19. Change one physical quantity at a time

Return to (9) and allow all the spectral slopes to differ. Choose a reference composition and light fractions near the spectrum of interest. This is a point at which to evaluate derivatives. It can lie anywhere on the evolving trajectory. For each ratio in (7), substitute $w_{\mathrm{leak}}=(1-w_{\mathrm{HOLMES}})f_{\mathrm{leak}}$ and take derivatives at the reference point.

At fixed composition and fixed distribution of young light, increasing the HOLMES fraction displaces both kinds of young-star light. The chain rule gives

$$
\begin{aligned}
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}
&=\frac{\mathcal R_\ell^{\mathrm{HOLMES}}
 -(1-f_{\mathrm{leak}})\mathcal R_\ell^{\mathrm{HII}}
 -f_{\mathrm{leak}}\mathcal R_\ell^{\mathrm{leak}}}
 {\ln(10)\,\mathcal R_\ell^{\mathrm{mixed}}}.
\end{aligned}
\tag{25}
$$

At fixed composition and HOLMES contribution, redistributing the young light gives

$$
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
=\frac{(1-w_{\mathrm{HOLMES}})
 (\mathcal R_\ell^{\mathrm{leak}}-\mathcal R_\ell^{\mathrm{HII}})}
 {\ln(10)\,\mathcal R_\ell^{\mathrm{mixed}}}.
\tag{26}
$$

### Step 20. Change only the composition

Hold both fractions fixed while changing the gas composition in each spectrum. Differentiate the linear mixture before taking the logarithm.

$$
\begin{aligned}
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
={}&\frac{1}{\ln(10)\,\mathcal R_\ell^{\mathrm{mixed}}}
 \Bigg[
  w_{\mathrm{HII}}\frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
 &+w_{\mathrm{HOLMES}}\frac{\partial\mathcal R_\ell^{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 +w_{\mathrm{leak}}\frac{\partial\mathcal R_\ell^{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 \Bigg].
\end{aligned}
\tag{27}
$$

This response is a luminosity-weighted derivative of the **linear** ratios divided by the mixed ratio. A Balmer-weighted mean of the three logarithmic slopes generally gives a different result.

Equations (25)–(27) are partial derivatives even if the three variables correlate strongly along a stripping history. Fitting a single empirical trend along that history measures a total derivative and can subtract part of the chemical signal. At $w_{\mathrm{HOLMES}}=1$ the split of the young light is unmeasurable and (26) vanishes.

## 11. Fix the response to metallicity at unity

### Step 21. Expand about the measured reference spectrum

For each of N2, S2 and O3 the first-order expansion is

$$
\begin{aligned}
\log_{10}\frac{\mathcal R_\ell^{\mathrm{measured}}}{\mathcal R_\ell^{\mathrm{mixed,ref}}}
\simeq{}&
 \frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 \log_{10}\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}\\
&+\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}
 (w_{\mathrm{HOLMES}}-w_{\mathrm{HOLMES,ref}})\\
&+\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
 (f_{\mathrm{leak}}-f_{\mathrm{leak,ref}}).
\end{aligned}
\tag{28}
$$

Multiply each line-ratio expansion by a weight $h_\ell$ and add over N2, S2 and O3. Compare the coefficients with the desired change $\log_{10}(Z_{\mathrm{gas}}/Z_{\mathrm{ref}})$. This requires

$$
\begin{aligned}
 \sum_\ell h_\ell\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}&=1,\\
 \sum_\ell h_\ell\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}&=0,\qquad
 \sum_\ell h_\ell\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}=0 .
\end{aligned}
\tag{29}
$$

### Step 22. Solve without introducing new spectral contrasts

The denominators in (25)–(26) cancel if we multiply each coefficient from (11) by its reference mixed ratio. The last two sums in (29) then vanish by (10) and its counterpart. Divide each resulting weight by their common response to composition to enforce the first sum.

$$
\boxed{
h_\ell=
\frac{a_\ell(Z_{\mathrm{ref}})\,\mathcal R_\ell^{\mathrm{mixed,ref}}}
{\displaystyle\sum_{j\in\{\mathrm{N2,S2,O3}\}}
 a_j(Z_{\mathrm{ref}})\,\mathcal R_j^{\mathrm{mixed,ref}}
 \left.\frac{\partial\log_{10}\mathcal R_j^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{ref}}}}
\tag{30}
$$

By (14) and (27) the denominator equals $-1/\ln(10)$ times the residual derivative. A nearly vanishing response relative to the projected measurement error makes the inferred metallicity uncertain. With two independent excitation changes and only three ratios there is no remaining freedom to adjust the weights for noise.

To see how this affects precision, hold the fitted component spectra fixed and perturb (12). Divide the error in the signed residual by the absolute slope of (14).

$$
\sigma_{\log_{10}\widehat Z_{\mathrm{gas}}}
\simeq
 \frac{\sqrt{\operatorname{Var}_{\mathrm{err}}\!\left(
 \sum_\ell a_\ell(Z_{\mathrm{ref}})\,\delta\mathcal R_\ell^{\mathrm{measured}}\right)}}
 {\left|\left.\dfrac{d\mathcal E}{d\log_{10}Z_{\mathrm{trial}}}\right|_{Z_{\mathrm{ref}}}\right|}.
$$

Multiplying the three coefficients by the same nonzero constant changes both numerator and denominator by the same factor. This uncertainty is independent of that choice.

## 12. Evaluate the weights and their range of validity

### Step 23. Insert the example spectra into the derivatives

For $Z_{\mathrm{ref}}=0.014$, $w_{\mathrm{HOLMES,ref}}=0.04$ and $f_{\mathrm{leak,ref}}=0.20$, the total leaked fraction is $0.96\times0.20=0.192$. For example, N2 is $0.1[1+(10^{1.25}-1)0.04+0.8\times0.192]=0.18249118$. Equations (25)–(27) give the following log ratio derivatives per dex of abundance and per unit fraction.

$$
\begin{array}{lrrrr}
 &\text{Mixed ratio}&\log_{10}Z_{\mathrm{gas}}&w_{\mathrm{HOLMES}}&f_{\mathrm{leak}}\\
\hline
\mathrm{N2}&0.18249118& 2.336449&3.955911&0.182769\\
\mathrm{S2}&0.16031078& 2.336449&4.020110&0.492282\\
\mathrm{O3}&0.44221291&-2.336449&2.782665&0.059629
\end{array}
\tag{31}
$$

Use the linear ratios in (11), or solve (29) directly using the three derivative columns in (31). The normalized combination of (28) is

$$
\boxed{\begin{aligned}
\log_{10}\frac{\widehat Z_{\mathrm{gas}}}{0.014}
={}&0.23365936\log_{10}
 \frac{F_{[\mathrm{N\,II}]\,6583}}{0.18249118\,F_{\mathrm{H}\alpha}}\\
 &-0.05638150\log_{10}
 \frac{F_{[\mathrm{S\,II}]\,6716}+F_{[\mathrm{S\,II}]\,6731}}{0.16031078\,F_{\mathrm{H}\alpha}}\\
 &-0.25072214\log_{10}
 \frac{F_{[\mathrm{O\,III}]\,5007}}{0.44221291\,F_{\mathrm{H}\beta}} .
\end{aligned}}
\tag{32}
$$

For example, $(0.23365936-0.05638150+0.25072214)/0.428=1$. Multiplying each fraction column of (31) by the same signed weights and adding gives zero to rounding accuracy. Equation (32) uses the example spectra only.

### Step 24. Locate the first remaining excitation error

At the reference composition the sum of $h_\ell(\mathcal R_\ell^{\mathrm{measured}}/\mathcal R_\ell^{\mathrm{mixed,ref}}-1)$ vanishes exactly for every mixture by (9)–(11). Expand each logarithm in (32) about a ratio of one. The linear terms vanish. The leading remaining contribution is

$$
-\frac{1}{2\ln(10)}
 \sum_\ell h_\ell
 \left(\frac{\mathcal R_\ell^{\mathrm{measured}}}{\mathcal R_\ell^{\mathrm{mixed,ref}}}-1\right)^2 .
\tag{33}
$$

Increasing the two fractions by 0.010 and 0.050 gives a residual of $-0.0000841$ dex. Halving both changes gives $-0.0000219$ dex. The reference plane cancels all mixing at one composition in linear ratios. Its sensitivity to enrichment can vary across the plane, so the same linear normalization need not work at the next composition.

## 13. Test the estimator on a non-equilibrium disc

### Step 25. Evolve the same ring used for the covariance

Follow the [Disc A calculation](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.md) at 4 kpc in 360 directions. Take initial molecular and atomic columns of 10 and 16 in $M_\odot\,\mathrm{pc}^{-2}$, $Z_{\mathrm{gas}}(0)=0.014$, $Z_\Phi=0.007$, $y=0.010$, $R=\eta=0.4$, both timescales equal to 2 Gyr and $\Sigma_*^{\mathrm{old}}=4\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$. The initial logarithmic SFR derivative in natural units is $+0.3\,\mathrm{Gyr}^{-1}$ and $dZ_{\mathrm{gas}}/dt=-0.0026\,\mathrm{Gyr}^{-1}$. Use the previous illustrative redistribution history,

$$
\begin{aligned}
\gamma_{\mathrm{strip}}(\varphi)&=(1.4+0.6\cos\varphi)\,\mathrm{Gyr}^{-1},\\
f_{\mathrm{leak}}(\varphi,t)&=0.10+0.30[1-\exp(-\gamma_{\mathrm{strip}}(\varphi)t)] .
\end{aligned}
\tag{34}
$$

![The local estimator and the full inversion in two synthetic tests](assets/20261222_muse_estimator/mixture_test.png)

**Figure 1.** At left, the composition and young leakage fraction stay fixed at the reference values in §12. The dotted line marks the reference HOLMES fraction. At right, each curve gives the estimated minus true azimuthal covariance of log metallicity with the same physical log SFR. The grey curve increases the true S2 exponent by 0.30 while leaving the inversion unchanged. The full ring is retained throughout.

### Step 26. Compare estimates at the same time

At 1 Gyr the true covariance and (22) both give $-2.0361\times10^{-4}\,\mathrm{dex}^2$. Equation (32) gives $-2.0417\times10^{-4}$. The O3N2 slope alone gives $-2.3031\times10^{-4}$. The altered S2 case gives $-1.9955\times10^{-4}$. Exact cancellation of the specified light fractions leaves sensitivity to errors in the assumed spectra.

## 14. Use [O I] to test the predicted spectrum

### Step 27. Predict a fourth ratio from the first three

With three locally independent responses, the three measured ratios can absorb any sufficiently small spectral change at an interior solution. An exact three-ratio fit therefore gives no independent check of a missing physical variable. A fourth measurement helps.

Fit the first three ratios using (12)–(13). Insert the inferred composition and fractions into (9) for O1. Compare the measured and predicted log O1, propagating uncertainty from the fit as well as the line measurement. For a local calculation, choose prediction coefficients $b_{\mathrm{N2}}$, $b_{\mathrm{S2}}$ and $b_{\mathrm{O3}}$ by matching all three derivatives in (25)–(27),

$$
\begin{aligned}
\sum_{\ell\in\{\mathrm{N2,S2,O3}\}} b_\ell
 \frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 &=\frac{\partial\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}},\\
\sum_{\ell\in\{\mathrm{N2,S2,O3}\}} b_\ell
 \frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}
 &=\frac{\partial\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}},\\
\sum_{\ell\in\{\mathrm{N2,S2,O3}\}} b_\ell
 \frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
 &=\frac{\partial\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}.
\end{aligned}
\tag{35}
$$

### Step 28. Subtract the prediction before interpreting the residual

The residual in log ratio is

$$
\begin{aligned}
\delta_{\mathrm{O1,prediction}}={}&
 \log_{10}\frac{\mathcal R_{\mathrm{O1}}^{\mathrm{measured}}}
 {\mathcal R_{\mathrm{O1}}^{\mathrm{mixed,ref}}}
 -\sum_{\ell\in\{\mathrm{N2,S2,O3}\}} b_\ell
 \log_{10}\frac{\mathcal R_\ell^{\mathrm{measured}}}{\mathcal R_\ell^{\mathrm{mixed,ref}}}.
\end{aligned}
\tag{36}
$$

Substituting (28) into (36) gives the three differences in (35). Each is zero. To first order this residual responds to measurement error or physics outside the assumed family. Curvature also contributes for finite changes. Use the full prediction in that case.

As a separate experiment set the compact O1 reference to 0.01, its exponent to $1/0.428$, and the HOLMES and leaked multipliers to 25 and 7. Its mixed reference is 0.03112. Solving (35) gives the coefficients of the **residual** in N2, S2, O3 and O1 order as $+1.247310$, $-2.112316$, $+0.134995$, $+1$. These O1 numbers are illustrative additions. A residual by itself cannot identify which part of the emission model failed.

## 15. Minimize the metallicity uncertainty with four ratios

### Step 29. Find the one remaining choice of weight

With three independent constraints in (29), we can give O1 any weight and adjust the others to compensate. Equation (36) has unit coefficient on O1 and zero first derivative for all three parameters. Thus every allowed local four-ratio estimator has the form

$$
\log_{10}\frac{\widehat Z_{\mathrm{four}}}{Z_{\mathrm{ref}}}
=\log_{10}\frac{\widehat Z_{\mathrm{three}}}{Z_{\mathrm{ref}}}
 +h_{\mathrm{O1}}\delta_{\mathrm{O1,prediction}} .
\tag{37}
$$

Subtracting the last term from any such estimator leaves the unique solution on the first three ratios. At fixed underlying spectrum the error variance of (37) is

$$
\begin{aligned}
\operatorname{Var}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{four}})
={}&\operatorname{Var}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{three}})\\
 &+2h_{\mathrm{O1}}\operatorname{Cov}_{\mathrm{err}}
 (\log_{10}\widehat Z_{\mathrm{three}},\delta_{\mathrm{O1,prediction}})\\
 &+h_{\mathrm{O1}}^2\operatorname{Var}_{\mathrm{err}}(\delta_{\mathrm{O1,prediction}}).
\end{aligned}
\tag{38}
$$

### Step 30. Differentiate the variance and set the derivative to zero

The constant term in (38) drops out. The other derivatives are twice the error covariance and twice the O1 weight times the residual variance. For positive residual variance the second derivative is positive. Solving gives

$$
\boxed{h_{\mathrm{O1,min\ variance}}=
 -\frac{\operatorname{Cov}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{three}},
 \delta_{\mathrm{O1,prediction}})}
 {\operatorname{Var}_{\mathrm{err}}(\delta_{\mathrm{O1,prediction}})}} .
\tag{39}
$$

Substitution into (38) shows exactly how much the fourth line can help.

$$
\begin{aligned}
&\operatorname{Var}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{three}})
 -\operatorname{Var}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{four,min\ variance}})\\
&\qquad=
 \frac{\operatorname{Cov}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{three}},
 \delta_{\mathrm{O1,prediction}})^2}
 {\operatorname{Var}_{\mathrm{err}}(\delta_{\mathrm{O1,prediction}})}.
\end{aligned}
\tag{40}
$$

When independent O1 noise grows, the numerator stays fixed and the denominator increases. Its optimal weight tends to zero. This comparison uses the same spatial area, a correct response model and fixed error distributions. Requiring a detection in O1 changes the area and can change the covariance independently of (40).

## 16. Propagate the Balmer-line errors into both maps

### Step 31. Differentiate the attenuation correction

Use the [MAUVE reduction](../../further/SFR%2BZ.py) with the Calzetti law and $k_\lambda=A_\lambda/E(B-V)$. On the positive reddening branch, the measured decrement gives

$$
\begin{aligned}
E(B-V)&=\frac{2.5}{k_{\mathrm{H}\beta}-k_{\mathrm{H}\alpha}}
 \log_{10}\left(\frac{F_{\mathrm{H}\alpha}^{\mathrm{raw}}}
 {2.86F_{\mathrm{H}\beta}^{\mathrm{raw}}}\right),\\
\log_{10}F_\lambda&=\log_{10}F_\lambda^{\mathrm{raw}}+0.4k_\lambda E(B-V).
\end{aligned}
\tag{41}
$$

Subtract the second line for the Balmer denominator $B$ from that for the numerator $\lambda$. Since $0.4\times2.5=1$, the propagated perturbation in the ratio is

$$
\begin{aligned}
\delta\log_{10}\frac{F_\lambda}{F_B}
={}&\delta\log_{10}F_\lambda^{\mathrm{raw}}
 -\delta\log_{10}F_B^{\mathrm{raw}}\\
 &+\frac{k_\lambda-k_B}{k_{\mathrm{H}\beta}-k_{\mathrm{H}\alpha}}
 (\delta\log_{10}F_{\mathrm{H}\alpha}^{\mathrm{raw}}
 -\delta\log_{10}F_{\mathrm{H}\beta}^{\mathrm{raw}}).
\end{aligned}
\tag{42}
$$

For S2, average the two instances of (42) using the **corrected** 6716 and 6731 fluxes divided by their corrected sum. This follows by differentiating the logarithm of the sum. On the branch where reddening is held at zero, omit the last line of (42). Across the boundary, propagate joint flux draws through the actual correction.

### Step 32. Apply the same perturbations to the SFR

For the total Hα SFR proxy, take $B$ out of the calculation entirely. At fixed conversion, distance and area,

$$
\begin{aligned}
\delta\log_{10}\widehat\Sigma_{\mathrm{SFR,total}}
={}&\delta\log_{10}F_{\mathrm{H}\alpha}^{\mathrm{raw}}\\
 &+\frac{k_{\mathrm{H}\alpha}}{k_{\mathrm{H}\beta}-k_{\mathrm{H}\alpha}}
 (\delta\log_{10}F_{\mathrm{H}\alpha}^{\mathrm{raw}}
 -\delta\log_{10}F_{\mathrm{H}\beta}^{\mathrm{raw}}).
\end{aligned}
\tag{43}
$$

For the young SFR add the derivative of $\log_{10}(1-w_{\mathrm{HOLMES}})$ to (43), namely $-\delta w_{\mathrm{HOLMES}}/[(1-w_{\mathrm{HOLMES}})\ln(10)]$. Generate the old fraction from the same draw of the lines and stellar inputs. Even with an exactly known old luminosity, subtracting it amplifies the fractional error in total Hα by $1/(1-w_{\mathrm{HOLMES}})$.

## 17. Separate the two objectives for the covariance

### Step 33. Compare precision with removal of correlated error

Multiply (37) by the centred error in the log SFR estimate, then average over repeated noise realizations at a fixed true spectrum. To make the resulting covariance vanish one would need

$$
h_{\mathrm{O1,zero\ covariance}}=
 -\frac{\operatorname{Cov}_{\mathrm{err}}(\log_{10}\widehat Z_{\mathrm{three}},
 \log_{10}\widehat\Sigma_{\mathrm{SFR}})}
 {\operatorname{Cov}_{\mathrm{err}}(\delta_{\mathrm{O1,prediction}},
 \log_{10}\widehat\Sigma_{\mathrm{SFR}})} .
\tag{44}
$$

If the denominator is zero the extra ratio cannot change the shared error. A small denominator can make this estimator very noisy. Compare with (39).

![Precision and error covariance as the O1 measurement becomes noisier](assets/20261222_muse_estimator/precision.png)

**Figure 2.** Independent errors in raw log Hα, Hβ, [N II], [S II] 6716, [S II] 6731 and [O III] are 0.02, 0.03, 0.03, 0.04, 0.05 and 0.03 dex. Use the example in §§12 and 14, a corrected [S II] doublet ratio of 1.4 and the positive reddening branch. The dotted line marks an O1 error of 0.08 dex. This forecast conditions on the templates and linearizes the flux errors.

### Step 34. Quantify the cost in this example

At the dotted line the three-ratio uncertainty is 0.01274 dex. The minimum-variance O1 weight is $-0.02086$ and gives 0.01252 dex. The respective error covariances with log total Hα SFR are $-7.39\times10^{-4}$ and $-7.64\times10^{-4}\,\mathrm{dex}^2$. Forcing that covariance to vanish needs $h_{\mathrm{O1}}=+0.62912$ and gives 0.07329 dex.

These are single-spectrum error covariances. They can exceed the physical ring covariance in Figure 1 in magnitude. For the spatial measurement I would propagate the joint errors through centring and selection before deciding how to weight O1.

## 18. Correct the covariance on a common area

### Step 35. Subtract the noise contribution after spatial centring

For a fixed ring let each normalized area weight $p_i$ be nonnegative with $\sum_i p_i=1$. Write the error in each corrected log map as $\delta\log_{10}\widehat Z_{\mathrm{gas},i}$ and $\delta\log_{10}\widehat\Sigma_{\mathrm{SFR},i}$. Subtract the weighted mean of each map, multiply the two centred maps and average. The noise contribution is the mean product of the errors minus the product of their means. For conditionally zero-mean errors its expectation is

$$
\begin{aligned}
\text{Expected noise contribution}
={}&\sum_i p_i\operatorname{Cov}_{\mathrm{err}}\!
 \left(\delta\log_{10}\widehat Z_{\mathrm{gas},i},
 \delta\log_{10}\widehat\Sigma_{\mathrm{SFR},i}\right)\\
 &-\sum_i\sum_j p_i p_j\operatorname{Cov}_{\mathrm{err}}\!
 \left(\delta\log_{10}\widehat Z_{\mathrm{gas},i},
 \delta\log_{10}\widehat\Sigma_{\mathrm{SFR},j}\right).
\end{aligned}
\tag{45}
$$

For independent errors between regions, only the terms with $i=j$ survive in the double sum. Each same-region error covariance is then weighted by $p_i(1-p_i)$. For the same error covariance in every one of $N$ equally weighted independent regions, the noise term is $(1-1/N)$ times that covariance. Averaging many points does little to remove it.

For repeated gas bins, common flux calibration, continuum subtraction and spatial smoothing, retain the double sum. In a joint simulation perturb a fitted bin once per draw and project it to its spaxels. Recomputing only the two individual error bars loses the sign of the shared term.

### Step 36. Keep the original chemical comparison

Subtract (45) from the measured covariance when the stated conditions hold. Recover the young SFR from (4) as $C_\alpha(\mathcal L_\alpha-\mathcal L_\alpha^{\mathrm{HOLMES}})$ before taking logs, and retain only positive young luminosity for this statistic. A corrected metallicity alone leaves contamination on the SFR axis.

For a stripping effect compare the reconstructed covariance to the [same initial maps evolved without stripping](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md) on common support. The unstripped system still consumes its atomic gas. A nonzero initial covariance can survive in either history.

When detection, BPT classification or positive young emission depends on the same noisy fluxes, the selected errors may have nonzero means. In that case simulate the full selection and its effect on both maps, alongside the fixed-area calculation. Equation (45) alone does not correct a changing sample.

## 19. Test the available MAUVE line ratios

### Step 37. Reproduce the observed selection

I read the local 7000 products in 29 datacubes for the 30 galaxies with inclination below $80^\circ$ in the [geometry table](../../further/MAUVE_effective_radii.csv). I used the pair segmentation for NGC 4567 and NGC 4568. The [Paper II plotting notebook](../../further/20261021_plot_paper_2.ipynb) supplies the spatial and star-forming selection. The read-only scan in [the line availability script](assets/20261222_muse_estimator/check_muse_support.py) gives the saved star-forming count separately for every galaxy.

- Retain spatially unmasked spaxels with finite log stellar mass surface density and bin ID, post-fit continuum signal-to-noise above 25 and finite H II log SFR surface density in the products using both BPT diagrams.
- Require the Hα equivalent width proxy above 6 Å and a positive resolved Hα velocity dispersion below $45\,\mathrm{km\,s^{-1}}$ after instrumental subtraction in quadrature.
- For this test additionally require finite raw flux, positive finite uncertainty, raw signal-to-noise at least 3 and raw flux at least 20 in the native units of each of the six lines. Require a positive finite Calzetti-corrected flux for each ratio. Repeat the individual cuts for the optional [O I] line. The stricter six-line test raises only the signal-to-noise threshold to 10.

### Step 38. Count which central ratios the example can produce

Test the two combinations in (23) on the corrected fluxes. No initial composition, elapsed time or stripping rate enters this calculation. The denominator for each row is specified separately.

$$
\begin{array}{lrrr}
\text{Requirement}&\text{Pass}&\text{Compared with}&\text{Fraction}\\
\hline
\text{Six lines within Paper II selection}&2{,}043{,}376&2{,}751{,}921&74.25\%\\
\text{[O I] among six-line spaxels}&1{,}275{,}375&2{,}043{,}376&62.42\%\\
\text{S2/N2 interval alone}&1{,}512{,}169&2{,}043{,}376&74.00\%\\
\text{Both conditions in (23)}&896{,}996&2{,}043{,}376&43.90\%\\
\text{Both at six-line S/N at least 10}&823{,}693&1{,}833{,}919&44.91\%
\end{array}
$$

These counts describe native spaxel coverage and weight larger projected areas more. The median across galaxies of the fraction satisfying both conditions is 40.52 per cent. Counting each distinct combination of galaxy and gas-bin ID once gives 52,119 of 161,788, or 32.21 per cent. Even these bins can be spatially correlated.

NGC 4294, NGC 4419, NGC 4424 and NGC 4569 have no finite raw [O I] flux paired with a finite positive error on this six-line area. This is a limitation of the available measurements. It says nothing by itself about the source of the ionization.

## 20. Understand where the illustrative spectra fail

### Step 39. Compare the two observables with the allowed region

![The empirical distribution of the two composition-independent observables and the fraction passing each test by galaxy](assets/20261222_muse_estimator/muse_support.png)

**Figure 3.** At left the red boundary follows the three edges of the light-fraction triangle through (23). Its vertices correspond to compact, leaked and HOLMES emission. The coloured cells show 2,028,305 six-line spaxels. The plotted range excludes 15,071 spaxels from the image only. At right the two fractions use the same denominator within each galaxy. The ranking uses [O I] coverage. The orange triangles represent the spectral test with no [O I] requirement.

With these slopes the S2/N2 ratio cannot fall below $10^{-0.2}$ or rise above $10^{-0.2}\times4/1.8$. The test rejects additional spectra within that range when the product is incompatible with their S2/N2. Shifting the assumed initial metallicity, changing the stripping history or adjusting the Balmer fractions cannot bring such central values inside the example.

### Step 40. Interpret the mismatch

The bright subset also has many points outside the allowed region. It samples different regions and still has measurement error. The two counts do not constitute a significance test against a noisy model. Such a test requires forward modelling the errors, intrinsic spread of each component spectrum and the selection in §19.

A different dependence of S2 and N2 on composition would change the horizontal limits. Changes in ionization parameter or abundance pattern can also change the component spectra. The diagram alone cannot isolate those contributions or diagnose shocks, leakage or HOLMES.

The median galaxy retains 45.27 per cent of its six-line spaxels if [O I] is required. For a fair test compare three- and four-ratio results on that common subset, then measure separately how the three-ratio result changes on the larger area.

## 21. Calibrate the estimator before mapping metallicity

### Step 41. Identify the extra physical information required

Even a perfect fit leaves the absolute metal scale undetermined if the component spectra are free. For example, relabel every composition by $Z_{\mathrm{new}}=2Z_{\mathrm{gas}}$ over an interval where both are physical. Define every new component ratio to be its original value at $Z_{\mathrm{new}}/2$. Equation (9) then gives identical flux ratios. More generally, a monotonic relabelling can also change the slope. The spectra alone cannot set the conversion to metal mass fraction.

Choose independent abundance anchors and a specified abundance pattern and depletion prescription to relate line-emitting gas to $\Sigma_Z/\Sigma_{\mathrm{H_2}}$. Use paired component spectra at common composition, constrained by independent observations or a tested photoionization grid. Hold the other physical conditions fixed when measuring a partial derivative. For example, take the two spectra bracketing a given reference composition with the same light fractions and use

$$
\begin{aligned}
&\left.\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}
 {\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{ref}}\\
&\quad\simeq
 \frac{\log_{10}\mathcal R_\ell^{\mathrm{mixed}}(Z_{\mathrm{higher}})
 -\log_{10}\mathcal R_\ell^{\mathrm{mixed}}(Z_{\mathrm{lower}})}
 {\log_{10}Z_{\mathrm{higher}}-\log_{10}Z_{\mathrm{lower}}}.
\end{aligned}
\tag{46}
$$

Centre the two grid points on the reference in log composition. Check convergence as their separation shrinks. Estimate the light-fraction derivatives with (25)–(26). Test the resulting weights on withheld spectra and galaxies across the range of inferred fractions.

### Step 42. Allow an independent ionization parameter

A change in ionization parameter $U$ at fixed composition and light fractions need not follow either of the two mixing changes. Cancelling it requires a further condition,

$$
\sum_\ell h_\ell
 \frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10} U}=0 .
\tag{47}
$$

Three ratios cannot satisfy this condition and (29) if all three excitation responses are independent. With four ratios, insert (37) into (47). Divide minus the response of the three-ratio estimator to $\log_{10}U$ by the response of the O1 residual to $\log_{10}U$. This fixes the O1 weight if that residual responds. It uses up the choice in (39). An independent old-light constraint from (4) can instead remove one unknown.

The same counting applies to density, spectral hardness and abundance-pattern variations. If a change in composition is reproducible by the allowed changes in excitation, no differentiable local index can recover it while cancelling all of them.

## 22. Fit noisy measurements and reproduce the checks

### Step 43. Fit the physical mixture across the full abundance range

Use calibrated spectra over their valid range. At each trial composition subtract the predicted **linear** ratios in (9) from the measurements. Account for the covariance of those ratios with units consistent with the residuals. With a fixed Gaussian ratio error model the loss is

$$
\begin{aligned}
\chi^2={}&\sum_\ell\sum_j
 (\mathcal R_\ell^{\mathrm{measured}}-\mathcal R_\ell^{\mathrm{mixed}})
 [\text{inverse covariance of linear ratios}]_{\ell j}\\
 &\hspace{44pt}\times(\mathcal R_j^{\mathrm{measured}}-\mathcal R_j^{\mathrm{mixed}}).
\end{aligned}
\tag{48}
$$

At fixed composition the prediction is affine in the two total light fractions. Fit the two unconstrained fractions. Retain this candidate only if it lies in the triangle. On each edge, vary a single fraction between zero and one, minimizing the quadratic along that segment including its endpoints. The smallest loss among these candidates gives the best allowed mixture at that composition. Compare over the full grid and retain competing solutions.

At weak lines, use a likelihood for the fluxes including the Balmer budget and attenuation. Propagate template uncertainty and test recovery with realistic detection limits. A narrow conditional error in (40) cannot account for uncertainty in the spectral slopes.

### Step 44. Reproduce the calculation

The [estimator functions](assets/20261222_muse_estimator/muse_estimator.py) separate the general plane, constrained mixture and minimum-variance calculations from the example. The [verification script](assets/20261222_muse_estimator/verify_estimator.py) imports the [previous synthetic ring](assets/20261222_covariance_separation/verify_separation.py). From the bathtub directory use a fresh output folder. The first Python command reads the local FITS products without changing them. For the saved [galaxy counts](assets/20261222_muse_estimator/muse_support.csv) and [histogram](assets/20261222_muse_estimator/ratio_histogram.csv), skip the first Python command and omit the inputs option on the last command.

~~~sh
folder=$(mktemp -d)
programs=assets/20261222_muse_estimator
python_icrar=/opt/miniconda3/envs/ICRAR/bin/python
"$python_icrar" "$programs/check_muse_support.py" ../../further "$folder"
"$python_icrar" "$programs/verify_estimator.py" --inputs "$folder" \
  --figures "$folder"
~~~

The closed solution recovered 20,000 noiseless mixtures to within $2\times10^{-16}$ dex. Two feasibility tests agreed on 80,000 additional ratio triples. Direct plane roots and four-ratio fits passed 100 cases. With nine different component slopes, (14) agreed with finite differences to relative error below $3\times10^{-10}$ at 81 spectra. Two rings over 301 epochs gave absolute covariance discrepancies below $10^{-18}\,\mathrm{dex}^2$ with the correct spectra. Numerical derivatives and 200,000 draws checked the linear error calculation. These checks establish the algebra and implementation under the stated assumptions. The observed coverage test in §§19–20 shows why MAUVE needs its own calibrated response.
