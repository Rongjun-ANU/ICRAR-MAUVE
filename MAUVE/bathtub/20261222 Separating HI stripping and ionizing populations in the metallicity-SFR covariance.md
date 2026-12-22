# What drives the metallicity–SFR covariance?

**MAUVE  ·  Direction 1**  |  Analytical working note  |  22 December 2026

## Separating H I stripping and changing ionizing populations

An H I deficit changes the molecular supply and the amount of dilution. It also changes the fraction of the Balmer light powered by young stars. The first process changes the gas. The second changes what we infer about the gas from emission lines. Both can give a negative metallicity–SFR covariance.

**The sign of the physical covariance can be ambiguous.** In §11 three pairs of regions have exactly the same O3N2, Hα luminosities and old stellar columns. Their physical covariances are negative, zero and positive. All six model spectra pass the adopted H II selection.

**Even a recovered physical covariance needs a control.** In the example in §18 the stripped ring has a negative covariance. The same ring would have had a more negative covariance under starvation alone. The effect of stripping is therefore positive.

## Three measurements, three questions

1. **What do the emission lines give?** Compute the covariance of the inferred abundance and the logarithmic SFR estimated from total Hα. Specify the area and keep the same weights in both maps.

2. **What is the physical covariance?** Separate the Balmer light of young stars and HOLMES. Infer the metal fraction from ratios that respond independently to abundance and changing excitation. When the separation is incomplete, bound the covariance over all allowed mixtures.

3. **How much did H I stripping change it?** Evolve the same initial atomic, molecular and metal columns twice. Turn off only direct H I removal for the comparison. Both histories lose external accretion.

## Main analytical results

Equations (14)–(17) separate the contributions of the two measured quantities and their joint term. Sections 8–10 give the conditions for recovering the physical maps and a worked inversion. Section 12 gives the sharp range of the covariance when the leakage fraction is uncertain. Sections 13–14 explain why the time dependence alone can be ambiguous.

The [previous visibility calculation](20261222%20Observable%20lifetime%20of%20chemical%20signatures%20under%20HI%20stripping.md) held the two component spectra fixed. Here we introduce an explicit, illustrative metallicity response and separate compact emission from emission powered by leaked photons. All numerical examples are synthetic. The analytical covariance identities also apply to other calibrated spectral responses.

## 1. Define the physical quantity and the comparison

### Step 1. Select a common area

Take a thin ring at radius $r$, or a narrow bin in stellar mass surface density as in [Paper I](../../further/paper1.tex). Assign each of the same $N$ regions a weight $p_i\ge0$ with $\sum_i p_i=1$. For equal areas use $p_i=1/N$. Measure the population covariance in $\mathrm{dex}^2$. Logs of SFR surface densities use one fixed unit, here $M_\odot\,\mathrm{yr}^{-1}\mathrm{kpc}^{-2}$.

The physical metallicity is the metal mass fraction in the star-forming molecular reservoir,

$$
Z_{\mathrm{gas},i}(t)=
\frac{\Sigma_{Z,i}(t)}{\Sigma_{\mathrm{H_2},i}(t)} .
\tag{1}
$$

Take logarithms before averaging. For example,
$\langle\log_{10}Z_{\mathrm{gas}}\rangle_\varphi=\sum_i p_i\log_{10}Z_{\mathrm{gas},i}$.
Subtract the weighted mean of each map, multiply the residuals at matching positions and average,

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\sum_{i=1}^N p_i
\left[\log_{10}Z_{\mathrm{gas},i}-\langle\log_{10}Z_{\mathrm{gas}}\rangle_\varphi\right]\\
&\hspace{39pt}\times
\left[\log_{10}\Sigma_{\mathrm{SFR},i}
-\langle\log_{10}\Sigma_{\mathrm{SFR}}\rangle_\varphi\right].
\end{aligned}
\tag{2}
$$

This is the local, same-position covariance. A rank correlation, a standardised correlation or a spatially lagged statistic requires its own calculation. With a fixed linear trend removal, apply the same removal to each map and each correction before taking products.

### Step 2. Isolate the effect of H I stripping

At time $t$ compare the stripped sample with the same regions evolving under starvation alone, with identical initial conditions and all other gas parameters held fixed.

$$
\boxed{
\begin{aligned}
\Delta_{\mathrm{strip}}\operatorname{Cov}_{\mathrm{physical}}(t)
={}&\operatorname{Cov}_\varphi\!\left(
\log_{10}Z_{\mathrm{gas}}^{\mathrm{stripped}},
\log_{10}\Sigma_{\mathrm{SFR}}^{\mathrm{stripped}}\right)\\
&-\operatorname{Cov}_\varphi\!\left(
\log_{10}Z_{\mathrm{gas}}^{\mathrm{starved}},
\log_{10}\Sigma_{\mathrm{SFR}}^{\mathrm{starved}}\right).
\end{aligned}}
\tag{3}
$$

Both terms refer to the same elapsed time and the same weights. The second can be nonzero because the initial maps need not be uniform, and they may evolve even without stripping. Comparing with the initial covariance would also include that evolution.

## 2. Evolve the two reservoirs and their metals

### Step 3. Integrate the gas budgets from arbitrary initial maps

Set $t=0$ at the loss of external accretion. In [Paper II, §6](../../further/paper2.tex), H I converts to molecular gas and can also be stripped. Well-mixed outflows and net star formation remove molecular gas. Take constant parameters within each region, with no direct molecular stripping or exchange between regions. Suppress the location index in the local equations.

$$
\begin{aligned}
\frac{d\Sigma_{\mathrm{HI}}}{dt}
&=-\left(\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}}\right)\Sigma_{\mathrm{HI}},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
e^{-(1/\tau_{\mathrm{conv}}+\gamma_{\mathrm{strip}})t},\\
\frac{d\Sigma_{\mathrm{H_2}}}{dt}
&=\Sigma_\Phi(t)-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t).
\end{aligned}
\tag{4}
$$

Here $R$ is the promptly returned fraction, $\eta$ the mass loading, $\tau_{\mathrm{conv}}$ the conversion timescale and $\tau_{\mathrm{dep}}$ the molecular depletion time relative to the total SFR. Multiply the last equation by $\exp[(1-R+\eta)t/\tau_{\mathrm{dep}}]$, integrate and divide by the same exponential.

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(t)
={}&\Sigma_{\mathrm{H_2}}(0)e^{-(1-R+\eta)t/\tau_{\mathrm{dep}}}\\
&+\int_0^t \Sigma_\Phi(u)e^{-(1-R+\eta)(t-u)/\tau_{\mathrm{dep}}}\,du,\\
\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{5}
$$

This form holds at equal removal rates, for zero supply and for either ordering of the rates. For the comparison set $\gamma_{\mathrm{strip}}=0$ in (4). H I still declines by conversion.

### Step 4. Integrate the metal budget with the same loss factor

Use the yield $y$ per unit mass locked in long-lived stars and remnants and supply metallicity $Z_\Phi$. The source terms in [Paper I, §4](https://arxiv.org/html/2605.31412v1#S4) are $y(1-R)\Sigma_{\mathrm{SFR}}$ and $Z_\Phi\Sigma_\Phi$. The loss rate is $(1-R+\eta)\Sigma_Z/\tau_{\mathrm{dep}}$. The same integrating factor gives

$$
\begin{aligned}
\Sigma_Z(t)
={}&\Sigma_Z(0)e^{-(1-R+\eta)t/\tau_{\mathrm{dep}}}\\
&+\int_0^t\left[
y(1-R)\frac{\Sigma_{\mathrm{H_2}}(u)}{\tau_{\mathrm{dep}}}
+Z_\Phi\Sigma_\Phi(u)\right]
e^{-(1-R+\eta)(t-u)/\tau_{\mathrm{dep}}}\,du .
\end{aligned}
\tag{6}
$$

Divide (6) by (5). We retain $\Sigma_Z(0)=Z_{\mathrm{gas}}(0)\Sigma_{\mathrm{H_2}}(0)$ explicitly. The [first derivation](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md) evaluates the integrals.

## 3. Separate inherited structure from new structure

### Step 5. Check both initial derivatives

Divide the molecular equation by the molecular mass surface density. For metallicity, subtract the molecular equation multiplied by $Z_{\mathrm{gas}}$ from the metal equation and divide by $\Sigma_{\mathrm{H_2}}$. Well-mixed removal cancels from the abundance derivative.

$$
\begin{aligned}
\frac{d\log_{10}\Sigma_{\mathrm{SFR}}}{dt}
&=\frac{1}{\ln(10)}
\left[\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\right],\\
\frac{d\log_{10}Z_{\mathrm{gas}}}{dt}
&=\frac{1}{Z_{\mathrm{gas}}(t)\ln(10)}
\left[\frac{y(1-R)}{\tau_{\mathrm{dep}}}
+\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}
[Z_\Phi-Z_{\mathrm{gas}}(t)]\right].
\end{aligned}
\tag{7}
$$

At onset the supply per unit molecular mass is $\Sigma_{\mathrm{HI}}(0)/[\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)]$. Neither bracket has to vanish. The two histories start with the same first derivatives because direct H I removal changes future supply.

### Step 6. Expand the physical difference in equation (3)

The paired log offsets in the [spatial calculation](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md) are

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}
&=\log_{10}\!\left(\frac{Z_{\mathrm{gas}}^{\mathrm{stripped}}}{Z_{\mathrm{gas}}^{\mathrm{starved}}}\right),\\
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}
&=\log_{10}\!\left(\frac{\Sigma_{\mathrm{SFR}}^{\mathrm{stripped}}}{\Sigma_{\mathrm{SFR}}^{\mathrm{starved}}}\right).
\end{aligned}
\tag{8}
$$

Write each stripped map as its starved map plus its offset. Multiply the centred sums in (2). Subtracting the covariance of the two starved maps leaves

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\operatorname{Cov}_{\mathrm{physical}}
={}&\operatorname{Cov}_\varphi\!\left(
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}},
\log_{10}\Sigma_{\mathrm{SFR}}^{\mathrm{starved}}\right)\\
&+\operatorname{Cov}_\varphi\!\left(
\log_{10}Z_{\mathrm{gas}}^{\mathrm{starved}},
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}\right)\\
&+\operatorname{Cov}_\varphi\!\left(
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}},
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}\right).
\end{aligned}
\tag{9}
$$

The first two terms couple the stripping response to the structure of the starved disc. The third compares the two responses with each other. It equals the full effect in a uniform reference ring. Retaining only that term in a structured disc can even give the wrong sign.

The change from the initial covariance is the sum of (3) and the change that the starved disc would have experienced anyway. A covariance can remain negative, move closer to zero than it was at onset and exceed its value in the starvation control. Section 18 evaluates all three quantities for the same ring.


## 4. Separate the sources of Balmer emission

### Step 7. Recover the SFR associated with young stars

Paper II adds young-star emission to the emission powered by hot low-mass evolved stars (HOLMES). With attenuation-corrected luminosities per unit disc area,

$$
\begin{aligned}
\mathcal L_\alpha^{\mathrm{young}}(t)&=\frac{\Sigma_{\mathrm{SFR}}(t)}{C_\alpha},\\
\mathcal L_\alpha^{\mathrm{HOLMES}}&=\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}},\\
\mathcal L_\alpha(t)&=\mathcal L_\alpha^{\mathrm{young}}(t)+\mathcal L_\alpha^{\mathrm{HOLMES}},\\
w_{\mathrm{HOLMES}}(t)&=\frac{\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}{\mathcal L_\alpha(t)} .
\end{aligned}
\tag{10}
$$

$C_\alpha$ converts the young luminosity to SFR, $q_{\mathrm{H,HOLMES}}$ counts ionizing photons per unit time per unit current old stellar mass, and $\epsilon_\alpha$ is Hα energy per absorbed photon. Under Paper II's full local absorption assumption, $C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}=4.78314\times10^{-13}\,\mathrm{yr}^{-1}$. Use an independent old stellar column including associated remnants.

Subtract the old light in linear units. Taking the logarithm afterwards gives

$$
\begin{aligned}
\Sigma_{\mathrm{SFR}}(t)
&=C_\alpha\mathcal L_\alpha(t)[1-w_{\mathrm{HOLMES}}(t)],\\
\log_{10}\Sigma_{\mathrm{SFR}}(t)
&=\log_{10}[C_\alpha\mathcal L_\alpha(t)]
+\log_{10}[1-w_{\mathrm{HOLMES}}(t)] .
\end{aligned}
\tag{11}
$$

Require positive young light. A nonpositive estimate calls for a limit or a model of the flux uncertainties. The ionization equilibrium used for recombination luminosities imposes no initial equilibrium on (4)–(7).

### Step 8. Distinguish leaked young light from HOLMES

Let $f_{\mathrm{leak}}$ be the fraction of **young** Balmer emission powered by leaked photons absorbed within the region. The corresponding fractions of **total** Balmer light are

$$
\begin{aligned}
w_{\mathrm{leak}}(t)&=[1-w_{\mathrm{HOLMES}}(t)]f_{\mathrm{leak}}(t),\\
w_{\mathrm{HII}}(t)&=[1-w_{\mathrm{HOLMES}}(t)][1-f_{\mathrm{leak}}(t)] .
\end{aligned}
\tag{12}
$$

Equation (11) retains both young components. Redistributing locally absorbed young photons changes line ratios while preserving their total Hα budget. If photons arrive from another region, the inferred young SFR traces the sources illuminating the aperture. A local SFR then needs an illumination model or an independent tracer. Photons escaping the galaxy require a separate absorption correction.

## 5. Allow the spectra to respond to metallicity

### Step 9. Form ratios from a mixture at the current gas composition

Use the attenuation-corrected linear ratios [N II] 6583/Hα, ([S II] 6716 + 6731)/Hα and [O III] 5007/Hβ, denoted by $\mathcal R_{\mathrm{N2}}$, $\mathcal R_{\mathrm{S2}}$ and $\mathcal R_{\mathrm{O3}}$. Each $\mathcal R_{\ell/B}$ divides a line or doublet by the appropriate Balmer line. The templates describe gas at a common local $Z_{\mathrm{gas}}$ under three kinds of illumination.

With the same intrinsic Balmer decrement of 2.86 for all sources, the Hα and Hβ fractions coincide. Dividing the sum of the forbidden luminosities by the total Balmer luminosity gives

$$
\begin{aligned}
\mathcal R_{\ell/B}^{\mathrm{mixed}}(t)
={}&w_{\mathrm{HII}}(t)\,\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}}(t))\\
&+w_{\mathrm{leak}}(t)\,\mathcal R_{\ell/B}^{\mathrm{leak}}(Z_{\mathrm{gas}}(t))\\
&+w_{\mathrm{HOLMES}}(t)\,\mathcal R_{\ell/B}^{\mathrm{HOLMES}}(Z_{\mathrm{gas}}(t)).
\end{aligned}
\tag{13}
$$

Average luminosities before taking logarithms. Different intrinsic decrements or differential attenuation require separate Balmer weights. We initially hold other nebular properties fixed. Gas density, abundance ratios and ionization parameter can add independent responses.

Differentiate (13), eliminate $w_{\mathrm{HII}}$ with (12), and use the product rule. The composition response and both changes in the light fractions appear separately,

$$
\begin{aligned}
\frac{d\mathcal R_{\ell/B}^{\mathrm{mixed}}}{dt}
={}&\sum_{j\in\{\mathrm{HII},\mathrm{leak},\mathrm{HOLMES}\}}w_j
\frac{\partial\mathcal R_{\ell/B}^{j}}{\partial\log_{10}Z_{\mathrm{gas}}}
\frac{d\log_{10}Z_{\mathrm{gas}}}{dt}\\
&+\left[\mathcal R_{\ell/B}^{\mathrm{HOLMES}}-\mathcal R_{\ell/B}^{\mathrm{HII}}\right]
\frac{dw_{\mathrm{HOLMES}}}{dt}
+\left[\mathcal R_{\ell/B}^{\mathrm{leak}}-\mathcal R_{\ell/B}^{\mathrm{HII}}\right]
\frac{dw_{\mathrm{leak}}}{dt}.
\end{aligned}
$$

### Step 10. Separate calibration, excitation and SFR offsets

A diagnostic gives a logarithmic abundance $\mathcal A_{\mathrm{mixed}}$ from (13). At the same composition let $\mathcal A_{\mathrm{HII}}$ be its value under pure compact H II illumination. For a reference metal fraction $Z_{\mathrm{ref}}$, define

$$
\begin{aligned}
\Delta_{\mathrm{calibration}}
&=\mathcal A_{\mathrm{HII}}(Z_{\mathrm{gas}})
-\mathcal A_{\mathrm{HII}}(Z_{\mathrm{ref}})
-\log_{10}\!\left(\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}\right),\\
\Delta_{\mathrm{excitation}}
&=\mathcal A_{\mathrm{mixed}}-\mathcal A_{\mathrm{HII}}(Z_{\mathrm{gas}}),\\
\Delta_{\mathrm{H}\alpha}
&=\log_{10}\!\left(\frac{C_\alpha\mathcal L_\alpha}{\Sigma_{\mathrm{SFR}}}\right)
=-\log_{10}(1-w_{\mathrm{HOLMES}}).
\end{aligned}
\tag{14}
$$

The first offset allows a compact H II diagnostic to depart from a unit response to $\log_{10}Z_{\mathrm{gas}}$. The second isolates excitation at fixed abundance. The third is the excess in the inferred log SFR when all Hα is assigned to young stars. An additive abundance zero point drops out of every covariance. A spatially varying calibration residual generally survives.

## 6. Expand the measured covariance exactly

### Step 11. Substitute the two maps before averaging

Add the first two offsets in (14) to the physical log metallicity relative to its reference. Add the third to the physical log SFR.

$$
\begin{aligned}
\mathcal A_{\mathrm{mixed}}-\mathcal A_{\mathrm{HII}}(Z_{\mathrm{ref}})
&=\log_{10}\!\left(\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}\right)
+\Delta_{\mathrm{calibration}}+\Delta_{\mathrm{excitation}},\\
\log_{10}[C_\alpha\mathcal L_\alpha]
&=\log_{10}\Sigma_{\mathrm{SFR}}+\Delta_{\mathrm{H}\alpha}.
\end{aligned}
\tag{15}
$$

Subtract the mean of each line, multiply term by term and average. Collect the two calibration products against total Hα. Everything below refers to one fixed set of positions at one time.

$$
\boxed{
\begin{aligned}
&\operatorname{Cov}_\varphi(\mathcal A_{\mathrm{mixed}},\log_{10}[C_\alpha\mathcal L_\alpha])\\
&\quad=\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\qquad+\operatorname{Cov}_\varphi(\Delta_{\mathrm{excitation}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\qquad+\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\Delta_{\mathrm{H}\alpha})\\
&\qquad+\operatorname{Cov}_\varphi(\Delta_{\mathrm{excitation}},\Delta_{\mathrm{H}\alpha})\\
&\qquad+\operatorname{Cov}_\varphi(\Delta_{\mathrm{calibration}},\log_{10}[C_\alpha\mathcal L_\alpha]).
\end{aligned}}
\tag{16}
$$

The first term is physical. The second changes only the abundance estimate, the third only the SFR estimate. The fourth is the joint contribution. It remains even if the two separate offsets have been evaluated against the true maps. The last term vanishes for a spatially constant calibration offset.

### Step 12. Recover the covariance by correcting both maps

Use (15) in reverse. Constants cancel, and (11) fixes the sign of the SFR correction.

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\operatorname{Cov}_\varphi\!\Big(
\mathcal A_{\mathrm{mixed}}-\Delta_{\mathrm{excitation}}-\Delta_{\mathrm{calibration}},\\
&\hspace{100pt}\log_{10}[C_\alpha\mathcal L_\alpha]+\log_{10}(1-w_{\mathrm{HOLMES}})\Big).
\end{aligned}
\tag{17}
$$

Equation (17) is an identity. To use it we must infer the offsets. Regressing the diagnostic on the HOLMES fraction and removing that entire trend can also remove physical covariance. At fixed old luminosity, $w_{\mathrm{HOLMES}}$ is a deterministic function of the physical SFR through (10)–(11). The needed correction is the excitation response **at fixed composition**.

## 7. Account for the interaction with stripping

### Step 13. Specify which population change is being measured

For a given gas state, define the change in the covariance produced by using the mixed spectrum and total Hα in place of compact H II excitation and the young SFR,

$$
\begin{aligned}
\Delta_{\mathrm{populations}}\operatorname{Cov}
={}&\operatorname{Cov}_\varphi(\mathcal A_{\mathrm{mixed}},\log_{10}[C_\alpha\mathcal L_\alpha])\\
&-\operatorname{Cov}_\varphi(\mathcal A_{\mathrm{HII}}(Z_{\mathrm{gas}}),
\log_{10}\Sigma_{\mathrm{SFR}}).
\end{aligned}
\tag{18}
$$

Calculate (18) in each history separately. In this comparison the young-star Hα budget is preserved when leaked light is reassigned to compact H II regions. The H II reference keeps the diagnostic's own abundance response. The old photons in the mixed state affect both axes.

For the two histories, add and subtract each one's pure H II covariance. Further separate the calibration residual using the first line of (14).

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\operatorname{Cov}_{\mathrm{apparent}}
={}&\Delta_{\mathrm{strip}}\operatorname{Cov}_{\mathrm{physical}}\\
&+\Delta_{\mathrm{strip}}\operatorname{Cov}_\varphi
(\Delta_{\mathrm{calibration}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&+\left[\Delta_{\mathrm{populations}}\operatorname{Cov}\right]_{\mathrm{stripped}}\\
&-\left[\Delta_{\mathrm{populations}}\operatorname{Cov}\right]_{\mathrm{starved}} .
\end{aligned}
\tag{19}
$$

Here $\Delta_{\mathrm{strip}}$ always means stripped minus starved at the same elapsed time. The last two lines are the interaction. Stripping changes the luminosity fractions even if the old stellar column and emitted power per unit old mass remain identical. Counting that change twice would overestimate the total effect.

### Step 14. If needed, distinguish HOLMES from leaked light

At fixed gas composition, first evaluate the four diagnostic values with compact H II alone, with HOLMES only added, with leakage only added and with both present. In the first three cases set the omitted $w_{\mathrm{HOLMES}}$ or $f_{\mathrm{leak}}$ to zero, holding the other at its value for that region. The part that cannot be assigned to either change alone is

$$
\begin{aligned}
\Delta_{\mathrm{interaction}}\mathcal A
={}&\mathcal A(w_{\mathrm{HOLMES}},f_{\mathrm{leak}})
-\mathcal A(w_{\mathrm{HOLMES}},0)\\
&-\mathcal A(0,f_{\mathrm{leak}})+\mathcal A(0,0).
\end{aligned}
\tag{20}
$$

Add this to the two separate changes from $\mathcal A(0,0)$ to recover $\Delta_{\mathrm{excitation}}$. The same expansion applies inside the covariances in (16). A unique division of the interaction between HOLMES and leakage requires a convention. Keeping it explicit avoids an arbitrary assignment.


## 8. When do the emission lines determine the mixture?

### Step 15. Solve for the fractions at each trial metallicity

For a candidate $Z_{\mathrm{gas}}$ evaluate all three component spectra. Substitute $w_{\mathrm{HII}}=1-w_{\mathrm{HOLMES}}-w_{\mathrm{leak}}$ into (13). For each of N2, S2 and O3 solve the following equation with the same two weights,

$$
\begin{aligned}
&\mathcal R_{\ell/B}^{\mathrm{measured}}-\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})\\
&\quad=w_{\mathrm{HOLMES}}\left[
\mathcal R_{\ell/B}^{\mathrm{HOLMES}}(Z_{\mathrm{gas}})-\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})\right]\\
&\qquad+w_{\mathrm{leak}}\left[
\mathcal R_{\ell/B}^{\mathrm{leak}}(Z_{\mathrm{gas}})-\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})\right].
\end{aligned}
\tag{21}
$$

Two independent equations give the two weights. Find all trial metallicities that also predict the third ratio. Keep only nonnegative weights with $w_{\mathrm{HOLMES}}+w_{\mathrm{leak}}\le1$ and $w_{\mathrm{HOLMES}}<1$ for the log SFR. If (10) independently fixes the old luminosity, a single informative ratio at each trial metallicity gives

$$
\begin{aligned}
w_{\mathrm{leak}}
={}&\frac{\mathcal R_{\ell/B}^{\mathrm{measured}}-
(1-w_{\mathrm{HOLMES}})\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})}
{\mathcal R_{\ell/B}^{\mathrm{leak}}(Z_{\mathrm{gas}})-\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})}\\
&-\frac{w_{\mathrm{HOLMES}}\mathcal R_{\ell/B}^{\mathrm{HOLMES}}(Z_{\mathrm{gas}})}
{\mathcal R_{\ell/B}^{\mathrm{leak}}(Z_{\mathrm{gas}})-\mathcal R_{\ell/B}^{\mathrm{HII}}(Z_{\mathrm{gas}})}.
\end{aligned}
\tag{22}
$$

Use the other ratios to determine the abundance and test the solution. With noisy data fit the fluxes jointly. A near-zero denominator makes this single-ratio inversion unstable.

### Step 16. Check whether the responses are independent

For each line the two population responses are the bracketed differences in (21). At fixed total light fractions the third response is

$$
\left.\frac{\partial\mathcal R_{\ell/B}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{w_{\mathrm{HOLMES}},w_{\mathrm{leak}}}
=
\sum_{j\in\{\mathrm{HII},\mathrm{leak},\mathrm{HOLMES}\}}
w_j\frac{\partial\mathcal R_{\ell/B}^{j}}{\partial\log_{10}Z_{\mathrm{gas}}}.
\tag{23}
$$

Three linearly independent responses across the three ratios guarantee a regular local inverse. Multiple distant solutions can still exist. For abundance alone, its response must have a component outside the span of the unconstrained population responses to distinguish it at first order.

Paper II's fixed spectra have zero response in (23). Hα alone constrains only the sum of the two luminosities if the old contribution is unknown. Neither case supplies the missing chemical information.

## 8.1. Estimate the covariance directly from two ratios

### Remove the first-order effect of a measured HOLMES fraction

If an old luminosity estimate fixes $w_{\mathrm{HOLMES}}$, two informative ratios can suffice for small spatial fluctuations. Use (11) to recover the young SFR. Choose a representative composition, HOLMES fraction and young leakage fraction for the bin. Evaluate every partial derivative on this page at that same reference, holding the other two quantities fixed.

Take the first-order Taylor expansion of each log line ratio in $\log_{10}Z_{\mathrm{gas}}$, $w_{\mathrm{HOLMES}}$ and $f_{\mathrm{leak}}$. Multiply by the centred log SFR and average. The reference value drops out. Subtract the contribution from the measured spatial variation of the HOLMES fraction,

$$
\begin{aligned}
\operatorname{Cov}^{\mathrm{adjusted}}_{\ell/B,\mathrm{SFR}}
={}&\operatorname{Cov}_\varphi\!\left(\log_{10}\mathcal R_{\ell/B}^{\mathrm{mixed}},
\log_{10}\Sigma_{\mathrm{SFR}}\right)\\
&-\frac{\partial\log_{10}\mathcal R_{\ell/B}^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}
\operatorname{Cov}_\varphi(w_{\mathrm{HOLMES}},\log_{10}\Sigma_{\mathrm{SFR}}).
\end{aligned}
$$

The remaining two terms have distinct physical responses,

$$
\begin{aligned}
\operatorname{Cov}^{\mathrm{adjusted}}_{\ell/B,\mathrm{SFR}}
\simeq{}&\frac{\partial\log_{10}\mathcal R_{\ell/B}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&+\frac{\partial\log_{10}\mathcal R_{\ell/B}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
\operatorname{Cov}_\varphi(f_{\mathrm{leak}},\log_{10}\Sigma_{\mathrm{SFR}}).
\end{aligned}
$$

### Eliminate the unknown leakage covariance

Multiply the N2 equation by the S2 leakage response and the S2 equation by the N2 leakage response. Subtract and divide by the remaining abundance coefficient.

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\simeq\frac{
\displaystyle
\operatorname{Cov}^{\mathrm{adjusted}}_{\mathrm{N2,SFR}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
-\operatorname{Cov}^{\mathrm{adjusted}}_{\mathrm{S2,SFR}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
}{
\displaystyle
\frac{\partial\log_{10}\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
-
\frac{\partial\log_{10}\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
}.
\end{aligned}
$$

A small denominator amplifies errors. Use another line pair or the full nonlinear model. If the deviations in all three inputs and log SFR scale together, the omitted quadratic line terms multiply a first-order SFR residual. The absolute covariance error is then of third order in the fluctuation amplitude.

For the ring in §15 at 1 Gyr, using the mean HOLMES fraction and a reference $f_{\mathrm{leak}}=0.30$ gives $-2.044\times10^{-4}$ compared with the exact $-2.036\times10^{-4}\,\mathrm{dex}^2$. At 0.1 Gyr a poor reference of 0.40 even gives the wrong sign for the weak signal. A fixed linear correction can fail as the mean state changes.

## 9. Construct a solvable metallicity response

### Step 17. Choose a controlled extension of the Paper II spectra

To demonstrate an exact separation, take $Z_{\mathrm{ref}}=0.014$. At this composition use the [4 October notebook](../../further/20261004_Numerical_Simple_Gas_Fading_and_BPT_Model.ipynb) young spectrum as the compact H II reference and retain its HOLMES spectrum. Introduce an illustrative leaked spectrum. The table gives **linear** ratios or multiplicative contrasts.

$$
\begin{array}{lrrr}
&\mathrm{N2}&\mathrm{S2}&\mathrm{O3}\\
\hline
\text{Compact H II ratio at reference}&10^{-1}&10^{-1.2}&10^{-0.5}\\
\text{HOLMES ratio / compact ratio}&10^{1.25}&10^{1.40}&10^{1.00}\\
\text{Leaked ratio / compact ratio}&1.8&4.0&1.2
\end{array}
$$

Hold the contrasts in the last two rows fixed as composition changes. For each source $j$ choose the same positive logarithmic response in N2 and S2, and its negative in O3.

$$
\begin{aligned}
\frac{\mathcal R_{\mathrm{N2}}^j(Z_{\mathrm{gas}})}
{\mathcal R_{\mathrm{N2}}^j(Z_{\mathrm{ref}})}
=\frac{\mathcal R_{\mathrm{S2}}^j(Z_{\mathrm{gas}})}
{\mathcal R_{\mathrm{S2}}^j(Z_{\mathrm{ref}})}
&=\left(\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}\right)^{1/(2\times0.214)},\\
\frac{\mathcal R_{\mathrm{O3}}^j(Z_{\mathrm{gas}})}
{\mathcal R_{\mathrm{O3}}^j(Z_{\mathrm{ref}})}
&=\left(\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}\right)^{-1/(2\times0.214)} .
\end{aligned}
\tag{24}
$$

These are chosen response curves. The equal N2 and S2 slopes and constant contrasts are assumptions for this example. Only one physical metal mass surface density evolves.

### Step 18. Derive the exact abundance bias

The Paper I M13 diagnostic gives $\mathcal A=8.533-0.214\log_{10}(\mathcal R_{\mathrm{O3}}/\mathcal R_{\mathrm{N2}})$. Dividing the O3 response by the N2 response doubles the negative exponent in (24). Multiplication by $-0.214$ gives unit response to log metal fraction. Thus $\mathcal A_{\mathrm{HII}}=8.426+\log_{10}(Z_{\mathrm{gas}}/Z_{\mathrm{ref}})$ and $\Delta_{\mathrm{calibration}}=0$ here by construction.

Factor each compact ratio out of (13). Its remaining multiplier is one plus the two light fractions times their excess contrasts. Subtracting the compact abundance gives

$$
\boxed{
\Delta_{\mathrm{excitation}}
=0.214\log_{10}\!\left[
\frac{1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}}
{1+9w_{\mathrm{HOLMES}}+0.2w_{\mathrm{leak}}}
\right].}
\tag{25}
$$

This result is exact for finite mixtures in (24). It illustrates how to convert a calibrated line response into a correction. M13 alone does not establish the relationship between that diagnostic and total metal mass fraction in real gas.

## 10. Recover the physical maps explicitly

### Step 19. Use [S II]/[N II] to solve for leakage

Divide the measured linear [S II]/[N II] ratio by the compact reference value $10^{-0.2}$. In this section $\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}$ denotes that observable. The identical abundance factors in (24) cancel.

$$
\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}
=\frac{\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}/\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{10^{-0.2}}
=\frac{1+(10^{1.40}-1)w_{\mathrm{HOLMES}}+3w_{\mathrm{leak}}}
{1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}}.
\tag{26}
$$

Multiply through by the denominator. Put both terms in $w_{\mathrm{leak}}$ on the same side and divide by their coefficient. With the old luminosity known from (10),

$$
\begin{aligned}
w_{\mathrm{leak}}
={}&\frac{\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}-1}
{3-0.8\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}}\\
&+w_{\mathrm{HOLMES}}\,
\frac{(10^{1.25}-1)\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}-(10^{1.40}-1)}
{3-0.8\mathcal R_{\mathrm{S2/N2}}^{\mathrm{relative}}}.
\end{aligned}
\tag{27}
$$

Obtain $f_{\mathrm{leak}}=w_{\mathrm{leak}}/(1-w_{\mathrm{HOLMES}})$. Remove the N2 multiplier before inverting (24),

$$
\frac{Z_{\mathrm{gas}}}{Z_{\mathrm{ref}}}
=\left[
\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}/10^{-1}}
{1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}}
\right]^{2\times0.214}.
\tag{28}
$$

Predict O3 from (13) and (24) as a check. Alternatively use (25) with (17). With exact spectra the two estimates coincide.

### Step 20. Solve even if the old column is unknown in this example

Multiply N2 by O3. Opposite exponents remove the metallicity again.

$$
\begin{aligned}
\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}\mathcal R_{\mathrm{O3}}^{\mathrm{mixed}}}{10^{-1.5}}
={}&[1+(10^{1.25}-1)w_{\mathrm{HOLMES}}+0.8w_{\mathrm{leak}}]\\
&\times[1+9w_{\mathrm{HOLMES}}+0.2w_{\mathrm{leak}}].
\end{aligned}
\tag{29}
$$

Insert (27) into (29) to obtain a quadratic in $w_{\mathrm{HOLMES}}$. The relative ratio in (26) lies between 1 and $4/1.8$ for any mixture. The slope in (27) increases over this range from $-3.335$ approximately. Thus both factors in (29) are positive and strictly increasing along the physical part of (27). There is at most one feasible root. If one exists, use (28) and (11). This uniqueness depends on the specified responses.

## 11. The same O3N2 and Hα can hide opposite signs

### Step 21. Construct three solutions with identical observables

Take two equal areas with $\Sigma_*^{\mathrm{old}}=4\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$ and $w_{\mathrm{HOLMES}}=0.08$ and $0.03$. Their physical SFR surface densities from (10)–(11) are 0.002200 and 0.006186 in $M_\odot\,\mathrm{yr}^{-1}\mathrm{kpc}^{-2}$. Fix their apparent M13 abundances at 8.457514 and 8.446510, the values obtained for $Z_{\mathrm{ref}}$ and $f_{\mathrm{leak}}=0.15$ in both.

Vary the two young leakage fractions. For every choice impose the same apparent abundance and Hα in each area by solving (25) for the corresponding physical composition,

$$
Z_{\mathrm{gas},i}=Z_{\mathrm{ref}}\,
10^{\mathcal A_{\mathrm{mixed},i}-8.426-\Delta_{\mathrm{excitation},i}} .
\tag{30}
$$

For two equal areas the covariance is one quarter of the product of the two log differences. The inferred covariance from O3N2 and total Hα stays fixed at $-11.718\times10^{-4}\,\mathrm{dex}^2$.

$$
\begin{array}{ccrrr}
f_{\mathrm{leak,low\ SFR}}& f_{\mathrm{leak,high\ SFR}}&
Z_{\mathrm{low\ SFR}}&Z_{\mathrm{high\ SFR}}&\text{Physical covariance}\\
\hline
0.00&0.30&0.014091&0.013859&-8.071\times10^{-4}\\
0.15&0.15&0.014000&0.014000&0\\
0.30&0.00&0.013915&0.014156&+8.373\times10^{-4}
\end{array}
$$

![Identical apparent covariance with both signs of physical covariance](assets/20261222_covariance_separation/same_observables.png)

**Figure 1.** The two fractions sum to 0.30 in this constructed family. The left panel fixes the two O3N2 indices, Hα luminosities and old columns. The right panel shows which extra measurement changes. The separate N2 and O3 ratios can also change. The degeneracy applies to the compressed index and Hα.

### Step 22. Interpret the extra information

All three pairs satisfy the illustrative selection in §17. Restricting the sample to H II spectra leaves this ambiguity. In this model [S II]/[N II] resolves it through (27). A real [S II]/[N II] ratio can also change with abundance and gas conditions. The cancellation in (26) must be tested for the intended sample.

## 12. Bound the sign when leakage is uncertain

### Step 23. Turn allowed mixtures into metallicity intervals

Suppose (11) fixes the physical SFR, while $f_{\mathrm{leak}}$ is only bounded in each region. In (25), at fixed $w_{\mathrm{HOLMES}}$ the sign of the derivative with respect to $w_{\mathrm{leak}}$ is the sign of

$$
0.8[1+9w_{\mathrm{HOLMES}}]
-0.2[1+(10^{1.25}-1)w_{\mathrm{HOLMES}}]>0 .
\tag{31}
$$

The terms containing $w_{\mathrm{leak}}$ cancel. Thus the largest permitted leakage gives the lowest metallicity in (30). More generally search the allowed response model for the smallest and largest feasible metal fractions $Z_{\mathrm{gas},i}^{\mathrm{minimum}}$ and $Z_{\mathrm{gas},i}^{\mathrm{maximum}}$ jointly consistent with the data being used.

### Step 24. Remove the unknown mean metallicity

The weighted SFR residuals sum to zero. The term containing the mean log metallicity therefore cancels in (2), leaving

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\sum_i p_i\,\log_{10}Z_{\mathrm{gas},i}
\left[\log_{10}\Sigma_{\mathrm{SFR},i}
-\langle\log_{10}\Sigma_{\mathrm{SFR}}\rangle_\varphi\right].
\end{aligned}
\tag{32}
$$

At known SFR the expression is linear in each unknown log metallicity. For the largest possible covariance choose the higher metallicity where the SFR residual is positive and the lower metallicity where it is negative. Reverse those choices for the minimum.

$$
\boxed{
\begin{aligned}
\operatorname{Cov}_{\mathrm{maximum}}
={}&\sum_i p_i\max_{Z\in\{Z_{\mathrm{gas},i}^{\mathrm{minimum}},Z_{\mathrm{gas},i}^{\mathrm{maximum}}\}}
\left\{\log_{10}Z\,
\left[\log_{10}\Sigma_{\mathrm{SFR},i}
-\langle\log_{10}\Sigma_{\mathrm{SFR}}\rangle_\varphi\right]\right\}.
\end{aligned}}
\tag{33}
$$

Replace the maximum in (33) by a minimum for the lower limit. These bounds are exact when each region can independently reach either endpoint. If a common template or spatial constraint ties regions together, the independent bounds remain conservative provided every feasible solution lies inside the intervals.

**If the upper limit is negative, no allowed mixture can remove the negative physical covariance.** If both signs remain possible, the sign is unresolved by these observables alone. If the SFR is uncertain too, optimise the two maps jointly or repeat the bounds conditional on each admissible SFR map. Varying SFR also changes its mean.


## 13. How fast does each physical contrast appear?

### Step 25. Expand around a common, unrestricted initial state

To isolate the new azimuthal structure, take a ring with common initial columns, metallicities and coefficients, including a common old stellar column. Only $\gamma_{\mathrm{strip}}(\varphi)$ varies at onset. Keep the full ring and a common elapsed time. The initial derivatives in (7) can be positive, negative or zero.

The initial molecular derivative is the same with and without stripping. The initial derivative of the supply differs by $-\gamma_{\mathrm{strip}}\Sigma_\Phi(0)$. Differentiating their ratio shows that the terms containing $d\Sigma_{\mathrm{H_2}}/dt$ cancel in the difference,

$$
\left.\Delta_{\mathrm{strip}}\frac{d}{dt}
\left[\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}\right]\right|_{t=0}
=-\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)} .
\tag{34}
$$

Differentiate (7) and insert (34). The other terms are identical at onset. Multiplication by $t^2/2$ gives the first paired log offsets,

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}
&=-\frac{t^2}{2\ln(10)}\gamma_{\mathrm{strip}}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}+O(t^3),\\
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}
&=\frac{t^2}{2\ln(10)}\gamma_{\mathrm{strip}}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]+O(t^3).
\end{aligned}
\tag{35}
$$

### Step 26. Centre and multiply

The common starvation histories cancel after centring. Subtracting the mean of each line in (35) replaces $\gamma_{\mathrm{strip}}$ by $\gamma_{\mathrm{strip}}-\langle\gamma_{\mathrm{strip}}\rangle_\varphi$. Multiply the two residuals and average.

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=-\frac{t^4}{4[\ln(10)]^2}
\left[\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\right]^2
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})+O(t^5).
\end{aligned}
\tag{36}
$$

Metal-poor supply gives a negative leading covariance. Equal compositions cancel the fourth-order term. For positive yield, enrichment first builds the abundance difference and the physical covariance then starts at order $t^5$, as derived in the [spatial note, §10](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md). In a structured ring the first two terms of (9) can already change the covariance at order $t^2$. These powers describe the stated initial conditions.

## 14. Can timing distinguish the two mechanisms?

### Step 27. Let the HOLMES fraction change as the young light fades

Hold the old light constant. Differentiating (10) at fixed old luminosity gives

$$
\begin{aligned}
\frac{\partial w_{\mathrm{HOLMES}}}{\partial\log_{10}\Sigma_{\mathrm{SFR}}}
&=-\ln(10)\,w_{\mathrm{HOLMES}}(1-w_{\mathrm{HOLMES}}),\\
\frac{\partial\log_{10}[C_\alpha\mathcal L_\alpha]}{\partial\log_{10}\Sigma_{\mathrm{SFR}}}
&=1-w_{\mathrm{HOLMES}} .
\end{aligned}
\tag{37}
$$

First hold $f_{\mathrm{leak}}$ spatially uniform. Expand the diagnostic at onset in $\log_{10}Z_{\mathrm{gas}}$ and $w_{\mathrm{HOLMES}}$ using (35) and (37). In the partial derivative with respect to the HOLMES fraction, changing the old fraction reduces the total young fraction while preserving its internal split. Both partial derivatives are evaluated at the initial state.

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\mathcal A_{\mathrm{mixed}},\log_{10}[C_\alpha\mathcal L_\alpha])\\
&=-\frac{t^4[1-w_{\mathrm{HOLMES}}(0)]}{4[\ln(10)]^2}
\left[\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\right]^2
\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})\\
&\quad\times\Bigg\{
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\left.\frac{\partial\mathcal A_{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_0\\
&\qquad+\ln(10)\,w_{\mathrm{HOLMES}}(0)[1-w_{\mathrm{HOLMES}}(0)]
\left.\frac{\partial\mathcal A_{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}\right|_0
\Bigg\}+O(t^5).
\end{aligned}
\tag{38}
$$

**Both terms can start at fourth order.** The second survives even when $Z_\Phi=Z_{\mathrm{gas}}(0)$. A fourth-order apparent covariance can then precede the fifth-order chemical signal.

### Step 28. Allow the leakage fraction to change differently around the ring

For a common initial $f_{\mathrm{leak}}$ but a spatially varying first derivative, the new abundance residual is proportional to $t$. Multiply it by the order-$t^2$ residual of log total Hα. The leading apparent covariance becomes

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\mathcal A_{\mathrm{mixed}},\log_{10}[C_\alpha\mathcal L_\alpha])\\
&=-\frac{t^3[1-w_{\mathrm{HOLMES}}(0)]}{2\ln(10)}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left.\frac{\partial\mathcal A_{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}\right|_0\\
&\quad\times\operatorname{Cov}_\varphi\!\left(
\left.\frac{\partial f_{\mathrm{leak}}}{\partial t}\right|_0,\gamma_{\mathrm{strip}}\right)+O(t^4).
\end{aligned}
\tag{39}
$$

Its sign depends on the response of the diagnostic and where leakage changes fastest. H I stripping alone does not specify that leakage history.

## 15. Evaluate each contribution in Disc A

### Step 29. Retain the non-equilibrium ring at 4 kpc

Use the 360 directions from the [timing calculation](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.md). At onset take $\Sigma_{\mathrm{H_2}}=10$ and $\Sigma_{\mathrm{HI}}=16$ in $M_\odot\,\mathrm{pc}^{-2}$, with $Z_{\mathrm{gas}}(0)=0.014$ and $Z_\Phi=0.007$. Set $\tau_{\mathrm{conv}}=\tau_{\mathrm{dep}}=2$ Gyr, $R=\eta=0.4$, $y=0.010$ and $\Sigma_*^{\mathrm{old}}=4\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$.

The initial rate $d\ln\Sigma_{\mathrm{SFR}}/dt=+0.3\,\mathrm{Gyr}^{-1}$ coexists with $dZ_{\mathrm{gas}}/dt=-0.0026\,\mathrm{Gyr}^{-1}$. The initial HOLMES fraction is 0.03685. To test the effect of redistribution, choose an example in which the young leakage fraction rises more rapidly where H I is removed more rapidly,

$$
\begin{aligned}
\gamma_{\mathrm{strip}}(\varphi)&=(1.4+0.6\cos\varphi)\,\mathrm{Gyr}^{-1},\\
f_{\mathrm{leak}}(\varphi,t)&=0.10+0.30[1-e^{-\gamma_{\mathrm{strip}}(\varphi)t}].
\end{aligned}
\tag{40}
$$

The second line is an illustrative assumption. It keeps $f_{\mathrm{leak}}=0.10$ in the starvation control. The gas histories are identical to those of Disc A. Its uniform starved ring has zero physical and apparent covariance. Here the physical covariance therefore equals the change attributable to stripping.

### Step 30. Compare the terms in equation (16)

The table gives covariances in units of $10^{-4}\,\mathrm{dex}^2$. Use (24) for the response. All directions pass the illustrative selection at the three epochs.

$$
\begin{array}{lrrr}
&0.1\ \mathrm{Gyr}&1\ \mathrm{Gyr}&2\ \mathrm{Gyr}\\
\hline
\text{Physical gas and SFR}&-0.001898&-2.03610&-6.19433\\
\text{Excitation on the abundance axis}&-0.002069&-0.26698&-0.45271\\
\text{Total H}\alpha\text{ on the SFR axis}&+0.000068&+0.08535&+0.38403\\
\text{Joint contribution}&+0.000075&+0.01118&+0.02801\\
\hline
\text{Apparent covariance}&-0.003824&-2.20655&-6.23499
\end{array}
$$

At 0.1 Gyr the apparent magnitude is about twice the physical value, although both are small. At 2 Gyr they differ by only 0.66 per cent because the excitation and total Hα terms largely cancel.

Equation (20) further separates the abundance-axis contribution at 1 Gyr. In the same units, HOLMES alone gives $-0.13456$, leaked light alone gives $-0.30129$, and their interaction gives $+0.16887$. Adding the three recovers $-0.26698$. This interaction is internal to the abundance estimate. The joint term in the table couples the errors on the two different axes.

At 1 Gyr, subtracting HOLMES light from Hα and modelling the spectrum as compact H II plus HOLMES while ignoring leakage gives $-2.16852\times10^{-4}\,\mathrm{dex}^2$. Using all three components recovers $-2.03610\times10^{-4}\,\mathrm{dex}^2$. The correction depends on the spectral response even when the old luminosity is known.


## 16. How much can we infer without a leakage map?

### Step 31. Retain only O3N2, total Hα and the old column

Generate the synthetic spectra with (40). Now withhold both the leakage history and the individual N2, S2 and O3 constraints from the inversion. Keep $0\le f_{\mathrm{leak},i}\le0.40$ independently in each direction. Hold the response curves fixed. The old column and Hα determine $w_{\mathrm{HOLMES}}$ and the physical SFR.

For the upper metallicity endpoint insert $w_{\mathrm{leak}}=0$ into (25) and (30). For the lower endpoint use $w_{\mathrm{leak}}=0.40(1-w_{\mathrm{HOLMES}})$. Insert the two maps into (33) and its minimum counterpart.

![Limits on the physical covariance when the leakage map is unknown](assets/20261222_covariance_separation/leakage_bounds.png)

**Figure 2.** The shaded interval contains all physical covariances compatible with these reduced inputs. The left panel enlarges the early evolution. The vertical scales differ by a factor of ten. The upper limit crosses zero at **0.499 Gyr**. Until complete selection ends, the sign then stays negative for every permitted leakage map.

### Step 32. Compare the bounds at two times

$$
\begin{array}{lrrr}
\text{Time} & \text{Minimum}& \text{True covariance} & \text{Maximum}\\
\hline
0.2\ \mathrm{Gyr}&-0.1414&-0.0220&+0.0740\\
1.0\ \mathrm{Gyr}&-3.2051&-2.0361&-1.1831
\end{array}
$$

All entries are in $10^{-4}\,\mathrm{dex}^2$. At 0.2 Gyr both signs are possible. At 1 Gyr the permitted leakage cannot explain away the negative covariance. In this uniform ring the physical control covariance is known to be zero.

These bounds assume exact fluxes and the stated range of spectra. They have no confidence level. The time at which a noisy observation can distinguish the covariance from zero also depends on the measurement errors and the number of independent spectra. The values of 0.499 Gyr here and 1.374 Gyr in the visibility note address different questions and use different spectra.

## 17. Keep the measured area fixed during correction

### Step 33. Separate a change of sample from a change of excitation

Let the selected area contain regions passing the line and spatial criteria at the epoch of interest. Use identical positions for the physical and apparent maps within that area. Adding and subtracting the physical covariance over the selected area gives

$$
\begin{aligned}
&\operatorname{Cov}_{\mathrm{apparent,selected}}
-\operatorname{Cov}_{\mathrm{physical,complete}}\\
&=\left[\operatorname{Cov}_{\mathrm{apparent,selected}}
-\operatorname{Cov}_{\mathrm{physical,selected}}\right]\\
&\quad+\left[\operatorname{Cov}_{\mathrm{physical,selected}}
-\operatorname{Cov}_{\mathrm{physical,complete}}\right].
\end{aligned}
\tag{41}
$$

The first bracket follows from (16) with the selected weights. The second requires information about regions outside the sample. Correcting every surviving spectrum leaves that term in place.

![Opposing contributions to covariance and the separate effect of lost coverage](assets/20261222_covariance_separation/covariance_budget.png)

**Figure 3.** On the left, excitation and SFR biases partially cancel before selection changes. On the right, the corrected and apparent curves nearly coincide as high-contrast regions leave. The warm band indicates partial coverage. The grey band has no eligible H II sample.

### Step 34. Recalculate selection with the new spectra

Use the [visibility note, §§5–6 and 9](20261222%20Observable%20lifetime%20of%20chemical%20signatures%20under%20HI%20stripping.md) assumptions for all six raw detections, BPT error displacements, equivalent width, spectral width and continuum quality. Recompute the line fluxes using (24). The strict test first loses a direction at 2.251 Gyr and loses the last at 2.959 Gyr for (40). At 2.5 Gyr, 177 of 360 directions remain. The full physical covariance is $-7.605\times10^{-4}\,\mathrm{dex}^2$. The recovered covariance on the surviving area is $-2.372\times10^{-4}\,\mathrm{dex}^2$.

The earlier 3.875 Gyr first exit used fixed spectra. Changing the abundance response alone with $f_{\mathrm{leak}}=0$ gives 2.453 Gyr in this example. These differences measure sensitivity to assumptions. The new spectra are illustrative and provide no empirical revision to MAUVE lifetimes.

## 18. A negative covariance can conceal a positive effect

### Step 35. Start with a structured ring

Keep the rates, yields and leakage prescription from §15. At the same radius, let both initial gas columns vary by a common factor, and let the initial metallicity and old stellar mass vary too.

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(\varphi,0)&=10\times10^{0.09\cos\varphi}\ M_\odot\,\mathrm{pc}^{-2},\\
\Sigma_{\mathrm{HI}}(\varphi,0)&=16\times10^{0.09\cos\varphi}\ M_\odot\,\mathrm{pc}^{-2},\\
Z_{\mathrm{gas}}(\varphi,0)&=0.014\,10^{-0.04\cos\varphi},\\
Z_\Phi(\varphi)&=0.5Z_{\mathrm{gas}}(\varphi,0),\\
\Sigma_*^{\mathrm{old}}(\varphi)&=4\times10^8(1+0.25\sin\varphi)\ M_\odot\,\mathrm{kpc}^{-2}.
\end{aligned}
\tag{42}
$$

The initial covariance is $-0.04\times0.09/2=-0.0018\,\mathrm{dex}^2$. The common gas scaling preserves the initial fractional gas supply rate. The stellar and gas patterns remain the same at onset in both histories. The starved calculation sets $\gamma_{\mathrm{strip}}=0$ in the supply and leakage histories.

### Step 36. Subtract the paired covariances at 1 Gyr

All directions qualify in both histories. In units of $10^{-4}\,\mathrm{dex}^2$,

$$
\begin{array}{lrrr}
&\text{Stripped}&\text{Starved}&\text{Difference}\\
\hline
\text{Physical covariance}&-5.7911&-14.8217&+9.0307\\
\text{Change from mixed populations}&+0.2822&-0.3644&+0.6467\\
\text{Apparent covariance}&-5.5088&-15.1862&+9.6774
\end{array}
$$

The three physical terms in (9) are $+6.0502$, $+5.0500$ and $-2.0696$ in the same units. The two stripping responses correlate negatively with one another. Their coupling to the starved maps dominates that contribution. **Stripping weakens the anti-correlation** despite the negative covariance in the stripped ring.

### Step 37. Bound the effect itself

The lowest allowed difference equals the stripped lower bound minus the starved upper bound when both can be attained independently. The upper difference uses the opposite endpoints. Applying §12 separately to the two synthetic sets of observables gives

$$
\begin{aligned}
\text{Stripped range}&=[-7.3624,-3.4330]\times10^{-4}\,\mathrm{dex}^2,\\
\text{Starved range}&=[-18.1730,-11.6444]\times10^{-4}\,\mathrm{dex}^2,\\
\Delta_{\mathrm{strip}}\operatorname{Cov}_{\mathrm{physical}}
&\in[+4.2820,+14.7400]\times10^{-4}\,\mathrm{dex}^2 .
\end{aligned}
\tag{43}
$$

Both histories are available in this experiment. A real snapshot cannot supply the missing control simply by correcting the excitation of its observed regions.

## 19. Propagate the errors shared by the two maps

### Step 38. Account for the same line appearing on both axes

For the M13 example the abundance uses a difference of four log fluxes,

$$
\begin{aligned}
\mathcal A_{\mathrm{mixed}}
=8.533+0.214\big[&
\log_{10}F_{\mathrm{N\,II}}-\log_{10}F_{\mathrm{H}\alpha}\\
&-\log_{10}F_{\mathrm{O\,III}}+\log_{10}F_{\mathrm{H}\beta}\big] .
\end{aligned}
\tag{44}
$$

Assume independent errors in these four log fluxes, a known attenuation correction and fixed geometry. The log total Hα SFR contains $+\log_{10}F_{\mathrm{H}\alpha}$. Its error covariance with (44) is therefore

$$
\operatorname{Cov}_{\mathrm{errors}}(\mathcal A_{\mathrm{mixed}},\log_{10}[C_\alpha\mathcal L_\alpha])
=-0.214\,\operatorname{Var}_{\mathrm{errors}}(\log_{10}F_{\mathrm{H}\alpha}).
\tag{45}
$$

An Hα log error of 0.020 dex gives $-8.56\times10^{-5}\,\mathrm{dex}^2$ per spectrum in this limiting example. A Balmer-decrement attenuation correction, reconstructed old luminosity or correlated line fits change the expression. Use the actual joint errors.

### Step 39. Include mean subtraction on the measured area

Write $\epsilon_{\mathrm{abundance},i}$ and $\epsilon_{\mathrm{SFR},i}$ for the zero-mean errors of both final log maps conditional on the true maps and a fixed selection. The mean product includes the same-location error covariance. The product of the means subtracts all pairs. Hence the additive bias is

$$
\begin{aligned}
\operatorname{Bias}_{\mathrm{noise}}(\operatorname{Cov}_\varphi)
={}&\sum_i p_i\operatorname{Cov}(\epsilon_{\mathrm{abundance},i},\epsilon_{\mathrm{SFR},i})\\
&-\sum_{i,j}p_i p_j\operatorname{Cov}(\epsilon_{\mathrm{abundance},i},\epsilon_{\mathrm{SFR},j}).
\end{aligned}
\tag{46}
$$

For independent equal areas with common within-aperture covariance this is $(1-1/N)$ times that covariance. If selection uses the same noisy fluxes, errors in the retained sample can have nonzero means. Simulate or fit the joint flux, selection and calibration model, including the masks, shared spatial resolution and repeated binned values.

### Step 40. Test the assumed response on a line kept out of the fit

At 1 Gyr in Disc A, increase the true S2 exponent in (24) by 0.30 but invert with the original slope. Supply the exact old column and infer the gas-phase metal fraction from N2 and S2. The recovered covariance changes to $-1.8503\times10^{-4}\,\mathrm{dex}^2$, about 9 per cent weaker than the truth. The largest residual in the withheld log O3 is only 0.0080 dex. The test needs enough precision to detect a consequential mismatch.

## 20. A practical analysis for MAUVE

### What to measure and report

**Fix the comparison.** Use the same physical resolution and positions in a narrow radial or stellar-mass bin. Record the coverage and use the same area weights for every term in (16). Compute galaxy-level statistics before any ensemble average. Report the distinction between a same-position covariance and the rank or lagged measurements in Paper I.

**Constrain the Balmer decomposition.** Use the old stellar population and its uncertainty to predict an absorbed HOLMES luminosity. Vary the ionizing rate per unit old mass and absorption fraction. Compare the remaining young luminosity with an independent SFR constraint where possible. Distinguish emission from neighbouring regions, shocks or active nuclei from the assumed local sources. An NSF category alone cannot establish the source.

**Constrain the abundance response.** Use corrected N2, S2 and O3 fluxes together with genuinely independent spectral information. Check the responses in (23) over the relevant metallicity range, allowing for gas conditions and element ratios. Multiple calibrations built from the same index add no new line information. Compare predicted and withheld ratios. If a family of responses remains feasible, report the range from (33) with measurement uncertainties.

**Estimate the stripping contribution.** Compare with controls or forward histories matched in initial structure, gas content, radius and stellar mass. Report the physical covariance on the retained area, its paired change, the population terms, their interaction with stripping and the area that has been lost. If the matched control is unconstrained, stop at the physical covariance or its bounds. The sign of (3) then remains open.

### Numerical verification and source files

The [verification script](assets/20261222_covariance_separation/verify_separation.py) uses the [visibility script](assets/20261222_chemical_visibility/verify_visibility.py) and its [Disc A dependency](assets/20261222_metallicity_peaks/verify_peaks.py). It reads no observed maps. From the bathtub directory run

~~~sh
/opt/miniconda3/envs/ICRAR/bin/python \
  assets/20261222_covariance_separation/verify_separation.py \
  --figures "$TMPDIR/mauve-covariance-separation"
~~~

- Six gas and metal integrations at 101 epochs, including no supply and both rate orderings, agree with the analytic histories to $2.2\times10^{-13}$ in units of the initial molecular column.
- In 20,000 noiseless test spectra the full inversion and the inversion with an independently supplied old column recover the input maps. The largest absolute covariance discrepancy across 80 unequal-weight groups is below $1.2\times10^{-17}\,\mathrm{dex}^2$.
- The bounds agree with all 64 endpoint assignments for six unequal areas. The early-time coefficients reproduce the predicted third, fourth and fifth powers in their respective cases.

These tests verify the algebra and synthetic implementation. The spectral responses, spatial coupling, history of leakage and unobserved comparison history remain physical inputs to infer. Treat the long integrations as model histories of independently evolving regions. Following the same individual H II regions for gigayears would exceed the local interpretation of Paper I.
