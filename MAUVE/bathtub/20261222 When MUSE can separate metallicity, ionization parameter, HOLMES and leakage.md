# What can four MUSE line ratios tell us?

**MAUVE · Direction 1** | Analytical working note | 22 December 2026

## Metallicity, ionization parameter, HOLMES and leakage

Consider a region in a galaxy undergoing H I stripping. Its gas composition can change as the supply of new gas declines. The ionization parameter of the compact H II regions can change as the young stars fade. Emission powered by hot low-mass evolved stars (HOLMES) and by leaked young-star photons can account for different fractions of the light we still detect. Can we measure all four effects separately?

**Three ratios leave at least one ambiguity when all four quantities are free.** An independent constraint on the HOLMES contribution can supply the missing information. A fourth ratio, such as [O I]/Hα, offers another route.

**Four ratios can separate small changes if two tests pass.** First, the two changes in the illuminating population must produce different spectral changes. Then, once we have adjusted those two light fractions to keep two measured ratios fixed, enrichment and a change in ionization parameter must move the other two ratios in different directions. The explicit tests are in §§4–8.

**Two locally distinct solutions can still give identical spectra.** In §12 the same four ratios permit two metal fractions separated by 0.198 dex. Both solutions use positive light fractions and both pass the local tests. They even allow opposite signs of the metallicity–SFR covariance in §13. This counterexample uses a local photoionization grid for compact H II emission and illustrative spectra for the other components. It establishes a possibility within that model.

## Where the observations enter

I checked the 30 Paper II galaxies using the same six-line selection as the [previous calculation](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md). Of 2,043,376 selected spaxels, 1,275,375 also have [O I] detections under the same cuts. In 57.2 per cent of these seven-line spaxels the saved [S II] density equals the lower bound of the lookup table. This affects how much information the doublet can add. These are coverage measurements. They cannot tell us the fraction of spectra with a unique chemical solution.

## Reading the conclusions together

Sections 17–19 connect the spectral response to the evolving gas supply and quantify the effect of measurement errors. Sections 21–22 review the seven Direction 1 calculations, including which conclusions depend on a particular emission model. Throughout, $\Sigma_Z$ is the metal mass surface density of the star-forming reservoir.

## 1. Keep the gas and metal histories unrestricted at onset

### Step 1. Start with the physical variables of both papers

At any position take $\Sigma_{\mathrm{HI}}(0)\geq0$, $\Sigma_{\mathrm{H_2}}(0)>0$ and $\Sigma_Z(0)$ as independent inputs within their physical ranges. Define the linear mass fraction and the local star formation rate surface density by

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)&=\frac{\Sigma_Z(t)}{\Sigma_{\mathrm{H_2}}(t)},\\
\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{1}
$$

Assume the gas producing the lines samples this composition. In [Paper II](../../further/paper2.tex), after external replenishment stops, constant conversion and stripping rates give the molecular supply

$$
\Sigma_\Phi(t)=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
 \exp\!\left[-\left(\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}}\right)t\right].
\tag{2}
$$

### Step 2. Retain the rates of change of both maps

Using the [Paper I](../../further/paper1.tex) budget, take a returned fraction $R$, mass loading $\eta$, yield $y$ per mass locked in long-lived stars and remnants, and supply metallicity $Z_\Phi$. At fixed molecular depletion time and with well-mixed losses,

$$
\begin{aligned}
\frac{d\Sigma_{\mathrm{H_2}}}{dt}
 &=\Sigma_\Phi-(1-R+\eta)\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{dep}}},\\
\frac{d\Sigma_Z}{dt}
 &=Z_\Phi\Sigma_\Phi+y(1-R)\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{dep}}}
 -(1-R+\eta)\frac{\Sigma_Z}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{3}
$$

Divide the first equation by the molecular column. Subtract $Z_{\mathrm{gas}}$ times the first from the second and use the product rule for $\Sigma_Z=Z_{\mathrm{gas}}\Sigma_{\mathrm{H_2}}$. This gives

$$
\begin{aligned}
\frac{d\ln\Sigma_{\mathrm{SFR}}}{dt}
 &=\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}-\frac{1-R+\eta}{\tau_{\mathrm{dep}}},\\
\frac{dZ_{\mathrm{gas}}}{dt}
 &=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
 +\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}(Z_\Phi-Z_{\mathrm{gas}}).
\end{aligned}
\tag{4}
$$

Neither right-hand side has to vanish at onset. Equations (1)–(4) describe which physical state is reached. We still have to determine whether the light at that time distinguishes that state from other possible states.

## 2. Define the other three physical quantities

### Step 3. State which ionization parameter we are measuring

Use the ionization parameter of the compact H II component. At the illuminated face of the gas it is the incident number flux of hydrogen-ionizing photons divided by the hydrogen number density and the speed of light. For isotropic emission from a central source at distance $r_{\mathrm{source}}$ with no intervening absorption,

$$
\begin{aligned}
U_{\mathrm{HII}}(t)
 &=\frac{\Phi_{\mathrm{ionizing,\ incident}}(t)}
 {c\,n_{\mathrm H}(t)}\\
 &=\frac{Q_{\mathrm{ionizing}}(t)}
 {4\pi r_{\mathrm{source}}(t)^2 c\,n_{\mathrm H}(t)} .
\end{aligned}
\tag{5}
$$

Here $Q_{\mathrm{ionizing}}$ counts photons per second. This [incident-flux convention](https://research.usq.edu.au/download/2cb81da2b868ab6cb72916ae9165ada4a60a39b31478c8cf6cc00adefc09fed8/20062018/aa41907-21.pdf#page=5) distinguishes the ionizing flux from the gas supply $\Sigma_\Phi$. Differentiating the second line gives

$$
\frac{d\ln U_{\mathrm{HII}}}{dt}
 =\frac{d\ln Q_{\mathrm{ionizing}}}{dt}
 -2\frac{d\ln r_{\mathrm{source}}}{dt}
 -\frac{d\ln n_{\mathrm H}}{dt}.
\tag{6}
$$

The star formation history alone supplies no radius or density history. Each diffuse component can have a different local ionization parameter. In a four-quantity fit its value must be specified, independently constrained or tied to the fitted variables by a calibrated model. Fitting a separate free value for every component is a larger problem.

### Step 4. Distinguish a fraction of all light from a fraction of young light

With the Paper II photon budget, an Hα-to-SFR conversion $C_\alpha$, Hα energy per absorbed photon $\epsilon_\alpha$ and ionizing photon rate per old stellar mass $q_{\mathrm{H,HOLMES}}$, we have

$$
\begin{aligned}
\mathcal L_\alpha&=\frac{\Sigma_{\mathrm{SFR}}}{C_\alpha}
 +\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}},\\
w_{\mathrm{HOLMES}}&=\frac{\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}{\mathcal L_\alpha},\\
w_{\mathrm{leak}}&=(1-w_{\mathrm{HOLMES}})f_{\mathrm{leak}},\\
w_{\mathrm{HII}}&=(1-w_{\mathrm{HOLMES}})(1-f_{\mathrm{leak}}).
\end{aligned}
\tag{7}
$$

The young leakage fraction $f_{\mathrm{leak}}$ measures the share of young Balmer light produced by redistributed photons within the modelled area. The photons counted here ionize gas outside compact H II regions and still contribute to the local Balmer luminosity. Escape from the galaxy needs a separate photon budget.

## 3. Count the independent spectral measurements

### Step 5. Construct the ratios in linear units

Use the same aperture and resolution for all lines. Let $F$ denote an attenuation-corrected flux. The four ratios are

$$
\begin{aligned}
\mathcal R_{\mathrm{N2}}&=\frac{F_{[\mathrm{N\,II}]6583}}{F_{\mathrm{H}\alpha}},
&\mathcal R_{\mathrm{S2}}&=\frac{F_{[\mathrm{S\,II}]6716}+F_{[\mathrm{S\,II}]6731}}{F_{\mathrm{H}\alpha}},\\
\mathcal R_{\mathrm{O3}}&=\frac{F_{[\mathrm{O\,III}]5007}}{F_{\mathrm{H}\beta}},
&\mathcal R_{\mathrm{O1}}&=\frac{F_{[\mathrm{O\,I}]6300}}{F_{\mathrm{H}\alpha}} .
\end{aligned}
\tag{8}
$$

The local FITS labels use 6730 and 5006. Two other familiar diagnostics are already determined by these inputs,

$$
\begin{aligned}
\mathrm{O3N2}&=\log_{10}\mathcal R_{\mathrm{O3}}-\log_{10}\mathcal R_{\mathrm{N2}},\\
\frac{F_{[\mathrm{S\,II}]6716}+F_{[\mathrm{S\,II}]6731}}{F_{[\mathrm{N\,II}]6583}}
 &=\frac{\mathcal R_{\mathrm{S2}}}{\mathcal R_{\mathrm{N2}}}.
\end{aligned}
\tag{9}
$$

Adding either quantity to the four ratios duplicates spectral information. The two separate [S II] fluxes do contain one further contrast, examined in §15. A decrement used to solve for dust at fixed intrinsic Hα/Hβ supplies no further intrinsic line ratio.

### Step 6. Write the physical prediction

Assume common attenuation or a valid component correction, a common intrinsic Balmer decrement of 2.86 and one gas composition. The fractions of Hβ then equal those of Hα. Sum the numerator fluxes before dividing by their Balmer flux. For any ratio $\ell$ in (8),

$$
\begin{aligned}
\mathcal R_\ell^{\mathrm{mixed}}
={}&\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}},U_{\mathrm{HII}})\\
&+w_{\mathrm{HOLMES}}\left[\mathcal R_\ell^{\mathrm{HOLMES}}(Z_{\mathrm{gas}},U_{\mathrm{HII}})
 -\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}},U_{\mathrm{HII}})\right]\\
&+w_{\mathrm{leak}}\left[\mathcal R_\ell^{\mathrm{leak}}(Z_{\mathrm{gas}},U_{\mathrm{HII}})
 -\mathcal R_\ell^{\mathrm{HII}}(Z_{\mathrm{gas}},U_{\mathrm{HII}})\right].
\end{aligned}
\tag{10}
$$

Writing both arguments allows the diffuse spectra to depend on the compact region through a specified physical relation. Their derivatives with respect to $U_{\mathrm{HII}}$ can be zero. If attenuation or intrinsic decrements differ between components, start with attenuated component fluxes and include their additional parameters in the test.

## 4. First separate the two contributions to excitation

### Step 7. Hold a trial composition and ionization parameter fixed

Evaluate every component ratio on this page at the same trial pair. Subtract the compact H II value from N2 and S2 in (10). Each difference is a sum of two terms linear in $w_{\mathrm{HOLMES}}$ and $w_{\mathrm{leak}}$. Multiply the N2 equation by the leaked S2 difference and the S2 equation by the leaked N2 difference. Subtracting eliminates the total leaked fraction.

The coefficient left in front of $w_{\mathrm{HOLMES}}$ is

$$
\begin{aligned}
D_{\mathrm{light}}={}&
 (\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})\\
&-(\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
 (\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}).
\end{aligned}
\tag{11}
$$

For a nonzero coefficient, divide the remaining equation by (11). Repeat the elimination with the HOLMES differences to find the total leaked fraction.

$$
\begin{aligned}
w_{\mathrm{HOLMES}}={}&
 \frac{(\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})}
 {D_{\mathrm{light}}}\\
&-\frac{(\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})}
 {D_{\mathrm{light}}},\\
w_{\mathrm{leak}}={}&
 \frac{(\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})}
 {D_{\mathrm{light}}}\\
&-\frac{(\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}})
       (\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})}
 {D_{\mathrm{light}}}.
\end{aligned}
\tag{12}
$$

### Step 8. Check that all three contributions are physical

Retain $0\leq w_{\mathrm{HOLMES}}<1$ and $0\leq w_{\mathrm{leak}}\leq1-w_{\mathrm{HOLMES}}$. Then

$$
f_{\mathrm{leak}}=\frac{w_{\mathrm{leak}}}{1-w_{\mathrm{HOLMES}}}.
\tag{13}
$$

If (11) vanishes, try another pair among the four ratios. If all six pairs give zero, the two population changes are linearly dependent in the available spectra. At an interior mixture they cannot be distinguished. At $w_{\mathrm{HOLMES}}=1$ no young light remains to divide between the two young components.

## 5. Reduce the remaining problem to two measured ratios

### Step 9. Predict [O III] and [O I] at every trial pair

Insert (12) into (10) for each remaining ratio. Call these predictions refitted because both fractions are recomputed at every trial pair to match N2 and S2. For example,

$$
\begin{aligned}
\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}(Z_{\mathrm{trial}},U_{\mathrm{trial}})
={}&\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}\\
&+w_{\mathrm{HOLMES}}(Z_{\mathrm{trial}},U_{\mathrm{trial}})
 (\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}})\\
&+w_{\mathrm{leak}}(Z_{\mathrm{trial}},U_{\mathrm{trial}})
 (\mathcal R_{\mathrm{O3}}^{\mathrm{leak}}-\mathcal R_{\mathrm{O3}}^{\mathrm{HII}}).
\end{aligned}
\tag{14}
$$

The O1 expression follows by using its three component spectra in the same substitution. Find all feasible trial pairs that satisfy both conditions

$$
\begin{aligned}
\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}(Z_{\mathrm{trial}},U_{\mathrm{trial}})
 &=\mathcal R_{\mathrm{O3}}^{\mathrm{measured}},\\
\mathcal R_{\mathrm{O1}}^{\mathrm{refitted}}(Z_{\mathrm{trial}},U_{\mathrm{trial}})
 &=\mathcal R_{\mathrm{O1}}^{\mathrm{measured}}.
\end{aligned}
\tag{15}
$$

Each condition traces a curve at a regular point in the plane of composition and ionization parameter. An intersection where the curves cross transversely gives an isolated local solution. Several intersections give different physical interpretations of the same data.

### Step 10. See what is lost without [O I]

If only N2, S2 and O3 are measured, the first line of (15) remains. Along a curve where it holds, differentiate its logarithm at fixed observations and solve for the allowed metallicity change,

$$
\left.\frac{d\log_{10}Z_{\mathrm{gas}}}{d\log_{10}U_{\mathrm{HII}}}\right|_{\mathrm{N2,S2,O3}}
 =
 -\frac{\partial\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}/
          \partial\log_{10}U_{\mathrm{HII}}}
        {\partial\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}/
          \partial\log_{10}Z_{\mathrm{gas}}}.
\tag{16}
$$

Use the reciprocal slope when the denominator is zero and the numerator is nonzero. Equation (16) describes observational ambiguity at one instant. It is independent of the time derivative in (4). A zero numerator can leave metallicity determined to first order while other quantities remain ambiguous.

## 6. Differentiate the four physical responses

### Step 11. Vary composition or ionization at fixed light fractions

Assume differentiable, positive spectra near an interior solution. Evaluate every ratio at the common physical state. First vary the composition in (10) at fixed $U_{\mathrm{HII}}$, $w_{\mathrm{HOLMES}}$ and $f_{\mathrm{leak}}$. Then vary $U_{\mathrm{HII}}$ alone. Taking the logarithm after adding the component fluxes gives

$$
\begin{aligned}
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}
={}&\frac{1}{\ln(10)\mathcal R_\ell^{\mathrm{mixed}}}
 \Bigg[w_{\mathrm{HII}}\frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
&+w_{\mathrm{HOLMES}}\frac{\partial\mathcal R_\ell^{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}
 +w_{\mathrm{leak}}\frac{\partial\mathcal R_\ell^{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}\Bigg],\\[3pt]
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}U_{\mathrm{HII}}}
={}&\frac{1}{\ln(10)\mathcal R_\ell^{\mathrm{mixed}}}
 \Bigg[w_{\mathrm{HII}}\frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}U_{\mathrm{HII}}}\\
&+w_{\mathrm{HOLMES}}\frac{\partial\mathcal R_\ell^{\mathrm{HOLMES}}}{\partial\log_{10}U_{\mathrm{HII}}}
 +w_{\mathrm{leak}}\frac{\partial\mathcal R_\ell^{\mathrm{leak}}}{\partial\log_{10}U_{\mathrm{HII}}}\Bigg].
\end{aligned}
\tag{17}
$$

Even when the two physical quantities change together after stripping, these are partial derivatives at fixed values of the other parameters. If all three component ratios are treated as fixed numbers in Paper II, both derivatives vanish. A changing mix of such spectra cannot by itself measure either quantity.

### Step 12. Vary the distribution of the light

Using the definition of $w_{\mathrm{leak}}$ in (7), increasing the HOLMES fraction replaces the current mixture of both young components. Increasing $f_{\mathrm{leak}}$ redistributes the remaining young light.

$$
\begin{aligned}
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial w_{\mathrm{HOLMES}}}
&=\frac{\mathcal R_\ell^{\mathrm{HOLMES}}
 -(1-f_{\mathrm{leak}})\mathcal R_\ell^{\mathrm{HII}}
 -f_{\mathrm{leak}}\mathcal R_\ell^{\mathrm{leak}}}
 {\ln(10)\mathcal R_\ell^{\mathrm{mixed}}},\\
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
&=\frac{(1-w_{\mathrm{HOLMES}})
 (\mathcal R_\ell^{\mathrm{leak}}-\mathcal R_\ell^{\mathrm{HII}})}
 {\ln(10)\mathcal R_\ell^{\mathrm{mixed}}}.
\end{aligned}
\tag{18}
$$

The two-by-two determinant of these derivatives for N2 and S2 is $(1-w_{\mathrm{HOLMES}})D_{\mathrm{light}}$ divided by $(\ln 10)^2\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}$. Thus the same first test works in linear ratios and log ratios whenever the lines are positive and young light remains.

## 7. Let both fractions adjust when the gas changes

### Step 13. Keep the first two measurements fixed

The partial derivatives in (17) describe changes with fixed fractions. In (15) the fractions have already been fitted, so their changes must be included. To see the difference, increase $\log_{10}Z_{\mathrm{gas}}$ by one infinitesimal unit at fixed $U_{\mathrm{HII}}$. Use the two fractions of **total** light in (12) for this elimination. For N2,

$$
\begin{aligned}
0={}&\left.\frac{\partial\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}
 {\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{fixed\ light}}\\
 &+(\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
 \left.\frac{\partial w_{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}}\\
 &+(\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}})
 \left.\frac{\partial w_{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}}.
\end{aligned}
\tag{19}
$$

Write the same equality for S2. Move the fixed-light derivatives to the right and repeat the subtraction leading to (12). This gives the two adjustments required per dex of enrichment.

$$
\begin{aligned}
\left.\frac{\partial w_{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}}
={}&\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}}
 {D_{\mathrm{light}}}
 \frac{\partial\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
 &-\frac{\mathcal R_{\mathrm{S2}}^{\mathrm{leak}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}}
 {D_{\mathrm{light}}}
 \frac{\partial\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}},\\
\left.\frac{\partial w_{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}}
={}&\frac{\mathcal R_{\mathrm{S2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{S2}}^{\mathrm{HII}}}
 {D_{\mathrm{light}}}
 \frac{\partial\mathcal R_{\mathrm{N2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
 &-\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{HII}}}
 {D_{\mathrm{light}}}
 \frac{\partial\mathcal R_{\mathrm{S2}}^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}.
\end{aligned}
\tag{20}
$$

All mixed-ratio derivatives on the right keep the light fixed. Multiply the corresponding log derivatives in (17) by $\ln(10)\mathcal R_\ell^{\mathrm{mixed}}$ to obtain them.

### Step 14. Perform the ionization adjustment independently

Repeat (19)–(20) at fixed composition, replacing every derivative with respect to $\log_{10}Z_{\mathrm{gas}}$ by the derivative with respect to $\log_{10}U_{\mathrm{HII}}$. Keep the same $D_{\mathrm{light}}$ at the point under study. Recover the change in the young leakage fraction from (13),

$$
df_{\mathrm{leak}}=\frac{dw_{\mathrm{leak}}+f_{\mathrm{leak}}\,dw_{\mathrm{HOLMES}}}{1-w_{\mathrm{HOLMES}}}.
\tag{21}
$$

## 8. The condition for independently measuring all four quantities

### Step 15. Calculate the response that remains in each of the other two lines

Differentiate the prediction in (14). For O3 and O1 separately, the refitted metallicity response is

$$
\begin{aligned}
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{refitted}}}{\partial\log_{10}Z_{\mathrm{gas}}}
={}&
\frac{\partial\log_{10}\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}Z_{\mathrm{gas}}}\\
&+\frac{\mathcal R_\ell^{\mathrm{HOLMES}}-\mathcal R_\ell^{\mathrm{HII}}}
 {\ln(10)\mathcal R_\ell^{\mathrm{mixed}}}
 \left.\frac{\partial w_{\mathrm{HOLMES}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}}\\
&+\frac{\mathcal R_\ell^{\mathrm{leak}}-\mathcal R_\ell^{\mathrm{HII}}}
 {\ln(10)\mathcal R_\ell^{\mathrm{mixed}}}
 \left.\frac{\partial w_{\mathrm{leak}}}{\partial\log_{10}Z_{\mathrm{gas}}}\right|_{\mathrm{N2,S2}} .
\end{aligned}
\tag{22}
$$

For the refitted ionization response put the second line of (17) in the first term and use the two fraction adjustments from Step 14. The terms involving changes in the component spectra are already included in (17).

### Step 16. Ask whether the remaining responses can cancel each other

Suppose the two remaining measured ratios also stay fixed. Their two changes are each the sum of the two refitted partial derivatives times the corresponding changes in $\log_{10}Z_{\mathrm{gas}}$ and $\log_{10}U_{\mathrm{HII}}$. Multiply the O3 equation by the O1 ionization derivative and subtract the O1 equation times the O3 ionization derivative. For both physical changes to be uniquely determined to first order we require

$$
\boxed{\begin{aligned}
&
\frac{\partial\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}}{\partial\log_{10}Z_{\mathrm{gas}}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{refitted}}}{\partial\log_{10}U_{\mathrm{HII}}}\\
&\qquad\ne
\frac{\partial\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}}{\partial\log_{10}U_{\mathrm{HII}}}
\frac{\partial\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{refitted}}}{\partial\log_{10}Z_{\mathrm{gas}}}.
\end{aligned}}
\tag{23}
$$

With (23) the ionization change must vanish too. With a nonzero coefficient in (11) the two fraction changes then vanish by (19). Conversely, equality in (23) permits a nonzero first-order change that leaves all four ratios fixed. This proves the criterion for regular local recovery.

At a singular point, curvature or a physical boundary can still isolate a solution. Linear error propagation cannot establish that. Even when both tests pass, global uniqueness requires checking the entire physically allowed range of (15).

## 9. Set up a test with an H II region photoionization grid

### Step 17. Distinguish the calibration from the mathematical result

For the compact component use the [local model grid](../../further/Peng2026/photoionization_models/readme.md) supplied with the Peng2026 models. Following [the JY22 implementation](../../further/model_grid_diagnostics.py), use the stored N2, S2 and O3 logarithmic ratio columns. For this test add the stored [O I] 6300/Hα logarithmic ratio. Interpolate those four columns bilinearly in the grid coordinates and exponentiate before mixing.

The supplied interpolated grid has 40 values along each axis before a cut. Keep rows in $-4\leq\log_{10}U_{\mathrm{HII}}\leq-0.5$ as in the local reduction. The example lies inside this range. Query only inside grid cells for the partial derivatives. The derivatives are those of the adopted interpolation. At a grid boundary the one-sided slopes may differ.

For this demonstration identify a change of one dex in the grid composition coordinate with a change of one dex in the total gas-phase metal fraction, and call the reference $Z_{\mathrm{ref}}$. No absolute conversion follows from this choice. Use the tabulated diagnostic ratios directly and impose the Paper II common Balmer weighting on them. The tabulated intrinsic Balmer decrement itself varies. This experiment uses the ratio model, so it need not duplicate a fit to the separate tabulated intensities.

### Step 18. Specify the two remaining spectra independently

Keep the absolute HOLMES and leaked ratios of the [sixth note, §§7 and 14](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md) at its reference point. For the first test hold them fixed while the compact spectrum responds to both composition and ionization. This deliberately departs from the common power laws of the previous worked example.

$$
\begin{array}{lrrrr}
 &\mathrm{N2}&\mathrm{S2}&\mathrm{O3}&\mathrm{O1}\\
\hline
\text{HOLMES}&10^{0.25}&10^{0.20}&10^{0.50}&0.25\\
\text{Leaked young photons}&0.18&4\times10^{-1.2}&1.2\times10^{-0.5}&0.07
\end{array}
\tag{24}
$$

The grid provides no independent calibration for these two spectra. The test asks whether locally independent responses ensure a single answer. A counterexample needs only one admissible model. It cannot establish how often the ambiguity occurs in MAUVE. The dependence of inferred metallicity and ionization parameter on the assumed model grid is also discussed by [Ji & Yan (2022)](https://arxiv.org/abs/2110.00612).

Sections 10–13 use these controlled inputs. Section 16 uses measured MAUVE data and requires neither spectrum in (24).

## 10. Evaluate both tests at one physical state

### Step 19. Construct solution A and measure the four responses

Choose $\log_{10}(Z_{\mathrm{gas}}/Z_{\mathrm{ref}})=-0.50$, $\log_{10}U_{\mathrm{HII}}=-3.30$, $w_{\mathrm{HOLMES}}=0.04$ and $f_{\mathrm{leak}}=0.20$. The compact and total leaked fractions are $0.96\times0.80=0.768$ and $0.96\times0.20=0.192$. Substituting (24) and the compact grid into (10) gives linear ratios

$$
\begin{array}{lrrrr}
 &\mathrm{N2}&\mathrm{S2}&\mathrm{O3}&\mathrm{O1}\\
\hline
\text{Compact}&0.069179&0.515118&0.214661&0.034466\\
\text{Mixed}&0.158821&0.507464&0.364210&0.049910
\end{array}
\tag{25}
$$

For example, the predicted N2 is $0.768\times0.069179+0.04\times10^{0.25}+0.192\times0.18$. The derivatives of the log ratios from (17) and (18) are given per dex for the first two columns and per unit light fraction for the last two.

$$
\begin{array}{lrrrr}
&\log_{10}Z_{\mathrm{gas}}&\log_{10}U_{\mathrm{HII}}&w_{\mathrm{HOLMES}}& f_{\mathrm{leak}}\\
\hline
\mathrm{N2}&0.473674&-0.006077&4.612916&0.290917\\
\mathrm{S2}&0.661376&-0.135986&0.960498&-0.215858\\
\mathrm{O3}&0.160655&0.416674&3.475522&0.188666\\
\mathrm{O1}&0.347739&-0.152331&1.813628&0.296828
\end{array}
\tag{26}
$$

### Step 20. Compute the two compensating changes

The two population columns in the first two rows give $4.612916(-0.215858)-0.290917(0.960498)=-1.27516$. In linear ratios and total fractions (11) gives $-0.56759$. Both are nonzero. Set the changes of N2 and S2 to zero and solve with the last two columns. In terms of the fraction of young emission,

$$
\begin{aligned}
dw_{\mathrm{HOLMES}}&=-0.231070\,d\log_{10}Z_{\mathrm{gas}}
 +0.032053\,d\log_{10}U_{\mathrm{HII}},\\
df_{\mathrm{leak}}&=2.035747\,d\log_{10}Z_{\mathrm{gas}}
 -0.487352\,d\log_{10}U_{\mathrm{HII}}.
\end{aligned}
\tag{27}
$$

Insert (27) into the last two rows of (26). For example, the O3 response to enrichment becomes $0.160655+3.475522(-0.231070)+0.188666(2.035747)=-0.25836$ approximately. Even the sign of the metallicity response of this ratio changes when the two light fractions readjust.

## 11. Determine exactly what [O I] adds

### Step 21. Find a change invisible to the first three ratios

The two remaining equations from the substitution in §10 are

$$
\begin{aligned}
d\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{refitted}}
 &=-0.258359\,d\log_{10}Z_{\mathrm{gas}}
 +0.436127\,d\log_{10}U_{\mathrm{HII}},\\
d\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{refitted}}
 &=0.532929\,d\log_{10}Z_{\mathrm{gas}}
 -0.238860\,d\log_{10}U_{\mathrm{HII}}.
\end{aligned}
\tag{28}
$$

Keep all three of N2, S2 and O3 fixed. In (16) divide $0.436127$ by $0.258359$ to obtain the change in log metallicity per dex of ionization parameter. Insert that result into (27) to obtain the other two changes along this curve.

$$
\begin{aligned}
d\log_{10}Z_{\mathrm{gas}}&=1.688065\,d\log_{10}U_{\mathrm{HII}},\\
dw_{\mathrm{HOLMES}}&=-0.358009\,d\log_{10}U_{\mathrm{HII}},\\
df_{\mathrm{leak}}&=2.949121\,d\log_{10}U_{\mathrm{HII}} .
\end{aligned}
\tag{29}
$$

Thus an increase of 0.010 dex in $\log_{10}U_{\mathrm{HII}}$ can be hidden to first order by increasing $\log_{10}Z_{\mathrm{gas}}$ by 0.01688 dex, lowering the HOLMES fraction by 0.00358 and increasing the young leakage fraction by 0.02949.

### Step 22. Predict the change in the fourth ratio along that curve

Use the second line of (28) and substitute (29). The result is

$$
\begin{aligned}
\left.\frac{d\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{mixed}}}
 {d\log_{10}U_{\mathrm{HII}}}\right|_{\mathrm{N2,S2,O3}}
 &=0.532929\times1.688065-0.238860\\
 &\simeq0.660759 .
\end{aligned}
\tag{30}
$$

The 0.010 dex change produces only 0.00661 dex in O1. The difference of the two products in (23) is $-0.170713$, so the four quantities are locally separable. The small absolute signal in the fourth ratio illustrates why separability alone cannot guarantee useful precision.

In general a fourth measurement helps precisely when it changes along the combinations left unconstrained by the first three, assuming those three already give three independent conditions. Its direct sensitivity to a single physical parameter before the other parameters are adjusted can be misleading.

## 12. Two distinct solutions can pass both local tests

### Step 23. Search beyond the first intersection

Keep all four simulated measurements in (25) fixed. Search for another physical solution of (15) using the same model throughout. The following two sets reproduce every line ratio to within a relative difference of $10^{-11}$ before rounding.

$$
\begin{array}{lrr}
 &\text{Solution A}&\text{Solution B}\\
\hline
\log_{10}(Z_{\mathrm{gas}}/Z_{\mathrm{ref}})&-0.500000&-0.301860\\
\log_{10}U_{\mathrm{HII}}&-3.300000&-3.079531\\
w_{\mathrm{HOLMES}}&0.040000&0.008368\\
f_{\mathrm{leak}}&0.200000&0.366995\\
\text{Difference of products in (23)}&-0.170713&+0.197118
\end{array}
\tag{31}
$$

![Two different mixtures reproduce the same four line ratios](assets/20261222_muse_identifiability/two_solutions.png)

**Figure 1.** At left, adjusting the light fractions to fit N2 and S2 requires a negative component in the grey region. In the white region the two remaining curves intersect twice. At right, at each composition minimize the sum of squared linear-ratio residuals in units of independent 1 per cent errors over the allowed light fractions and the plotted ionization interval. The dashed curve adds an independent HOLMES fraction of $0.040\pm0.005$. It favours A. The plot shows a restricted search window and establishes at least two solutions.

### Step 24. Check the dependence on the assumed spectra

Using the supplied native grid with bilinear interpolation of its log ratios gives a second solution at $-0.30145$ dex. Separately, retain the interpolated grid and multiply both diffuse spectra in (24) by $(Z_{\mathrm{gas}}/Z_{\mathrm{A}})^{0.1}$ for N2, S2 and O1 and by its reciprocal for O3. The second solution is then at $-0.29738$ dex. Both tests regenerate the target at A. These examples establish persistence for those two changes only.

## 13. The ambiguity can reverse the metallicity–SFR covariance

### Step 25. Fix the same flux observations in two regions

Consider two equal areas at a common radius. Give both the four ratios in (25). Let the second have twice the attenuation-corrected Hα luminosity per unit area of the first. With the same Balmer decrement all seven fluxes are then fixed if we also keep the [S II] doublet split fixed. Assume the same split for all components for this example.

The stellar information that might constrain HOLMES is withheld. From (7) the young-star SFR is $C_\alpha\mathcal L_\alpha(1-w_{\mathrm{HOLMES}})$. Thus

$$
\log_{10}\frac{\Sigma_{\mathrm{SFR},2}}{\Sigma_{\mathrm{SFR},1}}
 =
 \log_{10}\!\left[2\,\frac{1-w_{\mathrm{HOLMES},2}}{1-w_{\mathrm{HOLMES},1}}\right].
\tag{32}
$$

Subtract the mean of the two log metallicities from each value. The two residuals are minus and plus half the difference. Repeat for the two log SFRs. Multiplying and averaging gives the population covariance

$$
\begin{aligned}
&\operatorname{Cov}_{\varphi}
 (\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\qquad=\frac14
 \log_{10}\frac{Z_{\mathrm{gas},2}}{Z_{\mathrm{gas},1}}
 \log_{10}\!\left[2\,\frac{1-w_{\mathrm{HOLMES},2}}{1-w_{\mathrm{HOLMES},1}}\right].
\end{aligned}
\tag{33}
$$

### Step 26. Exchange the two admissible solutions

Assign A to region 1 and B to region 2. Now exchange them without changing any measured emission line. Substituting (31) gives

$$
\begin{aligned}
\text{A then B}\quad&
 \frac{0.198140}{4}\log_{10}\!\left[2\frac{1-0.008368}{1-0.040000}\right]
 =+0.01561\ \mathrm{dex}^2,\\
\text{B then A}\quad&
 \frac{-0.198140}{4}\log_{10}\!\left[2\frac{1-0.040000}{1-0.008368}\right]
 =-0.01421\ \mathrm{dex}^2 .
\end{aligned}
\tag{34}
$$

Each interpretation requires its own old stellar luminosities and gas columns. Both can serve as unrestricted initial states in (1)–(4). No claim is made that they follow the same stripping history or match the same independent stellar measurements. The example shows why selecting one best fit in each spaxel can produce a definite sign when the line measurements themselves allow either sign.

## 14. Use stellar information when [O I] is unavailable

### Step 27. Derive the additional constraint from Paper II

With a measured old stellar column, a calibrated photon production rate and a model for local absorption, predict the HOLMES-powered Hα luminosity and divide by the measured total. Explicitly allowing the absorbed fraction of the old population to differ from unity gives

$$
w_{\mathrm{HOLMES}}=
 \frac{\epsilon_\alpha\,q_{\mathrm{H,HOLMES}}\,
 f_{\mathrm{absorbed,HOLMES}}\,\Sigma_*^{\mathrm{old}}}
 {\mathcal L_\alpha}.
\tag{35}
$$

The Paper II example takes $f_{\mathrm{absorbed,HOLMES}}=1$. To break the ambiguity of N2, S2 and O3, this extra measurement must change along the allowed curve of §5. At A the required derivative in (29) is $-0.358009$ per dex. Hence the three ratios together with an independent determination of the old fraction can locally recover all four unknowns here.

If the inferred old fraction is the same everywhere along the curve, the measurement does not separate the solutions. If it changes only weakly, its uncertainty may hide the change. In (31) the difference of the required fractions is 0.03163. A hypothetical measurement of $0.040\pm0.005$ distinguishes these two exact states by 6.33 times its stated error when their other predictions are held fixed. A fit that readjusts the other coordinates can reduce the discrepancy.

### Step 28. Check what equivalent width contributes

For the intrinsic Hα equivalent width, let $\mathcal C_{\lambda,\alpha}$ be the continuum luminosity density per unit area per Å at the line. Then

$$
\begin{aligned}
\mathrm{EW}(\mathrm H\alpha)&=\frac{\mathcal L_\alpha}{\mathcal C_{\lambda,\alpha}},\\
w_{\mathrm{HOLMES}}
 &=\frac{\epsilon_\alpha q_{\mathrm{H,HOLMES}}f_{\mathrm{absorbed,HOLMES}}}
 {\mathrm{EW}(\mathrm H\alpha)}
 \frac{\Sigma_*^{\mathrm{old}}}{\mathcal C_{\lambda,\alpha}} .
\end{aligned}
\tag{36}
$$

The continuum supplies a useful constraint if its ratio to old stellar mass is calibrated, including young continuum dilution and differential attenuation. An equivalent-width cut alone selects a sample. It cannot specify the old fraction.

Equations (35) and (36) describe the same photon budget. Counting the same Hα, continuum and old stellar estimate twice understates the uncertainty. Include their common errors, uncertainties in the old population and possible transport of photons across the aperture. A stellar constraint can add independent physical information while sharing statistical errors with the ratios.

## 15. Does the [S II] doublet provide a fourth measurement?

### Step 29. Derive the correct mixing weights

Using the individual 6716 and 6731 measurements instead of their sum adds one independent flux contrast. For the doublet ratio the denominator is the 6731 flux. Therefore

$$
\begin{aligned}
\frac{F_{6716}}{F_{6731}}
={}&\frac{F_{6731}^{\mathrm{HII}}}{F_{6731}}
 \frac{F_{6716}^{\mathrm{HII}}}{F_{6731}^{\mathrm{HII}}}
 +\frac{F_{6731}^{\mathrm{HOLMES}}}{F_{6731}}
 \frac{F_{6716}^{\mathrm{HOLMES}}}{F_{6731}^{\mathrm{HOLMES}}}\\
 &+\frac{F_{6731}^{\mathrm{leak}}}{F_{6731}}
 \frac{F_{6716}^{\mathrm{leak}}}{F_{6731}^{\mathrm{leak}}}.
\end{aligned}
\tag{37}
$$

Terms from absent components are omitted. The weights are the fractions of the **6731 flux**. If all components have the same doublet ratio, (37) is unchanged when the light fractions change at fixed conditions. If the three component ratios differ and are known, the doublet can supply information about the mixture. Test its derivative along the ambiguity of the first three ratios just as in (30).

### Step 30. Allow the electron density to be unknown

If the ratio depends only on a common free electron density at specified temperature, a doublet measurement determines that density where it is sensitive. The original four quantities still have only three other independent equations in the absence of [O I]. With [O I] we can have five measurements for five unknowns. The other four responses after accounting for density must still pass both local tests. If density changes the other lines too, allow it to adjust when taking all the derivatives.

For a common temperature of $10^4$ K the [local PyNeb table](../../further/pyneb_sii_6716_6731_density_lookup_te8000_13000_step1000_ne20_100000_n4096.npz) gives

$$
\begin{array}{rcr}
 n_{\mathrm e}\;(\mathrm{cm}^{-3})& F_{6716}/F_{6731}&
 \partial\log_{10}(F_{6716}/F_{6731})/\partial\log_{10}n_{\mathrm e}\\
\hline
50&1.4002&-0.0370\\
100&1.3511&-0.0690\\
300&1.1963&-0.1612\\
1000&0.9139&-0.2770
\end{array}
\tag{38}
$$

Divide a 0.02 dex doublet error by the absolute slope. The local density uncertainty is about 0.54 dex at $50\,\mathrm{cm^{-3}}$ and 0.072 dex at $1000\,\mathrm{cm^{-3}}$. The first estimate is large enough to make a symmetric approximation unreliable. Retain the measured flux likelihood and any one-sided constraint near the low-density limit.

## 16. How much of MAUVE supplies the extra lines?

### Step 31. Match the previous selection in every galaxy

Use the [same masks and cuts as note 6, §19](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md) in the local 7000 products, including the NGC 4567 and NGC 4568 segmentation. Start with the Paper II star-forming selection. For each required line demand finite raw flux at least 20 in native units, finite positive error, signal-to-noise at least 3 and finite positive Calzetti-corrected flux. The sum of both sulphur lines uses two individual detections. Repeat for [O I]. The stricter selection raises the threshold on all seven lines to 10.

![Density sensitivity of the doublet and the measured coverage of the density floor](assets/20261222_muse_identifiability/density.png)

**Figure 2.** The left panel uses the local PyNeb lookup. The right panel counts native spaxels with a saved density of $20\,\mathrm{cm^{-3}}$ among those with all seven lines in each galaxy. Twenty-six galaxies have such line coverage. Four have no usable [O I] measurements on the six-line area. The pooled fraction weights each spaxel equally.

### Step 32. Distinguish a measured ratio from a value at the boundary

$$
\begin{array}{lrrr}
\text{Selection}&\text{Spaxels}&\text{At density floor}&\text{Fraction}\\
\hline
\text{Six lines}&2{,}043{,}376&1{,}182{,}850&57.89\%\\
\text{Seven lines}&1{,}275{,}375&729{,}015&57.16\%\\
\text{Seven lines at S/N at least 10}&1{,}004{,}759&582{,}443&57.97\%
\end{array}
$$

The [reduction](../../further/SFR%2BZ.py) gives the lower tabulated density for ratios at or above 1.432332 approximately. On the six-line area that count agrees with the saved NE_SII values at 20. The NE_SII_FIXED20 flag covers only 861,766 because the lookup can already return 20 before the separate flag is applied. I counted the actual density floor, without using the filled NE_SII_ALL map.

Among 116,040 distinct galaxy and gas-bin pairs with [O I], 57,641 lie at the floor (49.67 per cent). The bins can still be correlated. Neither count gives the number of spectra with a unique four-parameter solution.

## 17. Derive the loss of information as star formation fades

### Step 33. Identify which light carries each response

Suppose $U_{\mathrm{HII}}$ directly affects only the compact component. Keep both diffuse spectra free to depend on composition. Return to the linear ratios in (10). Differentiating at fixed values of the other physical parameters gives

$$
\begin{aligned}
\frac{\partial\mathcal R_\ell^{\mathrm{mixed}}}{\partial\log_{10}U_{\mathrm{HII}}}
 &=(1-w_{\mathrm{HOLMES}})(1-f_{\mathrm{leak}})
 \frac{\partial\mathcal R_\ell^{\mathrm{HII}}}{\partial\log_{10}U_{\mathrm{HII}}},\\
\frac{\partial\mathcal R_\ell^{\mathrm{mixed}}}{\partial f_{\mathrm{leak}}}
 &=(1-w_{\mathrm{HOLMES}})
 (\mathcal R_\ell^{\mathrm{leak}}-\mathcal R_\ell^{\mathrm{HII}}).
\end{aligned}
\tag{39}
$$

With no compact light the first response is zero, even if leaked young photons still power emission. With no young light both vanish. If the diffuse gas still carries a known imprint of $U_{\mathrm{HII}}$, use all three terms of (17) instead.

### Step 34. Factor the four-dimensional response in the controlled case

For the fixed diffuse spectra of (24), the composition derivative also contains the compact light fraction. Consider the determinant of the four linear-ratio derivatives with rows in the order N2, S2, O3, O1 and columns in the order $\log_{10}Z_{\mathrm{gas}}$, $\log_{10}U_{\mathrm{HII}}$, $w_{\mathrm{HOLMES}}$ and $f_{\mathrm{leak}}$. This determinant measures how much a small volume in the four physical coordinates expands or contracts in the four measured ratios.

1. Factor $(1-w_{\mathrm{HOLMES}})(1-f_{\mathrm{leak}})$ out of each of the first two columns.
2. Factor $1-w_{\mathrm{HOLMES}}$ out of the fourth.
3. The third column equals the HOLMES difference from compact emission minus $f_{\mathrm{leak}}$ times the remaining fourth column. Add that multiple back. This leaves the determinant unchanged.

The remaining four columns depend only on the component spectra and their derivatives. At the same composition and ionization parameter, for a nonzero reference determinant evaluated at zero HOLMES and leakage,

$$
\boxed{
\frac{\text{linear-ratio determinant at the current fractions}}
 {\text{linear-ratio determinant at zero HOLMES and leakage}}
 =(1-w_{\mathrm{HOLMES}})^3(1-f_{\mathrm{leak}})^2 .}
\tag{40}
$$

This exact factor describes dilution of the four responses for fixed diffuse spectra. It is specific to linear ratios, the stated coordinates and the same composition and ionization parameter in both evaluations. Its magnitude alone cannot give an error bar.

## 18. Translate a sensitivity requirement into a time condition

### Step 35. Substitute the nonequilibrium SFR into the compact light fraction

From (7), for a fixed old luminosity and fixed conversion,

$$
w_{\mathrm{HII}}(t)=
 \frac{[1-f_{\mathrm{leak}}(t)]\Sigma_{\mathrm{SFR}}(t)}
 {\Sigma_{\mathrm{SFR}}(t)+
 C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}.
\tag{41}
$$

If a precision calculation requires $w_{\mathrm{HII}}>w_{\mathrm{HII,required}}>0$, multiply by the denominator and move both SFR terms to one side. At times when $1-f_{\mathrm{leak}}>w_{\mathrm{HII,required}}$ this gives

$$
\Sigma_{\mathrm{SFR}}(t)>
 \frac{w_{\mathrm{HII,required}}\,
 C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}
 {1-f_{\mathrm{leak}}(t)-w_{\mathrm{HII,required}}}.
\tag{42}
$$

Otherwise even the young distribution alone precludes the required fraction. Use (4) or the [full history in note 1](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md) to find all intervals. An initially rising SFR permits entry as well as exit. The threshold depends on the measurement precision and the spectra.

![Light fractions in the independently evolving regions of Disc A](assets/20261222_muse_identifiability/fading.png)

**Figure 3.** For the [Disc A ring and redistribution history of note 5, §15](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md), the young fraction initially rises but its compact part falls. The points mark half of the initial compact fraction. These curves use the photon budget alone.

### Step 36. Compare the times without assigning an observational lifetime

For stripping rates of 0.8, 1.4 and 2.0 per Gyr, the compact fraction halves from 0.86683 to 0.43342 at 6.021, 5.519 and 5.287 Gyr respectively. These are illustrative response times. The common area in note 4 already failed the strict selection by 3.875 Gyr. Even detectable emission does not guarantee useful sensitivity to all four quantities.

## 19. Estimate the precision after refitting the other quantities

### Step 37. Propagate fluctuations in the first three measurements

Suppose the first three ratios can be fitted locally for composition and both fractions at fixed $U_{\mathrm{HII}}$. Predict the log O1 ratio from this fit. The residual equals the measured log O1 minus its prediction. At solution A solve the first three rows of (26) at fixed $U_{\mathrm{HII}}$ and insert the changes into the fourth. The error in the predicted value is

$$
\begin{aligned}
\delta\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{predicted}}
={}&2.037311\,\delta\log_{10}\mathcal R_{\mathrm{N2}}^{\mathrm{measured}}\\
 &-0.432271\,\delta\log_{10}\mathcal R_{\mathrm{S2}}^{\mathrm{measured}}\\
 &-2.062747\,\delta\log_{10}\mathcal R_{\mathrm{O3}}^{\mathrm{measured}} .
\end{aligned}
\tag{43}
$$

To bring the prediction back to the measured value, divide the error of the difference by the response in (30). The resulting ionization uncertainty is

$$
\sigma_{\log_{10}U_{\mathrm{HII}}}
 \simeq
 \frac{\sqrt{\operatorname{Var}_{\mathrm{err}}\!\left(
 \delta\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{measured}}
 -\delta\log_{10}\mathcal R_{\mathrm{O1}}^{\mathrm{predicted}}\right)}}{0.660759}.
\tag{44}
$$

Suppose the four measured log ratios have independent errors of 0.02 dex each. For the numerator we obtain

$$
0.02\sqrt{1+2.037311^2+0.432271^2+2.062747^2}
 \simeq0.06194\ \mathrm{dex}.
$$

This includes uncertainty in the three ratios used to predict the fourth. Dividing by the derivative gives an ionization uncertainty of 0.09375 dex.

### Step 38. Compare the contributions of [O I] and the old stellar population

At A assume the same 0.02 dex errors and, where indicated, an independent absolute uncertainty of 0.005 on $w_{\mathrm{HOLMES}}$. A first-order fit gives

$$
\begin{array}{lrrrr}
\text{Measurements}&\sigma_{\log_{10}Z_{\mathrm{gas}}}&\sigma_{\log_{10}U_{\mathrm{HII}}}
 &\sigma_{w_{\mathrm{HOLMES}}}&\sigma_{f_{\mathrm{leak}}}\\
\hline
\text{Four ratios}&0.0812&0.0937&0.0172&0.1078\\
\text{Three ratios and old fraction}&0.0340&0.0589&0.0050&0.0740\\
\text{Four ratios and old fraction}&0.0325&0.0518&0.0048&0.0517
\end{array}
\tag{45}
$$

These are uncertainties near A conditional on this spectral model. They omit the separate solution B. The [shared Balmer errors of note 6, §§16–17](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md) give 0.232 dex in composition and 0.202 dex in ionization parameter for the four-ratio case at A. That experiment changes both the noise levels and their correlations. Such large errors call for a nonlinear fit including all branches.

## 20. Decide which quantities a spectrum can constrain

### Step 39. Apply the tests in the same order at every position

1. **Specify what varies.** Fix or constrain the component abundance pattern, density, attenuation, ionizing spectral shape and geometry. If they vary freely, append their spectral responses before testing independence. With four measured ratios and four independent target responses, any additional free, nonzero response can be mimicked locally by a change in the four targets.
2. **Check the physical solutions.** Use the two population differences in (11)–(13). Search the complete calibrated grid for all solutions of (15), changing the pair used to solve for the fractions when needed. With noise, fit all measured fluxes or ratios jointly with their full covariance over the allowed light fractions. Include limits on undetected lines as limits.
3. **Check local sensitivity on every allowed branch.** Apply (23). Determine whether the remaining spectral changes exceed the propagated uncertainties at the scientific scale of interest. The numerical value of a determinant depends on the units. A small error about one solution says little about a distant second solution.
4. **Report only the constrained quantities.** Profile the likelihood over the other variables for each target. An unconstrained partition of young light need not erase every abundance constraint. Where solutions remain ambiguous, propagate all feasible branches into the spatial statistics. Never choose a branch by requiring the covariance sign one intends to measure.

### Step 40. Reproduce the numerical tests

The [density script](assets/20261222_muse_identifiability/check_doublet_support.py) reads local FITS products and compares the six- and seven-line coverage and bin counts to [note 6](assets/20261222_muse_estimator/muse_support.csv) by galaxy. The [verification script](assets/20261222_muse_identifiability/verify_identifiability.py) uses the two local photoionization grids, the density lookup, [note 5 gas histories](assets/20261222_covariance_separation/verify_separation.py) and [note 6 error propagation](assets/20261222_muse_estimator/muse_estimator.py). From the bathtub directory run

~~~sh
folder=$(mktemp -d)
programs=assets/20261222_muse_identifiability
python_icrar=/opt/miniconda3/envs/ICRAR/bin/python
"$python_icrar" "$programs/check_doublet_support.py" \
  ../../further "$folder/counts.csv"
"$python_icrar" "$programs/verify_identifiability.py" \
  --counts "$folder/counts.csv" --figures "$folder"
~~~

The numerical derivatives after refitting agree with (20)–(22) in 243 simulated cases with varying spectra and a well-conditioned N2 and S2 pair. The calculation also checks the two distinct fits, the constrained residuals, the error propagation, the light-fraction dependence in (40) and the limiting cases with missing components. The [saved counts](assets/20261222_muse_identifiability/doublet_support.csv) allow the figures to be regenerated without reopening the cubes by omitting the first Python command and the counts option.

## 21. Direction 1 review · What the gas equations establish

### Step 41. Separate evolution with time from the response to stripping

**1. [Gas-phase metallicity after H I stripping](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md).** The gas and metal columns have explicit solutions for either ordering of the atomic and molecular removal rates, equal rates and zero supply. Equation (4) of this note shows the physical competition. The production rate of new metals per unit molecular gas is constant for fixed yield and depletion time. Dilution depends on the supply per unit molecular gas and the abundance contrast with that supply.

An initially declining metallicity can therefore accompany a positive metallicity offset relative to a matched unstripped region. The initial derivatives agree when only the H I stripping rate differs. The supply histories then diverge. This distinction survives throughout the calculation.

**2. [Spatial metallicity evolution](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md).** With initially identical regions, common positive gas supply and production, and supply no richer than the initial star-forming gas, stronger stripping decreases the SFR and raises the metallicity relative to weaker stripping. A ring varying only in stripping rate then develops a negative metallicity–SFR covariance. Initial structure changes that inference. Varying initial H I alone can also give a negative covariance. Two discs with the same gas histories can respond differently in gradient, scatter and covariance.

### Step 42. Keep the extrema and the observable intervals distinct

**3. [Timing of the chemical extrema](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.md).** For two stripping rates with common positive initial gas columns, positive yield, supply initially no richer than the molecular gas and faster atomic than molecular removal, the covariance minimum follows the scatter maximum. At the maximum abundance contrast the SFRs are still separating. With three or more rates different pairs contribute with different weights. The order can reverse.

**4. [Visibility of the chemical signatures](20261222%20Observable%20lifetime%20of%20chemical%20signatures%20under%20HI%20stripping.md).** In the illustrative Disc A ring the scatter peaks at 3.314 Gyr and the covariance reaches its minimum at 3.999 Gyr. With the fixed component spectra used for selection, complete coverage ends at 3.875 Gyr. At the covariance minimum 62.5 per cent of the original ring remains selected, although the Balmer lines are detectable throughout.

The same gas histories give a first loss of coverage at 2.453 Gyr with the illustrative composition response of note 5 and zero leakage, or 2.251 Gyr with its evolving leakage. The difference comes from the emission model and selection. None of these times is an inferred MAUVE stripping age.

## 22. Direction 1 review · What the spectra can establish

### Step 43. Separate three different inferences

**5. [Stripping and changing ionizing populations](20261222%20Separating%20HI%20stripping%20and%20ionizing%20populations%20in%20the%20metallicity-SFR%20covariance.md).** The observed covariance combines the physical covariance, excitation effects on the abundance diagnostic, old-star light on the SFR axis and their joint contribution. In one structured example the physical covariance after stripping is $-5.7911\times10^{-4}\,\mathrm{dex}^2$. Under starvation alone the matched ring gives $-14.8217\times10^{-4}\,\mathrm{dex}^2$. Stripping therefore changes the covariance by **positive** $9.0307\times10^{-4}\,\mathrm{dex}^2$ in that example. It weakens an existing anticorrelation.

**6. [An excitation-insensitive estimator](20261222%20An%20excitation-insensitive%20metallicity%20estimator%20for%20MUSE.md).** With calibrated component spectra and no independent extra ionization parameter, three ratios can eliminate two changes of light fractions and retain a composition response. The local logarithmic coefficients depend on the reference state. Only 43.90 per cent of the six-line spaxels have central ratios inside that note’s illustrative spectral family. This measured fraction limits the use of those numerical coefficients. It has a different meaning from the fraction at the density floor in §16.

**7. This calculation.** Once compact ionization is free, even a perfectly excitation-corrected three-ratio estimator can mix ionization and composition changes. The fourth ratio or an external stellar constraint must distinguish the remaining possibilities. The two local tests identify where all four can respond independently. The two solutions in Figure 1 demonstrate why the full set of admissible states still matters.

### Step 44. State the conclusion at this pause

The strongest physical prediction across the seven calculations is conditional. Removing H I reduces subsequent molecular replenishment. With initially comparable regions and a lower-metallicity supply, this can leave the more strongly stripped regions with lower SFR and higher metallicity relative to a matched control. The gas need never have been in initial equilibrium.

For the observations, three questions remain separate.

- **What light is present?** Line detections, BPT selection, equivalent width and the common spatial area define which gas contributes to the measurement.
- **What chemical states fit that light?** The spectral responses, stellar information, uncertainties and any other feasible solutions determine this.
- **What did stripping change?** Compare the permitted physical maps with their matched histories under starvation alone, including inherited spatial structure.

A negative observed covariance alone answers none of these questions uniquely. The present calculations establish the conditions for testing the mechanism. They leave the MAUVE component calibration and the observed magnitude of the stripping effect open.
