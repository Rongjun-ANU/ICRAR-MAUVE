# How long are the chemical signatures visible?

**MAUVE  ·  Direction 1**  |  Analytical working note  |  22 December 2026

In our example, H I stripping generates a maximum in azimuthal metallicity scatter at **3.314 Gyr**. The whole ring still meets the star-forming selection then. At **3.999 Gyr**, when the metallicity–SFR covariance is most negative, only **62.5 per cent** of the ring meets that selection. Every sector still has detectable Balmer emission.

## Three different lifetimes

**Line detection.** For how long do H$\alpha$ and H$\beta$ both remain detectable? This is the boundary between Balmer detections and the non-detected category in Paper II.

**Spatial coverage.** For how long can we use the same regions to estimate the scatter of $\log_{10}Z_{\mathrm{gas}}$ and its covariance with $\log_{10}\Sigma_{\mathrm{SFR}}$? We apply the H II selection and the requirements of the chosen metallicity diagnostic.

**Chemical sensitivity.** During which part of that interval is the signal large enough to distinguish from measurement errors? We derive the dependence on precision and the number of independent spectra. An abundance response to the actual metal fraction is a separate input.

## A worked example

For the synthetic ring at 4 kpc in Disc A we find the following intervals after simultaneous onset. The first two rows use expected line fluxes. The last two assume 36 independent apertures, unbiased measurements and the illustrative two-standard-error criterion in §13.

$$
\begin{array}{lrrr}
\text{Complete ring} & \text{Start (Gyr)} & \text{End (Gyr)} & \text{Duration (Gyr)}\\
\hline
\text{Both Balmer lines} &0&7.422&7.422\\
\text{Selected for chemistry} &0&3.875&3.875\\
\text{Metallicity scatter} &2.458&3.875&1.417\\
\text{Negative covariance} &1.374&3.875&2.501
\end{array}
$$

These times are predictions for the inputs in §§9 and 13. They carry no assignment to a MAUVE infall stage. A different continuum, excitation spectrum, noise model or required coverage changes the lifetimes.

The distinction matters even before any sector leaves. Using total H$\alpha$ to estimate SFR moves the apparent covariance minimum to **3.490 Gyr** while keeping the true metallicity map. The signal still depends on how the mixed spectrum is converted to a metallicity estimate. The fixed component spectra in Paper II cannot determine that conversion by themselves.

The [previous timing calculation](20261222%20Timing%20of%20metallicity%20scatter%20and%20covariance%20extrema%20under%20HI%20stripping.md) kept the entire ring. Here we allow regions to enter and leave the sample. Sections 1–8 give the general solution. Sections 9–14 apply it to Disc A. Sections 15–17 examine how the tracers change the measurement itself. Section 18 lists the numerical checks and project sources.

## 1. Evolve the gas without initial equilibrium

### Step 1. Specify the initial state of each region

Set $t=0$ when external accretion stops and the specified H I stripping begins. The initial atomic and molecular columns and the initial metal mass fraction are independent inputs. We require a positive initial molecular column and metal fraction for the logarithms and allow zero atomic gas. The metal mass surface density is $\Sigma_Z(t)=Z_{\mathrm{gas}}(t)\Sigma_{\mathrm{H_2}}(t)$.

We use [Paper II, §§2 and 6](../../further/paper2.tex) and the [October gas and emission derivation](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md). Ram pressure directly removes H I. Conversion supplies molecular gas. Star formation and well-mixed feedback consume molecular gas. Parameters may vary across regions and remain constant in time at each location. We neglect transport between regions.

$$
\begin{aligned}
\gamma_{\mathrm{HI}}&=\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}},
&\gamma_{\mathrm{H_2}}&=\frac{1-R+\eta}{\tau_{\mathrm{dep}}},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
e^{-\gamma_{\mathrm{HI}}t},
&\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{1}
$$

Here $0\le R<1$ is the prompt return fraction, $\eta\ge0$ is the mass loading, the timescales are positive and $\gamma_{\mathrm{strip}}\ge0$.

### Step 2. Integrate the molecular budget

Multiply $\partial\Sigma_{\mathrm{H_2}}/\partial t=\Sigma_\Phi-\gamma_{\mathrm{H_2}}\Sigma_{\mathrm{H_2}}$ by $e^{\gamma_{\mathrm{H_2}}t}$, integrate and divide by the initial column. Paper II's remaining star formation rate (SFR) fraction is

$$
\boxed{
\begin{aligned}
F_{\mathrm{SFR}}(t)
&=\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}\\
&=e^{-\gamma_{\mathrm{H_2}}t}\left[
1+\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\int_0^t e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du\right].
\end{aligned}}
\tag{2}
$$

With unequal rates the integral is $[1-e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}]/(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$. At equality it is $t$. The initial fractional SFR derivative is

$$
\left.\frac{\partial\ln\Sigma_{\mathrm{SFR}}}{\partial t}\right|_{t=0}
=\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}.
\tag{3}
$$

It can have either sign. Gas fading need not start when H I stripping starts. For unequal rates, substitution of the integral into (2) makes the time dependence explicit,

$$
\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}
=e^{-\gamma_{\mathrm{H_2}}t}
+\frac{\Sigma_{\Phi}(0)}{\Sigma_{\mathrm{H_2}}(0)}
\frac{e^{-\gamma_{\mathrm{H_2}}t}-e^{-\gamma_{\mathrm{HI}}t}}
{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}.
$$

The second term is positive for either ordering of the rates when supply is present and $t>0$.

## 2. Separate chemistry from the source of light

### Step 3. Carry forward the chemical history

For a yield $y$ per unit mass locked into long-lived stars and remnants, the [Paper I metal budget](https://arxiv.org/html/2605.31412v1#S4) gives the [one-region solution](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md)

$$
\begin{aligned}
\Sigma_Z(t)
={}&\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
\left[Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t\right]\\
&+\int_0^t \Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}
\left[Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}(t-u)\right]du,\\
Z_{\mathrm{gas}}(t)&=\frac{\Sigma_Z(t)}{\Sigma_{\mathrm{H_2}}(t)} .
\end{aligned}
\tag{4}
$$

The incoming gas has metallicity $Z_\Phi$. The initial metal fraction retains its own coefficient in (4). The initial enrichment rate can be positive, negative or zero. Equation (4) uses the production term in Paper I, equation (18). If a yield is supplied per unit mass formed, as in the wording of Paper I's Table 3, that yield replaces the entire product $y(1-R)$.

### Step 4. Write the two Hα contributions per unit disc area

For a fixed absorption fraction and evolution slow compared with the ionizing response of young stars, Paper II gives

$$
\begin{aligned}
\mathcal L_\alpha^{\mathrm{young}}(t)
&=\frac{\Sigma_{\mathrm{SFR}}(0)}{C_\alpha}F_{\mathrm{SFR}}(t),\\
\mathcal L_\alpha^{\mathrm{HOLMES}}
&=\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}},\\
\mathcal L_\alpha(t)
&=\mathcal L_\alpha^{\mathrm{young}}(t)+\mathcal L_\alpha^{\mathrm{HOLMES}} .
\end{aligned}
\tag{5}
$$

The young component includes compact H II emission and locally absorbed radiation leaking from massive stars. For the local calculation it traces the same region's SFR. HOLMES are hot low-mass evolved stars. Their contribution uses the current old stellar mass, including associated remnants. Under Paper II's normalisation,

$$
\begin{aligned}
C_\alpha&=4.98\times10^{-42}\ M_\odot\,\mathrm{yr}^{-1}/(\mathrm{erg\,s}^{-1}),\\
\epsilon_\alpha&=1.3721\times10^{-12}\ \mathrm{erg\ per\ absorbed\ photon},\\
q_{\mathrm{H,HOLMES}}&=7\times10^{40}\ \mathrm{s}^{-1}M_\odot^{-1}.
\end{aligned}
\tag{6}
$$

The old light is constant while the old stellar column and absorption remain constant. Paper II assumes full local absorption of the old population's ionizing photons, Case B recombination and ionization equilibrium. This last assumption converts photons into line luminosity. The gas reservoirs and metal budget remain free of any initial equilibrium condition.

## 3. Convert an excitation requirement into an SFR limit

### Step 5. Solve for the HOLMES light fraction

Divide the second line of (5) by the third, then multiply numerator and denominator by $C_\alpha$.

$$
\boxed{
w_{\mathrm{HOLMES}}(t)
=\frac{C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}
{\Sigma_{\mathrm{SFR}}(t)+C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}}.}
\tag{7}
$$

The old H$\alpha$ luminosity expressed in SFR units is

$$
C_\alpha\mathcal L_\alpha^{\mathrm{HOLMES}}
=(4.7831406\times10^{-13}\,\mathrm{yr}^{-1})\Sigma_*^{\mathrm{old}} .
\tag{8}
$$

This is an equivalent luminosity scale. The current mass in old stars is not forming stars at this rate. A light fraction also differs from an area fraction.

For a region with old emission, divide (7) by the initial total luminosity in the appropriate units to obtain an alternative form,

$$
w_{\mathrm{HOLMES}}(t)
=\frac{w_{\mathrm{HOLMES}}(0)}
{w_{\mathrm{HOLMES}}(0)+[1-w_{\mathrm{HOLMES}}(0)]F_{\mathrm{SFR}}(t)} .
\tag{9}
$$

Differentiation of (7) using the molecular budget gives

$$
\begin{aligned}
\frac{dw_{\mathrm{HOLMES}}}{dt}
={}&w_{\mathrm{HOLMES}}(1-w_{\mathrm{HOLMES}})\\
&\times\left[\frac{1-R+\eta}{\tau_{\mathrm{dep}}}
-\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}\right].
\end{aligned}
\tag{10}
$$

If the SFR initially rises, the HOLMES fraction initially falls. A location can enter the H II selection after stripping begins and leave it later.

### Step 6. Invert the allowed light fraction

Let $0<w_{\mathrm{HOLMES,limit}}<1$ be the largest allowed fraction at the boundary. Multiply (7) through by its positive denominator and isolate the young-star contribution. A strict requirement $w_{\mathrm{HOLMES}}<w_{\mathrm{HOLMES,limit}}$ becomes

$$
\boxed{
\Sigma_{\mathrm{SFR}}(t)>
C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}}
\frac{1-w_{\mathrm{HOLMES,limit}}}{w_{\mathrm{HOLMES,limit}}}.}
\tag{11}
$$

If the initial light fraction is known, divide both sides of (11) by the initial SFR and use (7) at $t=0$. The required fraction of the initial SFR is then

$$
F_{\mathrm{SFR}}(t)>
\frac{w_{\mathrm{HOLMES}}(0)}{1-w_{\mathrm{HOLMES}}(0)}
\frac{1-w_{\mathrm{HOLMES,limit}}}{w_{\mathrm{HOLMES,limit}}}.
$$

For zero old luminosity this restriction disappears if the young spectrum itself qualifies.

## 4. Where does the mixed spectrum leave the H II region?

### Step 7. Mix luminosities before taking logarithms

Paper II assumes both components have intrinsic $\mathrm{H}\alpha/\mathrm{H}\beta=2.86$. This gives equal HOLMES fractions in both Balmer lines. A forbidden line divided by its Balmer denominator $B$ then has the linear ratio

$$
\mathcal R_{\ell/B}(t)=
[1-w_{\mathrm{HOLMES}}(t)]\mathcal R_{\ell/B}^{\mathrm{young}}
+w_{\mathrm{HOLMES}}(t)\mathcal R_{\ell/B}^{\mathrm{HOLMES}} .
\tag{12}
$$

The [4 October model notebook](../../further/20261004_Numerical_Simple_Gas_Fading_and_BPT_Model.ipynb) used the following illustrative **base-ten logarithms** of ratios. We reuse the spectra and compute the initial weight from (7) for Disc A.

$$
\begin{array}{lrr}
&\text{Young stars}&\text{HOLMES}\\
\hline
[\mathrm{N\,II}]6583/\mathrm{H}\alpha&-1.00&+0.25\\
([\mathrm{S\,II}]6716+6731)/\mathrm{H}\alpha&-1.20&+0.20\\
{}[\mathrm{O\,III}]5007/\mathrm{H}\beta&-0.50&+0.50
\end{array}
$$

Exponentiate the table entries before applying (12). In the equations below $\mathcal R_{\mathrm{N2}}$, $\mathcal R_{\mathrm{S2}}$ and $\mathcal R_{\mathrm{O3}}$ are these three linear line ratios.

### Step 8. Find the first central BPT crossing

Use the two boundaries in Paper II's spaxel selection, on their left branches.

$$
\begin{aligned}
\log_{10}\mathcal R_{\mathrm{O3}}
&<\frac{0.61}{\log_{10}\mathcal R_{\mathrm{N2}}-0.05}+1.30,
&\log_{10}\mathcal R_{\mathrm{N2}}&<0.05,\\
\log_{10}\mathcal R_{\mathrm{O3}}
&<\frac{0.72}{\log_{10}\mathcal R_{\mathrm{S2}}-0.32}+1.30,
&\log_{10}\mathcal R_{\mathrm{S2}}&<0.32 .
\end{aligned}
\tag{13}
$$

For these templates both coordinates increase with $w_{\mathrm{HOLMES}}$ while each boundary decreases. Equate the two sides after substituting (12). Each crossing is unique. The [N II] Kauffmann boundary is reached at **0.181837** and the [S II] Kewley boundary at **0.311305**. The additional [N II] Kewley check in the code crosses at 0.392349. The first crossing controls the joint central classification.

Divide (11) by the old stellar column. The central BPT criterion becomes

$$
\boxed{\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_*^{\mathrm{old}}}>
2.15215\times10^{-12}\ \mathrm{yr}^{-1}.}
\tag{14}
$$

This example uses a particular pair of spectra. The notebook's illustrative 30 per cent initial HOLMES fraction already fails this central H II requirement.


## 5. When is a line bright enough to use?

### Step 9. Impose the flux cuts on the observed spectrum

Let $A_{\mathrm{pix}}$ be the projected area of one native spaxel, $b/a$ the axis ratio used in Paper II and $d_L$ the luminosity distance. The disc area contributing to the pixel is $A_{\mathrm{pix}}/(b/a)$. The foreground transmission at the line is $T_\ell=10^{-0.4k_\ell E(B-V)_{\mathrm{gas}}}$. Assume the same attenuation for both components.

Use $D_B=1$ for an H$\alpha$ denominator and $D_B=2.86$ for H$\beta$. For a Balmer line use its own denominator and set both component ratios to unity. Converting surface luminosity to flux gives

$$
F_\ell^{\mathrm{obs}}(t)=
\frac{A_{\mathrm{pix}} T_\ell}{4\pi d_L^2(b/a)D_B}
\left[
\mathcal R_{\ell/B}^{\mathrm{young}}\frac{\Sigma_{\mathrm{SFR}}(t)}{C_\alpha}
+\mathcal R_{\ell/B}^{\mathrm{HOLMES}}\mathcal L_\alpha^{\mathrm{HOLMES}}
\right].
\tag{15}
$$

Paper II requires each raw Balmer flux to reach a signal-to-noise ratio of at least three and a fixed flux floor. The joint limit is

$$
F_{\ell,\mathrm{limit}}=\max\!\left\{3\sigma_{F_\ell},\,
2\times10^{-19}\,\mathrm{erg\,s^{-1}\,cm^{-2}}\right\}.
$$

Multiply (15) by the inverse geometric factor, subtract the old light, then divide by the young line coefficient. For a positive young ratio the minimum physical SFR is

$$
\begin{aligned}
\Sigma_{\mathrm{SFR,limit},\ell}
=\max\Bigg\{0,\ &\frac{C_\alpha}{\mathcal R_{\ell/B}^{\mathrm{young}}}\left[
\frac{4\pi d_L^2(b/a)D_B F_{\ell,\mathrm{limit}}}{A_{\mathrm{pix}}T_\ell}
-\mathcal R_{\ell/B}^{\mathrm{HOLMES}}\mathcal L_\alpha^{\mathrm{HOLMES}}
\right]\Bigg\}.
\end{aligned}
\tag{16}
$$

If HOLMES alone clear the raw limit, the line remains detectable while this light persists. Failure of either Balmer line puts the region in Paper II's ND category. Detecting both still permits an NSF classification. NSF by itself identifies neither the ionizing source nor the local SFR.

### Step 10. Impose the equivalent width requirement

Divide observed H$\alpha$ by the observed continuum flux density at the line. Define $\mathrm{EW}_\alpha^{\mathrm{HOLMES}}$ using the HOLMES contribution to the line and the **same total continuum**. For constant continuum and positive old light,

$$
\begin{aligned}
w_{\mathrm{HOLMES}}(t)\,\mathrm{EW}_\alpha(t)&=\mathrm{EW}_\alpha^{\mathrm{HOLMES}},\\
\mathrm{EW}_\alpha(t)>6\,\text{Å}
\quad\Longleftrightarrow\quad
\Sigma_{\mathrm{SFR}}(t)&>
C_\alpha\mathcal L_\alpha^{\mathrm{HOLMES}}
\left(\frac{6\,\text{Å}}{\mathrm{EW}_\alpha^{\mathrm{HOLMES}}}-1\right).
\end{aligned}
\tag{17}
$$

A nonpositive right side imposes no further restriction on a positive SFR. For zero old light or evolving continuum, compare the total line to six angstroms times the continuum directly.

## 6. Apply the selection with line uncertainties

### Step 11. Propagate the uncertainties into each BPT plane

We follow the marginal error prescription in [SFR+Z.py](../../further/SFR+Z.py) to compare two classification rules. Use independent raw flux errors and the Calzetti coefficients $k_\ell$ with $R_V=4.05$. Differentiating the log Balmer decrement gives the formal error in the gas colour excess. We retain this error even at a dust-free mean.

$$
\sigma_{E(B-V)_{\mathrm{gas}}}
=\frac{2.5}{\ln(10)(k_\beta-k_\alpha)}
\sqrt{\left(\frac{\sigma_{F_\alpha}}{F_\alpha^{\mathrm{obs}}}\right)^2+
\left(\frac{\sigma_{F_\beta}}{F_\beta^{\mathrm{obs}}}\right)^2}.
\tag{18}
$$

Apply the attenuation correction to each flux and propagate the marginal errors in quadrature. For [S II], sum the two corrected fluxes and add their variances before forming the ratio.

$$
\begin{aligned}
\left(\frac{\sigma_{F_\ell^{\mathrm{corr}}}}{F_\ell^{\mathrm{corr}}}\right)^2
&=\left(\frac{\sigma_{F_\ell}}{F_\ell^{\mathrm{obs}}}\right)^2+
\left[0.4\ln(10)k_\ell\sigma_{E(B-V)_{\mathrm{gas}}}\right]^2,\\
\sigma_{\log_{10}\mathcal R_{\ell/B}}
&=\frac{1}{\ln(10)}
\sqrt{\left(\frac{\sigma_{F_\ell^{\mathrm{corr}}}}{F_\ell^{\mathrm{corr}}}\right)^2+
\left(\frac{\sigma_{F_B^{\mathrm{corr}}}}{F_B^{\mathrm{corr}}}\right)^2}.
\end{aligned}
\tag{19}
$$

This convention omits cross terms from the common Balmer decrement. The quoted BPT margins reproduce a selection convention. They do not give a joint probability of excitation class.

### Step 12. Locate the first failure as the SFR falls

**Paper II criterion.** Test (13) at the centre and move each coordinate separately by its positive and negative one-standard-deviation error. On the decreasing branches the two positive displacements are restrictive. Also check the [N II] Kewley curve used by the code, with right side $0.61/(\log_{10}\mathcal R_{\mathrm{N2}}-0.47)+1.19$. The first failed test sets the BPT limit in this example.

**Implementation comparison.** The plotted class2 selection allows displaced [N II] points to enter Composite if the centre is H II and they remain below the Kewley curve. This differs from requiring every displaced point to remain H II. We evaluate both rules with the same six raw detections. Requiring detected [N II], both [S II] lines and [O III] in addition to the Balmer lines is a conservative choice for this experiment. The pipeline can also handle weak lines.

Both calculations assume a usable footprint with stellar post-fit signal-to-noise above 25 and a resolved intrinsic H$\alpha$ dispersion below $45\,\mathrm{km\,s^{-1}}$ after instrumental subtraction in quadrature. The gas equations alone cannot predict either quantity. We also require the diagnostic to remain in its calibration range.


## 7. Solve for entry and exit without equilibrium

### Step 13. Combine the conditions that require a minimum SFR

Suppose the line properties, errors, old column and continuum are fixed, the other quality tests pass and each selection admits all SFRs above a single threshold. Then all tests must hold together. Their joint boundary is

$$
\begin{aligned}
\Sigma_{\mathrm{SFR,limit}}&=\max\left\{
0,\ \max_{\ell\ \mathrm{required}}\Sigma_{\mathrm{SFR,limit},\ell},
\ \Sigma_{\mathrm{SFR,limit,EW}},\ \Sigma_{\mathrm{SFR,limit,BPT}}\right\},\\
F_{\mathrm{SFR,limit}}&=\frac{\Sigma_{\mathrm{SFR,limit}}}{\Sigma_{\mathrm{SFR}}(0)}.
\end{aligned}
\tag{20}
$$

The last two terms follow from (17) and §6. At a boundary use the original strict or inclusive inequality. A single instant of equality adds no duration. For estimates based only on Balmer detections take just the two corresponding line limits.

### Step 14. Find the maximum attainable SFR

Differentiate the molecular budget once more. At a stationary point the derivative of the consumption term vanishes, leaving

$$
\left.\frac{d^2\Sigma_{\mathrm{H_2}}}{dt^2}\right|_{d\Sigma_{\mathrm{H_2}}/dt=0}
=-\gamma_{\mathrm{HI}}\Sigma_\Phi(t)<0
\tag{21}
$$

for positive supply. Every stationary point is therefore a strict maximum. Equation (2) tends to zero. If (3) is nonpositive the maximum is at $t=0$. If (3) is positive there is exactly one interior maximum.

Substitute (2) into $\Sigma_\Phi(t)=\gamma_{\mathrm{H_2}}\Sigma_{\mathrm{H_2}}(t)$, cancel $e^{-\gamma_{\mathrm{H_2}}t}$ and collect the remaining exponential. For unequal rates and an initial rise this gives

$$
\begin{aligned}
e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t_{\mathrm{SFR,max}}}
&=\frac{\gamma_{\mathrm{H_2}}
[(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)]}
{\gamma_{\mathrm{HI}}\Sigma_\Phi(0)},\\
t_{\mathrm{SFR,max}}
&=\frac{1}{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}
\ln\!\left[
\frac{\gamma_{\mathrm{HI}}\Sigma_\Phi(0)}
{\gamma_{\mathrm{H_2}}[(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)]}
\right].
\end{aligned}
\tag{22}
$$

At equal rates (2) gives $t_{\mathrm{SFR,max}}=1/\gamma_{\mathrm{H_2}}-\Sigma_{\mathrm{H_2}}(0)/\Sigma_\Phi(0)$ for an initial rise.

### Step 15. Choose the correct crossings of the boundary

A limit above the maximum gives an empty window. A zero limit permits every finite time. For a positive limit below the maximum, solve $F_{\mathrm{SFR}}(t)=F_{\mathrm{SFR,limit}}$ on the declining branch for the exit. The entry is zero if $F_{\mathrm{SFR,limit}}\le1$. Otherwise solve on the rising branch for entry. Tangency gives zero duration. With zero initial supply the decline is purely exponential and the exit for $0<F_{\mathrm{SFR,limit}}\le1$ is $-\ln(F_{\mathrm{SFR,limit}})/\gamma_{\mathrm{H_2}}$.

## 8. Turn local crossings into a lifetime

### Step 16. Solve the equal-rate case explicitly

For positive supply and equal rates, multiply the crossing equation in (2) by $\Sigma_{\mathrm{H_2}}(0)/\Sigma_\Phi(0)$. Put the same time offset inside and outside the exponential.

$$
\begin{aligned}
&\left[t+\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}\right]
\exp\!\left[-\gamma_{\mathrm{H_2}}\left(t+\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}\right)\right]\\
&\qquad=\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}F_{\mathrm{SFR,limit}}
\exp\!\left[-\gamma_{\mathrm{H_2}}\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}\right].
\end{aligned}
\tag{23}
$$

Multiply by $-\gamma_{\mathrm{H_2}}$. The Lambert function inverts a number times its own exponential. The two candidate times are

$$
\begin{aligned}
t_{\mathrm{crossing}}
={}&-\frac{1}{\gamma_{\mathrm{H_2}}} W_{0\ \mathrm{or}\ -1}\!\left(
-\frac{\gamma_{\mathrm{H_2}}\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}
F_{\mathrm{SFR,limit}}
e^{-\gamma_{\mathrm{H_2}}\Sigma_{\mathrm{H_2}}(0)/\Sigma_\Phi(0)}
\right)\\
&-\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)} .
\end{aligned}
\tag{24}
$$

Keep real, nonnegative times. The principal branch describes a rising crossing when present. The $-1$ branch describes exit. For both rates $0.5\,\mathrm{Gyr}^{-1}$, initial supply per molecular mass $0.8\,\mathrm{Gyr}^{-1}$ and threshold 1.05, visibility runs from **0.202 to 1.421 Gyr**. For unequal rates solve (2) directly, increasing the upper time until the declining branch is below the limit.

### Step 17. Require the same area at every epoch

For one interval per region, the entire chosen set is available after the last entry and before the first exit. If any required region never qualifies, the duration is zero. Otherwise

$$
\boxed{T_{\mathrm{complete}}=\max\left\{0,\,
\min_i t_{\mathrm{exit},i}-\max_i t_{\mathrm{entry},i}\right\}.}
\tag{25}
$$

For $\gamma_{\mathrm{HI}}>\gamma_{\mathrm{H_2}}$ the integral in (2) lies between zero and $1/(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$. Insert these bounds at the declining crossing and take logarithms. For $0<F_{\mathrm{SFR,limit}}\le1$ this gives

$$
\frac{\ln(1/F_{\mathrm{SFR,limit}})}{\gamma_{\mathrm{H_2}}}
\le t_{\mathrm{exit}}\le
\frac{1}{\gamma_{\mathrm{H_2}}}
\ln\!\left[
\frac{1}{F_{\mathrm{SFR,limit}}}
\left(1+\frac{\Sigma_\Phi(0)}
{\Sigma_{\mathrm{H_2}}(0)(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})}\right)\right].
$$

At a declining crossing, differentiating the equality with respect to the logarithmic SFR limit gives

$$
\frac{\partial t_{\mathrm{exit}}}{\partial\ln\Sigma_{\mathrm{SFR,limit}}}
=\left[\frac{\Sigma_\Phi(t_{\mathrm{exit}})}{\Sigma_{\mathrm{H_2}}(t_{\mathrm{exit}})}
-\gamma_{\mathrm{H_2}}\right]^{-1}<0 .
\tag{26}
$$

A nearly flat SFR history makes the inferred time sensitive to the adopted threshold. If dust, leakage, the continuum or other conditions vary, evaluate the individual criteria at each time. Intersect their allowed intervals and sum their lengths. A single crossing can then miss entire intervals.

## 9. Apply the calculation at 4 kpc in Disc A

### Step 18. Start from the same non-equilibrium ring

Use 360 equally spaced directions and a common onset. Only the stripping rate varies with azimuth $\varphi$. The parameters from the previous calculations are

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(0)&=10\,M_\odot\,\mathrm{pc}^{-2},
&\Sigma_{\mathrm{HI}}(0)&=16\,M_\odot\,\mathrm{pc}^{-2},\\
\tau_{\mathrm{conv}}&=\tau_{\mathrm{dep}}=2\,\mathrm{Gyr},
&R&=\eta=0.4,\\
Z_{\mathrm{gas}}(0)&=0.014,\quad Z_\Phi=0.007,
&y&=0.010,\\
\gamma_{\mathrm{strip}}(\varphi)&=(1.4+0.6\cos\varphi)\,\mathrm{Gyr}^{-1}.
\end{aligned}
\tag{27}
$$

The initial SFR surface density is $0.005\,M_\odot\,\mathrm{yr}^{-1}\mathrm{kpc}^{-2}$. Equations (1)–(4) give $d\ln\Sigma_{\mathrm{SFR}}/dt=0.8-0.5=+0.3\,\mathrm{Gyr}^{-1}$ and $dZ_{\mathrm{gas}}/dt=0.003-0.8(0.014-0.007)=-0.0026\,\mathrm{Gyr}^{-1}$ at onset. The gas initially dilutes as the SFR rises.

### Step 19. Set the observing conditions explicitly

Take $\Sigma_*^{\mathrm{old}}=4\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$ and $\mathrm{EW}_\alpha^{\mathrm{HOLMES}}=1\,\text{Å}$. Use a face-on, dust-free mean, a $0.2$ arcsec square native spaxel and the nearby-galaxy approximation $A_{\mathrm{pix}}/d_L^2$ equal to its solid angle in consistent units. Use a [S II] doublet ratio $6716/6731=1.4$ for both components.

In units of $10^{-20}\,\mathrm{erg\,s^{-1}\,cm^{-2}}$, take a raw flux uncertainty of 2 per line and a floor of 20. Equation (15) gives initial young and old H$\alpha$ fluxes of 788.93 and 30.19. The initial HOLMES fraction is 0.03686 and the total equivalent width is $27.13\,\text{Å}$. Old H$\beta$ alone supplies 10.56 flux units. The two Balmer lines therefore have different detection lifetimes.

### Step 20. Compare the resulting limits

$$
\begin{array}{lrrr}
\text{Requirement} & F_{\mathrm{SFR,limit}}&\text{First exit (Gyr)}&\text{Last exit (Gyr)}\\
\hline
\text{Both Balmer lines} &0.03424&7.422&8.134\\
\text{All six raw lines} &0.03424&7.422&8.134\\
\text{Central BPT alone} &0.17217&4.191&4.885\\
\text{Equivalent width alone} &0.19133&3.980&4.670\\
\text{Class2, EW and six lines} &0.19133&3.980&4.670\\
\text{Strict BPT, EW and six lines} &0.20169&3.875&4.562
\end{array}
$$

Here the positive horizontal error on [N II]/H$\alpha$ reaches the Kauffmann boundary first. At that instant $w_{\mathrm{HOLMES}}=0.15947$ and $\mathrm{EW}_\alpha=6.271\,\text{Å}$. The physical SFR surface density is still $1.0084\times10^{-3}\,M_\odot\,\mathrm{yr}^{-1}\mathrm{kpc}^{-2}$.

The bounds in §8 give $3.20208\le t_{\mathrm{exit}}/\mathrm{Gyr}\le3.87502$ for the most strongly stripped direction. The exact crossing is 3.87478 Gyr. For the weakest stripping the upper bound is 4.58837 Gyr, about 26 Myr later than the crossing. The bounds assume the fixed light model. Extrapolating the Balmer lifetime to 7–8 Gyr also requires enough gas to keep absorbing the old population's ionizing photons.


## 10. Can we see the two chemical extrema?

### Step 21. Compare the least active direction with the limit

Hold the initial columns fixed and differentiate (2) with respect to the stripping rate.

$$
\frac{\partial F_{\mathrm{SFR}}(t)}{\partial\gamma_{\mathrm{strip}}}
=-e^{-\gamma_{\mathrm{H_2}}t}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\int_0^t u\,e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du<0 .
\tag{28}
$$

This holds for $t>0$ and positive initial supply even during an initial SFR rise. The most strongly stripped direction therefore exits first for a common limit and initial selection. To retain the full ring at the scatter maximum the threshold must lie below **0.26686** of the initial SFR. At the covariance minimum the corresponding limit is **0.18952**. The assumed **0.20169** lies between them.

![Selection coverage and conditional chemical visibility intervals](assets/20261222_chemical_visibility/visibility_windows.png)

**Figure 1.** The upper panel shows the fraction of the original ring meeting each test. The shaded interval marks partial coverage under the strict selection. The lower panel adds the separate precision requirements derived in §§12–13. The start of each coloured bar depends on the assumed precision.

### Step 22. Identify the part of the evolution we miss

Just before the first exit at 3.875 Gyr, the physical covariance has already reached **99.93 per cent** of its eventual negative amplitude. The ring loses complete coverage 0.125 Gyr before the formal minimum. A strong negative covariance can therefore be measurable even when its exact minimum is inaccessible. Under class2, 307 of 360 directions still qualify at the minimum, compared with 225 under the strict selection.

## 11. Why an intermediate old stellar column can help

### Step 23. Vary the old stellar mass at fixed gas history

Equation (16) subtracts the HOLMES luminosity from the line luminosity needed for detection. While the line threshold is positive,

$$
\frac{\partial\Sigma_{\mathrm{SFR,limit},\ell}}{\partial\Sigma_*^{\mathrm{old}}}
=-C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}
\frac{\mathcal R_{\ell/B}^{\mathrm{HOLMES}}}{\mathcal R_{\ell/B}^{\mathrm{young}}}.
\tag{29}
$$

The slope is negative for a line produced by both populations. In contrast, (11) raises the required SFR in proportion to the old stellar column at fixed allowed fraction. Equation (17) does the same at fixed HOLMES equivalent width below $6\,\text{Å}$. The joint limit takes the largest requirement.

![Competition between raw line detection and the H II selection](assets/20261222_chemical_visibility/old_stellar_column.png)

**Figure 2.** Varying only the old column and its associated continuum, complete coverage at the scatter maximum requires approximately $(2.90,5.51)\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$, shaded light green. At the covariance minimum the interval narrows to $(3.22,3.72)\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$, shaded dark green.

### Step 24. Locate the longest complete coverage in this example

At $10^8\,M_\odot\,\mathrm{kpc}^{-2}$ the weaker [S II] line sets the first exit at 1.274 Gyr. Equating its threshold to the BPT threshold gives the longest interval in this scan, **4.201 Gyr** at $3.30\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$. At $8\times10^8\,M_\odot\,\mathrm{kpc}^{-2}$ the equivalent width ends complete coverage at 2.591 Gyr. Deeper data or a different treatment of weak lines can move or remove the low-mass boundary.


## 12. How precisely must we measure the scatter?

### Step 25. Specify what a spectrum measures

The fixed line ratios in (12) have no dependence on the evolving $Z_{\mathrm{gas}}$. They determine a selection history for these templates. To forecast the time over which the physical signal can be distinguished, we need an additional measurement model.

Suppose each of $N$ independent, equally weighted apertures provides unbiased estimates of $\log_{10} Z_{\mathrm{gas}}$ and $\log_{10}\Sigma_{\mathrm{SFR}}$. For this calculation, add centred Gaussian errors to the two logarithms. Use standard deviations $\sigma_{\mathrm{error},\log Z}$ and $\sigma_{\mathrm{error},\log\mathrm{SFR}}$, and within-aperture error covariance $C_{\mathrm{error}}$. They are common to the apertures and known. Condition on the true maps and a fixed set of regions. All spatial moments use divisor $N$.

### Step 26. Remove the variance caused by measurement errors

Subtract the observed mean from each measurement, square and average. Writing the average around the ring as $\langle\ \rangle_\varphi$ gives

$$
\begin{aligned}
\mathrm{Var}_\varphi(\log_{10}Z_{\mathrm{measured}})
={}&\mathrm{Var}_\varphi(\log_{10}Z_{\mathrm{gas}})\\
&+\frac{2}{N}\sum_{i=1}^N
\left[\log_{10}Z_{\mathrm{gas},i}-\langle\log_{10}Z_{\mathrm{gas}}\rangle_\varphi\right]
\epsilon_{\log Z,i}\\
&+\frac{1}{N}\sum_{i=1}^N\epsilon_{\log Z,i}^2
-\left(\frac{1}{N}\sum_{i=1}^N\epsilon_{\log Z,i}\right)^2 .
\end{aligned}
\tag{30}
$$

Here $\epsilon_{\log Z,i}$ is the log metallicity error. The true residuals sum to zero. The linear term has zero expectation and the last term subtracts the variance of the mean. The unbiased estimator is

$$
\widehat{\mathrm{Var}}_{\varphi,\mathrm{corrected}}(\log_{10}Z_{\mathrm{gas}})
=\mathrm{Var}_\varphi(\log_{10}Z_{\mathrm{measured}})
-\left(1-\frac{1}{N}\right)\sigma_{\mathrm{error},\log Z}^2 .
\tag{31}
$$

### Step 27. Find the uncertainty of this estimator

Independence gives the variance of the linear sum in (30). Removing the mean leaves $N-1$ independent Gaussian directions in an orthonormal basis. The square of each has variance $2\sigma_{\mathrm{error},\log Z}^4$. Linear and quadratic contributions have zero covariance because centred Gaussian third moments vanish. Add their variances to obtain

$$
\begin{aligned}
\mathrm{Var}_{\mathrm{noise}}\!\left[
\widehat{\mathrm{Var}}_{\varphi,\mathrm{corrected}}(\log_{10}Z_{\mathrm{gas}})\right]
={}&\frac{4\sigma_{\mathrm{error},\log Z}^2}{N}
\mathrm{Var}_\varphi(\log_{10}Z_{\mathrm{gas}})\\
&+\frac{2(N-1)}{N^2}\sigma_{\mathrm{error},\log Z}^4 .
\end{aligned}
\tag{32}
$$

Use the variance to test for scatter. A negative noise-corrected estimate remains possible for weak signals. Taking its square root or setting it to zero would bias the comparison.

## 13. When can we distinguish a negative covariance?

### Step 28. Expand the product of the two measured residuals

There are two terms linear in the errors. One multiplies each true metallicity residual by its log SFR error. The other multiplies each true log SFR residual by its metallicity error. Both average to zero over repeated measurements. The product of the two centred errors has mean $(1-1/N)C_{\mathrm{error}}$. Subtract it to obtain

$$
\begin{aligned}
&\widehat{\mathrm{Cov}}_{\varphi,\mathrm{corrected}}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\quad=\mathrm{Cov}_\varphi(\log_{10}Z_{\mathrm{measured}},
\log_{10}\Sigma_{\mathrm{SFR,measured}})
-\left(1-\frac{1}{N}\right)C_{\mathrm{error}} .
\end{aligned}
\tag{33}
$$

### Step 29. Include shared errors in the uncertainty

In each independent direction left after centring, the two Gaussian errors contribute a product with second moment

$$
\mathbb E\left[\epsilon_{\log Z}^2\epsilon_{\log\mathrm{SFR}}^2\right]
=\sigma_{\mathrm{error},\log Z}^2\sigma_{\mathrm{error},\log\mathrm{SFR}}^2+2C_{\mathrm{error}}^2 .
$$

Subtracting the squared mean leaves one copy of $C_{\mathrm{error}}^2$. Including the cross term between the two linear contributions gives

$$
\begin{aligned}
&\mathrm{Var}_{\mathrm{noise}}\!\left[
\widehat{\mathrm{Cov}}_{\varphi,\mathrm{corrected}}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\right]\\
&\quad=\frac{\sigma_{\mathrm{error},\log Z}^2}{N}
\mathrm{Var}_\varphi(\log_{10}\Sigma_{\mathrm{SFR}})
+\frac{\sigma_{\mathrm{error},\log\mathrm{SFR}}^2}{N}
\mathrm{Var}_\varphi(\log_{10}Z_{\mathrm{gas}})\\
&\qquad+\frac{2C_{\mathrm{error}}}{N}
\mathrm{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&\qquad+\frac{N-1}{N^2}\left[
\sigma_{\mathrm{error},\log Z}^2\sigma_{\mathrm{error},\log\mathrm{SFR}}^2+C_{\mathrm{error}}^2\right].
\end{aligned}
\tag{34}
$$

### Step 30. Intersect precision with spatial coverage

For scatter, require the true variance to reach at least twice the square root of (32). For negative covariance, require minus the true covariance to reach at least twice the square root of (34). Use $N=36$ independent apertures evenly spaced around the ring, errors of 0.020 dex in log metallicity and 0.040 dex in log SFR, and $C_{\mathrm{error}}=0$. The 360 angular samples used for the coverage curve are numerical integration points. They supply no extra independent spectra.

The expected signal divided by its standard error crosses two at **2.458 Gyr for variance** and **1.374 Gyr for negative covariance**. Both stay above two until complete selection ends. Hence

$$
\begin{aligned}
T_{\mathrm{scatter}}&=(3.87478-2.45825)\,\mathrm{Gyr}=1.417\,\mathrm{Gyr},\\
T_{\mathrm{negative\ covariance}}&=(3.87478-1.37361)\,\mathrm{Gyr}=2.501\,\mathrm{Gyr}.
\end{aligned}
\tag{35}
$$

This is an expected precision criterion. It gives neither the detection probability for a particular observation nor the significance of a difference from an unstripped control. Correlated apertures, changing errors and selection on noisy lines require a joint measurement model.


## 14. What changes when sectors disappear?

### Step 31. Specify coverage and duration for the intended statistic

Let $A_i$ be the original disc area of region $i$ and let $\mathcal I_{\mathrm{selected},i}(t)$ equal one when it meets the required tests and zero otherwise. Then

$$
\begin{aligned}
f_{\mathrm{area}}(t)&=
\frac{\sum_i A_i\mathcal I_{\mathrm{selected},i}(t)}{\sum_i A_i},\\
p_{\mathrm{selected},i}(t)&=
\frac{A_i\mathcal I_{\mathrm{selected},i}(t)}
{\sum_j A_j\mathcal I_{\mathrm{selected},j}(t)} .
\end{aligned}
\tag{36}
$$

The second line defines weights only at positive coverage. Require enough independent sightlines with distinct locations to estimate a contrast. For each statistic choose a minimum area and a precision test for the actual retained set. With $\mathbf 1$ denoting an indicator,

$$
\boxed{
\begin{aligned}
T_{\mathrm{observable}}
=\int_0^\infty &\mathbf 1\{f_{\mathrm{area}}(t)\ge f_{\mathrm{area,required}}\}\\
&\times\mathbf 1\{\text{required spatial sampling and precision hold at }t\}\,dt .
\end{aligned}}
\tag{37}
$$

For complete coverage use $f_{\mathrm{area,required}}=1$. If precision also holds on one interval, subtract the later of the two entry times from the earlier of the two exit times and take the maximum of the result and zero. Multiple intervals require the integral in (37).

### Step 32. Recompute the spatial contrasts on the surviving area

Expanding the pairwise product and using $\sum_i p_{\mathrm{selected},i}=1$ gives the mean of the product minus the product of the means. Thus, at a common time,

$$
\begin{aligned}
&\mathrm{Cov}_{\mathrm{selected}}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\frac{1}{2}\sum_{i,j}p_{\mathrm{selected},i}p_{\mathrm{selected},j}
\log_{10}\!\left(\frac{Z_{\mathrm{gas},i}}{Z_{\mathrm{gas},j}}\right)
\log_{10}\!\left(\frac{\Sigma_{\mathrm{SFR},i}}{\Sigma_{\mathrm{SFR},j}}\right).
\end{aligned}
\tag{38}
$$

Replace the second log ratio by the first to obtain the variance. Its square root gives the scatter. In Disc A the most strongly stripped, most metal-rich directions leave first. Their largest contrasts with the rest of the ring disappear from both sums. In an initially structured disc the selection can change either statistic in either direction.

For a radial gradient, use a common radial baseline and require sufficient angular coverage in every fitted annulus. For complete annuli the first exit is the earliest among all required radii. A fit to a shrinking radial interval measures a different part of the disc. Empty intervals have undefined moments.

## 15. Total Hα changes the covariance before selection

### Step 33. Convert the total luminosity to an apparent SFR

Paper II converts attenuation-corrected H$\alpha$ to SFR. If all of the light is attributed to young stars, (5) gives

$$
\begin{aligned}
\Sigma_{\mathrm{SFR,from\ total\ H}\alpha}
&=\Sigma_{\mathrm{SFR}}+C_\alpha\epsilon_\alpha q_{\mathrm{H,HOLMES}}\Sigma_*^{\mathrm{old}},\\
\log_{10}\!\left(\frac{\Sigma_{\mathrm{SFR,from\ total\ H}\alpha}}
{\Sigma_{\mathrm{SFR}}}\right)&=-\log_{10}(1-w_{\mathrm{HOLMES}}),\\
\frac{\partial\log_{10}\Sigma_{\mathrm{SFR,from\ total\ H}\alpha}}
{\partial\log_{10}\Sigma_{\mathrm{SFR}}}&=1-w_{\mathrm{HOLMES}} .
\end{aligned}
\tag{39}
$$

The absolute log SFR offset is positive and largest in the faintest regions for a common old column. At the strict boundary in §9 the excess is 0.0754 dex. The last line shows that the contrast in log SFR shrinks.

### Step 34. Bound the covariance on the same support

For a common old column, the mean value theorem multiplies each nonzero log SFR difference in (38) by a number between $1-w_{\mathrm{HOLMES,limit}}$ and one. If all pairs are oppositely ordered in metallicity and SFR, the products all have the same negative or zero sign. For nonzero covariance,

$$
1-w_{\mathrm{HOLMES,limit}}
\le
\frac{\left|\mathrm{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},
\log_{10}\Sigma_{\mathrm{SFR,from\ total\ H}\alpha})\right|}
{\left|\mathrm{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},
\log_{10}\Sigma_{\mathrm{SFR}})\right|}
\le1 .
\tag{40}
$$

This bound compares identical areas. Varying old columns or cancellation between positive and negative pairs can invalidate it.

### Step 35. Recompute the minimum while coverage is complete

With time-independent weights, differentiate the covariance by the product rule. The minimum requires a change from a negative to a positive derivative. Using (39), the equation to solve is

$$
\begin{aligned}
0={}&\mathrm{Cov}_\varphi\!\left(
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t},
\log_{10}\Sigma_{\mathrm{SFR,from\ total\ H}\alpha}\right)\\
&+\mathrm{Cov}_\varphi\!\left(
\log_{10}Z_{\mathrm{gas}},
\frac{1-w_{\mathrm{HOLMES}}}{\ln(10)}
\left[\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}-\gamma_{\mathrm{H_2}}\right]\right).
\end{aligned}
\tag{41}
$$

For the first term, differentiate (4) and divide by the instantaneous metallicity times $\ln(10)$,

$$
\frac{\partial \log_{10}Z_{\mathrm{gas}}}{\partial t}
=\frac{1}{Z_{\mathrm{gas}}\ln(10)}
\left[\frac{y(1-R)}{\tau_{\mathrm{dep}}}
+\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}(Z_\Phi-Z_{\mathrm{gas}})\right].
$$

The minimum moves from **3.999 to 3.490 Gyr** in Disc A. This shift precedes the first loss of area. It isolates the SFR tracer by keeping the true gas metallicity on the other axis.

## 16. Can excitation alone imitate enrichment?

### Step 36. Hold the component spectra fixed

In the example, changing $Z_{\mathrm{gas}}(0)$ or $y$ changes (4) while leaving (5), (12) and (15) unchanged. The same six line histories are compatible with different chemical histories. Thus Paper II's fixed templates alone cannot predict how accurately a diagnostic recovers $\Sigma_Z/\Sigma_{\mathrm{H_2}}$.

We can still calculate the apparent signal produced by the changing mixture. As a diagnostic example use the [Paper I O3N2 calibration](../../further/paper1.tex) in its adopted range $-1.1\le\mathrm{O3N2}\le1.7$. The individual lines label the observable. The gas model still evolves just one metal mass surface density $\Sigma_Z$.

$$
\begin{aligned}
\mathrm{O3N2}(t)&=\log_{10}\!\left(\frac{\mathcal R_{\mathrm{O3}}(t)}
{\mathcal R_{\mathrm{N2}}(t)}\right),\\
\mathrm{Abundance}_{\mathrm{M13}}(t)&=8.533-0.214\,\mathrm{O3N2}(t).
\end{aligned}
\tag{42}
$$

### Step 37. Differentiate the apparent abundance

Substitute the luminosity-weighted ratios from (12) and differentiate the two logarithms separately.

$$
\begin{aligned}
\frac{d\,\mathrm{Abundance}_{\mathrm{M13}}}{dw_{\mathrm{HOLMES}}}
=\frac{0.214}{\ln(10)}\left[
\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{N2}}^{\mathrm{young}}}
{\mathcal R_{\mathrm{N2}}(t)}
-\frac{\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}-\mathcal R_{\mathrm{O3}}^{\mathrm{young}}}
{\mathcal R_{\mathrm{O3}}(t)}\right].
\end{aligned}
\tag{43}
$$

Multiply by the two positive mixed ratios. The terms proportional to $w_{\mathrm{HOLMES}}$ cancel. The sign is positive exactly when

$$
\frac{\mathcal R_{\mathrm{N2}}^{\mathrm{HOLMES}}}{\mathcal R_{\mathrm{N2}}^{\mathrm{young}}}
>
\frac{\mathcal R_{\mathrm{O3}}^{\mathrm{HOLMES}}}{\mathcal R_{\mathrm{O3}}^{\mathrm{young}}}.
\tag{44}
$$

The two contrasts here are 17.78 and 10. A lower SFR at fixed old column raises the HOLMES fraction and therefore the apparent abundance. This generates a negative covariance even if the true abundance is uniform around the ring. Reversing the contrast inequality reverses this effect.

### Step 38. Estimate the size of the effect

Relative to the pure young spectrum, the apparent offset is $+0.01813$ dex initially, $+0.03828$ dex at the strict limit and $+0.03993$ dex at the central [N II] boundary. These are local offsets. At the true scatter maximum the azimuthal scatter from mixing alone is **0.00141 dex**, and its covariance with the log total H$\alpha$ SFR is **$-6.13\times10^{-5}\,\mathrm{dex}^2$**.

The calibration output and $\log_{10}Z_{\mathrm{gas}}$ have different physical definitions. Adding the offsets above to the true map would assume a particular dependence of the line ratios on metallicity. That dependence has yet to be supplied.


## 17. Compare the physical and selected histories

### Step 39. Separate the loss of area from the choice of SFR tracer

![Scatter and covariance on the complete ring and surviving H II area](assets/20261222_chemical_visibility/selected_moments.png)

**Figure 3.** The solid curves retain every direction. Dashed curves keep the true chemical and SFR maps only where the strict selection passes. The orange curve replaces the selected SFR by its total H$\alpha$ estimate. The shaded intervals indicate partial coverage and loss of the H II sample. The points mark the physical extrema and the earlier minimum using total H$\alpha$.

At 3.999 Gyr the physical scatter is 0.01764 dex. The selected scatter is 0.01369 dex. For the covariance at the same instant we obtain

$$
\begin{array}{lrr}
\text{Area and SFR tracer} & \text{Covariance }(\mathrm{dex}^2) &
\text{Magnitude retained}\\
\hline
\text{Complete, physical SFR}&-9.007\times10^{-4}&100.0\%\\
\text{Selected, physical SFR}&-5.329\times10^{-4}&59.2\%\\
\text{Selected, total H}\alpha&-4.577\times10^{-4}&50.8\%
\end{array}
$$

Only the last comparison changes the tracer. The reduction to 59.2 per cent arises entirely from which directions remain. The rapid drop in scatter after the first exit can occur without any extra mixing of metals in the gas.

### Step 40. Find the precision needed for any scatter window

Square the two-standard-error condition in §13, insert (32) and solve the resulting quadratic in the true variance. The negative root is unphysical. The positive root requires

$$
\mathrm{Var}_\varphi(\log_{10} Z_{\mathrm{gas}})
\ \ge\
\frac{8+\sqrt{64+8(N-1)}}{N}\,\sigma_{\mathrm{error},\log Z}^2 .
\tag{45}
$$

At $N=36$ and 0.020 dex error the minimum resolvable intrinsic scatter is 0.01717 dex. The actual maximum is only 0.01795 dex. Errors above **0.02090 dex** erase the complete-ring scatter window at this precision criterion even with unchanged emission. The interval in (35) is sensitive to a small change in measurement quality.

## 18. Reproduce and interpret the calculation

### What fixes the lifetime in an observed galaxy?

Start with the initial gas, metal and old stellar maps. Evaluate (2), (4) and (5) separately in each region. If a neighbouring region supplies the ionizing photons, use its young luminosity and a spatial illumination model. For evolving leakage Paper II allows

$$
\begin{aligned}
\mathcal R_{\ell/B}^{\mathrm{young}}(t)
={}&[1-f_{\mathrm{leak}}(t)]\mathcal R_{\ell/B}^{\mathrm{HII}}
+f_{\mathrm{leak}}(t)\mathcal R_{\ell/B}^{\mathrm{leak}} .
\end{aligned}
\tag{46}
$$

Here $f_{\mathrm{leak}}$ is the fraction of young Balmer emission powered by leaked photons absorbed within the region. Photons leaving the galaxy require a separate absorption factor. The two-source model omits shocks, active nuclei and other possible sources of emission.

For a quantitative lifetime, supply metallicity-dependent spectra or an independently validated abundance response, attenuation, continuum, line errors and widths. Apply the actual weak-line handling, spatial sampling and masks. Propagate shared line errors and any covariance between nearby spectra through selection and abundance inference. Compare with a matched unstripped history to attribute a measured contrast to stripping when the initial map is structured.

### Sources in the project

[Paper II](../../further/paper2.tex), §§2 and 6, supplies the spaxel selection and emission model. The [4 October experiment](../../further/20261004_Numerical_Simple_Gas_Fading_and_BPT_Model.ipynb) supplies the illustrative spectra. The [21 October analysis notebook](../../further/20261021_plot_paper_2.ipynb), [gas-map script](../../further/SFR+Z.py) and [equivalent width calculation](../../further/proxy_EWHa.py) motivate the implementation comparison. The [spatial derivation](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md) and [timing script](assets/20261222_metallicity_peaks/verify_peaks.py) specify Disc A. The present experiment reads no observed maps.

### Numerical checks

The [verification script](assets/20261222_chemical_visibility/verify_visibility.py) compares (2) against direct gas integration in 25 histories at 241 times, including no supply and equal, nearly equal and reversed rates. The largest absolute difference in SFR fraction is $2.48\times10^{-13}$. Both Lambert branches reproduce the delayed window.

For seven old columns, direct tests of all displaced BPT coordinates, six detections and equivalent width agree with the strict joint limit on 5,001 SFR fractions each. Doubling the angular grid to 720 leaves the two limiting times unchanged to the quoted precision. Coverage at the covariance minimum changes from 62.50 to 62.64 per cent.

For each of two within-aperture error correlations, 0 and $-0.4$, 120,000 Gaussian realisations at 3 Gyr reproduce the standard deviations in (32) and (34) to within 0.18 per cent. These checks test the assumed measurement model.

From the bathtub directory, use the following command in the ICRAR environment. Set the output directory to a fresh location for a separate copy of the three plots.

~~~sh
/opt/miniconda3/envs/ICRAR/bin/python \
  assets/20261222_chemical_visibility/verify_visibility.py \
  --figures "$TMPDIR/mauve-chemical-visibility"
~~~
