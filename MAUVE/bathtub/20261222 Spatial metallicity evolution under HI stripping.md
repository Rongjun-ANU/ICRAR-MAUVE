# Spatial metallicity evolution under H I stripping

**MAUVE  ·  Direction 1**  |  Analytical working note  |  22 December 2026

Two discs can have nearly the same mean metallicity response to H I stripping and show opposite changes in their radial gradients, azimuthal scatter and local metallicity–SFR covariance. The difference can arise entirely from the initial metallicity distribution and the composition of the gas feeding star formation. Figure 1 shows a pair of such discs with identical gas histories.

## What we follow

At radius $r$ and azimuth $\varphi$ in the disc, let $\Sigma_Z$ be the surface density of metals in the star-forming reservoir. The gas-phase metallicity is the linear metal mass fraction

$$
Z_{\mathrm{gas}}(r,\varphi,t)
=\frac{\Sigma_Z(r,\varphi,t)}{\Sigma_{\mathrm{H_2}}(r,\varphi,t)}.
$$

We distinguish the time evolution of a disc from the effect of stripping at a given time. The latter compares each region with its own counterpart that experiences starvation alone. Both lose external accretion at the same local onset. A disc can flatten over time even when stripping makes its gradient steeper than the starvation prediction.

**Radial gradient.** We differentiate the azimuthal mean of $\log_{10}Z_{\mathrm{gas}}$ with respect to physical radius, in dex per kpc. Section 4 also gives the slope of a fitted profile.

**Azimuthal scatter.** We take the population standard deviation of $\log_{10}Z_{\mathrm{gas}}$ at fixed radius, in dex. We follow its variance first, so that the evolution remains well defined at zero scatter.

**Local covariance.** We measure the population covariance of $\log_{10}Z_{\mathrm{gas}}$ and the logarithm of the star formation rate surface density, $\log_{10}\Sigma_{\mathrm{SFR}}$, in dex squared. We follow a fixed set of regions. For the Paper I application we condition on stellar surface density. Figure 1 uses a single ring. We take all logarithms of surface densities in fixed units. Changing these units adds constants that cancel from gradients and centred moments.

## Starting assumptions and scope

The [one-region calculation](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md) combines [Paper I, §4, equations (16)–(24)](https://arxiv.org/html/2605.31412v1#S4) with the [Paper II gas histories of 20 October, §§2–3](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md). We apply those equations independently at each position. The initial gas and metal distributions can be arbitrarily correlated. No region has to start in gas or chemical equilibrium.

We follow fixed disc regions without radial transport, azimuthal exchange or migration between samples. The angles can label co-rotating regions on a ring. A prescribed stripping pattern is the history seen by each region. Gas moving through a fixed wind pattern would require a time-dependent rate along its orbit.

## 1. From one region to a disc

### Step 1. Give every region its own initial conditions

At each position choose $\Sigma_{\mathrm{HI}}(r,\varphi,0)\geq 0$, $\Sigma_{\mathrm{H_2}}(r,\varphi,0)>0$ and $Z_{\mathrm{gas}}(r,\varphi,0)>0$ independently. Positive molecular gas and metallicity are needed for the logarithms. Set

$$
\Sigma_Z(r,\varphi,0)
=\Sigma_{\mathrm{H_2}}(r,\varphi,0)Z_{\mathrm{gas}}(r,\varphi,0).
\tag{1}
$$

The conversion and depletion times are positive. The stellar return fraction satisfies $0\le R<1$. The stripping rate, feedback loading $\eta$, yield $y$ and supply metallicity $Z_\Phi$ are nonnegative. All can vary with position and are constant in time at each position. Every field below is evaluated at the same $(r,\varphi)$ until we explicitly average over positions.

### Step 2. Write the local continuity equations

The two removal rates defined in Paper II and the two local fluxes are

$$
\begin{aligned}
\gamma_{\mathrm{HI}}&=\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}},
&\gamma_{\mathrm{H_2}}&=\frac{1-R+\eta}{\tau_{\mathrm{dep}}},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(t)}{\tau_{\mathrm{conv}}},
&\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{2}
$$

Conversion feeds the molecular phase. Ram pressure directly removes H I. Star formation and feedback consume molecular gas. We assume prompt recycling and mixing, with feedback carrying the local composition. With $y$ per unit mass locked into stars, the three budgets are

$$
\begin{aligned}
\frac{\partial\Sigma_{\mathrm{HI}}(t)}{\partial t}
&=-\gamma_{\mathrm{HI}}\Sigma_{\mathrm{HI}}(t),\\
\frac{\partial\Sigma_{\mathrm{H_2}}(t)}{\partial t}
&=\Sigma_\Phi(t)-\gamma_{\mathrm{H_2}}\Sigma_{\mathrm{H_2}}(t),\\
\frac{\partial\Sigma_Z(t)}{\partial t}
&=Z_\Phi\Sigma_\Phi(t)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t)
-\gamma_{\mathrm{H_2}}\Sigma_Z(t).
\end{aligned}
\tag{3}
$$

### Step 3. Subtract the gas budget times the current metallicity

Using the product rule on $\Sigma_Z(t)=\Sigma_{\mathrm{H_2}}(t)Z_{\mathrm{gas}}(t)$ cancels both well-mixed removal terms. Dividing by the molecular column gives

$$
\boxed{\frac{\partial Z_{\mathrm{gas}}(t)}{\partial t}
=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}.}
\tag{4}
$$

Stripping acts on metallicity through the supply per unit molecular gas. The same supply can dilute one region and enrich another if their initial metallicities differ.

## 2. The exact spatial fields at any time

### Step 4. Integrate the atomic and molecular budgets

Solving the atomic equation first and multiplying the molecular equation by $e^{\gamma_{\mathrm{H_2}}t}$ gives

$$
\begin{aligned}
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
e^{-\gamma_{\mathrm{HI}}t},\\
\Sigma_{\mathrm{H_2}}(t)
&=\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
+\int_0^t\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}\,du.
\end{aligned}
\tag{5}
$$

Here $u$ is the entry time. The exponential accounts for molecular gas lost between entry and the observation at $t$.

### Step 5. Integrate the metal budget

Use the same integrating factor for the last equation in (3). Substitution of (5) gives

$$
\begin{aligned}
\Sigma_Z(t)={}&\Sigma_Z(0)e^{-\gamma_{\mathrm{H_2}}t}\\
&+\int_0^t e^{-\gamma_{\mathrm{H_2}}(t-u)}
\left[Z_\Phi\Sigma_\Phi(u)+
\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(u)\right]du .
\end{aligned}
$$

Gas present at onset contributes to metal production throughout $[0,t]$. Gas entering at $u$ contributes from $u$ to $t$. Reversing the two integrations over this interval gives

$$
\boxed{
\begin{aligned}
\Sigma_Z(t)={}&\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
\left[Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t\right]\\
&+\int_0^t\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}
\left[Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}(t-u)\right]du.
\end{aligned}}
\tag{6}
$$

Both contributions mix into one gas reservoir. Equations (5) and (6) stay regular at equal rates and zero supply. Equations (10), (11) and (13) of the one-region note evaluate the ratio in elementary functions.

### Step 6. Form the two logarithmic maps

$$
\begin{aligned}
\log_{10}Z_{\mathrm{gas}}(t)
&=\log_{10}\Sigma_Z(t)-\log_{10}\Sigma_{\mathrm{H_2}}(t),\\
\log_{10}\Sigma_{\mathrm{SFR}}(t)
&=\log_{10}\Sigma_{\mathrm{H_2}}(t)-\log_{10}\tau_{\mathrm{dep}}.
\end{aligned}
\tag{7}
$$

We use consistent mass, area and time units in (7). All spatial statistics below follow by substituting these maps. For arbitrary initial spatial fields a spatial integral or a sum over regions remains. No assumed distribution of initial conditions is required.

## 3. Propagate the radial metallicity gradient

### Step 7. Differentiate the local metallicity budget at fixed age

Take the radial derivative of equation (4) at fixed azimuth and elapsed time. The derivative of the dilution term contains one contribution from the metallicity contrast and another from the supply per unit gas.

$$
\begin{aligned}
\frac{\partial}{\partial t}\frac{\partial Z_{\mathrm{gas}}(t)}{\partial r}
={}&\frac{\partial}{\partial r}\left[\frac{y(1-R)}{\tau_{\mathrm{dep}}}\right]\\
&-\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}
\left[\frac{\partial Z_{\mathrm{gas}}(t)}{\partial r}
-\frac{\partial Z_\Phi}{\partial r}\right]\\
&-\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]
\frac{\partial}{\partial r}
\left[\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}\right].
\end{aligned}
\tag{8}
$$

Move the term proportional to the current gradient to the left. From the molecular budget,

$$
\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}
=\gamma_{\mathrm{H_2}}
+\frac{\partial\ln\Sigma_{\mathrm{H_2}}(t)}{\partial t}.
$$

The integrating factor is therefore $e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)$. It is applied separately at each radius after taking the radial derivative.

### Step 8. Integrate and retain the initial gradient

Multiply equation (8) after rearrangement by the integrating factor, integrate from $0$ to $t$, then divide by its current value.

$$
\begin{aligned}
\frac{\partial Z_{\mathrm{gas}}(t)}{\partial r}
={}&
\frac{\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}
{\Sigma_{\mathrm{H_2}}(t)}
\frac{\partial Z_{\mathrm{gas}}(0)}{\partial r}\\
&+\int_0^t
\frac{\Sigma_{\mathrm{H_2}}(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}}
{\Sigma_{\mathrm{H_2}}(t)}
\Bigg\{
\frac{\partial}{\partial r}\left[\frac{y(1-R)}{\tau_{\mathrm{dep}}}\right]\\
&\qquad+\frac{\Sigma_\Phi(u)}{\Sigma_{\mathrm{H_2}}(u)}
\frac{\partial Z_\Phi}{\partial r}\\
&\qquad-\left[Z_{\mathrm{gas}}(u)-Z_\Phi\right]
\frac{\partial}{\partial r}\left[
\frac{\Sigma_\Phi(u)}{\Sigma_{\mathrm{H_2}}(u)}
\right]\Bigg\}du .
\end{aligned}
\tag{9}
$$

The initial **linear** gradient survives in proportion to the fraction of today's molecular gas retained from onset. The other terms generate a gradient through spatial variations in production per unit gas, supply metallicity and fractional replenishment. Even a spatially uniform stripping rate can change the gradient when these other quantities vary.

## 4. Convert to a gradient in dex per kpc

### Step 9. Average the logarithm over the ring

Define the ring mean for full, equally weighted azimuthal coverage,

$$
\left\langle\log_{10}Z_{\mathrm{gas}}\right\rangle_\varphi(r,t)
=\frac{1}{2\pi}\int_0^{2\pi}\log_{10}Z_{\mathrm{gas}}(r,\varphi,t)\,d\varphi .
$$

Differentiate under the integral at fixed time. The ring mean of the log differs in general from the log of the ring mean.

$$
\boxed{
\begin{aligned}
&\frac{\partial}{\partial r}\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi\\
&=\frac{1}{\ln 10}
\left\langle\frac{1}{Z_{\mathrm{gas}}(t)}
\frac{\partial Z_{\mathrm{gas}}(t)}{\partial r}\right\rangle_\varphi\\
&=\frac{1}{\ln 10}\left\langle
\frac{1}{\Sigma_Z(t)}\frac{\partial\Sigma_Z(t)}{\partial r}
-\frac{1}{\Sigma_{\mathrm{H_2}}(t)}
\frac{\partial\Sigma_{\mathrm{H_2}}(t)}{\partial r}
\right\rangle_\varphi .
\end{aligned}}
\tag{10}
$$

Substitute (9) in the second line or differentiate (5) and (6) in the last. The gradient increases when outer regions gain more dex per unit time. Dividing (4) by $Z_{\mathrm{gas}}\ln 10$ gives

$$
\begin{aligned}
&\frac{\partial}{\partial t}\frac{\partial}{\partial r}
\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi\\
&=\frac{1}{\ln 10}\frac{\partial}{\partial r}
\left\langle
\frac{y(1-R)}{\tau_{\mathrm{dep}} Z_{\mathrm{gas}}(t)}
-\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(t)}\right]
\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}
\right\rangle_\varphi .
\end{aligned}
$$

### Step 10. Allow the onset time to vary across the disc

At a common observation time $T$, the local exposure time is $t=T-t_{\mathrm{onset}}(r,\varphi)$. Applying the chain rule gives

$$
\left.\frac{\partial Z_{\mathrm{gas}}}{\partial r}\right|_T
=\left.\frac{\partial Z_{\mathrm{gas}}}{\partial r}\right|_t
-\frac{\partial Z_{\mathrm{gas}}}{\partial t}
\frac{\partial t_{\mathrm{onset}}}{\partial r}.
\tag{11}
$$

Use this derivative in (10). For example, if outer radii began earlier and are enriching, the exposure term adds a positive slope. During dilution it adds a negative slope. Each region must already have reached its onset or have a separately specified earlier history. A spatially variable age also enters the scatter and covariance through equations (5)–(7).

### Step 11. Distinguish a local derivative from a fitted slope

A weighted least-squares fit with an intercept over a fixed radial range has slope

$$
\frac{\operatorname{Cov}_{\mathrm{fit}}\left(r,\log_{10}Z_{\mathrm{gas}}(t)\right)}
{\operatorname{Var}_{\mathrm{fit}}(r)} .
\tag{12}
$$

Use the actual weights and radial sampling of the fit. A changing detection radius can change this slope even if individual regions retain their metallicities.

## 5. Derive the evolution of azimuthal scatter

### Step 12. Subtract the instantaneous ring mean

The variance in dex squared is the mean squared deviation from the current mean,

$$
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}(r,t)
&=\left\langle
\left[\log_{10}Z_{\mathrm{gas}}(t)
-\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi\right]^2
\right\rangle_\varphi\\
&=\left\langle(\log_{10}Z_{\mathrm{gas}}(t))^2\right\rangle_\varphi
-\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi^2 .
\end{aligned}
\tag{13}
$$

Insert (7) to obtain the exact variance at any time directly from the two column maps.

$$
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}
={}&\operatorname{Var}_\varphi(\log_{10}\Sigma_Z)
+\operatorname{Var}_\varphi(\log_{10}\Sigma_{\mathrm{H_2}})\\
&-2\operatorname{Cov}_\varphi
(\log_{10}\Sigma_Z,\log_{10}\Sigma_{\mathrm{H_2}}).
\end{aligned}
\tag{14}
$$

Strong azimuthal variations in both columns can leave little scatter in metallicity when those columns vary together in proportion.

### Step 13. Differentiate the variance

The mean of a centred residual is zero. Thus the contribution from the derivative of the ring mean cancels on differentiating the square in (13).

$$
\frac{\partial\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}}{\partial t}
=2\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t}
\right).
\tag{15}
$$

Divide (4) by $Z_{\mathrm{gas}}\ln 10$ and substitute. Every term inside the covariance is measured at the same radius and time.

$$
\boxed{
\begin{aligned}
&\frac{\partial\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}}{\partial t}\\
&=\frac{2}{\ln 10}\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}}\right)\\
&\quad-\frac{2}{\ln 10}\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}}\right]
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right).
\end{aligned}}
\tag{16}
$$

Scatter grows when the more metal-rich sectors gain more dex per unit time. It falls when the less metal-rich sectors catch up. For spatially uniform production per unit gas, the first term is nonpositive because the same absolute enrichment gives a larger fractional increase at lower metallicity. The second term can have either sign.

For positive scatter, differentiating its square gives

$$
\frac{\partial\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}}{\partial t}
=\frac{1}{2\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}}
\frac{\partial\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}}{\partial t}.
$$

At zero scatter take the square root of (13) at each later time. Section 10 gives the first nonzero term for an initially uniform ring.

## 6. Derive the local metallicity–SFR covariance

### Step 14. Specify which regions are compared

At fixed $\Sigma_\star$, average over the same regions with fixed nonnegative weights normalised to one. The covariance of residuals formed by subtracting the bin means is

$$
\begin{aligned}
&\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\left\langle\log_{10}Z_{\mathrm{gas}}\log_{10}\Sigma_{\mathrm{SFR}}\right\rangle_{\Sigma_\star}\\
&\quad-\left\langle\log_{10}Z_{\mathrm{gas}}\right\rangle_{\Sigma_\star}
\left\langle\log_{10}\Sigma_{\mathrm{SFR}}\right\rangle_{\Sigma_\star}.
\end{aligned}
\tag{17}
$$

This is a same-position covariance in dex squared. Paper I also studies ranks and spatially lagged neighbours. Neither statistic is specified by a covariance alone. The same derivation applies to a ring by averaging over $\varphi$ instead. A stellar-density bin may span several radii.

### Step 15. Differentiate both factors

The product rule on (17) gives one term from the metallicity response and another from the SFR response.

$$
\begin{aligned}
&\frac{\partial}{\partial t}\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\operatorname{Cov}_{\Sigma_\star}\left(
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t},\log_{10}\Sigma_{\mathrm{SFR}}\right)
+\operatorname{Cov}_{\Sigma_\star}\left(
\log_{10}Z_{\mathrm{gas}},\frac{\partial\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t}\right).
\end{aligned}
$$

Time-independent $\tau_{\mathrm{dep}}$ makes the fractional SFR derivative equal to the fractional molecular gas derivative. Substituting (3) and (4) gives

$$
\boxed{
\begin{aligned}
&\frac{\partial}{\partial t}\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\frac{1}{\ln 10}\operatorname{Cov}_{\Sigma_\star}\left(
\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}}
-\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}}\right]
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}},
\log_{10}\Sigma_{\mathrm{SFR}}\right)\\
&\quad+\frac{1}{\ln 10}\operatorname{Cov}_{\Sigma_\star}\left(
\log_{10}Z_{\mathrm{gas}},
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\right).
\end{aligned}}
\tag{18}
$$

The first term is positive if the regions forming stars most rapidly are gaining metallicity faster in dex. The second is positive if the more metal-rich regions retain their SFR better. The two effects can compete. Equations (5)–(7) and (17) evaluate the full time dependence directly, including the initial covariance.

## 7. Separate stripping from ordinary evolution

### Step 16. Compare each location with its own starvation history

For each position repeat (5) and (6) with $\gamma_{\mathrm{strip}}=0$, preserving all initial values, other local coefficients, exposure times and weights. In this comparison the atomic reservoir still loses gas through conversion. Define the two physical offsets in dex,

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}(t)
&=\log_{10}\frac{Z_{\mathrm{gas,stripped}}(t)}{Z_{\mathrm{gas,starved}}(t)},\\
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}(t)
&=\log_{10}\frac{\Sigma_{\mathrm{SFR,stripped}}(t)}
{\Sigma_{\mathrm{SFR,starved}}(t)}.
\end{aligned}
\tag{19}
$$

For a statistic, $\Delta_{\mathrm{strip}}$ means its value in the stripped disc minus its value in the starved disc at the same time. Add the offsets to the reference maps and expand the products. Linearity of the mean and differentiation gives the gradient difference,

$$
\Delta_{\mathrm{strip}}\frac{\partial\langle\log_{10} Z_{\mathrm{gas}}\rangle_\varphi}{\partial r}
=\frac{\partial}{\partial r}\left\langle\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}\right\rangle_\varphi .
\tag{20}
$$

### Step 17. Keep the cross terms in the variance and covariance

The square in (13) gives two additional terms,

$$
\begin{aligned}
\Delta_{\mathrm{strip}}\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}
={}&2\operatorname{Cov}_\varphi\left(\log_{10}Z_{\mathrm{gas,starved}},
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}\right)\\
&+\operatorname{Var}_\varphi\left(\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}\right).
\end{aligned}
\tag{21}
$$

If the largest enhancements occur where the starved disc is relatively metal-poor at that time, the covariance can be negative enough to reduce the scatter. The product in (17) gives three terms,

$$
\begin{aligned}
&\Delta_{\mathrm{strip}}\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\operatorname{Cov}_{\Sigma_\star}
(\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR,starved}})\\
&\quad+\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas,starved}},\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}})\\
&\quad+\operatorname{Cov}_{\Sigma_\star}
(\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}},\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}).
\end{aligned}
\tag{22}
$$

The covariance of the two environmental offsets is only the last term. The other two terms describe where the response occurs relative to the pre-existing structure of the reference disc. They can determine the sign of the change.

## 8. The first chemical effect of H I stripping

### Step 18. Identify the first derivative that differs between histories

For the early-time expansions let the onset be simultaneous. The matched molecular gas, SFR and metallicity derivatives agree initially, even when all are nonzero. The supply itself agrees initially, while its derivative changes immediately.

$$
\left.\frac{\partial}{\partial t}
\left[\Sigma_{\Phi,\mathrm{stripped}}-\Sigma_{\Phi,\mathrm{starved}}\right]\right|_{t=0}
=-\gamma_{\mathrm{strip}}\Sigma_\Phi(0).
$$

In the derivative of the supply per unit gas the terms from differentiating the molecular columns cancel initially. Hence

$$
\left.\frac{\partial}{\partial t}
\left[\frac{\Sigma_{\Phi,\mathrm{stripped}}}{\Sigma_{\mathrm{H_2,stripped}}}
-\frac{\Sigma_{\Phi,\mathrm{starved}}}{\Sigma_{\mathrm{H_2,starved}}}\right]\right|_{t=0}
=-\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)} .
\tag{23}
$$

### Step 19. Expand each logarithmic offset at onset

In (18) the fractional supply enters the SFR derivative directly. Its coefficient in the metallicity derivative is the negative fractional metallicity contrast. Using (23) and the Taylor factor $\frac{t^2}{2}$ gives

$$
\boxed{
\begin{aligned}
\Delta_{\mathrm{strip}}\log_{10}\Sigma_{\mathrm{SFR}}(t)
&=-\frac{t^2}{2\ln 10}\gamma_{\mathrm{strip}}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}+O(t^3),\\
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}(t)
&=\frac{t^2}{2\ln 10}\gamma_{\mathrm{strip}}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]+O(t^3).
\end{aligned}}
\tag{24}
$$

Both offsets can start at second order while the regions themselves evolve at first order. If the supply is richer than the initial gas, suppressing the supply initially lowers the metallicity relative to starvation.

### When the supply and molecular gas have equal initial metallicity

At $Z_{\mathrm{gas}}(0)=Z_\Phi>0$ the contrast initially vanishes. The initial linear enrichment rate is $\frac{y(1-R)}{\tau_{\mathrm{dep}}}$. Differentiating the product in (4) twice gives two equal cross terms from this slope and (23). Multiplication by $\frac{t^3}{6}$ and conversion to dex give

$$
\Delta_{\mathrm{strip}}\log_{10}Z_{\mathrm{gas}}(t)
=\frac{t^3}{3\ln 10}\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}(0)}
\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}+O(t^4).
\tag{25}
$$

Star formation first builds a contrast with the supply. Suppressing dilution then changes the metallicity.

## 9. Early changes in a structured disc

### Step 20. Differentiate the radial pattern of the offset

Substitute (24) into (20). For smooth radial inputs, on a radial interval with positive gas and metallicity,

$$
\boxed{
\begin{aligned}
&\Delta_{\mathrm{strip}}\frac{\partial\langle\log_{10} Z_{\mathrm{gas}}(t)\rangle_\varphi}{\partial r}\\
&=\frac{t^2}{2\ln 10}\frac{\partial}{\partial r}
\left\langle
\gamma_{\mathrm{strip}}\frac{\Sigma_{\mathrm{HI}}(0)}
{\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\right\rangle_\varphi+O(t^3).
\end{aligned}}
\tag{26}
$$

An outward increase of the averaged product makes a negative reference gradient less negative, until a possible crossing of zero. A decrease makes it steeper. Stronger stripping at larger radii need not flatten the gradient. A smaller supply per unit molecular gas or a smaller metallicity contrast in the outer disc can reverse the sign.

### Step 21. Expand the two centred statistics

In (21) the variance of the offset is of order $t^4$. In the cross term we may use the initial metallicity because the reference evolves by at most order $t$ over this short interval.

$$
\begin{aligned}
&\Delta_{\mathrm{strip}}\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}(t)\\
&=\frac{t^2}{\ln 10}\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}}(0),
\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]\right)+O(t^3).
\end{aligned}
\tag{27}
$$

For nonzero initial scatter the leading change in standard deviation is this variance change divided by twice the initial standard deviation. In (22) the final term is of order $t^4$, giving

$$
\begin{aligned}
&\Delta_{\mathrm{strip}}\operatorname{Cov}_{\Sigma_\star}
(\log_{10}Z_{\mathrm{gas}}(t),\log_{10}\Sigma_{\mathrm{SFR}}(t))\\
&=\frac{t^2}{2\ln 10}\Bigg[
\operatorname{Cov}_{\Sigma_\star}\left(
\log_{10}\Sigma_{\mathrm{SFR}}(0),
\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]\right)\\
&\qquad-\operatorname{Cov}_{\Sigma_\star}\left(
\log_{10}Z_{\mathrm{gas}}(0),
\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\right)
\Bigg]+O(t^3).
\end{aligned}
\tag{28}
$$

For example, a stronger SFR suppression in metal-poor regions can drive the covariance upward. This term can survive even if the supply and molecular metallicities initially match in each region. A vanishing second-order coefficient alone does not fix the next nonzero order.

## 10. What can stripping alone generate in one ring?

### Step 22. Remove all initial azimuthal structure

Now fix radius and elapsed time. Make all local inputs identical around the ring except for $\gamma_{\mathrm{strip}}(\varphi)$. The common initial state can have arbitrary gas and metallicity derivatives. The starvation maps in (19) are uniform. Subtracting their ring means therefore leaves only the centred stripping offsets.

For example, centring the metallicity in (24) gives

$$
\begin{aligned}
&\log_{10}Z_{\mathrm{gas}}(t)-\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi\\
&=\frac{t^2}{2\ln 10}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\left[\gamma_{\mathrm{strip}}-\left\langle\gamma_{\mathrm{strip}}\right\rangle_\varphi\right]
+O(t^3).
\end{aligned}
$$

Taking the root mean square and using the SFR residual from the first line of (24) gives

$$
\boxed{
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}(t)
={}&\frac{t^2}{2\ln 10}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\left|1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right|\\
&\quad\times\sqrt{\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})}
+O(t^3),
\end{aligned}}
\tag{29}
$$

$$
\boxed{
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}}(t),\log_{10}\Sigma_{\mathrm{SFR}}(t))\\
&=-\frac{t^4}{4(\ln 10)^2}
\left[\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\right]^2
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})+O(t^5).
\end{aligned}}
\tag{30}
$$

For positive initial contrast the scatter starts at second order and the covariance is negative at fourth order. The variance of the stripping rate sets their amplitudes. The mean rate alone cannot generate azimuthal structure in a uniform ring.

### If both gas phases start at the same positive metallicity

Centre equation (25) instead. The scatter now starts at order $t^3$. Multiplying by the centred SFR offset gives

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}}(t),\log_{10}\Sigma_{\mathrm{SFR}}(t))\\
&=-\frac{t^5}{6(\ln 10)^2}
\frac{y(1-R)}{\tau_{\mathrm{dep}} Z_{\mathrm{gas}}(0)}
\left[\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\right]^2
\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})+O(t^6).
\end{aligned}
\tag{31}
$$

These orders apply to a ring in which the stripping rate is the only azimuthally varying input.

## 11. A strict covariance bound at every positive time

### Step 23. Order a pair of otherwise identical regions

Assume positive gas columns at onset, positive yield and $Z_{\mathrm{gas}}(0)\geq Z_\Phi\geq 0$, with $Z_{\mathrm{gas}}(0)>0$. Let the first region have a larger stripping rate than the second. Equation (5) gives a lower molecular column and SFR in the first. Equation (6) has smaller positive supply contributions there, so its metal column is lower too.

To order their metallicities, divide (5) by the current supply and integrate over residence time $u$.

$$
\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_\Phi(t)}
=\frac{\Sigma_{\mathrm{H_2}}(0)}{\Sigma_\Phi(0)}
e^{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}
+\int_0^t e^{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du.
\tag{32}
$$

Both terms increase with the stripping rate. The first region therefore has less supply per unit molecular gas. Subtracting the two equations (4) gives

$$
\begin{aligned}
&\frac{\partial}{\partial t}\left[Z_{\mathrm{gas,first}}-Z_{\mathrm{gas,second}}\right]
+\frac{\Sigma_{\Phi,\mathrm{first}}}{\Sigma_{\mathrm{H_2,first}}}
\left[Z_{\mathrm{gas,first}}-Z_{\mathrm{gas,second}}\right]\\
&=\left[Z_{\mathrm{gas,second}}-Z_\Phi\right]
\left[\frac{\Sigma_{\Phi,\mathrm{second}}}{\Sigma_{\mathrm{H_2,second}}}
-\frac{\Sigma_{\Phi,\mathrm{first}}}{\Sigma_{\mathrm{H_2,first}}}\right]>0 .
\end{aligned}
$$

The first bracket on the right is positive at $t>0$ by (5)–(6). The difference starts at zero, so an integrating factor makes it strictly positive thereafter. The lower metal column and common depletion time also imply

$$
0<\log_{10}\frac{Z_{\mathrm{gas,first}}}{Z_{\mathrm{gas,second}}}
<-\log_{10}\frac{\Sigma_{\mathrm{SFR,first}}}{\Sigma_{\mathrm{SFR,second}}}.
\tag{33}
$$

### Step 24. Average over all pairs

For two independent draws from the same spatial weights, half the mean product of the two log differences is their covariance. Expanding the product gives two same-location means and two products of separate means. Half the mean square of either difference is its variance.

The differences in (33) have opposite signs. The magnitude of their product lies between their squared magnitudes. With nonconstant stripping over the weighted sample, averaging gives

$$
\boxed{
\begin{aligned}
-\operatorname{Var}_\varphi(\log_{10}\Sigma_{\mathrm{SFR}})
&<\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&<-\operatorname{Var}_\varphi(\log_{10}Z_{\mathrm{gas}})<0.
\end{aligned}}
\tag{34}
$$

The two maps have reversed ranks in this ideal case, even when their covariance is tiny. A positive covariance rules out this single source of variations under the stated conditions.

## 12. Can the scatter disappear again?

### Step 25. Consider faster atomic removal in every sector

Keep the assumptions of Section 11. Suppose $\gamma_{\mathrm{HI}}>\gamma_{\mathrm{H_2}}$ everywhere by a positive margin. The supply integral after multiplication by $e^{\gamma_{\mathrm{H_2}}t}$ converges. Equation (5) gives

$$
\lim_{t\to\infty} e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
=\Sigma_{\mathrm{H_2}}(0)+\frac{\Sigma_\Phi(0)}
{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}.
\tag{35}
$$

Subtract the enrichment over the full interval from (6) divided by (5). The initial gas has received this full enrichment. The supply is missing the enrichment it would have received before its entry time $u$. The residual integral is

$$
\int_0^\infty u\,e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du
=\frac{1}{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})^2}.
$$

Consequently,

$$
\begin{aligned}
&\lim_{t\to\infty}\left[Z_{\mathrm{gas}}(t)-\frac{y(1-R)}{\tau_{\mathrm{dep}}}t\right]\\
&=Z_\Phi+
\frac{\displaystyle
\Sigma_{\mathrm{H_2}}(0)[Z_{\mathrm{gas}}(0)-Z_\Phi]
-\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\frac{\Sigma_\Phi(0)}{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})^2}}
{\displaystyle
\Sigma_{\mathrm{H_2}}(0)+\frac{\Sigma_\Phi(0)}{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}}.
\end{aligned}
\tag{36}
$$

The offset increases with stripping. In the fraction, the initial excess is divided by a smaller column as stripping strengthens, while the magnitude of the negative contribution decreases. Thus **linear metallicity differences survive**.

### Step 26. Convert those differences to dex

The common linear enrichment term grows with time. Expanding the log of the ratio of two metallicities about unity gives

$$
\log_{10}\frac{Z_{\mathrm{gas,first}}(t)}{Z_{\mathrm{gas,second}}(t)}
=\frac{\tau_{\mathrm{dep}}\,[Z_{\mathrm{gas,first}}(t)-Z_{\mathrm{gas,second}}(t)]}
{y(1-R)t\ln 10}+O(t^{-2}).
\tag{37}
$$

The log SFR difference tends to the log ratio of the finite columns in (35). Hence the log metallicity scatter and the magnitude of the log covariance both decay as $\frac{1}{t}$. Both start at zero, become positive in magnitude and return towards zero. Each must attain a maximum at a finite time, possibly at different times.

These are formal asymptotes of a vanishing molecular reservoir. The predicted maxima need not remain observable. The argument also requires a common enrichment rate and depletion law around the ring.

## 13. Initial gas structure can change the covariance

### Step 27. Vary the initial H I column at a fixed stripping rate

This is the geometry of Paper II, §3.5. Fix the initial molecular gas and both metallicities, with common coefficients and exposure. The gas supplied after onset has the same mean enrichment time in every region because its amplitude cancels from the ratio

$$
Z_{\mathrm{gas,supplied}}(t)
=Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\frac{\displaystyle\int_0^t (t-u)e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du}
{\displaystyle\int_0^t e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du}.
\tag{38}
$$

This quantity describes a contribution to the mixed metal budget. For $t>0$ and $Z_{\mathrm{gas}}(0)\geq Z_\Phi$ it is lower than $Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t$ for positive yield. Subtract the retained molecular column in (5) to isolate the supplied column, multiply it by (38) and add the retained metal contribution.

$$
\begin{aligned}
\Sigma_Z(t)={}&Z_{\mathrm{gas,supplied}}(t)\Sigma_{\mathrm{H_2}}(t)\\
&+\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
\left[Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t
-Z_{\mathrm{gas,supplied}}(t)\right].
\end{aligned}
\tag{39}
$$

For $t>0$, positive yield and $Z_{\mathrm{gas}}(0)\geq Z_\Phi$, the second line is a common positive intercept. The metal column is a straight-line function of the molecular column, with positive slope. Dividing by the molecular column shows that higher initial H I gives higher SFR and lower metallicity. This ordering of all three quantities again gives (34) when the initial H I column varies.

The timing differs. From (4) and the molecular budget, a varying initial atomic column changes the first derivatives immediately. For positive initial contrast the log covariance starts as

$$
\begin{aligned}
&\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}}(t),\log_{10}\Sigma_{\mathrm{SFR}}(t))\\
&=-\frac{t^2}{(\ln 10)^2}
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\operatorname{Var}_\varphi\left(\frac{\Sigma_{\mathrm{HI}}(0)}
{\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)}\right)+O(t^3).
\end{aligned}
\tag{40}
$$

### Step 28. Vary only the initial molecular column

For common positive supply, the supplied molecular column is now identical. Increasing $\Sigma_{\mathrm{H_2}}(0)$ raises the SFR and the fraction of the gas contributed by the more enriched retained component. The metallicity increases with SFR, giving **positive covariance**. A difference in gas supply and a difference in retained molecular mass can therefore produce opposite signs at the same age and stripping rate.

## 14. A second test using the metal surface density

### Step 29. Vary only the stripping rate

Consider the same-time curve of $\Sigma_Z$ against $\Sigma_{\mathrm{H_2}}$ traced by changing $\gamma_{\mathrm{strip}}$ alone. Each derivative of $\Sigma_\Phi(u)$ with respect to this rate introduces a factor $-u$. Equations (5)–(6) give

$$
\begin{aligned}
\frac{\partial\Sigma_{\mathrm{H_2}}(t)}{\partial\gamma_{\mathrm{strip}}}
&=-\int_0^t u\,\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}\,du<0,\\
\frac{\partial\Sigma_Z(t)}{\partial\gamma_{\mathrm{strip}}}
&=-\int_0^t u\,\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}
\left[Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}(t-u)\right]du .
\end{aligned}
$$

Divide the derivative of the metal column by that of the molecular column. Define the mean entry time using the positive weights in the first integral,

$$
\left\langle u\right\rangle_{\mathrm{response}}
=\frac{\displaystyle\int_0^t u^2 e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du}
{\displaystyle\int_0^t u e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du}.
$$

The slope along the spatial curve is

$$
\frac{d\Sigma_Z}{d\Sigma_{\mathrm{H_2}}}
=Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[t-\left\langle u\right\rangle_{\mathrm{response}}\right]>0.
\tag{41}
$$

### Step 30. Determine the curvature

Differentiating the numerator and denominator of the weighted mean separately introduces one additional factor of $-u$ in each integral. The quotient rule then gives

$$
\frac{\partial\left\langle u\right\rangle_{\mathrm{response}}}
{\partial\gamma_{\mathrm{strip}}}
=-\left\langle u^2\right\rangle_{\mathrm{response}}
+\left\langle u\right\rangle_{\mathrm{response}}^2
=-\operatorname{Var}_{\mathrm{response}}(u).
$$

Differentiate (41) and divide by the molecular column derivative.

$$
\boxed{
\frac{d^2\Sigma_Z}{d\Sigma_{\mathrm{H_2}}^2}
=\frac{\displaystyle\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\operatorname{Var}_{\mathrm{response}}(u)}
{\displaystyle\frac{\partial\Sigma_{\mathrm{H_2}}}{\partial\gamma_{\mathrm{strip}}}}
<0.}
\tag{42}
$$

At positive time, yield and supply, varying the stripping rate gives a **strictly concave** relation. Varying only the initial H I amplitude gives the straight line in (39). Both can have the same covariance sign. The difference in shape comes from changing the distribution of entry times.

## 15. Construct two discs with identical gas histories

### Specify the common gas and stripping profiles

These examples test the signs at a fixed radius. They are synthetic constant-coefficient histories. Take $1\leq r\leq 7$ kpc, measure $r$ numerically in kpc in the expressions below, and measure time in Gyr. Adopt $R=0.4$, $\eta=0.4$, $y=0.010$ per unit mass locked, $\tau_{\mathrm{conv}}=2$ Gyr and $\tau_{\mathrm{dep}}=2$ Gyr. Set

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(r,\varphi,0)
&=10\exp\left[-\frac{r-4}{3}\right]\,M_\odot\,\mathrm{pc}^{-2},\\
\Sigma_{\mathrm{HI}}(r,\varphi,0)
&=1.6\,\Sigma_{\mathrm{H_2}}(r,\varphi,0),\\
\gamma_{\mathrm{strip}}(r,\varphi)
&=\left[1.4+0.18(r-4)+0.60\cos\varphi\right]\,\mathrm{Gyr}^{-1}.
\end{aligned}
\tag{43}
$$

The SFR histories are identical at corresponding positions in both discs. The initial supply per unit molecular gas is $0.8\,\mathrm{Gyr}^{-1}$ and the molecular removal rate is $0.5\,\mathrm{Gyr}^{-1}$. Thus the initial fractional SFR derivative is $+0.3\,\mathrm{Gyr}^{-1}$ everywhere.

### Change only the chemical initial conditions and supply composition

**Disc A.** Every ring starts chemically uniform in azimuth. The initial metallicity and the supply metallicity decline in proportion with radius.

$$
\begin{aligned}
Z_{\mathrm{gas,A}}(r,\varphi,0)&=0.014\,10^{-0.040(r-4)},\\
Z_{\Phi,\mathrm{A}}(r,\varphi)&=0.50\, Z_{\mathrm{gas,A}}(r,\varphi,0).
\end{aligned}
\tag{44}
$$

**Disc B.** The most strongly stripped side starts less metal-rich. The fractional contrast with the supply decreases outwards.

$$
\begin{aligned}
Z_{\mathrm{gas,B}}(r,\varphi,0)
&=0.014\,10^{-0.040(r-4)-0.060\cos\varphi},\\
Z_{\Phi,\mathrm{B}}(r,\varphi)
&=\left[0.50+0.12(r-4)\right]Z_{\mathrm{gas,B}}(r,\varphi,0).
\end{aligned}
\tag{45}
$$

Both initial mean log gradients are $-0.040$ dex per kpc. At $4$ kpc the initial metallicity derivative in A is $0.003-0.014\times0.5\times0.8=-0.0026$ per Gyr. In B it is negative at every azimuth there. Both start with growing SFR and falling metallicity.

At $4$ kpc the derivative of the product in (26) is proportional to $0.18\times0.50$ in A and $0.18\times0.50-1.4\times0.12$ in B. The latter is negative. The sign difference follows before evaluating the full histories.

## 16. Nearly identical means, opposite spatial responses

![Differences between stripping and starvation in two illustrative discs.](assets/20261222_spatial_metallicity/spatial_response.png)

**Figure 1.** Stripping minus starvation alone at $r=4$ kpc. Each curve compares a disc with its own matched reference. Dots mark 1 Gyr. The upper left curves overlap to plotting precision. The lower left panel is a difference of standard deviations. The covariance here is measured within the same ring.

At 1 Gyr the mean log metallicity offsets are $+0.04053$ dex in A and $+0.04058$ dex in B. The spatial differences are

$$
\begin{array}{lrr}
\text{Stripped minus starved} & \text{Disc A} & \text{Disc B}\\
\hline
\text{Gradient (dex per kpc)} & +0.00422 & -0.00497\\
\text{Scatter (dex)} & +0.00937 & -0.00958\\
\text{Covariance (dex squared)} & -0.000204 & +0.000549
\end{array}
$$

In B, the starved gradient at 1 Gyr is $-0.00841$ dex per kpc and the stripped gradient is $-0.01338$ dex per kpc. Both are flatter than at onset. Relative to starvation, stripping has made the gradient steeper.

In A the initially uniform ring develops a metallicity pattern. In B weaker dilution on the strongly stripped side partly erases the initial contrast. The most suppressed sectors remain relatively metal-poor at 1 Gyr, so both SFR and metallicity are higher on the opposite side. The reference SFR in each ring is uniform, making both reference covariances zero.

## 17. Separate the two sources of H I asymmetry

![Columns with varied stripping rate and varied initial atomic gas at matched final molecular surface densities.](assets/20261222_spatial_metallicity/metal_columns.png)

**Figure 2.** The same molecular columns at $t=2$ Gyr can result from different gas histories. In green we fix the initial H I column at $16\,M_\odot\,\mathrm{pc}^{-2}$ and vary the stripping rate from 0 to $3.2\,\mathrm{Gyr}^{-1}$. In orange we fix the stripping rate at $1.4\,\mathrm{Gyr}^{-1}$ and adjust the initial H I column to match each green molecular column. Other inputs are those of disc A at 4 kpc.

### How to match the molecular columns

Subtract the retained gas from the desired final column in (5) and divide by the surviving fraction integrated over all entry times. For any chosen common stripping rate the required initial atomic column is

$$
\Sigma_{\mathrm{HI}}(0)=\tau_{\mathrm{conv}}
\frac{\Sigma_{\mathrm{H_2}}(t)-\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}
{\displaystyle\int_0^t e^{-\gamma_{\mathrm{HI}}u}
e^{-\gamma_{\mathrm{H_2}}(t-u)}\,du}.
\tag{46}
$$

The left panel shows why a negative correlation alone cannot separate these mechanisms. With common depletion time the same molecular columns also give the same SFRs. In the right panel the rate variation gives a concave relation and initial H I variation gives a straight line.

### A consequence for integrated metallicity

For the rate variation alone, choose a single uniform rate that reproduces the mean molecular column. Such a rate exists because the column decreases continuously with stripping. By strict concavity the mean metal column of the variable-rate ring lies below the metal column at that uniform rate. Dividing by the common mean molecular column gives a **lower gas-mass-weighted metallicity** for the variable-rate ring. For initial H I variations alone, the straight-line relation gives equality.

This comparison uses the ratio of mean columns. Figure 1 uses the mean logarithmic metallicity. A curvature measurement would require independent gas constraints, common-age controls and treatment of measurement errors shared by both axes.

## 18. Linear quantities and changing spatial coverage

### If the covariance is defined in linear units

For a fixed sample the preceding product rules also apply before taking logarithms. Using (4), the azimuthal variance of the linear metal fraction obeys

$$
\begin{aligned}
\frac{\partial}{\partial t}\operatorname{Var}_\varphi(Z_{\mathrm{gas}})
=2\operatorname{Cov}_\varphi\left(
Z_{\mathrm{gas}},\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-[Z_{\mathrm{gas}}-Z_\Phi]\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
\right).
\end{aligned}
\tag{47}
$$

For a spatially constant enrichment rate, adding the same amount to every linear metallicity leaves its linear variance unchanged. That same increment can reduce the scatter in dex.

The SFR derivative follows by dividing the molecular equation in (3) by the local depletion time. The linear covariance therefore obeys

$$
\begin{aligned}
&\frac{\partial}{\partial t}\operatorname{Cov}_{\Sigma_\star}
(Z_{\mathrm{gas}},\Sigma_{\mathrm{SFR}})\\
&=\operatorname{Cov}_{\Sigma_\star}\left(
\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-[Z_{\mathrm{gas}}-Z_\Phi]\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}},
\Sigma_{\mathrm{SFR}}\right)\\
&\quad+\operatorname{Cov}_{\Sigma_\star}\left(
Z_{\mathrm{gas}},
\frac{\Sigma_\Phi}{\tau_{\mathrm{dep}}}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{SFR}}\right).
\end{aligned}
\tag{48}
$$

### What changes if the sample changes?

Let $w_i(t)$ be the normalised nonnegative weight of region $i$, with $\sum_i w_i(t)=1$. Differentiating the weighted mean gives an additional term,

$$
\begin{aligned}
\frac{d}{dt}\sum_i w_i(t)\log_{10}Z_{\mathrm{gas},i}(t)
={}&\sum_i w_i(t)\frac{d\log_{10}Z_{\mathrm{gas},i}(t)}{dt}\\
&+\sum_i\frac{dw_i(t)}{dt}
\left[\log_{10}Z_{\mathrm{gas},i}(t)
-\left\langle\log_{10}Z_{\mathrm{gas}}\right\rangle_w\right].
\end{aligned}
\tag{49}
$$

For the variance, add the weight derivatives times the squared centred metallicity. For the covariance, add the weight derivatives times the product of the two centred fields. A radial change of angular weights adds the analogous term to (10).

For a discrete change in a detection mask, recompute the moments on both the common footprint and the full detectable footprint. Their difference measures how sample selection changes the reported statistic. An absent metallicity measurement cannot be assigned zero abundance.

## 19. Checks and application to MAUVE

### Analytical checks

**No stripping.** At $\gamma_{\mathrm{strip}}=0$ the two histories coincide. All matched offsets vanish, even if the gradient and scatter of the starved disc evolve.

**No supply.** If a region receives no molecular gas, its metallicity grows at $\frac{y(1-R)}{\tau_{\mathrm{dep}}}$ and its molecular column declines exponentially. Changing the stripping rate has no effect there.

**Equal removal rates.** In (5) and (6) the surviving supply per unit entry time is then independent of $u$. The supplied column is $\Sigma_\Phi(0)t e^{-\gamma_{\mathrm{H_2}}t}$ and the mean enrichment time of this component is $\frac{t}{2}$. Both spatial fields remain continuous when the rate ordering reverses.

**Uniform inputs.** If every input and the exposure are identical around a ring, its azimuthal variances and covariance vanish. The mean metallicity and radial gradient can continue to evolve.

### Numerical checks

The [spatial verification script](assets/20261222_spatial_metallicity/verify_spatial.py) compares the analytical column integrals with direct integration of (3) using SciPy's DOP853 solver. Across 100 initial states and 81 epochs, including zero supply, equal and nearly equal removal rates, the largest absolute difference in $\log_{10}Z_{\mathrm{gas}}$ was $1.47\times10^{-13}$ dex.

The script checks (9) by time quadrature against direct radial differences with spatially varying gas and chemical inputs. It also checks the exposure correction, the moment derivatives, the matched differences, the early-time coefficients, the pairwise inequalities, the late-time offsets and the curvature. The examples use 360 equally weighted azimuths and a centred radial step of $10^{-4}$ kpc. Doubling the angular sampling reproduced the reported 1 Gyr values.

From the bathtub directory with the ICRAR environment active, the first command runs the checks. The second also regenerates the figures.

~~~sh
python assets/20261222_spatial_metallicity/verify_spatial.py
python assets/20261222_spatial_metallicity/verify_spatial.py \
  --figures assets/20261222_spatial_metallicity
~~~

### What the model predicts for a resolved comparison

Keep annular measurements and covariance at fixed stellar surface density separate. Match the physical resolution and sampling of the gas, SFR and metallicity maps. A nebular calibration must trace the same relative enrichment for a comparison with $\log_{10}Z_{\mathrm{gas}}$. Variable excitation and weighting can change the measured signal.

The examples establish how a pre-existing spatial pattern can hide behind nearly equal mean offsets. They do not assign a stripping time to a MAUVE infall stage. A quantitative prediction for a galaxy requires its initial spatial fields, stripping history and observational selection.
