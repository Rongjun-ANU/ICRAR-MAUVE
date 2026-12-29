# Can local gas-cycle physics explain the integrated metallicity–SFR inversion?

### Direction 4  /  Population histories, disc structure and line luminosities

**It can, under measurable conditions on spatial coherence and the strength of the two local responses.** For a specified disc family, the midpoint of the Paper I range gives a conditional log mass of 10.267 under coherent fluctuations and 9.555 for independent equal-area patches. A global inversion is also possible with no resolved sign change. The transition mass therefore cannot identify its cause by itself.

## 1   Which inversion?

Write $\psi$ for total SFR, $M_\star$ for total stellar mass and $L_{\rm int}$ for $12+\log_{10}({\rm O/H})$ inferred from a specified integrated spectrum. The target is the sign of

$$
\frac{\partial}{\partial\log_{10}\psi}
\mathbb E[L_{\rm int}\mid M_\star,\log_{10}\psi,\ {\rm epoch}].
\tag{1}
$$

At fixed mass the derivative with respect to log specific SFR is identical. A regression over a finite bin averages over a distribution. Its slope equals (1) for a linear conditional mean at fixed mass. A time derivative along an individual galaxy track answers a different question.

[Carnevale et al., equation 2, §§III–IV and Figs. 3–5](https://arxiv.org/html/2608.24826v1#S3) fit abundance residuals against log specific SFR in 0.25 dex stellar-mass bins. Above $\log_{10}(M_\star/M_\odot)\sim10.5$, the fiducial SDSS slope approaches zero. TNG and EAGLE show a clearer positive branch. The low-sSFR cut and diagnostic affect the result. Treat 10.5 as a comparison scale. A positive high-mass slope is not universal.

### Three different abundance measurements

A gas inventory weights linear oxygen fraction by gas mass. Current star formation weights it by local SFR. A spectrum weights **each line** by its luminosity before forming ratios and taking a calibration. We derive the first two physical responses and then test the third with real line maps. We use the same yield convention as in Directions 2 and 3.

Paper II finds a changing footprint of star formation across the infall stages of 30 Virgo galaxies. This motivates a control in which each local spectrum retains its line ratios as the spatial weights change. Only the Paper I range enters the conditional structure calculation. No measured global transition fixes a structural parameter, temporal scale or wind law.

<!-- page -->

## 2   What the ideal regulator forbids

Consider a single well-mixed gas mass $M_g$ with $\psi=\epsilon M_g$. Write $l=1-R$ for locked fraction and $A=l+\eta$ for loss per stellar mass formed. Assume constant pristine inflow $I$, constant $\epsilon,\eta$ along each history, empty gas and stellar reservoirs at onset, and oxygen yield $y$ per mass locked. With $x=A\epsilon t$,

$$
\dot M_g=I-A\epsilon M_g,\quad
\dot M_\star=l\epsilon M_g,\quad
(M_g Z)^{\cdot}=yl\epsilon M_g-A\epsilon M_gZ.
\tag{2}
$$

First solve $M_g=I(1-e^{-x})/(A\epsilon)$. Insert it into the other two equations. Integrating the stellar rate and multiplying the metal equation by $e^x$ give

$$
\frac{A M_\star}{l M_g}=\frac{x}{1-e^{-x}}-1\equiv G(x),
\qquad
Z=\frac{yl}{A}\left(1-\frac{x}{e^x-1}\right)\equiv\frac{yl}{A}F(x).
\tag{3}
$$

These are the ideal functions behind [Wang et al., §4, equations 4.1–4.2](https://arxiv.org/html/2608.04784v1#S4) and the August derivation. Here $G$ is a dimensionless mass ratio. Both functions increase for $x>0$ by $e^x>1+x$ and its reflected inequality. Because $G=x-F$, the elasticity $B=GF'/(FG')$ is below unity exactly when $xF'<F$. Indeed,

$$
\frac{d}{dx}\left(\frac{F}{x}\right)
=-\frac1{x^2}+\frac1{4\sinh^2(x/2)}<0.
\tag{4}
$$

At fixed stellar mass, loading and efficiency, $G=A\epsilon M_\star/(l\psi)$. Therefore

$$
\boxed{\left.\frac{d\ln Z}{d\ln\psi}\right|_{M_\star,A,\epsilon}
=-B,\qquad 0<B<1.}\tag{5}
$$

A high SFR selects a larger remaining gas mass and an earlier chemical stage. Saturation can flatten this relation. A trend of mean loading with mass alone cannot reverse it under these assumptions. A population with exactly the same start time and coefficients has no SFR spread at fixed mass in this ideal family. Equation (5) compares possible stages at a common observing epoch.

<!-- page -->

## 3   The smallest changes that can reverse the sign

Along a fixed-mass family, let $b=d\ln\epsilon/d\ln\psi$ and $c=d\ln A/d\ln\psi$. The constants assigned to a galaxy may differ across the family. Differentiating the mass and oxygen relations in (3) gives

$$
\begin{aligned}
d\ln G/d\ln\psi&=b+c-1,\\
\beta\equiv d\ln Z/d\ln\psi&=-c+B(b+c-1)\\
&=\boxed{B(b-1)-(1-B)c}.
\end{aligned}\tag{6}
$$

For common hydrogen fraction this is also the log oxygen slope in dex per dex. Reinverting (3) at nearby SFRs verified (6) across 30 combinations of stage and parameter slopes.

### Efficiency and retention have different leverage

At common loading one needs $b>1$, meaning *less* gas at higher SFR. If the regulator contains both phases, $\epsilon=(\psi/M_{\rm H_2})(M_{\rm H_2}/M_g)$. A shorter molecular depletion time and a larger molecular fraction both raise efficiency. They must jointly overcome the increase of SFR to reverse gas ordering.

If $b<1$, a positive derivative requires $-c>B(1-b)/(1-B)$. A galaxy forming stars faster must lose less gas per unit SFR or recycle it more effectively. This becomes easier as $B$ falls. An independent external composition constant along each trajectory adds $Z_\Phi$ to (3). The new slope is $(1-Z_\Phi/Z)\beta+Z^{-1}dZ_\Phi/d\ln\psi$. A mass-only composition cannot change the sign by this term. Enriched gas coupled to the evolving reservoir would need its own history.

### A distributional result with scatter

In [Feldmann's nearby-galaxy model, supplementary equation S1 and Table 1](https://arxiv.org/pdf/2012.05914#page=39), the continuous population has a Gaussian copula. At fixed mass, normal scores for H I and molecular gas have conditional form $N_i=\rho_i N_\psi+\xi_i$, with residual vector independent of the SFR score. Both fitted correlations are positive (MAP 0.562 and 0.899).

Raise the SFR score while keeping the same residual draw. Each gas mass increases because the inverse marginal CDF is increasing. Their sum increases as well. At mass-only loading, (3) then gives smaller oxygen for every draw. Averaging preserves that order. This sign theorem needs the ideal history and the stated conditional distribution. Changing the population by an age cut requires rechecking the ordering.

<!-- page -->

## 4   A numerical projection and a failed age test

Use the full continuous gas distribution above at the mode of the main component in log SFR. Adopt $R=0.44$ and use both gas phases. Two independent prescriptions test the lever in (6).

* [Pandya et al. 2021, equation 15](https://arxiv.org/pdf/2103.06891) give a multiphase simulation fit $\eta=10^{4.3}(M_\star/M_\odot)^{-0.45}$.
* Divide the warm outflow rate of [Chisholm et al., equations 13–14](https://arxiv.org/pdf/1412.2139#page=16) by SFR. This gives $\eta=0.67(\psi/10)^{-0.28}(M_\star/10^{10}M_\odot)^{-0.33}$ for SFR in $M_\odot\,{\rm yr}^{-1}$. The exponent uncertainties are 0.18 and 0.19.

Both trials equate launch with net loss for a whole history. The warm phase need not represent all escaping gas. The empirical molecular conversion also uses composition and SFR offset. These are conditional projections.

![Formal slopes compared with ages required for the same families](../figures/ages.png)

**Figure 1.** Full conditional slopes on the left and required durations at paired gas medians on the right. The dashed trial uses SFR exponent $-0.10$. The shaded ages are below the present cosmic age.

The ideal SFR rises monotonically. Hence $M_\star=l\int_0^T\psi(t)dt<lT\psi(T)$ and

$$
T>\frac{M_\star}{l\psi(T)} .
\tag{7}
$$

At log mass 10.5 the reference SFR is 1.245. The projected slopes are $-0.050$ and $+0.132$, respectively, but even the gas-independent minimum duration is **45.34 Gyr**. The generous ceiling is [13.8 Gyr, Planck VI, Tables 1–2](https://arxiv.org/pdf/1807.06209#page=15). The shallower wind exponent gives formal upward zeros at 9.595, 10.352 and 10.937 for SFR offsets $-0.3,0,+0.3$ dex. All three require over 34 Gyr. These are physically inadmissible matches.

<!-- page -->

## 5   What survives an arbitrary accretion history?

Relax the constant inflow assumption. Keep empty initial reservoirs, no accreted stars, constant $\epsilon,A$ within each history, and any nonnegative pristine delivery over duration $T$. A parcel supplied at $t$ has dimensionless age $u=A\epsilon(T-t)$, bounded by $U=A\epsilon T$. Of delivered mass $dM$, gas retains $e^{-u}dM$, stars lock $(l/A)(1-e^{-u})dM$ and gas oxygen gains $(yl/A)u e^{-u}dM$. The last result follows by integrating its oxygen production with the same survival factor.

Normalize $e^{-u}dM$ by today's total gas mass. Summing all parcels gives

$$
\mathbb E[e^u]=1+\frac{A M_\star}{l M_g}=1+G,\qquad
\frac Zy=\frac lA\mathbb E[u].
\tag{8}
$$

This is the global analogue of Direction 2. The measured mass ratio fixes an **exponential moment** of gas age. The abundance needs the **mean age**. Feasibility requires $\ln(1+G)\le U$. Apply Jensen's inequality to $\ln(e^u)$ for the upper endpoint. For the lower endpoint use the chord $\ln v\ge U(v-1)/(e^U-1)$ on $1\le v\le e^U$. Thus

$$
\boxed{\frac lA\frac{UG}{e^U-1}\le\frac Zy\le
             \frac lA\ln(1+G).}
\tag{9}
$$

A single delivery at $u=\ln(1+G)$ reaches the upper endpoint. Deliveries at 0 and $U$ reach the lower one with old surviving fraction $G/(e^U-1)$. Mixtures fill the interval. Smooth narrow episodes approximate these limits.

### A case that forces the sign

For log mass 10.5 take the paired conditional gas medians at the main log-SFR mode and 0.3 dex above. Use the mass-only loading, $R=0.44$ and 13.8 Gyr. The allowed $Z/y$ intervals are **1.091–1.334** and **0.487–1.045**. The high-SFR member must be poorer. The separation vanishes for $R=0.40$ or the warm-wind law. This is a result for two specified states. It does not establish a sign for the population after averaging over gas scatter.

<!-- page -->

## 6   Can both branches occur without a local inversion?

Use the same fixed-mass pairs as in §5 with the warm-wind law. Let the higher-SFR galaxy receive its gas in a single episode. Let a fraction $f$ of the lower-SFR galaxy's present gas arrive now, with the rest surviving from one older delivery. Equation (8) gives

$$
\begin{aligned}
(1-f)e^{u_{\rm old}}+f&=1+G,\\
u_{\rm old}&=\ln[1+G/(1-f)],\\
\frac{Z_{\rm lower\,SFR}}y
 &=\frac lA(1-f)\ln[1+G/(1-f)] .
\end{aligned}\tag{10}
$$

The last line decreases with $f$ since $\ln(1+w)>w/(1+w)$ for $w>0$. The older delivery must satisfy $u_{\rm old}\le U$. Solve first for equality of the two oxygen fractions, then compare with this independent age limit.

| Log stellar mass | Equality $f$ | Largest feasible $f$ | Age at equality (Gyr) |
|---:|---:|---:|---:|
| 9.0 | 0.46633 | 0.99859 | 4.03 |
| 10.5 | 0.21124 | 0.69819 | 10.38 |
| 11.0 | 0.17074 | 0.18503 | 13.73 |

Every common fraction strictly between 0.17074 and 0.18502 gives a negative two-point slope at 9 and a positive one at 11. This uses no spatial structure or mass-dependent choice of $f$. It demonstrates sufficiency for a pair of populations. At 11 the older delivery would have to occur within roughly the first 74 Myr of cosmic time even with the present-day age ceiling. This makes the example a poor history for real massive galaxies.

### What is missing from the global explanation?

A positive sign can reflect efficient retention, less remaining gas at higher SFR, enriched input or a different distribution of delivery times. Only the first two enter the pristine constant-input derivative. With variable input, (9) bounds what timing can accomplish. A prediction requires the distribution of mean surviving ages at fixed gas, mass and SFR, together with the effective oxygen and mass losses. A scaling of mean loading with mass cannot replace this information.

A spatial explanation uses different information. It can be tested on the same gas and oxygen budgets without assuming that every zone has the global composition.

<!-- page -->

## 7   Summing the local budgets first

Let $M_i,\psi_i,Z_i$ be molecular mass, SFR and oxygen fraction in zone $i$. Write $M_g=\sum_i M_i$, $\psi=\sum_i\psi_i$, $Z_M=\sum_i M_iZ_i/M_g$ and $Z_S=\sum_i\psi_iZ_i/\psi$. For common input composition and loading, the summed input is $I=\sum_i\Phi_i$ in mass per time. Integrate over a fixed aperture with all boundary inputs and losses included. Summing Direction 2 equation (1) gives

$$
\begin{aligned}
\dot M_g&=I-A\psi,\\
(M_g Z_M)^{\cdot}&=Z_\Phi I+yl\psi-A\psi Z_S,\\
M_g\dot Z_M&=yl\psi-(Z_M-Z_\Phi)I-A\psi(Z_S-Z_M).
\end{aligned}\tag{11}
$$

A global equation with only one gas abundance omits the last term unless the two means coincide. With $\epsilon_i=\psi_i/M_i$, expanding the mass-weighted covariance gives

$$
Z_S-Z_M=\frac{\operatorname{Cov}_M(\epsilon_i,Z_i)}
                        {\langle\epsilon_i\rangle_M}.
\tag{12}
$$

Thus unequal local efficiencies matter twice. They affect the correlation within a region and determine which gas composition leaves the reservoir. When enriched regions form stars more efficiently, stars and winds remove more oxygen per unit loss than a perfectly mixed calculation with $Z_M$ would infer.

### Keeping the reservoirs consistent

Here $I$ can be supplied by atomic gas. If $M_g$ instead includes atomic and molecular gas, their exchange cancels. Then $I$ denotes external input, $Z_M$ includes atomic oxygen and $Z_S$ follows the star-forming phase, assuming the same sink convention. Comparing a molecular replenishment rate directly with cosmological input would count a transfer internal to this larger reservoir.

### From mass weighting to luminosity

For a common $Z_\Phi$, subtract $Z_\Phi\dot M_g$ in (11). The rate of change of the excess oxygen mass is exactly $A\psi[Z_\Phi+yl/A-Z_S]$. This links the summed supply calculation to the SFR-weighted abundance. An emission-line calibration introduces a further change of weights, tested in §12.

<!-- page -->

## 8   What fraction of the response comes from the centre?

Take two zones above and below a local density threshold. At fixed mass let $f=\bar\psi_{\rm H}/\bar\psi$ and $\Delta Z=\bar Z_{\rm H}-\bar Z_{\rm L}$. For small fluctuations $s_i=\delta\ln\psi_i$ and $s=\delta\ln\psi$,

$$
s=f s_{\rm H}+(1-f)s_{\rm L},\qquad
\delta f=f(s_{\rm H}-s).
\tag{13}
$$

Assume local responses $\delta Z_{\rm H}=b_{\rm H}s_{\rm H}+n_{\rm H}$ and $\delta Z_{\rm L}=-b_{\rm L}s_{\rm L}+n_{\rm L}$ with positive amplitudes in **linear oxygen fraction per natural log SFR**. For the next step require each residual $n_i$ to be uncorrelated with total $s$. Local orthogonality alone does not suffice.

Differentiate $Z_S=fZ_{\rm H}+(1-f)Z_{\rm L}$ and take a regression against total $s$. Define the fraction of its variance associated with the high-density contribution,

$$
P=\frac{\operatorname{Cov}(f s_{\rm H},s)}{\operatorname{Var}(s)}.
$$

The other zone contributes $1-P$. Hence

$$
\begin{aligned}
\delta Z_S&=f\delta Z_{\rm H}+(1-f)\delta Z_{\rm L}+\Delta Z\,\delta f,\\
\frac{\operatorname{Cov}(\delta Z_S,s)}{\operatorname{Var}(s)}
&=\boxed{b_{\rm H}P-b_{\rm L}(1-P)+\Delta Z(P-f)} .
\end{aligned}\tag{14}
$$

Add $\operatorname{Cov}(fn_{\rm H}+(1-f)n_{\rm L},s)/\operatorname{Var}(s)$ if residuals track the global fluctuation. A positive reference abundance converts the slope to log units by a positive factor. Opposing zone fluctuations can place $P$ outside $[0,1]$.

### Two ways to turn upward

For coherent fractional changes, $P=f$ and the zero requires $f=b_{\rm L}/(b_{\rm H}+b_{\rm L})$. With fixed weights and common forcing, local slopes all of one strict sign cannot reverse. With redistribution toward a richer centre during high total SFR, $P>f$. The last term in (14) can generate a positive branch even at zero local slopes. A Spearman coefficient cannot specify either amplitude.

<!-- page -->

## 9   Calculation A  /  A symbolic local threshold

Adopt axisymmetric exponential stellar and SFR discs with separate scale lengths $h_\star,h_s$, and write $q=h_s/h_\star$. Assume the stellar disc contains all $M_\star$. Its central density and the radius above a symbolic physical threshold $\Sigma_{\rm inv}$ are

$$
\begin{aligned}
\Sigma_\star(r)&=\Sigma_0e^{-r/h_\star},
&\Sigma_0&=\frac{M_\star}{2\pi h_\star^2},\\
\Sigma_{\rm SFR}(r)&\propto e^{-r/h_s},
&x&=\frac{r_{\rm inv}}{h_s}
=\frac{[\ln(\Sigma_0/\Sigma_{\rm inv})]_+}{q}.
\end{aligned}\tag{15}
$$

Here $[u]_+=\max(0,u)$. In SFR scale lengths the radial weight is $v e^{-v}dv$. Its integral to $x$ is $F_d(x)=1-(1+x)e^{-x}$. For an SFR edge or common aperture $T$ in the same units,

$$
f=\frac{F_d(\min(x,T))}{F_d(T)} .
\tag{16}
$$

Let $h_\star=h_0(M_\star/M_0)^\alpha$. In the coherent case define $x_c$ by $F_d(x_c)=F_d(T)b_{\rm L}/(b_{\rm H}+b_{\rm L})$. Insert it into (15) to find

$$
\boxed{
\frac{M_{\star,\rm inv}}{M_0}=
\left[\frac{2\pi h_0^2\Sigma_{\rm inv}}{M_0}
               e^{q x_c}\right]^{1/(1-2\alpha)} .}
\tag{17}
$$

No global inversion value appears in this calculation. The exponent amplifies both the threshold and any error in the conversion of light radius to mass radius.

### How many crossings?

For fixed $q,T$ and slope ratio, $F_d'=xe^{-x}>0$ for $x>0$. If $\alpha<1/2$, there is one upward crossing on the full positive mass axis. A finite sample must bracket it. For $\alpha>1/2$ it is downward. For $\alpha=1/2$ no isolated crossing exists. A bulge, evolving truncation or changing relative sizes can make $\ln(\Sigma_0/\Sigma_{\rm inv})-q x_c$ nonmonotonic. A positive interior maximum and two negative endpoints guarantee at least two crossings by continuity. A tangency gives no reversal.

<!-- page -->

## 10   A bound for partially coherent discs

For an infinite exponential disc use two-dimensional position in SFR scale lengths and weight $w(\mathbf r)=e^{-r}/(2\pi)$. Suppose log SFR fluctuations have a stationary isotropic covariance $K(d)$, nonnegative and nonincreasing in separation, with finite nonzero total variance. Hold the kernel shape fixed in these units across mass. Let $C(r)$ be the covariance of the local fluctuation with the total,

$$
C(r)=\int K(|\mathbf r-\mathbf y|)w(\mathbf y)\,d^2y,
\qquad
P(x)=\frac{\int_0^x r e^{-r}C(r)\,dr}{\int_0^\infty r e^{-r}C(r)\,dr}.
\tag{18}
$$

Two orderings confine the crossing independently of the detailed correlation length.

1. Represent both radial functions as superpositions of concentric disc indicators. The overlap area of two discs decreases as their centres separate, so $C(r)$ is nonincreasing. Multiplying the ordinary SFR weight by $C(r)$ favours the centre. Thus $P(x)\ge F_d(x)$.
2. Write $C(r)$ as the integral of $K(|\mathbf y|)e^{-|\mathbf r-\mathbf y|}/(2\pi)$. Along one ray the triangle inequality gives $C(r+d)\ge e^{-d}C(r)$. Thus $e^rC(r)$ is nondecreasing. Relative to the density $4r e^{-2r}$ the new weight favours larger radii. Hence

$$
\boxed{F_d(x)\le P(x)\le F_d(2x).}\tag{19}
$$

The ends are coherent forcing and the limit of independent equal-area patches. In the latter, density in the variance integral is proportional to squared SFR surface density. The total variance can shrink to zero as patch area vanishes. The ratio is a limit of nonzero-variance models.

### Uniqueness with a chemical gradient

As a function of $f=F_d(x)$ the derivative $dP/df$ is proportional to $C(x)$ and therefore decreases. For constant $b_i$ and $\Delta Z\ge0$, equation (14) is a concave function of $f$ with endpoints $-b_{\rm L}$ and $+b_{\rm H}$. Its nonnegative set extends from one interior zero to 1. A unique upward crossing follows if $f$ grows through the required value. Spatially varying variance, negative lobes, changing kernel shape or an aperture can invalidate (19).

<!-- page -->

## 11   Calculations B and C  /  A mass scale

**B. Condition on the local measurement.** Assume that Paper I's rank reversal marks a physical slope reversal. For total stellar mass use [Lange et al. 2016, equation 2, Table 1(iv)](https://api.research-repository.uwa.edu.au/ws/portalfiles/portal/17159521/Galaxy_and_mass.pdf#page=16) for global late types,

$$
R_e=(4.104\pm0.044)\,{\rm kpc}
\left(\frac{M_\star}{10^{10}M_\odot}\right)^{0.208\pm0.004}.
$$

Take $h_\star=R_e/1.67835$, the exponential half-light conversion, assuming constant mass-to-light ratio. Adopt field $q=1.14\pm0.07$ (scatter 0.39) from the H$\alpha$/R-band fits of [Koopmann et al., Table 2](https://arxiv.org/pdf/astro-ph/0510374#page=5). Use an infinite disc, equal amplitude slopes and $\Delta Z=0$ as reference assumptions. This transfers light profiles to mass and SFR and Virgo ranks to a field disc.

![Coherence and conditional mass range](../figures/geometry.png)

**Figure 2.** The shaded region gives (19) and its mass consequence. The dotted line on the right was held out. Only the upper part of the input density range can reach it under the reference assumptions.

| Input log density | Independent patches | Coherent forcing |
|---:|---:|---:|
| 7.50 | 9.127 | 9.839 |
| 7.75 | 9.555 | 10.267 |
| 8.00 | 9.983 | 10.695 |

At 7.75, Gaussian coherence lengths $0.2,1,5$ times $h_s$ give 9.571, 9.764 and 10.165. Changing the coherent amplitude ratio $b_{\rm H}/b_{\rm L}$ to 2 or 0.5 gives 9.852 or 10.785. The alternative disc relation gives 10.778. An aperture of one $R_e$ gives 9.581. The input bracket and these variations are sensitivities, not posterior intervals.

**C. Use a theoretical threshold.** No independent upward density survived Direction 3. There is no corresponding independent mass estimate.

<!-- page -->

## 12   Can light redistribution alone create a reversal?

Use six individually attenuation-corrected emission-line maps. For each line $\lambda$ sum its inner and outer fluxes $L_{\lambda,\rm H}$ and $L_{\lambda,\rm L}$ before applying a calibration. Let $t$ be the change in log total H$\alpha$ luminosity in dex, $\kappa$ the relative change of inner versus outer normalization per dex and $f_\alpha$ the original inner H$\alpha$ fraction. Set

$$
L_\lambda(t)=
\frac{10^t[10^{\kappa t}L_{\lambda,\rm H}+L_{\lambda,\rm L}]}
     {1+f_\alpha(10^{\kappa t}-1)} .
\tag{20}
$$

This multiplies every line at a given position by the same factor. Every local ratio stays fixed. Define $p_\lambda=L_{\lambda,\rm H}/L_\lambda(0)$. Differentiating gives $d\log_{10}L_\lambda/dt=1+\kappa(p_\lambda-f_\alpha)$ at zero. The common term cancels from ratios.

### Apply two published calibrations

Use $O,N,B,H,D$ for summed [O III] 5007, [N II] 6584, H$\beta$, H$\alpha$ and the sum of the [S II] doublet. With base-ten logarithms, [Marino et al. 2013, equation 2](https://arxiv.org/pdf/1307.5316#page=8) and [Dopita et al. 2016, equations 1 and 3](https://arxiv.org/pdf/1601.01337#page=4) give

$$
\begin{aligned}
L_{\rm M13}&=8.533-0.214\log[(O/B)/(N/H)],\\
Y&=\log(N/D)+0.264\log(N/H),\\
L_{\rm D16}&=8.77+Y+0.45(Y+0.30)^5 .
\end{aligned}\tag{21}
$$

For M13 the derivative is $-0.214\kappa(p_O-p_B-p_N+p_H)$. D16 depends on $p_N-p_D+0.264(p_N-p_H)$ multiplied by $\kappa[1+2.25(Y+0.30)^4]$.

### NGC 4254, split at one effective radius

| $\kappa$ | M13 slope | D16 slope | H$\alpha$ mean of local M13 |
|---:|---:|---:|---:|
| $-1$ | $-0.01438$ | $-0.04329$ | $-0.01546$ |
| 0 | 0 | 0 | 0 |
| $+1$ | $+0.01438$ | $+0.04329$ | $+0.01546$ |

The slopes are centred differences across $t=\pm0.1$ dex. Reversing the redistribution reverses both inferred trends with zero local chemical change. The derivatives at zero also agree with a small-step check. This establishes a possible mechanism. No mass dependence of $\kappa$ was measured.

<!-- page -->

## 13   What can survive spatial averaging?

The preceding line test used the current MAUVE 7000 Å products on the nine pre-peak discs, with strict dual-BPT flags, all six lines detected, finite common M13 and D16, $7.25\le\log_{10}\Sigma_\star<9.25$ and $r<2R_e$. Fluxes per native pixel were multiplied by the selected pixel counts in each gas bin on each side. The extraction matched all nine archived selection hashes. NGC 4254 contributes 301,790 pixels in 24,839 gas bins with inner H$\alpha$ fraction 0.489. The fixed-support experiment excludes unmeasured areas, diffuse-only emission and changing dust corrections. It tests a controlled weighting effect, not an integrated survey sample.

### A physical counterexample with no local sign change

Even without an abundance gradient, spatial averaging can change the sign. Use the small, independent supply and efficiency drivers of Direction 3 at $\omega\tau=1$ in $N$ equal zones. Keep the input composition, gas properties and reference abundances identical. Set the local supply power to 1 and efficiency power to $1/2$ in common infinitesimal units. The linear integrated oxygen perturbation is the mean of the local ones. By Direction 3 equation (10), for spatially averaged driver powers $\bar P_p,\bar P_e$,

$$
\frac{\operatorname{Cov}(\bar z,\bar s)}{\operatorname{Var}(\bar s)}
=\frac{\bar P_e-\bar P_p}{2(\bar P_e+\bar P_p)} .
\tag{22}
$$

If efficiency is coherent and supply independent across zones, the powers become $1/2$ and $1/N$. Reversing the coherence assignments gives $1/(2N)$ and 1. Every local slope remains $-1/6$.

| Zones | Common efficiency fluctuation | Common supply fluctuation |
|---:|---:|---:|
| 1 | $-0.167$ | $-0.167$ |
| 2 | 0 | $-0.300$ |
| 4 | $+0.167$ | $-0.389$ |
| 16 | $+0.389$ | $-0.470$ |

The residual left by a local regression correlates with the other zones' SFR. This is exactly the term omitted in (14) under its orthogonality assumption. A coherent positive mode can emerge as local dilution fluctuations average away. No calibration effect, redistribution or positive local slope is required. No galaxy mass has been assigned to the number of independent regions.

<!-- page -->

## 14   Direct answer and discriminating tests

### What is sufficient?

A declining abundance with SFR arises naturally from a larger gas fraction in the ideal global family or from stronger dilution fluctuations. A positive branch is possible through enhanced retention at higher SFR, a change in the age distribution of the gas, a coherent efficiency fluctuation or preferential luminosity growth in enriched regions. The measured spectrum can also change sign while local line ratios stay fixed.

With fixed weights, perfectly coherent fractional SFR fluctuations and responses of both signs, a disc crosses when its high-density SFR fraction reaches $b_{\rm L}/(b_{\rm H}+b_{\rm L})$. In a partially coherent disc use (14). A local rank change gives neither the physical amplitudes nor the covariance weights. Under the narrower ideal history, increasing both gas phases with SFR and holding loading fixed forbids a positive branch. These results agree once the components and histories are specified.

### Three tests that separate the explanations

**1. Predict the effect of the aperture.** On common measured support, determine high-density SFR share, size ratio, abundance contrast and line-specific inner fractions. Compare the change in fitted slope between one effective radius and the full measured footprint with (20). Hold the local spectra fixed in one calculation. Repeat with observed spatial weights held fixed and local ratios allowed to vary. A response explained by the first calculation needs no local chemical reversal.

**2. Compare local and global fluctuations across galaxies.** Within matched stellar mass, stage, size and coverage, measure the covariance of each zone with total SFR, including the covariance of local abundance residuals with SFR elsewhere. Estimate $P$ separately from $f$. A common physical cause must predict the sign after this measurement. Small apertures within one galaxy do not provide independent draws of its total fluctuation.

**3. Apply the gas and age constraints.** Match CO and H I beams and use independently calibrated gas fractions. Test (7) and then (9) before interpreting an efficiency or retention trend. If the allowed age intervals overlap broadly, a loading estimate alone cannot establish which galaxies recently received gas.

### Verdict

The two inversions can share a gas cycle. Neither implies the other. The strongest quantitative link is a conditional mass interval whose limits are controlled by structural measurements and spatial coherence. **There is no independent prediction of a universal transition at log mass 10.5.** A population measurement of the covariances in (14), with a matched aperture and diagnostic, is the most direct way to test the local explanation.
