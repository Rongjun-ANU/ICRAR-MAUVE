# D4A • Can a galaxy-wide gas reservoir select an inversion mass?

**Mass-only loading gives a negative population slope.** This holds even with the full scatter of a published joint SFR, H I and H₂ distribution. An SFR-dependent outflow law permits both signs. The resulting crossing depends strongly on which galaxies are compared. More severely, most nearby massive galaxies have specific SFRs too low to arise from the initially empty constant-inflow history. A finite-age bound for general inflow shows which alternatives survive.

## 1. What the population statistic measures

Take a galaxy at fixed present stellar mass and epoch. Write $\psi$ for total SFR, $s=\log_{10}(\psi/[M_\odot\,{\rm yr}^{-1}])$ and $Z$ for its well-mixed gas oxygen mass fraction. With common hydrogen fraction $X_{\rm H}$, $12+\log_{10}(\mathrm{O/H})=12+\log_{10}(Z/16X_{\rm H})$. The statistic here is

$$
\beta=\frac{\partial\,E[\log_{10} Z\mid M_\star,s]}{\partial s}.
$$

The December §4.1 definition differentiates a dex abundance with respect to **natural** log SFR. Divide this report's slopes by $\ln 10$ for that convention. A differentiable family with fixed hidden coordinates gives an individual contribution to this derivative. Averaging follows only after specifying the conditional distribution, including how its weights change with SFR.

[Carnevale et al., §§III.1.2–IV.2, Figs. 3–5](https://arxiv.org/html/2608.24826v1#S4) regress metallicity offsets against log sSFR in 0.25 dex stellar-mass bins. Their SDSS result at high mass includes near-zero slopes. The diagnostic and inclusion of low-sSFR galaxies matter. At exact fixed mass log sSFR and $s$ differ by a constant. Pooling masses, changing the population or changing the line selection need separate calculations.

Paper I (§4, especially the extrapolation on lines 713–715 of the local TeX) motivates the global budget. A one-zone closure assumes mixed oxygen and a single effective star formation law. Paper II (§6, lines 545–562) uses transfer from H I to H₂. That transfer cancels in the total cold-gas budget. Following the August supply note §§2, 5 and 9, the $\Phi$ below crosses the boundary of the modelled gas reservoir. Neither gas mass measures it. For heterogeneous gas the oxygen carried away by star formation and winds also needs the composition at the sinks. The footprint experiment in Direction 1 §§5.3–5.4 and discussion.md already illustrates why an inferred strong-line abundance can move at fixed physical abundances. No empirical integrated oxygen slope is inferred here.

## 2. Audit of the ideal regulator

Let $a=1-R$ be the locked fraction and $A=1-R+\eta$ the total gas loss per unit stellar mass formed. Gas and stellar masses use solar masses. The efficiency $\epsilon=\psi/M_{\rm gas}$ is in inverse time. The new oxygen yield $y$ is per mass **locked**, so the yield per mass formed in the August 31 FMR note and [Kai Wang et al., Eqs. 2.1–2.6 and 4.1–4.2](https://arxiv.org/html/2608.04784v1#S2) corresponds to $ay$ after choosing oxygen as the tracked element. Instantaneous return, mixing and well-mixed losses give

$$
\frac{dM_{\rm gas}}{dt}=\Phi-A\epsilon M_{\rm gas},\qquad
\frac{dM_\star}{dt}=a\epsilon M_{\rm gas},
$$
$$
\frac{d(M_{\rm gas}Z)}{dt}=ay\epsilon M_{\rm gas}+Z_\Phi\Phi-A\epsilon M_{\rm gas} Z.
$$

With constant coefficients, constant positive inflow, fixed $Z_\Phi$ and no initial gas or stars, multiply the gas equation by $e^{A\epsilon t}$. Then integrate once for gas, again for stars. Subtract $Z_\Phi$ times the gas budget from the oxygen budget and use the same integrating factor. With $x=A\epsilon t$ this gives

$$
M_{\rm gas}=\frac{\Phi}{A\epsilon}(1-e^{-x}),\qquad
M_\star=\frac{a\Phi}{A^2\epsilon}(x-1+e^{-x}),
$$
$$
M_{\rm gas}(Z-Z_\Phi)=\frac{ay\Phi}{A^2\epsilon}[1-(1+x)e^{-x}].
$$

Division gives two dimensionless functions

$$
G(x)=\frac{x}{1-e^{-x}}-1=\frac{A M_\star}{aM_{\rm gas}},\qquad
F(x)=1-\frac{x}{e^x-1}=\frac{A(Z-Z_\Phi)}{ay}.
$$

Both increase for $x>0$ by $e^x>1+x$ and $e^{-x}>1-x$. As $F+G=x$ and $d(F/x)/dx=1/[4\sinh^2(x/2)]-1/x^2<0$, the elasticity $B=G F'/(F G')$ lies strictly between zero and one. For a smooth family define $b=d\ln\epsilon/d\ln\psi$ and $c=d\ln A/d\ln\psi$ at fixed mass. Substitution gives

$$
\frac{d\ln G}{d\ln\psi}=c+b-1,\qquad
\frac{d\ln(Z-Z_\Phi)}{d\ln\psi}=-B(1-b)-(1-B)c.
$$

This verifies December §4.1 and August 31 §§4, 7. For an external abundance constant over each history but varying across galaxies, multiply this last slope by $(Z-Z_\Phi)/Z$ and add $(dZ_\Phi/d\ln\psi)/Z$. When loading alone varies, $c=\eta(d\ln\eta/d\ln\psi)/A$. With fixed efficiency a positive branch requires $c<-B/(1-B)$. At fixed loading a positive branch requires $b>1$, equivalent to **less gas** at higher SFR. With common age as well as common $A,\epsilon$, fixing $M_\star$ fixes $\Phi$ and $\psi$. Then there is no SFR range to regress on.

These statements concern Wang's ideal solution. [Wang §4.4](https://arxiv.org/html/2608.04784v1#S4.SS4) distinguishes median evolution from individual trajectories. A mapping along the median sequence does not determine the conditional distribution at one epoch. [§5.10](https://arxiv.org/html/2608.04784v1#S5.SS10) discusses discrepancies already above roughly $10^{10}M_\odot$ and the omission of ejective AGN feedback. The ideal sign argument has no mass threshold. The August 13 §8.2 efficiency example changes onset times and gas contents across systems. [Wang & Lilly §2](https://iopscience.iop.org/article/10.3847/1538-4357/abe413) instead drive a time-dependent regulator. Phase sampling, driver covariance and chemical memory matter there, as in December §3.1. Comparing instantaneous fluctuation amplitudes alone, as suggested in the November 2025 synthesis, misses these requirements.

### A mass-dependent supply composition

For $Z_\Phi=\alpha Z$ throughout one history, take $p=1-\alpha>0$. Subtract $Z$ times the gas equation to obtain

$$
\frac{dZ}{dx}+\frac{p Z}{1-e^{-x}}=\frac{ay}{A}.
$$

The integrating factor $(e^x-1)^p$ gives

$$
\frac{AZ}{ay}=F_p(x)=\int_0^x\left(\frac{e^v-1}{e^x-1}\right)^p dv
=\int_0^1\frac{r^p}{r+1/(e^x-1)}\,dr,
$$

where $r=(e^v-1)/(e^x-1)$. The last expression increases strictly. Setting $v=ux$ in the first integral shows $F_p(x)/x$ decreases, since $ux/(1-e^{-ux})<x/(1-e^{-x})$ for $0<u<1$. Thus $0<d\ln F_p/d\ln G<1$ by $xG'>G$. The sign restriction survives this enriched supply law whenever $\alpha$ depends on mass alone. The [Davé et al. v1 §6](https://arxiv.org/pdf/1108.0426v1#page=6) ratio used below is an illustrative equilibrium scaling held fixed per history for this calculation. It supplies no independently measured recycling rate.

## 3. An exact population sign with both phases

Use the continuous part of [Feldmann §§4.1–4.4, Eq. S1 and Supplementary Table 1](https://arxiv.org/pdf/2012.05914#page=39) for the representative nearby xGASS/xCOLD GASS sample. For each positive SFR let $z_\psi$ be its normal score, obtained from its fitted percentile and the inverse standard-normal CDF. The conditional gas normal scores have the representation

$$
\begin{pmatrix} z_{\rm HI}\\ z_{\rm H_2}\end{pmatrix}
=\begin{pmatrix}0.562\\0.899\end{pmatrix}z_\psi+
\begin{pmatrix}e_{\rm HI}\\e_{\rm H_2}\end{pmatrix}.
$$

The two errors are jointly normal, independent of $z_\psi$, with covariance equal to the gas correlation matrix (off-diagonal 0.478) minus the outer product of the displayed vector. These are the MAP coefficients. Each mass follows by applying the standard-normal CDF and then its fitted mixture quantile.

**Compare two SFRs using exactly the same error draw.** Both gas masses strictly increase with SFR, because all three quantile transformations are increasing and both SFR coefficients are positive. The same holds for any positive sum, including $M_{\rm gas}=M_{\rm HI}+M_{\rm H_2}$ with helium, or a single phase. At fixed $A,\alpha$ the larger gas mass gives smaller $G$, smaller $x$ and smaller $Z$. Averaging over the common errors proves that the conditional mean log abundance decreases, at any scatter. The result extends to any conditional gas distribution admitting this stochastic ordering. It also holds for selection on SFR alone at exact fixed mass over nondegenerate support, since the covariance of a decreasing function with its argument is negative. A joint selection on lines or gas can change the ordering.

The proof uses a statistical coupling. It makes no claim that galaxies physically follow the paired paths. In this closure $\epsilon=(\psi/M_{\rm H_2})(M_{\rm H_2}/M_{\rm gas})$. The phase ratio and both efficiencies follow from the gas measurements, leaving no free efficiency exponent. For SFR-dependent loading and fixed supply ratio, differentiation at fixed error draw and then averaging gives

$$
\beta=-E\left[B\,\frac{d\ln M_{\rm gas}}{d\ln\psi}\right]
       -E[1-B]\frac{d\ln A}{d\ln\psi}.
$$

This assumes differentiable integrable responses and deterministic $A(M_\star,\psi)$. Use $B$ for the appropriate kernel. The first expectation contains both the elasticity and the gas derivative. Replacing either by a mean can bias the threshold.

## 4. Numerical comparison and the age test

[Frozen inputs](freeze.md) specify every scaling before the comparison. For mass-only loading use the all-phase simulation fit of [Pandya et al. Eq. 15](https://academic.oup.com/mnras/article/508/2/2979/6380532). The alternative uses [Chisholm et al. Eqs. 10, 13–14](https://arxiv.org/pdf/1412.2139#page=16), a warm outflow analysis with an assumed SFR-dependent radius. Both substitutions treat a wind rate as the total well-mixed gas loss. Neither determines the net loss after recycling. The molecular conversion in Feldmann §4.1 uses oxygen and main-sequence offset, so the empirical inputs share some measurement dependencies with the target.

The table evaluates the primary SFR gamma component at the mode of its log distribution. Gas fractions are the two conditional medians, each divided by stellar mass. Slopes and abundance scatter integrate the **full** conditional gas distribution. Scatter is the standard deviation of log oxygen at fixed mass and SFR, with no extra scatter assigned to loading, yield or history. These are formal projections of the ideal solution.

| log stellar mass | SFR in solar masses/yr | H I | H₂ | slope of log efficiency | oxygen slope, Pandya | oxygen scatter, dex | oxygen slope, Chisholm | minimum duration, Gyr |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9.0 | 0.198 | 1.478 | 0.126 | −0.015 | −0.297 | 0.167 | +0.057 | 9.04 |
| 9.5 | 0.365 | 0.700 | 0.088 | +0.118 | −0.190 | 0.126 | +0.105 | 15.47 |
| 10.0 | 0.674 | 0.333 | 0.061 | +0.221 | −0.108 | 0.085 | +0.129 | 26.49 |
| 10.5 | 1.245 | 0.159 | 0.042 | +0.296 | −0.050 | 0.048 | +0.132 | 45.34 |
| 11.0 | 2.300 | 0.077 | 0.029 | +0.345 | −0.017 | 0.020 | +0.116 | 77.62 |

At log mass 10.5 enriched supply changes the Pandya slope to −0.144 and the Chisholm slope to +0.046. With enriched supply the latter turns **down** near 10.78. Its pristine central regression gives no sign change at the sequence mode and an upward crossing near 9.95 at +0.3 dex. Increasing only the SFR exponent of the loading by its published one-sigma error, from −0.28 to −0.10, gives crossings at 9.59, 10.35 and 10.94 for offsets −0.3, 0 and +0.3 dex. These three roots require minimum durations of 34.2, 38.6 and 36.3 Gyr. The apparent agreement of one root with a high-mass trend fails a physical check.

**The age obstruction is independent of all gas measurements.** Starting empty, the ideal SFR $\Phi(1-e^{-A\epsilon t})/A$ rises strictly. Integrating over elapsed time $T$ gives

$$
M_\star=a\int_0^T\psi(t)\,dt < aT\psi(T).
$$

Even the generous present-age ceiling of 13.8 Gyr ([Planck VI, Tables 1–2](https://arxiv.org/pdf/1807.06209#page=15)) requires $\mathrm{sSFR}>0.1294\,{\rm Gyr}^{-1}$ at $R=0.44$. Integrating the fitted SFR marginal below this limit excludes at least 86.2%, 95.2% and 98.7% of Feldmann's continuous component at log masses 10, 10.5 and 11 respectively. These are model fractions before metallicity selection. At 10.5 the Pandya conditional medians require 50.80 Gyr by the exact gas solution. Starting later makes the constraint tighter. An earlier stellar population, changing efficiency, or earlier higher SFR can remove it, at which point eliminating age using **all** present stars in the ideal formula requires justification.

## 5. Sharp finite-age bounds for any pristine supply history

Keep $\epsilon,\eta$ constant within each galaxy, retain zero initial stars, and allow any nonnegative delivery of pristine gas over $0\le t\le T$. Write $u=A\epsilon(T-t)$ and $U=A\epsilon T$. Each delivered mass $dM$ leaves $e^{-u}dM$ in gas and $(a/A)(1-e^{-u})dM$ in stars. Its contribution to gas oxygen is $(ay/A)u e^{-u}dM$, obtained by integrating production with the same exponential survival factor as the gas. Normalise surviving gas to a probability measure $dP=e^{-u}dM/M_{\rm gas}$. Summation gives

$$
E_P[e^u]=1+\frac{A M_\star}{aM_{\rm gas}}=1+G,\qquad
\frac{Z}{y}=\frac{a}{A}E_P[u].
$$

Feasibility is equivalent to $\ln(1+G)\le U$. Apply the concavity of log to $e^u$ for the upper bound, and its chord from 1 to $e^U$ for the lower bound.

$$
\boxed{\frac{a}{A}\frac{U G}{e^U-1}\le\frac{Z}{y}\le\frac{a}{A}\ln(1+G).}
$$

A single pulse at $u=\ln(1+G)$ attains the upper bound. A mixture at $0,U$ with old surviving weight $G/(e^U-1)$ attains the lower one. Mixing these measures fills the interval while preserving current gas and stellar mass. Pulses are limiting cases of short positive episodes. The result also applies to $(Z-Z_\Phi)/y$ for fixed external composition.

At log mass 10.5 consider the two sets of conditional median gas masses at the sequence mode and +0.3 dex. With Pandya loading the lower-SFR system has $Z/y\in[1.091,1.334]$ and the higher-SFR one has $[0.487,1.045]$. **Even arbitrary pristine inflow forces a negative difference for this pair.** The separation disappears at $R=0.40$ and for the Chisholm loading. This comparison of gas medians cannot determine the full population slope. At log mass 11 the Pandya sequence-mode medians fail even the arbitrary-history feasibility condition.

### Can both branches occur without a resolved inversion?

Yes, as a possibility proof. Keep the higher-SFR object at its one-pulse upper bound. Let a mass-independent fraction $f$ of the lower-SFR object's present gas arrive just now, with the rest surviving from a single earlier episode. Its old gas age and oxygen follow directly from the two moments

$$
u_{\rm old}=\ln\left(1+\frac{G}{1-f}\right),\qquad
\frac{Z_{\rm low}}y=\frac{a}{A}(1-f)\ln\left(1+\frac{G}{1-f}\right),\qquad
f\le1-\frac{G}{e^U-1}.
$$

The abundance decreases strictly with $f$ because $\ln(1+w)>w/(1+w)$ for $w>0$. Solving equality with the higher-SFR system gives a critical fraction. No fraction was fitted. With Chisholm loading at the two endpoints of the frozen mass range, this fraction is 0.4663 at log mass 9 and 0.1707 at 11. The age ceiling permits 0.9986 and 0.1850 respectively. Thus the whole interval $0.17074<f<0.18502$ gives the negative low-mass and positive high-mass differences. At 11 the older episode already requires 13.73 Gyr at equality, making this endpoint example unrealistic for the nearby survey. At 10.5 the corresponding critical and maximum fractions are 0.2112 and 0.6982. The two branches at 9 and 10.5 coexist for a wider interval $0.21125<f<0.46633$.

These are fixed-mass two-point regression signs. They imply the same derivative signs somewhere along smooth connecting populations by the mean value theorem. To verify that such populations exist, interpolate $\ln\psi$, $\ln(1-f)$ and the log physical age $\ln T_{\rm old}$ linearly between the systems at each mass, with $f=0$ at the upper SFR. Every interpolated age stays below the ceiling. Set $q=G/(1-f)$. Substitution of $A\epsilon=a\psi G/M_\star$ in the old-age formula gives

$$
\frac{\ln(1+q)}{q}=(1-f)\frac{a\psi T_{\rm old}}{M_\star}.
$$

The right side stays strictly between zero and one by log interpolation. The left side decreases smoothly from one to zero with strictly negative derivative. A unique positive $q$ therefore fixes $G$ and $M_{\rm gas}=AM_\star/(aG)$ along this path. Take $A$ from the same wind law. This existence proof requires no change of local sign with stellar surface density. It leaves the prevalence of recent dilution and its SFR dependence unknown.

**What would select a mass?** Gas inventories constrain the exponential age moment. Oxygen responds to the first age moment. At minimum one needs the distribution of that second quantity conditional on gas and SFR, or a tested time-dependent supply law predicting it, plus effective net loading and supply composition on the same reservoir. An independent tracer of recent gas delivery or recycled oxygen must constrain those laws without using the sought oxygen slope. The absence of such information prevents a physical mass or scatter prediction for the nearby population.

## Reproduction

Run from this directory

    /opt/miniconda3/envs/ICRAR/bin/python -B -W error regulator.py

[Population](population.csv) gives the 1,008 grid evaluations. [Roots](roots.csv) gives every bracketed sign change at 0.1 dex sampling, with a second quadrature order for comparison. A tangent zero or a pair inside one grid cell could escape this search. [History bounds](history_bounds.csv) gives the feasible median pairs. [Checks](checks.csv) compares the chemistry integral against adaptive quadrature and checks the age inverse. Conditional integration uses 61 nodes per gas dimension and exact Gaussian density shifts. Across the three test masses 9, 10, 11 and all candidate roots, increasing to 91 nodes changes slopes by at most 0.00111 and scatter by 0.000023 dex. Re-solving the roots shifts log mass by at most 0.00071 dex. Halving the SFR step changes slopes by less than $5\times10^{-7}$. These are numerical checks. The larger physical uncertainties come from the history, the interpretation of wind rates and sample selection.
