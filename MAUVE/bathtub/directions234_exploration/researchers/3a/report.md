# Direction 3A · Can fluctuations locate the inversion?

**Equal atomic and molecular columns do not fix a chemical inversion.** A one-way regulator with independent fluctuations predicts no upward crossing if replenishment slows, supply loses coherence and the variance of efficiency relative to the molecular column stays constant or falls, at fixed efficiency coherence time. A gross formation model with rapid reverse loss gives a zero at $x=7.872$ **in the opposite direction to Paper I**. Here $x=\log_{10}[\Sigma_\star/(M_\odot\,{\rm kpc}^{-2})]$.

The numerical curves are conditional predictions using [fixed inputs](freeze.md). Neither closure measures the driver spectra in MAUVE. Two stationary populations can have identical joint snapshot distributions of supply, molecular column, efficiency, SFR and target abundance, yet opposite actual abundance–SFR rank signs.

## 1. What the instantaneous test measures

Use face-on columns, positive supply, prompt return into the molecular phase, fixed yield per locked mass, fixed supply oxygen mass fraction and losses carrying the reservoir composition. For $\Sigma_{\rm O}=Z_{\rm gas}\Sigma_{\rm H_2}$, the [Paper I equations](../../../../../further/paper1.tex#L509) and [December §§2–3](../../../20261219%20MAUVE%20Bathtub%20Model.md#L304) imply

$$
\begin{aligned}
\Sigma_{\rm H_2}\dot Z_{\rm gas}
&=\dot\Sigma_{\rm O}-Z_{\rm gas}\dot\Sigma_{\rm H_2}\\
&=y(1-R)\Sigma_{\rm SFR}+(Z_\Phi-Z_{\rm gas})\Sigma_\Phi,\\
Z^\dagger&=Z_\Phi+y(1-R)\Sigma_{\rm SFR}/\Sigma_\Phi,\\
\dot Z_{\rm gas}&=(Z^\dagger-Z_{\rm gas})\Sigma_\Phi/\Sigma_{\rm H_2}.
\end{aligned}
$$

Choose one stationary reference within a narrow stellar-density bin. Write $\tau=\bar\Sigma_{\rm H_2}/\bar\Sigma_\Phi$ for its replenishment time. Use the following dimensionless perturbations in the algebra.

$$
\begin{aligned}
s&=\delta\ln\Sigma_{\rm SFR},\quad p=\delta\ln\Sigma_\Phi,\quad
g=\delta\ln\Sigma_{\rm H_2},\quad e=-\delta\ln\tau_{\rm dep},\\
z&=\frac{\delta Z_{\rm gas}}{\bar Z_{\rm gas}-Z_\Phi},\qquad
z^\dagger=\frac{\delta Z^\dagger}{\bar Z_{\rm gas}-Z_\Phi}.
\end{aligned}
$$

The reference excess is positive. For an H I source $p=\delta\ln\Sigma_{\rm HI}-\delta\ln\tau_{\rm conv}$. Since $s=g+e$, first-order differentiation gives

$$
\begin{aligned}
z^\dagger&=s-p
=\delta\ln(\Sigma_{\rm H_2}/\Sigma_{\rm HI})+
\delta\ln\tau_{\rm conv}-\delta\ln\tau_{\rm dep},\\
\operatorname{Cov}(z^\dagger,s)&=\operatorname{Var}(s)-\operatorname{Cov}(p,s).
\end{aligned}
$$

The target covariance is negative exactly when $\rho_{ps}\sigma_p>\sigma_s$ for nonzero scatter. A large supply variance alone is insufficient. For dex inputs multiply each logarithmic perturbation by $\ln10$. The physical slope of $\log_{10}Z_{\rm gas}$ against $\log_{10}\Sigma_{\rm SFR}$ is $(1-Z_\Phi/\bar Z_{\rm gas})\operatorname{Cov}(z,s)/\operatorname{Var}(s)$ to this order. Its amplitude needs the oxygen contrast.

## 2. Chemical memory changes the criterion

For a general reference the extra linear term in $\delta\dot Z_{\rm gas}$ is $(\bar Z^\dagger-\bar Z_{\rm gas})(p-g)/\tau$. It vanishes at chemical stationarity. For a constant balanced reference and an arbitrary initial perturbation,

$$
\begin{aligned}
\tau\dot z&=s-p-z,\\
z(t)&=e^{-t/\tau}z(0)+
\int_0^t\frac{e^{-u/\tau}}{\tau}[s(t-u)-p(t-u)]\,du .
\end{aligned}
$$

An initial covariance $e^{-t/\tau}\operatorname{Cov}[z(0),s(t)]$ matters until it dies away. For the stationary ensemble take the long-history limit. Define $C_{fs}(u)=\operatorname{Cov}[f(t-u),s(t)]$. Positive $u$ places the first variable in the past. Then

$$
C_Z=\operatorname{Cov}(z,s)=\int_0^\infty\frac{e^{-u/\tau}}{\tau}
\left[C_{ss}(u)-C_{ps}(u)\right]du .
$$

The sign need not match today's target. This qualifies the sign-inheritance step after the [November convolution](../../../20251109%20The%20origin%20of%20correlation%20between%20metallicity%20and%20SFR.md#L169) and [Paper I Case II](../../../../../further/paper1.tex#L659). A positive kernel preserves a sign shared at every lag. Prompt mixing already produces this memory. Mixing and yield delays would add response functions.

### Gas continuity supplies an alternative test

Allow a well-mixed reverse loss $D=d\Sigma_{\rm H_2}$ in addition to consumption and feedback. Keep $d,\eta,R$ fixed within the bin. Define the fraction $c$ of mean supply balancing the SFR-linked sinks.

$$
\begin{aligned}
\dot\Sigma_{\rm H_2}&=\Sigma_\Phi-(1-R+\eta)\Sigma_{\rm SFR}-d\Sigma_{\rm H_2},\\
\frac{1}{\tau}&=\frac{1-R+\eta}{\bar\tau_{\rm dep}}+d,\qquad
c=\frac{(1-R+\eta)\tau}{\bar\tau_{\rm dep}}\in(0,1],\\
\tau \dot g&=p-cs-(1-c)g=p-g-ce .
\end{aligned}
$$

Here $\Sigma_\Phi$ is gross incoming molecular mass per area and time. Well-mixed export cancels in the abundance derivative even when it dominates the mass flux. The [August supply note, §§2, 5, 9](../../../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md#L102) explains why substituting net gain gives the wrong dilution. [Paper II](../../../../../further/paper2.tex#L543) uses an effective one-way transfer. Its declining atomic reservoir supplies no stationary reference. Our one-way branch uses its molecular sink law with a maintained donor. The gross branch adds a separate loss to an open medium. Rapidly recycled gas may violate the fixed-composition donor assumption.

Eliminating supply gives $s-p=(1-c)(s-g)-\tau\dot g$. Substitution gives

$$
\tau\frac{d(z+g)}{dt}+(z+g)=(1-c)s+cg .
$$

Therefore, with $K_\tau(u)=e^{-u/\tau}/\tau$ for $u\ge0$,

$$
\boxed{C_Z=\int_0^\infty K_\tau(u)
\left[(1-c)C_{ss}(u)+cC_{gs}(u)\right]du-C_{gs}(0).}
$$

In the one-way case a positive sign requires the weighted covariance of **past molecular gas with present SFR** to exceed today's gas–SFR covariance. This is a sufficient scalar comparison if $\tau$ is known. A lagged peak helps only if it contributes enough area. For $e=0$ the gas equals the SFR in fractional units, and stationarity gives $C_{gg}(u)\le C_{gg}(0)$. The actual covariance is strictly negative for nonconstant temporal power, whereas $\operatorname{Cov}(z^\dagger,s)=-\tau\operatorname{Cov}(\dot g,g)=0$. This control holds for any finite-variance supply spectrum.

## 3. What the missing fluctuations can change

Use real stationary processes with one-sided spectra integrating to variance. With angular frequency $\omega$, put $v=\omega\tau$ and $H=(1+iv)^{-1}$. Fourier components vary as $\exp(i\omega t)$. Then

$$
\widehat g=H(\widehat p-c\widehat e),\qquad
\widehat s=H\widehat p+(1-cH)\widehat e,\qquad
\widehat z=H[(H-1)\widehat p+(1-cH)\widehat e].
$$

Let $P_p,P_e$ be the power spectra and $J=\langle\widehat e\,\widehat p^*\rangle$ their cross-spectrum in the same normalization. Multiplying $\widehat z$ by $\widehat s^*$, using $H+H^*=2|H|^2$ and taking the real part gives the contribution per unit angular frequency

$$
\frac{[v^2+(1-c)^2]P_e-v^2P_p
+(1-v^2)[(1-c)\operatorname{Re}J-v\operatorname{Im}J]}{(1+v^2)^2}.
$$

At $c=1$ the in-phase cross term cancels. A delayed common driver enters through $\operatorname{Im}J$, with opposite weights either side of $\omega\tau=1$. Independent drivers then recover the [August FMR note, Eqs. 49–56](../../../20260831_FMR_Derivation_and_High_Mass_Inversion.md#L729), following [Wang & Lilly 2021, §§2.1–2.3](https://iopscience.iop.org/article/10.3847/1538-4357/abe413) and the [August model comparison, §§6, 9–10](../../../20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md#L523).

**Sharp bound at fixed marginal spectra.** Denote the integral for $J=0$ by $C_0$. Positive semidefiniteness requires $|J|\le\sqrt{P_eP_p}$. The complex cross coefficient is $(1-v^2)[(1-c)+iv]/(1+v^2)^2$. Align or anti-align $J$ with its complex conjugate at every frequency. Both choices give admissible joint spectra after conjugate reflection to negative frequencies. Hence

$$
|C_Z-C_0|\le \int_0^\infty
\frac{|1-v^2|\sqrt{(1-c)^2+v^2}}{(1+v^2)^2}
\sqrt{P_eP_p}\,d\omega .
$$

This bound allows arbitrary phase and coherence. A prescribed causal mechanism or measured joint moments can tighten it. Changing coherence at fixed driver spectra generally changes the molecular variance.

**Exact snapshot counterexample in the linear theory.** Use $c=1$ and two independent Gaussian sinusoidal modes at $v=1/2,2$. Each mode carries variance $1/2$ in each driver. Set $J_1=i h/4,\ J_2=-i h/4$ with $-1\le h\le1$. These spectral matrices have minimum eigenvalue at least $1/4$. Multiply all variances by a common arbitrarily small factor to stay in the linear regime. Since $v/(1+v^2)=0.4$ at both modes, the imaginary terms cancel in every simultaneous covariance of $(p,e,g,s,z^\dagger)$. In unscaled units $\operatorname{Var}p=\operatorname{Var}e=\operatorname{Var}g=\operatorname{Var}s=1$, $\operatorname{Cov}(p,e)=0$, $\operatorname{Cov}(p,g)=1/2$, $\operatorname{Cov}(e,g)=-1/2$, and $s=g+e,\ z^\dagger=s-p$. Gaussianity fixes the full one-time law. The abundance gives

$$
\operatorname{Cov}(z^\dagger,s)=0.5,\qquad
\operatorname{Var}z=0.32,\qquad \operatorname{Cov}(z,s)=-0.12h .
$$

The endpoint Spearman coefficients are $\mp0.203$ ([full moments](phase_witness.csv)). A smooth function $h(x)$ can place an upward zero anywhere by passing from positive to negative, or omit the crossing entirely. This is a possibility proof. The two modes do not assume measured cloud periods.

For continuous bivariate Gaussian residuals $\rho_{\rm S}=(6/\pi)\arcsin(\rho_{\rm Pearson}/2)$. Express the mean product of percentiles as the probability each standardized variate exceeds an independent standard normal draw. The differences have correlation $\rho_{\rm Pearson}/2$. The corresponding wedge of an isotropic normal pair has angle $\pi/2+\arcsin(\rho_{\rm Pearson}/2)$. Multiply its probability by 12 and subtract 3. Monotone abundance and SFR transformations preserve this rank sign within a homogeneous bin. Mixtures, age selection, H II cuts, clipping and shared line errors can violate the premise.

## 4. A conditional density prediction

For independent Ornstein–Uhlenbeck fluctuations with variance $V_i$ and correlation time $T_i$, the autocovariance is $V_i\exp(-|u|/T_i)$ and the one-sided power is $2V_iT_i/[\pi(1+\omega^2T_i^2)]$. Define $r_i=T_i/(T_i+\tau)$ for $i=p,e$, distinct from the phase ratio. Integrating the autocovariance against $K_\tau$ gives $\int |H|^2 P_i\,d\omega=V_i r_i$. Differentiate that integral with respect to $\ln\tau$ and multiply by $-1/2$ to obtain $\int v^2|H|^4P_i\,d\omega=V_i r_i(1-r_i)/2$. Subtract this result from the first to find $\int|H|^4P_i\,d\omega=V_i r_i(1+r_i)/2$.

Let $B=\operatorname{Var}(g)$ and $q=V_e/B$. Squaring the gas response gives $B=V_p r_p+c^2V_e r_e$. Thus $V_p/B=(1-c^2q r_e)/r_p$, which must be positive for this experiment. Squaring the SFR response and using the integrals gives

$$
\begin{aligned}
\frac{\operatorname{Var}(s)}B&=1+q(1-2cr_e),\\
\frac{\operatorname{Cov}(p,s)}B&=1-c^2 q r_e,\\
\frac{\operatorname{Cov}(z^\dagger,s)}B&=q[1-(2c-c^2)r_e],\\
\frac{\operatorname{Cov}(g,s)}B&=1-c q r_e,\\
\frac{2 C_Z}B
&=q r_e[(1-r_e)+(1-c)^2(1+r_e)]
-(1-c^2q r_e)(1-r_p).
\end{aligned}
$$

The target is positive for nonzero efficiency variance and finite positive times. The actual covariance changes sign when

$$
q=q_{\rm crit}=
\frac{1-r_p}{r_e[(1-r_e)+(1-c)^2(1+r_e)+c^2(1-r_p)]}.
$$

**One-way restriction.** At $c=1$ this becomes

$$
C_Z>0\quad\Longleftrightarrow\quad
q>\frac{(\tau+T_e)^2}{T_e(2\tau+T_e+T_p)} .
$$

At fixed $T_e$, the derivative of the threshold with respect to $\tau$ is $2(\tau+T_e)(\tau+T_p)/[T_e(2\tau+T_e+T_p)^2]>0$ and its derivative with respect to $T_p$ is negative. Therefore a nondecreasing replenishment time, nonincreasing supply coherence and nonincreasing $q$ exclude an upward crossing. This conclusion is independent of numerical normalization. A simple upward root requires $d\ln q/dx>d\ln q_{\rm crit}/dx$ there. A small error in $\ln(q/q_{\rm crit})$ shifts the root by minus that error divided by this slope difference. A nearly tangent zero is unstable.

### External inputs and hypotheses

* [Leroy et al. 2008, Table 5, Eqs. 33–35, §§4.2.2, 5.2, 6](https://arxiv.org/pdf/0810.2556#page=23) give 800 pc spiral relations. Use $r=\bar\Sigma_{\rm H_2}/\bar\Sigma_{\rm HI}=10^{x-6}/81$, $\bar\Sigma_{\rm HI}=7\,M_\odot\,{\rm pc}^{-2}$ from half the transition gas column and $\bar\tau_{\rm dep}=1.905$ Gyr. Both phases include helium. Holding H I constant away from equality is an approximation. At fixed velocity dispersion midplane density scales as pressure. Their $r\propto P^{0.8}$ gives $T_p\propto P^{-1/2}\propto r^{-0.625}$ if supply coherence follows the disc free-fall time. Normalize to $42$ Myr at equality. Alternatively try their orbital scale $180r^{-1/2}$ Myr. Equal columns mark $x=6+\log_{10}81$, and the intergalaxy scatter is 0.15 dex. No covariance equation singles out $r=1$.
* [Zaragoza-Cardiel et al. 2020, Eqs. 5–6](https://academic.oup.com/mnras/article/499/1/1172/5910517) infer $\log_{10}(1+\eta)=3.2-0.32x$, $R=0.27$ from a 500 pc gas model. Applying these to a prompt molecular sink assumes the gas phase and return times agree. For one-way balance, $\tau=\bar\tau_{\rm dep}/(1-R+\eta)$ and $\tau_{\rm conv}=\tau/r$. The phase ratio cancels out of $\tau$ at fixed depletion and loading. The imposed decrease of $\eta$ makes $\tau$ increase.
* For gross supply use [Bialy et al. 2025, Eqs. 10–12 and §4](https://arxiv.org/html/2408.06416v2#S2.SS2.SSS2) **only at the mean**. The rate is $1/\tau_{\rm conv}=2\langle R_dn\rangle_{\rm HI}=4\times10^{-16} N_{21}^{1.3}\ {\rm s}^{-1}$ where $N_{21}=(\bar\Sigma_{\rm HI}+\bar\Sigma_{\rm H_2})/(1.36m_{\rm H}10^{21}\,{\rm cm}^{-2})$ after converting columns to cgs. Two H nuclei enter each molecule. Then $\tau=r\tau_{\rm conv}$ and $d=1/\tau-(1-R+\eta)/\bar\tau_{\rm dep}$. The nonlinear cloud law is simulation-based. A disc average loses the atomic-density weighting and sub-beam covariance. Holding $\Sigma_{\rm HI}$ fixed gives $\tau\propto r/(1+r)^{1.3}$, rising until $r=1/0.3$ and declining thereafter. Using this law for fluctuations too would couple $p$ to $g$ and require new joint statistics.
* [Kim et al. 2022, §§4.1–4.2](https://arxiv.org/pdf/2206.09857#page=7) motivate trying $T_e=16$ Myr with 11–22 Myr alternatives. The CO visibility and Hα overlap times constrain tracer phases. Equating the former with an efficiency correlation time is a hypothesis. The $12.8$ Myr delay test uses the difference of mean durations. The [August supply note, §7.3](../../../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md#L492) explains why a visibility lifetime cannot fix a molecular residence time.
* [Pessa et al. 2021, Table 3](https://arxiv.org/pdf/2104.09536#page=10) motivate $q=(0.41/0.34)^2=1.454$ using the ratio of resolved SFR–molecular and molecular–stellar scatter at 100 pc. Slopes, masks, conditions and errors differ. Neither scatter measures its temporal driver. Only the ratio enters, with an arbitrary small variance scale. At $x=9$ one-way free-fall needs $V_p/B=118$. Using a literal 0.34 dex gas scatter would invalidate linearization. [Pessa et al. 2022, p. 7](https://arxiv.org/pdf/2203.11971#page=7) give 150 pc conditional molecular slopes of 0.83–1.01 across environments. All four baseline slopes $1-cqr_e$ lie inside that range. This static check cannot identify the chemical sign.

The grid extrapolates between scales and populations. The ends extend weakly constrained column, feedback and clock laws away from the spiral transition. Leroy uses Kroupa-based 3.6 μm masses ([Appendix C](https://arxiv.org/pdf/0810.2556#page=37)), while [Paper I](../../../../../further/paper1.tex#L239) uses Chabrier-based optical masses and a finite-thickness inclination correction. No offset has been fitted. Stationarity over many replenishment times is especially uncertain when $\tau$ is hundreds of Myr and observed patches live for tens of Myr.

## 5. Numerical result and held-out comparison

Entries below are normalized by $B$. Values at $x=7.5$ and $8$ are comparisons after the input freeze. Downward means positive to negative as stellar density rises.

| Supply and clock | $\tau$ at 7.5, 8 in Myr | Target at 7.5, 8 | Actual at 7.5, 8 | $q_{\rm crit}$ at 7.5, 8 | Zero over 7–9 |
|---|---:|---:|---:|---:|---|
| One-way, free-fall | 315, 465 | 1.384, 1.406 | −0.342, −0.418 | 9.50, 14.72 | Always negative |
| One-way, orbital | 315, 465 | 1.384, 1.406 | −0.210, −0.330 | 7.34, 13.05 | Always negative |
| Gross, free-fall | 35.8, 61.1 | 1.358, 1.380 | +0.226, −0.054 | 0.604, 1.756 | 7.872 downward |
| Gross, orbital | 35.8, 61.1 | 1.358, 1.380 | +0.331, +0.121 | 0.208, 0.773 | Always positive |

The [baseline table](baseline.csv) includes both terms of the target, both magnitudes of the actual difference and conditional Gaussian ranks. At $x=8$ the sharp intervals allowing arbitrary cross-spectra at original marginal powers are $[-0.735,-0.100]$ and $[-0.516,-0.143]$ for one-way free-fall and orbital, versus $[-0.510,0.403]$ and $[-0.243,0.484]$ for gross. A timing change alone cannot produce the positive branch at that density for these one-way powers. This additional bound uses the locked inputs with the original $B$ retained as the unit.

**Sensitivity.** The [one-at-a-time trials](sensitivity.csv) are alternatives without a probability prior. With gross free-fall, changing the transition gas column from 14 to 8 or 20 moves the first downward root to 7.424 or 8.562. The latter also gives an upward root at 8.887. Doubling the gross rate removes the zero. For 11 and 22 Myr efficiency clocks the downward roots are 7.726 and 8.041. These shifts and losses of roots make a symmetric error bar inappropriate. None of the 72 curves has an upward zero detected at 7.5–8.

**Timing.** At fixed driver powers, correlate the white noise inputs by $0,\pm0.5$ and optionally shift the efficiency process later by 12.8 Myr. In addition to instantaneous SFR try a 4.32 Myr trailing mean, motivated by the continuum-subtracted Hα timescale of [Haydon et al. 2020, Eq. 10](https://arxiv.org/pdf/1810.10897#page=11). The top-hat and shifts are illustrative. The [timing curves](lag_roots.csv) retain negative one-way signs. Gross free-fall downward roots span 7.638–8.184. For independent drivers, smoothing the SFR moves the root from 7.872 to 7.982. A delay here shifts efficiency relative to supply, while the molecular and chemical equations retain their causal response. [Lagged values](lags.csv) use the original variance normalization.

**Observation.** [Paper I, residual definitions and ensemble curve](../../../../../further/paper1.tex#L493) reports a clipped H II spaxel ensemble of 13 galaxies excluding NGC 4383. The residual rank rises from about $-0.35$ near $x=7$ to about $+0.3$ above 8. Both O3N2 prescriptions give an upward inversion at 7.5–8, with [other diagnostics less consistent](../../../../../further/paper1.tex#L747). No baseline accounts for this ordered sequence. Spatial sampling, finite bin width, mixing galaxies, phase selection, shared Hα and excitation can affect ranks. The [Direction 1 discussion](../../../direction1_consolidation/discussion.md) documents the diagnostic ambiguity. These predictions address physical oxygen fractions under conditional sampling. No new measurement or calibration enters.

**Decisive new constraint.** In each stellar-density bin identify the gross turnover time and fraction $c$ of SFR-linked losses independently. The weighted gas–SFR lag excess in §2 is then sufficient for one-way supply. Gross cycling additionally needs the weighted SFR autocovariance. An alternative within the independent-driver family is a common-mask, error-corrected $q(x)$ with both coherence times. A contemporaneous phase ratio or gas slope alone cannot separate the histories. To apply the result to Paper I, test the same selection and rank statistic on the tracer response, including galaxy weights and covariance of line errors.

## 6. Reproduce

From this directory run the following command.

~~~sh
OPENBLAS_NUM_THREADS=1 /opt/miniconda3/envs/ICRAR/bin/python route_a.py
~~~

[The script](route_a.py) uses NumPy 2.2.6 and SciPy 1.15.2 here. It regenerates five CSVs in this directory. The baseline grid has 0.01 dex spacing. Sensitivity and delayed sign scans use 0.001 and 0.02 dex brackets refined with Brent's method. A grid could miss tangencies or unresolved pairs. For independent curves, a six-state continuous Lyapunov solve checks the analytic moments. For time shifts the code evaluates the stationary lag covariance $\exp(Au)P$ for $u\ge0$ and its transposed reflection for $u<0$, with $A$ the drift and $P$ the simultaneous covariance. Integration over the SFR window uses the matrix exponential primitive. Independent spectral quadrature checks the correlated, delayed and smoothed result at $x=8$ for all four branches to $10^{-7}$ absolute tolerance. Direct complex products check the spectral cross term. The counterexample checks positivity and equality of all current nonchemical moments. These tests do not establish that the assumed driver laws hold for MAUVE.
