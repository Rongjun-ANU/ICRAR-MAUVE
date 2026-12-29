# What sets the resolved metallicity–SFR inversion density?

### Direction 3  /  Chemical memory, gas histories and the measured ranks

**Supply fluctuations can drive a negative branch and efficiency fluctuations can drive a positive one.** The sign depends on which fluctuations survive the response time of the gas. A second route works during finite episodes at fixed efficiency. The two routes share their conservation laws but make different assumptions about the population. Neither gives a robust, independently normalized density for the upward crossing.

## 1   The quantity to predict

Let $x=\log_{10}[\Sigma_\star/(M_\odot\,{\rm kpc}^{-2})]$. [Paper I, §§3–5](https://arxiv.org/html/2605.31412v1#S3) reports a change from negative to positive Spearman correlation between residual nebular oxygen abundance and residual log SFR surface density. The comparison range is $x=7.5$–$8.0$. Figure 5 pools spaxels. Its residuals differ from a time derivative, a slope in linear oxygen fraction and an equal-galaxy average.

Use molecular column $G=\Sigma_{\rm H_2}$, SFR surface density $S$, input $\Phi=\Sigma_\Phi$, efficiency $\epsilon=S/G$ and gas oxygen fraction $Z$. The input fraction is $Z_\Phi$, the loss per unit SFR is $a=1-R+\eta$, and the oxygen yield per mass locked is $y$. With one-way input and mixed losses, Direction 2 gives

$$
\dot G=\Phi-aS,\qquad
G\dot Z=y(1-R)S-(Z-Z_\Phi)\Phi.
\tag{1}
$$

For positive input, the abundance that would make $\dot Z=0$ **now** is

$$
Z^\dagger=Z_\Phi+y(1-R)\frac S\Phi,\qquad
\dot Z=\frac{\Phi}{G}(Z^\dagger-Z).
\tag{2}
$$

A large $S/\Phi$ raises the target. A current abundance above the target still falls. The response time $G/\Phi$ already arises with instantaneous injection and mixing. Additional delays require extra physics.

### What would define a scale?

Neither equation contains $\Sigma_\star$. Under any relabelling $x\mapsto x+c$ of a family of solutions, the chemical and gas equations still hold. A numerical prediction needs at least one independently normalized relation to break this freedom. The stronger question is whether such a relation also specifies the time statistics and the selected ranks.

<!-- page -->

## 2   Route A  /  The target and the gas

Compare small fluctuations around positive reference values within a narrow stellar-density interval. Lowercase $s,p,g,e$ denote residuals of $\ln S,\ln\Phi,\ln G,\ln\epsilon$, so $s=g+e$. Hold yield, return and input abundance fixed. Differentiating (2) gives

$$
\begin{aligned}
\frac{\delta Z^\dagger}{\bar Z^\dagger-Z_\Phi}&=s-p,\\
\frac{\operatorname{Cov}(\delta Z^\dagger,s)}{\bar Z^\dagger-Z_\Phi}
&=\operatorname{Var}(s)-\operatorname{Cov}(p,s).
\end{aligned}\tag{3}
$$

Use $\ln(10)$ times a dex fluctuation on the first line. A negative target correlation requires $\rho_{ps}\sigma_p>\sigma_s$ for nonzero scatter. Large supply variance alone is insufficient.

At a common stationary reference $\bar\Phi=a\bar S$, $\bar Z=\bar Z^\dagger$ and the excess $K=\bar Z-Z_\Phi=y(1-R)/a$ is positive. Define $z=\delta Z/K$ and $\tau=\bar G/\bar\Phi=1/(a\bar\epsilon)$. The perturbation to $\Phi/G$ multiplies a vanishing reference difference in (2). To first order,

$$
\tau\dot g=p-s,\qquad \tau\dot z+z=s-p .
\tag{4}
$$

Off chemical balance one must retain $(p-g)(\bar Z^\dagger-\bar Z)$ on the right of the dimensional perturbation equation for $\tau\delta\dot Z$. The solution of (4) is

$$
z(t)=e^{-t/\tau}z(0)+
\int_0^t\frac{e^{-u/\tau}}{\tau}\,[s(t-u)-p(t-u)]\,du.
\tag{5}
$$

Define $C_{fs}(u)=\operatorname{Cov}[f(t-u),s(t)]$. After transients in a stationary ensemble,

$$
\boxed{\operatorname{Cov}(z,s)=
\int_0^\infty\frac{e^{-u/\tau}}{\tau}
    [C_{ss}(u)-C_{ps}(u)]\,du.}
\tag{6}
$$

A delayed response of star formation can raise the second term at positive lookback. The abundance can then be anticorrelated with SFR while the instantaneous target is positively correlated. Sign inheritance in Paper I Case II needs an additional condition on the lag covariances.

<!-- page -->

## 3   A sign test without a supply map

Gas continuity gives $s-p=-\tau\dot g$. Insert this into (5) and integrate by parts after transients. The boundary term at zero lag is $-g(t)$, so

$$
\begin{aligned}
z(t)&=\int_0^\infty \frac{e^{-u/\tau}}{\tau}g(t-u)\,du-g(t),\\
\operatorname{Cov}(z,s)&=\int_0^\infty\frac{e^{-u/\tau}}{\tau} C_{gs}(u)\,du-C_{gs}(0).
\end{aligned}\tag{7}
$$

For a positive branch, past molecular gas must on average track today's star formation better than present gas does. A single ALMA–MUSE comparison gives only the second term.

There is a stronger, directly falsifiable constraint. Add the two equations in (4). The result is $\tau(\dot g+\dot z)=-z$. Multiply by $g+z$ and average. Stationarity makes the derivative of $\mathbb E[(g+z)^2]$ vanish, and $\mathbb E[z]=0$. Therefore

$$
\begin{aligned}
\operatorname{Cov}(z,g)&=-\operatorname{Var}(z),\\
\operatorname{Cov}(z,s)&=\operatorname{Cov}(z,e)-\operatorname{Var}(z).
\end{aligned}\tag{8}
$$

This identity requires no independence between drivers. At fixed efficiency a nontrivial chemical response gives a negative covariance. A positive one requires $\sigma_e>\sigma_z$ and $\rho_{ze}>\sigma_z/\sigma_e$. Measurement error in abundance inflates its variance. Inferring $e$ with an oxygen-dependent CO factor can create the required covariance artificially.

### An exact check at finite amplitude

Let $U=G(Z-Z_\Phi)/K$, as in Direction 2. Equation (15) there gives $\dot U=a\epsilon(G-U)$. Stationarity of $U$ and $U^2$ gives $\mathbb E[S(Z-Z_\Phi-K)]=0$ and $\mathbb E[\epsilon U(G-U)]=0$. With SFR weights,

$$
\begin{aligned}
\operatorname{Cov}_{S}(Z,G)
 &=K\frac{\mathbb E[\epsilon G(U-G)]}{\mathbb E[S]}\\
 &=-K\frac{\mathbb E[\epsilon(G-U)^2]}{\mathbb E[S]}\le0 .
\end{aligned}\tag{9}
$$

The last line follows by writing $G=U+(G-U)$. This uses linear abundances and SFR weights. It is a distinct observational test from the unweighted rank measurement.

<!-- page -->

## 4   Which fluctuations survive chemical memory?

For a Fourier component varying as $e^{i\omega t}$, define $v=\omega\tau$ and $H=(1+iv)^{-1}$. Equation (4) gives, successively,

$$
\begin{aligned}
\widehat g&=H(\widehat p-\widehat e),\\
\widehat s&=H\widehat p+(1-H)\widehat e,\\
\widehat z&=iv H^2(\widehat e-\widehat p).
\end{aligned}\tag{10}
$$

Let $P_p,P_e$ be one-sided spectra integrating to the respective variances and $J$ the cross-spectrum of efficiency with conjugate supply. Taking the real part of $\widehat z\,\widehat s^*$ and averaging gives

$$
\operatorname{Cov}(z,s)=
\int_0^\infty\frac{v^2(P_e-P_p)+v(v^2-1)\operatorname{Im}J}
{(1+v^2)^2}\,d\omega .
\tag{11}
$$

For independent drivers the weight peaks at $v=1$. Slow changes allow adjustment, rapid ones leave little chemical response. This extends the periodic calculations of [Wang & Lilly, §§2.1–2.3](https://arxiv.org/pdf/2009.01935) and the August FMR note, equations 49–56. A delay enters through the imaginary part. For example, delaying an otherwise common efficiency input by $d$ gives a factor $e^{-i\omega d}$.

### Even a perfect instantaneous supply map can fail

Use independent Gaussian modes at $v=1/2,2$ with equal marginal power $1/2$ per driver per mode. Set $J=ih/4$ at the first and $J=-ih/4$ at the second for $-1\le h\le1$. Each spectral matrix has positive eigenvalues $1/2\pm h/4$. Overall variances may be scaled down together for linearity.

The contributions to same-time gas cross moments cancel because $v/(1+v^2)$ is the same at both frequencies. With the stated normalization, $p,e,g,s$ all have unit variance, $\operatorname{Cov}(p,e)=0$, $\operatorname{Cov}(g,p)=1/2$ and $\operatorname{Cov}(g,e)=-1/2$. Thus their full one-time Gaussian law is unchanged. Yet (11) gives

$$
\operatorname{Cov}(z,s)=-0.12h,\qquad \operatorname{Var}(z)=0.32 .
\tag{12}
$$

Both endpoints have positive target covariance 0.5. Their population Spearman coefficients for actual abundance and SFR are opposite, $+0.203$ and $-0.203$. Direction 2's mean supply cannot determine the missing temporal phase.

<!-- page -->

## 5   An observable conditional prediction

Suppose the two drivers are independent with exponential autocovariances $V_i e^{-|u|/T_i}$ for $i=p,e$. These correlation times describe supply and efficiency fluctuations. Put $r_i=T_i/(T_i+\tau)$. Integrating the autocovariance with the exponential response gives $\int |H|^2P_i\,d\omega=V_i r_i$. Differentiating with respect to $\ln\tau$ gives

$$
\int \frac{v^2 P_i}{(1+v^2)^2}\,d\omega
=-\frac12\frac{d(V_i r_i)}{d\ln\tau}
=\frac12 V_i r_i(1-r_i).
$$

This evaluates (11). The gas and efficiency covariance matrix also follows from (10) since $\operatorname{Re}H=|H|^2$. Hence

$$
\begin{aligned}
2\operatorname{Cov}(z,s)&=V_e r_e(1-r_e)-V_p r_p(1-r_p),\\
\operatorname{Cov}(g,s)&=V_p r_p,\qquad
\operatorname{Cov}(g,e)=-V_e r_e .
\end{aligned}\tag{13}
$$

**Only one correlation-time ratio still needs to be supplied** if the noise-corrected gas and SFR covariance matrix is available and this model holds. Set $e=s-g$ and infer $r_e=-\operatorname{Cov}(g,e)/\operatorname{Var}(e)$ for nonzero variance. With $C=\operatorname{Cov}(g,s)>0$ and $D=V_e r_e(1-r_e)$,

$$
\operatorname{Cov}(z,s)>0
\quad\Longleftrightarrow\quad
\frac{T_p}{\tau}>\frac{C}{D}-1
\quad(D>0).
\tag{14}
$$

If $D\ge C$ the sign is positive for every finite positive $T_p$. If $D=0$ it is negative for $C>0$. Values $r_e\notin[0,1]$ or $C<0$ reject this model. The same CO error enters $g$ and $e$ with opposite signs. It must be removed before inferring $r_e$.

### A controlled ambiguity

Take $T_e/\tau=V_e=1$. Pairs $(T_p/\tau,V_p)=(1,2)$ and $(9,10/9)$ both give $\operatorname{Var}(g)=\operatorname{Var}(s)=1.5$ and $C=1$. The two actual covariances are $-0.125$ and $+0.075$. Solving the stationary covariance equations directly verifies both. This missing clock alone suffices to reverse the sign even under independence.

<!-- page -->

## 6   Does phase balance set the density?

Use the measured spiral-disc relation of [Leroy et al. 2008, §5.2 and equation 33](https://arxiv.org/pdf/0810.2556#page=27). In units of $M_\odot\,{\rm pc}^{-2}$ take $R_{\rm mol}=\bar G/\bar\Sigma_{\rm HI}\simeq\Sigma_\star/81$, with transition scatter 25. Their mean molecular efficiency is $(5.25\pm2.5)10^{-10}$ per year. These inputs refer to substantially coarser scales than Paper I.

If atomic input balances molecular losses, $\bar\Sigma_{\rm HI}/\tau_{\rm conv}=\bar G/\tau$. Identify $T_p=\tau_{\rm conv}=\tau/R_{\rm mol}$ as would occur for a linearly relaxing atomic donor under short-correlated forcing. Try $T_e=16$ Myr, the mean CO visibility time from [Kim et al. 2022, §4.1](https://arxiv.org/pdf/2206.09857#page=7). Its central range is 11–22 Myr. Both clock identifications are hypotheses.

Define $W(u)=u/[2(1+u)^2]$ and $d=(V_e/V_p)W(T_e/\tau)$. Substitution in (13) gives

$$
\frac{\operatorname{Cov}(z,s)}{V_p}=d-W(R_{\rm mol}),
\qquad W(u)=W(1/u).
\tag{15}
$$

For constant $\tau$ and variance ratio the phase transition **maximizes the negative contribution**. It is a minimum in covariance, generally distinct from a zero. For $0<d<1/8$ there are two formal roots,

$$
R_{\pm}=\frac{1-4d\pm\sqrt{1-8d}}{4d},\qquad
\Sigma_{\star,\pm}=\Sigma_t R_\pm.
\tag{16}
$$

The larger root crosses upward. At equality $d=1/8$ the curve merely touches zero. Above it the response is positive throughout.

| Efficiency / supply rms | Downward $x$ | Upward $x$ |
|---:|---:|---:|
| 0.5 | 5.225 | 10.592 |
| 1 | 5.833 | 9.984 |
| 2 | 6.458 | 9.359 |
| 4 | 7.178 | 8.639 |
| 8 | None | None |

These are formal extrapolations for $a=1$, with $T_e/\tau=0.0084$. The equal-amplitude trial fails to predict the observed upward turn. The critical rms ratio is 5.50. Neither cloud lifetimes nor phase balance fix it or the actual ratio in a given population.

<!-- page -->

## 7   A second closure with stellar feedback

A separate test holds the efficiency-to-gas variance ratio $Q=V_e/\operatorname{Var}(g)$ fixed instead of the driver ratio. With one-way input, $\operatorname{Var}(g)=V_pr_p+V_er_e$. Substitute $V_pr_p=\operatorname{Var}(g)-V_e r_e$ into (13) and solve for a positive sign,

$$
Q>\frac{1-r_p}{r_e(2-r_e-r_p)}
=\frac{(\tau+T_e)^2}{T_e(2\tau+T_e+T_p)}.
\tag{17}
$$

At fixed $T_e$ the threshold increases with $\tau$ and decreases with $T_p$. If weaker feedback lengthens replenishment while faster dynamics shortens supply coherence, a constant or falling $Q$ **cannot give an upward crossing**. This conclusion holds for that whole class of one-way models.

### Independent inputs and where the extrapolations enter

Use $\log_{10}(1+\eta)=3.2-0.32x$ and $R=0.27$ from [Zaragoza-Cardiel et al. 2020, equations 5–6](https://www.inaoep.mx/~itziar/papers/2020ZaragozaCardiel.pdf#page=5), transferring a 500 pc regulator relation to molecular loss. The quoted coefficient errors in equation 6 are 0.3 and 0.03. Try $T_p=42R_{\rm mol}^{-1/1.6}$ or $180R_{\rm mol}^{-1/2}$ Myr using the pressure and orbital relations of [Leroy et al., Table 5 and equations 34–35](https://arxiv.org/pdf/0810.2556#page=23). The first uses free fall at fixed gas velocity dispersion. These are alternative dynamical clocks. Use $Q=(0.41/0.34)^2=1.454$ as a trial from [Pessa et al. 2021, Table 3](https://arxiv.org/pdf/2104.09536#page=10). The two reported scatters refer to different fitted relations. Their ratio is a proxy, not a measured driver law.

### Allow rapid return from the molecular phase

Let $c=a\bar S/\bar\Phi$ be the fraction of gross input removed with star formation. Assign the rest to mixed export proportional to $G$, maintaining a donor of fixed composition. Now $\tau=\bar G/\bar\Phi$, $K=y(1-R)\bar S/\bar\Phi$ and $\tau\dot g=p-g-ce$. Equation (4) for $z$ is unchanged. Try $\tau=R_{\rm mol}\tau_{\rm conv}$ with $\tau_{\rm conv}^{-1}=4\,10^{-16} N_{21}^{1.3}\,{\rm s}^{-1}$, extrapolating [Bialy et al., equations 10–12](https://arxiv.org/html/2408.06416v2#S2.SS2.SSS2) to a mean column. Here $N_{21}$ counts H nuclei in $10^{21}\,{\rm cm}^{-2}$ using $\bar\Sigma_{\rm HI}=7\,M_\odot\,{\rm pc}^{-2}$ and a helium factor of 1.36.

<!-- page -->

## 8   The direction of the crossing matters

Replace $H(\widehat p-\widehat e)$ by $H(\widehat p-c\widehat e)$ in (10). Then $\widehat s=H\widehat p+(1-cH)\widehat e$ and $\widehat z=H(\widehat s-\widehat p)$. For independent drivers the extra term in (11) is $(1-c)^2 P_e/(1+v^2)^2$. Using $\int |H|^4P_e\,d\omega=V_e r_e(1+r_e)/2$ gives

$$
\frac{2\operatorname{Cov}(z,s)}{\operatorname{Var}(g)}
=Q r_e[1-r_e+(1-c)^2(1+r_e)]
 -(1-c^2 Q r_e)(1-r_p).
\tag{18}
$$

Require $0<c\le1$ and $1-c^2 Qr_e>0$. The second condition keeps the inferred supply variance positive.

![The two independent clock tests](../figures/clocks.png)

**Figure 1.** Left, equation (15) with three fixed rms ratios. Right, the dynamical clocks with one-way transfer (net equals gross) and rapid gross cycling. Shading marks the Paper I range, reserved for comparison. The ordinate normalizations differ.

| Transfer and clock | Target at $x=8$ | Actual at $x=8$ | Sign over $7\le x\le9$ |
|---|---:|---:|---|
| One-way, free fall | 1.406 | $-0.418$ | Negative |
| One-way, orbit | 1.406 | $-0.330$ | Negative |
| Gross, free fall | 1.380 | $-0.054$ | Down through 7.872 |
| Gross, orbit | 1.380 | $+0.121$ | Positive |

Covariances here use gas variance units. At the gross free-fall zero only about 13% of the loss tracks SFR. Changing the efficiency clock to 11 or 22 Myr moves the **downward** zero to 7.726 or 8.041. Doubling the formation rate removes it. A plausible dimensional density scale has entered the calculation, but the sign sequence fails. The 7.872 result cannot be used as a local threshold for Direction 4.

Could a delay rescue the one-way trials? Keep both driver spectra and vary their phase and coherence. Taking $|\operatorname{Im}J|\le\sqrt{P_pP_e}$ with either sign at each frequency in (11) bounds the covariance at $x=8$ by $[-0.735,-0.100]$ for free fall and $[-0.516,-0.143]$ for an orbit, in the original gas variance units. Both remain negative.

<!-- page -->

## 9   Route B  /  What determines a rank reversal?

Return to a finite interval with surviving initial and subsequently supplied columns $A X$ and $B Y$, respectively. Here $A,B>0$ are typical columns and $X,Y>0$ are fluctuations. Put $k=A/B$ on this page and the next. Require common endpoints $Z_{\rm r}>Z_{\rm s}$. Equation (4) of Direction 2 gives

$$
Z=Z_{\rm s}+(Z_{\rm r}-Z_{\rm s})\frac{kX}{kX+Y},
\qquad S=\frac{B}{\tau_{\rm dep}}(kX+Y).
\tag{19}
$$

Increasing retained gas alone raises both quantities. Adding later gas alone raises SFR and reduces oxygen. Abundance ranks are exactly those of $X/Y$, however large the fluctuations.

### Symmetric fluctuations

Assume that after selection the law of $(X,Y)$ is invariant to swapping its entries and that the depletion time is common. The centred percentile of $X/Y$ changes sign under the swap. The paired SFR difference is $B(k-1)(X-Y)/\tau_{\rm dep}$. Pair each rank product with its swapped partner. The centred abundance rank has the sign of $X-Y$ and the SFR rank difference has the sign of $(k-1)(X-Y)$. Thus for continuous nondegenerate ranks,

$$
\operatorname{sign}\rho_{\rm S}=\operatorname{sign}(k-1).
\tag{20}
$$

This verifies the December argument. It does not require independent factors.

### Without symmetry the sign still moves in one direction

Let $U,V$ now denote the population mid-percentiles of $X/Y$ and $S$. Take an independent draw marked with a prime, and write $\Delta$ for first minus second. Since $\mathbb E[\operatorname{sgn}(\Delta S)\mid S]=2V-1$, symmetrizing gives

$$
4\operatorname{Cov}(U,V)=
\mathbb E\!\left[(U-U')\operatorname{sgn}
 \left\{k\Delta(X/\tau_{\rm dep})+\Delta(Y/\tau_{\rm dep})\right\}\right].
\tag{21}
$$

When the two differences agree in sign, the summand is fixed. When they oppose, $U-U'$ has the sign of the first difference or is zero. Every switch increases the numerator. Even varying depletion times are allowed **for a fixed selected joint law**. The sign can pass from negative to positive at most once, possibly through a zero interval. Changing the sample with $k$ removes this guarantee.

<!-- page -->

## 10   Unequal scatter, dependence and selection

Take a nonsingular joint Gaussian distribution of $\ln X,\ln Y$ with zero means, standard deviations $a_X,a_Y$ and covariance $c_{XY}$. Keep depletion fixed. Let $D=\ln X-\ln Y$. Conditional Gaussian regression gives

$$
\ln S={\rm const}+\frac{c_{XY}-a_Y^2}{a_X^2+a_Y^2-2c_{XY}}D
           +\ln(1+ke^D)+\xi ,
\tag{22}
$$

where $\xi$ is Gaussian independent of $D$. In the limits $k\to0,\infty$, SFR ranks approach those of $Y,X$. Their signs against $D$ are those of $c_{XY}-a_Y^2$ and $a_X^2-c_{XY}$. The distribution has positive density on open sets of opposing pairs switching inside every positive interval of $k$. Equation (21) is then strictly increasing. A unique finite zero exists exactly when

$$
c_{XY}<\min(a_X^2,a_Y^2).
\tag{23}
$$

Condition on two values of $D$. The probability that the first SFR is larger follows from their deterministic difference in (22) divided by $\sqrt{2}\,\sigma_\xi$ through a normal CDF. Integrating (21) by Gaussian quadrature gives the following typical-column ratios at the zero for $a_X=0.55$.

| $a_Y$ | Log correlation | Critical $k$ | Small-scatter estimate |
|---:|---:|---:|---:|
| 0.55 | 0 | 1.000 | 1.000 |
| 0.99 | $-0.5$ | 2.619 | 2.179 |
| 0.99 | 0 | 4.056 | 3.240 |
| 0.99 | 0.5 | 30.791 | 23.400 |
| 0.99 | 0.8 | None | None |

The last column linearizes $\ln(kX+Y)$ and gives $(a_Y^2-c_{XY})/(a_X^2-c_{XY})$ when positive. A zero near equality is fragile.

### Selection alone can reverse the rank

Set $k=2$, $B=\tau_{\rm dep}=1$ in consistent units. Give equal weights to $(2,1),(1,2),(4,3),(3,4)$. With common ordered endpoints, $\rho_{\rm S}=+0.4$. Selecting $S>4.5$ leaves three points and $\rho_{\rm S}=-0.5$. Similarly, if the second region's two endpoints are each richer by 0.002 than the first pair's $(0.008,0.004)$, its abundance becomes 0.008 instead of 0.006 and exceeds the first region's 0.0072. Ratio ranking then fails.

<!-- page -->

## 11   Can the two explanations describe the same ensemble?

Equations (1) and (19) can describe the same time evolution. The decomposition in (19) integrates the input and retains an initial condition. In (5) the initial abundance appears explicitly. Long stationary averaging discards its independent transient. This distinction has a testable mathematical consequence.

### A constraint from the molecular budget

Assume stationary gas statistics, common constant removal rate $\gamma=a/\tau_{\rm dep}>0$, a finite common time window $T>0$, and finite gas variance. Set $f=\exp(-\gamma T)$ and $\mu=\mathbb E[G]>0$. The retained and supplied columns must be

$$
AX=fG(t-T),\qquad BY=G(t)-fG(t-T).
\tag{24}
$$

Suppose the fluctuations are exchangeable as in (20). Normalize both to unit mean, absorbing their common mean into $A,B$. Taking expectations fixes $A=f\mu$, $B=(1-f)\mu$. Consequently

$$
X=G(t-T)/\mu,\qquad G(t)/\mu=fX+(1-f)Y.
$$

Stationarity equates the variances of these two normalized gas columns. Since $X,Y$ have equal variances, expansion gives

$$
\operatorname{Var}(X)=\operatorname{Var}(X)
   -f(1-f)\operatorname{Var}(X-Y).
\tag{25}
$$

Hence $X=Y$ almost surely. With common endpoints every region has the same abundance. **The nondegenerate rank argument cannot be imposed on this stationary population.** The issue is the joint distribution of survivors and supply, even before allowing earlier oxygen abundance to vary. A real onset, heterogeneous survival or phase selection changes the premises.

### What clock would work in a field disc?

For constant supply, the typical ratio for a specified initial column is $G_0\gamma/[\Phi(e^{\gamma T}-1)]$. Equality occurs at $T=\ln(1+\gamma G_0/\Phi)/\gamma$. With the illustrative $G_0/\Phi=1$ Gyr and $\gamma=1.5\,{\rm Gyr}^{-1}$, equality takes 0.611 Gyr. At 5 and 30 Myr the ratios are 199 and 32.6. A CO-bright episode cannot simply be identified with this replacement interval. A field application needs a measured reset event and initial distribution, or a stationary history model retaining the unequal fluctuations.

<!-- page -->

## 12   Recovering the Paper I statistic

The local manuscript matches the archived TeX source. In §3.3 the per-galaxy offset maps use twelve equal-width stellar-density bins. The Figure 5 **ensemble** code in cell 6 (zero-based) of the April plotting notebook instead pools all 13 galaxies after excluding NGC 4383 and uses six bins. We traced both procedures and measured the black curve in the archived and public PDFs.

### Reconstruction of the plotted ensemble

1. Read the original extended stellar, gas and equivalent-width maps. Require finite $\log\Sigma_\star$, HII log SFR and O3N2-M13 abundance. Apply proxy $\mathrm{EW}({\rm H}\alpha)>6$ Å and $0<\sqrt{\sigma_{\rm obs}^2-\sigma_{\rm corr}^2}<45$ km/s.
2. Set six equal-width bins between the pooled 2.5 and 97.5 percentiles of $x$. In each subtract the bin means of log SFR and abundance. Constant subtraction leaves the ranks unchanged.
3. Compute the mean and population standard deviation of **distinct values** separately in each marginal. Keep points within three such standard deviations in both. Require three eligible 0.2 dex SFR intervals with at least 20 distinct abundances each.
4. Correlate midranks of the surviving spaxels with unit weight per spaxel. Repeated bins count repeatedly. The individual galaxy curves have their own coverage limits.

| Bin | Paper I $x$ | Paper I $\rho$ | Live $x$ | Live $\rho$ | Surviving spaxels |
|---:|---:|---:|---:|---:|---:|
| 1 | 7.054 | $-0.338$ | 7.067 | $-0.317$ | 50,149 |
| 2 | 7.389 | $-0.161$ | 7.400 | $-0.185$ | 82,996 |
| 3 | 7.725 | $+0.126$ | 7.734 | $+0.125$ | 158,245 |
| 4 | 8.060 | $+0.241$ | 8.067 | $+0.242$ | 191,552 |
| 5 | 8.396 | $+0.278$ | 8.400 | $+0.274$ | 118,985 |
| 6 | 8.731 | $+0.243$ | 8.734 | $+0.242$ | 72,705 |

The live reconstruction matches the saved extended curve within $2\times10^{-6}$ in each coordinate. Its maximum coefficient difference from the manuscript is 0.0242 or less. The release and extended notebooks share plotting code but have different cached counts. The historical figure is recovered from its vectors. An exact regeneration of its original input arrays remains unverified.

The drawn line crosses at 7.578 in the manuscript, 7.599 in the release output and 7.599 in the live calculation. These interpolations locate lines between bin centres. They give no millidex physical precision.

<!-- page -->

## 13   Sensitivity to selection and diagnostic

![Historical and live ranks with alternative selections and indicators](../figures/ranks.png)

**Figure 2.** Left, the historical ensemble, current extended products and a stricter dual-BPT cut on fixed bin edges. Right, the four diagnostics on the common finite footprint before separate clipping. Lines connect measured bins.

### Selection has a measurable effect

Of 715,707 nominal HII spaxels before percentile cuts, 511,796 have both secure BPT flags. Another 139,321 have at least one invalid or non-detected classification and 64,590 have ambiguous detected classifications. The stored HII branch permits cases outside the secure central and error criteria described in the text. Keeping the original live edges, requiring two secure flags changes the second and third coefficients from $(-0.185,+0.125)$ to $(-0.002,+0.247)$. Re-estimating the edges gives a drawn zero at **7.404**. This check concerns the available products.

Host mixture also matters. Standardize the two pooled ranks to zero mean and unit variance, then split their product mean into within-host covariance and the product of host mean ranks. The second bin gives $-0.119-0.066$, the third $+0.082+0.043$. Both terms change sign. Omitting one galaxy at a time gives zeros from 7.497 to 7.735. Equal host weights introduce a second reversal in a sparse first bin. Neither test supplies independent-spaxel significance.

### Why two diagnostics can disagree

A strictly increasing remapping of the same abundance preserves its ranks on a fixed sample. O3N2-M13 and O3N2-C20 both turn upward. D16 is positive in all six bins. PG16 has a downward change. Different combinations of nitrogen, sulphur and oxygen lines respond differently to excitation, element ratios and correlated flux errors. Rejection, residualization across groups and clipping can change the included pairs as well. A zero-point shift alone cannot explain the pattern.

<!-- page -->

## 14   What would make the prediction decisive?

### Connect covariance to the rank actually observed

For a continuous bivariate Gaussian pair with Pearson correlation $\rho$, the population Spearman coefficient is

$$
\rho_{\rm S}=\frac6\pi\arcsin(\rho/2).
\tag{26}
$$

For a short proof, standardize the two variables. The expectation of their percentile product equals the probability that each exceeds an independent standard normal comparison value. The two differences have correlation $\rho/2$. By rotational symmetry of two independent normals their joint positive quadrant has angular fraction $1/4+\arcsin(\rho/2)/(2\pi)$. Multiply by 12 and subtract 3. Strict monotone transformations preserve this result.

This justifies the rank signs in (12) and the linear Gaussian experiments. The Paper I mixture, censoring, ties and estimated cuts need a forward calculation. Equation (21) provides a different exact route for a specified retained-gas population. Neither identity converts an observed rank coefficient into a physical response amplitude.

### A test using gas before oxygen

Measure $g$ and $s$ at matched resolution within stellar-density bins, with a common linear residual operator. Estimate gas and SFR measurement covariance, including the anticorrelation created by $e=s-g$. Hold metallicity out of both inputs, including the CO conversion used for the primary test. Report coverage and sensitivity to limits. Evaluate (14) versus an independently specified supply clock. If no defensible clock is available, report the required $T_p/\tau$ as a function of density. This is already a quantitative constraint.

Then use oxygen to test (8) or (9) with their respective weights and chemical normalization. A violation after propagating shared errors challenges stationarity, uniform yield and loading, the one-way reservoir or the abundance tracer. Finally pass a joint model through the actual line selection and the four rank profiles. Repeat after omitting whole hosts. Coarser CO beams change the target resolution.

### Direct answer

A density-dependent balance of filtered fluctuations can produce both branches. In a finite episode, inherited material can also reverse the local trend. Under common survival the stationary and exchangeable explanations cannot simply be combined. The available physical scales fail the upward test or require unmeasured fluctuations. **The numerical inversion density remains unidentified.** The cleanest next constraint is the density dependence of the lagged gas–SFR covariance in (7), or of the single clock in (14) if the narrower stochastic model survives.
