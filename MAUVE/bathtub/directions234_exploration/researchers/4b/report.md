# When can a resolved inversion survive disc integration?

**D4B · Independent calculation · 29 December 2026**

For an infinite exponential SFR disc with uniform baseline abundance, equal-amplitude responses and coherent fractional variations, the sign changes when half the SFR lies above the local threshold. **Small independent equal-area patches with equal fractional variance need only 20.5%.** The brightest patches contribute disproportionately to the covariance. A class of spatial covariances admits a bound between these limits without specifying a correlation length.

At the midpoint of Paper I's density range the resulting interval is **9.555–10.267** in $\log_{10}(M_\star/M_\odot)$ for the primary mass–size relation and no abundance gradient. The family already has a positive slope at 10.5. At the high-density endpoint the interval becomes **9.983–10.695**. These calculations depend separately on the interpretation of the rank crossing, profiles and response amplitudes. Varying the relative luminosities of observed H II spectra can reverse the inferred slope while every local spectrum keeps its line ratios.

## 1 · What is being integrated?

Work at fixed present stellar mass and epoch. Let $Z$ be the oxygen mass fraction in star-forming gas. Constant hydrogen mass fraction $X_{\rm H}$ gives $Z\simeq16X_{\rm H}({\rm O/H})$. Over a fixed aperture compare

$$
Z_{\rm mol}=\frac{\int \Sigma_{\rm mol}Z\,dA}{\int\Sigma_{\rm mol}\,dA},
\qquad
\bar Z_{\rm SFR}=\frac{\int \Sigma_{\rm SFR}Z\,dA}{\int\Sigma_{\rm SFR}\,dA}.
$$

The difference $\bar Z_{\rm SFR}-Z_{\rm mol}$ is $\mathrm{Cov}_{\rm mol}(Z,\Sigma_{\rm SFR}/\Sigma_{\rm mol})/\langle\Sigma_{\rm SFR}/\Sigma_{\rm mol}\rangle_{\rm mol}$. The subscript means molecular-mass weighting. Uniform efficiency suffices for equality. Atomic gas needs separate mass and oxygen inventories.

**When the budget closes.** Assume no boundary transport, production $p_{\rm O}\Sigma_{\rm SFR}$, gross supply $\Sigma_\Phi$ of abundance $Z_\Phi$ and well-mixed losses per area $L$ including reverse phase exchange. Subtracting $Z_{\rm mol}$ times the integrated mass equation from the oxygen equation gives

$$
M_{\rm mol}\frac{dZ_{\rm mol}}{dt}
=p_{\rm O}\,{\rm SFR}_{\rm total}
+\int (Z_\Phi-Z_{\rm mol})\Sigma_\Phi\,dA
-\int(Z-Z_{\rm mol})L\,dA .
$$

Here $p_{\rm O}$ is fresh oxygen mass per stellar mass formed. The final integral vanishes for uniform composition or losses proportional to the molecular column. Otherwise even locally well-mixed sinks can preferentially remove gas of a different abundance from the global mean. This qualifies the extrapolation in [Paper I, §4](../../../../../further/paper1.tex). The [August supply note, §§5, 9](../../../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md) explains why present columns alone leave supply undetermined.

**Which slope?** We compute the first-order regression of $\delta\bar Z_{\rm SFR}$ on $\delta\ln{\rm SFR}_{\rm total}$. It equals a conditional mean derivative for an affine conditional expectation, for example with jointly Gaussian first-order perturbations. Along a coherent one-parameter family it is a directional derivative. For the logarithm of the mean fraction divide by $\bar Z_{\rm SFR}\ln 10$ per unit natural log SFR or by $\bar Z_{\rm SFR}$ per dex. A line calibration has a separate derivative in §5. The [August FMR note, Eqs. 42–43, 69](../../../20260831_FMR_Derivation_and_High_Mass_Inversion.md) distinguishes fixed-family derivatives from regressions and population mixing.

Paper I measures residual Spearman ranks in stellar-density bins, with a diagnostic-dependent inversion. For example, $(1,2,3,4,5)$ paired with $(2,3,4,5,1)$ has zero Spearman correlation. Replacing the last ordinate by $-100$ preserves that zero and gives a negative covariance. Replacing the fourth ordinate of the original sequence by $100$ gives a positive covariance with the same ranks. Even a shared sign under a Gaussian model leaves the ratio of the residual scales free. Spatial coherence within one galaxy leaves the cross-galaxy covariance at fixed mass free.

## 2 · A. Mapping a symbolic threshold to a mass

Let $h_\star$ be the stellar scale length in kpc and $h_{\rm SFR}=q h_\star$ with $q>0$. Adopt a thin face-on stellar disc extending to infinity without a bulge and a separately normalized SFR profile within $R_{\rm edge}$,

$$
\Sigma_\star(r)=\frac{M_\star}{2\pi h_\star^2}e^{-r/h_\star},
\qquad
\Sigma_{\rm SFR}(r)=\Sigma_{\rm SFR,0} e^{-r/h_{\rm SFR}}.
$$

Surface densities use $M_\odot\,{\rm kpc}^{-2}$ and $M_\odot\,{\rm yr}^{-1}{\rm kpc}^{-2}$. The edge can be a physical SFR truncation or a matched aperture. A smaller spectroscopic aperture with a whole-galaxy SFR needs separate weights. Setting $\Sigma_\star(r_{\rm inv})=\Sigma_{\star,\rm inv}$ where possible gives

$$
r_{\rm inv}=h_\star\max\left(0,\ln\frac{M_\star}{2\pi h_\star^2\Sigma_{\star,\rm inv}}\right).
$$

The maximum assigns zero area if the centre falls below the threshold. Write $x=r_{\rm inv}/h_{\rm SFR}$ and $T=R_{\rm edge}/h_{\rm SFR}>0$. Integrating the profile gives

$$
\begin{aligned}
{\rm SFR}(<r)&=2\pi\Sigma_{\rm SFR,0}h_{\rm SFR}^2\int_0^{r/h_{\rm SFR}} u e^{-u}\,du,\\
F(u)&=1-(1+u)e^{-u},\qquad F(\infty)=1,\\
f_{\rm SFR,high}&=\frac{F(\min[x,T])}{F(T)} .
\end{aligned}
$$

The same integral gives $R_e/h_\star=F^{-1}(1/2)=1.678347$ for exponential light with constant mass-to-light ratio. A stellar truncation at $T_\star h_\star$ would multiply the central stellar density by $1/F(T_\star)$ at fixed total stellar mass and scale length, and require a new half-light conversion.

Suppose high and low regions have respective linear oxygen responses $+b_{\rm H}$ and $-b_{\rm L}$ per unit $\delta\ln\Sigma_{\rm SFR}$ with $b_{\rm H},b_{\rm L}>0$. Under identical fractional SFR changes everywhere the normalized weights stay fixed. Hence

$$
\begin{aligned}
\frac{d\bar Z_{\rm SFR}}{d\ln{\rm SFR}_{\rm total}}
&= f_{\rm SFR,high}b_{\rm H}-(1-f_{\rm SFR,high})b_{\rm L},\\
f_{\rm required}&=\frac{b_{\rm L}}{b_{\rm H}+b_{\rm L}},\\
x_{\rm required}&=F^{-1}\!\left[f_{\rm required} F(T)\right].
\end{aligned}
$$

The inverse is unique for $0<F<1$ because $F'(x)=x e^{-x}>0$ for $x>0$. Equivalently $F^{-1}(p)=-1-W_{-1}(-(1-p)/e)$. For slopes in dex per dex multiply each by its own reference abundance before taking their ratio. A common local slope in fractional abundance passes to the global slope under fixed weights and coherent forcing. Compare [Sánchez Almeida & Sánchez-Menguiano, §2, Eqs. 1–13](https://arxiv.org/pdf/1905.05826#page=2) and the [13 August review, §6.2](../../../20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md).

Take $h_\star=h_0(M_\star/M_0)^\alpha$ with fixed $q,T,b_{\rm H}/b_{\rm L}$. Substitution at the root gives

$$
\begin{aligned}
\frac{\Sigma_\star(0)}{\Sigma_{\star,\rm inv}}
&=\frac{M_0}{2\pi h_0^2\Sigma_{\star,\rm inv}}
\left(\frac{M_\star}{M_0}\right)^{1-2\alpha},\\
\ln\frac{\Sigma_\star(0)}{\Sigma_{\star,\rm inv}}
&=q x_{\rm required},\\
\log_{10}\frac{M_{\star,\rm inv}}{M_0}
&=\frac{\log_{10}(2\pi h_0^2\Sigma_{\star,\rm inv}/M_0)
+q x_{\rm required}/\ln 10}{1-2\alpha}.
\end{aligned}
$$

**Existence.** For $\alpha<1/2$ the unrestricted positive mass axis has one upward crossing. For $\alpha>1/2$ it has one downward crossing. For $\alpha=1/2$ the sign is constant or the slope vanishes everywhere. In a finite window, a strictly monotone crossing function requires opposite endpoint signs for an interior sign change. Shrinking the SFR aperture lowers $x_{\rm required}$, moving an upward root down in mass. A fixed physical aperture gives decreasing $T$ when $h_{\rm SFR}$ grows, reinforcing an increase of $f_{\rm SFR,high}$ when $x$ grows.

**Several roots.** In general the sign follows

$$
G(M_\star)=\ln\frac{\Sigma_\star(0)}{\Sigma_{\star,\rm inv}}
-q F^{-1}\!\left[f_{\rm required} F(T)\right].
$$

A varying threshold, scale ratio, edge or amplitude can reverse the derivative. Even changing only the mass–size relation suffices. Choose $\Sigma_\star(0)=\Sigma_{\star,\rm inv}\exp(qx_{\rm required}+a)/\cosh[\ln(M_\star/M_0)]$. Then $h_\star^2=M_\star/[2\pi\Sigma_\star(0)]$ increases with mass. For $a>0$ there are two roots at $\ln(M_\star/M_0)=\pm\operatorname{arcosh}(e^a)$. At $a=0$ the curve touches zero without changing sign, and for $a<0$ there is no root. This example holds all local physics fixed.

## 3 · B. A conditional estimate using independent structural inputs

[Lange et al. 2016, Eq. 2, Table 1(iv), §§5.1–5.4](https://api.research-repository.uwa.edu.au/ws/portalfiles/portal/17159521/Galaxy_and_mass.pdf#page=16) give the GAMA global late-type relation $R_e=(4.104\pm0.044)\,{\rm kpc}\,(M_\star/10^{10}M_\odot)^{0.208\pm0.004}$. The global fit uses total stellar mass and an optical major-axis half-light radius. The sample combines Sd–Irr and two-component systems, with Chabrier masses. Their final combined disc relation has $(5.141\pm0.063\,{\rm kpc},0.274\pm0.004)$ and includes components. Its interpretation as a total-mass relation here assumes a disc mass fraction of one. The ratio $q=1.14\pm0.07$ comes from 29 field spirals with Hα and R-band scales fitted over one to three optical scale lengths, dispersion 0.39, in [Koopmann, Haynes & Catinella, Table 2, §4](https://arxiv.org/pdf/astro-ph/0510374#page=5). This transfers Hα and optical light to SFR and stellar mass over the entire profile. Different populations, dust gradients, optical mass-to-light gradients and bulges limit this transfer.

Use Paper I's observed O3N2 transition as a local physical threshold **by assumption**. The bracket is an input, with no probability assigned. Each row changes one feature from the first row. Results are $\log_{10}(M_{\star,\rm inv}/M_\odot)$.

| Model | 7.50 | 7.75 | 8.00 |
|---|---:|---:|---:|
| Global late types, coherent, equal amplitudes | 9.839 | 10.267 | 10.695 |
| Alternative final disc relation | 10.224 | 10.778 | 11.331 |
| High response twice as strong | 9.424 | 9.852 | 10.280 |
| High response half as strong | 10.357 | 10.785 | 11.213 |
| SFR edge at three SFR scale lengths | 9.584 | 10.012 | 10.440 |
| SFR edge at two SFR scale lengths | 9.339 | 9.767 | 10.195 |
| Both observables inside one stellar $R_e$ | 9.153 | 9.581 | 10.009 |

Formal roots outside the working interval $9$–$11$ indicate no crossing within it for that case. The **held-out 10.5** lies inside the first bracket. Its midpoint misses by $-0.233$ dex. The mapping amplifies a dex of threshold uncertainty by $1/(1-2\alpha)=1.712$ and a dex of size offset by $2/(1-2\alpha)=3.425$. At the midpoint, varying the primary fitted normalization or exponent by its quoted uncertainty moves the root by about 0.016 or 0.004 dex. Varying $q$ by its mean error moves it by 0.087 dex. Its sample dispersion moves it by 0.487 dex, and a hypothetical 0.15 dex size offset by 0.514 dex. These are individual sensitivities. Covariances and the joint distribution at fixed mass and SFR are missing.

**Provenance correction.** The first web extraction gave 0.065 kpc for the alternative normalization uncertainty in the [freeze](freeze.md). Direct extraction from the published PDF and a [second copy of Table 1](https://research-information.bris.ac.uk/ws/portalfiles/portal/85939292/MNRAS_2016_Lange_1470_500.pdf#page=17) give 0.063 kpc. The [geometry table](geometry.csv) preserves both perturbations as <code>disc_re</code> and <code>disc_pdf_re</code>. The central fits and every primary input are unchanged.

## 4 · The covariance weight and a bound on the crossing

Let $w(\mathbf r)=\Sigma_{\rm SFR}(\mathbf r)/{\rm SFR}_{\rm total}$ in the reference galaxy, $s(\mathbf r)=\delta\ln\Sigma_{\rm SFR}(\mathbf r)$ and $U=\int w s\,dA$. To first order, $U=\delta\ln{\rm SFR}_{\rm total}$ and $\delta w=w(s-U)$. It follows that

$$
\begin{aligned}
\delta\bar Z_{\rm SFR}&=\int w \delta Z\,dA+\int w(Z-\bar Z_{\rm SFR})s\,dA,\\
U_{\rm H}&=\int_{\rm high}w s\,dA,\qquad
\delta f_{\rm SFR,high}=U_{\rm H}-f_{\rm SFR,high}U.
\end{aligned}
$$

Take a step in baseline abundance $\Delta Z=Z_{\rm H}-Z_{\rm L}$ and write $f=f_{\rm SFR,high}$. Adopt the local linear law of §2, with optional integrated chemical residual $E$. Then

$$
\begin{aligned}
\delta\bar Z_{\rm SFR}
&= b_{\rm H}U_{\rm H}-b_{\rm L}(U-U_{\rm H})+\Delta Z(U_{\rm H}-fU)+E,\\
P&=\frac{\mathrm{Cov}(U_{\rm H},U)}{\mathrm{Var}(U)},\\
\beta&=\frac{\mathrm{Cov}(\delta\bar Z_{\rm SFR},U)}{\mathrm{Var}(U)}\\
&=(b_{\rm H}+b_{\rm L}+\Delta Z)P-b_{\rm L}-\Delta Z f
+\frac{\mathrm{Cov}(E,U)}{\mathrm{Var}(U)} .
\end{aligned}
$$

This requires positive total variance and a fixed high-density region across the perturbations. A locally fitted residual orthogonal to its own SFR can correlate with SFR elsewhere. Set $E=0$ for the analytical examples. The sign of the redistribution contribution is the sign of $\Delta Z(P-f)$.

**Mismatched aperture.** Suppose abundance uses only the SFR in aperture $A$ but the regressor is still $U$ for the total disc. Define the aperture-normalized weights $w_A$, fraction $f_A$ and fluctuations $U_A,U_{{\rm H},A}$ by restricting the above integrals and dividing by the reference SFR fraction in $A$. The slope becomes

$$
\beta_A=(b_{\rm H}+b_{\rm L}+\Delta Z)
\frac{\mathrm{Cov}(U_{{\rm H},A},U)}{\mathrm{Var}(U)}
-(b_{\rm L}+\Delta Zf_A)\frac{\mathrm{Cov}(U_A,U)}{\mathrm{Var}(U)} .
$$

Outside fluctuations uncorrelated with the interior add regressor variance. Radial anticorrelation can change the sign. If the aperture changes within the family, include the selection derivative in the weight change. For an axisymmetric moving outer limit, the extra abundance term is
$2\pi R_{\rm edge}\Sigma_{\rm SFR}(R_{\rm edge})[Z(R_{\rm edge})-\bar Z_A]\delta R_{\rm edge}/{\rm SFR}_A$.
Expanding an aperture into less enriched gas can lower the measured mean while the enclosed SFR increases.

**Two arbitrary zones.** For zone log-SFR variances $v_{\rm H},v_{\rm L}$ and covariance $c$,

$$
P=\frac{f^2 v_{\rm H}+f(1-f)c}
{f^2 v_{\rm H}+2f(1-f)c+(1-f)^2v_{\rm L}} .
$$

At $f=1/2$ and $c=0$, interchanging a variance ratio of 4 and 1/4 moves $P$ from 0.8 to 0.2. This flips the slope with equal amplitudes and $\Delta Z=0$ at fixed geometry. Even at $b_{\rm H}=b_{\rm L}=0$ the term $\Delta Z(P-f)$ alone can produce either sign. Negative inter-zone covariance can put $P$ outside $[0,1]$. For example, $s_{\rm H}=-s_{\rm L}/2$ at $f=1/2$ gives $P=-1$.

### 4.1 · A bound for a continuous disc

Measure distance in $h_{\rm SFR}$, take an **untruncated** exponential disc $w(\mathbf r)=e^{-r}/(2\pi)$ in these coordinates and assume a stationary isotropic log-SFR field. Its covariance is $\sigma_s^2 K(|\mathbf r-\mathbf r'|)$ where $K$ is a valid nonnegative, nonincreasing correlation function. Define

$$
\begin{aligned}
C(r)&=\int w(\mathbf r')K(|\mathbf r-\mathbf r'|)\,d^2r',\\
V&=\int_0^\infty r e^{-r} C(r)\,dr,\qquad
J(x)=\int_0^x r e^{-r} C(r)\,dr .
\end{aligned}
$$

Then $\mathrm{Var}(U)=\sigma_s^2 V$ and $P(x)=J(x)/V$. The following bounds need only $V>0$ and the stated profile and covariance hypotheses,

$$
\boxed{F(x)\ \le\ P(x)\ \le\ F(2x)} .
$$

1. Both $w$ and $K$ have circular superlevel sets. Integrate the overlap areas of their pairs of superlevel discs. Each overlap decreases or stays constant as their centres separate. Thus $C(r)$ is nonincreasing. The ratio of the density of $P$ to that of $F$ is $C(r)/V$. It decreases, so the normalized density difference is nonnegative at small radii and nonpositive at large radii, or identically zero. Integration gives $P(x)\ge F(x)$.
2. Translate the convolution into $C(r)=\int K(|\mathbf u|) e^{-|r\mathbf e-\mathbf u|}\,d^2u/(2\pi)$ for a fixed unit vector $\mathbf e$. For $d>0$ the triangle inequality gives $C(r+d)\ge e^{-d} C(r)$. The density ratio relative to $F(2r)$ is $e^r C(r)/(4V)$, now nondecreasing. The same single-crossing argument gives $P(x)\le F(2x)$.

Perfect coherence realizes the lower weight $P=F(x)$. Equal independent patches of area $a\ll h_{\rm SFR}^2$ realize the upper weight in the small-area limit. Indeed $\mathrm{Var}(U)\simeq\sigma_s^2 a\int w_{\rm physical}^2 dA=\sigma_s^2 a/(8\pi h_{\rm SFR}^2)$ and the integral over the high region divided by the whole is $F(2x)$. This limit assumes equal physical patch areas and equal **fractional** variance. Equal luminosity patches would give different weights.

**Uniqueness.** Since $dP/df=C(x)/V$ decreases, $P$ is concave in $f$. With fixed $K$ in SFR scale units, fixed $b_{\rm H},b_{\rm L}>0$ and fixed $\Delta Z\ge0$, $\beta(f)$ is concave. Its endpoint values are $-b_{\rm L}$ and $+b_{\rm H}$. Existence follows from continuity. Beyond any zero the chord from that zero to $f=1$ is strictly positive, proving uniqueness. Increasing $f(M_\star)$ across that point yields one upward crossing. For $\Delta Z=0$,

$$
\frac12 F^{-1}(f_{\rm required})\le x_{\rm required}\le F^{-1}(f_{\rm required}) .
$$

For positive $\Delta Z$ the lower radius solves $(b_{\rm H}+b_{\rm L}+\Delta Z)F(2x)=b_{\rm L}+\Delta Z F(x)$. The coherent upper radius stays fixed. These pointwise bounds persist if the dimensionless kernel varies with mass within the class, but uniqueness then needs another monotonicity argument. A sharp outer edge invalidates the second convolution argument. A radially varying variance, a covariance with negative lobes or cross-region chemical residuals require the original integrals.

### 4.2 · Scatter and quantitative checks

Write $H=\mathrm{Var}(U_{\rm H})/\sigma_s^2$, the same double integral as $V$ with **both** points inside $x$. Subtracting the projection on $U$ gives

$$
\begin{aligned}
\mathrm{Var}(\delta\bar Z_{\rm SFR}-\beta U)
&=(b_{\rm H}+b_{\rm L}+\Delta Z)^2\sigma_s^2(H-J^2/V),\\
\mathrm{Var}(\delta\bar Z_{\rm SFR})
&=\beta^2\sigma_s^2 V+\mathrm{Var}(\delta\bar Z_{\rm SFR}-\beta U).
\end{aligned}
$$

The residual is a conditional scatter in the joint Gaussian case. For a Gaussian spatial correlation $K(d)=e^{-d^2/(2\ell^2)}$, integrating the azimuth gives the kernel $e^{-(r^2+r'^2)/(2\ell^2)} I_0(rr'/\ell^2)$ between radial elements $r e^{-r}dr$ and $r'e^{-r'}dr'$. Here $\ell$ is in SFR scale lengths. With $\sigma_s=0.1$ in natural logs, $b_{\rm H}=b_{\rm L}=0.0005$, compare a constant $Z=0.005$ with $Z_{\rm H}=0.006$, $Z_{\rm L}=0.005$. These amplitudes are illustrative. The stellar-density input is 7.75.

| Correlation | $f$ at zero, flat $Z$ | $\log M_\star$, flat $Z$ | $\log M_\star$, step | rms $\ln{\rm SFR}_{\rm total}$ | rms $\bar Z_{\rm SFR}$ at zero, flat $Z$ |
|---|---:|---:|---:|---:|---:|
| Small independent patches | 0.205 | 9.555 | 9.313 | area dependent | area dependent |
| $\ell=0.2$ | 0.212 | 9.571 | 9.333 | 0.00991 | $4.43\times10^{-6}$ |
| $\ell=1$ | 0.296 | 9.764 | 9.537 | 0.04274 | $1.08\times10^{-5}$ |
| $\ell=5$ | 0.462 | 10.165 | 10.077 | 0.09032 | $3.51\times10^{-6}$ |
| Coherent | 0.500 | 10.267 | 10.267 | 0.10000 | 0 |

At $\log M_\star=10.5$, the high SFR fractions for the three local thresholds are 0.704, 0.581 and 0.425. Under these equal amplitudes and $\Delta Z\ge0$, the first two imply a positive slope for every kernel in the class. The third permits both signs. A fixed model with the midpoint threshold cannot move its root up to 10.5 solely by adjusting the correlation length. The formal bounds refer to one family at a time. Pooling families can add covariance between their mean SFRs and abundances.

## 5 · Can changing the light alone reverse an inferred slope?

**Fixed-spectrum test on existing data.** Use the [Paper II](../../../../../further/paper2.tex) 7000 Å maps and [Direction 1 extraction](../../../direction1_consolidation/scripts/coverage.py) without altering products. Retain unmasked finite stellar density, gas ID and post-fit stellar S/N above 25, finite H II SFR, proxy EW(Hα) above 6 Å, positive intrinsic Hα dispersion below $45\ {\rm km\,s^{-1}}$, both BPT codes equal to 1, and all six lines with positive errors, raw S/N at least 3, raw flux at least 20 in the native $10^{-20}\,{\rm erg\,s^{-1}\,cm^{-2}}$ units and positive Calzetti-corrected fluxes. Require finite pipeline M13 and D16, $7.25\le\log_{10}\Sigma_\star<9.25$ and $r<2R_e$. This stricter selection differs from the larger plotted Paper II SF footprint. Use actual selected pixel areas per gas bin, splitting at radial boundaries. Separate photometric labels partition NGC 4567 and NGC 4568. All nine pre-peak galaxy extraction hashes match the [existing inventory](../../../direction1_consolidation/tables/coverage.csv).

NGC 4254 was selected for coverage in all eight annuli in [Direction 1, §§5.3–5.4](../../../direction1_consolidation/direction1.md). The 301,790 selected pixels represent 24,839 distinct bins. The inner $R_e$ contains 48.87% of selected Hα. Its absolute stellar mass plays no part in this experiment.

For each line $j$, sum the locally dust-corrected fluxes in the inner and outer groups first. Let $p_j$ be the inner fraction of that line, with $p_{\rm SII}$ defined from the summed doublet. For $t=\delta\log_{10} F_{\rm H\alpha,total}$ in dex impose an inner-to-outer relative luminosity change $10^{kt}$ and normalize the two groups together,

$$
F_j(t)=10^t F_j(0)
\frac{1+p_j(10^{kt}-1)}{1+p_{\rm H\alpha}(10^{kt}-1)} .
$$

The same factor multiplies every local line within each group. The support and local chemistry stay fixed. Applying [Marino et al. 2013, §3.1, Eq. 2](https://arxiv.org/pdf/1307.5316#page=8) and [Dopita et al. 2016, Eqs. 1, 3](https://arxiv.org/pdf/1601.01337#page=4) to the summed fluxes gives

$$
\begin{aligned}
{\rm O3N2}&=\log_{10}\frac{F_{\rm [OIII]5007} F_{\rm H\alpha}}
{F_{\rm H\beta} F_{\rm [NII]6584}},\\
z_{\rm M13}&=8.533-0.214\,{\rm O3N2},\\
y&=\log_{10}\frac{F_{\rm [NII]6584}}{F_{\rm [SII]6717}+F_{\rm [SII]6731}}
+0.264\log_{10}\frac{F_{\rm [NII]6584}}{F_{\rm H\alpha}},\\
z_{\rm D16}&=8.77+y+0.45(y+0.30)^5 .
\end{aligned}
$$

All sums stay inside $-1.1\le{\rm O3N2}\le1.7$ and the [pipeline](../../../../../further/SFR+Z.py) D16 cut $7.63\le z_{\rm D16}\le9.23$. Differentiating at $t=0$ gives a directly testable slope without changing local ratios,

$$
\begin{aligned}
\frac{d z_{\rm M13}}{dt}
&=-0.214\,k(p_{\rm OIII}-p_{\rm H\beta}+p_{\rm H\alpha}-p_{\rm NII}),\\
\frac{d z_{\rm D16}}{dt}
&=[1+2.25(y+0.30)^4]\,k
[p_{\rm NII}-p_{\rm SII}+0.264(p_{\rm NII}-p_{\rm H\alpha})].
\end{aligned}
$$

For the radial split in NGC 4254, $k=1$ gives derivatives 0.01444 and 0.04347 dex per dex. Finite slopes use $[z(0.1)-z(-0.1)]/0.2$.

| NGC 4254 experiment | M13 from sums | D16 from sums | Hα-weighted local M13 |
|---|---:|---:|---:|
| Baseline $12+\log_{10}({\rm O/H})$ | 8.58159 | 8.82054 | 8.59268 |
| Relative outer brightening, $k=-1$, dex/dex | −0.01438 | −0.04329 | −0.01546 |
| Common brightening, $k=0$, dex/dex | 0 | 0 | 0 |
| Relative inner brightening, $k=1$, dex/dex | +0.01438 | +0.04329 | +0.01546 |
| Relative dense brightening, $k=1$, split at 7.75, dex/dex | +0.00950 | +0.02376 | +0.00912 |

Across the nine donors, relative inner brightening gives positive finite slopes in eight with M13 and eight with D16. The exceptions differ. NGC 4383 gives −0.00621 and +0.03824, while NGC 4567 gives +0.00056 and −0.00030. The latter has 99.84% of its selected Hα inside $R_e$, leaving little leverage for reweighting. These are deterministic changes to selected spectra, with no significance assigned to individual signs. A common rescaling gives zero in every case.

A mass dependence of $k$ that changes sign can therefore produce an apparent inversion where line-fraction contrasts persist. The sign change in $k$ is imposed in this demonstration. Establishing a population inversion would require measuring differential luminosity growth with total SFR at fixed mass. The test uses corrected H II fluxes, treats Hα as a proxy, fixes classification, and leaves each region's underlying abundance and excitation unchanged. Integrated raw dust corrections, diffuse emission, threshold crossings and actual variations in excitation could all affect an observed signal. Neither calibration here measures the molecular-mass-weighted oxygen fraction directly.

## 6 · What would make this predictive?

A measured $f$ and a rank zero do not supply the local amplitudes. With the linear law of §4, the smallest additional covariance measurement is $P$ from the joint variation of high-density SFR and total SFR at fixed stellar mass. It can be estimated without reconstructing the entire spatial kernel. Independent estimates of $b_{\rm H}/b_{\rm L}$, abundance contrast relative to those slopes, and any covariance of the chemical residual with total SFR are still needed. For scatter one also needs $H$ and $V$, or equivalently the variances of the high-density and total fluctuations. Use matched apertures, resolution and selection with galaxies as sampling units. A comparison to the observed strong-line slope also requires the line fractions and how their relative light varies with SFR. Different slopes under matched apertures would test the luminosity explanation.

**C remains unevaluated.** This independent calculation has no D3 value fixed by externally normalized physical quantities. B conditions on the Paper I rank crossing. The structural calibration is external, and no parameter was solved backwards from 10.5. Matching one root cannot identify a physical mechanism.

### Reproduction and checks

Run in this directory with the local ICRAR environment.

    /opt/miniconda3/envs/ICRAR/bin/python -B disc.py
    /opt/miniconda3/envs/ICRAR/bin/python -B line_test.py

[disc.py](disc.py) writes [geometry](geometry.csv), [coherence](coherence.csv) and [bounds](bounds.csv). The first table has scale radius normalization <code>re</code> in kpc, edge in SFR scale lengths and <code>ratio</code> equal to $b_{\rm H}/b_{\rm L}$. Direct dimensional quadrature recovered all fractions within $2.1\times10^{-14}$. Gaussian radial quadrature extends to 36 SFR lengths. Increasing the order per interval from 14 to 20 changed dimensionless roots by less than $2\times10^{-14}$. The independent Fourier check uses the 2D exponential transform $(1+k^2)^{-3/2}$ and

$$
V=\ell^2\int_0^\infty\frac{k\,e^{-(k\ell)^2/2}}{(1+k^2)^3}\,dk
$$

with absolute agreement within $5\times10^{-11}$. The row with <code>area_coefficient=True</code> lists $V,J,H$ per unit $a/h_{\rm SFR}^2$. Multiply its rms entries by $\sqrt{a}/h_{\rm SFR}$. The bounds table uses the held-out benchmark only after computing the roots. Its slope columns are linear oxygen fraction per unit natural log SFR.

[line_test.py](line_test.py) writes all six corrected [flux sums](line_sums.csv) in native units and [slopes](line_slopes.csv) in dex per dex. The columns <code>dM13_dk_dt</code> and <code>dD16_dk_dt</code> give the derivative per unit $k$ at zero. The script checks the hashes, flux reconstruction, Hα normalization, diagnostic domains, common scaling and agreement of the derivative with centred differences. Source maps and the [closed Direction 1 analysis](../../../direction1_consolidation/discussion.md) are read-only.
