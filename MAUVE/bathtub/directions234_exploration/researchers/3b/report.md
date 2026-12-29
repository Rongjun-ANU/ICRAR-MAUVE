# Direction 3B · Can two gas contributions predict the resolved rank reversal?

**Result.** For a fixed population with a common retained endpoint richer than a common supplied endpoint, raising the typical retained column relative to the supplied column can only move the sign of the metallicity–SFR Spearman coefficient upward. A crossing need not exist. Exchange symmetry puts the zero at equal columns. Unequal and correlated fluctuations move it or eliminate it. The abundance contrast, a common physical clock, and the distribution of both surviving columns at each stellar density remain unmeasured. The calculation therefore predicts a conditional sign and rules out some mechanisms under specified conditions. It gives **no independent numerical stellar surface density**.

**Measurement.** The [public Paper I Figure 5, p. 11](https://arxiv.org/pdf/2605.31412#page=11) crosses the horizontal axis at 7.578 when its six plotted points are connected linearly. Applying the figure notebook to the available Paper I maps gives 7.599. Requiring the two separate secure H II classifications on those same maps moves that line crossing to 7.404. These are three descriptions of observed data products. None entered the physics. The numbers describe interpolation between bins, with no corresponding sub-bin precision on a physical transition.

[Inputs fixed before calculation](freeze.md) · [Rank checks](component_ranks.py) · [Figure reconstruction](paper1.py) · [Public PDF check](compare_public.py)

## 1   Physical hypotheses

At a fixed *present* stellar surface density let the molecular gas column be the sum of material already present when a clock began and material added during that interval. Under one-way supply, nonselective loss and a linear star formation law, write

$$
\begin{aligned}
\gamma_{\mathrm{H_2}}(t)&=\frac{1-R+\eta(t)}{\tau_{\rm dep}(t)},\\
\Sigma_{\mathrm{H_2,retained}}(T)&=\Sigma_{\mathrm{H_2}}(0)
\exp\left[-\int_0^T\gamma_{\mathrm{H_2}}(t)\,dt\right],\\
\Sigma_{\mathrm{H_2,supplied}}(T)&=\int_0^T\Sigma_\Phi(u)
\exp\left[-\int_u^T\gamma_{\mathrm{H_2}}(t)\,dt\right]du .
\end{aligned}
$$

The columns have units $M_\odot\,{\rm pc}^{-2}$, the times are in Gyr, and the incoming rate has units $M_\odot\,{\rm pc}^{-2}{\rm Gyr}^{-1}$. Multiplication by $10^{-3}$ converts these rates to $M_\odot\,{\rm yr}^{-1}{\rm kpc}^{-2}$. The initial column and composition are free. The split follows [Direction 1, equations (3)–(4)](../../../direction1_consolidation/direction1.md) and [Paper II](../../../../../further/paper2.tex), lines 546–594. Both components are accounting contributions to a mixed gas. For constant rates the retained endpoint equals the initial abundance plus $y(1-R)T/\tau_{\rm dep}$. The supplied endpoint is the survival-weighted mean of $Z_\Phi(u)+y(1-R)(T-u)/\tau_{\rm dep}$. Use linear oxygen mass fractions with a consistent oxygen yield and gas mass convention throughout. Logarithmic abundances enter after mixing.

Let $A$ and $B$ denote the typical retained and supplied columns. Write the actual columns as $AX$ and $BY$ for positive dimensionless factors $X,Y$. Define $k=A/B$. In one bin, set the enriched endpoints equal across regions, with $Z_{\rm retained}>Z_{\rm supplied}$. Then

$$
Z_{\rm gas}=Z_{\rm supplied}+
 (Z_{\rm retained}-Z_{\rm supplied})\frac{kX/Y}{1+kX/Y},
\qquad
\Sigma_{\rm SFR}=\frac{B}{\tau_{\rm dep}}(kX+Y).
$$

Thus oxygen abundance orders the ratio $X/Y$. Decreasing the endpoint contrast weakens any measurable separation in noisy data. Reversing the contrast reverses all the signs below. With equal endpoints the abundance rank is undefined. To compare with a strong-line diagnostic one must additionally justify monotone response on the selected population and a tracer proportional to instantaneous SFR. Neither premise follows from gas continuity.

This addresses the abundance attained after a finite interval. The November 9 perturbation derivation and [Paper I §4](https://arxiv.org/html/2605.31412v1#S4) distinguish it from the instantaneous zero-derivative target. The August 13 comparison §§6, 9–10 treats fluctuations around that regulator. The August 31 FMR note §2.1 concerns an integrated conditional regression slope, which cannot be obtained from the dimensionless rank coefficient.

## 2   The exchange argument and an extension to asymmetric fluctuations

All distributions below refer to the actual selected, weighted population. Ranks use the mid-distribution $F^{\rm mid}(x)=P(X'<x)+P(X'=x)/2$ of the relevant variable. A prime denotes an independent draw from that same distribution, equivalently drawing with replacement from a finite weighted catalogue. This identity imposes no independence assumption on neighbouring spatial measurements for inference.

### 2.1   Verification of December §3.2

Let $U$ be the midrank of $X/Y$, $V$ that of SFR. Both have mean $1/2$. When $X,Y$ are exchangeable and depletion time is common, swapping gives $U(Y,X)=1-U(X,Y)$. Pair the two terms in the covariance to obtain

$$
2\,{\rm Cov}(U,V)=
\mathbb E\left[\left(U-\tfrac12\right)\left\{V(X,Y)-V(Y,X)\right\}\right].
$$

The centred rank has the sign of $X-Y$ wherever it is nonzero. The difference of the two SFRs is $B(k-1)(X-Y)/\tau_{\rm dep}$. A nondecreasing rank mapping preserves the ordering, so the integrand has the sign of $k-1$ or vanishes. For nondegenerate continuous ranks the distinct swapped SFRs have distinct percentiles almost surely. With ties the sign is strict whenever a positive-weight set has both factors nonzero. At equality the covariance vanishes. A constant SFR, for instance a constant $X+Y$ at equality, makes the coefficient undefined. Correlation between the factors is allowed. The same result holds if the joint law of $(X,Y,\tau_{\rm dep})$ is invariant under swapping the first two entries with depletion time fixed.

### 2.2   A single direction of crossing without exchange symmetry

Keep the law of $X,Y,\tau_{\rm dep}$, sample weights, and endpoints fixed as $k$ is varied. Write $S=\Sigma_{\rm SFR}$. Conditioning on the first draw gives $\mathbb E[\operatorname{sgn}(S-S')\mid S]=2V-1$. Interchanging draws gives the exact identity

$$
4\,{\rm Cov}(U,V)=
\mathbb E\left[(U-U')\operatorname{sgn}(S-S')\right].
\tag{1}
$$

For continuous margins the Spearman coefficient is three times the expectation in (1). With ties divide the covariance by the actual midrank standard deviations.

Order each pair so that $X/Y>X'/Y'$. Its rank gap is positive. The sign in (1) is the sign of

$$
k\left(\frac{X}{\tau_{\rm dep}}-\frac{X'}{\tau'_{\rm dep}}\right)
+\left(\frac{Y}{\tau_{\rm dep}}-\frac{Y'}{\tau'_{\rm dep}}\right).
$$

The first parenthesis cannot be negative while the second is positive, since that would imply the opposite ordering of $X/Y$. If the two terms oppose each other, the first is positive and the second negative. The pair changes sign once, upward, at

$$
k_{\rm pair}=
\frac{Y'/\tau'_{\rm dep}-Y/\tau_{\rm dep}}
     {X/\tau_{\rm dep}-X'/\tau'_{\rm dep}}.
$$

Pairs with like-signed terms keep their order. The right side of (1) is therefore nondecreasing in $k$, including arbitrary unequal scatter, correlation and fixed variation in depletion time. With continuous margins the coefficient itself is nondecreasing. With ties only the numerator and its sign ordering have this guarantee. For a finite sample a step can skip exact zero or a zero can extend over an interval.

More explicitly, weight the pairs by $|U-U'|$. If $W_+,W_-$ denote the weights always positive and always negative and $W_s$ the switching weight, the right side is $W_+-W_-+W_s(2F_s^{\rm mid}(k)-1)$, where $F_s$ is the weighted distribution of switching ratios. A strict reversal requires $W_s>|W_+-W_-|$. A continuous switching distribution strictly increasing through the required quantile gives a unique zero. This is a distributional prediction given independent gas histories. The [81-point numerical check](pair_check.csv) verifies (1) against direct ranks with unequal scatter and variable depletion time.

A common linear, positive SFR tracer kernel also admits this argument if each region's two histories have common time shapes and only their amplitudes vary. Integrating the histories replaces $k$ in SFR by $k$ times the ratio of their tracer-weighted shapes, normalised to their current values. The abundance rank still orders $X/Y$. Different shapes in each region may change that ordering relative to the SFR coefficients and invalidate the pair argument.

### 2.3   Exact criterion for unequal correlated lognormal columns

Take constant depletion time and a zero-mean bivariate Gaussian for $(\ln X,\ln Y)$ with standard deviations $a,b>0$, covariance $c$, and $c^2<a^2b^2$. These typical columns are geometric means. Define $D=\ln X-\ln Y$ and $v=a^2+b^2-2c$. Then

$$
\begin{aligned}
{\rm Cov}(\ln Y,D)&=c-b^2,\\
\ln Y\mid D=d&=\frac{c-b^2}{v}d+\epsilon,\qquad
\epsilon\sim{\cal N}\left(0,h^2\right),\\
h^2 &= b^2-\frac{(c-b^2)^2}{v}=\frac{a^2b^2-c^2}{v},\\
\ln(kX+Y)\mid D=d&=\underbrace{\frac{c-b^2}{v}d+\ln(1+ke^d)}_{m_k(d)}+\epsilon .
\end{aligned}
$$

For independent $D,D'$ of variance $v$, the exact population coefficient follows from (1) by integrating the Gaussian difference of the two errors,

$$
\rho_s(k)=3\,\mathbb E\left[
\left\{\Phi_{\rm N}(D/\sqrt v)-\Phi_{\rm N}(D'/\sqrt v)\right\}
\,{\rm erf}\left(\frac{m_k(D)-m_k(D')}{2h}\right)\right],
\tag{2}
$$

where $\Phi_{\rm N}$ is the standard normal CDF. For $d>d'$, the difference $m_k(d)-m_k(d')$ increases strictly with $\ln k$ because $ke^d/(1+ke^d)$ increases with $d$. The limiting differences have respective signs $c-b^2$ and $a^2-c$. The integrand is bounded and continuous for $k>0$. Therefore a **unique finite zero exists exactly when $c<\min(a^2,b^2)$**. At equality to a limiting variance the coefficient approaches zero only at that limit. If $c\ge a^2$ it stays negative at every finite ratio, and if $c\ge b^2$ it stays positive.

Expanding $\ln(kX+Y)$ at small scatter leaves $(k\ln X+\ln Y)/(1+k)$ plus a constant. Its covariance with $D$ has numerator $k(a^2-c)-(b^2-c)$. This gives the small-scatter zero in the last column. The finite-scatter result uses (2).

| $a$ | $b$ | Correlation of logs | $\rho_s(1)$ | Exact numerical $k_{\rm crit}$ | Small-scatter $k_{\rm crit}$ |
|---:|---:|---:|---:|---:|---:|
| 0.55 | 0.55 | −0.5 to 0.8, four cases | 0 | 1 | 1 |
| 0.55 | 0.99 | −0.5 | −0.461 | 2.619 | 2.179 |
| 0.55 | 0.99 | 0 | −0.473 | 4.056 | 3.240 |
| 0.55 | 0.99 | 0.5 | −0.554 | 30.791 | 23.400 |
| 0.55 | 0.99 | 0.8 | −0.700 | none | none |

[Gauss–Hermite integration](gaussian.csv) at 384 and 768 nodes per dimension changed the tabulated coefficients by less than $10^{-12}$ and the finite roots by less than $10^{-10}$. These differences check quadrature convergence. The uncertainty in the actual fluctuation distribution is unconstrained. For correlations of zero, the December example at $k=4$ gives $+0.4633$ and $-0.00446$ in the population compared with the note's finite draws $+0.465$ and $-0.002$. Equal typical columns alone give no general zero.

## 3   How the conditions fail

[Exact finite examples](counterexamples.csv) use $A=2,B=1\ M_\odot\,{\rm pc}^{-2}$. Start with exchangeable pairs $(X,Y)=(2,1),(1,2)$ equally weighted. With $\tau_{\rm dep}=1$ Gyr and endpoint fractions 0.008 and 0.004 the SFRs are 5 and 4 in $M_\odot\,{\rm pc}^{-2}{\rm Gyr}^{-1}$, the abundances 0.0072 and 0.0060, and the rank coefficient +1.

* **Endpoints.** Raise both endpoints of the second region by 0.002. Its abundance becomes 0.0080. Both regions retain the same positive internal contrast and the rank coefficient becomes −1. If all endpoint errors around common values are bounded by $e$ in linear fractions, each mixed abundance changes by at most $e$, so only pairs separated by at most $2e$ can reverse abundance order.
* **Depletion time.** Hold the current columns and endpoints fixed. Raising the first depletion time to 1.5 Gyr lowers its current rate to $10/3$ and gives −1. This changes the conditional depletion law, which preserves (1) as a function of $k$ but breaks the swap premise.
* **Different start times.** Keep the final columns above and use a constant supply in each region with $\gamma_{\rm H_2}=1.5\ {\rm Gyr}^{-1}$, common initial abundance 0.004, supply abundance 0.003 and enrichment rate 0.001 per Gyr. For $T=0.3,1.0$ Gyr choose the positive initial columns $AXe^{\gamma_{\rm H_2}T}$ and constant rates $BY\gamma_{\rm H_2}/(1-e^{-\gamma_{\rm H_2}T})$. The supplied material has mean age $1/\gamma_{\rm H_2}-T/(e^{\gamma_{\rm H_2}T}-1)$. The abundances become 0.004068 and 0.004190, giving −1 despite the ordered endpoints at both locations.
* **Selection.** Add the equally weighted swap pair $(4,3),(3,4)$ to the original example. The full coefficient is +0.4. An SFR threshold above 4.5 retains three entries and gives −0.5. Selection depending on observed light can invalidate the premise even at common depletion time. Recomputing clipping and eligibility as $k$ changes can also break the monotonicity of the selected coefficient.

These examples demonstrate possibility. The laws of the gas factors conditional on *present* stellar density must account for the stellar mass formed during the chosen interval. In a closed stellar patch the initial stellar mass equals the present value minus $(1-R)\int_0^T\Sigma_{\rm SFR}\,dt$. It must be nonnegative. Such conditioning can itself break exchangeability.

**A sufficient sign check with uncertain chemistry.** In (1), interchange abundance and SFR. Keep SFR ranks $V$, sample membership and weights fixed. Allow each true abundance to depart from the common-endpoint prediction $\widehat Z$ by at most $e$. Only pairs with $|\widehat Z-\widehat Z'|\le 2e$ can change order, and each sign changes by at most two. Thus the sign is certified whenever

$$
4\,|{\rm Cov}(\widehat U,V)|>
2\,\mathbb E\!\left[|V-V'|\,{\bf1}\{|\widehat Z-\widehat Z'|\le 2e\}\right].
$$

Here $\widehat U$ ranks the predicted abundance. This test allows arbitrary correlation of endpoint errors with SFR. It needs an independent bound on chemical or diagnostic errors, and it loses power when the endpoint contrast is small.

## 4   The field clock and dimensional scale

An unperturbed field patch has no universal gas-reset event. For constant molecular supply and fractional removal over a specified interval, the typical contributions are

$$
A=\Sigma_{\rm H_2}^{\rm typical}(0)e^{-\gamma_{\rm H_2}T},
\qquad
B=\frac{\Sigma_\Phi^{\rm typical}}{\gamma_{\rm H_2}}(1-e^{-\gamma_{\rm H_2}T}).
$$

Thus a crossing at a known $k_{\rm crit}$ requires

$$
\frac{\Sigma_{\rm H_2}^{\rm typical}(0)}{\Sigma_\Phi^{\rm typical}}
 = k_{\rm crit}\,\frac{e^{\gamma_{\rm H_2}T}-1}{\gamma_{\rm H_2}}.
\tag{3}
$$

The zero-loss limit on the right is $k_{\rm crit}T$. If supply instead declines exponentially at a common rate, replace $\gamma_{\rm H_2}$ on the right by the difference between the molecular loss and supply decay rates, and take initial typical supply on the left. This follows by integrating the entering mass in §1. Exact steady balance patch by patch with common fractional loss fixes the retained fraction at $e^{-\gamma_{\rm H_2}T}$ everywhere, so shared endpoints give zero abundance variance. Equating the two components of that steady solution supplies no rank prediction.

**Conditional clock test.** Use the [Direction 1 reference inputs](../../../direction1_consolidation/direction1.md) solely to set the initial 4 $M_\odot\,{\rm pc}^{-2}$, constant rate 4 $M_\odot\,{\rm pc}^{-2}{\rm Gyr}^{-1}$, and molecular loss 1.5 ${\rm Gyr}^{-1}$. The [computed ratios](field_clock.csv) at 5, 30, 300 and 1000 Myr are 199.25, 32.59, 2.64 and 0.43. Exchangeable populations drawn under these initial conditions would reach equality at 611 Myr. [Kim et al. §4.1, p. 7](https://arxiv.org/pdf/2206.09857#page=7) measures 5–30 Myr for CO visibility across galaxies. If one identifies that interval with exposure and uses this net rate, the conditional exchange model predicts the positive sign throughout it. Equality would instead require a typical initial molecular replenishment time of about 5–31 Myr. The CO lifetime measures visibility, and the Paper II supply describes effective net transfer. Fast two-way recycling can replace material without comparable net column growth. The August 31 supply note §§5, 9 explains why simultaneous gas columns do not determine that throughput.

Merely moving the start along an unchanged trajectory repartitions the same total mass and metals. The observable ranks are invariant. The new initial column contains earlier supply, so its distribution, dependence on subsequent supply and inherited abundance must be updated. Holding these fixed while shifting the clock describes a different population.

For typical-column power laws of slopes $\alpha_{\rm retained},\alpha_{\rm supplied}$ and a constant critical ratio, let $k_0$ be their ratio at an independently chosen stellar density $\Sigma_{\star,0}$. Then

$$
\log_{10}\frac{\Sigma_{\star,\rm inv}}{\Sigma_{\star,0}}=
\frac{\log_{10} k_{\rm crit}-\log_{10} k_0}
{\alpha_{\rm retained}-\alpha_{\rm supplied}} .
\tag{4}
$$

An upward crossing requires a positive slope difference. Equal slopes yield an everywhere or nowhere equality. If scatter and correlation also vary, the required local slope is $d\log_{10}(k/k_{\rm crit})/d\log_{10}\Sigma_\star>0$ for a transverse upward crossing. In (4), a perturbation in the log ratio of critical to reference values shifts the log crossing by that perturbation divided by the slope difference. For uncertainty in slopes as well, set $L=\log_{10}(\Sigma_{\star,\rm inv}/\Sigma_{\star,0})$, $D_\alpha=\alpha_{\rm retained}-\alpha_{\rm supplied}$. Then $dL=(d\log_{10}k_{\rm crit}-d\log_{10}k_0-L\,dD_\alpha)/D_\alpha$. Use the full covariance of these inputs for uncertainty propagation.

Equation (4) also proves the non-identification. Changing only the independently unconstrained normalisation can put the transition anywhere. A usable prediction needs a defined residence or assembly interval, initial and supplied column distributions versus present stellar density, their joint scatter and depletion law on matched spatial support, and an independent check of endpoint and line-selection effects. Inferring the supplied contribution from the very oxygen abundance under test would remove independence. The equal-initial-column ranking test in December §2.1 has zero retained scatter under common rates, giving only the dilution branch when supplied gas is poorer. It cannot by itself measure both fluctuating factors needed here.

The missing information survives even perfect snapshot measurements if endpoints can vary. Given a measured molecular column $M>0$, positive instantaneous SFR and $0<Z<1$, choose any retained fraction $0<f<1$ and sufficiently small positive contrast $d$. Set

$$
Z_{\rm retained}=Z+(1-f)d,\qquad Z_{\rm supplied}=Z-fd.
$$

The mixture of $fM$ and $(1-f)M$ recovers exactly $Z$. Use $\tau_{\rm dep}=M/\Sigma_{\rm SFR}$ in consistent units. For a short positive common interval, the initial column $fM e^{\gamma_{\rm H_2}T}$ and a constant supply $(1-f)M\gamma_{\rm H_2}/(1-e^{-\gamma_{\rm H_2}T})$ realise those columns. Subtract the appropriate enrichment ages from the two endpoints to obtain admissible initial and incoming abundances. Taking the interval short enough keeps them positive for any finite sample with bounded enrichment. Thus the same observables permit either ordering of the two contributions when their endpoint histories and supply rates are free.

## 5   What Paper I actually measures

[Paper I §§2.3, 3.3, 5](https://arxiv.org/html/2605.31412v1#S3.SS3) and the [journal article](https://doi.org/10.1093/mnras/stag1019) provide the benchmark. The archived ZIP under [the Paper I folder](../../../../MAUVE%20Rongjun%20Zgas-Sigma_SFR%20paper/) contains a main.tex byte-identical to [the latest local Paper I](../../../../../further/paper1.tex). The release [plotting notebook](../../../../MAUVE%20Rongjun%20Zgas-Sigma_SFR%20paper/MAUVE_MUSE_Zgas_SigmaSFR/20260413_Plot_Paper_1_EW.ipynb) and [working notebook](../../../../../extended/20260413_Plot_Paper_1_EW.ipynb) have identical source for zero-based cells 6 and 9, with different cached outputs. Their inputs are the flat Paper I products under extended. Paper II maps and selection are separate.

1. Discover the 14 spatial-binning products and exclude NGC 4383. Pool all other galaxies, including NGC 4293 and NGC 4698. Their individual trends fail the reporting criterion. Read LOGMASS_SURFACE_DENSITY, LOGSFR_SURFACE_DENSITY_HII and O_H_O3N2_M13_HII, all finite. The plotting code checks for M14 first. All 13 systems use the M13 fallback. Use PROXY_EWHA above 6 Å and require $0<\sigma_{\rm obs}^2-\sigma_{\rm corr}^2<45^2$ in $({\rm km\,s^{-1}})^2$ from HA6562_SIGMA and HA6562_SIGMA_CORR.
2. Figure 5 uses **six** equal-width $\log_{10}\Sigma_\star$ bins from the 2.5th to 97.5th percentiles independently for each galaxy and for the pool. Bins include the lower endpoint, and only the last includes its upper endpoint. The pooled curve starts with all selected spaxels before individual percentile cuts. The separate [Moran notebook](../../../../../extended/20260413_Moran_MAUVE14_EW.ipynb) uses **twelve** min-to-max bins per galaxy for the Figure 4 maps.
3. Subtract each bin's mean log SFR and mean logarithmic abundance. In the black curve these are **pooled bin means**. Subtracting constants leaves within-bin ranks unchanged. It removes neither a within-bin density trend nor host offsets. The Figure 5 code does not pass the Figure 4 residual maps into the ensemble calculation.
4. Compute the mean and population standard deviation of the distinct values separately for each residual. Retain all spaxels within both inclusive $3\sigma$ ranges in a single pass. Require at least three 0.2 dex SFR intervals from the clipped minimum with 20 or more distinct abundance values each. Rank all clipped spaxels including ties, with one vote per spaxel. Median points determine eligibility only. Individual lines require at least three accepted bins. The executable code supersedes the stale contour comment.

### 5.1   Recovered curve

The grid ticks and line vertices in each vector PDF give an independent check. The [public arXiv coordinates](public_arxiv.csv) and the local compiled paper agree with the ZIP to within $10^{-6}$ in each coordinate. The fresh calculation reproduces the extended vector within $10^{-6}$ and matches all 52 individual saved coefficients at printed precision. The archived release has no input maps. The working SFR+Z.py additionally collapses gas maps to spatial BINID before line calculations. The available versions establish a difference in products and outputs. They do not identify a unique cause for the historical discrepancy.

| Bin | Paper $\log_{10}\Sigma_\star$ | Paper $\rho_s$ | Release $\rho_s$ | Live $\log_{10}\Sigma_\star$ | Live $\rho_s$ | Live clipped spaxels | Within hosts | Between hosts |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7.054 | −0.338 | −0.317 | 7.067 | −0.317 | 50,149 | −0.308 | −0.009 |
| 2 | 7.389 | −0.161 | −0.183 | 7.400 | −0.185 | 82,996 | −0.119 | −0.066 |
| 3 | 7.725 | +0.126 | +0.124 | 7.734 | +0.125 | 158,245 | +0.082 | +0.043 |
| 4 | 8.060 | +0.241 | +0.243 | 8.067 | +0.242 | 191,552 | +0.231 | +0.011 |
| 5 | 8.396 | +0.278 | +0.274 | 8.400 | +0.274 | 118,985 | +0.284 | −0.010 |
| 6 | 8.731 | +0.243 | +0.243 | 8.734 | +0.242 | 72,705 | +0.246 | −0.004 |

Stellar densities use $M_\odot\,{\rm kpc}^{-2}$. Maximum absolute live-minus-paper difference is 0.0241 in rank coefficient. The line interpolations are 7.57785 for the manuscript, 7.59892 for the code release and 7.59941 for the current maps. The original measurement brackets the sign between centres 7.389 and 7.725, each representing a broad interval. This checks the reported 7.5–8.0 benchmark at the level of the drawn line. [Coordinates and input hashes](figure5.csv) · [Binned calculations](profiles.csv) · [Crossings](crossings.csv)

For pooled standardised midranks $u,v$, galaxy weights $w_g$ and galaxy means $\bar u_g,\bar v_g$, the last columns split

$$
\rho_s=\sum_g w_g\,{\rm Cov}_g(u,v)+\sum_g w_g\bar u_g\bar v_g .
$$

Both terms reverse near the transition. A change solely in the between-host term cannot account for this profile. The within-host sum still depends on which galaxies contribute. In bin 3 NGC 4192 contributes −0.051 within hosts while NGC 4298 contributes +0.093. NGC 4192 on its own reaches near zero at 8.025 and +0.190 at 8.200. The ensemble transition therefore does not locate a universal within-galaxy zero. [Per-host terms](contributions.csv) · [Individual curves](galaxies.csv)

### 5.2   A consequential difference in selection

The manuscript specifies secure H II classifications in both diagrams. The plotting cells read the HII-labelled products. In both the release and working SFR+Z.py, mask_classified2_N2_HII requires a central H II class while the error tests use the union of H II and composite. The class-2 selection also includes branches in which non-Balmer lines fail QC. See [the working script](../../../../../extended/SFR+Z.py), lines 2219–2257, 2325–2328, 2408–2411, 2459, 2482–2536 and 2675. The independent NII_BPT and SII_BPT flags test full detections and the stable individual class. On the live maps [715,707 entries](selection.csv) enter the nominal pool before trimming, representing 55,934 distinct host–spatial-bin combinations. Among them 511,796 have both flags 1, 139,321 have a negative flag, and another 64,590 have full detections and at least one ambiguous class. A negative flag also allows invalid ratios. It cannot always be identified with an undetected line.

| Operator on current maps | $\rho_s$ in bin 2 | $\rho_s$ in bin 3 | Upward line interpolation |
|---|---:|---:|---:|
| Notebook, nominal HII | −0.1855 | +0.1250 | 7.599 |
| Both flags nonnegative, same density edges | −0.0195 | +0.2494 | 7.424 |
| Both flags 1, same edges | −0.0023 | +0.2469 | 7.403 |
| Both flags 1, recompute percentiles | −0.0038 | +0.2478 | 7.404 |
| Subtract galaxy means in each common bin | −0.1847 | +0.1119 | 7.608 |
| Pool twelve-bin per-galaxy offset maps into the six bins | −0.1953 | +0.1015 | 7.620 |
| Equal total weight per spatial bin after clipping | −0.1715 | +0.0930 | 7.616 |
| Equal total weight per contributing galaxy after clipping | −0.0751 | +0.2034 | 7.490 |

The secure test intersects the nominal pool with the two flags. Its second coefficient is close enough to zero that a firm negative sign needs independent uncertainty analysis. This is a material sensitivity of the *current* products. It does not reconstruct the historical strict sample. In the equal-galaxy test the first coefficient becomes +0.222, introducing a separate downward line crossing at 7.316. Two of six galaxies there have only two or three spatial bins each. Equal weights were applied directly to both marginal rank CDFs and the covariance after the original clipping. The equal-galaxy result is a support warning.

Across the 13 whole-host deletions with re-estimated percentiles the upward interpolation ranges from 7.497 to 7.735. The range describes host sensitivity. A confidence interval would require a population sampling model. The nominal curve gives 7.607 without clipping, 7.604 with twelve central-percentile bins and 7.616 without both EW and dispersion cuts. Using the four diagnostics on common finite HII support before each diagnostic's clipping leaves the upward O3N2-M13 and O3N2-C20 profiles, D16 positive in every bin, and PG16 downward. An O3N2 rank reversal alone cannot identify the sign of the physical oxygen response.

[Cached individual outputs](cached_individual.csv) contain four release and five working points out of 52 with nominal $p>0.01$. In particular the working NGC 4192 bin near 8.025 has $p=0.797$. The eligibility test does not require a p-value threshold. These are nominal software values with replicated Voronoi data and spatial dependence. Use galaxy-level sampling and matched spatial support for a population test.

## 6   What would distinguish this mechanism?

Measure the joint distribution of independently constrained surviving initial and newly supplied gas at several stellar densities, including covariance with depletion time. For the common-endpoint model, compute the pair weights in (1) and check whether the independently predicted critical ratio can be reached. A covariance of the log factors at least as large as the smaller log variance excludes a finite crossing under the Gaussian hypotheses. Test over the actual footprint using both the historical plotting rule and the explicit secure classification, with homogeneous spatial support. A successful prediction must reproduce the diagnostic and selection dependence or identify why physical oxygen and line-inferred ranks differ. A common clock with a self-consistent gas history is essential. No environmental extension, chemical calibration, or integrated inversion is inferred here.

## Reproduction

From this directory run the following commands. The first two operate locally. The third reads the public arXiv PDF into memory and checks it against the local ZIP.

~~~sh
/opt/miniconda3/envs/ICRAR/bin/python -B component_ranks.py
/opt/miniconda3/envs/ICRAR/bin/python -B paper1.py
/opt/miniconda3/envs/ICRAR/bin/python -B compare_public.py
~~~

The checks used NumPy 2.2.6, SciPy 1.15.2, Astropy 7.0.2, pandas 2.2.3 and PyMuPDF 1.27.2.3. Existing maps are read only. The calculation writes only CSV files beside the scripts. The external PDF content hash is recorded for version checks. Neither notebook nor any science pipeline was executed.
