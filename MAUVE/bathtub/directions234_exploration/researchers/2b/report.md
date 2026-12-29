# D2B · Which histories could have produced the same maps?

**The present maps leave even the ordering of molecular supply undetermined.** Two regions can have identical initial and final stellar, atomic, molecular and oxygen columns, the same exposure and the same recent mean SFR, yet finish with supply rates in a ratio of three. This first result allows the conversion rate to vary. With time-independent coefficients and two-way exchange, the same final columns and molecular abundance derivative admit either sign of the net transfer.

One extra measurement can suffice within a narrower model. If the supply has a known time dependence over a recent interval and the molecular depletion and loss rates are fixed, a single independent weighted mean SFR over that interval can recover the present supply. The initial molecular and stellar columns then drop out. Section 4 shows why the shape assumption matters.

These are identifiability results and constructed possibilities. Section 6 measures sky coverage. Neither inversion scale enters the calculation. The [fixed design](freeze.md) precedes calculation.

## 1 · State and fluxes

Use a fixed disc patch with no external replenishment, stripping or lateral transport. Both gas columns include helium. A column has units $M_\odot\,{\rm pc}^{-2}$ and a surface rate has units $M_\odot\,{\rm pc}^{-2}\,{\rm Gyr}^{-1}$, equal to $10^{-3}\,M_\odot\,{\rm yr}^{-1}\,{\rm kpc}^{-2}$. Oxygen abundances $Z_{\rm HI}$ and $Z_{\rm gas}$ are linear oxygen mass fractions. Use prompt return to molecular gas, instantaneous mixing within each phase and feedback that carries the molecular composition out of the patch.

Let $F$ be gross H I to molecular conversion and $D$ gross reverse conversion, both non-negative surface rates. The signed net conversion is $F-D$. The Paper II supply $\Sigma_\Phi$ equals $F$ in the one-way case. Extending its mass equation to $F-D$ allows negative values, beyond the positive conversion-time law in Paper II. Ejected gas is counted once in $\eta\Sigma_{\rm SFR}$. If outflow is included in net non-stellar replenishment as in the [August supply note, equations 7–9](../../../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md), the result is $F-D-\eta\Sigma_{\rm SFR}$.

Use [Paper I, equations 16–20](https://arxiv.org/html/2605.31412v1#S4), [Paper II, §6.1](../../../../../further/paper2.tex) and the oxygen-specific version of the [consolidation, §2](../../../direction1_consolidation/direction1.md). Keep the two oxygen budgets separate.

$$
\begin{aligned}
\Sigma_{\rm SFR}&=\Sigma_{\rm H_2}/\tau_{\rm dep},&
\dot\Sigma_\star&=(1-R)\Sigma_{\rm SFR},\\
\dot\Sigma_{\rm HI}&=-F+D,&
\dot\Sigma_{\rm H_2}&=F-D-(1-R+\eta)\Sigma_{\rm SFR},\\
\frac{d(\Sigma_{\rm HI}Z_{\rm HI})}{dt}
  &=-Z_{\rm HI}F+Z_{\rm gas}D,\\
\frac{d(\Sigma_{\rm H_2}Z_{\rm gas})}{dt}
  &=Z_{\rm HI}F-Z_{\rm gas}D
    +y_{\rm O}(1-R)\Sigma_{\rm SFR}
    -Z_{\rm gas}(1-R+\eta)\Sigma_{\rm SFR}.
\end{aligned}
\tag{1}
$$

The sum of both gas columns and locked mass changes at $-\eta\Sigma_{\rm SFR}$. Internal conversion cancels from the combined oxygen budget. Subtract each abundance times its mass equation from its oxygen equation.

$$
\begin{aligned}
\Sigma_{\rm H_2}\dot Z_{\rm gas}
  &=y_{\rm O}(1-R)\Sigma_{\rm SFR}-(Z_{\rm gas}-Z_{\rm HI})F,\\
\Sigma_{\rm HI}\dot Z_{\rm HI}
  &=(Z_{\rm gas}-Z_{\rm HI})D .
\end{aligned}
\tag{2}
$$

For the examples, $R=0.4$, $\eta=0.4$, $\tau_{\rm dep}=2$ Gyr and $y_{\rm O}=0.01$ per stellar mass locked. Hence the molecular consumption coefficient $\gamma_{\rm H_2}=(1-R+\eta)/\tau_{\rm dep}=0.5$ per Gyr and oxygen production per unit molecular mass $p_{\rm O}=y_{\rm O}(1-R)/\tau_{\rm dep}=0.003$ per Gyr. These illustrative constants impose no initial balance. Stellar growth is included exactly. All rates below use the units above.

## 2 · Three degeneracies with strictly constant coefficients

Take $D=0$, $F=\Sigma_{\rm HI}/\tau_{\rm conv}$ with $\tau_{\rm conv}=2$ Gyr. The atomic removal coefficient then equals $\gamma_{\rm H_2}$. Over exposure $T$, gas added a lookback time $v$ ago contributes $F(T)e^{\gamma_{\rm H_2}v}e^{-\gamma_{\rm H_2}v}dv=F(T)dv$ to the surviving column. Its average residence is $T/2$. The [December programme, §§1.1–2.2](../../../20261219%20MAUVE%20Bathtub%20Model.md) gives the resulting decomposition.

$$
\begin{aligned}
\Sigma_{\rm retained}&=\Sigma_{\rm H_2}(0)e^{-\gamma_{\rm H_2}T},\\
\Sigma_{\rm H_2}(T)&=\Sigma_{\rm retained}+TF(T),\\
\Sigma_{\rm H_2}(T)Z_{\rm gas}(T)
 &=\Sigma_{\rm retained}[Z_{\rm gas}(0)+p_{\rm O}T]
   +TF(T)[Z_{\rm HI}+p_{\rm O}T/2].
\end{aligned}
\tag{3}
$$

Set $\Sigma_{\rm H_2}(T)=10$, $\Sigma_{\rm SFR}(T)=5$ and $\Sigma_\star(T)=200$. Given $F(T)$, the initial H I column is $\tau_{\rm conv}F(T)e^{\gamma_{\rm H_2}T}$. Set the initial stellar column to 200 minus the mass locked over the interval. The locked mass is $(1-R)/(1-R+\eta)$ times the decrease of the sum of the gas columns, by (1). Each row below describes two histories with the same present molecular oxygen column. [All inputs and endpoints](histories.csv) retain more digits.

| Freedom across the pair | $T$ in Gyr | $\Sigma_{\rm H_2}(0)$ | $Z_{\rm gas}(0)$ | $Z_{\rm HI}$ | Final molecular oxygen | $F(T)$ |
|---|---|---|---|---|---|---|
| Initial molecular state | 0.2 | 10.168, 8.841 | 0.005635, 0.006075 | 0.003 | 0.060 | 4, 10 |
| Initial column and supply composition | 0.2 | 10.168, 8.841 | 0.0056 | 0.0034, 0.0049 | 0.060 | 4, 10 |
| Exposure and initial H I | 0.1, 0.2 | 10.4 | 0.008885 | 0.003 | 0.091199 | 1.072, 2.948 |

In the last row let $r_i=10.4e^{-\gamma_{\rm H_2}T_i}$. Substitute $T_iF(T_i)=10-r_i$ into (3). Equating the two final oxygen columns requires

$$
Z_{\rm gas}(0)-Z_{\rm HI}
=\frac{p_{\rm O}}{2}
\frac{T_2(10+r_2)-T_1(10+r_1)}{r_1-r_2}.
$$

This gives two admissible ages even when both initial molecular quantities and the supply composition are known. The initial stellar masses in §2 differ slightly between histories. A resolved H I measurement plus a known conversion law would distinguish them. Section 4 keeps the initial stellar masses and both gas phases fixed.

For general one-way exponential supply with constant decay coefficient $\gamma_{\rm HI}$, replace $T$ in the **mass** equation by the accumulation time

$$
\tau_{\rm accumulation}(T)=\int_0^T e^{(\gamma_{\rm HI}-\gamma_{\rm H_2})v}\,dv .
$$

For two regions and a common positive accumulation time, $\Delta F>0$ holds exactly when $\Delta\Sigma_{\rm retained}<\Delta\Sigma_{\rm H_2}(T)$. A one-sided bound on their difference suffices for an ordering. With different exposures and positive surviving supplied masses, $F_1>F_2$ requires and suffices that

$$
\frac{\Sigma_{{\rm H_2},1}-\Sigma_{{\rm retained},1}}
     {\Sigma_{{\rm H_2},2}-\Sigma_{{\rm retained},2}}
>
\frac{\tau_{{\rm accumulation},1}}{\tau_{{\rm accumulation},2}}.
\tag{4}
$$

This criterion needs a bound on the ratio of times. Absolute rates need the dimensional scale. When a supplied mass is zero and accumulation time is positive and finite, its rate in this family is zero. At zero exposure the reservoir gives no current rate.

An alternative uses the first and second bracketed abundances in (3), $Z_{\rm retained}$ and $Z_{\rm supplied}$. Eliminating $\Sigma_{\rm retained}$ gives

$$
F(T)=\frac{\Sigma_{\rm H_2}(T)(Z_{\rm retained}-Z_{\rm gas})}
{\tau_{\rm accumulation}(T)(Z_{\rm retained}-Z_{\rm supplied})}.
$$

For unequal coefficients the supplied endpoint uses the survival-weighted mean residence time in place of $T/2$. A common unknown positive denominator cancels from an ordering. For equal present molecular columns even the common retained endpoint drops out of that ordering. For differing columns, a bound on it must keep the numerator difference on one side of zero. Equal endpoint abundances erase this compositional information completely. A shrinking contrast magnifies the absolute sensitivity to $Z_{\rm gas}$ as $\Sigma_{\rm H_2}/(\tau_{\rm accumulation}|Z_{\rm retained}-Z_{\rm supplied}|)$. The endpoints refer to accumulated enrichment, distinct from the instantaneous phase contrast in (2).

## 3 · A single temporal constraint can replace the initial state

Assume one-way supply has the exponential shape only over a known recent window $W$ and that $\tau_{\rm dep}$ and the two rate coefficients are fixed there. Integrate the molecular equation backwards by $v\le W$.

$$
\Sigma_{\rm H_2}(T-v)
=e^{\gamma_{\rm H_2}v}
\left[\Sigma_{\rm H_2}(T)-F(T)\tau_{\rm accumulation}(v)\right].
$$

For any known non-negative weighting function $w(v)$ normalized to unit integral, use $\Sigma_{\rm H_2}=\tau_{\rm dep}\Sigma_{\rm SFR}$ inside the weighted average. Rearranging gives

$$
F(T)=
\frac{\displaystyle\Sigma_{\rm H_2}(T)\int_0^W w(v)e^{\gamma_{\rm H_2}v}dv
 -\tau_{\rm dep}\int_0^W w(v)\Sigma_{\rm SFR}(T-v)dv}
{\displaystyle\int_0^W w(v)e^{\gamma_{\rm H_2}v}\tau_{\rm accumulation}(v)dv}.
\tag{5}
$$

The denominator is positive if the measurement samples earlier times. A common unknown $\gamma_{\rm HI}$ drops out of the ranking when $w,W,\gamma_{\rm H_2}$ are shared. The numerator difference alone sets the order. For a uniform window the second term in the numerator equals $\tau_{\rm dep}[\Sigma_\star(T)-\Sigma_\star(T-W)]/[(1-R)W]$ without stellar migration or delayed mass loss. Today's stellar column alone misses the earlier boundary.

The denominator tends to $W/2$ for a short uniform window. An error in the numerator then grows as $2/W$ in the inferred rate. For known coefficients the variance is the variance of the entire numerator, including the cross term, divided by the denominator squared. Substituting the same tracer for the instantaneous and averaged SFR loses the independent constraint if it was already used to set $\tau_{\rm dep}$. An independently known depletion time would allow a calibrated temporal tracer and the molecular column to enter (5) directly.

## 4 · A variable one-way conversion rate defeats any finite set of SFR averages

Start with atomic, molecular and stellar columns $(12,10,200)$ and $Z_{\rm HI}=0.003$, $Z_{\rm gas}(0)=0.006$. Let $T=0.04$ Gyr and use baseline $F=6$. Over only the final $W=0.01$ Gyr set $x=(t-T+W)/W$, $P(x)=x^4(1-x)^3$. Primes on $P$ denote derivatives in $x$. Add one of the following two perturbations to the baseline molecular history, with $a=3$ in surface-rate units.

$$
\begin{aligned}
\delta\Sigma_{\rm H_2}
 &=\pm\frac{aW}{6}\left[P''+\gamma_{\rm H_2}W P'\right],\\
\delta F
 &=\delta\dot\Sigma_{\rm H_2}+\gamma_{\rm H_2}\delta\Sigma_{\rm H_2}\\
 &=\pm\frac{a}{6}
 \left[P'''+2\gamma_{\rm H_2}W P''+(\gamma_{\rm H_2}W)^2P'\right].
\end{aligned}
\tag{6}
$$

At $x=0$ both perturbations vanish. At $x=1$ the molecular perturbation vanishes and $P'''(1)=-6$, so the supplies differ by $2a$. The bracket in the last line lies in $[-6,6]$. To verify this on the full interval, expand it as $\sum_j c_jx^j$. Its degree-ten Bernstein coefficients are $\sum_{j\le i}c_j\binom{i}{j}/\binom{10}{j}$ for $0\le i\le10$, each in $[-6,6]$ by exact rational arithmetic in [histories.py](histories.py). The Bernstein basis is non-negative and sums to one. Consequently $3\le F\le9$, the atomic column stays above 11 and $\tau_{\rm conv}(t)=\Sigma_{\rm HI}(t)/F(t)$ remains positive and finite.

Two independent integrals vanish. First, integrating $P''+\gamma_{\rm H_2}WP'$ gives the endpoint difference of $P'+\gamma_{\rm H_2}WP$, which vanishes. Thus both histories form the same stellar mass over the last 10 Myr and over the entire exposure. Integrating the first line defining $\delta F$ gives zero total extra conversion, so final H I and atomic oxygen agree.

Second, subtract $Z_{\rm HI}$ times the molecular mass equation from its oxygen equation. Since $D=0$ the atomic abundance is constant. The difference of the two histories then obeys

$$
\frac{d}{dt}
\left[e^{\gamma_{\rm H_2}t}\delta\left(\Sigma_{\rm H_2}(Z_{\rm gas}-Z_{\rm HI})\right)\right]
=p_{\rm O} e^{\gamma_{\rm H_2}t}\delta\Sigma_{\rm H_2}.
$$

The integral on the right is proportional to the endpoint difference of $e^{\gamma_{\rm H_2}Wx}P'$, also zero. Thus final molecular oxygen agrees. Positive supply and positive initial gas ensure positive molecular columns. In every example with (1), the larger of the two abundances grows at most at $p_{\rm O}$ and the smaller cannot decrease, by (2). All calculated initial abundances plus $p_{\rm O}T$ remain far below one.

| Shared final H I | Molecular | Stars | Molecular oxygen | SFR | Last 10 Myr mean SFR | $F$ | $\dot\Sigma_{\rm H_2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 11.76 | 10.039603 | 200.120238 | 0.060715 | 5.019801 | 5.017347 | 3 | −2.019801 |
| 11.76 | 10.039603 | 200.120238 | 0.060715 | 5.019801 | 5.017347 | 9 | +3.980199 |

**Strict rank reversal follows even for unequal molecular columns.** Give a second patch a factor $1<c<3$ more gas and scale all gas and oxygen columns, rates and newly locked stellar mass by $c$. Set its initial stellar mass to give the first patch's final stellar mass. This stays positive. Assign the first patch the low-rate history and the second the scaled high-rate history, then interchange the two perturbation signs. The data in each patch remain identical while $3<9c$ changes to $9>3c$. Both worlds preserve the same strict molecular ranking.

**General proof.** Let smooth perturbations $h(t)$ of the molecular column vanish near the initial time and at the final time. Impose the two zero integrals above and any finite number of linear SFR averages with integrable temporal kernels. If the final derivative were fixed, the functional $h\mapsto h'(T)$ would annihilate the common kernel of these finitely many moments. It would therefore factor through their finite-dimensional image and equal integration against a linear combination of their kernels. Testing on smooth functions supported inside the interval forces this combined kernel to vanish almost everywhere. A smooth function equal to $t-T$ near the end and zero near the start has derivative one, a contradiction. Perturbations of either sign with sufficiently small amplitude preserve strict positivity around any interior reference history. Even a strictly falling reference supply with derivative bounded away from zero admits small smooth perturbations preserving monotonicity. The amplitude in (6) illustrates possibility, without asserting how rapidly real clouds convert gas.

## 5 · Reverse conversion and the extra constraint for each rate

Set $F=k_{\rm form}\Sigma_{\rm HI}$ and $D=k_{\rm diss}\Sigma_{\rm H_2}$ for constant positive coefficients in each history. Fix final columns $(10,10,200)$ for H I, molecular gas and stars, and final oxygen columns $(0.03,0.06)$ for H I and molecular gas. At $T=0.04$ Gyr choose the two coefficients by dividing each terminal flux in the table by 10. Equation (1) is linear in the five columns. Applying its matrix exponential backwards gives the unique initial vector for each chosen pair. All initial columns are positive. The forward matrix has non-negative off-diagonal entries, so positive states remain positive. The abundance bound from §4 applies.

| $F$ | $D$ | $F-D$ | $\dot\Sigma_{\rm H_2}$ | $\dot Z_{\rm gas}$ per Gyr | $\dot Z_{\rm HI}$ per Gyr |
|---:|---:|---:|---:|---:|---:|
| 8 | 4 | +4 | −1 | 0.0006 | 0.0012 |
| 8 | 12 | −4 | −9 | 0.0006 | 0.0036 |
| 14 | 10 | +4 | −1 | −0.0012 | 0.0030 |

The first two histories reverse net transfer at fixed molecular enrichment rate. The first and third share molecular growth and differ in gross turnover. A negative net transfer has no positive replenishment time under Paper II.

| Quantity sought | Extra information sufficient given (1) |
|---|---|
| Net conversion | The scalar $\dot\Sigma_{\rm H_2}+(1-R+\eta)\Sigma_{\rm SFR}$, or $-\dot\Sigma_{\rm HI}$. For a sign, a one-sided bound on either combination suffices. Unmeasured external H I sources would enter the second route. |
| Gross formation | If $Z_{\rm gas}\ne Z_{\rm HI}$, divide $y_{\rm O}(1-R)\Sigma_{\rm SFR}-\Sigma_{\rm H_2}\dot Z_{\rm gas}$ by that contrast. A measurement of the derivative alone fixes only a product if the contrast is unknown. A direct formation flux or net conversion plus one directional rate also suffices. |
| Destruction | If the contrast is known and nonzero, divide $\Sigma_{\rm HI}\dot Z_{\rm HI}$ by $Z_{\rm gas}-Z_{\rm HI}$, or subtract net conversion from gross formation. |
| Ordering of net conversion from gross formation | The exact test is $\Delta D<\Delta F$ for a positive net difference. A one-sided bound on the difference of destruction rates can suffice even without either absolute destruction rate. |
| Absolute one-way rate with known phase history | One independently measured retained column with known accumulation time, or the single moment in (5) with the stated dynamical inputs. No finite set of ordinary SFR averages suffices for unrestricted histories. |

When the phase abundances coincide, both dilution terms vanish. Even with perfect growth and both abundance derivatives, adding the same positive quantity to $F$ and $D$ is then invisible instantaneously. Near coincidence the effect of derivative errors scales as the inverse contrast. For a nonzero contrast, adding equations (2) gives

$$
F-D=\frac{y_{\rm O}(1-R)\Sigma_{\rm SFR}
-\Sigma_{\rm H_2}\dot Z_{\rm gas}-\Sigma_{\rm HI}\dot Z_{\rm HI}}
{Z_{\rm gas}-Z_{\rm HI}} .
$$

The sign of the contrast suffices to determine the net sign from a known numerator. A common unknown positive contrast preserves the numerator ranking. Molecular boundary fluxes, phase-dependent recycling or selective winds would require independent corrections.

## 6 · Can MAUVE and ALMA provide the missing constraints?

**H I with a broader beam.** A common conversion time across a single beam gives $\langle F\rangle=\langle\Sigma_{\rm HI}\rangle/\tau_{\rm conv}$ for one-way conversion. Two cells of positive weights $w_1,w_2$ and measured beam column $B$ allow every difference

$$
-\frac{B}{w_2\tau_{{\rm conv},2}}\le F_1-F_2\le
\frac{B}{w_1\tau_{{\rm conv},1}}.
$$

The extrema put all H I in one cell. Strict positivity approaches the endpoints. This is a sharp H I-only interval for fixed positive times and one measurement. Across several beams a desired linear contrast is recoverable from noiseless linear measurements for arbitrary strictly positive columns precisely when its coefficient vector lies in the row space of the beam matrix. Otherwise a small perturbation in the null space preserves positivity and every measurement while varying that contrast. At finite noise, conditioning governs usefulness. One further independent contrast suffices in the two-cell example. Even resolved H I requires a bound on the conversion-time ratio to order rates, or an absolute conversion calibration to set their scales.

**CO and reuse of oxygen.** For the thin-disc convention $\Sigma_{\rm H_2}=\alpha_{10}I_{21}\cos i/R_{21}$, the two CO lines enter as a brightness-temperature ratio. To preserve the ordering of two intensities at common inclination, it suffices that $I_{21,1}/I_{21,2}>(\alpha_{10,2}/R_{21,2})/(\alpha_{10,1}/R_{21,1})$ when the first intensity is larger. This gives an ordering of molecular columns only. In particular, [Sun et al. 2022, equation 2](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/8797844a-4d0e-4fc0-a5fa-ea27824270fe/content#page=4) illustrate a power-law dependence $\alpha_{10}\propto (Z')^{-1.6}$. Their choice is an example of a prescription, not a fit to these targets.

If an input oxygen estimate $z=12+\log_{10}({\rm O/H})$ sets $\alpha_{10}\propto10^{-\beta z}$, then at fixed $I_{21},i,R_{21}$ the inferred log column has slope $-\beta$ against that same $z$. For an oxygen-based rate proportional to $\Sigma_{\rm H_2}(Z_{\rm retained}-Z_{\rm gas})$ at fixed richer retained endpoint, the log slope becomes $-\beta-Z_{\rm gas}/(Z_{\rm retained}-Z_{\rm gas})$ for fixed hydrogen mass fraction. Shared measurement errors alone contribute $-\beta\,{\rm Var}(\epsilon_z)$ to the log-column covariance with $z$ when other errors are independent. Testing dilution requires holding out oxygen from the entire supply estimator, including the CO conversion, or predicting an independent observable with the shared errors propagated. A second reduction of the same line fluxes cannot establish causal independence.

**Observed coverage.** [VERTICO II, §2 and Table 1](https://orca.cardiff.ac.uk/id/eprint/150877/1/pdf.pdf#page=3) lists IC 3392 and NGC 4654. The local CO headers record ALMA and PHANGS-ALMA pipeline v3.0. The test uses those local products on VERTICO targets. Their identity with the original VERTICO public release is unverified. The two files labelled 9as have different actual beam sizes.

At each CO grid centre spaced 10 arcsec apart, project the circular Gaussian beam onto the MUSE grid. Integrate the weights of usable pixels and of strict M13 pixels separately, normalized by the entire Gaussian area. Truncate at five Gaussian standard deviations. Require at least 90% usable weight, positive finite CO error and strict moment S/N at least 3. The [optical selection](../../../direction1_consolidation/direction1.md) follows Appendix B, checking the stored abundances against [Marino et al. 2013, §3.1, equation 2](https://arxiv.org/pdf/1307.5316#page=8). Strict weight is the fraction of the full beam occupied by these pixels.

| Target | FWHM at 16.5 Mpc | Usable centres | CO detections | Median strict weight | Strict weight ≥50% | ≥90% |
|---|---|---:|---:|---:|---:|---:|
| IC 3392 | 8.55 arcsec, 684 pc | 16 | 14 | 25.5% | 5 | 0 |
| NGC 4654 | 9.00 arcsec, 720 pc | 190 | 162 | 57.5% | 93 | 33 |

Every detected centre has some strict weight within five standard deviations, yet only 33 of 162 in NGC 4654 and none of 14 in IC 3392 reach 90%. A finite local metallicity somewhere in the beam is a weak criterion. The area fractions quantify spatial support. Measuring the full molecular oxygen column would require $\langle\Sigma_{\rm H_2}Z_{\rm gas}\rangle$ with a calibrated tracer of the gas mass missed by optical selection. Beam-weighted area alone gives no such mass fraction. The grid centres overlap and the optical maps share gas bins. These counts carry no independent-sample or population interpretation. The CO threshold uses formal map errors and a strict mask, with no completeness correction. No H I map or phase rate was inferred here.

## 7 · Reproduction and interpretation

From this folder run

~~~sh
/opt/miniconda3/envs/ICRAR/bin/python -B histories.py
/opt/miniconda3/envs/ICRAR/bin/python -B footprint.py
~~~

[histories.py](histories.py) independently propagates the nonlinear flux equations using DOP853 and checks the analytic or matrix-exponential endpoints, gas and oxygen balances and the rational positivity certificate. The largest absolute endpoint discrepancy for the 11 histories was $1.42\times10^{-13}$ in column units. A supplementary algebra check of (5) using $W=T$ and $w(v)=2v/T^2$ recovered all six one-way constant-coefficient rates within $4.8\times10^{-14}$ in surface-rate units. This precision checks arithmetic on noiseless histories. [histories.csv](histories.csv) includes the initial and final conditions, derivatives and verification errors. Blank means or inferred rates mark comparisons where that quantity was unused.

[footprint.py](footprint.py) reads the five MAUVE products per galaxy listed in [inputs.csv](../../../direction1_consolidation/tables/inputs.csv) and the local CO/products_v0.3 galaxy directories using the 7m+tp_co21_9as_strict_mom0 and emom0 FITS maps. It checks units, WCS, actual beams, both strict optical counts against [coverage.csv](../../../direction1_consolidation/tables/coverage.csv), and the M13 relation. [beam_grid.csv](beam_grid.csv) and [support.csv](support.csv) preserve the grid and the selected counts.

The [August model comparison, §§6 and 9](../../../20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md) separates competing drivers. The [August FMR derivation, §§3–4](../../../20260831_FMR_Derivation_and_High_Mass_Inversion.md) eliminates time under a prescribed supply history. The counterexamples here explain the distinction for local data. A successful fit to instantaneous mass and oxygen gives no independent test of the supply history used to assign regions to the two sides of a proposed inversion.
