# Can four maps order the present molecular supply?

Independent analysis D2A · 29 December 2026 · [Fixed inputs](freeze.md)

The molecular column and SFR give a depletion time. A nebular abundance adds a constraint on the time spent in the gas, provided we know how enriched the gas was when it entered. The stellar column can limit the amount of gas consumed since entry. **With free initial conditions and an unknown onset, the four present values alone allow every nonnegative supply and either ordering of two regions.** Sections 4–6 give sharp conditional bounds and a way to order regions with different, unknown exposure times. The conditions involve the chemistry of the initial and arriving gas and an inequality on the supply history.

## 1 · Start with both conservation equations

Use a fixed deprojected area with the same helium convention for all gas masses. $\Sigma_{\rm H_2}$ refers to the molecular reservoir including associated helium, $\Sigma_\star$ to stars and remnants, and both rates to mass per area per time. $Z_{\rm gas}$ and $Z_\Phi$ denote linear oxygen mass fractions. For instantaneous recycling with fraction $R$, oxygen yield $y_{\rm O}$ per locked mass, prompt mixing and a well-mixed loss of $\eta\Sigma_{\rm SFR}$, the balances are

$$
\begin{aligned}
\frac{d\Sigma_{\rm H_2}}{dt}
 &=\Sigma_\Phi-(1-R+\eta)\Sigma_{\rm SFR},\\
\frac{d(\Sigma_{\rm H_2} Z_{\rm gas})}{dt}
 &= Z_\Phi\Sigma_\Phi +y_{\rm O}(1-R)\Sigma_{\rm SFR}
       -Z_{\rm gas}(1-R+\eta)\Sigma_{\rm SFR}.
\end{aligned}
$$

Expand the derivative on the left of the second equation. Subtract $Z_{\rm gas}$ times the first equation, then solve each equation for the same present supply,

$$
\begin{aligned}
\Sigma_{\rm H_2}\frac{dZ_{\rm gas}}{dt}
 &=y_{\rm O}(1-R)\Sigma_{\rm SFR}-(Z_{\rm gas}-Z_\Phi)\Sigma_\Phi,\\
\Sigma_\Phi
 &=\frac{d\Sigma_{\rm H_2}}{dt}+(1-R+\eta)\Sigma_{\rm SFR},\\
\Sigma_\Phi
 &=\frac{y_{\rm O}(1-R)\Sigma_{\rm SFR}
 -\Sigma_{\rm H_2}\,dZ_{\rm gas}/dt}{Z_{\rm gas}-Z_\Phi}
 \quad (Z_{\rm gas}\ne Z_\Phi).
\end{aligned}
\tag{1}
$$

These are the [19 December equations, §2.1](../../../20261219%20MAUVE%20Bathtub%20Model.md) and the oxygen specialization of [Huang et al., Paper I, §4, equations 16–20](https://arxiv.org/html/2605.31412v1#S4). At equal abundances the derivative measures production per gas mass alone. A selective loss adds $(Z_{\rm gas}-Z_{\rm out})\eta\Sigma_{\rm SFR}$ to the first line of (1). An observed stationary abundance imposes the last line with zero derivative. A stationary gas mass imposes the middle line with zero derivative. Neither follows from measuring the four values at one epoch. In particular $\tau_\Phi=\Sigma_{\rm H_2}/\Sigma_\Phi$ can exceed $\tau_{\rm dep}=\Sigma_{\rm H_2}/\Sigma_{\rm SFR}$.

### Exactly what would eliminate the derivatives?

Equating the last two lines of (1) gives

$$
\Sigma_{\rm H_2}\dot Z_{\rm gas}
+(Z_{\rm gas}-Z_\Phi)\dot\Sigma_{\rm H_2}
=\left[y_{\rm O}(1-R)-(Z_{\rm gas}-Z_\Phi)(1-R+\eta)\right]\Sigma_{\rm SFR}.
$$

Changing the supply by $u$ changes $\dot\Sigma_{\rm H_2}$ by $u$ and $\dot Z_{\rm gas}$ by $-(Z_{\rm gas}-Z_\Phi)u/\Sigma_{\rm H_2}$. The combination above stays fixed. A measured **temporal** tangent $s=dZ_{\rm gas}/d\ln\Sigma_{\rm H_2}$ at nonzero $\dot\Sigma_{\rm H_2}$ would suffice. Substitute $\Sigma_{\rm H_2}\dot Z_{\rm gas}=s\dot\Sigma_{\rm H_2}$ into (1),

$$
\Sigma_\Phi=
\Sigma_{\rm SFR}\frac{y_{\rm O}(1-R)+s(1-R+\eta)}
 {Z_{\rm gas}-Z_\Phi+s}.
\tag{2}
$$

A vanishing denominator makes the two constraints dependent if the numerator also vanishes and inconsistent otherwise. Replacing this tangent with a spatial slope requires independently established sampling of a single evolutionary track, fixed parameters, phase ordering and a local tangent. Even two points on that track give a secant. At constant depletion time one independent logarithmic SFR growth rate would also suffice, through $\dot\Sigma_{\rm H_2}=\Sigma_{\rm H_2}\,d\ln\Sigma_{\rm SFR}/dt$. Variable depletion adds $\Sigma_{\rm H_2}\,d\ln\tau_{\rm dep}/dt$. A slope across a snapshot supplies neither derivative.

### What happens under reverse exchange?

Let $F$ and $D$ be gross molecular formation and dissociation rates. For one incoming composition $Z_{\rm HI}$ and well-mixed return to H I, the gas equation contains $F-D$, the oxygen equation $Z_{\rm HI}F-Z_{\rm gas}D$. The subtraction gives $\Sigma_{\rm H_2}\dot Z_{\rm gas}=y_{\rm O}(1-R)\Sigma_{\rm SFR}-(Z_{\rm gas}-Z_{\rm HI})F$. Thus (1) would estimate **net transfer** from the mass change and **gross formation** from the oxygen change, with known nonzero contrast. Without a constraint on $D$ these give different targets. The following bounds use one-way transfer. A known well-mixed dissociation rate proportional to molecular mass can be included in the loss coefficient for the gross rate, with the corresponding change in the stellar fraction of losses. Recycling then changes how we interpret a parcel's entry time.

## 2 · What gas, oxygen and stars remember

Take an interval of duration $T>0$ and write $a$ for time before observation. To display the integral constraints define $G=\Sigma_{\rm H_2}(T)>0$, $S=\Sigma_\star(T)$, $Z=Z_{\rm gas}(T)$ and $\Phi=\Sigma_\Phi(T)$. A subscript 0 denotes a free initial value. Over this interval assume constant $\tau_{\rm dep}=G/\Sigma_{\rm SFR}(T)$, $R$, $\eta$ and $y_{\rm O}$, with $0\le R<1$, $\eta\ge0$ and $\tau_{\rm dep}>0$. Define

$$
k=\frac{1-R+\eta}{\tau_{\rm dep}},\qquad
q=\frac{y_{\rm O}(1-R)}{\tau_{\rm dep}},\qquad
c=\frac{1-R}{1-R+\eta}.
$$

Here $k$ is the fractional loss rate of the molecular gas, $q$ is oxygen fraction produced per time, and $c$ is the stellar share of the removed mass. Multiplication of both budgets by $e^{kt}$ gives the same survival factor for gas and oxygen. Substitute the gas solution into the oxygen production term. A contribution entering at $T-a$ receives production for $a$ units of time,

$$
\begin{aligned}
G &= G_0 e^{-kT}+\int_0^T e^{-ka}\Sigma_\Phi(T-a)\,da,\\
GZ&=G_0e^{-kT}(Z_0+qT)
 +\int_0^T e^{-ka}\Sigma_\Phi(T-a)[Z_\Phi(T-a)+qa]\,da .
\end{aligned}
\tag{3}
$$

This is the retained and supplied decomposition of [Direction 1, §2.1](../../../direction1_consolidation/direction1.md), now for oxygen. The two terms describe the bookkeeping of a single mixed phase. The supplied column is the surviving part of all arrivals since the chosen start.

If stars remain in the aperture and only prompt return operates, $d\Sigma_\star/dt=(1-R)\Sigma_{\rm SFR}=ck\Sigma_{\rm H_2}$. Integrating the mass balance gives

$$
S-S_0=c\left[G_0+\int_0^T\Sigma_\Phi(T-a)\,da-G\right].
\tag{4}
$$

Divide each surviving contribution in (3) by $G$ to obtain its fraction of the present gas. These fractions define an age distribution, with a point mass $G_0 e^{-kT}/G$ at $T$ and density $\Sigma_\Phi(T-a)e^{-ka}/G$ elsewhere. Denote its averages by angle brackets. Then

$$
Z=\langle Z_{\rm entry}\rangle+q\langle a\rangle,\qquad
1+\frac{S-S_0}{cG}=\langle e^{ka}\rangle
\le H,\qquad H=1+\frac{S}{cG}.
\tag{5}
$$

The last equality follows by multiplying each surviving contribution by $e^{ka}$ to recover its input mass. An unknown $S_0\ge0$ gives an upper limit. At 100 pc stellar motion, mass loss from older populations and aperture evolution can invalidate (4). In that case drop this constraint. A constant stellar column used as a control variable in Paper I is compatible with neglecting small recent growth. Imposing $S-S_0=0$ in (4) for an actively star-forming region would be inconsistent.

### An immediate consistency test

If initial and incoming oxygen never exceeded an independent ceiling $U<Z$, $q>0$ implies a minimum mean residence time $m=(Z-U)/q$. Jensen's inequality applied to (5) gives

$$
T\ge\langle a\rangle\ge m,\qquad
S\ge cG(e^{km}-1).
\tag{6}
$$

Equality in the stellar limit requires age concentrated at $m$ and $S_0=0$. Even an unknown loading is constrained. Substitute $c=(1-R)/(k\tau_{\rm dep})$. The right side is proportional to $\int_0^m e^{ku}du$, increasing strictly in $k$. This bounds the largest admissible $k$ at fixed $R,\tau_{\rm dep},q$. With no enrichment above the independent ceiling this test supplies no positive minimum age.

## 3 · Why non-uniqueness survives strong extra information

For any finite $\Phi\ge0$ pick a sufficiently short interval with constant supply. From (3), $G_0=e^{kT}[G-\Phi(1-e^{-kT})/k]$ tends to $G$ as $T$ tends to zero. Solving (3) and (4) for $Z_0$ and $S_0$ gives values tending to $Z$ and $S$. Thus for interior $0<Z<1$, $G,S>0$, positive $q$ and finite coefficients, every such rate is feasible. The argument also works for any fixed finite exponential decay rate. Apply it separately to two regions or choose the same sufficiently small duration for both. The allowed linear difference spans the real line. Zero supply enriches surviving gas at $q$.

**Even a known age leaves a degeneracy.** The [two exact synthetic examples](twins.csv) share $T=0.5$ Gyr, $k=b=0.5$ Gyr$^{-1}$, $\tau_{\rm dep}=2$ Gyr, $q=0.003$ Gyr$^{-1}$, $Z_\Phi=0.002$, $(G,S,\Sigma_{\rm SFR},Z)=(10,50,5,0.006)$. Columns are in $M_\odot\,{\rm pc}^{-2}$, rates in $M_\odot\,{\rm pc}^{-2}\,{\rm Gyr}^{-1}$, equivalent to $10^{-3}\ M_\odot\,{\rm kpc}^{-2}\,{\rm yr}^{-1}$ per rate unit.

| Present supply | Initial gas | Initial stars | Initial oxygen | Gas derivative | Oxygen derivative per Gyr |
|---:|---:|---:|---:|---:|---:|
| 2 | 11.5562 | 48.3846 | 0.004861 | −3 | +0.0022 |
| 12 | 5.1361 | 48.8284 | 0.009375 | +7 | −0.0018 |

**Even the entire initial state can be known if the history is free.** With constant $Z_\Phi$, a history enters (3)–(4) through the integrals against $1,e^{-ka},ae^{-ka}$. In Gyr units on $0\le a\le1$ set $p(a)=a^3(1-a)^3$ and $h(a)=p'''-2kp''+k^2p'$. Three integrations by parts give zero for all three weighted integrals of $h$. Boundary terms vanish because $p,p',p''$ vanish at both ends and the adjoint operator $-d/da\,(d/da+k)^2$ annihilates those three weights. Yet $h(0)=6$. Adding or subtracting a small multiple of $h$ to $2+a$ preserves positivity and decline in forward time. The [checked histories](history.csv) have present supplies 1.93077 and 2.06923, identical initial conditions for any common admissible starting gas, oxygen and stars, and identical final values. Thus the three integrals leave the present rate free even with a known onset, fixed yield and monotone supply. A history law or a measurement sensitive to the present flux is essential.

## 4 · Sharp intervals when exposure and decay are known

Paper II's molecular balance and atomic solution give $\Sigma_\Phi(T-a)=\Phi e^{ba}$ with $b=\gamma_{\rm HI}$, the total fractional removal rate of H I. Treat this as a history hypothesis. A population calculation with exponential input appears in [Belfiore et al. 2019, equation 7 and Table 1](https://arxiv.org/pdf/1903.05105#page=3). Their §2.3.2 uses total neutral gas. Here the target is molecular gas with arbitrary initial enrichment.

Define three integrals for the supplied material,

$$
\begin{aligned}
A_b(T)&=\int_0^T e^{(b-k)a}da
       =\frac{e^{(b-k)T}-1}{b-k},\\
I_b(T)&=\int_0^T (T-a)e^{(b-k)a}da
       =\frac{A_b(T)-T}{b-k},\\
C_b(T)&=\int_0^T e^{ba}da=\frac{e^{bT}-1}{b}.
\end{aligned}
\tag{7}
$$

Use $A=T$, $I=T^2/2$ for $b=k$ and $C=T$ for $b=0$. Below $A,I,C$ refer to the same $b,T$. The accumulation time is $A$, the mean supplied residence time is $\mu=T-I/A$, and the supplied fraction is $x=A\Phi/G$. Equations (3)–(5) give

$$
\begin{aligned}
G_0&=G(1-x)e^{kT},\\
Z&=(1-x)(Z_0+qT)+x(Z_\Phi+q\mu),\\
1+\frac{S-S_0}{cG}&=(1-x)e^{kT}+x\,C/A.
\end{aligned}
\tag{8}
$$

The last expression decreases strictly with $x$ because $C/A$ averages $e^{ka}$ over ages below $T$. Thus nonnegative gas and stars require

$$
\max\!\left(0,\frac{e^{kT}-H}{e^{kT}-C/A}\right)
\le x\le1 .
\tag{9}
$$

This lower limit measures how much of the gas must have arrived recently to avoid forming more stars than observed. A known $S_0$ gives equality in (8) and a supply independent of the oxygen measurement. It is poorly conditioned for short durations as $e^{kT}-C/A\simeq kT/2$.

For exact oxygen endpoints $Z_{\rm retained}=Z_0+qT$, $Z_{\rm supplied}=Z_\Phi+q\mu$, substitute

$$
\Phi=\frac{G}{A}
 \frac{Z_{\rm retained}-Z}{Z_{\rm retained}-Z_{\rm supplied}}
\tag{10}
$$

when the denominator is nonzero. Equal endpoints require $Z$ to equal that value and leave $x$ unconstrained by oxygen. For independent rectangular uncertainties let $[R_-,R_+]$, $[P_-,P_+]$, $[Z_-,Z_+]$ be intervals on the retained endpoint, supplied endpoint and measurement. Intersect (9) with

$$
(1-x)R_-+xP_-\le Z_+,\qquad
(1-x)R_++xP_+\ge Z_- .
\tag{11}
$$

These are linear inequalities even if endpoint order changes. The intersection is exact because the mixture of two intervals at fixed $x$ fills its interval continuously. Every retained fraction reconstructs $G_0,S_0$ via (8). The endpoints must correspond to physical compositions throughout the interval. Empty intersection rejects the specified combination of assumptions and measurement. Correlated uncertainties require a joint set, with $k,q,A,\mu$ recomputed consistently. For unknown exposure and rates take the union of feasible sets over the allowed values.

The sensitivity in dex at fixed endpoints is $G(\ln 10)Z/(A|Z_{\rm retained}-Z_{\rm supplied}|)$. If $Z_0=Z_\Phi$, $b=k$, the gap is $qT/2$ and this sensitivity scales as $T^{-2}$. With the [specified initial interval](intervals.csv), exact $Z=0.006$, $Z_\Phi=0.002$ and $T=0.5$ Gyr, the permitted rate interval shrinks from $[0,20]$ to $[6.316,10.370]$. An independent $\pm0.03$ dex abundance interval gives $[4.509,11.557]$. At 20 Myr the corresponding interval is $[0,204.02]$. [Kim et al. 2022, §4.1](https://arxiv.org/pdf/2206.09857#page=7) found 5–30 Myr CO visibility across PHANGS systems. Visibility, the age of an individual aperture, the depletion time and the accumulation time have different definitions.

## 5 · Sharp rates with unknown onset

The results in this section allow arbitrary **different** exposure times. They require one independent inequality on the time dependence of the supply and one on the chemistry. They allow time-varying supply composition within the stated limits. Assume $q>0$ and $b\ge0$. Define $f=\Phi/G$ in inverse time and evaluate (7) at a **trial** age $t$. For the exponential history saturating the stipulated inequality, assign every remaining parcel to the initial column,

$$
\begin{aligned}
\text{fraction supplied}&=fA_b(t),\\
\text{mean age}&=t-fI_b(t),\\
J(t,f)=\langle e^{ka}\rangle&=fC_b(t)+(1-fA_b(t))e^{kt}.
\end{aligned}
\tag{12}
$$

Require $0\le fA_b(t)\le1$ and $J(t,f)\le H$. A trial with initial oxygen $U$ and arriving oxygen $V\le U$ gives

$$
Z_{\rm trial}(t,f)
 =U+qt-f\{q I_b(t)+(U-V)A_b(t)\}.
\tag{13}
$$

Whenever $Z_{\rm trial}=Z$ the rate is given explicitly by

$$
m=\frac{Z-U}{q},\qquad h=\frac{U-V}{q},\qquad
f_Z(t)=\frac{t-m}{I_b(t)+hA_b(t)}.
\tag{14}
$$

The time $m$ can be negative. The following statements use the same formulas with different physical meanings for $U,V,b$. Take the extrema only over intervals where the model is physical. A sufficient check for each extremizing witness is $U+qt<1$ with nonnegative initial and incoming fractions. If a hypothesis rules out that witness, its inequality remains a necessary bound.

### 5.1 · Enrichment limits the present supply from above

Suppose $Z_0\le U<Z$, $Z_\Phi(T-a)\le V\le U$ and

$$
\Sigma_\Phi(T-a)\ \ge\ \Phi e^{ba}\quad (0\le a\le T).
\tag{15}
$$

For $b=0$ this holds if the current supply is the minimum over the interval, including any monotonically fading supply. The sharp upper limit on $\Phi$ is $G$ times the **largest** $f_Z(t)$ with $t\ge m$, $f_Z A_b\le1$ and $J(t,f_Z)\le H$. A simple preliminary bound is $\Phi\le G/A_b(m)$ because $T\ge m$ and the surviving supplied mass must fit inside $G$.

**Proof of sharpness.** At fixed $f$ every admissible age distribution contains at least $f e^{(b-k)a}da$ over $[0,T]$. Credit all remaining mass with age $T$ and the highest allowed initial abundance. This gives

$$
Z\le U+q[T-fI_b(T)]-(U-V)fA_b(T).
$$

The right side starts at $U<Z$ for $T=0$. Its first equality with $Z$ occurs at a trial age $t\le T$, with $f=f_Z(t)$. The trial's initial gas is nonnegative since $fA_b(t)\le fA_b(T)\le1$.

It remains to verify that the trial needs no more stars than the actual history. The actual mean age satisfies

$$
\langle a\rangle_{\rm actual}
\ge m+h f A_b(T)\ge m+h f A_b(t)=t-fI_b(t).
$$

The actual age distribution contains the trial's continuous part. The trial puts all remaining mass at $a=t$. Expand the convex function $e^{ka}$ about the tangent at $t$,

$$
e^{ka}=e^{kt}+ke^{kt}(a-t)
 +\underbrace{e^{ka}-e^{kt}-ke^{kt}(a-t)}_{\ge0}.
$$

The actual mean gives at least the trial's linear term. Its residual mass contributes a nonnegative remainder where the trial contributes zero. Therefore $J(t,f)\le\langle e^{ka}\rangle_{\rm actual}\le H$. Conversely, every admitted trial reconstructs an exponential history with $Z_0=U$, $Z_\Phi=V$, $G_0=G(1-fA_b)e^{kt}$ and $S_0=S-cG(J-1)$. This proves attainability. An exponential is the extremizer here even when the allowed histories form a much larger family.

### 5.2 · Dilution limits the present supply from below

Now suppose $Z_0\ge U>Z>V$, $Z_\Phi(T-a)\ge V$ and

$$
\Sigma_\Phi(T-a)\ \le\ \Phi e^{ba}\quad (0\le a\le T).
\tag{16}
$$

This inequality limits how quickly the current supply could have faded from earlier values. $V=0$ is allowed. Then the sharp lower limit is $G$ times the **smallest** $f_Z(t)$ for $t>0$ with $f_Z A_b\le1$ and $J(t,f_Z)\le H$.

**Proof.** For any admissible history, fill the youngest ages first with density $f e^{(b-k)a}$. Stop at $t=T$ or as soon as $f A_b(t)=1$, whichever comes first. Assign remaining gas to age $t$ and abundance $U$, and all supplied gas to $V$. At every age below $t$ this trial contains at least as much cumulative young gas as the original. At and above $t$ its cumulative fraction is one. It has no larger retained fraction. Thus its mean age, oxygen and $J$ are all no larger than the actual values. In particular

$$
Z_{\rm trial}(t,f)\le Z,\qquad J(t,f)\le H.
$$

Using (12)–(14) this means

$$
\max\left\{f_Z(t),\frac{e^{kt}-H}{e^{kt}A_b(t)-C_b(t)}\right\}
 \le f \le \frac{1}{A_b(t)}.
\tag{17}
$$

To see that equality with the chemical bound is achievable at the optimum, write the second term on the left as $f_\star(t)$. The domain where the interval in (17) is nonempty satisfies

$$
\mu(t)=t-\frac{I_b(t)}{A_b(t)}\le m+h,\qquad
\frac{C_b(t)}{A_b(t)}\le H .
$$

Both left sides increase with $t$ because they average increasing functions over an expanding age range. On this domain

$$
f_\star'(t)=
\frac{k e^{kt}[H A_b(t)-C_b(t)]}{[e^{kt} A_b(t)-C_b(t)]^2}\ge0.
$$

Meanwhile $f_Z(t)$ starts at infinity and decreases to its minimum or to the domain boundary, as shown below. The minimum of the maximum in (17) therefore occurs at the first crossover, the minimum of $f_Z$, or the end of the domain, whichever comes first. There $f=f_Z$ and the trial has the measured oxygen and a physical stellar column. This proves the lower limit. Unbounded fading would allow earlier supply to leave a chemical imprint while today's supply approaches zero.

### 5.3 · Finding both extrema by one-dimensional root finding

Differentiating (14), the sign of $f_Z'$ is the sign of

$$
\begin{aligned}
N(t)&=I_b+hA_b-(t-m)\left[A_b+h e^{(b-k)t}\right],\\
N'(t)&=-(t-m)\,[1+(b-k)h]e^{(b-k)t}.
\end{aligned}
$$

For enrichment $N(m)>0$. For dilution $N(0)=mh<0$. On each search interval $N$ is monotone, so it changes sign at most once. Begin at $t=m$ for enrichment and $t\downarrow0$ for dilution. Follow the initial branch until the first of

1. $N(t)=0$,
2. $f_Z(t)A_b(t)=1$, equivalently $\mu(t)=m+h$,
3. $J(t,f_Z(t))=H$.

For enrichment reject $H<e^{km}$ by (6). On the rising branch the mean trial age $m+h f_Z A_b$ increases or stays constant. Increasing $t$ and $f_Z$ adds to the continuous density and moves the residual point mass. The tangent argument of §5.1 gives strictly increasing $J$. Any later trial on the falling branch has an earlier trial at the same rate with smaller or equal $J$. For dilution $J$ increases while $f_Z$ falls, since $\partial_t J=ke^{kt}(1-fA_b)$ and $\partial_f J=C_b-e^{kt}A_b<0$. This justifies the stopping rule and avoids fitting an age. The optimizing $t$ is a possible extreme history, never a measured age.

**Closed form for equal rates.** For $b=k$ and a nonbinding stellar cap, substitute $A=t$, $I=t^2/2$. With $m>0$, $N=0$ gives $t=m+\sqrt{m^2+2mh}$. With $m<0$, $N<0$ and $f_Z A=1$ gives $t=2(m+h)$. Thus

$$
\begin{aligned}
\Phi_{\max}&=\frac{G}{m+h+\sqrt{m^2+2mh}}
\quad (U<Z,\ \text{history satisfying (15)}),\\
\Phi_{\min}&=\frac{Gq}{2(Z-V)}
\quad (V<Z<U,\ \text{history satisfying (16)}).
\end{aligned}
\tag{18}
$$

The lower extremum has zero initial gas. With strictly positive initial gas the bound is approached in the limit. These results allow a short path to a falsifiable prediction for an independently measured rate. They rely on external constraints on oxygen and the rate history. If $q=0$ the age from enrichment is unavailable. If $Z=U$ the two strict tests above do not apply. Formula (11) still works for a specified clock.

## 6 · Which differences and ranks survive?

### A common accumulation time

Let $\Delta X=X_i-X_j$ be a spatial difference in **linear** units and $B_i=G_{0,i}e^{-k_iT_i}$ the surviving initial gas. For common $A>0$, (3) gives

$$
A\Delta\Phi=\Delta G-\Delta B.
$$

If $\Delta B\in[d_-,d_+]$, then $(\Delta G-d_+)/A\le\Delta\Phi\le(\Delta G-d_-)/A$. A positive ordering follows exactly when $\Delta G>d_+$ for an attainable upper limit. Equal retained columns allow ranking without measuring $A$. If instead the initial columns coincide but the ages or fractional losses differ, the retained columns can differ. The ranking argument needs the **surviving** contrast. An absolute rate requires both $B_i$ and $A$, or their joint equivalent. A known common $A$ and a bound on $\Delta B$ can already give a quantitative difference.

With shared oxygen endpoints $Z_{\rm retained}>Z_{\rm supplied}$ and shared $A$, equation (10) gives

$$
A(Z_{\rm retained}-Z_{\rm supplied})\Delta\Phi
 = Z_{\rm retained}\Delta G-\Delta(GZ).
\tag{19}
$$

The supplied endpoint drops out of the sign. For uncertain common retained abundance, evaluate the right side at both ends of its admissible interval after requiring $Z_{\rm retained}\ge\max_i Z_i$ and $Z_{\rm supplied}\le\min_i Z_i$. The right side is affine, so the ordering survives all allowed values exactly when the signs agree strictly at both attainable extremes. In particular, two equal gas columns rank oppositely to oxygen. A region with more gas and strictly lower oxygen has higher supply. More gas and higher oxygen can trade places as the assumed retained endpoint varies. These conclusions require common endpoints, which need verification even within a narrow stellar-density bin. A lower oxygen abundance built into a supply proxy cannot independently demonstrate dilution.

### Different clocks or endpoints

Let $[\ell_i,u_i]$ be independently attainable bounds on $\Phi_i$, including limits approached continuously. Then

$$
\ell_i-u_j\le\Delta\Phi\le u_i-\ell_j.
\tag{20}
$$

The extrema are sharp for independent sets. A positive lower limit certifies the ordering. Shared parameters must be varied jointly in the difference before taking extrema. For example, a common uncertain $A$ cancels from the sign in (19). Marginal intervals can overlap even when every joint model gives the same ordering.

**Synthetic possibility demonstration.** Use $G=10$, $S=50$, $\Sigma_{\rm SFR}=5$, $k=0.5$, $q=0.003$ and the units of §3 for both regions. Independently assume the incoming oxygen is 0.002 and

$$
1\le\frac{\Sigma_\Phi(T-a)}{\Phi}\le e^{b_{\max}a}
$$

for positive supply, allowing identically zero supply as a limit. The physical inputs are chosen to illustrate the test. No observed region has been assigned these oxygen priors.

* A has $Z=0.006$, $Z_0\le0.004$. Apply (15) with $b=0$. The largest possible rate is 5.9416. The equality history has age 2.8733 Gyr.
* B has $Z=0.004$, $Z_0\ge0.006$. Apply (16) with $b_{\max}=0.5$ Gyr$^{-1}$. The smallest possible rate is 7.5000. The limiting all-supplied history has age 1.3333 Gyr.

Thus $\Phi_B-\Phi_A\ge1.5584$ under these conditions, despite unknown and independent exposure times. The first history has constant input. It saturates the monotonicity inequality. The strictly declining case attains the same supremum as the decay rate tends to zero if no positive minimum decay was specified. A finite atomic donor or an independently constrained transfer time can rule out this history. The long illustrative ages demand sustained coefficients, stable apertures and prompt recycling over the full interval. They would need independent support for any physical application.

The [uncertainty test](ranks.csv) keeps all chemical priors and rates fixed, varying the two measured abundances. For independent bounded errors the smallest difference uses lower oxygen in A and higher oxygen in B. The necessary inequalities in §§5.1 and 5.2 both relax in these directions, and the limiting histories attain equality. The last two columns below are individual tests of a common zero-point shift in the two measurements.

| Oxygen error in dex | Minimum $\Phi_B-\Phi_A$, independent | At shared positive shift | At shared negative shift |
|---:|---:|---:|---:|
| 0 | 1.5584 | 1.5584 | 1.5584 |
| 0.01 | 1.0956 | 1.3439 | 1.7872 |
| 0.03 | 0.2005 | 0.9518 | 2.2945 |
| 0.05 | −0.6740 | 0.6006 | 2.8819 |

With exact abundances, raising $b_{\max}$ to $1$ Gyr$^{-1}$ leaves a minimum difference of 0.0620. At $2$ Gyr$^{-1}$ the minimum is −2.1166. Hence the bound on earlier supply matters even for exact oxygen. In the [stellar tests](bounds.csv) replacing $S=50$ by $S=5$ reduces A's upper limit to 5.6245. At $S=1$ (6) rules out A's assumptions entirely. In these examples, the stellar column rules out histories with too much early consumption.

### Ranking with only the signs of chemical change

Suppose A has enriched since onset, B has diluted, and the common incoming oxygen is $V<Z_B<Z_A$. Take $q>0$ and $k>0$ equal across the pair. A needs only $\Sigma_\Phi(T-a)\ge\Phi$ throughout its interval. B needs only $\Sigma_\Phi(T-a)\le\Phi e^{ka}$ throughout its own interval. The exposure times may differ. Then

$$
\frac{\Phi_A}{G_A}<\max\!\left(k,\frac{q}{Z_A-V}\right),
\qquad
\frac{\Phi_B}{G_B}\ge\frac{q}{2(Z_B-V)}.
\tag{21}
$$

To prove the upper bound put $d=(Z_A-V)/q$ and $f=\Phi_A/G_A$. At least $fA_0(T)$ of the gas was supplied. Its mandatory age density is $fe^{-ka}$. Assign everything else age $T$ and initial abundance $Z_A$, an upper limit because $Z_{0,A}<Z_A$. Thus

$$
dfA_0(T)\le\langle a\rangle
 \le T-fI_0(T)=A_0(T)+(k-f)I_0(T).
$$

If $f\ge\max(k,1/d)$, the left side is at least $A_0$ and the right side at most $A_0$. Equality requires $f=k=1/d$. In that case $1-f A_0=e^{-kT}>0$, so assigning the remaining gas abundance $Z_A$ strictly overestimates its entry abundance. This excludes equality. For B, set $x$ equal to its supplied fraction and $f=\Phi_B/G_B$. Dilution requires $x>0$. Its supplied age density is at most $f$, so $T\ge x/f$, and filling the youngest ages first gives

$$
\langle a\rangle\ge\int_0^{x/f} af\,da+(1-x)x/f
=\frac{x(2-x)}{2f}.
$$

From $Z_{0,B}\ge Z_B$ and (5), $x(Z_B-V)\ge q\langle a\rangle$. Dividing by $x$ proves the second inequality. For a region with no initial molecular gas the same non-strict limit follows at $x=1$ without assigning a fictitious initial composition.

For **equal molecular columns** the sufficient test for $\Phi_B>\Phi_A$ reduces to

$$
Z_A-V\ge 2(Z_B-V),\qquad 2k(Z_B-V)\le q.
\tag{22}
$$

The synthetic pair satisfies (22) even when the stronger initial bounds are removed, provided each change has the stated sign. A common unknown initial abundance strictly between the two measurements would imply these signs. With the weaker assumptions (21) gives $\Phi_A<7.5$ and $\Phi_B\ge7.5$. The margin can approach zero. For A use a constant supply approaching 7.5 from below and choose the interval sufficiently short that the initial abundance reconstructed from (3) is just below the observed abundance. For B approach the all-supplied limit in (18). Thus a strict rank alone offers no noise margin in this example. The tighter chemical priors generated the finite margin above. A snapshot by itself cannot certify which region has enriched or diluted.

### Logarithmic residuals

For positive supplies and supplied fractions,

$$
\log_{10}\frac{\Phi_i}{\Phi_j}
 =\log_{10}\frac{G_i}{G_j}
 +\log_{10}\frac{x_i}{x_j}
 -\log_{10}\frac{A_i}{A_j}.
$$

Even with common $A,B$ the local derivative of $\ln\Phi$ with respect to $\ln G$ is $G/(G-B)$. The rankings coincide but the logarithmic differences generally differ. At fixed $A$ and $B=0$ the two log differences coincide. For a common **linear** residual operator $\delta$ applied to logarithms with the same selection, weights and controls, the same three-term identity applies to $\delta\log_{10}\Phi$. A different fitted trend for each quantity, nonlinear median subtraction, or missing CO measurements can change the result. Zero supply has no logarithm.

The four maps can support one direct diagnostic. On a common positive, matched sample, $\mathrm{SFE}_{\rm mol}=\Sigma_{\rm SFR}/\Sigma_{\rm H_2}$ implies

$$
\begin{aligned}
\mathrm{Cov}(\delta\ln Z,\delta\ln\Sigma_{\rm SFR})
={}&\mathrm{Cov}(\delta\ln Z,\delta\ln\Sigma_{\rm H_2})\\
&+\mathrm{Cov}(\delta\ln Z,\delta\ln\mathrm{SFE}_{\rm mol}).
\end{aligned}
$$

The first term includes both retained and supplied gas. Neither term isolates the present rate, and the identity has no additive Spearman analogue. A single cross-sectional association cannot select the chemical history.

## 7 · What to measure and how to test the inference

* **For an absolute rate**, one independent $\dot\Sigma_{\rm H_2}$ with calibrated sinks closes (1). Alternatively measure the oxygen derivative, the incoming abundance and the prompt yield with a nonzero contrast. A measured atomic column still needs a transfer time in the [Paper II](../../../../../further/paper2.tex) model. A history-specific alternative is $G_0,T,b,k$ or both chemical endpoints and $A$. A present depletion time alone fixes none of these histories.
* **For a sign**, compare regions matched in $\Sigma_\star$, radial range, resolution and coverage. Establish a bound on retained-column contrast with a common $A$, or establish common endpoint order and apply (19). With unmatched ages use (20) only after supplying independent priors of the kind in §5. A free initial abundance near each measured value admits the alternative histories in §3.
* **For a meaningful chemical constraint**, use oxygen throughout, including $y_{\rm O}$. For $z=12+\log_{10}(\mathrm{O/H})$, $Z\simeq16X_{\rm H}10^{z-12}$ with hydrogen mass fraction $X_{\rm H}$, consistent dust depletion and a justified correspondence between nebular and molecular abundances. The metal fraction examples from Direction 1 cannot serve as oxygen priors. One must account for young-star visibility, excitation, shared Balmer errors, CO excitation, missing CO flux, and the covariance caused by metallicity-dependent mass conversion. At coarse resolution compare the beam average of $GZ$ to the beam average of $G$ using common support. A flux-weighted line-ratio abundance generally differs from that mass-weighted mean.
* **For validation**, hold out a separate flux constraint, for example a measured $\Sigma_{\rm HI}/\tau_{\rm conv}$ on matched support with an independent effective transfer time. Check that its ranges overlap the inferred intervals and that every certified ordering survives measurement uncertainties. Failing such a check rejects at least one assumed closure. Agreement with an abundance or SFR used in the inversion cannot independently validate it.

The [August supply note, §§2, 5, 7, 9](../../../20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md) motivates the distinction between net supply, gross formation and required replacement. [August FMR, §4 and Appendix A](../../../20260831_FMR_Derivation_and_High_Mass_Inversion.md) eliminates time for a particular initially empty reservoir. Here free initial gas and stars produce moment limits (5) instead. The [August model comparison, §§6.3, 9.3](../../../20260813%20Analytical%20Models%20of%20the%20FMR%20rFMR%20and%20gFMR.md) and [November 2025 discussion](../../../20251109%20The%20origin%20of%20correlation%20between%20metallicity%20and%20SFR.md) motivate keeping temporal response separate from spatial rank. The local [Paper I](../../../../../further/paper1.tex) conditions on stellar mass over short fluctuations. The optional stellar bound explicitly adds the conservation assumption in (4).

## 8 · Reproduction and limits

From the bathtub directory run

    /opt/miniconda3/envs/ICRAR/bin/python -B directions234_exploration/researchers/2a/verify.py

[The script](verify.py) uses Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.2. It writes only the six CSV files linked in this note. The checks use synthetic inputs from [freeze.md](freeze.md). No science products, calibrated abundance maps, inversion locations or simulated galaxy populations enter the tests.

* [45 scenarios](bounds.csv) include 35 attainable limits and 10 infeasible choices. Independent forward integration of the three budgets at the attainable limits gave a maximum absolute column error below $5\times10^{-13}$ in the adopted units. A separate grid over trial times from $10^{-5}$ through 8 Gyr in $10^{-5}$ Gyr steps agreed within 0.00024 rate units. Its finite range tests those examples only.
* [379 non-exponential histories](bounded_histories.csv) satisfying the relevant chemical conditions out of 600 seeded draws pass their bounds. The histories multiply the exponential by $1\pm\epsilon\sin^2(\omega a)$ for independent synthetic $\epsilon,\omega$. Each draw tests the corresponding single inequality (15) or (16), with no requirement on the opposite inequality. The retained draws include 241 enrichment and 138 dilution cases.
* [Identical snapshots](twins.csv), [preserved moments](history.csv), [known-duration intervals](intervals.csv) and [rank stress tests](ranks.csv) allow separate checks of the degeneracies and uncertainties.

The main empirical gap is the independent chemical and temporal information needed to invoke the bounds. The calculations establish conditional inference and explicit counterexamples. They supply no measured MAUVE supply rates or independent prediction of either inversion scale.
