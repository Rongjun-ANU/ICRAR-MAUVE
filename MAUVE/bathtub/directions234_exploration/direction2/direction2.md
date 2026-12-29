# Can observations constrain the molecular gas supply rate?

### Direction 2  /  A local measurement and a population average

**Two regions with the same stellar and molecular columns, SFR and oxygen abundance can have opposite molecular growth rates.** Even their supply ordering can reverse. Bounds on chemical history and on how fast supply can decline can separate the regions. A representative stationary population can yield mean supply rates without assigning an onset to each region.

## 1   What flux enters the equations?

Consider a fixed physical area. Write $G=\Sigma_{\rm H_2}$, $S=\Sigma_{\rm SFR}$ and $\Phi=\Sigma_\Phi$. Use the same helium convention for both gas phases. Let $Z=Z_{\rm gas}$ and $Z_\Phi$ be **linear oxygen mass fractions** in the molecular gas and its supply. The yield $y$ is new oxygen per mass locked up, $R$ the prompt return fraction and $\eta$ the feedback mass lost per mass of stars formed. Define $a=1-R+\eta>0$ and $p=y(1-R)$.

Start with one-way input, instantaneous mixing and return to this phase, and losses of ambient composition. The [Paper I budget, §4](https://arxiv.org/html/2605.31412v1#S4) then reads

$$
\begin{aligned}
\dot G&=\Phi-aS,\\
G\dot Z+Z\dot G&=Z_\Phi\Phi+pS-ZaS,\\
G\dot Z&=pS-(Z-Z_\Phi)\Phi .
\end{aligned}\tag{1}
$$

Insert the first line into the second. Consumption and well-mixed outflow cancel from the abundance equation. For $G>0$,

$$
\Phi=\dot G+aS,\qquad
\Phi=\frac{pS-G\dot Z}{Z-Z_\Phi}\quad(Z\ne Z_\Phi).
\tag{2}
$$

Each proposed supply specifies both derivatives. If $Z=Z_\Phi$, new oxygen alone sets $\dot Z$ even during rapid transfer. Gas balance fixes $\Phi=aS$ by assumption. Setting $\dot Z=0$ instead fixes $\Phi=pS/(Z-Z_\Phi)$ and requires positive contrast for positive production and finite positive supply.

### The observation

MUSE gives a nebular estimate $L=12+\log_{10}({\rm O/H})$. The conversion $Z\simeq16X_{\rm H}10^{L-12}$ requires the hydrogen mass fraction $X_{\rm H}$, consistent depletion onto dust and an H II abundance representative of the molecular phase. CO intensity gives a column after an excitation and conversion prescription. Neither tracer supplies a derivative.

<!-- page -->

## 2   What remains of the initial gas?

Let $T$ be the time since an explicitly defined start. For the integral solutions take $S=G/\tau_{\rm dep}$ with constant $\tau_{\rm dep}$, and constant $a,p,Z_\Phi$. Set the fractional removal rate $k=a/\tau_{\rm dep}$ and enrichment rate $q=p/\tau_{\rm dep}$. At lookback time $u$ the supply was $\Phi(T-u)$. Multiplying the gas equation by $e^{kt}$ and integrating gives

$$
G=G_{\rm r}+G_{\rm s},\qquad
G_{\rm r}=G_0e^{-kT},\quad
G_{\rm s}=\int_0^T e^{-ku}\Phi(T-u)\,du.
\tag{3}
$$

Unmarked columns refer to today. The subscript r denotes surviving initial material, s surviving subsequent supply. Applying the same factor to the oxygen column gives

$$
GZ=G_{\rm r}Z_0+Z_\Phi G_{\rm s}
       +q\int_0^T e^{-k(T-t)}G(t)\,dt .
$$

Substitute (3) at time $t$. Initial gas contributes at every $t$. Gas entering $u$ ago contributes for $u$ units of time. Interchanging the two integrations therefore gives

$$
GZ=G_{\rm r}(Z_0+qT)
   +\int_0^T e^{-ku}\Phi(T-u)(Z_\Phi+qu)\,du .
\tag{4}
$$

These are contributions to one mixed column. A chemical measurement constrains a residence-time moment of surviving gas. It need not constrain the endpoint of the supply history.

### The stellar constraint

If stars neither enter nor leave and the same prompt return law holds, integrate $\dot\Sigma_\star=(1-R)G/\tau_{\rm dep}$. Each surviving mass element of age $u$ started with $e^{ku}$ times its mass. Define $d\mu$ as the distribution of present mass over ages in (3), with a fraction $G_{\rm r}/G$ at $T$. Then

$$
\Sigma_\star-\Sigma_{\star,0}
 =\frac{1-R}{a}G\left[\int e^{ku}\,d\mu-1\right]
 \le \Sigma_\star .
\tag{5}
$$

Unknown old stars give a ceiling. Jensen's inequality implies $\langle u\rangle_\mu\le k^{-1}\ln[1+a\Sigma_\star/((1-R)G)]$. If this is below the time needed to enrich even the richest allowed input, that model fails. Stellar migration or an inconsistent return law invalidates this use of the stellar column.

<!-- page -->

## 3   When a present rate can be recovered

Paper II §6 supplies a definite history. H I decays at rate $b=1/\tau_{\rm conv}+\gamma_{\rm strip}$ and feeds the molecular phase at $\Sigma_{\rm HI}/\tau_{\rm conv}$. Thus $\Phi(T-u)=\Phi(T)e^{bu}$. The same calculation applies to any prescribed exponential input over a window. Define the accumulation time and the mean age of its survivors by

$$
\begin{aligned}
A(T)&=\int_0^T e^{(b-k)u}\,du
       =\frac{1-e^{-(k-b)T}}{k-b},\\
\bar u_{\rm s}&=\frac{1}{A(T)}\int_0^T u e^{(b-k)u}\,du
       =\frac1{k-b}-\frac{T}{e^{(k-b)T}-1}.
\end{aligned}\tag{6}
$$

At $b=k$ these become $T$ and $T/2$. Define $Z_{\rm r}=Z_0+qT$ and $Z_{\rm s}=Z_\Phi+q\bar u_{\rm s}$. Equations (3)–(4) give $G=G_{\rm r}+A\Phi$ and $GZ=G_{\rm r}Z_{\rm r}+A\Phi Z_{\rm s}$. Eliminate $G_{\rm r}$ to obtain

$$
\boxed{\Phi=\frac{G}{A}\frac{Z_{\rm r}-Z}{Z_{\rm r}-Z_{\rm s}}.}
\tag{7}
$$

This is unique for known distinct endpoints and known $A>0$, provided $Z$ lies between them and (5) holds. Identical endpoints leave only mass information. The absolute sensitivity per dex is $G Z\ln(10)/(A|Z_{\rm r}-Z_{\rm s}|)$. If $Z_0=Z_\Phi$ and $b=k$ it grows as $T^{-2}$ at fixed $G,Z$.

### One independent clock can replace both endpoints

For lookback $v$ within this window, (3) gives $G(T-v)=e^{kv}[G-\Phi A(v)]$. Average with a normalized nonnegative tracer kernel $w(v)$ having support at positive ages. With $\langle S\rangle_w$ the independent recent mean,

$$
\Phi=\frac{G\langle e^{kv}\rangle_w-\tau_{\rm dep}\langle S\rangle_w}
                 {\langle e^{kv}A(v)\rangle_w}.
\tag{8}
$$

For a window of length $W$, require $0\le\Phi\le G/A(W)$ since $G(T-W)\ge0$. Six synthetic recoveries agree with the input rates to within $5\times10^{-14}$ in the units of §4. A common unknown positive denominator preserves the ordering of known numerators if both histories are feasible.

A short window subtracts nearly equal columns. Inferring $\tau_{\rm dep}$ from the same time-averaged SFR and then treating it as instantaneous removes the independent information.

<!-- page -->

## 4   What cancels between regions?

Take a linear difference $\Delta$ between two regions sharing $T,k,b$. From (3),

$$
A\Delta\Phi=\Delta G-e^{-kT}\Delta G_0 .
\tag{9}
$$

A common initial column gives exact differences for known $A$ and a ranking for unknown $A$. A bound $|e^{-kT}\Delta G_0|<|\Delta G|$ suffices for that ranking. Even a common retained column $G_{\rm r}$ leaves $\Phi_1/\Phi_2=(G_1-G_{\rm r})/(G_2-G_{\rm r})$. The ratio is sensitive to $G_{\rm r}$, particularly near zero supply. Positive rates and small changes at fixed $G_{\rm r},A$ give $\delta\ln G=(G_{\rm s}/G)\delta\ln\Phi$.

Common chemical endpoints with $Z_{\rm r}>Z_{\rm s}$ instead give

$$
A(Z_{\rm r}-Z_{\rm s})\Delta\Phi
       =Z_{\rm r}\Delta G-\Delta(GZ).
\tag{10}
$$

At equal $G$ the poorer region receives more gas under these conditions. For unequal $G$, evaluate the right hand side at both allowed limits of $Z_{\rm r}$. Agreement in strict sign guarantees the ordering. For common $Z_{\rm r}$ the ratio of $G(Z_{\rm r}-Z)$ gives the supply ratio even without the size of the common denominator. Allow different accumulation times and these cancellations generally fail.

### A reversal with the original exponential physics

Use $M_\odot\,{\rm pc}^{-2}$ and Gyr throughout the synthetic tests. Take $R=\eta=0.4$, $y=0.010$, $\tau_{\rm dep}=2$, $T=0.5$, $b=k=0.5$, $Z_\Phi=0.002$. Both histories end with $(G,\Sigma_\star,S,Z)=(10,50,5,0.006)$.

| Present supply | Initial gas | Initial stars | Initial $Z$ | $\dot G$ | $\dot Z$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 11.556 | 48.385 | 0.004861 | $-3$ | $+0.0022$ |
| 12 | 5.136 | 48.828 | 0.009375 | $+7$ | $-0.0018$ |

Direct integration recovers both endpoints. Assign these histories to two positions, then swap them. The four maps are unchanged. More generally, for any finite $\Phi\ge0$ take $T$ small enough that $A\Phi<G$. Solving (3)–(5) backwards gives initial columns and composition arbitrarily close to today's interior values. Without a lower age or other restrictions there is no finite upper bound.

<!-- page -->

## 5   A stronger counterexample with a common past

Let $H=\Sigma_{\rm HI}$, keep $k,q,Z_\Phi$ fixed and set $\dot H=-\Phi$ over a short interval. Introduce a smooth change $h(t)$ to the molecular column, zero at both ends. The required change in supply is $\dot h+kh$. The terminal stellar and atomic columns agree when $\int h\,dt=0$. From (1),

$$
\frac{d}{dt}[G(Z-Z_\Phi)]=qG-kG(Z-Z_\Phi) .
\tag{11}
$$

The change in this excess oxygen column vanishes at the end when $\int e^{kt}h(t)\,dt=0$ and the initial states agree.

### An explicit pair

During the last $d=0.01$ Gyr of a 0.04 Gyr interval let $x$ run from zero to one and let $P(x)=x^4(1-x)^3$. Use the two changes

$$
h_\pm=\pm\frac d2\,[P''(x)+kdP'(x)]
\tag{12}
$$

in the numerical units of §4. The polynomial and its first two derivatives vanish at both ends. Integrating $P''+kdP'$ with factor $e^{kdx}$, and separately without that factor, proves both cancellations. At $x=1$, $P'''=-6$, so the two rates differ from the reference by $\mp3$.

Start from $(H,G,\Sigma_\star)=(12,10,200)$, $(Z_\Phi,Z)=(0.003,0.006)$ with reference supply 6. The supply perturbation lies between $-3$ and $+3$ throughout, verified by bounding its Bernstein coefficients. Both histories have positive gas columns and identical final gas, stellar and oxygen columns, instantaneous SFR and 10 Myr mean SFR. The final rates are **3 and 9**. Here $\tau_{\rm conv}=H/\Phi$ varies. The exponential assumption in (8) matters.

### Why a few extra SFR averages cannot solve the general problem

Impose any finite number of integrable linear kernels on $h$, including those above. If they determined $\dot h(T)$, that functional would factor through their finite-dimensional image and hence be a linear combination of the integrals. Testing on functions supported inside the interval forces the combined kernel to vanish almost everywhere. A smooth function equal to $t-T$ near $T$ contradicts this. Small perturbations preserve positivity. The missing information is a derivative, a flux or a restriction on the history.

<!-- page -->

## 6   Bounds without a common onset

A time inequality can be enough. Write $f=\Phi(T)/G$ and take $q>0$. First assume enrichment from $Z_0\le U_0<Z$ and incoming gas no richer than $V\le U_0$. If past supply never fell below today's value, (3) requires at least $f e^{-ku}\,du$ of today's mass at ages in $du$. To maximize oxygen, put all remaining mass at age $T$ with composition $U_0$ at onset. Equations (3)–(4) give

$$
\begin{aligned}
Z &\le U_0+qT-f\int_0^T[U_0-V+q(T-u)]e^{-ku}\,du,\\
f &\le\frac{U_0+qT-Z}{(U_0-V)A_0+q(T-A_0)/k},
\qquad A_0=\frac{1-e^{-kT}}{k}.
\end{aligned}\tag{13}
$$

Take the supremum over $T\ge(Z-U_0)/q$ with $f A_0\le1$. Before applying (5) include the limit $T\to\infty$, where the right side tends to $k$. Constant supply and both chemical caps attained realize the oxygen bound at finite $T$ when that history passes (5). A burst just before observation need not obey (13).

### A lower limit from dilution

Now assume $Z_0\ge L_0>Z>V$, incoming composition at least $V$, and $\Phi(T-u)\le\Phi(T)e^{ku}$. Surviving supplied mass per unit age is at most $f$ as a fraction of $G$. Fill the youngest ages at density $f$ first. Replacing older or initial gas by younger, poorer gas lowers oxygen. For $T\ge1/f$ all gas can be supplied and the minimum is $V+q/(2f)$. For $0<T<1/f$ the minimum is

$$
(1-fT)(L_0+qT)+f\int_0^T(V+qu)\,du
=L_0+qT-f[(L_0-V)T+qT^2/2].
$$

This is concave in $T$ with minimum at an endpoint. Since $Z<L_0$ the other endpoint must be at or below $Z$, so

$$
\boxed{\Phi\ge\frac{Gq}{2(Z-V)}.}\tag{14}
$$

Equality uses no retained gas and $T=1/f$. For strictly positive initial gas this is a limiting value. The upper envelope excludes arbitrarily strong supply in the past followed by abrupt cessation.

<!-- page -->

## 7   How securely can two regions be ordered?

Use the parameters of §4 and allow independent unknown durations. In region A take $Z=0.006$, $Z_0\le0.004$, $Z_\Phi\le0.002$. In B take $Z=0.004$, $Z_0\ge0.006$, $Z_\Phi\ge0.002$. Impose the lower supply envelope of (13) in A and the upper one of (14) in B. Both have $G=10$, $\Sigma_\star=50$ and $S=5$.

The maximum in (13) occurs at $T=2.873$ Gyr. The limiting history in (14) requires 1.333 Gyr. Both respect (5). **B receives at least 1.558 more than A** in $M_\odot\,{\rm pc}^{-2}\,{\rm Gyr}^{-1}$. This is a bound for synthetic histories with chemically constrained starting states.

| Independent errors in $L$ | Upper A | Lower B | Minimum B minus A |
|---|---:|---:|---:|
| Exact | 5.942 | 7.500 | 1.558 |
| $\pm0.01$ dex | 6.071 | 7.166 | 1.096 |
| $\pm0.03$ dex | 6.361 | 6.561 | 0.201 |
| $\pm0.05$ dex | 6.703 | 6.029 | $-0.674$ |

Vary today's oxygen fractions by factors $10^{\pm\delta}$, holding the independent caps fixed. At 0.05 dex the order can reverse. Allowing the past rate in B to rise with lookback as $e^{2u/{\rm Gyr}}$ reduces its lower limit to 3.825 even with exact abundances.

### What does a known exposure buy?

For $T=0.5$ Gyr, $b=k$, $G=10$, $Z=0.006$, $Z_\Phi=0.002$ and $0.006\le Z_0\le0.008$, (3) alone gives $0\le\Phi\le20$. Equation (7) tightens this to **6.316–10.370**. At $\pm0.03$ dex the interval becomes 4.509–11.557. For a 20 Myr exposure with the same uncertainty it expands to 0–204.02.

A [CO visibility time](https://arxiv.org/pdf/2206.09857#page=7) measures how long a tracer is visible. The interval in (3) must instead date a physical initial condition. A bounded oxygen history and a justified supply envelope carry the information in the first test. Current oxygen alone cannot establish either history.

<!-- page -->

## 8   A population result without an onset

The inverse problem changes if the regions sample a statistically stationary gas cycle. Assume the joint distribution of $G$ and oxygen is invariant in time within a class of comparable regions. Require absolutely continuous trajectories, finite moments and no entry or exit contributing to the moments below. This permits large individual fluctuations and variable efficiency. It excludes a selected piece of an evolving cohort.

Let $K=p/a>0$ and define $U=G(Z-Z_\Phi)/K$. This rescales excess oxygen into gas column units. Keep $p,a,Z_\Phi$ common and constant. Subtract $Z_\Phi\dot G$ from the oxygen equation in (1) and divide by $K$ to find

$$
\dot G=\Phi-aS,\qquad \dot U=aS(1-U/G).
\tag{15}
$$

**The velocity in the oxygen coordinate is observable under the model.** This lets the stationary distribution constrain motion along the gas coordinate.

### Measure a conditional mean

Choose a smooth weight $w(G,U)$ and define $J(G,U)=\int_0^G w(g,U)\,dg$. For integrable derivatives, stationarity gives

$$
\begin{aligned}
0&=\frac{d}{dt}\mathbb E[J]
=\mathbb E\!\left[w(\Phi-aS)+\partial_U J\,aS(1-U/G)\right],\\
\mathbb E[w\Phi]&=a\mathbb E\!\left[S\{w-(1-U/G)\partial_U J\}\right].
\end{aligned}\tag{16}
$$

Divide by $\mathbb E[w]>0$ for a weighted mean. Smooth weights localizing in both coordinates determine $\mathbb E[\Phi\mid G,U]$ almost everywhere in the population limit, since they determine its integrals over the observed distribution. Very narrow weights amplify noise through $\partial_U J$. Broad moments are a more practical first test.

For weights depending on $G$ alone the derivative term vanishes. Thus

$$
\boxed{\mathbb E[\Phi\mid G]=a\,\mathbb E[S\mid G].}\tag{17}
$$

Only stationarity of $G$ is needed here. Mean supply ratios between gas bins survive an unknown common $a$. This uses no oxygen. Different rates among regions in the same bin remain possible. Conditioning also on instantaneous SFR would introduce $\dot S$ into (16). Conditioning on a changing stellar bin likewise requires accounting for migration across its edges.

<!-- page -->

## 9   What breaks the population estimate?

Use a periodic gas column $G=1+0.25\cos t+0.08\sin(2t)$, efficiency $S/G=1+0.2\sin(t+0.4)$ and $a=1$. These choices give positive $\Phi=\dot G+S$. Integrate the original oxygen equation for the periodic solution with $K=0.004$ and $Z_\Phi=0.002$. Gas and time are in reference units. This tests (16) independently of its derivation.

![Supply and gas state as a periodic cycle is selected](../figures/stationarity.png)

**Figure 1.** The same gas column samples different supply rates as the gas grows and declines. The two colours separate the first half of the period from the rest. On the right each pair compares direct mean supply to the stationary estimate using the first half alone.

| Weight | Full cycle, true | Full, inferred | Half, true | Half, inferred |
|---|---:|---:|---:|---:|
| Uniform | 1.010 | 1.010 | 0.970 | 1.130 |
| $U$ | 1.026 | 1.026 | 0.992 | 1.209 |
| $e^{4(U-1)}$ | 1.073 | 1.073 | 1.051 | 1.346 |
| $e^{-4(U-1)}$ | 0.953 | 0.953 | 0.877 | 0.662 |

Six weights agree to within $10^{-11}$ over a whole period. Across an incomplete interval the omitted term is $[J_{\rm end}-J_{\rm start}]/\Delta t$ in the unnormalized moment. For uniform weight the gas column falls by 0.5 in time $\pi$. The stationary inference therefore exceeds the true mean by $0.5/\pi$.

This example matters for line-selected samples. Requiring bright H II emission can exclude phases that carry most of the change in gas content. The model also requires no uncompensated drift across aperture boundaries. Equation (17) cannot be applied to the Paper II fading sequence solely because many spaxels are available.

<!-- page -->

## 10   Which supply does oxygen trace?

With two-way exchange write $F$ for gross formation, $D$ for destruction and $Z_{\rm HI}$ for donor oxygen. Return the destroyed gas to H I with composition $Z$. Omit other atomic flows here. The four equations are

$$
\begin{aligned}
\dot H&=-F+D,& (HZ_{\rm HI})^{\cdot}&=-Z_{\rm HI}F+ZD,\\
\dot G&=F-D-aS,& (GZ)^{\cdot}&=Z_{\rm HI}F-ZD+pS-ZaS .
\end{aligned}\tag{18}
$$

Subtracting each phase's abundance times its mass equation gives

$$
G\dot Z=pS-(Z-Z_{\rm HI})F,\qquad
H\dot Z_{\rm HI}=(Z-Z_{\rm HI})D.
\tag{19}
$$

The net gain is $F-D$. Dilution measures gross input multiplied by a contrast. Destruction cancels directly from the molecular abundance equation. Summing the phases cancels both exchange terms from total mass and oxygen. A net conversion time as in Paper II cannot be applied to (19) unchanged when reverse transfer is important.

| $F$ | $D$ | Net | $\dot G$ | $\dot Z$ per Gyr |
|---:|---:|---:|---:|---:|
| 8 | 4 | $+4$ | $-1$ | $+0.0006$ |
| 8 | 12 | $-4$ | $-9$ | $+0.0006$ |
| 14 | 10 | $+4$ | $-1$ | $-0.0012$ |

These histories end at $H=G=10$, $S=5$, $\Sigma_\star=200$, $Z_{\rm HI}=0.003$, $Z=0.006$ with the §4 rates. Set the constant fractional conversion rates to $F/H$ and $D/G$ at the endpoint. Propagating the positive initial states for 40 Myr recovers the table. The first two rows share even $\dot Z$. The first and third share $\dot G$.

### Minimum additions

A measured $\dot G$ plus known losses determines net gain. A measured $\dot Z$ with known production and nonzero contrast determines $F$. Both determine $D$. If the two phases have identical composition the chemical measurement loses this leverage. Molecular transport requires a separately measured boundary flux to isolate chemical production. Equation (17) still applies to net input for stationary $G$. Equation (16) needs a known evolution law for $U$.

<!-- page -->

## 11   What the survey maps can support

### The resolution test

Use the local 7 m plus total-power CO(2–1) strict moment and error maps on two VERTICO targets. Headers identify PHANGS pipeline processing. Identity with the public VERTICO release has not been established. Place centres 10 arcsec apart. Require at least 90% reliable optical beam weight and CO signal to noise at least three. Measure the Gaussian beam fraction with strict H II emission and valid [M13 O3N2](https://arxiv.org/pdf/1307.5316#page=8) on the current MAUVE 7000 Å maps.

| Galaxy | Beam | Approx. pc | CO centres | $\ge50\%$ strict | $\ge90\%$ strict |
|---|---:|---:|---:|---:|---:|
| IC 3392 | 8.55 arcsec | 684 | 14 | 5 | 0 |
| NGC 4654 | 9.00 arcsec | 720 | 162 | 93 | 33 |

These are footprint counts. Overlap and repeated optical bins preclude treating the centres as independent. Optical area coverage does not give the molecular mass fraction with measured abundance. Test broad gas-only moments first, preserving CO limits and optical non-detections. A strict line cut can select only part of a cycle.

### What H I would add

For known common conversion time, a normalized beam gives $\langle\Phi\rangle=\langle H\rangle/\tau_{\rm conv}$. A common unknown time preserves rankings across matched beams. With two positive beam weights $w_i$ and measured column $B=w_1H_1+w_2H_2$, positivity alone permits

$$
-\frac{B}{w_2\tau_{\rm conv}}\le\Phi_1-\Phi_2
 \le\frac{B}{w_1\tau_{\rm conv}} .
\tag{20}
$$

Each end concentrates the atomic mass on one side. Multiple overlapping beams can constrain additional modes. They cannot recover unresolved modes left in the measurement null space. Convolve linear columns and $GZ$ separately.

### Direct answer

Individual supply, differences, ratios and ordering require extra information. Equations (7)–(10) give conditional estimators, (13)–(14) give bounds and (16)–(17) give population means. With $\alpha_{\rm CO}\propto10^{-\beta L}$ the oxygen proxy $G(Z_{\rm r}-Z)$ already has log slope $-\beta-Z/(Z_{\rm r}-Z)$ against $L$ at fixed CO intensity and richer retained endpoint. Its anticorrelation cannot verify dilution. Test independently inferred gas fluctuations against held-out oxygen, as in Direction 3.
