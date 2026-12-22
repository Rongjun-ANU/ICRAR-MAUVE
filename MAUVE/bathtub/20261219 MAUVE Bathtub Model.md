# The MAUVE bathtub model

**Four directions for analytical work**

Working note · Rongjun Huang · 19 December 2026

### What are we trying to explain?

In our spatially resolved bathtub model, fresh gas can fuel star formation and dilute the gas already present. Star formation itself produces new metals. Paper I asks why the correlation between metallicity and star formation rate (SFR) changes sign across a disc. Paper II follows the supply after external accretion ceases. Together they let us ask a wider question. **Can the same local gas cycle explain the chemical response to environment, the sign change within discs and the scaling relations of whole galaxies?**

This note records the [12 December discussion](https://chatgpt.com/c/6b1cd2dd-f3b0-83ec-aea5-be38f8d5d1f0) and its analytical appendix. We keep the four questions from the second exchange. Each can be reopened separately.

| Direction | What we have | What we want to derive |
|:--|:--|:--|
| 1. Environment | Paper II gives the gas and SFR histories. Paper I gives the metal budget. | When can star formation fade with little change in abundance? Which other chemical properties respond? |
| 2. Gas supply | The surviving molecular gas has an initial and a subsequently supplied contribution. | Can we express $\Sigma_\Phi$, or at least $\Delta\Sigma_\Phi$, using quantities accessible to MUSE and ALMA? |
| 3. Resolved inversion | A covariance condition and a conditional result for Spearman ranks give two ways to obtain a sign change. | Which physical quantities set the value of $\Sigma_{\star,\mathrm{inv}}$? |
| 4. Integrated inversion | A one-zone solution restricts the sign. A two-zone solution shows how local responses combine. | Can we predict $M_{\star,\mathrm{inv}}$ and the integrated scatter from local physics? Do the two inversions share a cause? |

### Where the discussion stopped

> **Start with the oxygen mass in one region.** Use Paper II's histories for the molecular gas surface density $\Sigma_{\mathrm{H_2}}(t)$ and local supply rate $\Sigma_\Phi(t)$. Insert both into Paper I's oxygen budget. Keep the initial gas and its enrichment. Section 1.1 collects the steps needed to obtain the gas-phase abundance $Z_{\mathrm{gas}}(t)$ before assuming initial balance.

The split between surviving initial gas and subsequently supplied gas enters both the inverse problem in §2 and the rank calculation in §3. Section 4 asks what survives spatial integration.

**Two numerical targets remain open.** Can we derive the resolved transition near $\log_{10}[\Sigma_\star/(M_\odot\,\mathrm{kpc}^{-2})]\simeq7.5$–$8.0$ and the integrated transition near $\log_{10}(M_\star/M_\odot)\sim10.5$ without putting either value into the assumptions?

## The common starting point

### Paper I. The local gas and metal budgets

[Paper I, §4, equations 16–31](https://arxiv.org/html/2605.31412v1#S4) describes a patch of the disc. Over a short fluctuation we condition on its stellar surface density $\Sigma_\star$. The gas supply rate (GSR) is the rate at which the surrounding interstellar medium replenishes the star-forming reservoir. Even a galaxy cut off from external accretion can sustain a positive local GSR.

| Physical quantity | Notation and meaning |
|:--|:--|
| Gas surface densities | $\Sigma_{\mathrm{HI}}$ for atomic gas and $\Sigma_{\mathrm{H_2}}$ for molecular gas. The molecular phase is Paper I's star-forming reservoir. |
| Rates per unit area | $\Sigma_{\mathrm{SFR}}$ for star formation, $\Sigma_\Phi$ for replenishment of molecular gas and $\Sigma_{\mathrm{out}}$ for gas removal in addition to stellar locking. |
| Oxygen abundance | $Z_{\mathrm{gas}}$ and $Z_\Phi$ are the linear oxygen mass fractions in the star-forming gas and its supply. The oxygen surface density is $\Sigma_{\mathrm{O}}=\Sigma_{\mathrm{H_2}} Z_{\mathrm{gas}}$. |
| Stellar recycling | $R$ is the prompt return fraction. The yield $y$ is per unit mass locked into stars, so $y(1-R)$ is the oxygen produced per unit mass of stars formed. |

#### What cancels in the abundance equation?

For prompt mixing and losses with the same composition as the reservoir, Paper I gives

$$
\Sigma_{\mathrm{SFR}}=\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{dep}}},\qquad
\frac{d\Sigma_{\mathrm{H_2}}}{dt}=\Sigma_\Phi-(1-R)\Sigma_{\mathrm{SFR}}-\Sigma_{\mathrm{out}}.
$$

$$
\frac{d\Sigma_{\mathrm{O}}}{dt}
=y(1-R)\Sigma_{\mathrm{SFR}}+Z_\Phi \Sigma_\Phi
-Z_{\mathrm{gas}}\big[(1-R)\Sigma_{\mathrm{SFR}}+\Sigma_{\mathrm{out}}\big].
$$

Subtract the gas budget multiplied by $Z_{\mathrm{gas}}$ from the oxygen budget and divide by $\Sigma_{\mathrm{H_2}}$. This separates production per unit gas from dilution by the supply,

$$
\frac{dZ_{\mathrm{gas}}}{dt}=
\frac{y(1-R)}{\tau_{\mathrm{dep}}}-(Z_{\mathrm{gas}}-Z_\Phi)\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}.
$$

Well-mixed gas removal cancels explicitly. If the outflow has a different oxygen abundance, its contribution to the derivative is $(Z_{\mathrm{gas}}-Z_{\mathrm{out}})\,\Sigma_{\mathrm{out}}/\Sigma_{\mathrm{H_2}}$.

#### What abundance is the gas approaching?

The replenishment time is $\tau_\Phi=\Sigma_{\mathrm{H_2}}/\Sigma_\Phi$. For positive supply,

$$
Z^\dagger=Z_\Phi+y(1-R)\frac{\Sigma_{\mathrm{SFR}}}{\Sigma_\Phi}
=Z_\Phi+y(1-R)\frac{\tau_\Phi}{\tau_{\mathrm{dep}}},\qquad
\frac{dZ_{\mathrm{gas}}}{dt}=\frac{Z^\dagger-Z_{\mathrm{gas}}}{\tau_\Phi}.
$$

At the instantaneous target $Z^\dagger$ the abundance is stationary, even if the target itself is moving. Paper I considers this case and the delayed response away from it. Section 3 returns to both.

**Zero supply.** Allow $\tau_\Phi>\tau_{\mathrm{dep}}$ as the supply declines. At $\Sigma_\Phi=0$ the target is undefined. The physical enrichment rate remains $y(1-R)/\tau_{\mathrm{dep}}$.

### Paper II. How atomic gas sets the supply

The [Paper II derivation, §§2–3](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md) ([archived version](https://github.com/Rongjun-ANU/ICRAR-MAUVE/blob/1503ca9715aa10d0b8ed509e412160e665c667fa/MAUVE/20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md)) gives the local supply a particular origin. From $t=0$ the atomic reservoir receives no external replenishment. Ram pressure removes H I at fractional rate $\gamma_{\mathrm{strip}}$. The remaining H I feeds the molecular phase. Feedback removes gas at $\Sigma_{\mathrm{out}}=\eta\Sigma_{\mathrm{SFR}}$. Time measures exposure to the imposed conditions. Infall stage alone gives no elapsed time.

Keep the conversion time $\tau_{\mathrm{conv}}$, depletion time $\tau_{\mathrm{dep}}$, stripping rate $\gamma_{\mathrm{strip}}$, return fraction $R$ and feedback loading $\eta$ constant in time at each position. Paper II's two rates are the total fractional removal of H I and the net consumption of molecular gas,

$$
\gamma_{\mathrm{HI}}=\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}},\qquad
\gamma_{\mathrm{H_2}}=\frac{1-R+\eta}{\tau_{\mathrm{dep}}}.
$$

$$
\begin{aligned}
\frac{d\Sigma_{\mathrm{HI}}}{dt}&=-\frac{\Sigma_{\mathrm{HI}}}{\tau_{\mathrm{conv}}}-\gamma_{\mathrm{strip}} \Sigma_{\mathrm{HI}},\\
\frac{d\Sigma_{\mathrm{H_2}}}{dt}&=\frac{\Sigma_{\mathrm{HI}}}{\tau_{\mathrm{conv}}}-(1-R+\eta)\Sigma_{\mathrm{SFR}}.
\end{aligned}
$$

Internal conversion cancels in the total cold gas budget. It affects chemistry whenever the two phases have different compositions. The link to Paper I is

$$
\Sigma_\Phi(t)=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}e^{-\gamma_{\mathrm{HI}} t},\qquad
\tau_\Phi(t)=\tau_{\mathrm{conv}}\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_{\mathrm{HI}}(t)}.
$$

Thus the chemical target depends on the phase ratio and on both timescales,

$$
Z^\dagger=Z_\Phi+y(1-R)\frac{\Sigma_{\mathrm{H_2}}}{\Sigma_{\mathrm{HI}}}\frac{\tau_{\mathrm{conv}}}{\tau_{\mathrm{dep}}}.
$$

#### Relating enrichment to the changing star formation rate

At constant depletion time,

$$
\frac{d\ln \Sigma_{\mathrm{SFR}}}{dt}=\frac{1}{\tau_\Phi}-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}.
$$

A region initially supplied faster than it consumes molecular gas can reach a star formation maximum. At initial balance the decline is delayed. A spatial excess over a neighbour can persist while both fade.

Substitute the rate above into the chemical budget. At simultaneous gas and chemical balance, $Z_{\mathrm{balance}}=Z_\Phi+y(1-R)/(1-R+\eta)$. For arbitrary supply histories with these molecular sinks,

$$
\frac{dZ_{\mathrm{gas}}}{dt}=
\frac{1-R+\eta}{\tau_{\mathrm{dep}}}(Z_{\mathrm{balance}}-Z_{\mathrm{gas}})
-(Z_{\mathrm{gas}}-Z_\Phi)\frac{d\ln \Sigma_{\mathrm{SFR}}}{dt}.
$$

At $Z_{\mathrm{gas}}=Z_{\mathrm{balance}}>Z_\Phi$ a declining SFR implies rising abundance. Elsewhere both terms matter.

**Three comparisons.** Separate evolution in time, local correlations at fixed $\Sigma_\star$ and galaxy trends at fixed $M_\star$. Each sign needs its own derivation.

## 1. The metallicity response to environment

### 1.1 The chemical solution for the original Paper II model

**Question for Paper III.** If stripping acts only on H I, how does the oxygen abundance of the surviving star-forming gas evolve? Begin with arbitrary initial molecular gas, supply and abundance. To Paper II's gas solution we add one-way transfer, a constant supply abundance $Z_\Phi$, constant oxygen yield, prompt enrichment and well-mixed losses.

#### Keep track of where the molecular gas came from

At time $t$ part of the original reservoir remains and part of the gas supplied since onset has survived. Paper II's solution separates the two surface densities,

$$
\begin{aligned}
\Sigma_{\mathrm{H_2,retained}}(t)&=\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}} t},\\
\Sigma_{\mathrm{H_2,supplied}}(t)&=\int_0^t \Sigma_\Phi(t')e^{-\gamma_{\mathrm{H_2}}(t-t')}\,dt',\\
\Sigma_{\mathrm{H_2}}(t)&=\Sigma_{\mathrm{H_2,retained}}(t)+\Sigma_{\mathrm{H_2,supplied}}(t).
\end{aligned}
$$

A parcel entering at $t'$ has spent $t-t'$ in the reservoir. The added term is non-negative. Even complete loss of future supply leaves the initial gas to be consumed on its own timescale,

$$
\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}=\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_{\mathrm{H_2}}(0)}
\ge e^{-\gamma_{\mathrm{H_2}} t}.
$$

#### How much of the present gas came from that supply?

For the exponential decline in Paper II, gas that entered earlier arrived at a higher rate but had longer to be consumed. The ratio of the surviving supplied column to the present supply rate has units of time. For $\Sigma_\Phi(t)>0$, define this effective accumulation time by

$$
\tau_{\mathrm{accumulation}}(t)=\frac{\Sigma_{\mathrm{H_2,supplied}}(t)}{\Sigma_\Phi(t)}
=\int_0^t e^{-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t_{\mathrm{residence}}}\,dt_{\mathrm{residence}}.
$$

When the two loss rates differ, the integral gives

$$
\tau_{\mathrm{accumulation}}(t)=\frac{1-e^{-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}}{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}.
$$

When $\gamma_{\mathrm{H_2}}=\gamma_{\mathrm{HI}}$, the integrand equals one and $\tau_{\mathrm{accumulation}}(t)=t$. This time depends on the assumed history. The replenishment time $\tau_\Phi$ uses **all** the molecular gas in its numerator. Only gas supplied since onset contributes to $\tau_{\mathrm{accumulation}}$.

> The physical starting point matters. Paper II measures time from the onset of environmental processing. Changing that time changes how much gas counts as initial and how much counts as supplied.

### The oxygen budget of the two contributions

The two contributions mix into one reservoir. Both lose oxygen at the same fractional rate as the molecular gas. The oxygen surface density $\Sigma_{\mathrm{O}}=\Sigma_{\mathrm{H_2}} Z_{\mathrm{gas}}$ therefore obeys

$$
\frac{d\Sigma_{\mathrm{O}}}{dt}+\gamma_{\mathrm{H_2}} \Sigma_{\mathrm{O}}
=Z_\Phi \Sigma_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}} \Sigma_{\mathrm{H_2}}.
$$

Multiplying by $e^{\gamma_{\mathrm{H_2}} t}$ and integrating gives

$$
\begin{aligned}
\Sigma_{\mathrm{O}}(t)={}& \Sigma_{\mathrm{O}}(0)e^{-\gamma_{\mathrm{H_2}} t}\\
&+\int_0^t e^{-\gamma_{\mathrm{H_2}}(t-t')}
\left[Z_\Phi \Sigma_\Phi(t')+\frac{y(1-R)}{\tau_{\mathrm{dep}}} \Sigma_{\mathrm{H_2}}(t')\right]dt'.
\end{aligned}
$$

#### How long has each contribution been enriched?

Gas present at onset receives enrichment over the full interval. For the gas added later, weight each residence time by the surviving mass. The mean residence time of that gas is

$$
\langle t_{\mathrm{residence}}\rangle_{\mathrm{supplied}}=
\frac{\int_0^t (t-t')\Sigma_\Phi(t')e^{-\gamma_{\mathrm{H_2}}(t-t')}\,dt'}
{\int_0^t \Sigma_\Phi(t')e^{-\gamma_{\mathrm{H_2}}(t-t')}\,dt'}.
$$

For unequal rates this evaluates to

$$
\langle t_{\mathrm{residence}}\rangle_{\mathrm{supplied}}=\frac{1}{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}
-\frac{t}{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1}.
$$

For equal rates it is $t/2$. Substituting the gas solution into the oxygen budget gives the abundance associated with each contribution,

$$
\begin{aligned}
Z_{\mathrm{retained}}(t)&=Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}} t,\\
Z_{\mathrm{supplied}}(t)&=Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}} \langle t_{\mathrm{residence}}\rangle_{\mathrm{supplied}}.
\end{aligned}
$$

The physical abundance is their mass-weighted mean,

$$
Z_{\mathrm{gas}}(t)=\frac{
\Sigma_{\mathrm{H_2,retained}}(t)Z_{\mathrm{retained}}(t)+\Sigma_{\mathrm{H_2,supplied}}(t)Z_{\mathrm{supplied}}(t)
}{\Sigma_{\mathrm{H_2}}(t)}.
$$

These expressions track enrichment in one mixed gas reservoir. For positive yield, $t>0$ and $Z_{\mathrm{gas}}(0)\ge Z_\Phi$, the retained contribution is more enriched because the supplied gas has a shorter mean residence time.

**Limits.** At onset the answer is $Z_{\mathrm{gas}}(0)$. With no subsequent supply the whole reservoir follows $Z_{\mathrm{retained}}(t)$. For equal rates the supplied column is $t\Sigma_\Phi(t)$.

### 1.2 When can the response be weak?

#### Why the chemical contrast matters

At fixed molecular depletion time, a declining molecular column reduces both the production of oxygen and the mass into which it mixes. Production per unit gas stays fixed at $y(1-R)/\tau_{\mathrm{dep}}$. The change in dilution depends on the contrast $Z_{\mathrm{gas}}-Z_\Phi$. The local donor may already be enriched.

For initial gas and chemical balance, $1/\tau_\Phi(0)=\gamma_{\mathrm{H_2}}$ and $Z_{\mathrm{gas}}(0)=Z_{\mathrm{balance}}$. Both first derivatives vanish. Differentiating again gives

$$
\begin{aligned}
\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}
&=1-\frac{\gamma_{\mathrm{HI}} \gamma_{\mathrm{H_2}}}{2}t^2+O(t^3),\\
\frac{Z_{\mathrm{gas}}(t)-Z_\Phi}{Z_{\mathrm{gas}}(0)-Z_\Phi}
&=1+\frac{\gamma_{\mathrm{HI}} \gamma_{\mathrm{H_2}}}{2}t^2+O(t^3).
\end{aligned}
$$

Compare a region subject to H I stripping with an otherwise identical region undergoing starvation alone. Let $\Delta_{\mathrm{env}}$ denote the stripped value minus the starvation value at the same time. To leading order,

$$
\begin{aligned}
\Delta_{\mathrm{env}}\log_{10}\Sigma_{\mathrm{SFR}}
&\simeq-\frac{\gamma_{\mathrm{strip}} \gamma_{\mathrm{H_2}}}{2\ln 10}t^2,\\
\Delta_{\mathrm{env}}\log_{10}Z_{\mathrm{gas}}
&\simeq-\left(1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right)
\Delta_{\mathrm{env}}\log_{10}\Sigma_{\mathrm{SFR}}.
\end{aligned}
$$

If the supply carries 70 per cent of the initial oxygen fraction, the abundance response in dex is initially about 30 per cent of the SFR response, with opposite sign. Equal fractional changes apply to the **excess** above the supply abundance.

#### Does the sign survive beyond early times?

**Additional check.** For positive initial supply, yield and H I stripping, assume $Z_{\mathrm{gas}}(0)\ge Z_\Phi\ge0$. The supply integral gives a lower molecular column in the stripped region. The supply per unit gas also falls below that of the reference because

$$
\frac{d}{dt}\left(\frac{1}{\tau_\Phi}\right)=
\frac{1}{\tau_\Phi}\left(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}-\frac{1}{\tau_\Phi}\right).
$$

At equal replenishment rates, stripping increases the atomic loss rate and reduces this derivative. The stripped region therefore dilutes more slowly at any common abundance above $Z_\Phi$. It retains a higher oxygen fraction. Its oxygen mass is smaller because the oxygen equation has smaller supply and production terms at the same loss rate. These two comparisons give, at any positive time,

$$
0<\Delta_{\mathrm{env}}\log_{10}Z_{\mathrm{gas}}
<-\Delta_{\mathrm{env}}\log_{10}\Sigma_{\mathrm{SFR}}.
$$

The bound allows arbitrary initial gas balance. It applies to matched histories.

### 1.3 Which assumptions control the sign?

The first exchange extended Paper II to include direct molecular removal. At fixed yield and depletion time, the difference between the molecular and atomic loss rates controls the supply per unit gas. The same extra fractional loss from both phases cancels in that difference.

![Matched offsets in SFR and abundance for removal from different phases](20261219_bathtub_figures/stripping.png)

**Figure 1.** Both reference loss rates equal the inverse of the reference time. The initial gas and oxygen budgets are balanced. The supply carries half the initial oxygen fraction. Each affected phase acquires an additional loss rate equal to the reference rate. Offsets are relative to starvation alone.

- **Preferential H I loss** weakens dilution and raises the abundance relative to starvation.
- **Preferential molecular loss** leaves more supply per unit remaining gas. Both star formation and abundance fall relative to starvation.
- **Equal fractional loss** reduces both gas columns by the same factor. The replenishment time and the entire abundance history remain unchanged.

#### Limiting behaviour and further questions

With positive initial supply, the formal late-time abundance tends to $Z_\Phi+y(1-R)/[\tau_{\mathrm{dep}}(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})]$ if $\gamma_{\mathrm{H_2}}>\gamma_{\mathrm{HI}}$. For equal rates it grows at half the production rate per unit gas. For faster atomic loss it grows at the full rate. The latter two limits describe vanishing gas columns. Their extrapolation eventually ceases to represent a physical mass fraction.

1. **Which response comes first?** Compare the extrema of $\Sigma_{\mathrm{SFR}}(t)$, $Z_{\mathrm{gas}}(t)$ and $Z^\dagger(t)$ for initially rising, balanced and declining regions.
2. **Can a weak mean hide spatial changes?** Vary exposure time, initial gas ratio or stripping rate with position. Derive how the gradient, scatter and local covariance evolve.
3. **Which change reverses the sign?** A longer depletion time slows consumption and enrichment. Selective oxygen loss changes the budget. Reverse exchange requires §2.2.

**A separate effect from Paper II.** For fixed young and evolved stellar spectra with a common Balmer decrement, increasing the evolved-star fraction raises O3N2 if its [O III]/H$\beta$ enhancement exceeds its [N II]/H$\alpha$ enhancement in relative terms. Inferred abundance can change at fixed physical oxygen fraction.

## 2. Can we recover the local gas supply rate?

### 2.1 What information would determine $\Sigma_\Phi$?

**Aim.** Express the present supply or its variation across regions using the molecular column from ALMA and the star formation and abundance measurements from MUSE.

#### Why the snapshot is underdetermined

Under the assumptions of §1, mass continuity and chemical evolution independently give

$$
\begin{aligned}
\Sigma_\Phi&=\frac{d\Sigma_{\mathrm{H_2}}}{dt}+(1-R+\eta)\Sigma_{\mathrm{SFR}},\\
\Sigma_\Phi&=\frac{y(1-R)\Sigma_{\mathrm{SFR}}-\Sigma_{\mathrm{H_2}}\,\dfrac{dZ_{\mathrm{gas}}}{dt}}
{Z_{\mathrm{gas}}-Z_\Phi}\qquad (Z_{\mathrm{gas}}\ne Z_\Phi).
\end{aligned}
$$

Each choice of supply specifies a compatible pair of derivatives. A snapshot leaves both derivatives unknown. Supply abundance and feedback loading are usually uncertain too. Even a known $\Sigma_{\mathrm{HI}}$ leaves the conversion time in $\Sigma_\Phi=\Sigma_{\mathrm{HI}}/\tau_{\mathrm{conv}}$. Assuming gas balance forces supply to follow star formation.

#### A. When can the molecular column rank supply?

Compare positions with common exposure time and loss rates. The symbol $\Delta$ here means a spatial difference in linear surface densities. From §1.1,

$$
\Delta \Sigma_{\mathrm{H_2}}(t)=e^{-\gamma_{\mathrm{H_2}} t}\Delta \Sigma_{\mathrm{H_2}}(0)
+\tau_{\mathrm{accumulation}}(t)\,\Delta \Sigma_\Phi(t).
$$

For identical initial columns, the present supply difference is

$$
\Delta \Sigma_\Phi(t)=\frac{\Delta \Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{accumulation}}(t)}.
$$

The two rankings agree even if the common positive accumulation time is unknown. The logarithmic residuals generally differ. The ranking survives if the remaining difference in initial columns is smaller in magnitude than the observed difference. A larger initial contrast can reverse the ranking.

#### B. Can oxygen separate the two contributions?

Solving the two mass budgets in §1.1 gives

$$
\frac{\Sigma_{\mathrm{H_2,supplied}}}{\Sigma_{\mathrm{H_2}}}=\frac{Z_{\mathrm{retained}}-Z_{\mathrm{gas}}}{Z_{\mathrm{retained}}-Z_{\mathrm{supplied}}},
\qquad
\Sigma_\Phi=\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{accumulation}}}\,
\frac{Z_{\mathrm{retained}}-Z_{\mathrm{gas}}}{Z_{\mathrm{retained}}-Z_{\mathrm{supplied}}}.
$$

The observed abundance must lie between the two endpoints. The supplied fraction counts surviving material added since onset.

**What is missing?** Both endpoints and the accumulation time need independent constraints. In particular, how enriched would the initial gas have been without replenishment?

### 2.2 What can be learned with fewer assumptions?

#### Distinguish an ordering from an absolute rate

With common endpoints and accumulation time, $\Sigma_{\mathrm{H_2}}(Z_{\mathrm{retained}}-Z_{\mathrm{gas}})$ ranks the supply. Even that ranking depends on the retained component's abundance when the molecular column varies. The sensitivity to abundance alone is

$$
\left|\frac{\partial \Sigma_\Phi}{\partial Z_{\mathrm{gas}}}\right|=
\frac{\Sigma_{\mathrm{H_2}}}{\tau_{\mathrm{accumulation}}\,|Z_{\mathrm{retained}}-Z_{\mathrm{supplied}}|}.
$$

Short exposure or similar endpoint abundances make this inversion unstable. Correlating a proxy constructed from abundance back against abundance cannot independently establish dilution.

Here $Z_{\mathrm{gas}}$ is a linear oxygen mass fraction. For hydrogen mass fraction $X_{\mathrm H}$, it is approximately $16X_{\mathrm H}(\mathrm{O/H})$ using the oxygen-to-hydrogen number ratio. This assumes the H II regions trace the star-forming gas. A metallicity-dependent CO conversion can introduce correlations. At cloud scales, CO and H$\alpha$ may trace different phases of a region's lifetime ([Kim et al. 2022](https://arxiv.org/abs/2206.09857)).

#### What the coarser MeerKAT H I beam adds

If the endpoints and both timescales are common across the beam, linear beam averages satisfy

$$
\begin{aligned}
\langle \Sigma_{\mathrm{H_2}} Z_{\mathrm{gas}}\rangle_{\mathrm{beam}}
={}&Z_{\mathrm{retained}}\langle \Sigma_{\mathrm{H_2}}\rangle_{\mathrm{beam}}\\
&-\frac{\tau_{\mathrm{accumulation}}}{\tau_{\mathrm{conv}}}(Z_{\mathrm{retained}}-Z_{\mathrm{supplied}})
\langle \Sigma_{\mathrm{HI}}\rangle_{\mathrm{beam}}.
\end{aligned}
$$

Average the product itself. Agreement on this scale leaves the distribution within a beam uncertain.

#### C. What is identifiable without a supply estimate?

The molecular star formation efficiency is $\mathrm{SFE}_{\mathrm{mol}}=\Sigma_{\mathrm{SFR}}/\Sigma_{\mathrm{H_2}}$. Apply identical linear residualisation, weights and sample selection to all logarithms. Denote the resulting residuals by $\delta\ln$ applied to each quantity. Then

$$
\begin{aligned}
\mathrm{Cov}(\delta\ln Z_{\mathrm{gas}},\delta\ln \Sigma_{\mathrm{SFR}})
={}&\mathrm{Cov}(\delta\ln Z_{\mathrm{gas}},\delta\ln \Sigma_{\mathrm{H_2}})\\
&+\mathrm{Cov}(\delta\ln Z_{\mathrm{gas}},\delta\ln \mathrm{SFE}_{\mathrm{mol}}).
\end{aligned}
$$

The gas term contains both retained and supplied material. Spearman coefficients do not add this way.

**Open derivation.** For two-way exchange, the molecular column gains formation minus dissociation. If dissociation removes well-mixed gas, only gross formation contributes directly to dilution. Keep separate oxygen budgets for H I and molecular gas. Which bounds on $\Delta \Sigma_\Phi$ survive reverse exchange and different onset times? See the [August gas supply note, §§2, 5 and 9](20260831_Molecular_Gas_Supply_Definitions_and_Observational_Inference.md).

## 3. What sets the resolved inversion density?

### 3.1 The sign of the response in Paper I

**Aim.** Predict the density at which the metallicity–SFR correlation changes sign. In [Paper I, Figs. 4–6](https://arxiv.org/html/2605.31412v1#S3), the O3N2-based trend crosses zero near $\log_{10}[\Sigma_\star/(M_\odot\,\mathrm{kpc}^{-2})]=7.5$–$8.0$. The statistic is a Spearman correlation of residuals within stellar-density bins. Its diagnostic dependence matters when comparing with the model.

#### Route A. Compare fluctuations in supply and star formation

At fixed $\Sigma_\star$, take small fractional variations about a common reference with positive supply. Hold supply abundance and stellar yield fixed. To first order,

$$
\begin{aligned}
\frac{\delta Z^\dagger}{Z^\dagger-Z_\Phi}
&=\delta\ln \Sigma_{\mathrm{SFR}}-\delta\ln \Sigma_\Phi\\
&=\delta\ln\left(\frac{\Sigma_{\mathrm{H_2}}}{\Sigma_{\mathrm{HI}}}\right)
+\delta\ln \tau_{\mathrm{conv}}-\delta\ln \tau_{\mathrm{dep}}.
\end{aligned}
$$

This uses natural logarithms. For fluctuations in dex, multiply the right side by $\ln 10$. Taking the covariance with the star formation fluctuation gives

$$
\begin{aligned}
\frac{\mathrm{Cov}(\delta Z^\dagger,\delta\ln \Sigma_{\mathrm{SFR}})}{Z^\dagger-Z_\Phi}
={}&\mathrm{Var}(\delta\ln \Sigma_{\mathrm{SFR}})\\
&-\mathrm{Cov}(\delta\ln \Sigma_\Phi,\delta\ln \Sigma_{\mathrm{SFR}}).
\end{aligned}
$$

The sign changes when the two terms cross. A negative sign requires sufficiently strong **joint** variation. Large supply scatter uncorrelated with star formation cannot produce it in this approximation.

#### The abundance retains a history

For arbitrary known histories the exact solution is

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)={}&Z_{\mathrm{gas}}(0)\exp\left[-\int_0^t
\frac{\Sigma_\Phi(t')}{\Sigma_{\mathrm{H_2}}(t')}\,dt'\right]\\
&+\int_0^t
\left[\frac{y(1-R)}{\tau_{\mathrm{dep}}(t')}+
Z_\Phi(t')\frac{\Sigma_\Phi(t')}{\Sigma_{\mathrm{H_2}}(t')}\right]\\
&\qquad\times\exp\left[-\int_{t'}^t
\frac{\Sigma_\Phi(t'')}{\Sigma_{\mathrm{H_2}}(t'')}\,dt''\right]dt'.
\end{aligned}
$$

This remains regular through intervals of zero supply while gas remains. Near a stationary reference the exponential response of Paper I follows. Even prompt mixing allows an earlier dilution episode to affect the current abundance.

### How does a finite response change the sign?

The instantaneous criterion compares a target with the current SFR. The observed abundance has had only a finite time to approach that target. For small perturbations about a stationary reference with a common replenishment time $\tau_\Phi$, linearisation gives

$$
\frac{d\,\delta Z_{\mathrm{gas}}}{dt}
=\frac{\delta Z^\dagger-\delta Z_{\mathrm{gas}}}{\tau_\Phi}.
$$

The perturbation in the replenishment rate multiplies the difference between target and actual abundance at the reference point. That difference vanishes at stationarity. After the initial transient,

$$
\delta Z_{\mathrm{gas}}(t)=
\int_0^\infty \frac{e^{-t_{\mathrm{lag}}/\tau_\Phi}}{\tau_\Phi}
\,\delta Z^\dagger(t-t_{\mathrm{lag}})\,dt_{\mathrm{lag}}.
$$

#### The two covariances to compare

For stationary fluctuations, substitute the target variation from §3.1 into this response. The resulting covariance with today's SFR fluctuation is the difference of two weighted integrals,

$$
\begin{aligned}
&\frac{\mathrm{Cov}(\delta Z_{\mathrm{gas}}(t),\delta\ln \Sigma_{\mathrm{SFR}}(t))}{Z^\dagger-Z_\Phi}\\
&=\int_0^\infty\frac{e^{-t_{\mathrm{lag}}/\tau_\Phi}}{\tau_\Phi}
\,\mathrm{Cov}(\delta\ln \Sigma_{\mathrm{SFR}}(t-t_{\mathrm{lag}}),\delta\ln \Sigma_{\mathrm{SFR}}(t))\,dt_{\mathrm{lag}}\\
&\quad-\int_0^\infty\frac{e^{-t_{\mathrm{lag}}/\tau_\Phi}}{\tau_\Phi}
\,\mathrm{Cov}(\delta\ln \Sigma_\Phi(t-t_{\mathrm{lag}}),\delta\ln \Sigma_{\mathrm{SFR}}(t))\,dt_{\mathrm{lag}}.
\end{aligned}
$$

The first term measures how strongly past star formation tracks present star formation. The second measures how strongly past gas supply tracks present star formation. Each is averaged over the same response time. At very short response time and for continuous covariances, the instantaneous criterion is recovered.

#### What would move the crossing?

A long delay between gas arrival and star formation can make the second covariance weak at zero lag and strong at an earlier time. A change of replenishment time with stellar surface density changes how much of that earlier signal enters the abundance. This provides a way to explore a shift in the inversion without reconstructing a star formation history for each region.

> **Open question.** For what dependence of the replenishment time, the cloud lifetime and the delay on stellar density does the weighted difference vanish? Even an exact covariance zero would still need a statistical argument to predict the rank zero measured in Paper I.

### 3.2 A sign change at fixed star formation efficiency

#### Route B. Vary the contributions of earlier and later gas

Assume shared abundance endpoints with $Z_{\mathrm{retained}}>Z_{\mathrm{supplied}}$ and a common depletion time. Both contributions to $\Sigma_{\mathrm{H_2}}$ increase $\Sigma_{\mathrm{SFR}}$ when raised individually. Their chemical effects are opposite,

$$
\begin{aligned}
\frac{\partial Z_{\mathrm{gas}}}{\partial \Sigma_{\mathrm{H_2,retained}}}
&=\frac{\Sigma_{\mathrm{H_2,supplied}}}{\Sigma_{\mathrm{H_2}}^2}(Z_{\mathrm{retained}}-Z_{\mathrm{supplied}})>0,\\
\frac{\partial Z_{\mathrm{gas}}}{\partial \Sigma_{\mathrm{H_2,supplied}}}
&=-\frac{\Sigma_{\mathrm{H_2,retained}}}{\Sigma_{\mathrm{H_2}}^2}(Z_{\mathrm{retained}}-Z_{\mathrm{supplied}})<0.
\end{aligned}
$$

More surviving initial gas raises both abundance and SFR. More gas supplied since onset raises the SFR and dilutes the reservoir. These partial derivatives hold the other component and both endpoints fixed.

#### A conditional result for the actual rank statistic

Within a narrow stellar-density bin, express each column as a characteristic column multiplied by a positive fluctuation,

$$
\begin{aligned}
\Sigma_{\mathrm{H_2,retained}}&=\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}\,\delta_{\mathrm{retained}},\\
\Sigma_{\mathrm{H_2,supplied}}&=\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}\,\delta_{\mathrm{supplied}}.
\end{aligned}
$$

Here the two factors are ratios to their respective characteristic columns. Assume that swapping them leaves their joint distribution unchanged. This exchange symmetry must survive sample selection. With continuous, non-degenerate ranks,

$$
\mathrm{sign}\,\rho_{\mathrm{Spearman}}(Z_{\mathrm{gas}},\Sigma_{\mathrm{SFR}})
=\mathrm{sign}\left(\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}
-\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}\right).
$$

**Why it works.** Abundance increases with the ratio of the two fluctuations. Swapping them reverses the centred abundance percentile. Of each pair, the region with the larger retained fluctuation has the higher SFR exactly when the typical retained column is larger. Each pair contributes the same sign to the rank covariance. At equality the paired SFRs coincide and the contributions cancel.

#### What happens if one component fluctuates more?

The notebook used 20,000 independent lognormal pairs with natural-log dispersion 0.55 and included each swapped pair. Entries give the Spearman coefficient for the stated ratio of typical columns. The second row raises the supplied fluctuation factor to the power 1.8.

| Typical retained / supplied column | 0.25 | 0.50 | 1 | 2 | 4 |
|:--|--:|--:|--:|--:|--:|
| Exchangeable | $-0.465$ | $-0.269$ | 0.000 | 0.269 | 0.465 |
| Unequal scatter | $-0.756$ | $-0.648$ | $-0.473$ | $-0.241$ | $-0.002$ |

Equal typical columns alone do not determine the sign. Whether real regions preserve the symmetry remains open.

### 3.3 From a zero to a numerical surface density

#### Where can a dimensional scale enter?

The continuity equations contain no preferred stellar surface density. In Paper I, $\Sigma_\star$ labels the population being compared. To predict a number we need independent relations between this density and the physical inputs.

For Route A we need the density dependence of depletion time, conversion time, feedback loading, molecular-to-atomic ratio and their joint fluctuations. We can then ask where the covariance terms cross and how a finite response shifts that crossing.

For Route B, let the characteristic columns follow power laws. Choose a reference stellar surface density $\Sigma_{\star,\mathrm{ref}}$ and define the two slopes by

$$
\begin{aligned}
\frac{\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}(\Sigma_\star)}
{\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}(\Sigma_{\star,\mathrm{ref}})}
&=\left(\frac{\Sigma_\star}{\Sigma_{\star,\mathrm{ref}}}\right)^{\alpha_{\mathrm{retained}}},\\
\frac{\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}(\Sigma_\star)}
{\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}(\Sigma_{\star,\mathrm{ref}})}
&=\left(\frac{\Sigma_\star}{\Sigma_{\star,\mathrm{ref}}}\right)^{\alpha_{\mathrm{supplied}}}.
\end{aligned}
$$

Under exchange symmetry, equating the two characteristic columns gives

$$
\begin{aligned}
\log_{10}\left(\frac{\Sigma_{\star,\mathrm{inv}}}{\Sigma_{\star,\mathrm{ref}}}\right)
={}&\frac{1}{\alpha_{\mathrm{retained}}-\alpha_{\mathrm{supplied}}}\\
&\times\log_{10}\left[
\frac{\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}(\Sigma_{\star,\mathrm{ref}})}
{\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}(\Sigma_{\star,\mathrm{ref}})}\right].
\end{aligned}
$$

The observed upward crossing requires a steeper retained-gas slope. Equal slopes give no isolated crossing. Nearly equal slopes amplify uncertainties. The two slopes and normalisations must be obtained independently of the observed inversion.

#### Which starting time defines the two contributions?

For common rates, exposure time and the same convention for characteristic columns,

$$
\frac{\Sigma_{\mathrm{H_2,retained}}^{\mathrm{typical}}(t)}{\Sigma_{\mathrm{H_2,supplied}}^{\mathrm{typical}}(t)}
=\frac{\Sigma_{\mathrm{H_2}}^{\mathrm{typical}}(0)}{\Sigma_\Phi^{\mathrm{typical}}(0)}
\,\frac{e^{-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}}{\tau_{\mathrm{accumulation}}(t)}.
$$

Paper II supplies an environmental onset. A field region needs a physical interval such as a cloud lifetime. Reassigning the start changes which gas counts as newly supplied.

**Further questions.** Can gas phase balance predict the ratio independently? How far can unequal scatter, variable endpoints or exposure times move the rank zero? The ranking argument in §2.1 fixes initial gas columns. Route B requires variation in retained columns. When are both routes informative for the same population?

## 4. What sets the integrated inversion mass?

### 4.1 Can a single reservoir produce a positive branch?

**Aim.** Explain the reported integrated sign change near $\log_{10}(M_\star/M_\odot)\sim10.5$. Is the condition analogous to the local one? Could combining regions with different local responses itself create a characteristic galaxy mass?

At fixed stellar mass and epoch, the population slope of interest describes how the mean inferred oxygen abundance changes with the total star formation rate,

$$
\beta_{\mathrm{population}}=
\frac{\partial\,
\mathbb E\!\left[12+\log_{10}(\mathrm{O/H})_{\mathrm{integrated}}
\mid M_\star,\ln \mathrm{SFR}_{\mathrm{total}}\right]}
{\partial\ln \mathrm{SFR}_{\mathrm{total}}}.
$$

The result depends on the aperture and abundance diagnostic. [Carnevale et al. (2026), §§III–IV](https://arxiv.org/html/2608.24826v1) discuss how the apparent transition changes with diagnostic and selection. The value 10.5 is a target for the theory.

#### The sign restriction in Kai Wang's framework

[Kai Wang et al. (2026)](https://arxiv.org/html/2608.04784v1) link gas content, stellar mass and metallicity as galaxies evolve from inflow-driven growth towards equilibrium. With common efficiency and feedback loading, the gas relation projects into a dependence on stellar mass divided by SFR. On a branch where gas abundance increases with that ratio,

$$
\left.\frac{\partial Z_{\mathrm{gas}}}{\partial\ln \mathrm{SFR}_{\mathrm{total}}}\right|_{M_\star}
=-\frac{M_\star}{\mathrm{SFR}_{\mathrm{total}}}
\frac{dZ_{\mathrm{gas}}}{d(M_\star/\mathrm{SFR}_{\mathrm{total}})}\le0.
$$

Saturation flattens this slope. A positive branch needs another dependence within a fixed stellar mass interval. A variation in mean loading with stellar mass alone cannot supply it.

#### The ideal solution before eliminating time

For constant pristine inflow, initially empty gas and stellar reservoirs and a constant star formation efficiency within each galaxy, the equilibration time and gas abundance are

$$
\tau_{\mathrm{equilibrium}}=\frac{1}{(1-R+\eta)\mathrm{SFE}_{\mathrm{galaxy}}},\qquad
\mathrm{SFE}_{\mathrm{galaxy}}=\frac{\mathrm{SFR}_{\mathrm{total}}}{M_{\mathrm{gas}}},
$$

$$
Z_{\mathrm{gas}}(t)=\frac{y(1-R)}{1-R+\eta}
\left[1-\frac{t/\tau_{\mathrm{equilibrium}}}{\exp(t/\tau_{\mathrm{equilibrium}})-1}\right].
$$

Here $M_{\mathrm{gas}}$ denotes the global regulator's gas mass. Paper I uses the local molecular column. Relating the two requires a prescription for the atomic and molecular phases.

### How efficiency and gas retention can change the slope

The [August FMR derivation, §§4 and 7](20260831_FMR_Derivation_and_High_Mass_Inversion.md) integrates the stellar mass formed in the same ideal solution. For a constant return fraction,

$$
\frac{(1-R+\eta) M_\star}{(1-R) M_{\mathrm{gas}}}
=\frac{t/\tau_{\mathrm{equilibrium}}}{1-\exp(-t/\tau_{\mathrm{equilibrium}})}-1.
$$

The right side increases with time in units of the equilibration time. Together with the abundance equation on the preceding page, this eliminates the age of the system. Under the fixed star formation law, insert $M_{\mathrm{gas}}=\mathrm{SFR}_{\mathrm{total}}/\mathrm{SFE}_{\mathrm{galaxy}}$.

#### Which dependence must become strong enough?

Let $\beta_{\mathrm{fixed}}$ be the logarithmic abundance slope at fixed stellar mass, efficiency and loading in this solution,

$$
\beta_{\mathrm{fixed}}=
\left.\frac{\partial\ln Z_{\mathrm{gas}}}{\partial\ln \mathrm{SFR}_{\mathrm{total}}}\right|_{M_\star,\,\mathrm{SFE}_{\mathrm{galaxy}},\,\eta},
\qquad -1<\beta_{\mathrm{fixed}}<0.
$$

This slope approaches $-1$ early in the ideal evolution and zero near equilibrium. The August calculation allows the constant efficiency and loading of individual galaxies to differ along a smooth family at fixed stellar mass and epoch. With a common yield and return fraction its result is

$$
\begin{aligned}
\left.\frac{d\ln Z_{\mathrm{gas}}}{d\ln \mathrm{SFR}_{\mathrm{total}}}\right|_{M_\star}
={}&\beta_{\mathrm{fixed}}
\left(1-\frac{d\ln \mathrm{SFE}_{\mathrm{galaxy}}}{d\ln \mathrm{SFR}_{\mathrm{total}}}\right)\\
&-(1+\beta_{\mathrm{fixed}})
\frac{d\ln(1-R+\eta)}{d\ln \mathrm{SFR}_{\mathrm{total}}}.
\end{aligned}
$$

All derivatives on the right follow the same fixed-mass family. A positive branch has two simple limiting routes.

- **Fixed loading.** Efficiency must increase more than proportionally to star formation rate. The higher-SFR galaxies then have smaller gas reservoirs and consume them faster.
- **Fixed efficiency.** The net loss factor must fall sufficiently rapidly as SFR rises,

$$
\frac{d\ln(1-R+\eta)}{d\ln \mathrm{SFR}_{\mathrm{total}}}<
\frac{\beta_{\mathrm{fixed}}}{1+\beta_{\mathrm{fixed}}}.
$$

The second condition becomes easier to meet near equilibrium. The slope along an ideal family can differ from a regression measured over a mixed population.

> **Connection to the local model.** Can the gas cycle generate either dependence? Ask how much of the physical abundance follows from stellar, atomic and molecular surface densities before projecting molecular gas into star formation.

### 4.2 Can local sign changes produce the global one?

#### Start with two zones and keep their weights explicit

The discussion extends the local-to-global argument of [Sánchez Almeida & Sánchez-Menguiano (2019)](https://arxiv.org/abs/1905.05826) by allowing both signs to coexist. Split the disc above and below the local inversion density. The high-density fraction of star formation is

$$
f_{\mathrm{SFR,high}}=\frac{\mathrm{SFR}_{\mathrm{high}}}{\mathrm{SFR}_{\mathrm{high}}+\mathrm{SFR}_{\mathrm{low}}}.
$$

For linear abundances, the SFR-weighted mean and its differential are

$$
\langle Z_{\mathrm{gas}}\rangle_{\mathrm{SFR}}=f_{\mathrm{SFR,high}} Z_{\mathrm{high}}+(1-f_{\mathrm{SFR,high}})Z_{\mathrm{low}},
$$

$$
\begin{aligned}
d\langle Z_{\mathrm{gas}}\rangle_{\mathrm{SFR}}={}&f_{\mathrm{SFR,high}}\,dZ_{\mathrm{high}}
+(1-f_{\mathrm{SFR,high}})\,dZ_{\mathrm{low}}\\
&+(Z_{\mathrm{high}}-Z_{\mathrm{low}})\,df_{\mathrm{SFR,high}}.
\end{aligned}
$$

The last term measures redistribution. When the inner zone is more enriched and the outer disc fades, the integrated abundance rises even if both local abundances stay fixed.

#### A conditional crossing

Suppose the two zones share the same fractional change in SFR. Their relative weights then stay fixed. Let their slopes in linear abundance units be

$$
\beta_{\mathrm{high}}=\frac{dZ_{\mathrm{high}}}{d\ln \mathrm{SFR}_{\mathrm{high}}}>0,\qquad
\beta_{\mathrm{low}}=\frac{dZ_{\mathrm{low}}}{d\ln \mathrm{SFR}_{\mathrm{low}}}<0.
$$

The integrated response is the weighted sum of these slopes. Setting it to zero gives

$$
f_{\mathrm{SFR,high}}^{\mathrm{inversion}}
=\frac{|\beta_{\mathrm{low}}|}{\beta_{\mathrm{high}}+|\beta_{\mathrm{low}}|}.
$$

Equal slope magnitudes give one half. A Spearman coefficient carries no slope units. The local rank result in §3 still needs a model for response amplitudes and for the regional fluctuations that accompany a change in total SFR.

#### How a surface density could set a mass

$$
f_{\mathrm{SFR,high}}(M_\star)=
\frac{\int_{\Sigma_\star(\mathbf r)>\Sigma_{\star,\mathrm{inv}}}\Sigma_{\mathrm{SFR}}(\mathbf r)\,dA}
{\int_{\mathrm{disc}}\Sigma_{\mathrm{SFR}}(\mathbf r)\,dA}.
$$

The candidate inversion mass is where this fraction reaches the value above. A family of discs may cross it once, several times or never.

> **Derivation to try.** Give the stellar and SFR discs separate exponential scale lengths. Find the radius where the stellar profile reaches the resolved threshold. Integrate the star formation inside it and insert a mass–size relation. When is the crossing unique? How does truncation move it?

### 4.3 Spatial coherence and integrated scatter

#### The integrated sign depends on spatial covariance

Around a common reference at fixed stellar mass, the first-order change in total SFR and the change in the high-density fraction are

$$
\begin{aligned}
\delta\ln \mathrm{SFR}_{\mathrm{total}}={}&f_{\mathrm{SFR,high}}\,\delta\ln \mathrm{SFR}_{\mathrm{high}}\\
&+(1-f_{\mathrm{SFR,high}})\,\delta\ln \mathrm{SFR}_{\mathrm{low}},\\
\delta f_{\mathrm{SFR,high}}={}&f_{\mathrm{SFR,high}}(1-f_{\mathrm{SFR,high}})
(\delta\ln \mathrm{SFR}_{\mathrm{high}}-\delta\ln \mathrm{SFR}_{\mathrm{low}}).
\end{aligned}
$$

Taking the covariance of the weighted abundance in §4.2 with the total SFR fluctuation gives

$$
\begin{aligned}
&\mathrm{Cov}(\delta \langle Z_{\mathrm{gas}}\rangle_{\mathrm{SFR}},\delta\ln \mathrm{SFR}_{\mathrm{total}})\\
&\quad = f_{\mathrm{SFR,high}}\,\mathrm{Cov}(\delta Z_{\mathrm{high}},\delta\ln \mathrm{SFR}_{\mathrm{total}})\\
&\qquad +(1-f_{\mathrm{SFR,high}})\,\mathrm{Cov}(\delta Z_{\mathrm{low}},\delta\ln \mathrm{SFR}_{\mathrm{total}})\\
&\qquad +(Z_{\mathrm{high}}-Z_{\mathrm{low}})\,\mathrm{Cov}(\delta f_{\mathrm{SFR,high}},\delta\ln \mathrm{SFR}_{\mathrm{total}}).
\end{aligned}
$$

Each abundance now couples to the total fluctuation, including the other zone. The redistribution term may change the sign. The zero can occur at a different fraction from the coherent case.

#### How much scatter survives integration?

For regional rates $\mathrm{SFR}_i$, the exact variance of the total is

$$
\mathrm{Var}(\mathrm{SFR}_{\mathrm{total}})=\sum_i \mathrm{Var}(\mathrm{SFR}_i)
+2\sum_{i<j}\mathrm{Cov}(\mathrm{SFR}_i,\mathrm{SFR}_j).
$$

For independent regions with equal mean rates and fractional variances, fractional scatter falls as the inverse square root of the number of regions. Common fluctuations can survive the sum. Paper I's spatial coherence statistic motivates the question but leaves the covariance matrix to be determined.

#### Questions for further work

1. **Common cause or changing weights?** Vary the mass–size relation at fixed local physics. Then vary gas cycling and retention at fixed profiles. Can either change alone produce both signs?
2. **From two zones to a disc.** Derive the mean relation and its scatter for independent regions, coherent forcing and a finite correlation length. Compare with the restriction in §4.1.
3. **What does integration measure?** A strong-line abundance requires summing each line flux before forming ratios. It can change with excitation weights at fixed physical abundance.

Local ordinary differential equations and a rule for their joint fluctuations suffice to begin. Explicit transport becomes necessary for the dynamics of mixing, advection and boundary fluxes.

## Where we can resume

### Four calculations to reopen

**1. Environmental response.** Begin with the equation for the oxygen surface density in §1.1. Retain arbitrary initial molecular content and abundance. Check equal removal rates, vanishing supply and initial balance. Derive the size, sign and timing of the response before adding physical processes.

**2. Supply as an inverse problem.** Begin with the retained and subsequently supplied columns in §2.1. What information guarantees the ordering of the present supply rates? What additional constraint gives their absolute values? Which conclusions survive two-way exchange?

**3. The numerical local inversion.** Use the covariance and rank conditions in §§3.1–3.2. Derive the dependence of gas fluctuations or the ratio of retained to supplied gas on stellar surface density. Specify the time interval. Predict the crossing before comparing it with the observed range.

**4. The integrated inversion and scatter.** Begin with the fraction of star formation above the local threshold in §4.2. When does the integrated relation reduce to a one-zone law? What additional information about geometry and coherence determines the mass and scatter?

### What belongs to this stage of the theory?

The first reply outlined six possibilities. The second exchange combined the general time-dependent and environmental calculations in §1, used the two phases for §2, retained the resolved inversion in §3 and separated spatial integration in §4 from explicit transport.

We can study time-dependent inputs and chemical memory analytically while leaving detailed pPXF star formation history reconstruction for later. The current uncertainties in stellar age, metallicity and reddening mainly limit attempts to estimate individual time derivatives. A spatially coupled model can also wait.

### Sources to return to

- **Analytical gas evolution.** [Lilly et al. (2013)](https://arxiv.org/abs/1303.5059) for the regulator budget, [Spitoni et al. (2017)](https://arxiv.org/abs/1605.05603) and [Belfiore et al. (2019)](https://arxiv.org/abs/1903.05105) for exponential supply. In the latter, the inverse infall and equilibration times correspond to $\gamma_{\mathrm{HI}}$ and $\gamma_{\mathrm{H_2}}$. Here the donor is explicit and our initial gas is already enriched.
- **Phase exchange and fluctuations.** [de Bennassuti et al. (2014)](https://arxiv.org/abs/1409.5798) for two chemical budgets, [Wang & Lilly (2021)](https://arxiv.org/abs/2009.01935) for inflow and efficiency fluctuations, and [Tacchella et al. (2020)](https://arxiv.org/abs/2006.09382) for gas cycling times.
- **Record of the discussion.** The [chat and attached notebook](https://chatgpt.com/c/6b1cd2dd-f3b0-83ec-aea5-be38f8d5d1f0) give the early-time example and paired rank calculation. The [integrated MAUVE notebook](../../further/20261208_initial_check_integrated_MZR.ipynb) supplied an observational motivation. Differences between infall stages contribute substantially to its high-mass trend. They do not determine the chemical history or the inversion mass.
