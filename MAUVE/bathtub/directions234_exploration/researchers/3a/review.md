# Phase B · Independent examination of [3B](../3b/report.md)

**The weighted sign theorem survives.** The independent-draw identity gives $4\,\mathrm{Cov}(U,V)$ with midranks, including ties. Pair ordering fixes the direction of every switch even with a fixed joint law of depletion times. The Gaussian conditioning argument gives the stated strict finite-root condition $c<\min(a^2,b^2)$. I found no algebraic error in these results. [The pair check](../3b/component_ranks.py) uses continuous draws and the finite tie-free normalization. I separately checked the identity and numerator monotonicity on 49 ratios $k=j/4$ with $j=1,\ldots,49$, $X=(1,1,3,2,4,1)$, $Y=(1,2,3,3,3,4)$, depletion times $(2,1,1,2,3,1)$ and weights proportional to $(1,4,6,4,3,2)$. All passed at $10^{-12}$. Neither a varying selection nor a varying joint law across densities inherits the monotonicity automatically.

**A stronger incompatibility with stationary forcing.** Consider an unselected stationary ensemble at fixed stellar density, common fractional removal $\gamma>0$, a common finite interval $T>0$, and finite second moments. Let $G$ be the molecular column, $\mu$ its mean and $a=\exp(-\gamma T)$. Continuity gives $AX=aG(t-T)$ and $BY=G(t)-aG(t-T)$. If $X,Y$ are exchangeable, their equal means imply $A/(A+B)=a$, regardless of how the typical columns were parameterized. After normalizing both factors to unit mean,

$$
X=G(t-T)/\mu,\qquad aX+(1-a)Y=G(t)/\mu .
$$

Stationarity equates the variances on the two sides in time. Exchangeability implies

$$
\mathrm{Var}[aX+(1-a)Y]=\mathrm{Var}(X)-a(1-a)\mathrm{Var}(X-Y).
$$

Hence $X=Y$ almost surely. Common endpoints then make the abundance rank undefined. This holds even for fluctuating supply and extends the patch-by-patch equilibrium warning in 3B §4. In the stationary comparison the retained endpoint also inherits the previous abundance, which will generally vary. A nondegenerate exchangeable example needs some premise to fail, for instance a finite onset, nonstationary selection of initial and final columns, or varying survival factors. The illustrative 611 Myr result describes a finite-window construction. No inconsistency arises if the two routes are explicitly separate hypotheses.

**Weighting checked.** I inspected the working 20260413 plotting notebook cell 6 and independently read all 13 galaxies' spatial, gas and EW maps. I recovered 715,707 entries and 511,796 dual-secure flags. Using the recorded density edges in [profiles.csv](../3b/profiles.csv), I recomputed the clipping and weighted rank CDFs via grouped masses and weighted covariance. In bins 2 and 3 the pooled, dual-secure fixed-edge, equal-host and equal-spatial-bin coefficients match the eight recorded values within $3\times10^{-14}$. The within-host contribution uses pooled standardized ranks. It cannot be read as a weighted mean of separate host Spearman coefficients. I did not re-extract the PDF or rerun the complete sensitivity series.

**Minimum input.** For the general pair theorem, determine the independently clocked, selected pair-weight distribution and surviving column ratio versus density, including the depletion law, and certify endpoint order or its error bound. In a stationary version first enforce the two-time molecular covariance constraint above and propagate the actual chemical history. A visibility lifetime and equal mean columns alone do not specify that distribution.
