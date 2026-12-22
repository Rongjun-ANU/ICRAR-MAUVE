# When does the metallicity scatter peak?

**MAUVE  ·  Direction 1**  |  Analytical working note  |  22 December 2026

We follow the maximum azimuthal scatter of $\log_{10}Z_{\mathrm{gas}}$ and the most negative local covariance of $\log_{10}Z_{\mathrm{gas}}$ with $\log_{10}\Sigma_{\mathrm{SFR}}$ after H I stripping begins. We impose no initial gas or chemical equilibrium.

The timing results below concern a ring where only the stripping rate varies. The supply starts no richer than the molecular gas, the yield and gas columns are positive, and the total H I removal rate exceeds the molecular removal rate everywhere.

**With two stripping rates, the covariance minimum comes later.** The metallicity contrast in dex is largest when the two sectors have the same fractional enrichment rate. At that instant their logarithmic star formation rates are still separating. The covariance continues to become more negative.

**With three or more rates the ordering can reverse.** Different pairs of sectors contribute to the scatter and the covariance with different weights. Even with identical initial conditions, a change in the area exposed to each stripping rate can make the two times coincide or switch their order.

## Four examples at a fixed radius

The times below are in Gyr from the simultaneous onset of starvation and stripping. All four rings start with a rising star formation rate (SFR). The first two also start with falling metallicity.

$$
\begin{array}{lrr}
 & \text{Maximum scatter} & \text{Minimum covariance}\\
\hline
\text{Disc A at 4 kpc} & 3.314 & 3.999\\
\text{Two sectors of equal area} & 3.373 & 4.096\\
\text{Three stripping rates} & 4.985 & 2.953\\
\text{Same three rates, different areas} & 2.800 & 2.800
\end{array}
$$

These values come from synthetic histories. They illustrate the dependence on model inputs. An infall-stage label alone supplies no elapsed time.

## How to use the result

**Arbitrary initial maps.** Sections 1–4 give the exact equations for both times. They apply to fixed spatial weights and include inherited metallicity and SFR structure. A finite peak or a negative covariance may be absent.

**A ring shaped by differential stripping.** Sections 5–8 derive the existence and ordering results. They assume that only the stripping rate varies and that H I disappears faster than molecular gas in every sector.

**Examples and time scales.** Sections 9–12 give the inputs, the remaining star formation and the change in ordering. Sections 13–15 derive explicit time estimates in a limiting regime. Sections 16–17 describe how we checked the global extrema. Section 18 shows when the covariance has no finite minimum.

## 1. Start with the full gas and metal histories

### Step 1. Set the initial maps independently

At each fixed radius and azimuth, choose $\Sigma_{\mathrm{HI}}(0)\geq0$, $\Sigma_{\mathrm{H_2}}(0)>0$ and $Z_{\mathrm{gas}}(0)>0$. Positive values of the molecular column and metallicity allow logarithms. The metal mass surface density of the star-forming gas is $\Sigma_Z=\Sigma_{\mathrm{H_2}}Z_{\mathrm{gas}}$.

We use [Paper I, §4](https://arxiv.org/html/2605.31412v1#S4) and the [Paper II gas histories, §§2–3](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md). External accretion stops at $t=0$. Conversion feeds molecular gas, and ram pressure removes only H I directly. We assume prompt recycling, local mixing, feedback at the local composition and no transport between regions. The coefficients are constant in time within each region. Positions are implicit until we average.

$$
\begin{aligned}
\gamma_{\mathrm{HI}}&=\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}},
&\gamma_{\mathrm{H_2}}&=\frac{1-R+\eta}{\tau_{\mathrm{dep}}},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
e^{-\gamma_{\mathrm{HI}}t},
&\Sigma_{\mathrm{SFR}}(t)&=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{1}
$$

The time scales are positive, $0\le R<1$, and the feedback loading $\eta$, stripping rate, yield $y$ per unit mass locked into stars and supply metallicity $Z_\Phi$ are nonnegative.

### Step 2. Add the material present at onset and the material supplied later

From equations (5)–(6) of the [spatial derivation](20261222%20Spatial%20metallicity%20evolution%20under%20HI%20stripping.md), gas that enters at $u$ is exposed to molecular removal and metal production for $t-u$.

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(t)
={}&\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}\\
&+\int_0^t\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}\,du ,
\end{aligned}
\tag{2}
$$

$$
\begin{aligned}
\Sigma_Z(t)
={}&\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
\left[Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t\right]\\
&+\int_0^t\Sigma_\Phi(u)e^{-\gamma_{\mathrm{H_2}}(t-u)}
\left[Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}(t-u)\right]du .
\end{aligned}
\tag{3}
$$

Divide (3) by (2) to obtain $Z_{\mathrm{gas}}(t)$. The [one-region solution](20261222%20Gas-phase%20metallicity%20after%20HI%20stripping.md) evaluates these integrals for either ordering of the removal rates and at equality. No singularity occurs when the rates agree.

## 2. Calculate the rates in each region

### Step 3. Differentiate the two logarithms

In the metal budget, removal at the local metallicity cancels the same contribution in the molecular budget when we differentiate their ratio. The molecular depletion time is constant at each position. Consequently,

$$
\begin{aligned}
\frac{\partial Z_{\mathrm{gas}}}{\partial t}
&=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-(Z_{\mathrm{gas}}-Z_\Phi)\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}},\\
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t}
&=\frac{1}{\ln 10}\left[
\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}}
-\left(1-\frac{Z_\Phi}{Z_{\mathrm{gas}}}\right)
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right],\\
\frac{\partial\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t}
&=\frac{1}{\ln 10}\left[
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\right].
\end{aligned}
\tag{4}
$$

In particular, $\Sigma_\Phi(0)/\Sigma_{\mathrm{H_2}}(0)$ is free. We make no assumption that production initially balances dilution or that supply balances molecular gas removal.

### Step 4. Differentiate once more to classify stationary points

The derivative of the supply is $-\gamma_{\mathrm{HI}}\Sigma_\Phi$. Apply the quotient rule and substitute the molecular budget.

$$
\frac{\partial}{\partial t}
\left(\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right)
=-\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
\left(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}+
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right).
\tag{5}
$$

Differentiate the first line of (4). One contribution comes from the changing metallicity contrast and the other from (5).

$$
\begin{aligned}
\frac{\partial^2 Z_{\mathrm{gas}}}{\partial t^2}
={}&\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
\Bigg[\left(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}+
2\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right)
(Z_{\mathrm{gas}}-Z_\Phi)
-\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Bigg].
\end{aligned}
\tag{6}
$$

For both logarithms the required derivatives are now known.

$$
\begin{aligned}
\frac{\partial^2\log_{10}Z_{\mathrm{gas}}}{\partial t^2}
&=\frac{1}{\ln 10}\left[
\frac{1}{Z_{\mathrm{gas}}}\frac{\partial^2 Z_{\mathrm{gas}}}{\partial t^2}
-\left(\frac{1}{Z_{\mathrm{gas}}}\frac{\partial Z_{\mathrm{gas}}}{\partial t}\right)^2\right],\\
\frac{\partial^2\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t^2}
&=\frac{1}{\ln 10}\frac{\partial}{\partial t}
\left(\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right).
\end{aligned}
\tag{7}
$$

## 3. When is the azimuthal scatter largest?

### Step 5. Differentiate the squared metallicity residual

At a fixed radius use fixed angular weights $w_i\geq0$ with $\sum_i w_i=1$. The mean is the corresponding weighted sum. For a continuous ring with uniform angular coverage,

$$
\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi
=\frac{1}{2\pi}\int_0^{2\pi}\log_{10}Z_{\mathrm{gas}}(r,\varphi,t)\,d\varphi.
$$

The population variance in dex squared is

$$
\sigma^2_{\varphi,\log_{10}Z_{\mathrm{gas}}}(t)
=\left\langle
\left[\log_{10}Z_{\mathrm{gas}}(t)
-\left\langle\log_{10}Z_{\mathrm{gas}}(t)\right\rangle_\varphi\right]^2
\right\rangle_\varphi .
\tag{8}
$$

The term from differentiating the mean multiplies the mean residual, which vanishes. The remaining term is

$$
\frac{d\sigma^2_{\varphi,\log_{10}Z_{\mathrm{gas}}}}{dt}
=2\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t}\right).
\tag{9}
$$

### Step 6. Solve for the peak time

The variance and its square root have the same maxima. Substitute (4) into (9), divide by $2/\ln 10$ and set the result to zero. At an interior peak $t_{\mathrm{scatter}}$ the maps evaluated at that time satisfy

$$
\boxed{
\begin{aligned}
&\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}}\right)\\
&=\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}}\right]
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}\right).
\end{aligned}}
\tag{10}
$$

The two sides quantify how enrichment and dilution vary with the current metallicity. During growth, sectors above the mean gain more dex per unit time on average. During decay the lower-metallicity sectors catch up in dex. Individual sectors can still be enriching at the peak.

### Step 7. Test the curvature

Differentiate both entries of the covariance in (9).

$$
\begin{aligned}
\frac{1}{2}\frac{d^2\sigma^2_{\varphi,\log_{10}Z_{\mathrm{gas}}}}{dt^2}
={}&\operatorname{Var}_\varphi\left(
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t}\right)\\
&+\operatorname{Cov}_\varphi\left(\log_{10}Z_{\mathrm{gas}},
\frac{\partial^2\log_{10}Z_{\mathrm{gas}}}{\partial t^2}\right).
\end{aligned}
\tag{11}
$$

Negative curvature at a root gives a strict local maximum. A change of (9) from positive to negative also identifies a maximum when the second derivative vanishes.

## 4. When is the covariance most negative?

### Step 8. Differentiate the product of the two residuals

At each position pair the metallicity with the local SFR surface density. Use fixed units inside the logarithms. Subtract the two current ring means and average their product. Differentiate as in (9), now differentiating each factor separately.

$$
\begin{aligned}
&\frac{d}{dt}\operatorname{Cov}_\varphi
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})\\
&=\operatorname{Cov}_\varphi\left(
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t},
\log_{10}\Sigma_{\mathrm{SFR}}\right)
+\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\frac{\partial\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t}\right).
\end{aligned}
\tag{12}
$$

### Step 9. Solve for the minimum time

Use (4) to evaluate both terms. At an interior $t_{\mathrm{covariance}}$ the two contributions cancel.

$$
\boxed{
\begin{aligned}
&\operatorname{Cov}_\varphi\left(
\frac{y(1-R)}{\tau_{\mathrm{dep}}Z_{\mathrm{gas}}}
-\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}}\right]
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}},
\log_{10}\Sigma_{\mathrm{SFR}}\right)\\
&=-\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\right).
\end{aligned}}
\tag{13}
$$

The left side measures how the enrichment rate varies with SFR. The right side measures how rapidly SFR differences develop in relation to metallicity. A minimum has a negative-to-positive derivative change. A sufficient local curvature test at a root is

$$
\begin{aligned}
&\operatorname{Cov}_\varphi\left(
\frac{\partial^2\log_{10}Z_{\mathrm{gas}}}{\partial t^2},
\log_{10}\Sigma_{\mathrm{SFR}}\right)
+2\operatorname{Cov}_\varphi\left(
\frac{\partial\log_{10}Z_{\mathrm{gas}}}{\partial t},
\frac{\partial\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t}\right)\\
&\qquad+\operatorname{Cov}_\varphi\left(
\log_{10}Z_{\mathrm{gas}},
\frac{\partial^2\log_{10}\Sigma_{\mathrm{SFR}}}{\partial t^2}\right)>0 .
\end{aligned}
\tag{14}
$$

### Step 10. Select the global extrema

Insert (1)–(3) into (10) and (13). Each is a scalar equation in elapsed time with all initial maps retained. Different removal rates introduce different exponentials, so a common elementary time formula is generally unavailable. Compare the values at all candidates, at $t=0$ and at the end of the chosen interval or in the late-time limit. If the minimum is nonnegative, the sample never develops a negative covariance on that interval.

These equations also apply to a fixed stellar surface density bin by using its weighted population throughout. A bin spanning several radii can give different times from a ring. The statistic here is a same-position covariance in dex squared. A rank correlation has its own time dependence.

For initially structured rings the extrema here refer to the actual maps. To time an offset relative to starvation, apply the calculation to both maps and equate the derivatives of the same statistic. For scatter itself, divide (9) by twice the instantaneous scatter wherever it is positive.


## 5. Which contrasts keep growing?

### Step 11. Isolate the effect of differential stripping

Take common positive initial gas columns, $Z_{\mathrm{gas}}(0)\ge Z_\Phi\ge0$, $Z_{\mathrm{gas}}(0)>0$, positive yield and common local coefficients except for a nonconstant $\gamma_{\mathrm{strip}}(\varphi)$. Assume simultaneous onset. For the next four sections we impose

$$
\gamma_{\mathrm{HI}}(\varphi)-\gamma_{\mathrm{H_2}}>0
\quad\text{with a positive lower bound over the ring.}
\tag{15}
$$

The ring can start with an increasing or decreasing SFR and metallicity. Equation (15) compares removal rates. It places no balance condition on the initial supply.

Multiply (2) by $e^{\gamma_{\mathrm{H_2}}t}$. Every gas contribution that entered at $u$ then has weight proportional to $e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}$. Assign the retained initial gas entry time zero. Differentiating the logarithm of the molecular column with respect to the stripping rate gives minus the mean entry time,

$$
\begin{aligned}
-\frac{\partial\ln\Sigma_{\mathrm{H_2}}(t)}{\partial\gamma_{\mathrm{strip}}}
&=\left\langle u\right\rangle_{\mathrm{gas}}(t)\\
&=\frac{\displaystyle\Sigma_\Phi(0)
\int_0^t u\,e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}
{\displaystyle\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)
\int_0^t e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}.
\end{aligned}
\tag{16}
$$

The weights decrease with entry time, so $0<\langle u\rangle_{\mathrm{gas}}<t/2$ for $t>0$. Pairing times $u$ and $t-u$ gives more weight to the earlier one. The retained gas at zero lowers the mean further.

### Step 12. Show that the log SFR difference grows

The logarithmic derivative of the current supply with respect to the stripping rate is $-t$. Subtract the molecular derivative in (16).

$$
\frac{\partial}{\partial\gamma_{\mathrm{strip}}}
\ln\left(\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}\right)
=-t+\left\langle u\right\rangle_{\mathrm{gas}}(t)<0 .
\tag{17}
$$

Use “strong” and “weak” for the larger and smaller stripping rates. Equation (4) then gives

$$
\frac{d}{dt}
\log_{10}\frac{\Sigma_{\mathrm{SFR,weak}}}{\Sigma_{\mathrm{SFR,strong}}}
=\frac{1}{\ln 10}\left(
\frac{\Sigma_{\Phi,\mathrm{weak}}}{\Sigma_{\mathrm{H_2,weak}}}
-\frac{\Sigma_{\Phi,\mathrm{strong}}}{\Sigma_{\mathrm{H_2,strong}}}
\right)>0 .
\tag{18}
$$

The ratio starts at unity. Its logarithm keeps increasing even after both SFRs begin to decline.

## 6. Why does the scatter eventually fall?

### Step 13. Compare the two dilution rates in linear metallicity

Subtract $Z_\Phi$ times (2) from (3), or integrate the budget for the metal mass above the supply abundance. The dilution term in (4) is then

$$
\begin{aligned}
&[Z_{\mathrm{gas}}(t)-Z_\Phi]\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}\\
&=\frac{\Sigma_\Phi(0)e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}}
{\left[e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)\right]^2}
\Bigg\{\Sigma_{\mathrm{H_2}}(0)[Z_{\mathrm{gas}}(0)-Z_\Phi]\\
&\qquad\qquad+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\int_0^t e^{\gamma_{\mathrm{H_2}}u}\Sigma_{\mathrm{H_2}}(u)\,du\Bigg\}.
\end{aligned}
\tag{19}
$$

The braces are positive and decrease with the stripping rate by (16). The logarithmic derivative of the prefactor with respect to that rate is $-t+2\langle u\rangle_{\mathrm{gas}}<0$. Thus the whole dilution term decreases. Subtract the two linear metallicity equations in (4). Their metal production terms cancel, giving

$$
\boxed{
\frac{d}{dt}
\left[Z_{\mathrm{gas,strong}}(t)-Z_{\mathrm{gas,weak}}(t)\right]>0 .}
\tag{20}
$$

Every pair starts at equal metallicity. The stronger stripping rate gives a larger metal fraction and a smaller SFR from then on. Its **linear** metallicity excess grows throughout the evolution.

### Step 14. Take the late-time limit in dex

From (2)–(3) and (16), the instantaneous metallicity is exactly

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)
={}&Z_\Phi+
\frac{\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}{\Sigma_{\mathrm{H_2}}(t)}
[Z_{\mathrm{gas}}(0)-Z_\Phi]\\
&+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[t-\langle u\rangle_{\mathrm{gas}}(t)\right].
\end{aligned}
\tag{21}
$$

Under (15) both integrals in (16) converge. Each metallicity grows with the same linear slope $y(1-R)/\tau_{\mathrm{dep}}$ plus a bounded offset. Hence

$$
\log_{10}\frac{Z_{\mathrm{gas,strong}}}{Z_{\mathrm{gas,weak}}}
=\log_{10}\left(1+
\frac{Z_{\mathrm{gas,strong}}-Z_{\mathrm{gas,weak}}}
{Z_{\mathrm{gas,weak}}}\right)\longrightarrow 0 .
\tag{22}
$$

The numerator of the fraction grows to a finite limit while the denominator keeps increasing. The log SFR separation tends to a positive finite constant. The scatter in dex and the covariance magnitude therefore vanish at late times. These are formal limits as the molecular reservoir disappears.

Equation (20) implies the opposite behaviour for scatter in **linear** metallicity. Its variance is a weighted sum of squared linear differences, so it rises monotonically to a finite limit. The choice of logarithmic units is essential to the finite scatter peak.

## 7. Two stripping rates give a strict ordering

### Step 15. Write each statistic as a product of contrasts

Let the two groups have fixed area fractions $w_{\mathrm{strong}}$ and $w_{\mathrm{weak}}$, both positive and summing to one. Subtracting the weighted mean in each group gives the contrast times the other group's weight, with opposite signs. Squaring or multiplying the residuals and averaging gives

$$
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}(t)
&=\sqrt{w_{\mathrm{strong}}w_{\mathrm{weak}}}
\log_{10}\frac{Z_{\mathrm{gas,strong}}}{Z_{\mathrm{gas,weak}}},\\
\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})
&=-w_{\mathrm{strong}}w_{\mathrm{weak}}
\log_{10}\frac{Z_{\mathrm{gas,strong}}}{Z_{\mathrm{gas,weak}}}
\log_{10}\frac{\Sigma_{\mathrm{SFR,weak}}}{\Sigma_{\mathrm{SFR,strong}}}.
\end{aligned}
\tag{23}
$$

Both magnitudes start at zero, are strictly positive for $t>0$ and tend back to zero. Each attains a maximum at a finite positive time.

### Step 16. Solve the two timing conditions

Set the derivative of the first contrast to zero. The scatter peaks at equal fractional enrichment rates,

$$
\boxed{
\frac{1}{Z_{\mathrm{gas,strong}}}
\frac{dZ_{\mathrm{gas,strong}}}{dt}
=
\frac{1}{Z_{\mathrm{gas,weak}}}
\frac{dZ_{\mathrm{gas,weak}}}{dt}.}
\tag{24}
$$

Both rates must be positive there. Their common value equals the derivative in (20) divided by the positive difference in (20). For the minimum covariance, differentiate the product in (23) and divide by the positive product of the two contrasts.

$$
\boxed{
\frac{\displaystyle\frac{d}{dt}
\log_{10}\frac{Z_{\mathrm{gas,strong}}}{Z_{\mathrm{gas,weak}}}}
{\displaystyle\log_{10}\frac{Z_{\mathrm{gas,strong}}}{Z_{\mathrm{gas,weak}}}}
=-
\frac{\displaystyle\frac{d}{dt}
\log_{10}\frac{\Sigma_{\mathrm{SFR,weak}}}{\Sigma_{\mathrm{SFR,strong}}}}
{\displaystyle\log_{10}\frac{\Sigma_{\mathrm{SFR,weak}}}{\Sigma_{\mathrm{SFR,strong}}}}.}
\tag{25}
$$

The metallicity contrast in dex must already be shrinking. Use (4) and (18) for the derivatives. The area fractions cancel from both timing equations.

### Step 17. Prove the ordering globally

Take the last global scatter maximum. At any earlier time the metallicity contrast is at most as large and the SFR contrast is strictly smaller by (18). Their product is therefore smaller. At the scatter maximum itself, the product still has positive derivative because only the first factor is stationary. Every global covariance minimum satisfies

$$
\boxed{t_{\mathrm{covariance}}>t_{\mathrm{scatter}}.}
\tag{26}
$$

This argument requires no assumption about the number of local extrema.

## 8. Why a ring with many rates can behave differently

### Step 18. Average over pairs of regions

Order the sectors by increasing stripping rate. For each pair $i<j$, sector $j$ experiences stronger stripping or the same rate. Expand the product of two differences and sum over the two indices. The same-position terms give the mean product and the cross terms give the product of the means. Each unordered pair then contributes once.

$$
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}^{\,2}
&=\sum_{i<j}w_iw_j
\left(\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}\right)^2,\\
-\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})
&=\sum_{i<j}w_iw_j
\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}
\log_{10}\frac{\Sigma_{\mathrm{SFR},i}}{\Sigma_{\mathrm{SFR},j}} .
\end{aligned}
\tag{27}
$$

For continuous angles use half the average over two independent draws. Equations (18), (20) and (22) again prove that both magnitudes reach positive maxima at finite times for any nonconstant rate distribution satisfying (15).

### Step 19. Compare the contributions at the scatter peak

At the maximum of the first sum, the pairwise terms obey

$$
\sum_{i<j}w_iw_j
\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}
\frac{d}{dt}\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}=0 .
\tag{28}
$$

Some pairs can still be separating while others are converging. The derivative of the second sum at that same time is

$$
\begin{aligned}
\sum_{i<j} w_iw_j\Bigg[&
\log_{10}\frac{\Sigma_{\mathrm{SFR},i}}{\Sigma_{\mathrm{SFR},j}}
\frac{d}{dt}\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}\\
&+\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}
\frac{d}{dt}\log_{10}\frac{\Sigma_{\mathrm{SFR},i}}{\Sigma_{\mathrm{SFR},j}}\Bigg].
\end{aligned}
\tag{29}
$$

The second term is positive for distinct rates. The first uses the SFR contrast as its weight. Equation (28) uses the metallicity contrast. The first term can therefore remain negative enough to outweigh the second. Sections 11–12 give examples.

**A useful special case.** When the two log maps are exactly linearly related with a common negative slope at the scatter peak, the first sum in (29) vanishes by (28). The covariance is still becoming more negative at that instant. A local slope test alone cannot exclude a larger earlier extremum.


## 9. The reference ring in Disc A

### Step 20. Insert the histories at 4 kpc

Use the synthetic example from §15 of the spatial note. Take $\Sigma_{\mathrm{H_2}}(0)=10$ and $\Sigma_{\mathrm{HI}}(0)=16$ in $M_\odot\,\mathrm{pc}^{-2}$, $\tau_{\mathrm{conv}}=\tau_{\mathrm{dep}}=2$ Gyr, $R=\eta=0.4$, $y=0.010$, $Z_{\mathrm{gas}}(0)=0.014$ and $Z_\Phi=0.007$. The initial fractional SFR derivative is $+0.30\,\mathrm{Gyr}^{-1}$ and the initial derivative of the linear metal fraction is $-0.0026\,\mathrm{Gyr}^{-1}$. Set

$$
\gamma_{\mathrm{strip}}(\varphi)=(1.4+0.60\cos\varphi)\,\mathrm{Gyr}^{-1}.
\tag{30}
$$

![Disc A metallicity scatter, covariance and fraction of initial star formation remaining.](assets/20261222_metallicity_peaks/disc_a_timing.png)

**Figure 1.** The markers show the extrema of the two spatial statistics and the corresponding mean SFR fractions. Both statistics vanish in the matched starvation ring, so their values also give the changes relative to starvation. The lower dashed curve shows the faster fading experiment in §10.

With 360 uniformly spaced azimuths, (10) gives **3.314 Gyr** and a scatter of **0.017950 dex**. Equation (13) gives **3.999 Gyr** and a covariance of **$-0.00090070$ dex$^2$**. At that second time the two terms in (12) are $+4.140\times10^{-5}$ and $-4.140\times10^{-5}$ dex$^2$ per Gyr.

The lag is **0.685 Gyr**, yet the scatter falls by only 1.7 per cent between the two times. A measurable difference in the two peak times would require more precision than the time separation alone suggests.

## 10. How much star formation remains?

### Step 21. Evaluate the SFR at either extremum

Divide (2) by the initial molecular column and use the same depletion time at both epochs. At any position the SFR fraction is

$$
\boxed{
\begin{aligned}
\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}
={}& e^{-\gamma_{\mathrm{H_2}}t}
\Bigg[1+\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}\\
&\qquad\times\int_0^t e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du
\Bigg].
\end{aligned}}
\tag{31}
$$

Disc A has a uniform initial SFR around the ring. Its mean fraction is the ratio of the mean SFRs. For unequal initial rates use the ratio of weighted sums to obtain the surviving fraction of the total SFR.

$$
\begin{array}{lrrr}
 &\text{Time (Gyr)}&\text{Mean fraction}&\text{Sector range}\\
\hline
\text{Maximum scatter}&3.314&30.8\%&26.7\%\text{ to }36.8\%\\
\text{Minimum covariance}&3.999&22.0\%&19.0\%\text{ to }26.5\%
\end{array}
$$

For illustration, suppose every sector had to retain at least 25 per cent of its initial SFR. The first sector passes below this fraction at 3.445 Gyr. The ring mean crosses it at 3.737 Gyr. The full ring meets this criterion at the scatter maximum and loses coverage before the covariance minimum. This illustrative fraction carries no MAUVE sensitivity calibration.

### Step 22. Separate the timing from the fading of the disc

Increase both $\gamma_{\mathrm{HI}}$ and $\gamma_{\mathrm{H_2}}$ by a common positive rate $\delta\gamma$ everywhere, keeping the conversion time, depletion time, yield, return fraction and initial state fixed. One implementation raises $\gamma_{\mathrm{strip}}$ by $\delta\gamma$ and $\eta$ by $\tau_{\mathrm{dep}}\delta\gamma$.

In (2) and (3) the additional survival factors for gas entering at $u$ multiply to $e^{-\delta\gamma u}e^{-\delta\gamma(t-u)}=e^{-\delta\gamma t}$. The initial terms have the same factor. Therefore,

$$
\begin{aligned}
Z_{\mathrm{gas,shifted}}(t)&=Z_{\mathrm{gas}}(t),\\
\log_{10}\Sigma_{\mathrm{SFR,shifted}}(t)
&=\log_{10}\Sigma_{\mathrm{SFR}}(t)-\frac{\delta\gamma\,t}{\ln 10}.
\end{aligned}
\tag{32}
$$

The uniform SFR offset cancels on centring. Both entire statistical histories and their extrema are unchanged at fixed coverage. With $\delta\gamma=0.30\,\mathrm{Gyr}^{-1}$ the mean SFR fractions at the very same times drop to **11.4 and 6.6 per cent**. The two times alone cannot determine the remaining SFR.

## 11. A reversal with three stripping rates

### Step 23. Construct a chemically uniform ring

Keep the depletion time, conversion time, yield, return fraction, feedback loading and initial molecular column of §9. Use $\Sigma_{\mathrm{HI}}(0)=20\,M_\odot\,\mathrm{pc}^{-2}$, $Z_{\mathrm{gas}}(0)=0.00915$ and $Z_\Phi=0.00900$. The initial fractional SFR derivative is $+0.50\,\mathrm{Gyr}^{-1}$ and $dZ_{\mathrm{gas}}/dt$ starts at $+0.00285\,\mathrm{Gyr}^{-1}$. Only the stripping rate varies.

$$
\begin{array}{lrrr}
\text{Sector} & 1 & 2 & 3\\
\hline
\gamma_{\mathrm{strip}}\ (\mathrm{Gyr}^{-1}) & 0.25 & 2.00 & 10.00\\
\text{Fraction of ring area} & 0.005 & 0.645 & 0.350
\end{array}
$$

![Three-sector reversal with covariance minimum preceding scatter maximum, and the contributions from sectors two and three.](assets/20261222_metallicity_peaks/three_rates.png)

**Figure 2.** Detail around the extrema. Both upper axes are expanded to show the small changes. The bottom panel is the contribution of the pair of sectors 2 and 3 divided by the corresponding sum in (27).

The covariance reaches **$-0.00048583$ dex$^2$ at 2.953 Gyr**. The scatter reaches **0.007367 dex at 4.985 Gyr**. The mean SFR fractions are 31.2 and 11.3 per cent respectively. The two times differ by 2.032 Gyr, while the scatter increases by just 0.7 per cent of its maximum over that interval.

The pair of largest sectors supplies 76.5 per cent of the covariance magnitude and 63.4 per cent of the variance at 2.953 Gyr. At 4.985 Gyr these shares fall to 59.6 and 35.8 per cent. The small sector matters more to the later variance because the metallicity contrast enters twice.

## 12. Can the two extrema coincide?

### Step 24. Prescribe the time and solve for the angular weights

Retain the three local histories in §11. At any chosen time we know all the pairwise contributions in (28) and (29). Each timing equation is linear in the three **products** $w_2w_3$, $w_3w_1$ and $w_1w_2$.

To make the construction explicit, the derivative of each log metallicity contrast is

$$
\begin{aligned}
\frac{d}{dt}\log_{10}\frac{Z_{\mathrm{gas},j}}{Z_{\mathrm{gas},i}}
=\frac{1}{\ln 10}\left[
\frac{1}{Z_{\mathrm{gas},j}}\frac{dZ_{\mathrm{gas},j}}{dt}
-\frac{1}{Z_{\mathrm{gas},i}}\frac{dZ_{\mathrm{gas},i}}{dt}
\right].
\end{aligned}
\tag{33}
$$

Use (4) on the right and (18) for the SFR contrast. Set (28) and (29) to zero. Solve the two homogeneous linear equations for the ratios of the three products by fixing one product to unity temporarily. A positive solution determines the areas uniquely when the two equations are independent. At $t=2.800$ Gyr we obtain

$$
\begin{aligned}
\frac{w_1}{w_3}&=\frac{w_1 w_2}{w_2 w_3}\simeq 0.0125002367,\\
\frac{w_2}{w_3}&=\frac{w_1 w_2}{w_3 w_1}\simeq 1.5556977188,\\
w_3&=\frac{1}{\displaystyle 1+\frac{w_1}{w_3}+\frac{w_2}{w_3}}.
\end{aligned}
\tag{34}
$$

Multiplying the first two ratios by the normalised $w_3$ gives the area fractions, rounded here,

$$
(w_1,w_2,w_3)=
(0.0048673182,\ 0.6057545975,\ 0.3893780843).
$$

### Step 25. Check the nature of both extrema

Simultaneous zero derivatives could also correspond to the wrong extrema. Equations (11) and (14) give the required negative variance curvature and positive covariance curvature. The global tests in §16 exclude larger scatter and a more negative covariance elsewhere for the unrounded solution.

$$
\begin{aligned}
t_{\mathrm{scatter}}&=t_{\mathrm{covariance}}=2.800\ \mathrm{Gyr},\\
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}&=0.0074054\ \mathrm{dex},\\
\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})
&=-0.00050227\ \mathrm{dex}^2.
\end{aligned}
$$

These constructed areas show that coincidence is possible. The narrow, weakly stripped sector and the chosen rates make this a mathematical example. For an observed ring the areas must come from the actual geometry and sampling.


## 13. A ring with small variations in stripping

### Step 26. Compute the response to a small increase in stripping

Return to the assumptions of §5. We can estimate the two times without following every sector when the stripping rates occupy a narrow range. First use exactly the entry-time weights in (16). Their variance is

$$
\begin{aligned}
\operatorname{Var}_{\mathrm{gas}}(u)
={}&\frac{\displaystyle\Sigma_\Phi(0)
\int_0^t u^2 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}
{\displaystyle\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)
\int_0^t e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}\\
&-\left\langle u\right\rangle_{\mathrm{gas}}^2 .
\end{aligned}
\tag{35}
$$

A derivative of the exponential with respect to the stripping rate introduces a factor $-u$. Applying the quotient rule to (16) therefore gives $\partial\langle u\rangle_{\mathrm{gas}}/\partial\gamma_{\mathrm{strip}}=-\operatorname{Var}_{\mathrm{gas}}(u)$. Differentiate the retained fraction in (21) using (16), then differentiate the enrichment time. Together these give

$$
\begin{aligned}
\frac{\partial\ln Z_{\mathrm{gas}}}{\partial\gamma_{\mathrm{strip}}}
={}&
\frac{Z_{\mathrm{gas}}(0)-Z_\Phi}{Z_{\mathrm{gas}}(t)}
\frac{\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}
{\Sigma_{\mathrm{H_2}}(t)}\langle u\rangle_{\mathrm{gas}}\\
&+\frac{y(1-R)}{\tau_{\mathrm{dep}} Z_{\mathrm{gas}}(t)}
\operatorname{Var}_{\mathrm{gas}}(u).
\end{aligned}
\tag{36}
$$

The first contribution comes from the initial metallicity contrast. The second comes from changes in the time available for metal production. It remains positive even if the initial gas and the supply have identical composition.

### Step 27. Expand each log map about the mean stripping rate

To first order, each centred log map equals its derivative at the mean rate times $\gamma_{\mathrm{strip}}-\langle\gamma_{\mathrm{strip}}\rangle_\varphi$. Use (16) for the SFR derivative and (36) for the metallicity derivative. Converting to base ten gives the leading terms

$$
\begin{aligned}
\sigma_{\varphi,\log_{10}Z_{\mathrm{gas}}}(t)
&\simeq \frac{\sqrt{\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})}}{\ln 10}
\frac{\partial\ln Z_{\mathrm{gas}}}{\partial\gamma_{\mathrm{strip}}},\\
-\operatorname{Cov}_\varphi(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})
&\simeq\frac{\operatorname{Var}_\varphi(\gamma_{\mathrm{strip}})}{(\ln 10)^2}
\langle u\rangle_{\mathrm{gas}}
\frac{\partial\ln Z_{\mathrm{gas}}}{\partial\gamma_{\mathrm{strip}}}.
\end{aligned}
\tag{37}
$$

Differentiate (16) with respect to $t$. The mean entry time increases at $\frac{\Sigma_\Phi}{\Sigma_{\mathrm{H_2}}}(t-\langle u\rangle_{\mathrm{gas}})>0$. Thus the covariance magnitude in this approximation peaks later by the same product argument as in §7. The spread of stripping rates sets the leading amplitudes. Their timing depends on the history at the mean rate.

## 14. An explicit estimate of the two times

### Step 28. Specify the extra conditions for the estimate

In §§14–15 evaluate $\gamma_{\mathrm{HI}}$ at the mean stripping rate. In addition to the narrow distribution of §13, take a small initial supply and a small initial metal fraction on the time scale set by the difference of the removal rates. Specifically,

$$
\begin{aligned}
\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
&\ll \gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}},\\
Z_{\mathrm{gas}}(0)&\ll
\frac{y(1-R)}
{\tau_{\mathrm{dep}}(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})} .
\end{aligned}
\tag{38}
$$

Keep $0\le Z_\Phi\le Z_{\mathrm{gas}}(0)$ and all initial metallicities positive. We seek the leading times as the three small ratios tend to zero, with a fixed shape of the shrinking stripping distribution. The initial SFR and metallicity derivatives need not vanish.

### Step 29. Identify the surviving time dependence

At times of order $1/(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$ the initial molecular column dominates the denominator in (16) and (35). The squared mean entry time is second order in the initial supply. In (21) the produced metals dominate, so $Z_{\mathrm{gas}}(t)\simeq y(1-R)t/\tau_{\mathrm{dep}}$. Substituting in (36) gives

$$
\begin{aligned}
\langle u\rangle_{\mathrm{gas}}
&\simeq\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}
\int_0^t u\,e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du,\\
\frac{\partial\ln Z_{\mathrm{gas}}}{\partial\gamma_{\mathrm{strip}}}
&\simeq\frac{\Sigma_\Phi(0)}{t\,\Sigma_{\mathrm{H_2}}(0)}
\int_0^t u^2 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du.
\end{aligned}
\tag{39}
$$

Thus scatter is proportional to the second integral divided by $t$. Covariance magnitude is proportional to the product of both integrals divided by $t$.

### Step 30. Differentiate to find the scatter maximum

The derivative of the second integral is its integrand at $t$. Setting the derivative of its ratio to $t$ to zero gives

$$
\boxed{
\frac{\displaystyle t^3 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}}
{\displaystyle\int_0^t u^2 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}=1 .}
\tag{40}
$$

The numerator measures the contribution of newly supplied gas to the growth of the response. The denominator measures the response accumulated over the earlier supply history.

**Why the maximum stays on this time scale.** Divide (36) by $\Sigma_\Phi(0)/\Sigma_{\mathrm{H_2}}(0)$. At early times the first term is at most $t^2/2$ by (16), and the second is at most $2t^2/3$ by (35) and $Z_{\mathrm{gas}}\ge y(1-R)t/(2\tau_{\mathrm{dep}})$. At late times both rescaled moments in (39) have bounded integrals, while $Z_{\mathrm{gas}}$ grows at least linearly. The rescaled response thus vanishes at both ends, uniformly for gaps near the fixed positive mean. The mean entry time divided by the same supply rate per unit gas stays bounded. Neither limiting peak can escape to an endpoint.

## 15. Solve the two limiting equations

### Step 31. Differentiate the product for the covariance magnitude

The logarithmic derivative of the product in §14 is the sum of the logarithmic derivatives of both integrals minus $1/t$. Multiply by $t$ to obtain the condition

$$
\boxed{
\begin{aligned}
&\frac{\displaystyle t^3 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}}
{\displaystyle\int_0^t u^2 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}\\
&\quad+
\frac{\displaystyle t^2 e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}}
{\displaystyle\int_0^t u\,e^{-(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du}=1 .
\end{aligned}}
\tag{41}
$$

### Step 32. Establish uniqueness in this limit

Write the entry time as a fraction $s=u/t$ of the elapsed time. Divide numerator and denominator of each term by its numerator. The first term becomes

$$
\frac{1}{\displaystyle\int_0^1 s^2
\exp\!\left[(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t(1-s)\right]\,ds}.
\tag{42}
$$

The second term in (41) has $s$ in place of $s^2$. Each denominator increases strictly with time. The first term decreases from 3 to 0 and the second from 2 to 0. Each timing equation crosses unity once. At the scatter peak the left side of (41) still exceeds unity.

### Step 33. Recover the physical times

Both equations depend only on $(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t$. Solving the two monotone equations numerically gives the leading estimates

$$
\boxed{
\begin{aligned}
t_{\mathrm{scatter}}&\simeq
\frac{3.38363}{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}},\\
t_{\mathrm{covariance}}&\simeq
\frac{4.18015}{\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}.
\end{aligned}}
\tag{43}
$$

The leading lag is $0.79652/(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$. The covariance minimum is about 24 per cent later. These estimates require (38) and the narrow range of stripping rates. Disc A violates the small-initial-metallicity condition, so we used the exact equations for its timings.

In the strict zero-supply or zero-spread cases, the two signals vanish. Equation (43) describes the times approached for weak but nonzero signals. The initial metal fraction remains positive when the logarithms are evaluated.


## 16. How the global extrema were checked

### Step 34. Isolate and classify each candidate

For each example on page 1 we located sign changes of (9) and (12) and refined their roots with Brent's method. We used the strongest candidate for each statistic and checked a bracket of half-width 0.01 Gyr around it. The derivative signs at the two ends are opposite in the required order.

To check curvature throughout the bracket, split it into 256 subintervals. Equation (5) bounds the supply per unit gas by its endpoint values. Both $e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)$ and its product with $Z_{\mathrm{gas}}(t)-Z_\Phi$ increase, by (2) and (19). Their endpoint bounds give lower and upper bounds on the metallicity by dividing opposite endpoints. Propagate the intervals through (4)–(7), (11) and (14). Variance curvature stayed negative and covariance curvature stayed positive in their respective brackets.

### Step 35. Exclude the rest of the finite time interval

For any interval $[a,b]$, (4) bounds the increase of the linear metal fraction from above. Hence throughout the interval,

$$
Z_{\mathrm{gas},i}(t)\ge
Z_{\mathrm{gas},i}(b)-\frac{y(1-R)}{\tau_{\mathrm{dep}}}(b-a).
\tag{44}
$$

In the log contrast (22), the numerator of the inner fraction is at most its value at $b$ by (20). Use (44) for its denominator. Concavity gives $\log_{10}(1+c x)\le c\log_{10}(1+x)$ for $x\ge0$ and $c\ge1$. Thus each positive log metallicity contrast is at most its value at $b$ multiplied by

$$
\left[1-\frac{y(1-R)(b-a)}
{\tau_{\mathrm{dep}}\min_i Z_{\mathrm{gas},i}(b)}\right]^{-1}
\quad\text{when the bracket is positive.}
\tag{45}
$$

Every log SFR separation is at most its value at $b$ by (18). The sums in (27) show that the same factor bounds both the scatter and the covariance magnitude relative to their values at $b$. Bisect intervals whenever the bracket is nonpositive or the bound does not exclude a competitor. This check also covers peaks missed by the initial search for sign changes.

### Step 36. Exclude the infinite tail

The mean entry time is at most $1/(\min_\varphi\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$ by (16), since truncating an exponential distribution and adding mass at zero both lower the mean. Equation (21) then bounds the metallicity from below and its range from above. Page 18 gives the bounds used. All checks use floating-point arithmetic.

## 17. Tail bounds and reproducibility

### Bounds after any sufficiently late time

For $t\ge T$ with $T>1/(\min_\varphi\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})$, equation (21) gives

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)&\ge Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[T-\frac{1}{\min_\varphi\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}}\right],\\
\max_\varphi Z_{\mathrm{gas}}(t)-\min_\varphi Z_{\mathrm{gas}}(t)
&\le Z_{\mathrm{gas}}(0)-Z_\Phi+
\frac{y(1-R)}{\tau_{\mathrm{dep}}(\min_\varphi\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})} .
\end{aligned}
\tag{46}
$$

Insert the two bounds in (22) to bound the log metallicity range. Equation (31) gives the log SFR range bound

$$
\log_{10}\frac{\max_\varphi\Sigma_{\mathrm{SFR}}(t)}
{\min_\varphi\Sigma_{\mathrm{SFR}}(t)}
\le\log_{10}\left[
1+\frac{\Sigma_\Phi(0)}
{\Sigma_{\mathrm{H_2}}(0)(\min_\varphi\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})}\right].
\tag{47}
$$

Each standard deviation is at most half the range, by bounding the mean squared deviation about the midpoint. Cauchy–Schwarz bounds the covariance magnitude by the product of the standard deviations. Increase $T$ until the relevant bound falls below the candidate extremum in magnitude. This computational tail test makes no claim of observable star formation at those late times.

### Numerical checks

The [verification script](assets/20261222_metallicity_peaks/verify_peaks.py) integrates the three original mass equations independently with SciPy DOP853. It compares 181 epochs over 0–9 Gyr in a 48-sector version of Disc A and in both three-sector examples. The largest absolute differences were $8.1\times10^{-15}$ dex in scatter and $7.3\times10^{-17}$ dex$^2$ in covariance. Doubling the reference angular sampling from 360 to 720 changed neither reported time at the precision shown.

The two-sector example on page 1 uses the Disc A inputs at the extreme rates $0.8$ and $2.0\,\mathrm{Gyr}^{-1}$. For the previously structured Disc B, at 4 kpc the scatter derivative was negative and covariance positive at every 0.01 Gyr sample from 0.01 to 10 Gyr. This finite check illustrates why we inspect the sign before assigning a negative minimum.

From the bathtub directory in the ICRAR environment, the first command runs all checks and the second also redraws both figures.

~~~sh
python assets/20261222_metallicity_peaks/verify_peaks.py
python assets/20261222_metallicity_peaks/verify_peaks.py \
  --figures assets/20261222_metallicity_peaks
~~~

For an observed sample, compare a common footprint with the footprint that retains detectable emission at each epoch. A changing mask changes the weights in (8) and (12). Comparing these times to MAUVE requires a model of the initial fields, stripping histories, emission-line selection and spatial resolution.


## 18. When does a finite minimum fail to exist?

### Step 37. Let a sector reach or cross equality of the removal rates

Keep the common inputs of §5 and a finite set of positive-weight sectors with at least two distinct stripping rates. Allow (15) to fail. Multiply (2) by the common molecular survival correction. At equality,

$$
\begin{aligned}
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
&=\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)t,\\
\langle u\rangle_{\mathrm{gas}}(t)
&=\frac{\Sigma_\Phi(0)t^2}
{2[\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)t]},\\
\lim_{t\to\infty}\frac{Z_{\mathrm{gas}}(t)}{t}
&=\frac{y(1-R)}{2\tau_{\mathrm{dep}}}.
\end{aligned}
\tag{48}
$$

The last line follows from (21). A sector with faster H I removal has twice this limiting slope. The log metallicity contrast between those two sectors tends to $\log_{10}2$, while the ratio of the SFR at equality to the SFR in the faster sector grows in proportion to $t$.

When $\gamma_{\mathrm{HI}}<\gamma_{\mathrm{H_2}}$, evaluate the exponential integrals in (2) and (16). The surviving supplied gas is weighted towards recent entry. Its mean residence time tends to the reciprocal of the difference of the two rates.

$$
\begin{aligned}
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
&=\Sigma_{\mathrm{H_2}}(0)+\Sigma_\Phi(0)
\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1}
{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}},\\
\lim_{t\to\infty}Z_{\mathrm{gas}}(t)
&=Z_\Phi+\frac{y(1-R)}
{\tau_{\mathrm{dep}}(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})} .
\end{aligned}
\tag{49}
$$

### Step 38. Apply the pair sum

Two distinct rates below equality give different finite metallicity limits and an ever-growing log SFR separation. A pair straddling equality has growing contrasts in both logarithms. Every such pair contributes with the same sign at late times. Pairs entirely above equality have vanishing contributions by §6. Consequently, for this finite, initially uniform ring,

$$
\boxed{
\begin{aligned}
&\min_i\gamma_{\mathrm{HI},i}\leq\gamma_{\mathrm{H_2}}
\quad\Longrightarrow\\
&\lim_{t\to\infty}\operatorname{Cov}_\varphi
(\log_{10}Z_{\mathrm{gas}},\log_{10}\Sigma_{\mathrm{SFR}})=-\infty .
\end{aligned}}
\tag{50}
$$

There is no finite global minimum over the infinite model history in this case. Both SFRs can be fading to zero while their ratio diverges. The scatter can approach a nonzero limit or grow without bound. Use the observable interval in §4. A single angle of zero weight in a continuous ring cannot be treated as a finite sector.
