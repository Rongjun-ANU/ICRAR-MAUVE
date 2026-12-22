# Gas-phase metallicity after H I stripping

**MAUVE  ·  Direction 1**  |  Analytical working note  |  22 December 2026

How does the metallicity of the surviving star-forming gas change when the atomic gas that feeds it is stripped? We solve for the metal mass in one region, starting from independent atomic and molecular gas columns and an independent initial metallicity.

**The key distinction is between the amount of gas and its composition.** At fixed molecular depletion time, the production of metals per unit molecular gas stays constant as star formation fades. The dilution rate depends on how much gas arrives per unit molecular gas and on its metallicity. A declining star formation rate (SFR) can therefore accompany a constant, falling or rising abundance.

## The initial state

Time starts when external accretion onto the atomic reservoir stops and the specified stripping rate takes effect. The three inputs at that instant are

$$
\Sigma_{\mathrm{HI}}(0)\geq 0,\qquad
\Sigma_{\mathrm{H_2}}(0)>0,\qquad
Z_{\mathrm{gas}}(0)\geq 0.
$$

We use the same gas mass convention for both phases. The metallicity is the **linear metal mass fraction** of the well-mixed star-forming gas. The initial metal mass surface density is therefore

$$
\Sigma_Z(0)=\Sigma_{\mathrm{H_2}}(0)Z_{\mathrm{gas}}(0).
$$

We place no balance condition on either initial derivative. The explicit solutions are equation (10) for unequal removal rates, equation (11) for equal rates and equation (13) for zero supply.

## Which parts come from each paper?

[Paper I, §4, equations (16)–(24)](https://arxiv.org/html/2605.31412v1#S4) supplies the local molecular gas and metal budgets. We follow its equation (18) and the [December note, §1.1](20261219%20MAUVE%20Bathtub%20Model.md). The fraction $R$ returns promptly, so each unit of stellar mass formed locks up $1-R$ and produces $y(1-R)$ of new metals. Here $y$ is the yield per unit **locked** mass. Paper I's Table 3 describes $y$ per unit mass formed. A yield already quoted per unit formed mass replaces the **whole product** $y(1-R)$ in the production term.

The [Paper II derivation of 20 October 2026, §§2–3, equations (1)–(15)](20261020%20The%20Origin%20of%20Fading%20Emission%20Lines%20and%20Increasing%20BPT%20Line%20Ratios%20along%20Infall%20Stages.md) specifies the time dependence. The atomic gas feeds the molecular gas in one direction. Ram pressure acts directly on H I alone. Star formation and feedback remove molecular gas. We keep the two timescales, stripping rate, return fraction, feedback loading, yield and supply abundance constant in time within this region.

The calculation follows one time history. An infall-stage label gives no elapsed time, and a temporal slope has a different meaning from Paper I's spatial correlation at fixed stellar surface density.

## 1. Solve for the gas that can form stars

### Step 1. Follow the atomic reservoir

The two sinks are conversion into molecular gas on the timescale $\tau_{\mathrm{conv}}>0$ and stripping at fractional rate $\gamma_{\mathrm{strip}}\geq 0$. Paper II defines the total atomic removal rate by

$$
\frac{d\Sigma_{\mathrm{HI}}(t)}{dt}
=-\frac{\Sigma_{\mathrm{HI}}(t)}{\tau_{\mathrm{conv}}}
-\gamma_{\mathrm{strip}}\Sigma_{\mathrm{HI}}(t),
\qquad
\gamma_{\mathrm{HI}}=\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}}.
$$

Multiplication by $e^{\gamma_{\mathrm{HI}}t}$ gives a product with zero derivative. Integrating fixes the constant from the initial atomic column. Only the converted gas enters the molecular phase.

$$
\begin{aligned}
\frac{d}{dt}\left[e^{\gamma_{\mathrm{HI}}t}\Sigma_{\mathrm{HI}}(t)\right]&=0,\\
\Sigma_{\mathrm{HI}}(t)&=\Sigma_{\mathrm{HI}}(0)e^{-\gamma_{\mathrm{HI}}t},\\
\Sigma_\Phi(t)&=\frac{\Sigma_{\mathrm{HI}}(t)}{\tau_{\mathrm{conv}}}
=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}e^{-\gamma_{\mathrm{HI}}t}.
\end{aligned}
\tag{1}
$$

Local supply continues as long as H I remains, even after external accretion stops.

### Step 2. Follow the molecular reservoir

The depletion time $\tau_{\mathrm{dep}}>0$ refers to the total mass of stars formed. The feedback loading $\eta\geq0$ multiplies that same rate. With $0\leq R<1$,

$$
\Sigma_{\mathrm{SFR}}(t)=\frac{\Sigma_{\mathrm{H_2}}(t)}{\tau_{\mathrm{dep}}},
\qquad
\Sigma_{\mathrm{out}}(t)=\eta\Sigma_{\mathrm{SFR}}(t),
\qquad
\gamma_{\mathrm{H_2}}=\frac{1-R+\eta}{\tau_{\mathrm{dep}}}.
$$

Insert these rates in Paper I's gas equation. The last line uses equation (1).

$$
\begin{aligned}
\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}
&=\Sigma_\Phi(t)-(1-R)\Sigma_{\mathrm{SFR}}(t)-\Sigma_{\mathrm{out}}(t)\\
&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}e^{-\gamma_{\mathrm{HI}}t}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t).
\end{aligned}
$$

Move the molecular loss to the left, multiply by $e^{\gamma_{\mathrm{H_2}}t}$ and use the product rule. Integrate from onset to $t$.

$$
\begin{aligned}
\frac{d}{dt}\left[e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)\right]
&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t},\\
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
&=\Sigma_{\mathrm{H_2}}(0)+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\int_0^t e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du.
\end{aligned}
\tag{2}
$$

The first contribution comes from gas present at onset. The second comes from gas supplied later. Their sum is positive at every finite time for a positive initial molecular column.

## 2. Follow the metals in the molecular gas

### Step 3. Account for production, supply and removal

Take the metal mass fraction of the supply to be $Z_\Phi$. Uniform atomic gas maintains this fraction if conversion and stripping carry away its instantaneous composition and there are no other atomic sources. We assume that newly produced metals mix promptly into the molecular reservoir. Gas locked into stars or removed by feedback carries its current abundance.

$$
\begin{aligned}
\frac{d\Sigma_Z(t)}{dt}
={}&y(1-R)\Sigma_{\mathrm{SFR}}(t)+Z_\Phi\Sigma_\Phi(t)\\
&-Z_{\mathrm{gas}}(t)
\left[(1-R)\Sigma_{\mathrm{SFR}}(t)+\Sigma_{\mathrm{out}}(t)\right].
\end{aligned}
\tag{3}
$$

The last line removes metals in proportion to the gas removed. Substitute the star formation law and $\Sigma_Z(t)=\Sigma_{\mathrm{H_2}}(t)Z_{\mathrm{gas}}(t)$.

$$
\frac{d\Sigma_Z(t)}{dt}
=\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t)
+Z_\Phi\Sigma_\Phi(t)-\gamma_{\mathrm{H_2}}\Sigma_Z(t).
\tag{4}
$$

### Step 4. Recover the instantaneous abundance equation

The product rule separates a change in metal mass fraction from a change in total gas.

$$
\Sigma_{\mathrm{H_2}}(t)\frac{dZ_{\mathrm{gas}}(t)}{dt}
=\frac{d\Sigma_Z(t)}{dt}
-Z_{\mathrm{gas}}(t)\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}.
$$

Insert both mass budgets. The two terms proportional to the molecular removal rate cancel.

$$
\begin{aligned}
\Sigma_{\mathrm{H_2}}(t)\frac{dZ_{\mathrm{gas}}(t)}{dt}
={}&\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t)
+Z_\Phi\Sigma_\Phi(t)-\gamma_{\mathrm{H_2}}\Sigma_Z(t)\\
&-Z_{\mathrm{gas}}(t)\Sigma_\Phi(t)+\gamma_{\mathrm{H_2}}\Sigma_Z(t).
\end{aligned}
$$

Divide by the molecular column to obtain Paper I's equation (20) in Paper II's variables.

$$
\boxed{
\frac{dZ_{\mathrm{gas}}(t)}{dt}
=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]
\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}.}
\tag{5}
$$

Feedback still changes the molecular column in the denominator. Stripping changes the supply in the numerator and the column it builds up. A metal-selective wind would also leave a direct term in equation (5).

We use the definition $\tau_\Phi(t)=\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_\Phi(t)}$ for positive supply. The inequality in Paper I's equation (21) would require $\Sigma_\Phi(t)\geq\Sigma_{\mathrm{SFR}}(t)$. Paper II allows the local supply to fall below this value.

## 3. Integrate the metal budget

### Step 5. Subtract the metal mass that would be present at the supply abundance

If all the current molecular gas had abundance $Z_\Phi$, it would contain $Z_\Phi\Sigma_{\mathrm{H_2}}(t)$ of metals per unit area. Because $Z_\Phi$ is constant, subtracting $Z_\Phi$ times the gas equation from equation (4) cancels the metals brought in by the supply.

$$
\begin{aligned}
\frac{d}{dt}\left[\Sigma_Z(t)-Z_\Phi\Sigma_{\mathrm{H_2}}(t)\right]
={}&\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(t)\\
&-\gamma_{\mathrm{H_2}}
\left[\Sigma_Z(t)-Z_\Phi\Sigma_{\mathrm{H_2}}(t)\right].
\end{aligned}
$$

This difference can be negative. Replace $\Sigma_Z$ by $\Sigma_{\mathrm{H_2}}Z_{\mathrm{gas}}$ and use the same integrating factor as in equation (2).

$$
\begin{aligned}
&\frac{d}{dt}\left\{
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]\right\}\\
&\hspace{2em}=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t).
\end{aligned}
\tag{6}
$$

Integrate from $0$ to $t$. The lower limit retains the initial abundance even when it differs from that of the supply.

$$
\begin{aligned}
&e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]\\
&\quad=\Sigma_{\mathrm{H_2}}(0)\left[Z_{\mathrm{gas}}(0)-Z_\Phi\right]
+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\int_0^t e^{\gamma_{\mathrm{H_2}}u}\Sigma_{\mathrm{H_2}}(u)\,du.
\end{aligned}
\tag{7}
$$

### Step 6. Insert the molecular history

Evaluate equation (2) at time $u$ and integrate over $u$. A supply parcel enters at time $v$ and can contribute to metal production at every later time $u$ up to $t$.

$$
\begin{aligned}
&\int_0^t e^{\gamma_{\mathrm{H_2}}u}\Sigma_{\mathrm{H_2}}(u)\,du\\
&\quad=\int_0^t\left[\Sigma_{\mathrm{H_2}}(0)
+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\int_0^u e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})v}\,dv\right]du\\
&\quad=\Sigma_{\mathrm{H_2}}(0)t
+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\int_0^t(t-v)e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})v}\,dv .
\end{aligned}
\tag{8}
$$

The last step reverses the order over $0\leq v\leq u\leq t$. At fixed entry time $v$, integrating $1$ from $v$ to $t$ gives $t-v$. This is why the surviving initial gas gets a factor $t$ while later arrivals have shorter enrichment times. All contributions mix into one reservoir.

## 4. The explicit metallicity as a function of time

### Step 7. Evaluate both integrals for unequal removal rates

For $\gamma_{\mathrm{H_2}}\ne\gamma_{\mathrm{HI}}$ the elementary integral in equation (2) is

$$
\int_0^t e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}\,du
=\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1}
{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}.
$$

For the second integral, use the first two lines of equation (8). Integrate the exponential and the constant separately.

$$
\begin{aligned}
&\int_0^t\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})u}-1}
{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}\,du\\
&\quad=\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1}
{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})^2}
-\frac{t}{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}\\
&\quad=\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1
-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}
{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})^2}.
\end{aligned}
$$

These integrals have units of time and time squared. Multiplying equation (2) by $e^{-\gamma_{\mathrm{H_2}}t}$ recovers the molecular history in Paper II's equation (13).

$$
\Sigma_{\mathrm{H_2}}(t)=
\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}
+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\frac{e^{-\gamma_{\mathrm{HI}}t}-e^{-\gamma_{\mathrm{H_2}}t}}
{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}.
\tag{9}
$$

### Step 8. Divide the integrated metal column by the gas column

Divide equation (7) by equation (2), substitute the two integrals and add back $Z_\Phi$. All quantities on the right are specified at onset or held constant.

$$
\boxed{
\begin{aligned}
&Z_{\mathrm{gas}}(t)= Z_\Phi\\
&\quad+
\frac{
\begin{aligned}
&\displaystyle \Sigma_{\mathrm{H_2}}(0)\left[Z_{\mathrm{gas}}(0)-Z_\Phi\right]
+\frac{y(1-R)}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(0)t\\[4pt]
&\displaystyle {}+
\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1
-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}
{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})^2}
\end{aligned}
}{
\displaystyle \Sigma_{\mathrm{H_2}}(0)
+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
\frac{e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}-1}
{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}
}.
\end{aligned}}
\tag{10}
$$

The rates are Paper II's physical removal rates. Written directly in terms of the inputs, every occurrence of their difference means

$$
\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}
=\frac{1-R+\eta}{\tau_{\mathrm{dep}}}
-\frac{1}{\tau_{\mathrm{conv}}}-\gamma_{\mathrm{strip}}.
$$

The numerator contains the initial excess metal mass, subsequent production associated with the initial gas, and production associated with later supply. The same factor $e^{-\gamma_{\mathrm{H_2}}t}$ has cancelled from both columns.

## 5. Equal removal rates and other limits

### Step 9. Let the two removal rates be equal

When $\gamma_{\mathrm{H_2}}=\gamma_{\mathrm{HI}}$, the exponentials inside equations (2) and (8) are unity. Evaluate the integrals before dividing.

$$
\int_0^t 1\,du=t,\qquad
\int_0^t(t-v)\,dv=\left[tv-\frac{v^2}{2}\right]_0^t=\frac{t^2}{2}.
$$

It follows that

$$
\Sigma_{\mathrm{H_2}}(t)=
e^{-\gamma_{\mathrm{H_2}}t}
\left[\Sigma_{\mathrm{H_2}}(0)+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}t\right],
$$

$$
\boxed{
\begin{aligned}
&Z_{\mathrm{gas}}(t)= Z_\Phi\\
&\quad+
\frac{\displaystyle
\Sigma_{\mathrm{H_2}}(0)\left[Z_{\mathrm{gas}}(0)-Z_\Phi\right]
+\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[\Sigma_{\mathrm{H_2}}(0)t+
\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}\frac{t^2}{2}\right]}
{\displaystyle \Sigma_{\mathrm{H_2}}(0)+\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}t}.
\end{aligned}}
\tag{11}
$$

The decline in the supply exactly offsets the survival advantage of later arrivals. Equal intervals of entry time contribute equal amounts of surviving supplied gas. Its mean time available for enrichment is $\frac{t}{2}$. The gas present at onset has had the full time $t$.

### Step 10. Check the initial values and the boundaries

**At onset.** Both integrals vanish, so equations (10) and (11) recover $Z_{\mathrm{gas}}(0)$. The independent initial slopes are

$$
\begin{aligned}
\left.\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}\right|_{t=0}
&=\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}
-\frac{1-R+\eta}{\tau_{\mathrm{dep}}}\Sigma_{\mathrm{H_2}}(0),\\
\left.\frac{dZ_{\mathrm{gas}}(t)}{dt}\right|_{t=0}
&=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
-\left[Z_{\mathrm{gas}}(0)-Z_\Phi\right]
\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)}.
\end{aligned}
\tag{12}
$$

**No molecular supply.** If $\Sigma_\Phi(t)=0$ throughout, the terms containing $\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}}$ disappear. There is no dilution, even when feedback removes gas.

$$
\Sigma_{\mathrm{H_2}}(t)=\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t},
\qquad
Z_{\mathrm{gas}}(t)=Z_{\mathrm{gas}}(0)+\frac{y(1-R)}{\tau_{\mathrm{dep}}}t.
\tag{13}
$$

**No initial molecular gas.** Set the initial metal column to zero. For positive supply, equations (2) and (7) give a well-defined abundance at $t>0$. The supplied column starts as $\Sigma_\Phi(0)t$ and its enrichment integral as $\frac{\Sigma_\Phi(0)t^2}{2}$. Thus $Z_{\mathrm{gas}}(t)$ approaches $Z_\Phi$ from the right with slope $\frac{y(1-R)}{2\tau_{\mathrm{dep}}}$. An empty reservoir has no defined abundance.

## 6. How long does the initial abundance matter?

### The surviving fraction of the initial gas

Compare two regions that differ only in $Z_{\mathrm{gas}}(0)$. The molecular histories are identical. Differentiating equation (7) with respect to the initial abundance gives

$$
\boxed{
\frac{\partial Z_{\mathrm{gas}}(t)}{\partial Z_{\mathrm{gas}}(0)}
=\frac{\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}
{\Sigma_{\mathrm{H_2}}(t)}.}
\tag{14}
$$

This is the fraction of **today's** molecular column that survived from onset. The difference between the two abundances at time $t$ equals this fraction times the initial difference. Equivalently, equation (2) gives

$$
\begin{aligned}
\frac{d}{dt}\ln\left[
\frac{\Sigma_{\mathrm{H_2}}(0)e^{-\gamma_{\mathrm{H_2}}t}}{\Sigma_{\mathrm{H_2}}(t)}
\right]
&=-\gamma_{\mathrm{H_2}}-
\frac{1}{\Sigma_{\mathrm{H_2}}(t)}\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}\\
&=-\frac{\Sigma_\Phi(t)}{\Sigma_{\mathrm{H_2}}(t)}.
\end{aligned}
$$

Integrating fixes the surviving fraction in terms of the full history of replenishment,

$$
\frac{\partial Z_{\mathrm{gas}}(t)}{\partial Z_{\mathrm{gas}}(0)}
=\exp\left[-\int_0^t\frac{\Sigma_\Phi(u)}{\Sigma_{\mathrm{H_2}}(u)}\,du\right].
$$

Well-mixed removal acting alone preserves the initial abundance difference.

### Three late-time behaviours for positive initial supply

**Atomic gas is removed more slowly, $\gamma_{\mathrm{HI}}<\gamma_{\mathrm{H_2}}$.** In equation (10) the growing exponential dominates the constant and linear terms. Dividing the numerator and denominator by that exponential gives

$$
\lim_{t\to\infty}Z_{\mathrm{gas}}(t)
=Z_\Phi+\frac{y(1-R)}
{\tau_{\mathrm{dep}}(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})}.
\tag{15}
$$

The fraction in equation (14) tends to zero exponentially.

**Equal removal rates.** In equation (11) the leading terms are quadratic and linear in $t$. The fraction in equation (14) tends to zero as $\frac{1}{t}$ and the abundance slope tends to $\frac{y(1-R)}{2\tau_{\mathrm{dep}}}$.

**Atomic gas is removed faster, $\gamma_{\mathrm{HI}}>\gamma_{\mathrm{H_2}}$.** The exponential inside equation (2) now decays. The integral converges, leaving a finite dependence on the initial abundance.

$$
\lim_{t\to\infty}\frac{\partial Z_{\mathrm{gas}}(t)}{\partial Z_{\mathrm{gas}}(0)}
=\frac{\displaystyle\Sigma_{\mathrm{H_2}}(0)}
{\displaystyle\Sigma_{\mathrm{H_2}}(0)
+\frac{\Sigma_{\mathrm{HI}}(0)}
{\tau_{\mathrm{conv}}(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})}}>0.
\tag{16}
$$

The abundance slope tends to $\frac{y(1-R)}{\tau_{\mathrm{dep}}}$. In all three cases the molecular column tends to zero. These limits describe the equations. A growing mass fraction must cease to be physical before it exceeds unity, and detectable star formation can disappear much earlier.

## 7. Can star formation fade at constant metallicity?

### How the replenishment time moves

For positive supply, differentiate the replenishment time using both gas budgets.

$$
\begin{aligned}
\frac{d\tau_\Phi(t)}{dt}
&=\frac{1}{\Sigma_\Phi(t)}\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}
-\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_\Phi(t)^2}\frac{d\Sigma_\Phi(t)}{dt}\\
&=1-\gamma_{\mathrm{H_2}}\tau_\Phi(t)+\gamma_{\mathrm{HI}}\tau_\Phi(t).
\end{aligned}
\tag{17}
$$

With positive yield and fixed $Z_\Phi$, equation (5) can vanish throughout a time interval only if $\tau_\Phi(t)$ stays constant. Equation (17) then requires $\gamma_{\mathrm{H_2}}>\gamma_{\mathrm{HI}}$ and

$$
\frac{\Sigma_{\mathrm{HI}}(0)}{\tau_{\mathrm{conv}}\Sigma_{\mathrm{H_2}}(0)}
=\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}.
\tag{18}
$$

Equation (18) also suffices. The supply replaces only part of the molecular losses.

$$
\frac{d\Sigma_{\mathrm{H_2}}(t)}{dt}
=\left[\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}}\right]\Sigma_{\mathrm{H_2}}(t)
=-\gamma_{\mathrm{HI}}\Sigma_{\mathrm{H_2}}(t).
$$

Both columns then decline together even though $\gamma_{\mathrm{H_2}}>\gamma_{\mathrm{HI}}$.

$$
\frac{\Sigma_{\mathrm{SFR}}(t)}{\Sigma_{\mathrm{SFR}}(0)}
=\frac{\Sigma_{\mathrm{H_2}}(t)}{\Sigma_{\mathrm{H_2}}(0)}
=\frac{\Sigma_{\mathrm{HI}}(t)}{\Sigma_{\mathrm{HI}}(0)}
=e^{-\gamma_{\mathrm{HI}}t}.
\tag{19}
$$

### Allow any initial abundance on this gas history

The constant supply per unit molecular gas simplifies equation (5).

$$
\frac{dZ_{\mathrm{gas}}(t)}{dt}
+(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})[Z_{\mathrm{gas}}(t)-Z_\Phi]
=\frac{y(1-R)}{\tau_{\mathrm{dep}}}.
$$

Multiply by $e^{(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}$, integrate from $0$ to $t$ and divide by the same exponential.

$$
\begin{aligned}
Z_{\mathrm{gas}}(t)={}& Z_\Phi+
\frac{y(1-R)}{\tau_{\mathrm{dep}}(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})}\\
&+\left[
Z_{\mathrm{gas}}(0)-Z_\Phi-
\frac{y(1-R)}{\tau_{\mathrm{dep}}(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})}
\right]e^{-(\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}})t}.
\end{aligned}
\tag{20}
$$

The bracket can have either sign. It vanishes precisely when

$$
\boxed{Z_{\mathrm{gas}}(0)=Z_\Phi+
\frac{y(1-R)}{1-R+\eta-\tau_{\mathrm{dep}}\left(\frac{1}{\tau_{\mathrm{conv}}}+\gamma_{\mathrm{strip}}\right)}.}
\tag{21}
$$

Equations (18) and (21) give **constant metallicity during exponential fading**. For any other initial abundance the total change is bounded by its initial distance from the value in equation (21).

## 8. Can metallicity turn around more than once?

### Follow the abundance at which production balances dilution

For positive supply, Paper I's instantaneous target and equation (5) give

$$
Z^\dagger(t)=Z_\Phi+\frac{y(1-R)}{\tau_{\mathrm{dep}}}\tau_\Phi(t),
\qquad
\frac{dZ_{\mathrm{gas}}(t)}{dt}
=\frac{Z^\dagger(t)-Z_{\mathrm{gas}}(t)}{\tau_\Phi(t)}.
\tag{22}
$$

The target is the value at which the instantaneous abundance derivative would vanish. To see how it moves, differentiate equation (17) once more and integrate the resulting first-order equation for the derivative.

$$
\begin{aligned}
\frac{d^2\tau_\Phi(t)}{dt^2}
&=(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})\frac{d\tau_\Phi(t)}{dt},\\
\frac{d\tau_\Phi(t)}{dt}
&=\left[1+(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})\tau_\Phi(0)\right]
e^{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}.
\end{aligned}
\tag{23}
$$

The bracket fixes the direction of motion for all time. At an abundance extremum, differentiating equation (22) gives

$$
\left.\frac{d^2Z_{\mathrm{gas}}(t)}{dt^2}\right|_{t=t_{\mathrm{extremum}}}
=\frac{y(1-R)}{\tau_{\mathrm{dep}}\tau_\Phi(t_{\mathrm{extremum}})}
\left.\frac{d\tau_\Phi(t)}{dt}\right|_{t=t_{\mathrm{extremum}}}.
\tag{24}
$$

A rising target allows only minima and a falling target only maxima. To establish whether a crossing occurs, we also need the initial abundance.

### Derive the crossing condition

Multiply the gap $Z_{\mathrm{gas}}(t)-Z^\dagger(t)$ by $e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)$. Its prefactor has derivative $e^{\gamma_{\mathrm{H_2}}t}\Sigma_\Phi(t)$ by equation (2). Applying the product rule, the term containing the gap cancels against the term containing the derivative of $Z_{\mathrm{gas}}$ in equation (22).

$$
\begin{aligned}
&\frac{d}{dt}\left\{e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
\left[Z_{\mathrm{gas}}(t)-Z^\dagger(t)\right]\right\}\\
&\quad=e^{\gamma_{\mathrm{H_2}}t}\Sigma_\Phi(t)\left[Z_{\mathrm{gas}}(t)-Z^\dagger(t)\right]\\
&\qquad+e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
\left[\frac{Z^\dagger(t)-Z_{\mathrm{gas}}(t)}{\tau_\Phi(t)}
-\frac{dZ^\dagger(t)}{dt}\right]\\
&\quad=-e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)
\frac{y(1-R)}{\tau_{\mathrm{dep}}}\frac{d\tau_\Phi(t)}{dt}.
\end{aligned}
\tag{25}
$$

Using $\Sigma_{\mathrm{H_2}}(t)=\Sigma_\Phi(0)e^{-\gamma_{\mathrm{HI}}t}\tau_\Phi(t)$ and equation (23), the two exponentials on the right cancel. We can now integrate exactly.

## 9. Timing the abundance minimum and the SFR peak

### Count the extrema for arbitrary initial conditions

Divide equation (25) by $\Sigma_\Phi(0)$ and integrate. At onset the prefactor on the left becomes $\tau_\Phi(0)$.

$$
\begin{aligned}
&\frac{e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)}{\Sigma_\Phi(0)}
\left[Z_{\mathrm{gas}}(t)-Z^\dagger(t)\right]\\
&\quad=\tau_\Phi(0)\left[Z_{\mathrm{gas}}(0)-Z^\dagger(0)\right]\\
&\qquad-\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[1+(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})\tau_\Phi(0)\right]\int_0^t\tau_\Phi(u)\,du.
\end{aligned}
\tag{26}
$$

For unequal rates, integrating equation (17) gives the last integral directly.

$$
\int_0^t\tau_\Phi(u)\,du
=\frac{t-\tau_\Phi(t)+\tau_\Phi(0)}{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}.
$$

The left prefactor in equation (26) is positive. The integral grows without bound in the model. An increasing replenishment time stays above its positive initial value, and a decreasing one approaches $\frac{1}{\gamma_{\mathrm{H_2}}-\gamma_{\mathrm{HI}}}>0$. Thus for positive yield a nonconstant abundance has **at most one interior extremum**.

**Rising target.** If the coefficient in square brackets multiplying the integral is positive and $Z_{\mathrm{gas}}(0)>Z^\dagger(0)$, the right side crosses zero once from above. Dilution gives way to enrichment at a single minimum. For $Z_{\mathrm{gas}}(0)\leq Z^\dagger(0)$ the abundance increases for $t>0$.

**Falling target.** If the same bracket is negative and $Z_{\mathrm{gas}}(0)<Z^\dagger(0)$, the right side crosses zero once from below. Enrichment gives way to dilution at a single maximum. For $Z_{\mathrm{gas}}(0)\geq Z^\dagger(0)$ the abundance decreases for $t>0$.

**Fixed target.** A zero bracket gives equation (20). A nonconstant solution approaches the target monotonically. An initially stationary abundance on a moving target starts curving in the direction given by equation (24).

### Compare with the SFR

For constant depletion time the molecular budget implies

$$
\frac{1}{\Sigma_{\mathrm{SFR}}(t)}
\frac{d\Sigma_{\mathrm{SFR}}(t)}{dt}
=\frac{1}{\tau_\Phi(t)}-\gamma_{\mathrm{H_2}}.
\tag{27}
$$

A positive-time SFR peak requires $\tau_\Phi(0)<\frac{1}{\gamma_{\mathrm{H_2}}}$. Then equation (23) is positive, and $\tau_\Phi$ passes through $\frac{1}{\gamma_{\mathrm{H_2}}}$ once. At the peak, equation (22) gives

$$
Z^\dagger(t_{\mathrm{peak}})=Z_\Phi+\frac{y(1-R)}{1-R+\eta}.
\tag{28}
$$

If a minimum exists, it comes **before** the peak when $Z_{\mathrm{gas}}(t_{\mathrm{peak}})$ is below the target in equation (28), **at** the peak when equal, and **after** the peak when above. If the SFR starts flat or falling it declines for all $t>0$. The abundance can still turn. In particular, a falling target requires a declining SFR.

## 10. An explicit example with both orderings

### Solve for both times when the removal rates are equal

Set $\gamma_{\mathrm{HI}}=\gamma_{\mathrm{H_2}}$ in equation (17). Then $\tau_\Phi(t)=\tau_\Phi(0)+t$. For an initially rising SFR, equation (27) gives

$$
t_{\mathrm{peak}}=\frac{1}{\gamma_{\mathrm{H_2}}}-\tau_\Phi(0).
$$

For $Z_{\mathrm{gas}}(0)>Z^\dagger(0)$ the minimum occurs when equation (26) is zero. Integrating $\tau_\Phi(0)+t$ gives

$$
\tau_\Phi(0)\left[Z_{\mathrm{gas}}(0)-Z_\Phi-
\frac{y(1-R)}{\tau_{\mathrm{dep}}}\tau_\Phi(0)\right]
=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
\left[\tau_\Phi(0)t_{\mathrm{minimum}}+\frac{t_{\mathrm{minimum}}^2}{2}\right].
$$

Multiply by $\frac{2\tau_{\mathrm{dep}}}{y(1-R)}$, complete the square and take the positive root.

$$
t_{\mathrm{minimum}}=
\sqrt{\frac{2\tau_\Phi(0)\tau_{\mathrm{dep}}[Z_{\mathrm{gas}}(0)-Z_\Phi]}{y(1-R)}
-\tau_\Phi(0)^2}-\tau_\Phi(0).
\tag{29}
$$

![SFR and gas-phase metal mass fraction for two gas histories and three initial abundances per history.](assets/20261222_direction1/trajectories.png)

**Figure 1.** In each column only the initial abundance varies. Both examples use $R=0.4$, $\eta=0.9$, $y=0.005$, $Z_\Phi=0.002$, $\tau_{\mathrm{dep}}=1.5$ Gyr and $\tau_{\mathrm{conv}}=4$ Gyr. The initial atomic-to-molecular ratios are 2 (A) and 8 (B). The corresponding stripping rates are 0.25 and 0.75 $\mathrm{Gyr}^{-1}$. These illustrative histories extend the local law beyond Paper I's short fluctuation timescale.

In A, equation (20) gives a common target of 0.006. In B, initial abundances of 0.0035, 0.0045 and 0.0065 give minima at 0.207, 0.500 and 0.914 Gyr. **The SFR peaks at 0.500 Gyr in all three cases.**

## 11. Isolate the effect of stripping

### Compare with starvation alone at the same time

Take two regions with the same initial conditions, conversion, depletion, feedback, yield and supply composition. External accretion stops in both. The stripped region has $\gamma_{\mathrm{strip}}>0$, and the starved reference has $\gamma_{\mathrm{strip}}=0$. Let the common initial supply be positive. Equation (1) gives

$$
\Sigma_{\Phi,\mathrm{stripped}}(t)
=\Sigma_{\Phi,\mathrm{starved}}(t)e^{-\gamma_{\mathrm{strip}}t}.
$$

The two regions have the same **initial slopes** in equation (12), even if neither slope vanishes. Stripping first changes the derivative of the supply. Differentiating the molecular budget once more gives

$$
\begin{aligned}
&\left.\frac{d}{dt}
\left[\Sigma_{\Phi,\mathrm{stripped}}(t)-\Sigma_{\Phi,\mathrm{starved}}(t)\right]\right|_{t=0}
=-\gamma_{\mathrm{strip}}\Sigma_\Phi(0),\\
&\left.\frac{d^2}{dt^2}
\left[\Sigma_{\mathrm{H_2,stripped}}(t)-\Sigma_{\mathrm{H_2,starved}}(t)\right]\right|_{t=0}
=-\gamma_{\mathrm{strip}}\Sigma_\Phi(0).
\end{aligned}
$$

In the derivative of the supply per unit molecular gas, the molecular derivatives initially cancel between the two regions. Differentiating equation (5) therefore gives

$$
\begin{aligned}
&\left.\frac{d^2}{dt^2}
\left[Z_{\mathrm{gas,stripped}}(t)-Z_{\mathrm{gas,starved}}(t)\right]\right|_{t=0}\\
&\qquad=\left[Z_{\mathrm{gas}}(0)-Z_\Phi\right]
\gamma_{\mathrm{strip}}\frac{\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)} .
\end{aligned}
$$

### The early difference in dex

For positive initial abundance, the common first derivatives cancel in the logarithmic ratios too. Taylor expansion gives

$$
\begin{aligned}
\log_{10}\frac{\Sigma_{\mathrm{SFR,stripped}}(t)}{\Sigma_{\mathrm{SFR,starved}}(t)}
&=-\frac{\gamma_{\mathrm{strip}}\Sigma_\Phi(0)}
{2\ln(10)\,\Sigma_{\mathrm{H_2}}(0)}t^2+O(t^3),\\
\log_{10}\frac{Z_{\mathrm{gas,stripped}}(t)}{Z_{\mathrm{gas,starved}}(t)}
&=-\left[1-\frac{Z_\Phi}{Z_{\mathrm{gas}}(0)}\right]
\log_{10}\frac{\Sigma_{\mathrm{SFR,stripped}}(t)}{\Sigma_{\mathrm{SFR,starved}}(t)}
+O(t^3).
\end{aligned}
\tag{30}
$$

The early relation in the December note therefore holds for any initial gas and chemical imbalance. If the supply carries 70 per cent of the initial metal mass fraction, the abundance offset is initially 30 per cent of the magnitude of the SFR offset, with the opposite sign. If the supply is richer than the initial molecular gas, stripping initially lowers both quantities relative to starvation.

**Equal initial compositions.** When $Z_{\mathrm{gas}}(0)=Z_\Phi$, the quadratic abundance term vanishes. The initial abundance slope is $\frac{y(1-R)}{\tau_{\mathrm{dep}}}$. Differentiating the dilution product twice gives two equal cross terms, so the linear abundance difference starts at order $t^3$.

$$
Z_{\mathrm{gas,stripped}}(t)-Z_{\mathrm{gas,starved}}(t)
=\frac{y(1-R)}{3\tau_{\mathrm{dep}}}
\frac{\gamma_{\mathrm{strip}}\Sigma_\Phi(0)}{\Sigma_{\mathrm{H_2}}(0)}t^3+O(t^4).
\tag{31}
$$

## 12. Bound the chemical response at any time

### Why the stripped region can have a higher metal mass fraction

Take $y>0$, positive initial gas columns and $Z_{\mathrm{gas}}(0)\geq Z_\Phi\geq0$. The stripped region receives less gas at every $t>0$. The positive supply integral in equation (2) gives a smaller molecular column and SFR. To compare dilution, divide the gas history by the current supply. With $u$ the time since each contribution entered,

$$
\tau_\Phi(t)=
\tau_\Phi(0)e^{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})t}
+\int_0^t e^{(\gamma_{\mathrm{HI}}-\gamma_{\mathrm{H_2}})u}\,du .
\tag{32}
$$

Increasing $\gamma_{\mathrm{HI}}$ increases both terms. At a given $t>0$ the stripped region therefore has less supply per unit molecular gas. Subtract equation (5) for the two regions and move the term proportional to their abundance difference to the left.

$$
\begin{aligned}
&\frac{d}{dt}\left[Z_{\mathrm{gas,stripped}}(t)-Z_{\mathrm{gas,starved}}(t)\right]
+\frac{Z_{\mathrm{gas,stripped}}(t)-Z_{\mathrm{gas,starved}}(t)}
{\tau_{\Phi,\mathrm{stripped}}(t)}\\
&\qquad=\left[Z_{\mathrm{gas,starved}}(t)-Z_\Phi\right]
\left[\frac{1}{\tau_{\Phi,\mathrm{starved}}(t)}
-\frac{1}{\tau_{\Phi,\mathrm{stripped}}(t)}\right]>0.
\end{aligned}
$$

Equation (7) makes the first bracket positive at every $t>0$, including when the two compositions start equal. The difference starts at zero. Multiplication by the positive integrating factor from equation (6) proves that it is positive at all subsequent times.

### Why the metal column still falls below the reference

Equation (7) has the same initial term for both regions. The production integral is smaller in the stripped region because it has less molecular gas throughout. Hence

$$
\begin{aligned}
&\Sigma_{\mathrm{H_2,stripped}}(t)
\left[Z_{\mathrm{gas,stripped}}(t)-Z_\Phi\right]\\
&\qquad<\Sigma_{\mathrm{H_2,starved}}(t)
\left[Z_{\mathrm{gas,starved}}(t)-Z_\Phi\right].
\end{aligned}
$$

Adding $Z_\Phi$ times each molecular column preserves the inequality for the total metal columns. Dividing the excess-metal inequality by the stripped molecular column gives the stronger bound

$$
\boxed{
\begin{aligned}
0&< Z_{\mathrm{gas,stripped}}(t)-Z_{\mathrm{gas,starved}}(t)\\
&<\left[Z_{\mathrm{gas,starved}}(t)-Z_\Phi\right]
\left[\frac{\Sigma_{\mathrm{SFR,starved}}(t)}
{\Sigma_{\mathrm{SFR,stripped}}(t)}-1\right].
\end{aligned}}
\tag{33}
$$

Equivalently, the excess metal mass fraction above the supply satisfies

$$
0<\log_{10}\frac{Z_{\mathrm{gas,stripped}}(t)-Z_\Phi}
{Z_{\mathrm{gas,starved}}(t)-Z_\Phi}
<\log_{10}\frac{\Sigma_{\mathrm{SFR,starved}}(t)}
{\Sigma_{\mathrm{SFR,stripped}}(t)}.
$$

The abundance contrast with the supply sets the scale of the upper bound in equation (33). A small contrast can limit the abundance response even when the SFRs have separated. The comparison orders the two regions at one time. Their individual abundances can both be declining.

## 13. Checks and interpretation

### An analytical check for every rate ordering

The two integrated equations provide a direct substitution test. Differentiate the left side of equation (7) as a product. Equation (2) supplies the derivative of its first factor.

$$
\begin{aligned}
&e^{\gamma_{\mathrm{H_2}}t}\Sigma_\Phi(t)\left[Z_{\mathrm{gas}}(t)-Z_\Phi\right]
+e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)\frac{dZ_{\mathrm{gas}}(t)}{dt}\\
&\qquad=\frac{y(1-R)}{\tau_{\mathrm{dep}}}
e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t).
\end{aligned}
$$

Division by $e^{\gamma_{\mathrm{H_2}}t}\Sigma_{\mathrm{H_2}}(t)$ recovers equation (5). Together with the initial values, this verifies the solution wherever the molecular column is positive. Neither side requires a nonzero rate difference.

### Numerical check against the original three mass budgets

The [verification script](assets/20261222_direction1/verify_and_plot.py) integrates the atomic gas, molecular gas and metal mass surface densities with SciPy's DOP853 solver. It computes the numerical abundance by dividing the integrated metal and molecular columns. The code evaluates equations (10) and (11) with a series near equal rates to avoid subtracting nearly equal numbers.

The check covers 13 specified histories and 100 random histories with a fixed seed. It includes both rate orderings, equal and nearly equal rates, vanishing supply, zero yield, initially empty gas, and supply richer than the initial molecular gas. Over 121 times per history from 0 to 3 Gyr, 13,551 abundance values are defined. The maximum absolute difference in linear metal mass fraction was $9.99\times10^{-15}$. The script also checks the times of the minima in Figure 1, the initial-abundance dependence, the crossing identity and 27 matched stripping comparisons.

Run the following from the bathtub directory with the ICRAR environment active. The second command also regenerates Figure 1.

~~~sh
python assets/20261222_direction1/verify_and_plot.py
python assets/20261222_direction1/verify_and_plot.py \
  --plot assets/20261222_direction1/trajectories.png
~~~

### What can be compared with a measured abundance?

The budget follows the metal mass fraction of the star-forming gas. The predicted metallicity difference between two regions in dex follows directly from their surface densities.

$$
\log_{10}\frac{Z_{\mathrm{gas,first}}(t)}{Z_{\mathrm{gas,second}}(t)}
=\log_{10}\frac{\Sigma_{Z,\mathrm{first}}(t)}{\Sigma_{Z,\mathrm{second}}(t)}
-\log_{10}\frac{\Sigma_{\mathrm{H_2,first}}(t)}{\Sigma_{\mathrm{H_2,second}}(t)}.
$$

Comparing this prediction with nebular metallicity offsets requires the line-emitting gas to trace the same reservoir and the chosen calibration to trace its relative enrichment. A fixed proportionality cancels from the logarithmic difference. Variations in the abundance pattern, ionising spectrum or mixture of emitting components can break this correspondence. The examples illustrate the equations without fitting MAUVE data.
