# D3A · Input freeze · 29 December 2026

The December question and the assignment disclose the Paper I comparison range. I have read the project derivations and the paper's budget. This is a prospective lock of the numerical calculation before evaluating sign agreement, with prior awareness of the benchmark. No MAUVE inversion, abundance, SFR scatter or integrated relation sets a parameter. Withhold the sign sequence, diagnostic dependence and density of the Paper I rank zero from fitting. The integrated benchmark is outside this test.

## Fixed physical experiment

Use $x=\log_{10}(\Sigma_\star/M_\odot\,{\rm kpc}^{-2})$ from 7 to 9 inclusive. Flag extrapolation outside the range sampled by each input. Work in Myr and $M_\odot\,{\rm pc}^{-2}$ with a helium factor 1.36 on both gas phases. At each density use one homogeneous stationary reference and small stationary Gaussian perturbations. Keep Jeans-scale and cloud-scale proxies distinct from actual flux measurements.

* [Leroy et al. 2008, §5.2, Table 5, Eqs. 33–35 and §6](https://arxiv.org/pdf/0810.2556#page=23) give the 800 pc spiral scales. Choose $r=\Sigma_{\rm H_2}/\Sigma_{\rm HI}=10^{x-6}/81$, constant $\Sigma_{\rm HI}=14/2=7$ and $\tau_{\rm dep}=1000/0.525$. Set the supply correlation time $T_\Phi=42 r^{-1/1.6}$ from their pressure law at fixed velocity dispersion, normalized to the transition free-fall time. Test $180 r^{-1/2}$ (orbital clock) separately. Neither identification with temporal coherence is measured. Test scales 81 ± 25, 14 ± 6, 0.525 ± 0.250, 42 ± 12 and 180 ± 40 independently.
* [Zaragoza-Cardiel et al. 2020, Eqs. 5–6](https://academic.oup.com/mnras/article/499/1/1172/5910517) give $\log_{10}(1+\eta)=3.2-0.32 x$ and $R=0.27$ in a 500 pc gas model. Test slope ±0.03 and intercept ±0.3 separately. Their covariance is unavailable. Impose $\eta\ge 0$ by rejecting extrapolations with negative loading. Use as molecular loading only conditionally.
* Compare two closures with external atomic gas of fixed abundance. For one-way transfer use $\tau=\tau_{\rm dep}/(1-R+\eta)$, $\tau_{\rm conv}=\tau/r$. For gross transfer take [Bialy et al. 2025, §2.2.2 Eqs. 10–12](https://arxiv.org/html/2408.06416v2#S2.SS2.SSS2), $\tau_{\rm conv}^{-1}=2(2\times10^{-16}\,{\rm s}^{-1})N_{21}^{1.3}$ with $N_{21}$ total neutral H nuclei per $10^{21}\,{\rm cm}^{-2}$. Set $\tau=r\tau_{\rm conv}$. This extrapolates a cloud law to the mean disc column. Vary its rate by factors 0.5 and 2 as stress tests. In both cases $c=(1-R+\eta)\tau/\tau_{\rm dep}$, and well-mixed removal independent of SFR is $(1-c)\Sigma_{\rm H_2}/\tau$. Require $0<c\le1$. Treat this sink as export to an open medium. No evolution of a closed donor.
* [Kim et al. 2022, §§4.1–4.2](https://arxiv.org/pdf/2206.09857#page=7) give a 16 Myr visible cloud lifetime with 11–22 Myr central range and 3.2 Myr mean overlap for constrained feedback times. Try $T_\epsilon=16$ with endpoints 11, 22. A stress test delays correlated efficiency fluctuations by 12.8 Myr, the difference of the means. Visibility times motivate the hypotheses and do not measure coherence, formation delay or residence time.
* [Pessa et al. 2021, Table 3](https://arxiv.org/pdf/2104.09536#page=10) motivates a constant proxy $q={\rm Var}(\delta\ln {\rm SFE})/{\rm Var}(\delta\ln\Sigma_{\rm H_2})=(0.41/0.34)^2$ using only the **ratio** of 100 pc scatter scales. Test $(0.33/0.32)^2$ and $(0.27/0.29)^2$ as coarser-scale alternatives. Different conditioning, censoring, a slope differing from unity, measurement error and galaxy diversity preclude a direct estimate. Check the resulting gas coefficient against [Pessa et al. 2022, p. 7](https://arxiv.org/pdf/2203.11971#page=7), 0.83 to 1.01 at 150 pc, without refitting. Do not extrapolate first-order amplitudes to 0.41 dex.

## Calculation and tests

Write $p,g,e,s$ for natural-log residuals of gross supply, molecular mass, efficiency and SFR. Scale the linear oxygen perturbation $z$ by the positive equilibrium excess over the donor. Then

$$
s=g+e,\qquad \tau\dot g=p-g-ce,\qquad
z^\dagger=s-p,\qquad \tau\dot z=s-p-z.
$$

Use independent Ornstein–Uhlenbeck drivers with $r_i=T_i/(T_i+\tau)$. In units of gas variance take $V_e=q$ and $V_p=(1-c^2q r_e)/r_p$, requiring $V_p>0$. Compute the target and actual covariance with $s$, the critical $q$ and all sign-changing roots. Scan uncertainties one input at a time with both clocks and both closures. Treat this as conditional sensitivity, without a probability prior. As separate tests at fixed driver variances, use common noise correlations $0,\pm0.5$ with efficiency lags 0 and 12.8 Myr. Also average SFR over 4.32 Myr as an illustrative top-hat motivated by [Haydon et al. 2020, Eq. 10](https://arxiv.org/pdf/1810.10897#page=11). No imposed metallicity calibration or delayed yield.

Demonstrate non-uniqueness analytically by changing the imaginary cross-spectrum at two frequencies while preserving all current gas and SFR moments. Compare predicted covariance signs to ranks only under specified sampling and joint-distribution conditions. Use exact covariance propagation as an independent check.
