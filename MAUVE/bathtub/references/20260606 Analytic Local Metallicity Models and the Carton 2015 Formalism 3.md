# 解析模型视角下的局域气相金属丰度与解析型 rMZR

## 执行摘要

你要找的“**显式解析型**”局域关系，最接近你目标的，其实不是单一一篇论文，而是三类模型的组合。

第一，**Carton et al. 2015** 给出了最容易直接改写成显式 rMZR 的局域平衡式。它本质上不是先写下一个 \(Z(R)\) 拟合函数，而是对每个径向环带写一个局域 gas-regulator 平衡金属丰度
\[
Z_{\rm eq}(R)=Z_0+\frac{y}{1+r_{\rm gas}(R)+(1-R)^{-1}\left[\lambda(R)+\epsilon^{-1}\frac{d\ln r_{\rm gas}}{dt}\right]},
\]
再由 \(r_{\rm gas}(R)=\Sigma_{\rm gas}(R)/\Sigma_*(R)\) 决定剖面形状。把它和 Freeman 指数盘 \(\Sigma_*(R)=\Sigma_0 e^{-R/R_d}\) 联立后，**确实可以**解析地写成 \(Z(\Sigma_*)\)。在常数 \(\lambda\) 或弱半径依赖近似下，得到的是一个“**低 \(\Sigma_*\) 端上升、高 \(\Sigma_*\) 端饱和**”的解析函数，非常适合作为你要的 rMZR 基线。[〔1〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

第二，**Sharda et al. 2021a/b** 的模型更现代、物理过程更完整。它把**径向平流、金属扩散、宇宙学吸积、金属产生与外流**都纳入同一个稳态方程，得到显式的
\[
\mathcal Z(x)=\frac{\mathcal S}{\mathcal A}+c_1 x^{a_+}+\left(\mathcal Z_{r_0}-\frac{\mathcal S}{\mathcal A}-c_1\right)x^{a_-},
\]
其中 \(x=r/r_0\)，\(a_\pm=\tfrac12\big[\pm\sqrt{\mathcal P^2+4\mathcal A}-\mathcal P\big]\)。把 \(R\) 再用 Freeman 盘反演成 \(\Sigma_*\) 后，也能得到显式 \(Z(\Sigma_*)\)，但形式比 Carton 复杂得多，而且参数 \((\mathcal P,\mathcal S,\mathcal A,c_1)\) 本身更“全局/动力学化”，所以它更适合做**梯度物理解释**，不如 Carton 适合做直接拟合的低维 rMZR 模板。[〔2〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

第三，你的 **MAUVE–MUSE 2026** 论文并没有把 rMZR 本身推成一个闭式主关系；它更像是给出了一个**围绕基线 rMZR 的残差动力学**。从文中方程 16–24 的定义与方程 31 的物理结论可以重构出：在局域 regulator 中，实测 \(Z\) 被一个“瞬时目标金属丰度” \(Z^\dagger\) 驱动，而偏离基线的残差满足“**SFR 波动增强金属丰度，供气波动稀释金属丰度**”的差分竞争关系，因此最自然的用途不是单独取代 rMZR，而是作为
\[
Z_{\rm model}=Z_{\rm rMZR}(\Sigma_*)+\Delta Z(\Sigma_{\rm SFR},\Sigma_\Phi)
\]
里的 \(\Delta Z\) 项。也就是说，**最可行的 rFMR 方案其实是“Carton 或 Sharda 基线 + MAUVE 残差项”**。[〔3〕](https://arxiv.org/html/2605.31412v1)

一个关键结论是：你之前问到“要得到正的 rMZR 斜率，是否必须 \(R_g>R_d\)，这真实吗？”——答案是要区分“**总冷气体**”和“**分子气体**”。如果 Carton 的 \(r_{\rm gas}\) 用的是**总气体** \((\mathrm{H\,I+H_2})\)，那么 \(R_g>R_d\) 在观测上是很合理的；Bigiel & Blitz 给出的总中性气体通用剖面尺度长度约 \(0.61\,R_{25}\)，而 Leroy 等给出恒星盘 \(R_{25}\approx(4.6\pm0.8)\,l_*\)，所以总气体尺度长度大约是恒星盘的 \(\sim 2.8\) 倍。反过来，如果你把 \(R_g\) 理解成**分子气体**尺度长度，观测通常显示它与恒星盘大致相当，甚至更短；EDGE-CALIFA 也明确指出分子、恒星与星形成盘的尺度长度“近似相等”。因此，**“\(R_g>R_d\)”对总气体成立，对纯 H\(_2\) 未必成立**。这点非常重要，因为 Carton 2015 的 \(\Sigma_{\rm gas}\) 本来就是总气体表面密度估计，而不是只用分子气体。[〔4〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

## 文献脉络与最核心的物理判断

在你关心的几条文献链条中，**Lilly et al. 2013** 是全局 gas-regulator 的母体：他们把金属丰度写成由产额 \(y\)、流入金属丰度 \(Z_0\)、气体库、吸积、外流与星形成效率共同调控的瞬时/准平衡量，并强调金属丰度更多取决于**系统当前的运行状态**，而不是很久以前的累积历史。Carton 2015 的局域环带模型就是把这一思想“降维”到每一个半径区间上。[〔5〕](https://arxiv.org/abs/1303.5059)

**Ascasibar et al. 2014** 的贡献则在于指出：更“基础”的变量其实不是 \(\Sigma_*\) 本身，而是**恒星对气体的分数**，也就是 local star fraction / stellar-to-gas fraction。其摘要和文中说明都明确指出，他们推导的是“**星分数–金属丰度关系**”，并且进一步强调：所谓局域 MZR 还会依赖于恒星和气体表面密度之间的关系。换言之，Ascasibar 的逻辑非常适合作为“为什么会有 rMZR”的上游解释，但它**本身不是直接的 \(Z(\Sigma_*)\) 闭式模型**。这一点与你现在的目标高度相关：如果你强行只用 \(\Sigma_*\) 一个变量去写 \(Z\)，你其实是在把 gas fraction、供气、外流、扩散等都折叠进 \(\Sigma_*\) 的经验代理里。[〔6〕](https://arxiv.org/abs/1406.6397)

**Carton et al. 2015** 的价值，是它已经很接近一个“可拟合的、显式的 rMZR 母式”。他们在每个径向 bin 中假定：无径向流、星形成率满足 \( \mathrm{SFR}=\epsilon m_{\rm gas}\)、外流率 \(\dot m_{\rm out}=\lambda\,\mathrm{SFR}\)、瞬时回收分数 \(R=0.4\)，并把每个环带看作局域 regulator。这样一来，局域金属丰度就变成了 \(r_{\rm gas}\equiv m_{\rm gas}/m_*\) 的函数；而如果你再额外对 \(\Sigma_*(R)\) 与 \(\Sigma_g(R)\) 选一个解析剖面，就能把它显式写成 \(Z(\Sigma_*)\)。这正是你要的“从 \(Z(R)\) 反演到 rMZR”路线。[〔7〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

**Sharda et al. 2021a** 则更进一步，把 \(Z(R)\) 放回金属守恒方程本身：有平流项、有扩散项、有产额项、有宇宙学吸积项，还引入 Krumholz et al. 2018 的盘内动力学闭合。这样得到的 \(Z(R)\) 不是简单经验函数，而是稳态微分方程的解析解。然后 **Sharda et al. 2021b** 再用同一套框架解释 MZR 与 MZGR 的共同弯折质量尺度，指出局域梯度与全局质量序列都受“**平流主导向吸积主导的转变**”控制。对你来说，这意味着：如果你的目标是 “**尽量物理，同时保留解析形式**”，Sharda 比 Carton 更现代；但如果你的目标是“**尽量少参量、容易拟合 resolved data**”，Carton 更实用。[〔8〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

你的 **MAUVE–MUSE 2026** 文章与上面两类模型的角色并不同。它确认了标准 rMZR 仍然存在，但真正的新内容是：在固定 \(\Sigma_*\) 的条件下，\(Z_{\rm gas}\)–\(\Sigma_{\rm SFR}\) 的相关符号会发生反转，而这个反转是由**SFR 驱动波动**与**供气率驱动波动**的竞争决定的。文中还明确指出，这一思想可外推到积分尺度，并自然联系到 FMR 的符号与强度。因此，MAUVE 最适合做的是**rMZR 的二元修正项**，而不是独立的一条 rMZR 主方程。[〔9〕](https://arxiv.org/abs/2605.31412)

```mermaid
flowchart TD
    A["给定某个解析的 Z(R)"] --> B["假设 Freeman 恒星盘 Σ*=Σ0 exp(-R/Rd)"]
    B --> C["反演 R = -Rd ln(Σ*/Σ0)"]
    C --> D["代回得到显式 Z(Σ*)"]
    D --> E["这就是解析型 rMZR 基线"]
    E --> F["再加上 MAUVE/WL21 型残差项 ΔZ"]
    F --> G["得到解析型 rFMR 或类 rFMR"]
```

## Carton 的局域 regulator 与显式 \(Z(\Sigma_*)\) 推导

### Carton 论文真正使用的 \(Z(R)\) 形式

Carton 2015 的核心不是先假定一个 \(Z(R)\) 经验剖面，而是从局域质量与金属守恒出发，写出每个径向区间的平衡丰度。其基本方程是
\[
\dot m_{\rm gas}=\dot m_{\rm in}-(1-R+\lambda)\,\mathrm{SFR},
\]
\[
\dot m_{Z,\rm gas}=Z_0\dot m_{\rm in}-Z(1-R+\lambda)\,\mathrm{SFR}+y(1-R)\,\mathrm{SFR},
\]
并在平衡极限得到
\[
Z_{\rm eq}=Z_0+\frac{y}{1+r_{\rm gas}+(1-R)^{-1}\left(\lambda+\epsilon^{-1}\frac{d\ln r_{\rm gas}}{dt}\right)},
\qquad
r_{\rm gas}\equiv \frac{m_{\rm gas}}{m_*}=\frac{\Sigma_{\rm gas}}{\Sigma_*}.
\]
这就是 Carton 实际在每个径向环带上使用的“\(Z(R)\)”；其中 \(\lambda\) 在 windy 版本里又由局域逃逸速度给出
\[
\lambda(R)=\frac{p_{\rm SN}\eta_{\rm SN}}{V_{\rm esc}(R)}.
\]
因此，**严格说 Carton 并没有把 \(Z(R)\) 写成一个单独的一元解析函数，而是写成了一个“半径逐点求值的局域平衡关系”**。[〔7〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

这个形式非常重要，因为它清楚告诉我们：Carton 的金属丰度剖面本质上由三类半径依赖控制。第一类是 \(r_{\rm gas}(R)\)，即总气体与恒星的比值；第二类是 \(\lambda(R)\)，即势阱深度决定的外流效率；第三类是系统是否快速演化的修正项 \(\epsilon^{-1}d\ln r_{\rm gas}/dt\)。在 Bluedisk 的具体实现里，他们把 \(\Sigma_{\rm gas}\) 视为总气体表面密度，并指出其谱学方法与 \(\mathrm{H\,I+H_2}\) 地图在点对点上总体一致。[〔10〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

### 与 Freeman 指数盘联立后的显式 rMZR

现在做你关心的那一步。取 Freeman 指数恒星盘
\[
\Sigma_*(R)=\Sigma_{*,0}\,e^{-R/R_d},
\]
再假设总气体表面密度也可近似写成指数型
\[
\Sigma_g(R)=\Sigma_{g,0}\,e^{-R/R_g}.
\]
那么
\[
r_{\rm gas}(R)=\frac{\Sigma_g}{\Sigma_*}
=r_0\,e^{-R\left(\frac1{R_g}-\frac1{R_d}\right)},
\qquad r_0\equiv \frac{\Sigma_{g,0}}{\Sigma_{*,0}}.
\]
用 Freeman 盘反演半径
\[
R=-R_d\ln\!\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right),
\]
便得到
\[
r_{\rm gas}(\Sigma_*)
=
r_0\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{-\eta},
\qquad
\eta\equiv 1-\frac{R_d}{R_g}.
\]
若再把
\[
B(\Sigma_*)\equiv 1+(1-R)^{-1}\left[\lambda(\Sigma_*)+\epsilon^{-1}\frac{d\ln r_{\rm gas}}{dt}\right]
\]
记成常数 \(B\)（对应 windless 或 \(\lambda\) 半径变化较弱的近似），就得到最简洁的显式 rMZR：
\[
\boxed{
Z(\Sigma_*)
=
Z_0+\frac{y}{\,B+r_0\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{-\eta}}
}
\]
这就是一个真正可拟合的解析函数。它在低 \(\Sigma_*\) 端趋向 \(Z_0\)，在高 \(\Sigma_*\) 端趋向 \(Z_0+y/B\)，因此天然给出观测上常见的“上升—饱和”形状。以上联立是由 Carton 的方程 9 与 Freeman 指数盘直接代数推出的。[〔11〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)

如果你不想把 \(\lambda\) 近似成常数，那么 “更接近 Carton 原文”的表达应写成
\[
\boxed{
Z(\Sigma_*)
=
Z_0+\frac{y}{\,1+r_0\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{-\eta}
+(1-R)^{-1}\left[\lambda(\Sigma_*)+\epsilon^{-1}\frac{d\ln r_{\rm gas}}{dt}\right]}
}
\]
这里的 \(\lambda(\Sigma_*)\) 需要再通过 \(V_{\rm esc}(R)\) 与势阱模型求出；这就是为什么我会说：**Carton 是“最容易变成显式 rMZR 的模型”，但其最严格版本仍然是一个局域环带 regulator，而不是一元显式经验式**。[〔12〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)

### 正斜率条件与 \(R_g>R_d\) 的现实性

对上式直接求导，
\[
\frac{dZ}{d\ln \Sigma_*}
=
\frac{y\,\eta\,r_{\rm gas}}{(B+r_{\rm gas})^2}
\]
在 \(y>0\)、\(r_{\rm gas}>0\) 的前提下，**rMZR 为正斜率的必要且充分条件就是**
\[
\eta>0
\quad\Longleftrightarrow\quad
R_g>R_d.
\]
如果 \(R_g=R_d\)，则在这个最简近似下 \(r_{\rm gas}\) 与半径无关，rMZR 近乎扁平；如果 \(R_g<R_d\)，则反而会给出负斜率。这个结论是纯代数的，非常干净。[〔11〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)

但这条判断**只在 \(R_g\) 指的是 Carton 方程里的总气体尺度长度时才应该直接拿来讨论现实性**。Carton 的 \(\Sigma_{\rm gas}\) 来自总气体估计，并非仅分子气体；而总气体在附近盘星系里通常比恒星分布更外展。Bigiel & Blitz 2012 给出总中性气体的通用指数尺度长度约 \(0.61\pm0.06\,R_{25}\)，Leroy et al. 2008 给出恒星盘满足 \(R_{25}\approx(4.6\pm0.8)l_*\)，从而可估出总气体尺度长度大约是恒星盘的 \(\sim 2.8\) 倍；所以 **对总气体而言 \(R_g>R_d\) 完全现实**。[〔13〕](https://ui.adsabs.harvard.edu/abs/2012ApJ...756..183B/abstract)

如果你谈的是**分子气体**，结论就不同了。Schruba 的综述/论文总结给出分子盘常见尺度长度 \(l_{\rm CO}\sim0.2R_{25}\)，而 EDGE-CALIFA 的大样本结果更明确：分子、恒星和星形成盘的指数尺度长度“近似相等”，偏离者往往与相互作用有关。也就是说，**纯分子气体一般没有明显比恒星更外展**；在这种解释下，Carton 的“正斜率条件”并不天然满足。你的前一个疑问正出在这里：如果把 Carton 中的 \(R_g\) 错读成分子盘 \(R_{H_2}\)，就会误以为正斜率不现实；但放回 Carton 原始定义——总气体——这个问题就基本消失了。[〔14〕](https://archiv.ub.uni-heidelberg.de/volltextserver/13526/1/phd_thesis_aschruba.pdf)

## Sharda 的梯度解析解与 MAUVE 的残差解析解

### Sharda 2021 的显式 \(Z(R)\) 与 \(Z(\Sigma_*)\)

Sharda et al. 2021a 从金属守恒方程出发，把金属演化写成
\[
\mathcal T s_g\frac{\partial \mathcal Z}{\partial \tau}
-\frac{\mathcal P}{x}\frac{\partial\mathcal Z}{\partial x}
-\frac1x\frac{\partial}{\partial x}\!\left(xks_g\frac{\partial\mathcal Z}{\partial x}\right)
=
\mathcal S\dot s_\star-\mathcal Z\,\mathcal A\,\dot c_\star,
\]
其中 \(\mathcal P\) 是平流相对扩散的重要性（Péclet 数），\(\mathcal S\) 表示金属产生相对扩散的重要性，\(\mathcal A\) 表示宇宙学吸积相对扩散的重要性；他们随后在稳态 \(\partial \mathcal Z/\partial\tau=0\) 极限下得到解析解
\[
\mathcal Z(x)=\frac{\mathcal S}{\mathcal A}
+c_1 x^{a_+}
+\left(\mathcal Z_{r_0}-\frac{\mathcal S}{\mathcal A}-c_1\right)x^{a_-},
\]
\[
a_\pm=\frac12\left[\pm\sqrt{\mathcal P^2+4\mathcal A}-\mathcal P\right],
\qquad x=\frac{R}{r_0},
\qquad Z=Z_\odot \mathcal Z.
\]
这已经是严格意义上的解析 \(Z(R)\)。此外，Sharda 还给出了局域螺旋星系的 fiducial 参量范围，例如 \(v_\phi\sim200\,{\rm km\,s^{-1}}\)、\(\sigma_g\sim10\,{\rm km\,s^{-1}}\)、\(Q_{\min}\sim1{-}2\)、\(\phi_y\sim0.1{-}1.0\) 等。[〔15〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

把 Freeman 恒星盘代进去同样可得显式 rMZR。令
\[
s\equiv \frac{\Sigma_*}{\Sigma_{*,0}},\qquad R=-R_d\ln s,\qquad x=-\frac{R_d}{r_0}\ln s,
\]
则
\[
\boxed{
\mathcal Z(\Sigma_*)
=
\frac{\mathcal S}{\mathcal A}
+c_1\!\left[-\frac{R_d}{r_0}\ln s\right]^{a_+}
+\left(\mathcal Z_{r_0}-\frac{\mathcal S}{\mathcal A}-c_1\right)
\!\left[-\frac{R_d}{r_0}\ln s\right]^{a_-}
}
\]
这就是 Sharda 型的显式 \(Z(\Sigma_*)\)。与 Carton 的差别在于：Carton 产生的是“有理饱和式”，而 Sharda 产生的是“**对数变换后的幂函数和**”；它更灵活，但也更难拟合，且更依赖全局边界条件与动力学参量。[〔16〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

如果只取外盘或中盘的主导项，且典型局域螺旋具有负梯度 \(\partial \mathcal Z/\partial R<0\)，那么由 \(R=-R_d\ln s\) 可知 \(\mathcal Z\) 会随 \(\Sigma_*\) 单调上升，即给出正 rMZR 斜率。换句话说，**Sharda 不需要靠 \(R_g>R_d\) 才得到正 rMZR**；只要你已经有一个负的 \(Z(R)\) 梯度，再叠上单调下降的指数 \(\Sigma_*(R)\)，就自然得到正的 \(Z(\Sigma_*)\) 关系。真正困难的不是“有没有正斜率”，而是“这种 \(Z(\Sigma_*)\) 在跨星系比较时是否仍然紧、是否近似单参数”。这正是 Sharda 与 Carton 的最大区别。[〔17〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

### MAUVE–MUSE 2026 的局域 bathtub 与残差项解析化

你的 MAUVE–MUSE 2026 文章在方程 16–24 中定义了局域表面密度版的 regulator，并把 \(\Sigma_*\) 视为短时标内固定的控制变量。HTML 版本没有完整渲染所有数学式，但根据文中对方程 16–24 的定义说明，可以把它重写成标准表面密度 regulator 形式：
\[
\Sigma_{\rm SFR}=\frac{\Sigma_g}{t_{\rm dep}},
\]
\[
\dot\Sigma_g=\Sigma_\Phi-(1-R)\Sigma_{\rm SFR}-\dot\Sigma_{\rm out},
\]
\[
\dot\Sigma_Z=y(1-R)\Sigma_{\rm SFR}+Z_\Phi\Sigma_\Phi
-Z\left[(1-R)\Sigma_{\rm SFR}+\dot\Sigma_{\rm out}\right],
\]
\[
Z\equiv \frac{\Sigma_Z}{\Sigma_g}.
\]
在 well-mixed outflow 假设下，\(\dot\Sigma_{\rm out}\) 在 \(\dot Z\) 方程中相互抵消，于是得到
\[
\dot Z
=
y(1-R)\frac{\Sigma_{\rm SFR}}{\Sigma_g}
-
(Z-Z_\Phi)\frac{\Sigma_\Phi}{\Sigma_g}.
\]
再定义供气时间尺度
\[
\tau_\Phi\equiv \frac{\Sigma_g}{\Sigma_\Phi},
\]
便有
\[
\dot Z=\frac{Z^\dagger-Z}{\tau_\Phi},
\qquad
Z^\dagger
=
Z_\Phi+y(1-R)\frac{\tau_\Phi}{t_{\rm dep}}
=
Z_\Phi+y(1-R)\frac{\Sigma_{\rm SFR}}{\Sigma_\Phi}.
\]
这与文中“observed metallicity is driven toward an instantaneous target metallicity” 的描述完全一致。以下推导是基于你文中定义的直接代数整理。[〔18〕](https://arxiv.org/html/2605.31412v1)

于是得到两个与你问题直接相关的解析结果。

其一，在**准稳态**或时间平均意义下 \(Z\simeq Z^\dagger\)。若在固定全局 \(M_*\) 的单个盘内取
\[
\Sigma_*(R)=\Sigma_{*,0}e^{-R/R_d},\quad
\Sigma_{\rm SFR}(R)=\Sigma_{{\rm SFR},0}e^{-R/R_{\rm SFR}},\quad
\Sigma_\Phi(R)=\Sigma_{\Phi,0}e^{-R/R_\Phi},
\]
则
\[
Z(R)\simeq Z_\Phi+C_M\,e^{-R\left(\frac1{R_{\rm SFR}}-\frac1{R_\Phi}\right)},
\qquad
C_M\equiv y(1-R)\frac{\Sigma_{{\rm SFR},0}}{\Sigma_{\Phi,0}}.
\]
再代入 Freeman 盘
\[
\boxed{
Z(\Sigma_*)
\simeq
Z_\Phi+
C_M
\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{\xi_M},
\qquad
\xi_M\equiv R_d\left(\frac1{R_{\rm SFR}}-\frac1{R_\Phi}\right).
}
\]
因此，在 MAUVE 的准稳态基线里，正 rMZR 斜率要求
\[
\xi_M>0 \Longleftrightarrow R_\Phi>R_{\rm SFR},
\]
也就是**供气剖面比星形成剖面更外展**。这与 Carton 的“总气体比恒星更外展”在物理上很相似，只是这里决定的是 \(\Sigma_{\rm SFR}/\Sigma_\Phi\) 而不是 \(\Sigma_g/\Sigma_*\)。[〔19〕](https://arxiv.org/html/2605.31412v1)

其二，在**固定局域 \(\Sigma_{\rm SFR}\)** 的条件下，MAUVE 的准稳态式会简化为
\[
Z\simeq Z_\Phi+y(1-R)\frac{\Sigma_{\rm SFR}}{\Sigma_\Phi}.
\]
也就是说此时 \(t_{\rm dep}\) 与 \(\Sigma_g\) 都被消去了，\(Z\) 只剩下供气项控制。如果再假设
\[
\Sigma_\Phi(R)=\Sigma_{\Phi,0}e^{-R/R_\Phi}
=\Sigma_{\Phi,0}\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{R_d/R_\Phi},
\]
则
\[
\boxed{
Z(\Sigma_*)\big|_{\Sigma_{\rm SFR}}
=
Z_\Phi
+
C_{\rm fixSFR}
\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{-R_d/R_\Phi}.
}
\]
这意味着：**在固定 \(\Sigma_{\rm SFR}\) 时，MAUVE 主方程本身并不天然产生一个正的主 rMZR；相反，它更像一个供气控制的残差关系**。这恰恰说明了为什么用 MAUVE 来做 \(\Delta Z\) 项，比拿它单独去当 rMZR 主体更自然。[〔20〕](https://arxiv.org/html/2605.31412v1)

最后，你文中的方程 31 与相邻解释清楚地指出：在固定 \(\Sigma_*\) 下，\(\Delta Z\) 的符号由 \(\Sigma_{\rm SFR}\) 与供气项 \(\Sigma_\Phi\) 的相对波动决定；若 SFR/SFE 波动占优，则 \(Z\)–\(\Sigma_{\rm SFR}\) 为正相关；若供气波动占优，则为负相关。这与 WL21 关于不同空间尺度上 inflow-driven 与 SFE-driven 变率导致符号翻转的论证是一致的。对小扰动做一阶展开，就得到你在问题里提到的近似式
\[
\boxed{
\delta Z^\dagger
\approx
K(\Sigma_*)\,
\big[\delta\ln \Sigma_{\rm SFR}-\delta\ln \Sigma_\Phi\big],
\qquad
K(\Sigma_*)\equiv y(1-R)\frac{\Sigma_{\rm SFR}}{\Sigma_\Phi},
}
\]
如果改用 \(\log_{10}\)，只需多一个 \(\ln 10\) 因子。这就是最适合拿来构建 rFMR 残差项的解析骨架。[〔21〕](https://arxiv.org/html/2605.31412v1)

## 简化基线模型、比较表与 rFMR 拟合建议

### 更简单的三种解析基线

如果你暂时不想一上来就上 Sharda 那样的全动力学模型，可以先把问题分成三种 baseline。

第一种是**封闭箱**。经典结果可写为
\[
Z=y\ln\mu^{-1},
\qquad
\mu\equiv \frac{\Sigma_g}{\Sigma_g+\Sigma_*},
\]
等价地
\[
\boxed{
Z(\Sigma_*)=y\ln\!\left(1+\frac{\Sigma_*}{\Sigma_g}\right).
}
\]
若再假设 \(\Sigma_g=k\Sigma_*^\beta\)，就得到
\[
Z(\Sigma_*)=y\ln\!\left[1+k^{-1}\Sigma_*^{\,1-\beta}\right].
\]
它在低 \(\Sigma_*\) 端近似幂律，在高 \(\Sigma_*\) 端近似对数增长。这个式子最直观，但没有流入、没有外流，因此通常太刚。Ascasibar 所强调的“更基本的是 star fraction，而不是 \(\Sigma_*\) 单独本身”，与这个思路是同一物理方向。[〔6〕](https://arxiv.org/abs/1406.6397)

第二种是**漏箱/局域 regulator**，也就是 Carton/Lilly 路线：
\[
\boxed{
Z(\Sigma_*)
=
Z_0+\frac{y}{B+q\,\Sigma_*^{-\eta}}
}
\]
其中 \(q\) 吸收了归一化与单位，\(\eta\) 反映气体相对恒星的外展程度。这个式子是我最推荐的**解析 rMZR 拟合基线**，因为它既有低 \(\Sigma_*\) 稀释端，也有高 \(\Sigma_*\) 饱和端，而且参量数目少。[〔7〕](https://academic.oup.com/mnras/article/451/1/210/1372122)

第三种是**径向 inflow toy model**。Wang & Lilly 2022 证明，在 modified accretion disk 框架下、若 \(\Sigma_{\rm SFR}\) 近似指数分布，负金属梯度是径向 inflow 的自然结果。若做一个最简 toy 近似，把稳态径向平流与局地金属产生配平，可写成
\[
Z(R)\approx Z_{\rm in}+Z_1 e^{-R/R_{\rm SFR}},
\]
于是
\[
\boxed{
Z(\Sigma_*)
\approx
Z_{\rm in}
+Z_1\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{R_d/R_{\rm SFR}}.
}
\]
这给出的是一个纯幂律上升基线，适合做低维 sanity check，但不足以刻画高 \(\Sigma_*\) 饱和。[〔22〕](https://arxiv.org/abs/2201.04151)

### 各模型一览表

| 模型 | 显式 \(Z(\Sigma_*)\) | 关键参量 | 主要假设 | rMZR 斜率倾向 | 最直接观测检验 |
|---|---|---|---|---|---|
| Carton 局域 regulator | \(Z_0+\dfrac{y}{B+q(\Sigma_*/\Sigma_{*,0})^{-\eta}}\) | \(y,Z_0,R,\lambda,\epsilon,\eta\) | 无径向流；局域平衡；总气体控制 \(r_{\rm gas}\) | \(\eta>0\) 时正且饱和 | \(Z\)–\(\Sigma_*\) 低端上升、高端平台；与总气体尺度长度相关 |
| Sharda 稳态梯度解 | \(\dfrac{\mathcal S}{\mathcal A}+c_1[-(R_d/r_0)\ln s]^{a_+}+C_2[-(R_d/r_0)\ln s]^{a_-}\) | \(\mathcal P,\mathcal S,\mathcal A,c_1,r_0\) | 平流+扩散+吸积+产额稳态 | 典型负梯度对应正 rMZR | 梯度–质量关系、动力学量、速度弥散、\(P/A\) 转变 |
| MAUVE 准稳态基线 | \(Z_\Phi+C_M(\Sigma_*/\Sigma_{*,0})^{\xi_M}\) | \(y,R,\Sigma_\Phi,\Sigma_{\rm SFR},R_\Phi,R_{\rm SFR}\) | 短时标局域 regulator；\(Z\simeq Z^\dagger\) | \(\xi_M>0\) 时正 | \(\Sigma_*\) 分箱后 \(Z\)–\(\Sigma_{\rm SFR}\) 符号翻转 |
| 封闭箱 | \(y\ln(1+\Sigma_*/\Sigma_g)\) | \(y,\Sigma_g\) | 无 inflow/outflow | 一般正 | 低 \(\Sigma_*\) 端近似幂律；不饱和或过慢饱和 |
| 漏箱简式 | \(Z_{\rm in}+\dfrac{y_{\rm eff}}{1+r_g}\) | \(y_{\rm eff},Z_{\rm in},r_g\) | 稳态外流/流入折叠进有效产额 | 正且饱和 | 与 Carton 类似，但更经验化 |
| 径向 inflow toy | \(Z_{\rm in}+Z_1(\Sigma_*/\Sigma_{*,0})^{R_d/R_{\rm SFR}}\) | \(Z_{\rm in},Z_1,R_d,R_{\rm SFR}\) | 径向 inflow 配平局地产额；忽略扩散 | 一般正 | 剖面近 outer-floor + inner-rise 形状 |

表中的 Carton、Sharda、MAUVE 行分别归纳自相应论文的主方程；封闭箱、漏箱与 toy inflow 则是基于这些标准化学演化方程做的直接代数化简。[〔23〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)

### 一个可操作的解析型 rFMR 方案

如果你的目标是最终拟合一个解析型 rFMR，我最推荐下面这个层次结构：

先定义 rMZR 基线
\[
\boxed{
Z_{\rm rMZR}(\Sigma_*)
=
Z_{\rm in}
+\frac{y_{\rm eff}}{B+q\left(\frac{\Sigma_*}{\Sigma_{*,0}}\right)^{-\eta}}
}
\]
再定义 MAUVE/WL21 风格的残差项
\[
\boxed{
\Delta Z
=
A(\Sigma_*)\,
\Big[
\Delta\log_{10}\Sigma_{\rm SFR}
-
\Delta\log_{10}\Sigma_\Phi
\Big],
}
\]
其中
\[
A(\Sigma_*)=A_{\max}\tanh\!\left(\frac{\log_{10}\Sigma_* - x_t}{w}\right).
\]
于是总模型
\[
\boxed{
Z_{\rm model}=Z_{\rm rMZR}(\Sigma_*)+\Delta Z.
}
\]
如果观测上没有 \(\Sigma_\Phi\) 代理量，可以把 \(\Delta\log\Sigma_\Phi\) 吸收到一个有效项里，例如用
\[
\Delta Z=A_{\rm eff}(\Sigma_*)\,\Delta\log_{10}\Sigma_{\rm SFR},
\]
并让 \(A_{\rm eff}\) 在 \(x_t\) 附近翻符号。这样既保留了 MAUVE 的物理含义，也能直接对 resolved data 做低维拟合。这个结构与 MAUVE 论文中“方程 31 决定符号、而 rMZR 是独立主关系”的物理逻辑是兼容的。[〔24〕](https://arxiv.org/html/2605.31412v1)

若你习惯直接拟合观测量 \(12+\log({\rm O/H})\)，建议把残差写成 **dex 空间的加法项**，因为这样会更贴合强线标定的误差结构：
\[
\boxed{
12+\log({\rm O/H})
=
\big[12+\log({\rm O/H})\big]_{\rm rMZR}(x)
+
a\,\tanh\!\left(\frac{x-x_t}{w}\right)\,\Delta s,
}
\]
其中 \(x=\log_{10}\Sigma_*\)，\(\Delta s\equiv \log_{10}\Sigma_{\rm SFR}-\langle\log_{10}\Sigma_{\rm SFR}|x\rangle\)。如果能构造供气代理，再把 \(\Delta s\) 改写成 \(\Delta s-\Delta \phi\) 会更接近你论文的物理表达。[〔25〕](https://arxiv.org/html/2605.31412v1)

一个实际可用的先验范围可以设为：\(\eta\in[-0.3,0.9]\)；若你坚持 Carton 的“总气体版”物理解释，可加信息性先验 \(\eta>0\)。\(B\in[0.5,5]\)，\(q\in[10^{-2},10^2]\)，\(x_t\in[7.2,8.3]\)（对应 MAUVE 在 O3N2 标定下的局域翻转区间），\(w\in[0.15,0.6]\) dex，\(a\in[-0.3,0.3]\) dex/dex。绝对金属丰度零点则建议放宽，因为不同强线标定的系统偏移很大。MAUVE 也明确强调了结论对金属标定是敏感的。[〔26〕](https://arxiv.org/abs/2605.31412)

## 模型选择、\(R_g/R_d\) 约束与最终判断

### \(R_g/R_d\) 的观测约束

| 物质分量 | 经验约束 | 对 \(R_g>R_d\) 的含义 |
|---|---|---|
| 总中性/总冷气体 | 通用总气体指数尺度长度 \(\sim 0.61\,R_{25}\)；恒星盘 \(R_{25}\approx4.6\,l_*\) | 典型上 \(R_g/R_d\sim2.8\)，明显大于 1 |
| 分子气体 | \(l_{\rm CO}\sim0.2R_{25}\)；EDGE-CALIFA 发现分子、恒星、星形成盘尺度长度近似相等 | 一般 \(R_{H_2}\approx R_d\)，甚至更短 |
| 相互作用/压缩系统 | 分子盘更紧致较常见 | 更不支持 \(R_{H_2}>R_d\) |

这张表的结论非常直接：如果你基于 Carton 推导 rMZR，最好明确写“\(R_g\) 指总气体尺度长度”，而不是“分子气体尺度长度”。否则物理解释会偏掉。[〔27〕](https://ui.adsabs.harvard.edu/abs/2012ApJ...756..183B/abstract)

### 到底哪条路最适合你

如果你的首要目标是“**给出一个可直接拟合的显式解析 rMZR**”，我建议优先用 **Carton 形式**。原因非常简单：它最接近一个单调、饱和、低参量的 \(Z(\Sigma_*)\)；你可以清楚地解释每个参数，而且它与 gas fraction 的物理联系很直接。对于 resolved 数据拟合，这一点非常重要。[〔12〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)

如果你的首要目标是“**让梯度、质量依赖、速度弥散、吸积/平流/扩散都进入同一套物理叙事**”，那就用 **Sharda**。但要清醒一点：Sharda 更像一个“物理解释器”，而不是一个“最简拟合器”。它当然能变成 \(Z(\Sigma_*)\)，但代价是参数更多、层次更高维，而且同样的 \(\Sigma_*\) 在不同系统中未必对应同样的 \((\mathcal P,\mathcal S,\mathcal A,c_1)\)。[〔28〕](https://academic.oup.com/mnras/article/502/4/5935/6123897)

如果你的首要目标是“**建一个解析型 rFMR，而且要能解释符号翻转**”，那就不要让 MAUVE 独自承担主关系。最稳妥的方案是：

\[
\boxed{
\text{Carton 型 } Z_{\rm rMZR}(\Sigma_*)
\;+\;
\text{MAUVE/WL21 型 } \Delta Z(\Sigma_{\rm SFR},\Sigma_\Phi)
}
\]

这是我对你目前研究方向最明确的建议。因为从现有证据看，**rMZR 主体更像是慢变量控制的结构关系，rFMR 的二参项更像是快变量控制的波动/残差关系**。把两者拆开，会比强行用单一方程同时吞掉所有现象更稳，更能拟合，也更容易解释。[〔29〕](https://arxiv.org/html/2605.31412v1)

### 开放问题与局限

有两点需要坦率说明。第一，Ascasibar 2014 在当前可访问的 HTML/检索文本里，公式本身没有被完整渲染出来，因此我对它的总结重点放在**变量选择与函数形状**，而不是逐个符号的严格转录；但其核心结论——“更基础的是 star fraction，而局域 MZR 仍依赖恒星与气体表面密度的耦合”——是明确的。[〔6〕](https://arxiv.org/abs/1406.6397)

第二，你的 MAUVE–MUSE 2026 arXiv HTML 也没有把方程 16–31 的数学式完全显示出来；我在本报告中给出的 MAUVE 方程，是基于文中变量定义、方程关系说明以及标准表面密度 regulator 代数重构出来的。因此，**它在物理结构上是高可信的，但若你准备在论文里逐符号引用，最好还是以 PDF 正文的原式为准**。不过这不影响最关键的结论：MAUVE 最适合作为 \(\Delta Z\) 残差项，而不是单独的 rMZR 主式。[〔30〕](https://arxiv.org/html/2605.31412v1)

综合起来，我的最终判断是：**有，而且不止一条路能把 \(Z_{\rm local}\) 写成 \(\Sigma_*\) 的解析函数；但最合适你的，不是单一“从头到尾一条式子”，而是“Carton 型主关系 + MAUVE 型残差项”，必要时再用 Sharda 作为物理先验与梯度解释层。** 这条路线既解析、又物理、又可拟合，也是最接近你现在论文结果结构的方案。[〔31〕](https://scispace.com/pdf/gas-phase-metallicity-profiles-of-the-bluedisk-galaxies-is-1eijm08thj.pdf)
