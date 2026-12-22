# 将总恒星质量纳入 rMZR 与 rFMR 的推导与函数形式

## 执行摘要

本文在两项明确假设下讨论问题：其一，用户所说“总恒星质量”若未特别说明测量方法，则默认采用各 survey 常见的基于宽带光度或 SED 拟合得到的整体恒星质量目录值；其二，若未指定红移范围，则默认主讨论对象为本地宇宙的 IFU 样本，即以 MaNGA、CALIFA、SAMI、PHANGS-MUSE 等 \(z\sim0\) 数据为主，必要时再用更高红移的 MUSE-Wide 和 MAGPI 作为延伸对照。[〔1〕](https://www.sdss3.org/future/manga.php)

核心结论可以概括为一句话：**把总恒星质量 \(M_{\star}^{\rm tot}\) 纳入 rMZR/rFMR 是有文献依据、统计上可操作、物理上可解释的，但它通常应被放在“局部项之后”的第二层，而不是取代局部恒星面密度 \(\Sigma_\star\) 成为第一自变量。** CALIFA 和早期 MaNGA 工作建立了经典的 resolved 关系：局部金属丰度首先随局部恒星面密度 \(\Sigma_\star\) 上升，且这种局部关系能解释相当一部分全球 MZR；但后续工作又显示，单靠 \(\Sigma_\star\) 往往并不能完全吃掉残差，局部金属丰度还会对星系整体性质、半径结构和气体供给历史保留条件依赖。[〔2〕](https://arxiv.org/abs/1304.2158)

就“是否应该加入总恒星质量”而言，观测上最强的支持来自两类结果。第一类是直接检验局部与整体量相对重要性的研究：Baker 等基于 MaNGA 及 ALMaQUEST 的偏相关和随机森林分析指出，局部金属丰度不仅依赖局部量，也依赖整体星系量；局部 \(\Sigma_\star\) 是主导项，但在它之外，\(\Sigma_{\rm SFR}\)、总恒星质量和其他整体量仍可提供额外信息。第二类是“局部关系并非处处同一条曲线”的研究：Boardman 等发现，在低质量、尺寸更扩展的星系中，半径比 \(\Sigma_\star\) 更能预测局部金属丰度，而在更高质量、更紧致的系统里，半径与 \(\Sigma_\star\) 的预测力接近；这意味着 host-level 的质量–尺寸结构会调制局部金属关系。[〔3〕](https://api.repository.cam.ac.uk/server/api/core/bitstreams/017dc925-87c7-4ff3-b043-23b98df92ad6/content)

就“怎么加入”而言，最稳健的办法不是简单把所有 spaxel 混在一起做一个平面拟合，而是采用**分层/多层模型**：把 spaxel 或 H II region 作为一级、星系作为二级，在一级放入 \(\log\Sigma_\star\)、\(\log\Sigma_{\rm SFR}\)、\(R/R_e\) 等局部项，在二级放入 \(\log M_{\star}^{\rm tot}\)、总 SFR、\(R_e\)、宿主晕质量 \(M_{\rm halo}\) 或势阱代理量 \(M_\star/R_e\) 等整体项，让总恒星质量既可以修改整体截距，也可以修改局部斜率或 turnover 位置。对频率学派模型，用 AIC/BIC 与按 galaxy 分组的交叉验证；对贝叶斯模型，用 WAIC/PSIS-LOO、后验预测检验和按 galaxy 留组交叉验证。[〔4〕](https://www.statsmodels.org/stable/mixed_linear.html)

对 rFMR 的判断应比对 rMZR 更谨慎。全球 FMR 从 Mannucci 等和 Lilly 等起已经把质量–金属丰度–SFR 三元关系规范化，但在 resolved 尺度上并没有全球 FMR 那样统一的标准式。文献是混合的：CALIFA 早期工作和 MaNGA 的一些整体分析没有发现强的 SFR 次级依赖；ALMaQUEST 则在 kpc 尺度上支持局部 \(\Sigma_{\rm SFR}\) 的反相关项；MUSE-Wide 在 \(z\sim0.26\) 的小样本上又没有看到明显 rFMR。**因此，对 rFMR 的最佳实践不是“默认一定有 SFR 次级项”，而是“同时比较含与不含 \(\Sigma_{\rm SFR}\) 的模型，并检验加入总恒星质量后 SFR 项是否仍显著”。**[〔5〕](https://arxiv.org/abs/1005.0006)

最后，若你的目标是写出一个适用于 \(z\sim0\) IFU 数据的“改写版 rMZR/rFMR”，我认为最推荐的工作流是：先用统一标定构造基线 rMZR，再检查残差 \(\Delta Z\) 对总恒星质量的偏相关；接着拟合带有 \(M_{\star}^{\rm tot}\) 截距项和 \(M_{\star}^{\rm tot}\!\times\!\Sigma_\star\) 交互项的分层模型；再与把 \(M_\star/R_e\) 作为替代整体项的模型正面对比。原因是最近 MaNGA 文献对“究竟是总恒星质量还是总势阱更根本”并不完全一致，甚至出现了“中心区更多由 \(M_\star\) 控制、外盘更多由势阱控制”的新证据。换言之，**把 \(M_{\star}^{\rm tot}\) 纳入模型是应该做的，但应把它放在与 \(R_e\) 或 \(M_\star/R_e\) 竞争的位置上做模型比较，而不是先验认定它就是唯一正确的整体变量。**[〔6〕](https://arxiv.org/abs/2303.08145)

## 定义与文献脉络

### rMZR 与 rFMR 在文献中的基本定义

在 resolved 文献里，rMZR 通常指局部金属丰度与局部恒星质量表面密度之间的关系。对气相金属丰度，最常见的写法是
\[
Z_{ij}\equiv 12+\log({\rm O/H})_{ij}=f\!\big(\log\Sigma_{\star,ij}\big),
\]
其中 \(i\) 表示 spaxel 或 H II 区，\(j\) 表示宿主星系；对恒星金属丰度，也有对应的 resolved 关系，但物理含义更偏向累积化学演化历史，而非当前 ISM 状态。CALIFA 的 H II 区分析和 MaNGA 的大样本 spaxel 分析都表明，\(\Sigma_\star\) 与气相金属丰度之间存在紧密正相关，这构成了经典的 gas-phase rMZR。[〔7〕](https://arxiv.org/abs/1304.2158)

rFMR 则是把质量–金属丰度关系推广到三元空间。在全球尺度，这一关系通常写成
\[
Z = F\!\big(\log M_\star,\log {\rm SFR}\big),
\]
或通过
\[
\mu_\alpha=\log M_\star-\alpha\log {\rm SFR}
\]
做二维投影，其中 Mannucci 等给出了著名的 \(\mu_{0.32}\) 形式。到 resolved 尺度后，对应写法通常变成
\[
Z_{ij}=G\!\big(\log\Sigma_{\star,ij},\log\Sigma_{{\rm SFR},ij}\big),
\]
或者先拟合 \(Z\)-\(\Sigma_\star\) 基线，再检验残差 \(\Delta Z\) 是否依赖 \(\Sigma_{\rm SFR}\)。与全球 FMR 不同，**resolved FMR 没有统一的“标准封闭形式”**，不同作者使用的自变量、残差定义、局部 SFR 量、是否加入半径项都不完全相同。[〔8〕](https://arxiv.org/abs/1005.0006)

### 文献中的常见函数形状

从函数形状上看，rMZR 很少被认为是严格线性的。MaNGA 与 EAGLE/TNG 的结果都支持一种“低 \(\Sigma_\star\) 区域单调上升、高 \(\Sigma_\star\) 区域趋于平坦”的饱和结构。于是常见经验式包括二次多项式、broken linear、以及类似饱和/turnover 的非线性式。例如，可把 \(f(\log\Sigma_\star)\) 写成二次型，也可写成“上限金属丰度 \(Z_{\rm sat}\)”减去一个随 \(\Sigma_\star\) 衰减的校正项。EAGLE 明确给出了高 \(\Sigma_\star\) 端 turnover 与 AGN 反馈相关的解释，而 TNG50 在 \(z=0\) 的 1 kpc 图上也得到相似的形状。[〔9〕](https://arxiv.org/abs/1812.06984)

对于 rFMR，文献更常见的不是单一解析式，而是三种操作性定义。第一种是**显式双变量拟合**：\(Z=G(\Sigma_\star,\Sigma_{\rm SFR})\)。第二种是**残差检验**：先拟合 rMZR，再看 \(\Delta Z\)–\(\Sigma_{\rm SFR}\) 是否显著。第三种是**投影变量法**：构造
\[
\mu_{\alpha,{\rm res}}=\log\Sigma_\star-\alpha\log\Sigma_{\rm SFR}
\]
并检验它能否压缩散度。Yao 等在 MUSE-Wide 的 \(z\sim0.26\) 研究中使用了这样的 resolved 框架，但没有找到明显的 rFMR；而 Baker 等在 ALMaQUEST 则更支持 “\(\Sigma_\star\) 主导 + \(\Sigma_{\rm SFR}\) 次级反相关” 的形式。[〔10〕](https://arxiv.org/abs/2203.13681)

### 文献是否已经暗示了整体恒星质量的作用

早期 CALIFA 与 MaNGA 论文的重点是证明“全局关系能从局部关系中涌现”。Barrera-Ballesteros 等指出，MaNGA 的 \(\Sigma_\star\)-\(Z\) 局部关系可以同时重现实测全球 MZR 和金属丰度梯度，这提示全球 MZR 在某种意义上是局部关系与星系内部 \(\Sigma_\star\) 分布卷积的结果。这个结论非常重要，但它并不等于“全局量无关”。恰恰相反，一旦不同星系在半径结构、气体补给、反馈历史上存在系统差异，单一局部关系的残差就可能保留 host-level 信息。[〔11〕](https://arxiv.org/abs/1609.01740)

后续文献正是沿着这一点继续推进的。Baker 等把“local vs global galactic quantities”直接放进同一统计框架考察；Boardman 等则指出半径在许多星系中拥有额外解释力；Neumann 等在恒星金属丰度上也发现，仅用局部 \(\Sigma_\star\) 不足以解释不同质量星系外部区域的行为，因而讨论了气体吸积、外流、回收与径向迁移等额外驱动。这些结果共同指向一个更稳妥的结论：**rMZR/rFMR 更适合被理解为“局部项为主、整体项调制”的分层关系，而不是纯局部关系。**[〔12〕](https://api.repository.cam.ac.uk/server/api/core/bitstreams/017dc925-87c7-4ff3-b043-23b98df92ad6/content)

## 整体性质为何可能进入 resolved 关系

### 总恒星质量的物理地位

总恒星质量 \(M_{\star}^{\rm tot}\) 至少承载两类物理信息。第一，它近似记录了星系累计形成恒星并累计生产金属的历史，因此与“已经生产了多少金属”直接相关；这正是 Baker 与 Maiolino 在 MaNGA 全局金属丰度研究里强调“恒星质量本身，而非简单的总势阱代理量，一定程度上就是金属生产积分量”的原因。第二，\(M_{\star}^{\rm tot}\) 又与星系尺度的气体库、盘稳定性、形成时间、merger 历史和反馈耦合强度高度相关，因此即使它不是最根本的单一因子，也往往是一个高信息量的 host-level summary variable。[〔13〕](https://arxiv.org/abs/2303.08145)

这也是为什么“把 \(M_{\star}^{\rm tot}\) 加入 rMZR/rFMR”在统计上不是随意加一个 covariate，而是有清晰物理含义：它可以代表**累计金属生产**、**全局供气/出气状态**与**形成阶段**。在气体调节模型里，金属丰度由 inflow、outflow、SFR 和气体库共同决定，Lilly 等的 regulator 模型天然给出 \(Z(M_\star,{\rm SFR})\) 关系；Mannucci 等则把全球 FMR 解释为原初气体流入与富金属外流共同作用的结果。若把这一思路下沉到 kpc 尺度，\(\Sigma_\star\) 控制局部形成历史，而 \(M_{\star}^{\rm tot}\) 则控制宿主系统所处的“整体演化轨道”。[〔14〕](https://arxiv.org/abs/1303.5059)

### 总 SFR、气体供给与 rFMR

总 SFR 或局部 \(\Sigma_{\rm SFR}\) 是 rFMR 的自然候选第二变量，但文献表现出明显的样本依赖。CALIFA 的全球/局部分析早期就指出，质量–金属丰度关系在控制质量后并不显示强的 SFR 次级依赖；MaNGA 的一些整体分析也得出类似结论。与此不同，Baker 等在 ALMaQUEST 的 kpc 尺度上发现局部金属丰度对 \(\Sigma_{\rm SFR}\) 有次级反相关，而这一效应并非单纯来自分子气体通过 Schmidt–Kennicutt 关系的映射。MUSE-Wide \(z\sim0.26\) 的结果则再次提示 rFMR 未必普遍存在。[〔15〕](https://arxiv.org/abs/1304.2158)

这对你的问题有一个直接推论：**如果你要改写 rFMR，把总恒星质量纳入后，不应默认 SFR 项必然仍显著；最稳健的做法是让 \(\Sigma_{\rm SFR}\) 与 \(M_{\star}^{\rm tot}\) 同时进入，并让模型选择准则去判断哪个变量真正削减了 out-of-sample 残差。** 有些样本里，加了 \(M_{\star}^{\rm tot}\) 以后，\(\Sigma_{\rm SFR}\) 的边际贡献会明显减弱；有些样本里则两者共存，这往往对应更强烈的气体稀释或近期 bursty star formation。[〔16〕](https://arxiv.org/pdf/2210.03755)

### 宿主晕质量、环境与势阱代理量

宿主晕质量 \(M_{\rm halo}\) 在 resolved 金属丰度文献中还不是标准项，但它绝不是无关变量。Pasquali 等的全球研究表明，在固定恒星质量下，卫星星系的气相金属丰度随宿主晕质量升高而上升，这通常被解释为更强的 strangulation / deprivation of dilution。EAGLE 的全球金属丰度缩放关系分析也证明气相与恒星金属丰度与 halo mass、gas fraction、age 等整体量相关。翻译到 resolved 尺度，\(M_{\rm halo}\) 很可能通过 CGM 补给、回收时间尺度、卫星剥离和环境抑制来改变局部金属丰度残差。[〔17〕](https://academic.oup.com/mnras/article/425/1/273/998675)

更现实的是，很多 IFU 样本比起 \(M_{\rm halo}\) 更容易获得的是 \(R_e\)、动力学质量或势阱代理量 \(M_\star/R_e\)。最近 MaNGA 与相关工作在“究竟是 \(M_\star\) 还是 \(M_\star/R_e\) 更 fundamental”这个问题上并未完全一致：Baker 与 Maiolino 认为全局气相金属丰度主要由 \(M_\star\) 驱动；Sánchez-Menguiano 等则认为 \(M_\star/R_e\) 或更一般的总势阱尺度可能更紧；而更近期的 MaNGA 预印本又提出中心区与外盘可能分别更受 \(M_\star\) 与势阱控制。**因此，若你要把总恒星质量写进 rMZR/rFMR，最合理的不是只测一个模型，而是至少把 \(M_{\star}^{\rm tot}\) 模型与 \(M_\star/R_e\) 模型做并行比较。**[〔18〕](https://arxiv.org/abs/2303.08145)

### 气体流、反馈、径向迁移与 inside-out 增长

为什么局部金属丰度会记住整体质量？因为金属不是严格局部守恒量。Barrera-Ballesteros 等指出局部气体质量分数和局部逃逸速度与金属丰度相关，而这些量又与 \(\Sigma_\star\) 有联系；Boardman 等进一步表明，在许多扩展盘里，半径能提供比 \(\Sigma_\star\) 更强的额外信息，这与平滑吸积、merger 扰动和外盘演化历史密切相关。EAGLE 则明确显示：在 kpc 尺度上，化学演化并非 purely local，因为气体和金属在盘内运输会打破简单的局地守恒。[〔19〕](https://ui.adsabs.harvard.edu/abs/2018ApJ...852...74B/abstract)

类似地，恒星金属丰度的 MaNGA 研究也发现，在固定 \(\Sigma_\star\) 下，低/中质量星系的外部区域表现出额外的半径依赖，这迫使作者讨论气体吸积、外流、回收与径向迁移。Trayford 与 Schaye 在 EAGLE 中还把 resolved 关系随红移的演化解释为 inside-out 组装的一种表现。把这些结果综合起来，**总恒星质量之所以值得进入 rMZR/rFMR，并不是因为它“神奇地直接决定每个 spaxel 的金属丰度”，而是因为它是这些非局部过程强度与历史的一个高信噪压缩变量。**[〔20〕](https://arxiv.org/abs/2109.11564)

```mermaid
flowchart LR
    Mtot[总恒星质量 M_*^tot]
    SFRtot[总 SFR]
    Mhalo[宿主晕质量]
    Pot[势阱与尺度 M_*/R_e]
    SigmaStar[局部 Σ_*]
    SigmaSFR[局部 Σ_SFR]
    Radius[半径 R/R_e]
    Process[流入 流出 回收 反馈<br/>inside-out 增长 径向迁移]
    Zloc[局部金属丰度 Z_loc]

    Mtot --> Process
    SFRtot --> Process
    Mhalo --> Process
    Pot --> Process
    SigmaStar --> Zloc
    SigmaSFR --> Zloc
    Radius --> Zloc
    Process --> Zloc
```

上图不是某一篇论文的原图，而是根据 regulator/FMR、resolved MaNGA/CALIFA、以及 EAGLE/TNG 的结果综合出来的工作假设图：局部项直接进入 \(Z_{\rm loc}\)，而总恒星质量通过非局部过程和宿主结构对局部关系施加调制。[〔21〕](https://arxiv.org/abs/1303.5059)

## 可用数据基础

### 适合该问题的观测样本与模拟

下表归纳了最适合“同时拥有局部量与整体量”的主要数据来源。这里特别强调两点。第一，**MaNGA/CALIFA/SAMI/PHANGS-MUSE** 是最直接的观测基础，因为它们都有空间分辨光谱和可配套的整体目录参数。第二，**IllustrisTNG 与 EAGLE** 不仅能提供整体 \(M_\star\)、SFR、\(M_{\rm halo}\)，还能直接从粒子或 mock spaxel 图里提取局部 \(\Sigma_\star\)、\(\Sigma_{\rm SFR}\)、金属丰度与半径信息，因此非常适合做“同口径”回归与机制检验。[〔22〕](https://www.sdss4.org/dr17/manga/manga-analysis-pipeline/)

| 数据集 | 类型 | 可用局部量 | 可用整体量 | 适合本问题的优势 | 主要限制 | 主要来源 |
|---|---|---|---|---|---|---|
| MaNGA | 大样本 IFU survey | DAP/相关 VAC 可提供发射线、运动学、谱指数与映射性质；可进一步构造 \(\Sigma_\star\)、\(Z\)、\(\Sigma_{\rm SFR}\)、\(R/R_e\) | 总 \(M_\star\)、总 SFR、\(R_e\)、形态、环境等 | 样本最大、host-level 目录最全、便于做多层模型与变量筛选 | PSF 为 kpc 级；DIG/AGN/标定系统学要严控 | [〔23〕](https://www.sdss4.org/dr17/manga/manga-analysis-pipeline/) |
| CALIFA | 本地 IFU survey | 可分离 H II 区并做局部金属丰度与 \(\Sigma_\star\) 分析 | 总 \(M_\star\)、总 SFR、\(R_e\) 等 | 经典 resolved 金属丰度文献发源地，径向覆盖深 | 样本量小于 MaNGA；公共产品版本需统一 | [〔24〕](https://www.aanda.org/articles/aa/full_html/2012/02/aa17353-11/aa17353-11.html) |
| SAMI | 多环境 IFU survey | 2D 发射线、吸收线、气体与恒星运动学/族群图 | 总 \(M_\star\)、环境信息、团/场样本 | 环境与晕相关问题更容易开展 | 空间分辨率通常不如 MUSE；金属丰度工作相对少 | [〔25〕](https://sami-survey.org/) |
| PHANGS-MUSE | 高分辨 MUSE survey | 云尺度到 H II 区尺度的发射线与气体性质，分辨率中值约 50 pc | 星系总 \(M_\star\)、SFR、盘结构参数 | 最适合检验总质量效应是否延续到更小尺度 | 样本仅 19 个盘星系，选择偏向附近主序盘系 | [〔26〕](https://ui.adsabs.harvard.edu/abs/2022A%26A...659A.191E/abstract) |
| MUSE-Wide / MAGPI | 更高红移 resolved 样本 | 局部 \(\Sigma_\star\)、SFR、\(Z\) | 总 \(M_\star\)、总 SFR | 检验你提出的“全局项是否应进入 resolved 关系”是否随红移演化 | 样本小、S/N 与分辨率较低，rFMR 结论不稳定 | [〔27〕](https://arxiv.org/abs/2203.13681) |
| ALMaQUEST | MaNGA+ALMA 组合样本 | 除 \(\Sigma_\star\)、\(Z\)、\(\Sigma_{\rm SFR}\) 外，增加 \(\Sigma_{\rm H_2}\) | 总 \(M_\star\)、总 SFR | 对区分“质量项”与“气体项”尤其有力 | 不是纯 survey，样本较小 | [〔28〕](https://arxiv.org/pdf/2210.03755) |
| IllustrisTNG / TNG50 | 宇宙学流体模拟 | 1 kpc 级 \(\Sigma_\star\)、\(\Sigma_{\rm SFR}\)、\(Z\)、3D 半径信息 | 总 \(M_\star\)、SFR、\(M_{\rm halo}\)、merger tree | 可直接访问 halo 与形成史，适合因果解释与同口径 mock | 子网格反馈与金属输运实现会影响 rFMR | [〔29〕](https://www.tng-project.org/data/) |
| EAGLE | 宇宙学流体模拟 | 1 kpc spaxel 级 rMZR/rSFMS 可直接测 | 总 \(M_\star\)、SFR、\(M_{\rm halo}\)、age、gas fraction | 对非局部化学输运、红移演化与环境很有解释力 | 与部分观测的 host-mass 或 SFR 依赖并不总一致 | [〔30〕](https://icc.dur.ac.uk/Eagle/database.php) |

### 哪些数据列是最低必要集合

若目标是推导“显式含总恒星质量”的 rMZR/rFMR，最低必要数据列并不复杂，但一定要覆盖**一级局部变量**与**二级整体变量**。

| 类别 | 最低必要列 |
|---|---|
| 标识与几何 | galaxy ID，spaxel/bin ID，RA/Dec 或像素坐标，redshift，距离换算，PSF，\(R_e\)，轴比 \(b/a\)，位置角 PA |
| 局部量 | \(\log\Sigma_\star\) 及误差，\(12+\log({\rm O/H})\) 及误差，\(\log\Sigma_{\rm SFR}\) 及误差，去投影半径 \(R/R_e\)，连续谱 S/N，主要发射线 S/N，BPT/WHAN/DIG/AGN mask |
| 整体量 | \(\log M_\star^{\rm tot}\) 及误差，总 SFR 及误差，\(R_e\)，形态学类型，中心/卫星标签，环境密度，若可得则 \(M_{\rm halo}\) |
| 可选增强列 | 全局或局部分子气体质量、HI 质量、动力学质量、\(M_\star/R_e\)、恒星年龄、恒星金属丰度、merger 历史指标 |

这些列在 MaNGA/CALIFA/SAMI 的官方数据产品与 value-added catalog、PHANGS-MUSE 公开产品以及 TNG/EAGLE 公共数据库中原则上都可获得或派生。[〔31〕](https://outerspace.stsci.edu/spaces/SDSS/pages/276037783/MaNGA%2BData%2BProducts)

## 候选函数形式与统计耦合

### 我对“是否以及如何加入总恒星质量”的直接回答

如果你的目标是推导一个可用于本地 IFU 数据的 rMZR/rFMR，我的直接建议是：

\[
\textbf{先把 }M_{\star}^{\rm tot}\textbf{ 当作二级固定效应加入，}
\]
\[
\textbf{再检验它是否还应调制局部斜率或 turnover。}
\]

原因是现有文献最一致的部分是：**局部 \(\Sigma_\star\) 仍是首要自变量**；而最不一致的部分恰恰是：**余下的残差究竟更多由 SFR、半径、总质量还是势阱解释。** 这意味着一个稳健模型不该先验地押注某个唯一次级变量，而应让这些变量在同一个分层框架里竞争。[〔32〕](https://arxiv.org/abs/1609.01740)

### 候选函数形式

下面给出三个候选模型；前两个满足你要求的“至少两个显式含总恒星质量的函数形式”，第三个是便于跨 survey 对比的压缩型备选。

先定义记号：
\[
x_{ij}=\log\Sigma_{\star,ij},\quad
y_{ij}=\log\Sigma_{{\rm SFR},ij},\quad
m_j=\log M_{\star,j}^{\rm tot}-10,\quad
\rho_{ij}=\log(R_{ij}/R_{e,j}).
\]

#### 候选模型一

\[
Z_{ij}=\beta_0+\beta_1 x_{ij}+\beta_2 x_{ij}^2+\beta_3 y_{ij}+\beta_4 m_j+\beta_5 x_{ij}m_j+\beta_6 \rho_{ij}+u_j+\epsilon_{ij},
\]
其中
\[
u_j\sim\mathcal N(0,\sigma_{\rm gal}^2),\qquad
\epsilon_{ij}\sim\mathcal N\!\big(0,\sigma_{\rm int}^2+\sigma_{Z,ij}^2\big).
\]

这个模型的直觉非常清楚。\(\beta_4\) 是“固定局部 \(\Sigma_\star\) 与 \(\Sigma_{\rm SFR}\) 后，总恒星质量是否整体抬高/压低局部金属丰度”；\(\beta_5\) 是“rMZR 斜率是否随宿主总质量而变”；\(\beta_6\) 则允许半径捕获 Boardman 等指出的额外信息。若令 \(\beta_3=0\)，它就是“含总质量项的改写 rMZR”；保留 \(\beta_3\) 时，就是“含总质量项的改写 rFMR”。该写法最适合用 mixed-effects 或 PyMC 分层模型来做。[〔33〕](https://www.statsmodels.org/stable/mixed_linear.html)

#### 候选模型二

\[
Z_{ij}=Z_{\rm sat}(m_j)-\log_{10}\!\left[1+\left(\frac{\Sigma_0(m_j)}{\Sigma_{\star,ij}}\right)^\gamma\right]-\eta\,y_{ij}+\xi\,\rho_{ij}+\epsilon_{ij},
\]
并设
\[
Z_{\rm sat}(m_j)=z_0+z_1 m_j,\qquad
\log\Sigma_0(m_j)=s_0+s_1 m_j.
\]

这个模型更接近很多 rMZR 图像上“低 \(\Sigma_\star\) 上升、高 \(\Sigma_\star\) 饱和”的形状。参数意义也有很清晰的物理解释：\(z_1\) 表示大质量宿主是否具有更高的局部饱和金属丰度；\(s_1\) 表示 turnover 所在的 \(\Sigma_\star\) 是否随宿主总质量系统漂移；\(\gamma\) 决定曲率；\(\eta\) 捕获 rFMR 型的 SFR 稀释项；\(\xi\) 用来吸收半径/径向混合效应。若未来你发现“加入 \(M_\star/R_e\) 比加入 \(M_\star\) 更优”，只需把 \(m_j\) 改为相应的势阱变量即可。这个形式尤其适合与 TNG/EAGLE 中的饱和/turnover 结果对照。[〔34〕](https://arxiv.org/abs/1812.06984)

#### 候选模型三

\[
\mu_{\alpha,\beta,ij}=x_{ij}-\alpha y_{ij}+\beta m_j,
\]
\[
Z_{ij}=p_0+p_1\mu_{\alpha,\beta,ij}+p_2\mu_{\alpha,\beta,ij}^2+\epsilon_{ij}.
\]

这是受全球 FMR 的 \(\mu_{0.32}\) 投影启发的 resolved 版本。它的优点是紧凑、易比较、适合 survey-to-survey transfer；缺点是物理可解释性不如前两个模型，而且把 \(\Sigma_\star\)、\(\Sigma_{\rm SFR}\)、\(M_\star^{\rm tot}\) 压缩到一个轴后，互作用项会被“藏”起来。因此，我会把它当作**经验压缩模型**，而不是首选的物理模型。[〔35〕](https://arxiv.org/abs/1005.0006)

### 候选模型比较

| 模型 | 方程特征 | 总恒星质量怎样进入 | 优点 | 缺点 |
|---|---|---|---|---|
| 加性–交互多层模型 | 多项式/交互 + 随机截距 | 既可加到截距，也可通过 \(x\times m\) 改变局部斜率 | 最可解释；最适合检验“是否需要总质量项” | 曲线饱和形状不够自然 |
| 质量调制的饱和模型 | 上升后 flatten 的非线性 rMZR | 改变 \(Z_{\rm sat}\) 与 turnover \(\Sigma_0\) | 贴近 rMZR 的经验形状；物理直觉好 | 非线性优化更难；先验更重要 |
| \(\mu_{\alpha,\beta}\) 投影模型 | 压缩三变量到单轴 | 线性加到综合投影变量 | 最便于跨数据集比较 | 物理分解性弱，不利于因果解释 |

上述三个模型不是凭空杜撰，而是分别受 resolved \(\Sigma_\star\)-\(Z\) 关系、全球 FMR 的投影写法、以及模拟中常见的 saturation/turnover 形状启发而来。[〔36〕](https://arxiv.org/abs/1609.01740)

### 哪些统计方法最适合耦合局部项与整体项

**分层/多层模型**是首选，因为 spaxel 明显嵌套在 galaxy 内部，且同一星系内部数据相关性很强。`statsmodels` 的 `MixedLM` 可用于快速频率学派原型；PyMC 更适合把测量误差、intrinsic scatter 和随机斜率一并纳入。[〔37〕](https://www.statsmodels.org/stable/mixed_linear.html)

**偏相关、随机森林与条件依赖**最适合做变量筛选与稳健性检查。Baker 等以及 Sánchez-Menguiano 等都使用了偏相关或随机森林来评价金属丰度与局部/整体属性的相对重要性。对你这个问题，这一步很关键：在正式写解析式之前，先看在控制 \(\Sigma_\star\)、\(R/R_e\) 后，\(M_\star^{\rm tot}\) 是否仍保留稳定的边际信息。随后再用 partial dependence plot、ICE 或 permutation importance 验证 \(M_\star^{\rm tot}\) 在非线性模型中的真实贡献。[〔38〕](https://api.repository.cam.ac.uk/server/api/core/bitstreams/017dc925-87c7-4ff3-b043-23b98df92ad6/content)

**PCA**可以帮助处理 \(M_\star\)、总 SFR、\(R_e\)、\(M_\star/R_e\)、halo mass 等强共线整体变量，但它更适合作为探索工具，而不是最终物理回归的替代方案。原因在于 PCA 会旋转变量轴，压缩了可解释性。[〔39〕](https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html)

**因果推断**不应被过度许诺，但值得引入，尤其在你要回答“总恒星质量是直接效应，还是势阱/半径/环境的代理变量”时。最自然的做法是画出 DAG，把 \(M_\star^{\rm tot}\)、\(R_e\)、\(M_{\rm halo}\)、环境、\(\Sigma_\star\)、\(\Sigma_{\rm SFR}\) 与 \(Z_{\rm loc}\) 的方向关系明确写出来，然后用 DoWhy 这类框架做可识别性与鲁棒性检查。观测数据不太可能给出强因果结论，但它至少能防止你把“代理变量的预测力”误读成“直接机制”。[〔40〕](https://www.pywhy.org/dowhy/)

## 实施流程与诊断图

### 推荐的推导与拟合流程

如果真正开始做数据分析，我建议按下列顺序推进，而不是一上来直接拟合最终模型。

首先，统一金属丰度与总恒星质量的定义。气相金属丰度标定不同会改变零点，甚至会影响次级依赖的显著性；因此跨 survey 比较时必须使用同一 calibrator，或者在模型中显式加入 calibrator-level offset。Califa 与 MaNGA 的整体 MZR 工作都强调了不同丰度标定在形状相近但零点不同这一事实。[〔41〕](https://academic.oup.com/mnras/article/469/2/2121/3098186)

其次，构造只包含**星形成主导区域**的局部样本，并清理 DIG/AGN/shock 污染。MaNGA DAP 与各 survey 的发射线产品可以提供相应的质量掩码与谱线测量基础。实践上，常用的是主要诊断线达到最小 S/N，并用 BPT/WHAN 与 H\(\alpha\) EW 去掉非 H II 主导区域；具体阈值应与你采用的金属丰度标定和 survey PSF 一起调优，而不是机械复用别人的 cut。[〔42〕](https://www.sdss4.org/dr17/manga/manga-analysis-pipeline/)

再次，先拟合**基线 rMZR**，然后只看残差。也就是说，先用
\[
Z=f(\Sigma_\star)
\]
或者
\[
Z=f(\Sigma_\star,R/R_e)
\]
得到 \(\Delta Z\)，再问 \(\Delta Z\) 是否与 \(M_\star^{\rm tot}\) 还有偏相关。这样做的好处是，把“总质量是否重要”变成一个更干净的假设检验：如果 \(\Delta Z\) 在控制局部项后仍随 \(M_\star^{\rm tot}\) 系统漂移，那么把总质量写进最终函数形式才有必要。Baker、Boardman 与相关 MaNGA 工作都可以看作在做这个思想上的扩展。[〔43〕](https://api.repository.cam.ac.uk/server/api/core/bitstreams/017dc925-87c7-4ff3-b043-23b98df92ad6/content)

然后，再拟合扩展 rMZR/rFMR，并做多套模型比较：只加 \(M_\star^{\rm tot}\)、只加 \(R_e\) 或 \(M_\star/R_e\)、同时加 \(M_\star^{\rm tot}\) 与 \(\Sigma_{\rm SFR}\)、以及更完整的多层模型。MaNGA 最新文献对 \(M_\star\) 与势阱变量谁更 fundamental 仍有分歧，所以这一轮比较必不可少。[〔44〕](https://arxiv.org/abs/2303.08145)

最后，用同一套管线在 TNG50 与 EAGLE 的 mock maps 上重跑。一旦你发现观测里 \(M_\star^{\rm tot}\) 系数稳定为正，而 TNG50 的 rMZR 近似对 host mass 独立，那么这个不一致本身就具有物理信息：它可能来自模拟中的金属输运/反馈实现，也可能来自观测中的 DIG、样本选择或金属标定系统学。[〔45〕](https://arxiv.org/abs/2501.18687)

```mermaid
flowchart TD
    A[读取 survey 或 simulation 数据] --> B[统一 IMF 总 M_* 与金属丰度标定]
    B --> C[进行 S/N 与 DIG AGN 质量切]
    C --> D[构造局部表: Σ_* Σ_SFR Z R/Re]
    D --> E[拟合基线 rMZR]
    E --> F[检查 ΔZ 与 M_*^tot 的偏相关]
    F --> G[拟合扩展 rMZR/rFMR 多层模型]
    G --> H[与 M_*/Re 或 M_halo 备选模型比较]
    H --> I[按 galaxy 分组交叉验证]
    I --> J[用 AIC BIC 或 WAIC PSIS-LOO 选模]
    J --> K[残差图 PDP 后验预测检验]
    K --> L[在 TNG/EAGLE mock 上同口径复现]
```

### 模型选择与测量误差

对频率学派版本，AIC/BIC 适合快速比较非贝叶斯模型；对贝叶斯版本，PSIS-LOO 与 WAIC 更适合比较预测性能，尤其当你引入层级结构、弱信息先验和 error-in-variables 后。Vehtari 等给出了 WAIC/LOO 的标准框架，Watanabe 给出了 WAIC 的理论基础，Schwarz 给出了 BIC 的经典来源。[〔46〕](https://arxiv.org/abs/1507.04544)

对这个问题，**最重要的实践细节**是：交叉验证应该按 galaxy 分组，而不是按独立 spaxel 随机切分。因为同一星系内部的 spaxel 在几何、PSF、形成史与系统学上高度相关；若随机切分，很容易把同一星系的“近邻信息”泄漏到训练与测试两边，夸大模型效果。虽然这是一个方法学建议，但它与分层数据的基本结构完全一致，也与交叉验证理论强调“按依赖单元切分”的精神一致。[〔47〕](https://www.statsmodels.org/stable/mixed_linear.html)

测量误差方面，最好使用**latent-variable** 写法：把观测到的 \(\Sigma_\star\)、\(\Sigma_{\rm SFR}\)、\(M_\star^{\rm tot}\)、\(Z\) 看作带误差的观测值，而把“真实值”作为潜变量。在 PyMC 中这非常自然；若只做经典拟合，至少应使用 errors-in-both-axes 的方法。SciPy 传统上提供 ODR，但 2025–2026 的官方文档已经提示 `scipy.odr` 正进入弃用路径，因此若你的环境较新，更推荐直接用贝叶斯 latent model，或者改用独立的 ODRPACK 封装。[〔48〕](https://www.pymc.io/)

### 如果总恒星质量真的重要，残差里会出现什么信号

以下诊断最直接，也最能回答你的原问题。

| 预期信号 | 物理/统计解释 | 建议图形 |
|---|---|---|
| 基线 rMZR 残差 \(\Delta Z\) 与 \(\log M_\star^{\rm tot}\) 单调正相关 | 固定局部 \(\Sigma_\star\) 后，大质量宿主整体更富金属 | \(\Delta Z\)–\(\log M_\star^{\rm tot}\) 散点 + 分箱中位数 |
| 在低 \(\Sigma_\star\) 或外盘，\(\Delta Z\)–\(M_\star^{\rm tot}\) 相关更强 | 外盘更多受全局供气/势阱/回收影响 | 二维热图：\(\Delta Z\) 在 \((\Sigma_\star, M_\star^{\rm tot})\) 平面上的分布 |
| 不同 \(M_\star^{\rm tot}\) 分组的 rMZR 呈“扇形”而非平行平移 | 总质量不仅改截距，还改局部斜率/turnover | 分质量箱绘制多条 rMZR 中位曲线 |
| 加入 \(M_\star^{\rm tot}\) 后 \(\Sigma_{\rm SFR}\) 项显著减弱 | 先前的 rFMR 可能部分吸收了 host-level mass 信息 | 比较含/不含 \(M_\star^{\rm tot}\) 的 \(\beta_{\Sigma_{\rm SFR}}\) 后验或置信区间 |
| random intercept / random slope 与 \(M_\star^{\rm tot}\) 强相关 | 最适合用分层模型表达，而不是简单平面 | BLUP/posterior means 与 \(\log M_\star^{\rm tot}\) 的关系图 |
| 观测中强相关、TNG50 中近乎无相关 | 暗示模拟的金属输运/反馈或 mock 处理仍有张力 | 观测–模拟并排 residual distribution/pdp |

这些图不只是“好看”，而是直接对应你是否要把 \(M_\star^{\rm tot}\) 写进最终方程的判据。尤其推荐两张图：一张是 **baseline \(\Delta Z\) vs \(M_\star^{\rm tot}\)**，另一张是 **partial dependence of \(M_\star^{\rm tot}\)**。后一张对于非线性模型尤其关键，`scikit-learn` 已提供官方支持。[〔49〕](https://scikit-learn.org/stable/modules/partial_dependence.html)

### 复现性实现建议

若用 Python 实现，我建议把工具分工明确化。`astropy` 负责天文学 I/O、单位、坐标与宇宙学换算；`scipy` 负责数值优化与基础回归；`emcee` 适合“黑箱 likelihood + 中等维度参数空间”的 MCMC；`PyMC` 适合多层贝叶斯与 latent-variable error model；`statsmodels` 适合快速 MixedLM 原型；`scikit-learn` 适合随机森林、PCA、PDP 和 permutation importance。[〔50〕](https://www.astropy.org/)

一个可复现的最小 workflow 可以写成：先从 survey 官方产品或模拟数据库读取 object-level 和 spaxel-level 表；统一 IMF、金属标定和总质量定义；做质量切与掩码；生成局部 DataFrame；拟合基线 rMZR；输出 \(\Delta Z\) 与 \(M_\star^{\rm tot}\) 的偏相关和 grouped-CV 分数；再拟合扩展模型并比较 AIC/BIC/WAIC/LOO；最后输出残差图、PDP、posterior predictive maps，以及观测–模拟对照图。这样做的优点是，你最终报告里的每一步都能对应到一份中间产物和一张诊断图。[〔51〕](https://arxiv.org/abs/1507.04544)

## 结论与局限

就你最关心的“**是否**以及**如何**把星系总性质，特别是总恒星质量，纳入 rMZR/rFMR 的推导与最终函数形式”而言，我的结论是明确的。

**是否要纳入：要。** 现有 resolved 文献已经足够表明，局部 \(\Sigma_\star\) 是第一主因，但并不总是充分条件；在更扩展的盘、更低质量的 host、半径更大的区域，以及把局部和整体变量放在同一统计模型里竞争时，局部金属丰度对整体质量或其他整体结构量保留了显著信息。[〔52〕](https://arxiv.org/abs/1609.01740)

**怎样纳入：作为二级调制项，而不是替代局部项。** 最推荐的写法是多层模型，把 \(M_\star^{\rm tot}\) 作为固定效应加到局部关系的截距与交互项里；若你更偏好形状上贴近观测图像的经验式，则使用“总质量调制的饱和 rMZR”模型。若你的目标是跨 survey 或与高红移/模拟做快速对比，则可以使用 \(\mu_{\alpha,\beta}\) 投影版本作为压缩表达。[〔53〕](https://www.statsmodels.org/stable/mixed_linear.html)

**对 rFMR 的态度要比对 rMZR 更保守。** 在 resolved 尺度上，SFR 项的文献结论并不统一，因此最终形式不应是“固定含 \(\Sigma_{\rm SFR}\)”，而应是“令 \(M_\star^{\rm tot}\)、\(\Sigma_{\rm SFR}\)、\(R/R_e\) 共同竞争，再用 LOO/WAIC 与 grouped-CV 判定保留哪些项”。如果你只保留一个全局项，我会优先测试 \(M_\star^{\rm tot}\)；如果允许两个整体项并行竞争，我会同时测试 \(M_\star^{\rm tot}\) 与 \(M_\star/R_e\)。[〔54〕](https://arxiv.org/pdf/2210.03755)

仍需保留的局限和开放问题有四个。首先，**总恒星质量的测量方式**在不同 survey 中并不统一，SED、光谱拟合和不同 IMF 之间的系统偏差会污染 host-level 项。其次，**金属丰度标定**会改变零点，且可能改变你对第二变量显著性的判断。第三，**“总恒星质量 vs 总势阱”谁更 fundamental** 在 MaNGA 最新文献中仍未完全定论。第四，**halo mass** 虽然在物理上重要，但在很多 IFU 样本中并不能为所有星系稳健获得，因此更适合作为增强项或第三层随机效应，而不是默认主模型的必选自变量。[〔55〕](https://academic.oup.com/mnras/article/469/2/2121/3098186)

如果要把报告压缩成一句可执行的研究建议，那就是：**以 \(\Sigma_\star\) 为核心局部项，以 \(M_\star^{\rm tot}\) 为首选 host-level 调制项，以 \(R/R_e\) 和 \(M_\star/R_e\) 为关键竞争变量，用分层模型、按 galaxy 分组的预测检验和观测–模拟同口径对照，来决定“改写版 rMZR/rFMR”的最终函数形式。** 这既符合现有观测，也能最大限度保留物理可解释性。[〔56〕](https://arxiv.org/abs/1609.01740)
