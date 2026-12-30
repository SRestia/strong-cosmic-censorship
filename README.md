# OP56-025 · 强宇宙监督猜想
**Strong cosmic censorship · Christodoulou formulation · Open**

**原题未解决，研究暂时暂停。** 截至 2026-12-30，尚无完整证明候选，也没有达到原题要求的反例。最接近原题的正面结果是**近固定旋转次极端双端 Kerr 的条件性结论**。一般真空初值能否满足所需条件，仍是主要障碍。

**[项目难度 / Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　117.7 · 6-high**　不贴线 / Outside the boundary band · [OP56-025](#项目难度--difficulty-in-our-project)

**v1 旧评 / Earlier ratings**　**[项目难度 / Project difficulty](#项目难度--difficulty-in-our-project)　Layer 6-high**　·　GPT **117/120**　·　Claude **114/120**（2026-12-26）

> [!IMPORTANT]
> **欢迎任何人接着做 · Free to use and build on**
>
> 对本项目有权许可的内容，任何人都可为任何目的免费使用、复制、修改、分享、再发布并继续研究。**唯一条件是标明所依据的本项目已有进展**，让读者能区分沿用的工作和后续新增的贡献。署名格式不限。
>
> Everyone may freely use, copy, modify, share, redistribute and build on the material this project has the right to license, for any purpose. **The only condition is to credit the existing project work you rely on** so readers can distinguish it from subsequent contributions. No particular citation format is required.
>
> [完整许可 / Full license](LICENSE.md) · 第三方作品按各自许可处理。Third-party works retain their own terms.

**引用示例 / Suggested credit**

> 本文沿用 [OP56-025《强宇宙监督猜想》](https://github.com/SRestia/strong-cosmic-censorship)（2026-12-30）GPT A0 命题 8 的潮汐积分判据。本文新增〔填写贡献〕。
>
> We use the tidal-integral criterion in GPT A0, Proposition 8, from [OP56-025, Strong Cosmic Censorship](https://github.com/SRestia/strong-cosmic-censorship) (2026-12-30). Our contribution is [describe the new work].

[原题与项目约定](work/OP56-025-独立探索-20261230/题面与安排.md) · [文献核对](work/OP56-025-外部查新-20261230/查新报告.md) · [GPT 汇总](work/OP56-025-独立探索-20261230/A/汇总.md) · [Claude 收卷与更正](Claude/work/OP56-025-跨模型接力-20261230/状态.md) · [归约正本 §8](Claude/work/OP56-025-跨模型接力-20261230/R2/归约正本.md)

## 研究路线与贡献

[![强宇宙监督正面路线主观估分约 42/100。前人 11，GPT 16，Claude 15，未计入 58。双端近 Kerr 和寻找稳定裸奇点两条路线单列。](progress.svg)](progress.md)

**[逐项分值、引用与折算方法](progress.md)**　[放大条形图](progress.svg)　·　灰色为前人，暗绿为 GPT，橘色为 Claude。七项权重反映对这条路线的主观判断。约 42/100 不能解读成已证明原题的 42%。下面第 3 节的四项关键输入都还没有在原题范围内证完。

## 原题要求什么

题源是 [Dafermos–Luk §1.4.1，猜想 3，印刷页 21](https://arxiv.org/pdf/1710.01722#page=21)。原文未固定泛型所用的拓扑。本项目对四维真空 Einstein 方程采用以下约定。

- 对每个允许的光滑连通三流形，紧集外有有限个欧氏端，包括单端。记 $X_\sigma$ 为其上光滑、完备、渐近平坦的真空约束初值 $(h,K)$ 全空间。紧部取光滑拓扑。端上 $h-\delta$ 和 $K$ 的第 $j$ 阶导数分别为 $o(r^{-\sigma-j})$ 和 $o(r^{-1-\sigma-j})$，其中 $1/2 \lt \sigma \lt 1$，取全阶加权光滑拓扑。
- 要证明每个这样的空间里，在 **Baire 剩余集**上，最大整体双曲发展向未来和过去均不可真延拓。延拓指光滑等距开嵌入更大的连通时空，度量连续非退化，联络 $\Gamma\in L^2_{\mathrm{loc}}$。延拓外侧不要求满足真空方程。
- 要推翻它，只需在一个允许的完整初值空间中，证明某一时向可延拓的数据**非贫乏**。孤立例子、单纯稠密性或对称子空间里的开集都不够。

## 1　前人完成了什么

下表列出本项目实际使用或需要区分的结果。预印本按所引版本陈述，长篇分析的核查范围另列。

| 文献与位置 | 成果及适用范围 |
|---|---|
| [Dafermos–Luk，arXiv:1710.01722](https://arxiv.org/abs/1710.01722) | 在其近 Kerr 内区特征资料和衰减条件下证明 Cauchy 视界的连续稳定性。度量能连续延拓时，联络仍可能不平方可积。 |
| [Sbierski，命题 2.3](https://arxiv.org/abs/2208.07752) | 连续延拓的未来边界附近有局部 Lipschitz 图表示，给出分析出口的起点。它不提供无焦点光束或蓝移速率。 |
| [OpenAI 第 264 组，2026-09-23 预印本 P0，定义 1.1、定理 1.2](https://raw.githubusercontent.com/openai/math/main/preprints/Generic-Future-Inextendibility-with-Square-Integrable-Connection-Near-a-Fixed-Kerr-Spacetime-September-23-2026/paper.pdf#page=2) | 已提出固定旋转次极端双端 Kerr 桥附近的**未来**泛型不可延拓，门槛与本题相同。其相对背景的各阶权为 $1+j,2+j$，比本题拓扑强。§§3–7 的弱出口、有限波包及范畴反证方法在先。相关 [P2 预印本](https://github.com/openai/math/tree/main/preprints/Quantitative-Near-Kerr-Evolution-and-Generic-C2-Future-Inextendibility-September-23-2026) 提供本项目依赖的近 Kerr 演化估计。 |
| [Luk–Sbierski，arXiv:2604.04877v1](https://arxiv.org/abs/2604.04877v1) | 依赖视界上的定量上下界。Lipschitz 不可延拓本身不能排除本题的弱延拓。项目对引理 8.55 印出式的疑问见下文。 |
| [Yangcheng Li，2026-12-12 预印本，定理 4.2](https://doi.org/10.5281/zenodo.25110872) | 在特定 Luk 双分支奇异特征资料、两臂几乎处处剪切平方能量发散等条件下，排除未来 $C^0\cap W^{1,p}_{\mathrm{loc}}$ 延拓，其中 $1 \lt p\leq2$。一般初值是否形成这种边界仍要证明。 |

更多出处见 [12 月 27 日文献核对](work/OP56-025_强宇宙监督_全域查新_20261227.md)和[优先权记录](Claude/work/OP56-025-独立标准轮-20261226/优先权记录.md)。下面的“新增”只指相对项目旧稿的增量。

## 2　本项目完成了什么

这些是 GPT 和 Claude 的研究稿。**内部核对**只表示在注明范围内核过推导。**条件结果**保留所有列出的前提。**待核**表示还有推导或引用未核完。各稿均未据此认定为通过外部同行评审。

### GPT · 从真实延拓提取可检测的量

- **12 月 26–29 日。** [早期稿 §9 命题 11](work/l6h-v31-gpt42-20261226/OP56-025/汇总.md) 给出没有整体 Killing 初值的可延拓特例。[R16-A 定理 26](work/OP56-025-GPT标准轮-20261227/R16-A.md) 研究沿真实测地线的全曲率原函数。[28 日汇总 §§3–5](work/OP56-025-双组接力-20261228/数日研究汇总.md) 和 [29 日断点](work/OP56-025-攻克组-20261229/进展摘要.md) 进一步处理几何、通量及两份真空初值的比较。
- **12 月 30 日，必要条件。** [A0 §§29–31，命题 8、式 (45)–(48)](work/OP56-025-独立探索-20261230/A/A0.md) 单独提取后续需要的电潮汐量。若有未来弱延拓，就有正测度的初始标号，其单位类时自由落体在有限固有时 $T$ 内到达边界，沿平行正交架有下式。它限制的是曲率的时间原函数。

$$
\mathcal I_{ij}=\int_0^T\left|\int_0^s R(E_i,\dot\gamma,E_j,\dot\gamma)(t)\thinspace dt\right|^2\thinspace ds \lt \infty
\qquad (1\leq i,j\leq3).
$$

由此可以在初值空间中用可数个闭条件控制坏集。还要证明这些闭集没有内点。该步只需电部，见 [Claude 未2 §2.2](Claude/work/OP56-025-跨模型接力-20261230/R2/未2.md)。

- **12 月 30 日，扰动与接收。** [A0 §§39–49](work/OP56-025-独立探索-20261230/A/A0.md) 与 [A1](work/OP56-025-独立探索-20261230/A/A1.md) 构造满足真空约束的重叠脉冲，尝试在预先控制的窗口里检测单个接收者。覆盖整个尾部的版本只到稠密性。传播与状态计数仍待核。[A2 §§24–28](work/OP56-025-独立探索-20261230/A/A2.md) 给出受控交点与逆蓝移的积分限制。[D](work/OP56-025-独立探索-20261230/D/交接.md)、[E](work/OP56-025-独立探索-20261230/E/交接.md)、[F](work/OP56-025-独立探索-20261230/F/交接.md) 分别研究角向代价、入射控制及测地线取样。

### Claude · 近 Kerr 条件结果与一般情形的归约

- **早期结果的范围。** [六轮汇总 §§1–3](Claude/work/OP56-025-独立标准轮-20261226/汇总.md) 的定理 A 在另一初值空间 $\mathcal Y$ 得到可见边界零测，剩余性不能直接移回 $X_\sigma$。[P16 §6](Claude/work/OP56-025-独立标准轮-20261226/P16.md) 保留条件，未证标准空间中的一般可见边界零测。
- **最强的局部候选。** [卯5 §9](Claude/work/OP56-025-跨模型接力-20261230/R2/卯5.md) 和[申3 §6](Claude/work/OP56-025-跨模型接力-20261230/R2/申3.md) 给出如下条件结论。固定 $0 \lt |a| \lt M$ 和任一 $1/2 \lt \sigma \lt 1$，在 $\mathbb R\times S^2$ 的双端 Kerr 桥附近，存在一个原拓扑中的非空开球，其中剩余多的资料在**两个时向**均不可弱延拓。它依赖 P2 §§3–8、命题 9.6、所引附录及项目内上游论证。[卯6 §§7–8](Claude/work/OP56-025-跨模型接力-20261230/R2/卯6.md) 列明待核部分。球外、单端和其他拓扑均未覆盖。
- **谁做了哪一步。** GPT [B5 §4](work/OP56-025-独立探索-20261230/B/B5.md) 先做了权重接近 1 的候选，[C1 §8](work/OP56-025-独立探索-20261230/C/C1.md) 已尝试全权重。Claude 复用 A0、A1 和 B5 §§1–2，在[卯2 定理 N](Claude/work/OP56-025-跨模型接力-20261230/R2/卯2.md) 把控制要求放到稠密的基准数据上，补入[两解比较的更正](Claude/work/OP56-025-跨模型接力-20261230/R2/丙2.md)和慢衰减尾部分析，合成上述候选。
- **可单独研究的新引理。** [壬18 定理 1 及稿首更正](Claude/work/OP56-025-跨模型接力-20261230/R2/壬18.md) 对 $V$ 不变的标量波模型作 Laplace 变换，利用热方程正性得到末端可测集合上按面积份额计的能量下界。需常初始剖面、非正膨胀、热方程唯一性等条件。精确 $V$ 不变真空背景的张量方程可分量处理，见[戌12](Claude/work/OP56-025-跨模型接力-20261230/R2/戌12.md)。

### 撤回与更正

| 旧说法 | 现行判断 |
|---|---|
| Claude 的边界与倾斜引理 | [H16 §18](Claude/work/OP56-025-独立标准轮-20261226/H16.md) 撤回定理 33。[M3](Claude/work/OP56-025-独立标准轮-20261226/M3.md) 引理 2、定理 3、推论 4 被 [GPT R1-C §1](work/OP56-025-GPT标准轮-20261227/R1-C.md) 推翻。[M19 命题 2](Claude/work/OP56-025-独立标准轮-20261226/M19核.md) 控制的参考参数不同，不能删去所需倾斜假设。 |
| GPT 的体元、倾角和发射比较 | [29 日更正表](work/OP56-025-攻克组-20261229/进展摘要.md) 记录 001 体元修正和 002 引理 28、推论 29 撤回。[004 §39 式 (146)](work/OP56-025-攻克组-20261229/004/R06-真输入.md) 的接收反序可全部来自外部短带，不能据此推出末端发散。 |
| 12 月 30 日的传播与慢类推论 | [巳2](Claude/work/OP56-025-跨模型接力-20261230/R2/巳2.md) 指出丁的 R2 定理 4、6 漏项，已作废。[寅11](Claude/work/OP56-025-跨模型接力-20261230/R2/寅11.md) 否定了用中心线控制整个波包的原步骤。[壬19](Claude/work/OP56-025-跨模型接力-20261230/R2/壬19.md) 撤回偏振抽屉论证，回路旋转控制仍是假设。 |
| 外部文献的使用 | [GPT E 主稿 §五](work/OP56-025-独立探索-20261230/E/E主稿.md) 对 Luk–Sbierski v1 引理 8.55 的印出式给出角平均抵消例。异议限于该步。项目改用其前的中间估计，对该文主定理不作否定判断。 |

## 3　最难的障碍在哪里

**缺的是从一般真空初值到可控出口的推论。** 只要有一小片边界可以延拓，就足以破坏不可延拓性。即使把近 Kerr 的外部输入全部接受，也不能保证每个初值开集都能产生可用的入射光束和足够强的蓝移。

[归约正本 §8 推论 T′](Claude/work/OP56-025-跨模型接力-20261230/R2/归约正本.md) 把这条路线拆为四项输入。四项都没有在原题范围内证完，也不要求其他证明必须走这条路线。

| 障碍 | 为什么已有估计还不够 |
|---|---|
| I　过去只触及紧初始区域 (C*) | 一条轨道的因果过去若只落在初片的紧区域内，再远的扰动也影响不到它。需证明紧区域上的稠密排除条件，或构造稳定的可见真空奇点。 |
| II　慢蓝移 (EK) | 对从远端可见的好轨道，令 $R$ 为发射半径，用 $\nu=dR/ds$ 表示实收频移。有限剩余寿命给出 $\int^\infty dR/\nu \lt \infty$。它排除最终 $\nu\leq CR$，却容许 $\nu\asymp R^2$。这点增益未必足以抵消任意有限阶初值小量的代价。 |
| III　快蓝移的覆盖 (Cov) | 频移很大时，还要在足够多的数据与轨道上找到可用的角片、窗口和传播控制。几乎处处无割不保证邻近光束有足够宽度。焦散、折痕和稀疏回返都会影响配对。 |
| IV　从标量波到真空张量 | 一般真空解沿一个方向冻结系数后，所得背景未必仍是真空。截面曲率和联络的累计旋转可能破坏正性。还须估计模型解与真实扰动之差。[辛16](Claude/work/OP56-025-跨模型接力-20261230/R2/辛16.md) 第 3 步及[戊25 定理 V](Claude/work/OP56-025-跨模型接力-20261230/R2/戊25.md) 仍待补证。 |

## 4　为什么暂停，何时值得重启

本项目目前没有找到能从一般光滑真空初值推出上述控制的新方法。继续改进已假定存在的局部光束上的估计，仍不足以说明这种光束在需要的地方存在。出现以下任一进展，就值得重启相应方向。

1. **紧区域的稳定性或不稳定性工具。** 证明 (C*) 要求的稠密排除，或找到符合[巳8 §7](Claude/work/OP56-025-跨模型接力-20261230/R2/巳8.md) 光滑非平坦、无困光、谱稳定及可见性条件的真空自相似解。后者可沿反向论证尝试构造可延拓开集。现有[精确例子](Claude/work/OP56-025-跨模型接力-20261230/R2/丑7.md) 有囚禁，尚不合格。
2. **慢类的长期动力学估计。** [丁22](Claude/work/OP56-025-跨模型接力-20261230/R2/丁22.md) 与[丁24](Claude/work/OP56-025-跨模型接力-20261230/R2/丁24.md) 记录了模型轨道离开后又返回的现象。可先严格判定循环解每周期的净增量，再控制从模型到真空演化的误差。数值试验未找到也未排除永久慢解。
3. **直接从弱延拓图得到定量覆盖。** 给出跨越焦散和回返后仍可用的光束宽度、角向导数代价与标号测度下界，或找到不依赖这类光束的新判据。
4. **真空张量的传播估计。** 可先在 pp 波背景检验[子22](Claude/work/OP56-025-跨模型接力-20261230/R2/子22.md) 的带权能量误差能否跨尺度求和，再处理弯曲截面、细尺度系数和联络旋转。[末次更正 §3](Claude/work/OP56-025-跨模型接力-20261230/状态.md) 给出公式和核查顺序。

## 项目难度 / Difficulty in our project

**[v2 · 2026-12-30](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)**　OP56-025 · **117.7 · 6-high**，不贴线，非虚值。Claude 114.2，GPT 121.1。两方分数分别保留，单方超过 120 不足以进入虚值区。紧 Cauchy 面版本 Q0502 单独评分。

The [v2 catalogue](https://github.com/SRestia/ai-for-math-research/blob/main/catalog/scores-v2.md) rates the full asymptotically flat vacuum problem at **117.7 · 6-high**, outside the two-point boundary band. This project estimate leaves the conjecture open. The compact Cauchy surface problem has its own record, Q0502.

### v1 原始评级与分档 / Original ratings and scale

下列旧评及早期研究记录沿用 v1。两版不能直接换算。The ratings below use v1 and cannot be compared numerically with v2.

**Layer 6-high（114–120）**。评分针对 Christodoulou 表述的完整原题。要在一般、无对称限制的渐近平坦真空初值上判断泛型不可延拓性，包括单端坍缩的情形。需要处理的延拓允许度量连续非退化、联络仅局部平方可积。近 Kerr 或特征初值下的局部结论只覆盖其中一部分。

| 评分记录 | 历史难度 | 评分范围 |
|---|---:|---|
| [12 月 24 日题表](https://github.com/SRestia/ai-for-math-research/blob/fad398bbd5c56c1dfb1dac96b47483407a8341be/catalog/layer-6.md?plain=1#L41) | 118/120 | 当时的选题分，保留作历史记录 |
| [12 月 26 日 GPT 复评](https://github.com/SRestia/ai-for-math-research/blob/main/docs/archive.md#强宇宙监督猜想) | **117/120** | 52 题复评中的第 52 题。综合考虑一般初值的演化、内部奇性和弱正则性门槛 |
| [12 月 26 日 Claude 独立复评](Claude/work/OP56-025-独立复评-20261226/复评.md) | **114/120** | 估计区间 108–118。计入一般大初值的困难，未要求证明完整的黑洞终态分类 |

原文没有指定泛型拓扑。Claude 复评时用加权 Sobolev 拓扑和开稠密集，后续研究采用上文所述的加权光滑拓扑和 Baire 剩余集。两份复评分别保留。分数是项目的主观估计，前人已完成多少、可用工具和实际用时都不改变历史难度。剩余障碍和证明验收另记。

**Both assessments place the full Christodoulou conjecture in layer 6-high.** GPT gave **117/120** and Claude **114/120**. The source leaves the topology for genericity open. We keep the estimates separate and state the convention used in the research above. The scores refer to the difficulty of the full problem before a solution. The conjecture remains open.

| 层级 / Layer | 分数 / Score | 参照 / Examples |
|---|---|---|
| 1 | 1–20 | 课程习题 · Textbook exercises |
| 2 | 21–40 | 竞赛题 · Olympiad problems |
| 3 | 41–47 / 48–53 / 54–60 | 期刊问题栏 · Journal problem columns |
| 4 | 61–67 / 68–73 / 74–80 | 10 阶射影平面的不存在性 · Nonexistence of a projective plane of order 10 |
| 5 | 81–87 / 88–93 / 94–100 | 四色定理 · Four colour theorem |
| 6 | 101–107 / 108–113 / **114–120** | 黎曼猜想 · Riemann hypothesis |

第三层起，分数依次列出 low、medium、high。例子只用于说明尺度。[完整标尺 / Full scale](https://github.com/SRestia/ai-for-math-research#难度尺子与进度刻度)

## 续作索引

- **核近 Kerr 结果**可从[依赖与更正](Claude/work/OP56-025-跨模型接力-20261230/状态.md)第 1 节逆查。**研究一般情形**先读[申13 未核清单](Claude/work/OP56-025-跨模型接力-20261230/R2/申13.md)，再按正本 §8 选择一个缺口。
- **追溯早期推导**可查 [Claude 复评](Claude/work/OP56-025-独立复评-20261226/复评.md)、[六轮交接](Claude/work/OP56-025-独立标准轮-20261226/交接_GPT标准轮_20261227.md)、[第三份建议](Claude/work/OP56-025-给GPT的想法-20261227/第3份_给GPT的想法.md)、[GPT 27 日主稿](work/OP56-025-GPT标准轮-20261227/状态.md)、[独立发散](work/OP56-025-独立发散-20261227/第三批汇总.md)、[28 日两组交接](work/OP56-025-双组接力-20261228/共同交接.md)和 [29 日各组断点](work/OP56-025-攻克组-20261229/共同交接.md)。
- **档案范围**为本题 Markdown 研究稿、文献笔记及更正。R17、独立发散 R11 和两组 D07 是中断稿。文中提到的第三方文献原件、计算脚本和数值数据未收录。遇到旧稿与更正冲突，请以具体更正和所列假设为准。
