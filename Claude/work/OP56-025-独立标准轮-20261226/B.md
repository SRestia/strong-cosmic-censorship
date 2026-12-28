# 席 B：Cauchy 视界不稳定性的 Baire 泛型化（不用 Price 律下界）

## 0. 时间记录
- 准备始 2026-12-26 23:03:11；主攻始 23:11:33；主攻止 2026-12-27 00:11:44；有效分钟 60.2；异常：无工具中断；期间上下文自动压缩两次，时钟未停、未扣除，也没有空等。
- 23:56:35（主攻满 45 分钟）之后读了 A、C、D、E 稿的部分内容与 [O]；此前写成的是 §2–§7″.4。此后新增：§7″.5、§7″.6、§8 第 4 项与相应的先例说明，借用之处均已注明。

## 1. 一句话结论
原猜想未证明也未否定。最强结果（**定理 G**）：在"趋于次极端 Kerr（$0<|a|<M$）、只要求多项式衰减上界"的光滑事件视界特征数据空间（Polish）中，存在剩余集，其中每个数据的真空解在任何 $C^0$ 且 $\Gamma\in L^p_{loc}$（任意 $p>1$，含原题的 $p=2$）的延拓里，经 $\mathcal{CH}^+\cap\{u<u_f\}$ 到达的延拓边界点只构成三维零测集。不假设对称性、不假设 Price 律或任何瞬时下界，也不要求延拓满足 Einstein 方程。与 A 席命题 C 合并后（推论 G⁺），"零测集"加强为"没有端点处类时到达的边界点"。

其他结果：
- **定理 D、D″（几何判据）**：零边界片上剪切的弱 $L^p_V$ 爆破 ⇒ 该片对任何 $C^0\cap W^{1,p}_{loc}$ 延拓的边界贡献零测；D″ 给出线性的、检验函数与 $V$ 无关的必要条件，这是 Baire 论证能闭合的原因。**先例**：Y. Li, hexagon 2612.01346（2026-12）已对 Luk 的分岔弱零奇点类证明了 $C^0\cap W^{1,2}$ 不可延拓，用逐母线条件 $\int|\hat\chi|^2dV=\infty$。本席推导 D 时未知此文，后在 refs/ 中发现；判据部分的优先权归该文，两者假设形式不同（逐母线能量 / 弱平均）。
- **推论 D1**：2604.04877 Theorem 1.2 的数据也满足判据，把 $C^{0,1}_{loc}$ 结论提升到 $C^0\cap W^{1,p}_{loc}$（零测意义）。
- **定理 G′**（渐近平坦 Cauchy 数据，条件性）：在外部稳定性输入 (S)（固定低阶一致，稠密子集上逐点高阶）下，同样的泛型结论成立，不需要 Price 律下界、晚期展开或 b-正则性。对次极端旋转 Kerr 邻域内的 Cauchy 数据，(S) 预期由 2026 年的稳定性预印本给出，衔接未核。
- **先例（主攻约 45 分钟后由 A、E 席稿件得知）**：OpenAI 预印本 *Generic Future Inextendibility with Square-Integrable Connection Near a Fixed Kerr Spacetime*（2026-09-23，未经评审，下称 [O]）声称：固定 $0<|a|<M$，双端 Kerr 桥附近加权光滑拓扑中，有未来 $C^0\cap W^{1,2}_{loc}$ 延拓的初值为贫集。它同样用晚期波包加 Baire 纲、不用 Price 律。若成立，它在 $p=2$ 时包含下面的 G2，且不带条件 (S)；"用晚期小扰动证泛型性"这一思路的优先权归它。本稿 G、G′、G2 应视为独立推导、不同证明，**不是首创**。§7″.5 给出由 [O] 的背景包加本稿比较法得到的 $p<2$ 版本。
- **推论 G3、G3′**（条件性）：把 [O] 的背景包、波包实验与逐母线判据（Li hexagon:2612.01346）用两解比较法接起来，得到近 Kerr 双端泛型 $C^0\cap W^{1,p}_{loc}$ 未来不可延拓，$p>\frac43$（[O] 为 $p=2$；若波包振幅指数可任意小则 $p>1$，A 席命题 F 用另法得到同一结论）。
- **推论 G2**（条件性）：在 (S) 与 Dafermos–Luk 预告的 Theorem 3 下，双端旋转 Kerr 邻域内 Baire 泛型的光滑渐近平坦数据，其最大整体双曲发展作为 $C^0$、$\Gamma\in L^2_{loc}$ 时空未来不可延拓。
- **命题 E**：真空平面波反例，说明只要求"类时曲线有极限点"的逐曲线判据为假（要求端点处类时则为真，见推论 G⁺）。
- **定理 A、A⁺**：同一数据空间中的曲率/剪切加权爆破与泛型饱和（依赖 2604.04877 的精细结构），另得逐曲线的 $C^{0,1}_{loc}$ 不可延拓。
- **定理 B、B′、C**：线性模型（Cauchy 数据、入射脉冲、指数权阈值）与较弱的条件归约；C 已被 G′ 取代，保留作记录。
- 更正：2604.04877v1 的 **Lemma 8.55 按印刷陈述不成立**，§4、§7′.5 给出绕过它的论证。

## 2. 定义与约定

**三个延拓门槛**：(i) $C^0$ 且 $\Gamma\in L^2_{loc}$，即 $g\in C^0\cap W^{1,2}_{loc}$ 且非退化（原题）；(ii) 单纯 $C^0$（在 Kerr 附近为假，Dafermos–Luk）；(iii) $C^2$。定理 A 第 1 条配合 Sbierski 判据给出 $C^{0,1}_{loc}$ 级（逐曲线）的结论；定理 D、A⁺ 给出 (i) 级的结论，形式是延拓边界上的零测性。

**Kerr**：$0<|a|<M$，$\Delta=(r-r_+)(r-r_-)$，$\kappa_\pm=\frac{r_+-r_-}{2(r_\pm^2+a^2)}$（正值），$\Omega_+=\frac{a}{r_+^2+a^2}$，$\omega_-=\frac{a}{r_-^2+a^2}$。双零坐标 $(u,v,\theta_{CH})$（文献记 $\underline u=v$，归一化为 $v=\frac12(t+r_*)$，$v_+\approx 2v$），$V=-\frac1{2\kappa_-}e^{-2\kappa_-v}$，$V=0$ 为 $\mathcal{CH}^+$；$\Omega^2\sim e^{-2\kappa_-(u+v)}$。$E_4=\Omega^{-2}(\partial_v+b^A\partial_A)$ 在 $\mathcal{CH}^+$ 处正则，$\hat\chi$、$\alpha$ 对 $E_4$ 取。坐标、标架 $E_1,E_2$ 均按 2604.04877 §4.2.5、§8.3。本稿的 $\kappa_-$ 归一化与该文指数 $e^{2\kappa_-\underline u}$ 一致。

**特征数据空间 $\mathfrak X_{q_0}$**。固定 $(M,a)$、整数 $q_0\ge7$、$\varepsilon$ 小。考虑 2604.04877 §4.1 的事件视界规范下，$\mathcal H^+=[1,\infty)\times S^2$ 与 $\underline H_1=[0,s_f)\times S^2$ 上的光滑特征数据。令 $\mathfrak X_{q_0}$ 为满足下列条件的数据全体：对**一切** $q<q_0$、一切导数阶，(4.1) 与 (4.2) 的左端有限（即差量 $\tilde S$ 的加权 $L^2$ 权为 $v^{q-2}$，$R(e_4,m,e_4,m)$ 的权为 $v^{q}$），$\underline H_1$ 上各阶范数有限；并且对一个固定的 $q_*<q_0$（充分接近 $q_0$）与固定阶 $I_0$，(4.1)、(4.6) 的左端 $<\varepsilon$。以这些半范（取 $q_n\uparrow q_0$，可数个）赋拓扑。约束方程（沿两张零超曲面的零结构方程、角点相容条件）是闭条件，故不加小性时它是 Fréchet 空间的闭子集，$\mathfrak X_{q_0}$ 是其中的开集，所以是 **Polish 空间，Baire 定理适用**。这里**没有**任何下界假设，也没有 (4.4)、(4.5)。

**泛型** = 含一个剩余集（可数个稠密开集之交）。

## 3. 最强结果的陈述

**定理 A.** 设 $q_0\ge 7$ 为整数，$\varepsilon$ 充分小。存在剩余集 $\mathcal G\subset\mathfrak X_{q_0}$，使每个 $x\in\mathcal G$ 的解 $(\mathcal M_x,g_x)$ 满足：对 $\mathcal{CH}^+\cap\{u<u_f\}$ 的每个非空开子集 $W$，存在紧盒 $K=K_u\times K_{S^2}\subset W$ 与 $\hat\varepsilon>0$，使对所有满足 $\|\hat E_\mu-E_\mu\|_h\le\hat\varepsilon$（$\mu=1,2,4$）的连续向量场，

1. $\displaystyle\int_{-\delta_0}^0\Big|\int_{-\delta_0}^{V}\int_K\big(R(\hat E_4,\hat E_1,\hat E_4,\hat E_1)+iR(\hat E_4,\hat E_1,\hat E_4,\hat E_2)\big)\mathrm{vol}_g\Big|^pdV=\infty$，对一切 $p>1$；
2. （剪切）对一切满足 $|\mathfrak a-1|+|\mathfrak b|\le\hat\varepsilon$ 的可测 $\mathfrak a,\mathfrak b$，令 $s=\hat\chi(E_1,E_1)+i\hat\chi(E_1,E_2)$，则 $V\mapsto\int_K(\mathfrak a s+\mathfrak b\bar s)\,dud\theta$ 不属于 $L^p_V((-\delta_0,0))$，对一切 $p>1$。

3. （泛型饱和）上述平均剪切还满足 $\int^\infty v^{q_0}\big|\int_K\Omega^2(\mathfrak as+\mathfrak b\bar s)\big|^2dv=\infty$，即衰减率不优于空间所允许的 $q_0$。

因此（Sbierski 2409.18838 Theorem 3.14 与 Remark 3.18）对每个 $x\in\mathcal G$，不存在 $C^{0,1}_{loc}$ 延拓使某条仿射参数化、未来不可延的类时测地线经 $\mathcal{CH}^+\cap\{u<u_f\}$ 离开 $\mathcal M_x$。

**与原题的拼接**：第 2 条是带扰动系数的弱（平均）意义，其加强形式 (WB$_p$) 是 §7′ 定理 D 的输入；由此得到定理 A⁺（§7′.4）。

**主要结果（证明在 §7′、§7″）**：定理 D″（判据的线性形式）、**定理 G**（视界特征数据，剩余集，$C^0\cap W^{1,p}_{loc}$ 级，$p>1$）、**定理 G′**（Cauchy 数据，条件 (S)）。逻辑依赖：D → D″ → G、G′；G、G′ 不依赖 §4–§7。

**复核顺序建议.**
| 层级 | 陈述 | 依赖 |
|---|---|---|
| 自足 | 定理 D（§7′.2）、D″（§7″.1）、命题 E | 只用 Sbierski 边界图 |
| 引用已公开定理 | **定理 G**（§7″.2） | D″；Dafermos–Luk 与 2604.04877 的上界；Cauchy 稳定性 |
| 再加同轮 A 席命题 C | **推论 G⁺**（§7″.5） | 定理 G；A.md §3（本席核对过） |
| 条件性 | 定理 G′、推论 G2 | (S)；G2 另需 DL Theorem 3 |
| 条件性 | 推论 G3、G3′ | [O] 的背景包与波包实验；hexagon:2612.01346 Thm 4.1–4.2 或 A 席定理 A′；A 席命题 C |
| 概要 | 引理 8、命题 9 | 见各处 |

最值得挑错的三步：D 的步骤 2（母线留在图卡内）；G 的 (12)（长平板上脉冲输运的一致性）；G3′ 的 (3′)（两规范标签的匹配）。

**定理 B.** 设 $0<|a|<M$，$\Sigma$ 是穿过 $\mathcal H^+$ 的渐近平坦类空超曲面，内端 $r=r_1\in(r_-,r_+)$。令 $\mathcal E$ 为数据 $(\phi_0,\phi_1)\in C^\infty(\Sigma)^2$ 的 Fréchet 空间，半范取 $\sup r^{N}|\partial^k\cdot|$，(a) 对所有 $N,k$（Schwartz 型），或 (b) 固定 $N$、所有 $k$（可逐阶加 $r^k$ 与否均可，但见证明中的说明）。则存在剩余集 $\mathcal G\subset\mathcal E$，使 $\phi\in\mathcal G$ 对应的 $\Box_g\phi=0$ 的解对每个紧盒 $K\subset\mathcal{CH}^+\cap\{u<u_f\}$（$u_f$ 充分负）、每个 $p>1$ 满足 $\int_K\partial_V\phi\,dud\theta\notin L^p_V$。特别地 $\phi\notin W^{1,p}_{loc}$ 于该段 $\mathcal{CH}^+$ 的每一点附近。

**定理 C.** 见 §7（已被 G′ 取代）。

## 4. 核心引理，以及对 Luk–Sbierski Lemma 8.55 的更正

**该引理按印刷陈述为假。** v1（截至 2026-12-26 arXiv 仅此版）第 126 页称：$f,\partial_vf\in L^2_vL^\infty_y$，$\mathrm{Re}\,\mathfrak a-|\mathfrak b|\gtrsim1$，若 $\int_1^\infty|\int_K\int_1^ve^{\kappa v'}(\mathfrak af+\mathfrak b\bar f)dv'dy|^2e^{-\kappa v}dv<\infty$，则 $\int_K\int v^p|f|^2<\infty$ 对一切 $p$。反例：$\mathfrak a=1,\mathfrak b=0$，$f(v,y)=v^{-1}\ell(y)$，$\ell\not\equiv0$，$\int_K\ell=0$。左端为 $0$，而 $\int v^{p-2}dv=\infty$（$p\ge1$）。出错处是证明末行：$\bar f$ 依赖 $y$，不能移到 $\int_Kdy$ 之外。对 (4.39) 而言，绝对值在 $\int_K$ 之外，因此强范数爆破 (8.50) 不能直接给出 (4.39)。修复所需的额外信息是：$f$ 的主部在小盒上**同相**。这正是下面的做法。

记 $\|F\|_{q,T}^2=\int_1^Tv^q|F|^2dv$，$\|F\|_q=\|F\|_{q,\infty}$。

**引理 1.** 设 $\kappa>0,q\ge0$，$h\in C^1([1,\infty);\mathbb C)$ 有界，$|h'|\le C_0|h|+g_1$，$\|g_1\|_q\le C_1$，$\|h\|_q=\infty$。设
$$Y(v)=\int_1^ve^{-\kappa(v-v')}\big(h(v')+e(v')\big)dv'+\rho(v),\qquad |e|\le\eta|h|+G,\quad \|G\|_q+\|\rho\|_q\le C_1 .$$
存在**只依赖 $\kappa,q,C_0$** 的 $\eta_0>0$，使当 $\eta\le\eta_0$ 时 $\|Y\|_q=\infty$。并且 $\inf\|Y\|_{q,T}\to\infty$（$T\to\infty$），下确界取遍满足上述界（同一 $h,C_1$，$\eta\le\eta_0$）的 $(e,\rho)$，$(e,\rho)$ 可随 $T$ 变化。

*证明.* 以 $C$ 记只依赖 $\kappa,q,C_0$ 的常数，$C'$ 还可依赖 $C_1,\sup|h|$。令 $H(v)=\int_1^ve^{-\kappa(v-v')}h$，$H'+\kappa H=h$，$H$ 有界。与核 $e^{-\kappa s}1_{s>0}$ 的卷积在 $v^q$ 加权 $L^2([1,T])$ 上一致有界，因为 $(v/(v-s))^{q/2}\le(1+s)^{q/2}$。于是
$$\|Y-H\|_{q,T}\le C\eta\|h\|_{q,T}+C'.\tag{1}$$
又对 $T'\in[T,T+1]$，
$$\int_1^{T'}v^q|h|^2=\mathrm{Re}\int_1^{T'}v^q\bar h(H'+\kappa H)=\big[v^q\,\mathrm{Re}(\bar hH)\big]_1^{T'}-\mathrm{Re}\int_1^{T'}(v^q\bar h)'H+\kappa\,\mathrm{Re}\int_1^{T'}v^q\bar hH .$$
对 $T'$ 在 $[T,T+1]$ 上平均，边界项 $\le\int_T^{T+1}v^q|h||H|\le \|h\|_{q,T+1}\|H\|_{q,T+1}$，再用 $|h'|\le C_0|h|+g_1$，得
$$\|h\|_{q,T}^2\le (C\|h\|_{q,T+1}+C')\|H\|_{q,T+1}+C'.\tag{2}$$
若对某 $N$ 及任意大的 $T_*$ 有允许的 $(e,\rho)$（依赖 $T_*$）使 $\|Y\|_{q,T_*}\le N$，则由 (1) 对一切 $T\le T_*$ 有 $\|H\|_{q,T}\le N+C'+C\eta\|h\|_{q,T}$，代入 (2)，记 $m(T)=\|h\|_{q,T}^2$：$m(T)\le C_N+C\eta\,m(T+1)$，$T+1\le T_*$。取 $C\eta_0\le1/2$ 并迭代 $n$ 次，$m(T)\le2C_N+2^{-n}m(T+n)$。$h$ 有界故 $m$ 至多多项式增长；先令 $T_*\to\infty$ 再令 $n\to\infty$，得 $m(T)\le2C_N$ 对一切 $T$，与 $\|h\|_q=\infty$ 矛盾。$\square$

（用到 $\|h\|_{q,T+1}\|H\|_{q,T+1}\le C\eta\, m(T+1)+(N+C')m(T+1)^{1/2}$，后一项用 Young 吸收入 $\eta m(T+1)+C_{N}$。）

**引理 2（指数增益）.** 设 $|Y|\le C$，$p>1$，$\kappa>0$。若 $\|Y\|_q=\infty$ 对某个 $q$，则 $\int e^{\kappa(p-1)v}|Y|^pdv=\infty$，且 $\int_1^T$ 的下界只依赖 $\|Y\|_{q,T}$ 并随之趋于无穷。
*证明.* $1<p\le2$ 时 $v^q|Y|^2\le C^{2-p}v^q|Y|^p\le C'e^{\kappa(p-1)v}|Y|^p$。$p>2$ 时用 Hölder 与 $v^{q}e^{-2\kappa(p-1)v/p}\in L^{p/(p-2)}$。$\square$

应用时 $\kappa=2\kappa_-$，$dV=e^{-2\kappa_-v}dv$，$Y=e^{-2\kappa_-v}\times(\text{对 }E_4\text{ 归一化的量})$，因此 $\int|e^{2\kappa_-v}Y|^pdV=\int e^{2\kappa_-(p-1)v}|Y|^pdv$。


## 5. 定理 A 的证明

### 5.1 所有 $x\in\mathfrak X_{q_0}$ 共有的上界（引用）
以下只用 (4.1)、(4.2)、(4.6)，常数在 $\mathfrak X_{q_0}$ 上（$\varepsilon$ 球内）一致。来源：Dafermos–Luk 1710.01722 与 2604.04877 的 Theorem 4.35，Proposition 4.40、8.45、8.54，式 (8.20)–(8.22)、(8.60)、(8.61)。

- (F1) 解存在，延伸到 $\mathcal{CH}^+$；$\Omega^2_{CH}$、$\gamma_{CH}$ 在 $(u,V,\theta_{CH})$ 坐标下连续到 $V=0$，收敛速度一致（来自 $\int\sup|\Omega^2\chi|dv$ 的多项式尾估计）。
- (F2) $e_4'=\Omega^2E_4=\partial_v|_{u,\theta_{CH}}+O(e^{-2\kappa_-v})\partial_{\theta_{CH}}$（$u$ 在紧集内）。
- (F3) $\Gamma$ 之后 $\Omega^2(\beta,\rho,\sigma,\underline\beta,\underline\alpha)\in L^1_vL^\infty$；$\Omega^4\alpha$ 及其 $\nabla\!\!\!/,\ \nabla\!\!\!/_{e_4'}$ 导数有界；$\int_K\int v^{q}|\Omega^4\psi_H^2|^2dvdy<\infty$（$\psi_H\in\{\mathrm{tr}\chi,\hat\chi\}$，$q=q_0$，见 (8.53) 中项 I 的估计）。
- (F4) $E_1,E_2$ 的联络系数 $g(\nabla\!\!\!/_{E_A}E_B,E_C)$、$g(\nabla\!\!\!/_{e_4'}E_A,E_B)$ 有界；$\nabla\!\!\!/_{E_3}E_A$ 由 $\underline\chi$ 控制，后者及其角向导数在 $L^1_uL^\infty$ 中。

### 5.2 引理 3（带尾数据稠密）
固定 $m_0\in\{\pm1,\pm2\}$。记 $\mathfrak D\subset\mathfrak X_{q_0}$ 为如下数据的集合：存在 $R\ge 2,\delta\ne0$，使 $\mathcal H^+\cap\{v\ge2R\}$ 上共形度量为 Kerr 加 $\tau S$ 的（行列式归一化的）共形类，$\tau=\delta v^{-(q_0+1)/2}$，$S$ 是对称无迹张量，$S(m,m)=Y^{[2]}_{m_02}(\theta)e^{im_0\varphi_+}$。则 $\mathfrak D$ 在 $\mathfrak X_{q_0}$ 中稠密；且每个 $x\in\mathfrak D$ 满足 2604.04877 的 (4.1)–(4.6)（取 $q=q_0$），并且那里的 $\ell=2$ 发散只来自 $m=m_0$ 分量，其余分量在 $v^{q_0}$ 权下有限。

*证明.* 设 $X=\partial_v+\Omega_+\partial_{\varphi}$ 为 $\mathcal H^+$ 的母线场，$\nabla_XX=\kappa_+X$。$\mathcal H^+$ 上的自由数据是共形类 $[\gamma_v]$。写 $\gamma=\phi^2\hat\gamma$，$\det\hat\gamma=\det\gamma_{Kerr}$。Raychaudhuri 方程为
$$\phi''-\kappa_+\phi'=-\tfrac12|\hat\chi|^2\phi,\qquad |\hat\chi|^2=\tfrac14|\mathcal L_X\hat\gamma|^2_{\hat\gamma}.$$
要求趋于 Kerr，则 $\phi'(v)=\frac12\int_v^\infty e^{-\kappa_+(v'-v)}|\hat\chi|^2\phi\,dv'$，$\phi=1-\int_v^\infty\phi'$，由压缩映射唯一可解。挠率 $\zeta$ 的方程（$\mathcal L_X\zeta+\mathrm{tr}\chi\zeta=\mathrm{div}\hat\chi-\frac12\nabla\!\!\!/\mathrm{tr}\chi$）同样从 $v=\infty$ 的 Kerr 值积分。$\underline\chi$、$\underline\alpha$ 与各阶横截导数满足带红移因子的方程 $\mathcal L_X\Xi+j\kappa_+\Xi=\cdots$（$j\ge1$），从 $v=1$ 向前解；$\alpha,\beta,\rho,\sigma,\underline\beta$ 的横截导数由 $\nabla_3$ 型 Bianchi 方程代数地给出。

给定 $x_0\in\mathfrak X_{q_0}$，在 $v\in[R,2R]$ 上把 $\hat\gamma_{x_0}$ 用截断函数（导数 $O(R^{-k})$）过渡到 Kerr 加 $\delta\tau_1S$ 的共形类，$\tau_1=v^{-(q_0+1)/2}$；$\underline H_1$ 上保持自由数据（共形类、$S_{1}$ 处 $\underline\chi$ 的迹）不变，而沿 $\underline H_1$ 与 $\mathcal H^+$ 重解约束 ODE。对每个 $q<q'<q_0$，自由数据差在 $q$ 权下 $\lesssim R^{-(q'-q)/2}+|\delta|$；ODE 解的差由加权 Hardy 不等式（2604.04877 Lemma 7.52、7.53）控制，$S_1$ 上的量改变 $o(1)$，$\underline H_1$ 上由 ODE 连续依赖性也是 $o(1)$。$v$ 靠近 $1$ 处自由数据未变，角点相容性保持。令 $R\to\infty,\delta\to0$，得到收敛到 $x_0$ 的 $\mathfrak D$ 中序列。

再验 (4.2)–(4.5)。由 $\alpha=-(\mathcal L_X\chi-\kappa_+\chi-\chi\cdot\chi)$，$\chi=\frac12\mathcal L_X\gamma$，
$$\alpha(m,m)=-\tfrac12\Big[im_0\Omega_+(im_0\Omega_+-\kappa_+)\tau+(2im_0\Omega_+-\kappa_+)\tau'+\tau''\Big]Y^{[2]}_{m_02}e^{im_0\varphi_+}+O(\tau^2).\tag{3}$$
$m_0a\ne0$ 使首项系数非零。$\int v^{q_0}\tau^2=\infty$，而 $\int v^{q_0}(\tau'^2+\tau^4)dv<\infty$，故 (4.3) 成立，$\ell>2$、$m\neq m_0$ 与 $\partial_v$ 部分在 $v^{q_0}$ 权下有限，$q<q_0$ 时一切有限。对横截导数：$m_0a\neq0$ 时静态（$\omega=0$）Teukolsky 方程在 $r_+$ 的指标为 $0$ 与 $2+i\nu$（$\nu\ne0$ 实），故有在 $r_+$ 光滑的解 $R(r)Y^{[2]}_{m_02}e^{im_0\varphi_+}$，$R(r_+)=1$，且静态时角向恰为 $\ell=2$ 球谐。把 (3) 的首项按此延拓并与 $\partial_r^j\psi_0$ 比较，差 $w_j$ 满足 $Xw_j+(j-2)\kappa_+w_j=O(\tau')+O(\tau^2)+(\text{低阶 }w)$。$j=1$ 从无穷积分（$w_1\to0$ 且另一解指数增长，被排除），$j\ge3$ 由红移向前积分；$j=2$ 时线性源只含 $m_0$ 模，沿 $X$ 有相位 $e^{im_0\Omega_+v}$，分部积分得 $O(\tau')$，二次源积分为 $O(v\tau^2)=O(v^{-q_0})$，$\int v^{q_0}v^{-2q_0}<\infty$。所以各阶横截导数同样满足 (4.4)、(4.5)。$\square$

（说明 $m_0\ne0$ 的必要性：(3) 在 $m_0=0$ 时首项消失；事实上 (4.3) 与 (4.5) 合起来就排除了 $m=0$ 分量承担发散。）

### 5.3 引理 4（$\mathfrak D$ 数据在 $\mathcal{CH}^+$ 附近的同相结构）
设 $x\in\mathfrak D$，$f=\Omega^4F$，$F=\alpha(E_1,E_1)+i\alpha(E_1,E_2)$。设 $y_0=(u_0,\theta_0)\in\mathcal{CH}^+$，使 $\theta_0$ 沿 $E_3$ 投影到 $\Gamma$ 后的极限点 $\lim_{v\to\infty}\mathbb P\Pi(v,\theta_0)$（(8.27) 证明存在）不是极点。则存在 $h$ 与 $P$，使在 $y_0$ 的一个固定邻域内
$$f(v,y)=h(v)P(v,y)+g(v,y),\qquad \int\!\!\int v^{q_0}|g|^2dydv<\infty,$$
其中 $h\in C^1$ 有界，$\|h\|_{q_0}=\infty$，$|h'|\le C|h|+g_1$，$\|g_1\|_{q_0}<\infty$；$c\le|P(v,y_0)|\le C$（$v\ge v_1$），$|\partial_vP(v,y_0)|\le C$，且 $P(v,\cdot)$ 关于 $v$ 一致等度连续。

*证明.* (i) *$\Gamma$ 上。* $\Gamma$ 是 2604.04877 §2.8 的超曲面。由其 (7.85)，$\int_\Gamma v_+^{q_0}|\psi_0-\psi_0^{lin}|^2<\infty$，$\psi_0^{lin}$ 是精确 Kerr 上的 Teukolsky 解。轴对称性使方位模 $m$ 解耦。由引理 3，$m\ne m_0$ 的投影在 $\mathcal H^+$ 上 $v^{q_0}$ 权有限，Propositions 5.2、5.4（齐次情形）给出它们在 $\Gamma$ 上 $v^{q_0}$ 权有限；$\ell>2$ 部分由 (7.80) 有限；$\ell=2$ 总和由 (7.79) 发散。故 $\Gamma$ 上 $\psi_0=h_0(v_+)Y^{[2]}_{m_02}(\theta)e^{im_0\varphi_+}+(\text{有限})$，$\|h_0\|_{q_0}=\infty$，并由 2604.06283 (2.9)，$\|h_0'\|_{q_0}<\infty$。代入 $\varphi_+=\varphi_=+\omega_-v_+$。
(ii) *$\psi_0$ 与 $\alpha$。* 由 (8.41)–(8.43)，$\psi_0=c(v,y)\,\Omega^4\alpha(m',m')+(\text{有限})$，$c=(r_-^2+a^2)^2+O(|\Delta|)$ 为正实主部。
(iii) *沿 $E_3$ 传播。* (8.52) 为 $\nabla\!\!\!/_3\big((\det\gamma_{CH})^{1/4}\Omega^4\alpha\big)=\mathcal R$，$\mathcal R$ 中无 $\alpha$ 的线性项；(8.53) 之后的估计正是 $\int\!\!\int v^{q_0}\big(\int|\mathcal R|du\big)^2<\infty$（对项 I 用 $\underline\psi_H\in L^1_uL^\infty$ 与 Cauchy–Schwarz）。所以在沿 $E_3$ 平行的标架下，$(\det\gamma)^{1/4}\Omega^4\alpha$ 的分量从 $\Gamma$ 到 $u\in K_u$ 不变，误差有限。
(iv) 合并得 $f=h_0(v_+(\Pi(v,\theta)))P_1(v,y)+(\text{有限})$，$P_1$ 是以下因子之积：正实因子（$c^{-1}$ 与行列式比）、$Y^{[2]}_{m_02}$ 与 $e^{im_0\varphi_=}$ 在 $\Pi(v,\theta)$ 处的值、$e^{im_0\omega_-v_+}$、以及 $m'$ 与 $E$ 间的转角 $e^{2i\Theta(v,y)}$。(8.20)–(8.22) 说明 $\Pi$ 的角分量对 $\theta$ 一致 Lipschitz、对 $v$ 收敛，$v_+$ 对 $(v,\theta)$ 一致 Lipschitz；(F4) 说明 $\Theta$ 对 $y$ 一致 Lipschitz、对 $v$ 导数有界。取 $h(v)=h_0(v_+(\Pi(v,\theta_0)))$，$h_0(v_+(\Pi(v,\theta)))-h(v)$ 由 $h_0'$ 的有界步长积分控制，属于有限项。$Y^{[2]}_{m_02}$ 只在极点有零点，故 $|P(v,y_0)|\ge c$。$\square$

### 5.4 $\mathfrak D$ 数据的爆破，关于扰动标架一致
取 $x\in\mathfrak D$ 与 $y_0$ 如上，$\tilde h(v)=h(v)P(v,y_0)$；它满足引理 1 对 $h$ 的假设。给定 $\eta$，取含 $y_0$ 的小盒 $K$ 使 $|P(v,y)/P(v,y_0)-1|\le\eta$（$y\in K$，$v\ge v_1$）。

*曲率.* 由 (8.57)–(8.58)，令 $\mathcal I(v)$ 为第 1 条的内层积分，则 $e^{-2\kappa_-v}\mathcal I(v)=\int^ve^{-2\kappa_-(v-v')}\int_K(\mathfrak af+\mathfrak b\bar f)dydv'+O(e^{-2\kappa_-v})$，$\mathfrak a=w(v,y)(1+O(\hat\varepsilon))$，$\mathfrak b=O(\hat\varepsilon)$，$w>0$ 且由 (F1) 一致收敛到连续正函数 $w_\infty(y)$。于是 $\int_K(\mathfrak af+\mathfrak b\bar f)dy=W\tilde h+e$，$W=\int_Kw_\infty>0$，$|e|\le C W(\eta+\hat\varepsilon+o(1))|\tilde h|+C\int_K|g|$。引理 1、2 给出第 1 条。

*剪切.* 令 $X=\Omega^2\hat\chi$，$X_E=X(E_1,E_1)+iX(E_1,E_2)$。对 $E_4$ 有 $\omega=0$，$\nabla\!\!\!/_4\hat\chi+\mathrm{tr}\chi\hat\chi=-\alpha$，故
$$\partial_v(\Omega^{-2}X_E)=-\Omega^{-2}\big(f+\Omega^4\mathrm{tr}\chi\hat\chi_E+\text{标架转动项}\big),$$
转动项为 $g(\nabla\!\!\!/_{e_4'}E_1,E_2)X$。坐标场满足 $\nabla\!\!\!/_{e_4'}\partial_{\theta^A}=\Omega^2\chi\cdot\partial_\theta+O(e^{-2\kappa_-v})$，所以该项是 $O(|\Omega^2\psi_H|^2)+O(e^{-2\kappa_-v})$，由 (F3) 属于 $v^{q_0}$ 加权 $L^2$。又 $\Omega^2(v)\Omega^{-2}(v')=e^{-2\kappa_-(v-v')}(1+o(1))$（$v'\to\infty$ 一致，(F1)）。因此 $-X_E(v,y)=\int^ve^{-2\kappa_-(v-v')}(1+o(1))(f+\text{有限})dv'+O(e^{-2\kappa_-v})$。乘 $\mathfrak a,\mathfrak b$（它们依赖外层变量 $v$）再对 $K$ 积分：
$$-\int_K(\mathfrak aX_E+\mathfrak b\bar X_E)dy=|K|H(v)+E(v),\quad |E|\le C(\eta+\hat\varepsilon+o(1))\int^ve^{-2\kappa_-(v-v')}|\tilde h|dv'+(\text{有限}).$$
这里 $E$ 不是引理 1 中"卷积内误差"的形式，但引理 1 的证明只用到 (1)，而 (1) 由上式直接成立。故 $\|\int_K(\mathfrak aX_E+\mathfrak b\bar X_E)\|_{q_0}=\infty$，即第 3 条；第 2 条由引理 2（$X$ 有界）得到。三条中，对给定 $K$，截断到 $v\le T$ 的积分关于 $\hat E$（或 $\mathfrak a,\mathfrak b$）的下确界随 $T\to\infty$ 趋于无穷。

常数 $\eta_0$、$\hat\varepsilon$ 只依赖 (F1)–(F4) 的一致常数，不依赖 $\delta,R$。这里需要 $|\tilde h'|\le C_0|\tilde h|+g_1$ 中的 $C_0$ 一致；$\|g_1\|,\|G\|$ 只影响引理 1 证明中的加性常数 $C_N$，不影响 $\eta_0$ 的选取，因此可以依赖 $x$。

### 5.5 Baire 论证
固定连续标架表示 $\hat E_\mu=E_\mu(x)+\hat\varepsilon W_\mu$，$W$ 取遍 $(−\delta_0,0]\times K$ 上对固定参考度量的单位球。令
$$\mathcal O(K,N,n)=\Big\{x:\exists T,\ \inf_{W}\int_{V\le V(T)}|\mathcal I_{x,W}|^{1+1/n}dV>N\Big\}$$
并对第 2、3 条的剪切积分同样定义，三者取交。

*开性.* 固定 $T$，区域 $\{u\in K_u,\ v\le T\}$ 的因果过去与数据面的交是紧的，特征初值问题的 Cauchy 稳定性给出曲率、$\hat\chi$、标架在此区域上关于 $x$ 按 $C^0$ 连续；被积式对 $W$ 是多项式且 $W$ 有界，故连续性对 $W$ 一致，下确界连续。

*局部稠密.* 设 $\mathfrak V\subset\mathfrak X_{q_0}$ 非空开，$W_j$ 为 $\mathcal{CH}^+\cap\{u<u_f\}$ 的可数拓扑基之一。取 $x_0\in\mathfrak V$，取 $y_0\in W_j$ 使 $\lim\mathbb P\Pi_{x_0}(v,\theta_0)$ 非极点（由 (8.22) 极限映射是双 Lipschitz 的，这样的点存在）。$\Pi_x(v,\theta_0)$ 对固定 $v$ 关于 $x$ 连续，且 (8.21) 的尾一致小，故极限关于 $x$ 连续。于是存在 $x_0$ 的开邻域 $\mathfrak V'\subset\mathfrak V$ 与**同一个** $K\subset W_j$、同一个 $\hat\varepsilon$，使 5.4 对一切 $x\in\mathfrak D\cap\mathfrak V'$ 成立。引理 3 说明 $\mathfrak D\cap\mathfrak V'$ 在 $\mathfrak V'$ 中稠密。因此对一切 $N,n$，$\mathcal O(K,N,n)\cap\mathfrak V'$ 在 $\mathfrak V'$ 中开且稠密，$\mathcal G_j:=\{x:\exists K\subset W_j,\hat\varepsilon:\text{三条爆破成立}\}$ 在 $\mathfrak V'$ 中剩余。$\mathfrak V$ 任意，由 Banach 范畴定理（局部贫乏则贫乏）$\mathcal G_j$ 在 $\mathfrak X_{q_0}$ 中剩余。$\mathcal G=\bigcap_j\mathcal G_j$ 即所求。最后一段（Lipschitz 不可延拓）：Sbierski Theorem 3.14 / Remark 3.18 的辅助上界由 Proposition 4.40 对一切 $x\in\mathfrak X_{q_0}$ 成立，而曲率条件只要求 $W$ 内**存在**一个 $K$ 与一列 $V_k\uparrow0$ 使内层积分模趋于无穷，这由第 1 条给出。$\blacksquare$

**注（为什么这是真的增强）。** 一般的 $x\in\mathfrak X_{q_0}$ 不满足 2604.04877 的 (4.4)、(4.5)，也不必有任何逐点尾部渐近；剩余集中的元素是靠"在一列尺度上任意接近带尾数据"得到爆破的。$\mathcal G$ 的定义与 $\mathfrak D$ 无关。

## 6. 定理 B 的证明（线性波，Cauchy 数据，脉冲机制）

**步骤 1（归约）.** 固定 $K$ 与 $p\in(1,2]$（$p>2$ 由 $p=2$ 与 $V$ 区间有限得到）。令 $I_\phi(v)=\int_K\partial_v\phi\,dud\theta$（$(u,v,\theta_{CH})$ 坐标），$\mathcal N_T(\phi)=\big(\int_{v_0}^{T}e^{2\kappa_-(p-1)v}|I_\phi|^pdv\big)^{1/p}$，它与 $\int_K\partial_V\phi$ 的 $L^p_V$ 范数可比。$\mathcal N_T$ 是 $\mathcal E$ 上的连续半范（$v\le T$ 是紧区域，Cauchy 稳定性）。令 $B_n=\{\phi:\sup_T\mathcal N_T(\phi)\le n\}$，闭、凸、对称。若 $\bigcup_nB_n$ 非贫乏，则某 $B_n$ 含开集，由凸与对称，含零点邻域，即存在连续半范 $\mathbf p$ 与 $C$ 使
$$\sup_T\mathcal N_T(\phi)\le C\,\mathbf p(\phi)\qquad\forall\phi\in\mathcal E.\tag{4}$$
下面造 $\phi^{(R)}$ 使左端 $\ge c\,e^{2\kappa_-(1-1/p)R}$ 而 $\mathbf p(\phi^{(R)})\le CR^{N_0}$，矛盾。于是对每个 $K$（可数基）、每个 $p=1+1/n$，有限集贫乏，取可数并的补即得 $\mathcal G$。

**步骤 2（几何光学主部）.** 取 Pretorius–Israel 入射光学函数 $\underline v=\frac12(t+r_*^{PI}(r,\theta))$，$g(\nabla\underline v,\nabla\underline v)=0$。它在 $r>r_-$ 光滑，且 $\underline v-\frac12v_+$ 是 $(r,\theta)$ 的函数，光滑延伸到 $r=r_-$（Pretorius–Israel 1998；Dafermos–Luk 1710.01722 附录 A 给出内部区的估计；入射零超曲面在 $r>0$ 无焦散见 Al Balushi–Mann 1909.06419）。取 $T$ 与 $\partial_\varphi$ 不变的振幅 $A=(\det\gamma\!\!\!/\ /\sin^2\theta_*)^{-1/4}>0$，满足 $2\nabla\underline v\cdot\nabla A+A\,\Box\underline v=0$，$A\sim r^{-1}$，$|\Box A|\lesssim r^{-3}$。取 $0\not\equiv\chi\in C_c^\infty((0,1))$，$\chi\ge0$，
$$\phi_{app}=e^{i\lambda(\underline v-R)}\chi(\underline v-R)A .$$
因 $g(\nabla\underline v,\nabla\underline v)=0$ 且 $\nabla\chi\parallel\nabla\underline v$，直接计算得
$$\Box\phi_{app}=e^{i\lambda(\underline v-R)}\chi\,\Box A=O(r^{-3})\quad\text{（对 }\lambda,R\text{ 一致）}.$$
令 $\phi^{(R)}$ 为与 $\phi_{app}$ 有相同 $\Sigma$ 数据的精确解，$w=\phi^{(R)}-\phi_{app}$。$\Sigma$ 上的数据支在 $|r-2R|\lesssim\log R$ 内，故 $\mathbf p(\phi^{(R)})\le C(\lambda,\mathbf p)R^{N_0}$。

**步骤 3（平板能量估计）.** $\phi^{(R)}$ 与 $w$ 在 $\{\underline v\le R\}$ 恒零（该集合是过去集）。在平板 $\mathcal S_R=\{R\le\underline v\le R+1\}$ 中：
- 远区 $r\ge R_0$：以 $T$ 为乘子，$T$ 在 $r>2M$ 类时。流经 $\{\underline v=R+1\}$ 的通量非负，$\{\underline v=R\}$ 上 $w=0$。设 $\tau$ 为 $T$ 平移的类空叶参数，$\mathbf E=\sup_\tau\int_{\Sigma_\tau\cap\mathcal S_R}r^2|\partial w|^2d\underline vd\omega$。则 $\mathbf E\lesssim\int d\tau\int r^{-3}|\partial w|r^2d\underline vd\omega\lesssim\int r(\tau)^{-2}d\tau\,\mathbf E^{1/2}$，$r(\tau)$ 沿平板关于 $\tau$ 线性递减，故 $\mathbf E\le C$，与 $R,\lambda$ 无关。
- 近区 $r_-\le r\le R_0$：在入射 Kerr 坐标 $(v_+,r,\theta,\varphi_+)$ 中，平板近区是一个紧集沿 $T$ 的平移，度量光滑到越过 $r=r_-$。标准能量估计的常数与 $R$ 无关，源有界。于是 $\{u=u_0\}\cap\mathcal S_R$ 上 $\int|e_4'w|^2+|\Omega\nabla\!\!\!/w|^2\,dvd\omega\le C$，$u_0\in K_u$ 一致（这些零超曲面在平板内 $C^1$ 趋于 $r=r_-$，切向导数受非退化能量控制）。

**步骤 4（下界）.** $\partial_v|_{u,\theta_{CH}}=e_4'+O(e^{-2\kappa_-v})\partial_\theta$，而在平板内 $|\partial_\theta\phi^{(R)}|$ 的 $L^2(K)$ 能量至多 $Ce^{\kappa_-R}C_\lambda$（$\Omega$ 权），乘以 $e^{-2\kappa_-R}$ 后可忽略。因此
$$I_{\phi^{(R)}}(v)=i\lambda\,e^{i\lambda(v-R)}\chi(v-R)\!\int_KA\ +O(1)+\int_Ke_4'w ,$$
（$v$ 归一化为 $\underline v$）。最后一项在 $L^2_v([R,R+1])$ 中为 $O(1)$，对 $\lambda$ 一致。取定 $\lambda$ 充分大（只依赖 $M,a,K,\chi$），$\int_R^{R+1}|I|^pdv\ge c_0>0$ 对一切大 $R$ 成立，故 $\sup_T\mathcal N_T(\phi^{(R)})\ge c\,e^{2\kappa_-(1-1/p)R}$。与 (4) 矛盾。$\blacksquare$

**拓扑比较。** 上面只用到 $\mathbf p(\phi^{(R)})=e^{o(R)}$。
- 任意多项式权（固定或全部）、$e^{r^{\sigma}}$（$\sigma<1$）权：有效。
- 指数权 $e^{cr}$：脉冲位于 $r\approx2R$，$\mathbf p(\phi^{(R)})\sim e^{2cR}$，机制对 $L^p_V$ 有效当且仅当 $c<\kappa_-(1-1/p)$；对原题的 $p=2$，阈值是 $c<\kappa_-/2$（与正宇宙学常数情形熟知的谱隙阈值 $\frac12\kappa_-$ 一致）。$c$ 更大时**这个机制**失效，但结论未必失效。
- 固定紧支集 $C^\infty_{K_0}$（Fréchet）：脉冲不可用。但步骤 1 仍给出线性 0–1 律：爆破集或为空集，或为剩余集；因此只要有**一个**紧支数据爆破就够。对于 $C_c^\infty$ 的严格归纳极限，空间不是 Baire 空间（它是可数个无处稠密闭子空间之并），"剩余"一词失去意义，只能逐个 $C^\infty_{K_0}$ 陈述。

## 6′. 定理 B′（Kerr 上线性化引力）

令 $\mathcal L$ 为 $\Sigma$ 上线性化真空约束方程的光滑解 $(\dot g,\dot k)$ 的空间，半范为多项式加权（同定理 B）。它是 Fréchet 空间的闭子空间。$\dot\psi_0$ 是规范不变量。令 $f=\Delta^2\dot\psi_0$（Kinnersley 标架，$\Delta^2\dot\psi_0$ 对入射正则标架正则），$\mathcal Y(v)=\int^ve^{-2\kappa_-(v-v')}\int_Kf\,dydv'$。

**定理 B′.** 存在剩余集 $\mathcal G\subset\mathcal L$，使对每个充分小、避开 $\theta=0,\pi$ 的 $K$（取可数族）与每个 $p>1$，$\int e^{2\kappa_-(p-1)v}|\mathcal Y|^pdv=\infty$。这是 (4.39) 的线性化版本。

*证明.* 步骤 1 不变，只需造脉冲。
(a) *精确满足线性化约束的脉冲。* 用 Hertz 势（Cohen–Kegeles，Wald 1978）：若 $\Psi$ 满足 $s=-2$ Teukolsky 方程，则入射辐射规范下的实度规扰动 $h=\mathrm{Re}(\mathcal S^\dagger\Psi)$ 是线性化真空方程的精确解，$\mathcal S^\dagger$ 是二阶局部算子，且 $\dot\psi_0[h]=c_0\,D^4\bar\Psi$，$D=l^a\partial_a$，$c_0\ne0$。故 $\Psi$ 的数据支在 $\underline v\in(R,R+1)$ 内时，$h$ 的数据也支在其中，且加权范数多项式可控。
(b) *WKB。* $s=-2$ Teukolsky 方程为 $\Box\Psi+B\cdot\nabla\Psi+Q\Psi=0$，$B=O(r^{-1})$，$Q=O(r^{-2})$，在近区改用 $\Delta^{-2}\Psi$ 后在入射坐标中系数光滑，直到越过 $r_-$。取 $\Psi_{app}=e^{-i\lambda(\underline v-R)}\chi(\underline v-R)A$，$2\nabla\underline v\cdot\nabla A+(\Box\underline v+B(\underline v))A=0$，$A$ 为 $m=0$ 的自旋加权截面，在 $K$ 投影处非零。$\lambda$ 的一阶项与含 $\chi'$ 的零阶项同时消去，余项为 $e^{-i\lambda(\underline v-R)}\chi(\Box A+B\nabla A+QA)$，大小 $\le R^{C}$。
(c) *误差。* 平板长度 $\sim R$，远区系数 $\int r^{-1}d\tau\lesssim\log R$，Gronwall 因子 $\le R^{C}$；近区为紧集，常数一致。逐次求导：$\|\partial^{j}w\|\le\lambda^{j-1}R^{C}$，$1\le j\le4$（$C$ 与 $\lambda$ 无关）。故在 $K$ 附近 $f=\lambda^4e^{i\lambda(\underline v-R)}\chi\,A_1+O(\lambda^3R^C)$，$|A_1|\ge R^{-C}$，因为 $D\underline v\ne0$（$D$ 沿出射主零方向，不与 $\nabla\underline v$ 平行）。取 $\lambda=R^{C_1}$，$C_1>2C+1$。
(d) *下界。* $\int_Kf=\mathcal Y'+2\kappa_-\mathcal Y$，与 $e^{-i\lambda(v-R)}\chi(v-R)$ 配对并分部积分：$c\lambda^4R^{-C}\le\big|\int\chi e^{-i\lambda(v-R)}\int_Kf\,dv\big|\le(\lambda+C)\|\chi\|_{C^1}\|\mathcal Y\|_{L^1([R,R+1])}$。故 $\|\mathcal Y\|_{L^p([R,R+1])}\ge1$，而数据范数 $\le R^{C}$，与 (4) 型估计矛盾。$\blacksquare$

## 7. 定理 C（非线性 Cauchy 数据）：$G_\delta$ 归约与次指数脉冲判据

**设定.** $\mathfrak M$：$\mathbb R^3$（单端坍缩）或固定拓扑的渐近平坦流形上，光滑真空约束解的空间，拓扑为相对固定渐近模型的全部多项式加权 $C^k$ 半范；它是 Fréchet 空间的闭子集，Polish。设 $\mathcal U\subset\mathfrak M$ 开，满足

**(S)** 对 $x\in\mathcal U$，$\mathcal M_x$ 含一个 Dafermos–Luk 区域，参数 $(M_x,a_x)$ 连续依赖 $x$，$0<|a_x|<M_x$，并在 $x$ 的邻域上一致满足 §5.1 的 (F1)–(F4) 中不带具体权 $q_0$ 的部分；对有界 $v$ 的区域有 Cauchy 稳定性。

对紧盒 $K$ 与 $\hat\varepsilon>0$，令 $\Phi_{T}^{p}(x;K,\hat\varepsilon)=\inf\int_{V\le V(T)}\big|\int_K(\mathfrak as+\mathfrak b\bar s)\big|^pdV$，下确界取遍 $|\mathfrak a-1|+|\mathfrak b|\le\hat\varepsilon$（或取 (WB$_p$) 中的 $(e,e')$ 类，证明不变；此时结论可直接接定理 D）；$\Phi_\infty=\sup_T\Phi_T$。

**定理 C.** 假设 (S)。
(i) $\{x\in\mathcal U:\Phi^p_\infty(x;K,\hat\varepsilon)=\infty\}$ 是 $G_\delta$。因此固定 $(K,\hat\varepsilon,p)$ 的爆破是 Baire 泛型的，当且仅当它稠密。
(ii) 假设 **(P)**：对每个非空开 $\mathcal V\subset\mathcal U$ 与 $\mathcal{CH}^+$ 的每个基本开集 $W_j$，存在非空开 $\mathcal V'\subset\mathcal V$、$K\subset W_j$、$\hat\varepsilon>0$ 与 $\mathcal V'$ 的稠密子集 $\mathcal D'$，使对 $x\in\mathcal D'$ 有一列 $R_i\to\infty$ 与 $x_i\in\mathcal U$，$x_i\to x$，满足
$$\inf_{\mathfrak a,\mathfrak b}\int_{R_i}^{R_i+1}\Big|\int_K(\mathfrak a\,\Omega^2s_{x_i}+\mathfrak b\,\overline{\Omega^2s_{x_i}})\Big|dv\ \ge\ e^{-o(R_i)} .$$
则存在剩余集 $\mathcal G\subset\mathcal U$，使 $x\in\mathcal G$ 对每个 $W_j$ 有 $K\subset W_j$、$\hat\varepsilon$，$\Phi_\infty^p(x;K,\hat\varepsilon)=\infty$ 对一切 $p>1$。

*证明.* (i) $\Phi_T$ 对 $x$ 连续（同 5.5），$\{\Phi_\infty>N\}=\bigcup_T\{\Phi_T>N\}$ 开；开集的可数交为 $G_\delta$，稠密 $G_\delta$ 即剩余。(ii) 对任意非空开 $\mathcal W\subset\mathcal V'$，取 $x\in\mathcal D'\cap\mathcal W$，$i$ 大时 $x_i\in\mathcal W$。由 Hölder（区间长 1）与 $\int|\Omega^{-2}Y|^pdV\simeq\int e^{2\kappa_-(p-1)v}|Y|^pdv$，$\Phi_\infty^p(x_i)\ge c\,e^{2\kappa_-(p-1)R_i-o(R_i)}\to\infty$。所以 $\{\Phi^p_\infty>N\}\cap\mathcal V'$ 开且稠密。对 $N$、$p=1+1/n$、$j$ 取交并用 Banach 范畴定理。$\blacksquare$

**含义.** 对 Baire 泛型性而言，不需要 Price 律下界，不需要逐个解的渐近，甚至不需要脉冲振幅的多项式下界；只需在稠密集的任意小邻域里找到一列振幅不是指数小的扰动。


### 7.1 由 (P) 到无条件，还差什么
对小 $|a|$，(S) 的定性部分由 Klainerman–Szeftel、Giorgi–Klainerman–Szeftel 的外部稳定性加 Dafermos–Luk 给出；2603.17911 Remark 4.5.2 声明已构造两者之间的规范衔接。对 (P)，建议的构造是：
- $\mathcal D'$ 取在 $r\ge\rho_0$ 外恰为 Kerr 的数据（Corvino–Schoen、Chruściel–Delay 型胶合；Mao–Oh–Tao 2308.13031）；
- $x_R=x+a_Rh_R+(\text{约束修正 }O(a_R^2))$，$h_R$ 为 6′(a) 的脉冲，$a_R=R^{-M}\lambda^{-M}$，$\lambda=R^{C_1}$；修正支在 $r\gtrsim R$，允许改变外端 Kerr 参数 $O(a_R^2)$；
- 需要证明 **(L)**：在平板 $\{R\le v\le R+1\}$ 中，从 $\Sigma$ 到 $u\in K_u$，$x_R-x$ 等于 $a_R$ 乘 Kerr 上的线性脉冲加相对误差 $o(1)$。

(L) 分三段。远区 $r\ge R_0$：背景满足 $|\partial g|\lesssim r^{-1}$，粗略 Gronwall 只损失 $R^C$，由高阶几何光学展开吸收；这类展开在紧致局部区域见 Touati 2206.12318，未见可直接引用的长平板版本。近区 $r_-+\delta\le r\le R_0$：$x$ 在平板上收敛于 Kerr，紧区域扰动，常规。$r\le r_-+\delta$：平板在 $u$ 方向长 $\sim R$，需要 Dafermos–Luk 双零估计对**两个动态解之差**成立，且增长至多 $e^{o(R)}$；他们的定理只陈述与 Kerr 之差。结构上，差的方程是原方程的极化，系数 $\underline\chi$、$\Omega^2$ 在 $L^1_u$ 中，预期增长 $O(1)$，但这不是可引用的定理。


## 7′. $C^0\cap W^{1,p}_{loc}$ 级的延拓判据（定理 D），以及裸剪切判据的反例（命题 E）

本节处理"由平均剪切 $\notin L^p_V$ 到 $C^0\cap W^{1,p}_{loc}$ 不可延拓"这一步。结论：对任何这样的延拓，$\mathcal{CH}^+$ 的这一段对延拓边界的贡献是**三维零测集**（定理 D）。延拓的未来边界总是局部 Lipschitz 图，有正测度，所以"零测"正是把各段边界拼成整体不可延拓所需要的陈述。对嵌入 $\iota$ 在边界处的可微性、对 boost 大小、对延拓的对称性都不作假设。

### 7′.1 设定与陈述
$\mathcal M$ 整体双曲、光滑。区域 $\mathcal R=\mathcal K\times(-\delta_0,0)$，$\mathcal K$ 为 $\mathcal{CH}^+\cap\{u<u_f\}$ 的开集，坐标 $(u,V,\theta)$，
$g=-2\Omega^2(du\,dV+dV\,du)+\gamma_{AB}(d\theta^A-b^AdV)(d\theta^B-b^BdV)$，$E_3=\partial_u$，$E_4=\Omega^{-2}(\partial_V+b^A\partial_A)$，$g(E_3,E_4)=-2$，$\nabla_{E_4}E_4=0$，$E_{1,2}$ 为 $\gamma$ 的 Gram–Schmidt 标架。在 $\mathcal K$ 的每个紧子集上假设
- (G1) $\Omega^2,\gamma,b$ 连续到 $V=0$，非退化；
- (G2) $|\eta|,|\underline\eta|,|\zeta|,|\underline\chi|,|\underline\omega|,|g(\nabla\!\!\!/_{E_A}E_B,E_C)|\le C$；$\int\sup(|\chi|+|\partial_\theta b|)dV<\infty$；
- (WB$_p$) 存在 $\eta_0>0$，使对几乎每个 $q\in\mathcal K$、每个含 $q$ 的充分小的球 $K'$、每个 $B<\infty$、一切可测 $e,e'$（$|e|,|e'|\le B$，且对 $0$ 附近每个 $V$ 有 $\frac1{|K'|}\int_{K'}|e|\,dy\le\eta_0$）：$V\mapsto\int_{K'}\big(\bar s(1+e)+\mathrm{tr}\chi\,e'\big)dy\notin L^p_V$，$s=\hat\chi_{11}+i\hat\chi_{12}$。

由 2604.04877 Proposition 4.40 与 (8.60)，$\mathfrak X_{q_0}$ 的每个元素满足 (G1)(G2)。

设 $\iota:\mathcal M\to\tilde M$ 为光滑等距嵌入（像为真开子集），$\tilde g\in C^0\cap W^{1,p}_{loc}$ 非退化。由 Sbierski（"The $C^0$-inextendibility of the Schwarzschild spacetime…"，J. Differential Geom. 108 (2018)，§2；亦见 2409.18838 的引述），若存在未来边界点 $\tilde p\in\partial^+\iota(\mathcal M)$，则有以 $\tilde p$ 为中心的坐标图 $Q=(-\epsilon_0,\epsilon_0)\times(-\epsilon_1,\epsilon_1)^3$，$|\tilde g-m|\le\delta_1$，与 Lipschitz 函数 $\mathsf f$，使 $\{t<\mathsf f(x)\}\subset\iota(\mathcal M)$，图 $\{t=\mathsf f(x)\}\subset\partial^+\iota(\mathcal M)$。竖线 $\sigma_x(t)=(t,x)$，$t\uparrow\mathsf f(x)$，在 $\mathcal M$ 中是未来不可延的类时曲线。令
$$\mathcal X=\{x:\ \iota^{-1}\sigma_x(t)\to\text{某点 }(u_\infty,V=0,\theta_\infty),\ (u_\infty,\theta_\infty)\in\mathcal K\}.$$

**定理 D.** 设 $1<p<\infty$，(G1)(G2)(WB$_p$) 成立。则对任何 $C^0\cap W^{1,p}_{loc}$ 延拓与任何上述坐标图，$|\mathcal X|=0$。

即：在任何 $\Gamma\in L^p_{loc}$ 的连续延拓中，几乎没有边界点是经 $\mathcal K\subset\mathcal{CH}^+$ 到达的。

### 7′.2 证明
**步骤 0（标架与上半空间坐标）.** 在 $Q$ 上对坐标标架作 Gram–Schmidt，从 $\partial_t$ 开始，得正交标架 $f_0,\dots,f_3\in C^0\cap W^{1,p}$，$T:=f_0\parallel\partial_t$。令 $\mathsf G=\sum|\tilde g(\nabla_{f_a}f_b,f_c)|\in L^p(Q)$（缩小 $Q$）。$\iota$ 保体积、单射，故拉回后
$$\int_{\mathcal R\cap\iota^{-1}(Q)}\mathsf G^p\,du\,dV\,d\theta<\infty .\tag{5}$$
在 $\iota^{-1}(Q)$ 上一切量光滑，计算逐点成立。令
$$b_T=-g(E_4,T)>0,\quad a_T=-g(E_3,T)>0,\quad T_A=g(E_A,T),\qquad z=\frac1{b_T},\quad y_A=\frac{T_A}{b_T}.$$
则 $T=\frac12b_TE_3+\frac12a_TE_4+T^AE_A$，$a_Tb_T=1+|T_A|^2$，即 $a_Tz=z^2+|y|^2$。$(z,y)$ 是双曲空间 $H^3=\{T\}$ 的上半空间坐标，度量 $z^{-2}(dz^2+|dy|^2)$。

设 $|X|_f^2=g(X,X)+2g(X,T)^2$。$\nabla_XT$ 切于 $H^3$，长度 $\le C|X|_f\mathsf G$，引起的 $(z,y)$ 欧氏变化率 $\le Cz|X|_f\mathsf G$，而
$$z|E_4|_f=\sqrt2,\qquad z|E_A|_f\le\sqrt{z^2+2|y|^2}.\tag{6}$$
由 $\nabla_4E_4=0$，$\nabla_4E_B=\nabla\!\!\!/_4E_B+\underline\eta_BE_4$，$\nabla_AE_4=\chi_{AB}E_B-\zeta_AE_4$，$\nabla_AE_B=\nabla\!\!\!/_AE_B+\frac12\chi_{AB}E_3+\frac12\underline\chi_{AB}E_4$，得
$$E_4z=O(\mathsf G),\qquad E_4y=r_4Jy-\underline\eta+O(\mathsf G),\tag{7}$$
$$E_Az=z\,\chi_{AC}y_C+\zeta_Az+O\big((z+|y|)\mathsf G\big),$$
$$E_Ay_B=-\tfrac12\underline\chi_{AB}+\chi_{AC}\big(y_By_C-\tfrac12\delta_{BC}(z^2+|y|^2)\big)+\zeta_Ay_B+r_A(Jy)_B+O\big((z+|y|)\mathsf G\big),\tag{8}$$
$J$ 为 $90^\circ$ 旋转，$|r_A|\le C$，$\int\sup|r_4|dV<\infty$（$\nabla\!\!\!/_{\partial_V+b}\partial_A=\Omega^2\chi\cdot\partial-\partial_Ab\cdot\partial$）。关键：在这组坐标里，$E_4$ 方向的误差恰为 $O(\mathsf G)$，与 boost 大小无关。

**步骤 1（沿竖线 boost 有界）.** 设 $|\mathcal X|>0$。取可数穷竭，得紧盒 $K\subset\mathcal K$、时刻 $t_*$、$d_0>0$ 与正测集 $\mathcal X_1\subset\mathcal X$（在 $Q$ 的内部），使 $x\in\mathcal X_1$ 时 $\mathsf f(x)-t_*\ge2d_0$ 且 $\sigma_x([t_*,\mathsf f(x)))\subset K\times(-\delta_0,0)$。沿 $\sigma_x$ 以固有时 $\tau$ 为参数，$T(u)=\frac12b_T$，$T(V)=\frac12\Omega^{-2}a_T$。由
$$\nabla_TE_4=\tfrac12b_T(2\underline\omega E_4+2\eta_AE_A)+T^A(\chi_{AB}E_B-\zeta_AE_4),\quad
\nabla_TE_3=-b_T\underline\omega E_3+a_T\underline\eta_AE_A+T^A(\underline\chi_{AB}E_B+\zeta_AE_3)$$
与 $|T_A|^2\le a_Tb_T$，得
$$|T\log b_T|+|T\log a_T|\le C(a_T+b_T)+|\chi|a_T+|\underline\chi|b_T+C\mathsf G .\tag{9}$$
右端沿 $\sigma_x$ 积分：$\int(a_T+b_T)d\tau\le C(\Delta u+\Delta V)$，$\int|\chi|a_Td\tau\le C\int\sup|\chi|dV$，$\int|\underline\chi|b_Td\tau\le C\Delta u$，都有限；由 Fubini，对几乎每个 $x$，$\int\mathsf Gd\tau<\infty$。所以 $a_T,b_T$ 沿几乎每条 $\sigma_x$（$x\in\mathcal X_1$）有正的有限极限。取 $L$ 大，$\mathcal X_L=\{x\in\mathcal X_1:L^{-1}\le a_T,b_T\le L\text{ 于 }[t_*,\mathsf f(x))\}$ 有正测度。

**步骤 2（正测度的一族 $E_4$ 母线）.** 对 $d<d_0$ 令 $P_d=\{\sigma_x(t):x\in\mathcal X_L,\ \mathsf f(x)-2d<t<\mathsf f(x)-d\}$。它的四维体积 $\ge cd|\mathcal X_L|$，且其上 $|V|\le CLd$。$\partial_V+b$ 的流由 (G2) 一致双 Lipschitz。以流线标记 $q$（即其在 $V=0$ 的端点）记 $E_4$ 母线，则与 $P_d$ 相交的母线集 $\mathcal K_d$ 满足 $|\mathcal K_d|\ge2c_1$，$c_1=c|\mathcal X_L|/(CL)$ 与 $d$ 无关。由 (5) 与 Chebyshev，除去测度 $\le c_1$ 的 $q$ 后，$\int_{Q}\mathsf G^pdV\le C/c_1$。对余下的 $q$，从 $P_d$ 中的点 $\mathsf p$ 出发，$z(\mathsf p)\in[L^{-1},L]$，$|y(\mathsf p)|\le L^2$；由 (7)，只要未离开 $Q$，
$$|\Delta z|+|\Delta|y||\le CLd+C(CLd)^{1-1/p}(C/c_1)^{1/p}\to0\quad(d\to0).$$
故 $z\ge\frac1{2L}$，$|E_4|_f\le CL$，从 $\mathsf p$ 到 $V=0$ 的图内长度 $\le CL^2d$，$d$ 小时不离开 $Q$ 的内部。结论：存在 $\mathcal K_*\subset\mathcal K$，$|\mathcal K_*|\ge c_1>0$，使 $q\in\mathcal K_*$ 的母线在 $V$ 接近 $0$ 时留在 $Q$ 的紧子集中，且 $z\ge\frac1{2L}$，$|y|\le 2L^2$。

**步骤 3（局部化的切向恒等式）.** 令
$$N_C=z\,y_C\partial_z+\big(y_By_C-\tfrac12\delta_{BC}(z^2+|y|^2)\big)\partial_{y_B}$$
（$E_4$ 不变方向的零旋转在 $H^3$ 上的生成元）。取 $\kappa\in C_c^\infty(Q)$，在步骤 2 的紧子集上为 $1$；$F=zF_1$，$F_1\in C_c^2(\mathbb R^3)$。函数 $\kappa(\iota)F(z,y)$ 在 $\iota^{-1}(Q)$ 外补零后在 $\mathcal R$ 上 $C^1$（$\mathrm{supp}\kappa$ 紧，$\iota$ 连续）。由 (6)，$|E_A(\kappa\circ\iota)||F|\le C|E_A|_fz|F_1|\le C$。于是由 (8)
$$E_A[\kappa F]=\chi_{AC}\,\kappa N_CF+O_F(1+\mathsf G1_Q).$$
乘 $\varphi^A\in C_c^1(\mathcal K)$，在 $\{V=const\}$ 上积分，左端分部积分为 $O(1)$，故
$$\int\varphi^A\chi_{AC}\,\kappa N_CF\,dy\ \in L^p_V .\tag{10}$$

**步骤 4（极限）.** $N_CF=z(y_CF_1+N_CF_1)$ 仍是 $z$ 乘紧支函数。由 (6)(7)，$|E_4(\kappa N_CF)|\le C(1+\mathsf G1_Q+|r_4|)$，沿几乎每条母线可积，故 $\kappa N_CF$ 沿母线有极限 $\mathfrak n_C(q)$；它有界，流一致双 Lipschitz，所以 $\kappa N_CF(V,\cdot)\to\mathfrak n_C$ 于 $L^1_{loc}(\mathcal K)$（在 $\theta$ 标记下）。

**步骤 5（用 (WB$_p$)）.** 令 $\mathfrak m^V=\kappa(N_1F+iN_2F)$，$\mathfrak m^0=\mathfrak n_1+i\mathfrak n_2$。在 (10) 中取 $\varphi=(\varrho,0)$，再加上 $-i$ 乘 $\varphi=(0,\varrho)$ 的式子：
$$\int\varrho\big(\bar s\,\mathfrak m^V+\tfrac12\mathrm{tr}\chi\,\overline{\mathfrak m^V}\big)dy\in L^p_V .$$
若 $\mathfrak m^0\ne0$ 于正测集，取其 Lebesgue 点 $q$，$\mathfrak m^0(q)\neq0$，(WB$_p$) 在 $q$ 成立。取小球 $K'\ni q$ 与 $\varrho\in C_c^1(K')$，$0\le\varrho\le1$，在 $K'$ 的绝大部分为 $1$，则 $1+e:=\varrho\,\mathfrak m^V/\mathfrak m^0(q)$ 有界且当 $V$ 接近 $0$ 时 $\frac1{|K'|}\int_{K'}|e|\le\eta_0$，矛盾。故对每个 $F_1$，$\mathfrak n_C=0$ a.e.；取 $C^2_c$ 的可数稠密族，零测集可取公共的。
但对 $q\in\mathcal K_*$，$(z,y)\to(z_0,y_0)$，$z_0\ge\frac1{2L}$，$\kappa=1$，故 $y_{0C}F_1+N_CF_1=0$ 于 $(z_0,y_0)$ 对一切 $F_1$ 成立，从而向量 $N_C(z_0,y_0)=0$，$C=1,2$。特别 $y_{0B}y_{0C}=\frac12\delta_{BC}(z_0^2+|y_0|^2)$，取迹得 $z_0=0$，矛盾。$\blacksquare$

### 7′.3 命题 E：不要求端点处类时时，结论只能是"零测"
（先例：Y. Li, hexagon 2612.02652 的摘要已陈述同类现象，即有界 $u$ 区间上的真空 Rosen 波存在因果曲线到达边界、但无光滑类时穿越的延拓。以下构造为本席独立得到，优先权归该文。）

**命题 E.** 取 $q>1$，$\beta'(V)=|V|^{-1}(\log\frac1{|V|})^{-q}$，$\ell$ 解 $\ell''=-\beta'^2\ell$、$\ell(0)=1$。真空平面波
$$g=-2du\,dV+\ell^2(e^{2\beta}d\theta_1^2+e^{-2\beta}d\theta_2^2),\qquad |u|<U,\ -\delta<V<0,$$
满足 (G1)(G2)(WB$_2$)，但存在 $C^0\cap W^{1,2}_{loc}$ 延拓，且每条 $u,\theta$ 为常数的曲线在延拓中有极限点。

*证明.* 固定 $s\in(\frac12,1)$，$\tilde u=|V|^su$，$\tilde V=-\frac{|V|^{1-s}}{1-s}$。则
$$g=-2d\tilde ud\tilde V-2su|V|^{2s-1}d\tilde V^2+\gamma .$$
像为尖形域 $\{|\tilde u|<U'|\tilde V|^k,\ \tilde V<0\}$，$k=\frac s{1-s}>1$。$h=-2su|V|^{2s-1}=c\,\tilde u/\tilde V\to0$，$|\partial h|\lesssim|\tilde V|^{-1}$，$\int|\tilde V|^{-2}|\tilde V|^kd\tilde V<\infty$。用宽度 $\sim|\tilde V|^k$ 的截断把 $h$ 延拓到全邻域（$\tilde V\ge0$ 取 $0$），仍连续且 $\int|\partial h|^2\lesssim\int|\tilde V|^{k-2}d\tilde V<\infty$。$\gamma$ 只依赖 $\tilde V$，$|\partial_{\tilde V}\gamma|\lesssim|\tilde V|^{-1}(\log\frac1{|\tilde V|})^{-q}$；把自变量 $|\tilde V|$ 换成 $\rho=(\tilde V^2+(|\tilde u|-U'|\tilde V|^k)_+^2)^{1/2}$（$\tilde V\ge 0$ 时取 $(\tilde V^2+\tilde u^2)^{1/2}$），得连续延拓，$\int|\partial\gamma|^2\lesssim\int\rho^{-2}(\log\frac1\rho)^{-2q}\rho\,d\rho<\infty$。$\blacksquare$

这里 $\{V=0\}$ 整片塌缩为二维集 $\{\tilde u=\tilde V=0\}$，几乎所有边界点来自侧面 $|u|=U$，与定理 D 一致。所以"剪切弱非 $L^2_V$ ⇒ 没有类时曲线能经该段离开到 $C^0\cap W^{1,2}_{loc}$ 延拓"这一逐曲线判据**不成立**；正确的是零测版本。

**定理 D′（逐曲线塌缩情形的补充）.** 设 (G1)(G2)(WB$_2$)，$|V||\chi|\le C$，且 $\underline\chi$ 连续到 $V=0$ 并在 $K$ 上不恒为零。则不存在 $C^0\cap W^{1,2}_{loc}$ 延拓使 $\iota|_{K\times(-\delta_0,0)}$ 连续延拓到 $K\times(-\delta_0,0]$。
*证明.* 缩小 $K$ 后整个 $\iota(K\times(-\delta_0,0))$ 在一张图的紧子集中，不需 $\kappa$ 与 $z$ 因子。由 (7)，$(z,y)$ 沿几乎每条母线有极限 $(z_0,y_0)\in[0,\infty)\times\mathbb R^2$（$y$ 的极限存在用 $r_4\in L^1_V$）。步骤 3–5 对一切 $F\in C_c^1$ 成立，给出 $N_C(z_0,y_0)=0$，即 $(z_0,y_0)=0$ a.e.（$z_0=0$ 后左端秩 $\le1$ 迫使 $y_0=0$）。于是沿母线 $z+|y|\le C|V|+C|V|^{1/2}\big(\int_V^0\mathsf G^2\big)^{1/2}$。记 $\epsilon(\delta)^2=\int_{V>-\delta}\mathsf G^2\to0$，则
$$\int_K\!\int_{-\delta}^0(z+|y|)^2\le C\delta^3+C\delta^2\epsilon(\delta)^2,\qquad \int_K\!\int_{-\delta}^0\frac{(z+|y|)^2}{|V|}\le C\delta^2+C\delta\,\epsilon(\delta)^2 .$$
对 $F_B=y_B\kappa_1(z,y)$（$\kappa_1=1$ 于 $0$ 附近）用 (8)，乘 $\varphi^A$，在 $K\times(-\delta,0)$ 上积分并除以 $\delta$。左端、$\zeta,r_A$ 项 $\to0$；$\mathsf G$ 项 $\le C(\delta^{1/2}+\epsilon)\epsilon\to0$；$\chi$ 项 $\le\frac C\delta\int\!\!\int\frac{(z+|y|)^2}{|V|}\to0$。剩下 $\int_K\varphi^A\underline\chi_{AB}|_{V=0}dy=0$，对一切 $\varphi$，矛盾。$\blacksquare$

### 7′.4 用于泛型数据：定理 A⁺
**定理 A⁺.** 设 $q_0\ge7$，$\varepsilon$ 小。存在剩余集 $\mathcal G^+\subset\mathfrak X_{q_0}$，使对 $x\in\mathcal G^+$ 与 $(\mathcal M_x,g_x)$ 的任何 $C^0\cap W^{1,p}_{loc}$ 延拓（$p>1$ 任意，$p=2$ 即 $\Gamma\in L^2_{loc}$），未来边界图中经 $\mathcal{CH}^+\cap\{u<u_f\}$ 到达的点是三维零测集。

*证明.* 由定理 D 只需证 (WB$_p$) 在剩余集上对 $\mathcal K=\mathcal{CH}^+\cap\{u<u_f\}$ 与一切 $p=1+1/n$ 成立（$p$ 越大越弱）。§5.4 的论证给出更强的形式：对 $x\in\mathfrak D$ 与球 $K'$，只要 $P$ 在 $K'$ 上的相对振幅 $\le\eta_0$，令 $X=\Omega^2\hat\chi$，
$$\int_{K'}(\bar X_E(1+e)+\Omega^2\mathrm{tr}\chi\,e')dy=-|K'|\,\overline{H(v)}+\mathcal E(v),$$
$$|\mathcal E|\le C|K'|\eta_0\int^ve^{-2\kappa_-(v-v')}|\tilde h|dv'+C_B\cdot(v^{q_0}\text{ 加权 }L^2\text{ 有限}).$$
原因：$X_E$ 的主部在 $K'$ 上相对于 $-H$ 只差 $O(\eta_0)$，它乘 $e$ 后只见到 $\int_{K'}|e|\le\eta_0|K'|$；有限部分乘有界系数仍有限；$\Omega^2\mathrm{tr}\chi=-\Omega^2\int\big(\frac12(\mathrm{tr}\chi)^2+|\hat\chi|^2\big)dV$ 由 (F3) 属于有限部分。引理 1 的证明（只用到 (1) 型不等式）与引理 2 给出 (WB$_p$)，且截断到 $v\le T$ 的泛函关于 $(e,e')$ 的下确界趋于无穷。相对振幅条件对满足 $r(K')<r_*(\mathrm{dist}(K',\mathcal P_x))$ 的球成立，$\mathcal P_x$ 为极点在 $\mathcal{CH}^+$ 上的像（零测），$r_*$ 在 $\mathfrak X_{q_0}$ 上一致。对每个有理球 $K'$，$\mathcal W_{K'}=\{x:r(K')<r_*(\mathrm{dist}(K',\mathcal P_x))\}$ 开，5.5 的论证说明爆破在 $\mathcal W_{K'}$ 中剩余，故 $\{x:x\notin\mathcal W_{K'}\text{ 或爆破}\}$ 在 $\mathfrak X_{q_0}$ 中剩余（$\partial\mathcal W_{K'}$ 无处稠密，补集内部无条件）。对可数个 $K',B,n$ 取交。含 $q\notin\mathcal P_x$ 的任意小球可用有理球从内部逼近，差集并入 $e$（把 $\eta_0$ 减半）。$\blacksquare$

### 7′.5 推论 D1：不需要泛型性的版本，并修复 (4.39)
**推论 D1.** 设特征数据满足 2604.04877 §4.1 的全部假设 (4.1)–(4.6)（整数 $q\ge7$，含下界 (4.3)）。则 (WB$_p$) 对一切 $p>1$ 在 $\mathcal{CH}^+\cap\{u<u_f\}$ 上成立，这里允许 $\eta_0=\eta_0(q)$ 依赖点 $q$（定理 D 的证明只用到这一点）。因此定理 D 的结论成立。

*证明.* 记权指数为 $\mathsf q$。同引理 4，现在 $\ell=2$ 的五个方位模都可能出现：$f=\sum_mh_m(v)P_m(v,y)+(\text{有限})$，$P_m=\varpi(v,y)Y^{[2]}_{m2}(\theta)e^{im\varphi_=}|_{\Pi(v,\theta)}$，$\varpi$ 为公共因子（$|\varpi|\sim1$，等度连续，$\partial_v\varpi$ 有界），$\Pi(v,\cdot)\to\Pi_\infty$。令 $\mathbf h=(h_m)$，$m(T)=\|\mathbf h\|_{\mathsf q,T}^2\to\infty$，至多多项式增长，故存在 $T_j\to\infty$ 使 $m(T_j+1)\le2m(T_j)$。再取子列，使归一化 Gram 矩阵 $M_{T_j}=m(T_j)^{-1}\int_1^{T_j}v^{\mathsf q}\,\mathbf h\otimes\bar{\mathbf h}\to M_\infty\ge0$，$\mathrm{tr}M_\infty=1$。对点 $y_0$ 令 $\tilde h(v)=\sum h_mP_m(v,y_0)$，则
$$\|\tilde h\|^2_{\mathsf q,T_j}\ge c\,(\mathbf c\cdot M_\infty\bar{\mathbf c}-o(1))\,m(T_j)-C,\qquad \mathbf c=\big(Y^{[2]}_{m2}e^{im\varphi_=}\big)(\Pi_\infty(\theta_0)).$$
五个球谐线性无关且实解析，$\ker M_\infty$ 是真子空间，故对几乎每个 $\theta_0$，$\mathbf c\cdot M_\infty\bar{\mathbf c}=:c(\theta_0)>0$。取 $K'\ni y_0$ 足够小，$P_m$ 在 $K'$ 上振幅 $\le\eta$。若 (WB$_p$) 的积分有限，则由引理 2，$\Omega^2$ 倍的平均量属于 $v^{\mathsf q}$ 加权 $L^2$，从而（(1) 的形式）$\|H\|_{\mathsf q,T}\le C'+C(\eta+\eta_0)m(T)^{1/2}$，$H$ 为 $\tilde h$ 的卷积；(2) 的推导用 $|\tilde h'|\le C|\mathbf h|+g_1$ 给出 $\|\tilde h\|^2_{\mathsf q,T}\le (Cm(T+1)^{1/2}+C')\|H\|_{\mathsf q,T+1}+C'$。取 $T=T_j$：$c\,c(\theta_0)m(T_j)\le C(\eta+\eta_0)m(T_j)+C''m(T_j)^{1/2}+C''$，$\eta,\eta_0$ 相对 $c(\theta_0)$ 小时与 $m(T_j)\to\infty$ 矛盾。$\blacksquare$

同一论证（把 $e$ 换成一致小扰动 $\hat\varepsilon$）说明：对每个 $W$ 存在 $K\subset W$ 与 $\hat\varepsilon$ 使 (4.39) 成立。所以 2604.04877 的 Theorem 1.2 第 3 部分在把 Theorem 4.38 弱化为"存在 $K$"后仍然成立，Sbierski 判据只需要这个弱化形式。

**推论 D2（整体拼接原则）.** 设 $\mathcal M$ 整体双曲，其延拓的未来边界图上几乎每个点都经可数个满足 (G1)(G2)(WB$_2$) 的零边界片之一到达。则矛盾，即不存在这样的 $C^0\cap W^{1,2}_{loc}$ 未来延拓：边界图有正的三维测度，而它是可数个零测集之并。两片 $\mathcal{CH}^+$ 相交的二维角（分岔球）自动可忽略：若 (9) 右端沿到达角的竖线可积，则步骤 1 给出 $a_T,b_T\le L$，边界下方厚 $d$ 的柱体图体积 $\gtrsim d|\mathcal X_L|$，而它落在 $\{|u-u_*|,|V|\le CLd\}$ 中，体积 $\lesssim L^2d^2$，$d\to0$ 得 $|\mathcal X_L|=0$。
因此对 Dafermos–Luk 双端内部情形（未来边界整个是分岔 $\mathcal{CH}^+$），只要两侧都满足 (WB$_2$)，就得到**完整的** $C^0\cap W^{1,2}_{loc}$ 未来不可延拓。

## 7″. 线性形式的判据与不需要任何下界或渐近结构的泛型性（定理 D″、G、G′）

§5 的定理 A 依赖 2604.04877 的精细结构 (F4)。本节给出更短、更强的途径：把定理 D 的结论改写成关于剪切的**线性、检验函数与 $V$ 无关**的条件，它的失败集天然是 $F_\sigma$，然后用一个晚到脉冲直接证明贫乏。

### 7″.1 定理 D″
沿 $\partial_V+b$ 的流取母线标号 $\theta_*$（在 $V=0$ 处归一化），$E_A$ 取 $\nabla\!\!\!/_4E_A=0$、在 $V=0$ 处归一化的标架，$s_*,\mathrm{tr}\chi_*$ 为在此标号与标架下的量。设 (G1)(G2)，并设在 $v$ 归一化下 $\mathsf X:=|V||\chi|$ 满足 $\int\sup_y\mathsf X^p\,dv<\infty$，$b$ 的前二阶角向导数在 $L^1_V$ 中一致有界。（对 Dafermos–Luk 解成立：$\sup_u$ 可移到 $v$ 积分内，因为 $X$ 沿 $u$ 的输运方程给 $\sup_u|X(u,v)|\le C|X(u_1,v)|+Ce^{-cv}$；$p<2$ 时由 $\int v^{1+2\nu}\mathsf X^2dv<\infty$ 与 Hölder 得 $\mathsf X\in L^p_v$，$p\ge1$。）

**定理 D″.** 设 $1<p\le2$，且存在 $C^0\cap W^{1,p}_{loc}$ 延拓使 $|\mathcal X|>0$。则存在紧盒 $K\subset\mathcal K$ 与 $0\ne\mathfrak m\in L^\infty(K;\mathbb C)$，使
$$\sup_{\|\varrho\|_{C^1_c(K)}\le1}\int_{-\delta_1}^0\Big|\int_K\varrho\,\big(\bar s_*\mathfrak m+\tfrac12\mathrm{tr}\chi_*\overline{\mathfrak m}\big)\,du\,d\theta_*\Big|^pdV<\infty .\tag{11}$$

*证明.* 在定理 D 的步骤 3 中，常数只依赖 $\|\varphi\|_{C^1}$，且 $\varphi$ 可随 $V$ 变化（只要 $C^1$ 一致有界），用来吸收 $\sqrt\gamma\,\partial\theta/\partial\theta_*$。步骤 5 的恒等式给出 (11)，其中 $\mathfrak m$ 换成 $\mathfrak m^V=\kappa(N_1F+iN_2F)$。在所选标架中 $r_4=0$，而 (8) 中的 $r_A$ 仍有界：$E_4r_A=R(E_4,E_A,E_1,E_2)+\underline\eta*\chi$，由 Codazzi 右端为 $O(|\nabla\!\!\!/\chi|+|\chi|)$，在 $L^1_VL^\infty$ 中（Dafermos–Luk 解满足；一般情形作为假设加入）。由 (6)(7)，沿母线 $|\mathfrak m^V-\mathfrak m^0|\le C\int_V^0(1+\mathsf G1_Q)dV'$。于是误差项满足
$$\int\Big|\int_K|\chi||\mathfrak m^V-\mathfrak m^0|dy\Big|^pdV\lesssim\int\frac{\sup_y\mathsf X^p}{|V|^p}\,|V|^{p-1}\Big(\int_K\!\int_V^0(1+\mathsf G^p)dV'dy\Big)dV\lesssim\int\sup_y\mathsf X^p\,dv<\infty .$$
所以 (11) 对 $\mathfrak m=\mathfrak m^0$ 成立。由定理 D 步骤 5 末尾，在 $\mathcal K_*$（正测）上 $\mathfrak m^0$ 不能对一切 $F_1$ 为零，取这样的 $F$ 与 $K$。$\blacksquare$

### 7″.2 定理 G（事件视界特征数据，无条件引用 Dafermos–Luk 型上界）
**定理 G.** 设 $\mathfrak X_{q_0}$ 如 §2（$\varepsilon$ 小）。存在剩余集 $\mathcal G\subset\mathfrak X_{q_0}$，使对 $x\in\mathcal G$、任何 $p>1$ 与 $(\mathcal M_x,g_x)$ 的任何 $C^0\cap W^{1,p}_{loc}$ 延拓，经 $\mathcal{CH}^+\cap\{u<u_f\}$ 到达的延拓边界点是三维零测集。

与定理 A⁺ 的结论相同，但证明**不用** 2604.04877 的下界理论（其 §5、§7、§8），只用上界（其 Theorem 6.7、Proposition 4.40，即 Dafermos–Luk 与 [22]）。

*证明.* **(a) 坏集是可数个闭集之并.** 取可数个避开两极的有理盒 $K$，$C_c^1(K)$ 中的可数 $L^1$ 稠密族 $\{\phi_j\}$，$p_l=1+1/l$。令 $\mathfrak B_{K,j,l,n}$ 为如下 $x$ 的集合：存在 $\mathfrak m$，$\|\mathfrak m\|_{L^\infty(K)}\le n$，$|\int_K\phi_j\mathfrak m|\ge\frac1n$，且 (11) 对 $p=p_l$、$\delta_1=\frac1n$ 成立，左端 $\le n$。由定理 D″，若 $x$ 不在这些集合之并中，结论成立。每个 $\mathfrak B$ 是闭集：设 $x_i\to x$，$\mathfrak m_i\rightharpoonup^*\mathfrak m$（子列）；固定 $V<0$ 与 $\varrho$，$s_*(x_i;V,\cdot)\to s_*(x;V,\cdot)$ 一致（有界 $v$ 的 Cauchy 稳定性，加上 $\theta_*$、标架在 $V=0$ 归一化时所需的 $\int_V^0\sup(|\partial b|+|\chi|)$ 尾项一致小），故内层积分收敛，对 $V$ 用 Fatou。

**(b) 坏集无处稠密.** 设 $\mathfrak B=\mathfrak B_{K,j,l,n}$ 含非空开集 $\mathcal O$。由引理 3 的截断（取 $\delta=0$），存在 $x_0\in\mathcal O$，其 $\mathcal H^+$ 共形类在 $v\ge v_1$ 恰为 Kerr。于是 (4.1) 对 $x_0$ 以**任意**指数成立，由 2604.04877 Theorem 6.7，在视界邻近区 $x_0$ 与 Kerr 之差为 $O(v^{-\mathcal Q})$，$\mathcal Q$ 任意（高指数下的范数只有限而不小；但 $\mathcal H^+$ 数据在 $v\ge v_1$ 恰为 Kerr，取 $v_2$ 大，以 $\underline C_{v_2}$ 为新初始面，平移后的数据在任意指数下都小，再用该定理）。

固定小 $w>0$（只依赖 $n,K,j$），取实函数 $\psi$，支在 $[0,w]$，$|\psi|\le1$，$\int\psi=0$，$\int\psi^2\ge cw$；$\Psi'=\psi$。令 $x_R$ 为：在 $\mathcal H^+$ 的共形度量上加 $\delta\Psi(v-R)\,S$，$S$ 为 $S(m,m)=\sin^2\theta$ 的光滑对称无迹张量，$\delta=R^{-M}$。约束沿 $\mathcal H^+$ 重解（引理 3 的 ODE），$v\le R$ 部分只因 Raychaudhuri 从无穷积分而改变 $O(\delta^2)$ 的量，（$\int\psi=0$ 且 $S$ 轴对称，故挠率方程从无穷积分到 $v<R$ 的一阶项也消失），$\underline H_1$ 上随之重解约束；改变后的数据与 $x_0$ 之差在每个半范下 $O(R^{C}\delta)$。$M$ 大时 $x_R\in\mathcal O$（$R\ge R_0$）。

*平移.* 令 $\bar v=v-\frac R2$，$\bar u=u+\frac R2$。限制到 $\{\bar v\ge1,\bar u\le u_f\}$：初始面 $\{\bar v=1\}$ 位于视界邻近区，那里 $x_R$ 与 Kerr 之差 $O(R^{-\mathcal Q})+O(\delta^2R^C)$；$\mathcal H^+$ 上差为 $O(\delta)$，支在 $\bar v\in[\frac R2,\frac R2+w]$，外加 $O(\delta^2)$。Kerr 在平移下不变。Dafermos–Luk 定理与 [22] 的界关于数据大小是**线性**的（$\mathcal N\le C\varepsilon^2$ 对 $\mathcal D\le\varepsilon^2$，见 1710.01722 (4.25)–(4.26)），加权 $L^2_v$ 范数对脉冲给出的因子 $R^{C}$ 在窗口内两侧相消。故在窗口 $\mathcal S=\{R\le v\le R+w\}$，$u\le u_1:=u_f-\frac R2$ 上，以 $\sim$ 记与 Kerr 之差，$X=v$ 归一化剪切：
$$\sup_u\|\nabla\!\!\!/^{\le2}(\widetilde X,\widetilde{\mathrm{tr}X})\|_{L^2_v(\mathcal S)L^2(S)}\le C\delta w^{1/2}.$$
其余量 $D\in\{\tilde\gamma,\widetilde{\log\Omega},\tilde b,\tilde\eta,\tilde{\underline\eta},\tilde{\underline\chi},\tilde{\underline\omega}\}$ 在 $v=R$ 处为 $O(R^{-\mathcal Q}+\delta^2R^C)$，其 $\partial_v$ 方程右端由 $\nabla\!\!\!/^{\le1}\widetilde X$ 与有界系数构成，故在 $\mathcal S$ 上 $D=O(\delta w)$（相差若干角向导数，用高阶范数补）。$\widetilde{\mathrm{tr}X}=O(\delta w+\delta^2 R^C)$：在 $\mathcal H^+$ 上 Kerr 剪切为零，Raychaudhuri 给 $O(\delta^2)$，再沿 $u$ 积分 $\partial_u\mathrm{tr}X=-\mathrm{tr}\underline\chi\,\mathrm{tr}X+2\Omega_v^2(-K+\mathrm{div}\eta+|\eta|^2)$ 之差，源为 $O(\delta w)$，$\Omega_v^2$ 在正则规范下沿 $u$ 可积。
$X$ 沿 $u$ 的方程
$$\nabla_u\hat X=-\tfrac12\mathrm{tr}\underline\chi\,\hat X+\Omega_v^2(\nabla\!\!\!/\hat\otimes\eta+\eta\hat\otimes\eta)-\tfrac12\mathrm{tr}X\,\hat{\underline\chi}$$
在正交标架下对复标量 $X=\hat X_{11}+i\hat X_{12}$ 是**无 $\bar X$ 项**的标量输运，因此
$$X_{x_R}(u,v,\theta)=\tfrac\delta2\,\psi(v-R)\,\Lambda(u,\theta)\sin^2\theta+O(\delta w)+O(e^{-cR}+R^{-\mathcal Q}+\delta^2R^C),\tag{12}$$
$\Lambda\in\mathbb C^*$，$|\Lambda|\sim1$，$C^1$ 一致有界；先对 $u=u_1$ 成立。

*从 $u_1$ 到 $K$.* 对 $u\in[u_1,\sup K_u]$、$v\ge R$，$\Omega_v^2\le Ce^{-2\kappa_-(u+v)}\le Ce^{-\kappa_-R}e^{-2\kappa_-(u-u_1)}$，$\int|\underline\chi|du\le C$ 一致（Dafermos–Luk 对 $x_R$ 的界）。故 $\mathrm{tr}X$ 仍为 $O(\delta w)+\cdots$，$X$ 只乘以有界非零的输运因子并加上同样大小的误差：(12) 在 $K$ 上成立，$\Lambda=\Lambda_R$ 在 $C^1(K)$ 中一致有界且有一致正下界。$\theta_*$ 与 $\theta$ 在窗口内之差为 $o(1)$，标架差 $o(1)$，已含于 $\Lambda_R$。

*矛盾.* 取 $x_R\in\mathfrak B$ 对应的 $\mathfrak m_R$，$\varrho_R=c_0\,\phi_j/(\overline{\Lambda_R}\sin^2\theta)$，$c_0$ 使 $\|\varrho_R\|_{C^1}\le1$（$K$ 避开两极）。令 $\mathcal A(v)=\int_K\varrho_R(\bar X\mathfrak m_R+\frac12\mathrm{tr}X\overline{\mathfrak m_R})$。由 (11)，$\int e^{2\kappa_-(p-1)v}|\mathcal A|^pdv\le C n$，故 $\big|\int\psi(v-R)\mathcal A\,dv\big|\le C_ne^{-2\kappa_-(1-1/p)R}$。另一方面由 (12)
$$\Big|\int\psi(v-R)\mathcal A\,dv\Big|\ \ge\ \tfrac{c_0}2\delta\int\psi^2\cdot\tfrac1n-C\,n\,\delta w\cdot w-C_n(e^{-cR}+R^{-\mathcal Q}+\delta^2R^C)\ \ge\ c\,\delta w\Big(\frac{1}{n}-C'nw\Big)-\cdots .$$
取 $w=w(n)$ 小、$\mathcal Q>2M$、$R\to\infty$，左端指数小而右端 $\ge c_n R^{-M}$，矛盾。$\blacksquare$

要点：检验函数 $\mathfrak m_R$ 依赖于解且未知，但**与 $v$ 无关**，所以一个 $v$ 方向的窄脉冲就能探测到它；泛型性不需要知道解本身的晚期渐近。

**推论 G1（双端内部的整体不可延拓；依赖 Dafermos–Luk 预告的定理）.** 考虑分岔零面 $\mathcal H_1^+\cup\mathcal H_2^+$ 上的光滑真空特征数据，两端各以定理 G 的意义趋于 $|a|\neq0$ 的次极端 Kerr 且整体接近。1710.01722 Theorem 3（标为 to appear）称其发展以完整的分岔 $\mathcal{CH}^+$ 为未来边界，度量 $C^0$ 延拓。若该定理成立且带有一致到分岔球的 (G2) 型积分界，则剩余集中的数据满足：其最大整体双曲未来发展**不存在**任何未来 $C^0\cap W^{1,p}_{loc}$ 延拓，$p>1$。
*证明.* (12) 沿 $u$ 的输运在 $\mathcal{CH}^+$ 的整段内部成立（只用 (G2) 型界与 $\int|\underline\chi|du<\infty$），故定理 G 的论证对每个紧盒 $K\subset\mathcal{CH}_1^+$（及对称地 $\mathcal{CH}_2^+$）适用；一端的脉冲在晚 $v$，不影响另一端的论证，两个剩余集取交。延拓的未来边界图有正的三维测度，其点或经 $\mathcal{CH}^+_1$、$\mathcal{CH}_2^+$ 的内部到达（零测），或经分岔球到达（推论 D2 的体积论证，零测），矛盾。$\blacksquare$

### 7″.3 定理 G′（渐近平坦 Cauchy 数据）
设 $\mathfrak M$ 为光滑渐近平坦真空数据的 Polish 空间，拓扑由可数个多项式加权 $C^k$ 半范给出；$\mathcal U\subset\mathfrak M$ 开，满足

**(S)** 由三条组成：
- **(S1)（固定低阶，一致）** 对 $x\in\mathcal U$，发展含收敛到次极端 Kerr（$0<|a_x|<M_x$，参数连续依赖 $x$）的外区与内部类空面 $\Sigma_0=\{u+v=C_R\}$；$\Sigma_0$ 上的数据与 Kerr 之差以 Dafermos–Luk 要求的速率衰减，在某个**固定**阶上局部一致。
- **(S2)（任意阶，逐点）** 对稠密子集 $\mathcal U'$ 的每个**固定** $x_0$，$\Sigma_0$ 上任意阶单位尺度导数也有界并衰减（常数可依赖 $x_0$ 与阶数），且外区有规范使 $|\partial^k(g-g_{Kerr})|\lesssim_k r^{-2}+r^{-1}\langle u\rangle^{-1-\nu}$（$k\ge1$）。
- **(S3)（角向正则性的持续）** Dafermos–Luk 解若在 $\Sigma_0$ 上有 $N$ 阶角向导数的相应界，则在 $\{u\le u_f\}$ 内也有，常数只依赖这些界。（他们的方案只对易 $\nabla\!\!\!/$，高于闭合阶的估计关于最高阶是线性的。）

注意不能要求脉冲解 $x_R$ 有一致的 $N$ 阶全导数界：$\partial_v^N$ 作用于宽 $R^{-1}$ 的脉冲给出 $R^{N-M}$，而下面 $N\sim16M$。所需的只是 $x_R$ 的 $N$ 阶**角向**界，它由引理 5（只对易角向场）与 (S3) 给出。

不要求 Price 律、不要求晚期展开、不要求 b-正则性。

**引理 5（外段长平板，$r_1\le r$，$r_-<r_1<r_+$）.** 设 $x_0\in\mathcal U'$，$x_R$ 为在 $\{r\ge R\}$ 处加入宽 $w$、角向光滑、归一化为"$r=1$ 处振幅 $\delta$"的入射脉冲。以 $g_0$ 为背景取调和映照规范，$h=g_{x_R}-g_0$。则 $\delta=R^{-M}$（$M$ 大）时 $h$ 在整个平板存在到 $\{r=r_1\}$，$\sup_t\|\partial^{\le k}\partial h\|_{L^2}\le C_k(w)\,\delta$，$C_k(w)$ 与 $R$ 无关，且
$$h=\delta\,r^{-1}\Psi(v-R)\,\mathcal T S+h',\qquad \sup_t\|\partial h'\|_{L^2}\le C\delta w^{3/2}\ (\text{主项为 }\sim\delta w^{1/2}),$$
$\mathcal T$ 为沿 $\underline C_v$ 母线的（可逆、一致有界的）输运。以上对角向场 $Z^{\le N}$ 作用后同样成立，$N$ 任意，常数依赖 $N$ 与 $x_0$ 但**不依赖** $w,R$。
*证明.* 约化方程为 $g^{\mu\nu}\nabla^0_\mu\nabla^0_\nu h=\mathrm{Riem}^0*h+Q(\nabla^0h,\nabla^0h)$。在 $\{v\ge R\}\cap\{v\le R+w\}$ 上 $h$ 于 $v=R$ 为零，$\{v=R+w\}$ 是入射零面，对 $T=\partial_t$ 乘子通量符号有利。能量恒等式的误差：(i) $\pi^{(T)}=\mathcal L_Tg_0=O(r^{-1}\langle u\rangle^{-1-\nu})$，平板上 $r\simeq(R-u)/2$，沿 $u$ 可积；(ii) $\mathrm{Riem}^0*h\cdot\partial_th$，$|\mathrm{Riem}^0|\lesssim r^{-3}+r^{-1}\langle u\rangle^{-1-\nu}$，由 $v$ 方向 Poincaré 不等式 $\|h\|\le Cw\|\partial h\|$，沿 $u$ 可积；(iii) 与 $\partial^k$ 对易的系数 $|\partial^{\ge1}g_0|\lesssim r^{-2}+r^{-1}\langle u\rangle^{-1-\nu}$，可积；(iv) $Q$：$\|\partial h\|_{L^\infty}\le C\delta$，时间长 $R$，贡献 $C\delta R\ll1$。故 $r\ge R_0$ 上 Gronwall 常数为 $O(1)$。只用 $Z^i$（切于 $g_0$ 的双零球面）对易时，$[\Box_{g_0},Z]$ 中没有 $\partial_v^2$ 项（$g_0^{vv}=0$，$Zv=0$），$\partial_u\partial_vh$ 用方程本身换成 $\nabla\!\!\!/^2h$ 与低阶项，其余二阶项至少含一个角向导数，可由 $Z^{\le i}h$ 的能量控制，系数同样可积；$Q$ 对最高阶是线性的，其低阶因子用固定个 $\partial$ 导数的 Sobolev 界 $C\delta w^{-C}\ll R^{-1}$。所以角向各阶的常数与 $w$ 无关。从 $r=R_0$ 到 $r_1$，$t$ 方向长度有界，系数一致光滑，常数 $O(1)$（$T$ 在能层内不类时，此处改用任一类时乘子）。
主项：取 $v$ 为 $g_0$ 的光学函数，振幅沿 $\nabla v$ 平行移动并乘以 $(\text{面积})^{-1/2}$，则 $\psi'$ 与 $\psi$ 阶误差都消去，余项为 $\Psi\cdot O(r^{-3}+r^{-1}\langle u\rangle^{-1-\nu}r^{-1})$，$|\Psi|\le w$，其 $L^1_tL^2$ 范数 $\le C\delta w^{3/2}$（球面面积 $r^2$ 与振幅 $r^{-1}$ 相消）；再加 $O(\delta^2R^C)$ 的约束与规范修正。$\square$

由引理 5，$\{u+v=C_R\}$ 上 Dafermos–Luk 数据差为 $O(\delta w^{1/2})$（剪切，$L^2_v$），$h=\int\partial h\,dv$ 与由度量代数决定的规范量差为 $O(\delta w)$，剪切差的主部为 $\frac\delta2\psi\mathcal TS$。

**引理 6（内段长平板；极化估计，用窄窗口换导数损失）.** 设两解 $x_1,x_2$ 在 Dafermos–Luk 规范下于 $v\le R$ 相同，且对 $i\le N$ 一致满足（由引理 5 与 (S3)，对 $x_0$、$x_R$ 成立，$C_N$ 与 $R$ 无关）（$X,\mathrm{tr}X$ 为 $L:=\partial_v+b$ 归一化的剪切与膨胀，$\Omega_v^2$ 为 $(u,v)$ 归一化）
$$\sup_u\|\nabla\!\!\!/^i(X,\mathrm{tr}X)\|_{L^2_v([R,R+w])L^\infty}+\sup|\nabla\!\!\!/^i(\eta,\underline\eta,K)|+\int\sup_{v,\theta}\big(|\nabla\!\!\!/^i\underline\chi|+\Omega_v^2\big)du\le C_N .$$
记 $D$ 为两解之差，$\mathfrak d_A$、$\mathfrak d_B$ 为 $\{u+v=C_R\}$ 上 $D(X,\mathrm{tr}X)$ 的 $L^2_v$ 范数与其余量之差的上界（含 $N$ 阶角向导数）。则对 $k+4j\le N$，在 $\{R\le v\le R+w,\ u+v\ge C_R,\ u\le u_f\}$ 上
$$\mathcal A_k:=\sup_u\|\nabla\!\!\!/^{\le k}D(X,\mathrm{tr}X)\|_{L^2_vL^\infty}\le C_j(\mathfrak d_A+\mathfrak d_B)+(C_jw^{1/2})^j,$$
$$\mathcal B_k\le C\mathfrak d_B+Cw^{1/2}\big(\mathcal A_{k+2}+\mathcal B_{k+2}\big),$$
$\mathcal B_k$ 为 $D(\gamma,\log\Omega,b,\eta,\underline\eta)$ 的 $\sup$ 与 $\int\sup|\nabla\!\!\!/^{\le k}D(\underline\chi,\partial_u\log\Omega)|du$ 之和。

*证明.* 用 Codazzi 方程 $\beta=-\mathrm{div}\hat\chi+\frac12\nabla\!\!\!/\mathrm{tr}\chi+\chi*(\eta,\underline\eta)$ 与 Gauss 方程 $\rho=-K+\frac12\hat\chi\cdot\hat{\underline\chi}-\frac14\mathrm{tr}\chi\,\mathrm{tr}\underline\chi$ 消去曲率，零结构方程在允许损失角向导数时自身封闭：
$$L\gamma=2(X+\tfrac12\mathrm{tr}X\gamma),\quad L\eta=\nabla\!\!\!/X+\nabla\!\!\!/\mathrm{tr}X+X*(\eta,\underline\eta),\quad \underline\eta=-\eta+\nabla\!\!\!/\log\Omega^2,$$
$$L\underline\chi=\Omega_v^2(\nabla\!\!\!/\underline\eta+\underline\eta^2+K)+X*\underline\chi,\quad L\partial_u\log\Omega=\Omega_v^2(K+\eta*\underline\eta+\cdots)+X*\underline\chi,\quad \partial_ub=2\Omega_v^2(\eta-\underline\eta)^\sharp,$$
$$\partial_u(X,\mathrm{tr}X)=\underline\chi*(X,\mathrm{tr}X)+\Omega_v^2(\nabla\!\!\!/\eta+\eta^2+K).$$
取差。前两行除 $b$ 与 $\log\Omega$ 外都是 $L$ 方程，在 $v=R$（或 $\{u+v=C_R\}$ 的 $O(w)$ 段）从 $0$（或 $\mathfrak d_B$）出发，在长度 $\le w$ 的区间上积分，$X$ 因子用 Cauchy–Schwarz 给 $w^{1/2}$；$\underline\chi$ 与 $\partial_u\log\Omega$ 的右端每项含 $\Omega_v^2$、$\underline\chi$ 或 $D\underline\chi$，故 $\int du$ 范数封闭。$D\log\Omega$、$Db$ 再沿 $u$ 积分得到。这给出 $\mathcal B_k$ 的估计。最后一行沿 $u$ 积分，$\int(|\underline\chi|+\Omega_v^2)du\le C$，Gronwall 给 $\mathcal A_k\le C(\mathfrak d_A+\mathfrak d_B+\mathcal B_{k+2})$。合并：$\mathcal A_k+\mathcal B_{k+2}$ 满足 $a_k\le C\mathfrak d+Cw^{1/2}a_{k+4}$，迭代 $j$ 次，末项用先验界 $a_N\le C_N$。$\square$

要点：导数损失的代价是 $(Cw^{1/2})^j$ 中的 $j$；脉冲只需多项式小（$\delta=R^{-M}$），取 $w=R^{-1}$、$j=4M+4$ 就使末项 $\ll\delta w$。常数与平板在 $u$ 方向的长度无关。

**引理 7.** 在 (S2)(S3) 下，$x\in\mathcal U'$ 的 $\partial_v^kX$、$\partial_v^k\mathrm{tr}X$ 在 $K\times\{v\ge v_0\}$ 上对每个 $k$ 有界。
*证明.* 对 $k$ 归纳。$[\partial_u,L]=-2\Omega_v^2(\eta-\underline\eta)\cdot\nabla\!\!\!/$。对最后一行作用 $L^k$，除 $\underline\chi*L^kX$ 外，各项形如（$\Omega_v^2$ 或 $\underline\chi$）乘已知有界量：$L^{\le k}\underline\chi$、$L^{\le k}\eta$、$L^{\le k}K$ 由前两行化为 $L^{\le k-1}X$ 与角向导数，且 $L^i\underline\chi$ 保持含 $\Omega_v^2$ 或 $\underline\chi$ 因子；$L\log\Omega$ 由 $\partial_uL\log\Omega=\Omega_v^2(\cdots)+X*\underline\chi$ 有界。沿 $u$ 从 $\Sigma_0$ 积分即得。$\square$

**定理 G′.** 在 (S) 下，存在剩余集 $\mathcal G\subset\mathcal U$，使 $x\in\mathcal G$ 时，经 $\mathcal{CH}^+\cap\{u<u_f\}$ 到达任何 $C^0\cap W^{1,p}_{loc}$ 延拓（任意 $p>1$，含 $\Gamma\in L^2_{loc}$）的边界点为三维零测集。

*证明.* (a) 与定理 G 相同。(b) 设闭坏集 $\mathfrak B$ 含开集 $\mathcal O$。取 $x_0\in\mathcal O\cap\mathcal U'$，$w=R^{-1}$，$\psi(v)=\psi_0(v/w)$，$\psi_0\in C_c^\infty(0,1)$ 对次数 $\le k_0$ 的多项式正交，$x_R$ 如引理 5，$\delta=R^{-M}$（$x_0$ 在 $r\ge R$ 恰为 Kerr，脉冲的 $O(\delta)$ 部分取 §6′ 的 Hertz 势产生的、支在壳 $[R,R+w]$ 的精确线性化解，故一阶约束误差为零）；二阶约束修正 $O(R^{C}\delta^2)$ 支在 $r\ge R$，因此 $\{v\le R\}$ 中 $x_R=x_0$（用 2210.09437、2308.13031 的局部化解算子，外端 Kerr 参数随之改变）。$M$ 相对 $\mathcal O$ 所用的有限个半范取大，则 $x_R\in\mathcal O$。由引理 5、6 与 $\hat X$ 沿 $u$ 的标量输运（同 (12)，用于差），在 $K$ 上
$$X_{x_R}-X_{x_0}=\tfrac\delta2\psi(v-R)\Lambda_R\,p+\mathcal E,\qquad \|\mathcal E\|_{L^2_v}+\|\mathrm{tr}X_{x_R}-\mathrm{tr}X_{x_0}\|_{L^2_v}=O(\delta w^{3/2}),\tag{13}$$
主项 $L^2_v$ 范数 $\sim\delta w^{1/2}$，$|\Lambda_Rp|\sim1$ 于 $K$（$S$ 选在到达 $K$ 的母线附近非零），$C^1$ 一致有界。
设 $\mathfrak m_R$ 为 $x_R\in\mathfrak B$ 对应的函数，$\varrho_R=c_0\phi_j/(\overline{\Lambda_Rp})$，$\mathcal A(v)=\int_K\varrho_R(\bar X_{x_R}\mathfrak m_R+\frac12\mathrm{tr}X_{x_R}\overline{\mathfrak m_R})$。由坏集定义 $|\int\psi(v-R)\mathcal A\,dv|\le C_ne^{-2\kappa_-(1-1/p)R}$。另一方面
- 脉冲主项给 $\ge c_n\delta w$；$\mathcal E$ 给 $\le C_n\delta w^{3/2}w^{1/2}=C_n\delta w^2$；
- $x_0$ 自身：因 $\mathfrak m_R$ **与 $v$ 无关**，$\big|\int\psi(v-R)\int_K\varrho_R(\bar X_{x_0}\mathfrak m_R+\cdots)\big|\le C_nw^{k_0+2}\sup|\partial_v^{k_0+1}(X_{x_0},\mathrm{tr}X_{x_0})|\le C_nR^{-k_0-2}$（引理 7），取 $k_0\ge M$ 即 $\ll\delta w=R^{-M-1}$。

故 $e^{-cR}\gtrsim R^{-M-1}$，$R\to\infty$ 时矛盾。$\blacksquare$

**不需要 Price 律**：$x_0$ 的尾巴无论大小、无论主项是否为零，都因在 $v$ 方向光滑而被窄脉冲 $\psi$ 滤掉。

**(S) 的现状：近次极端 Kerr 的具体数据类.** 取 Hintz 2606.28253 Theorem 13.1 的类：$b_0=(m_0,a_0)$，$0<|a_0|<m_0$，取 $E_0=\varnothing$：$\gamma-\gamma_{b}\in H_b^{\infty,3+\epsilon_0}$、$k-k_b\in H_b^{\infty,4+\epsilon_0}$，$b=(m,a)$（$a\in\mathbb R^3$）在 $b_0$ 附近变（见其 Remark 13.2），以 $b$ 与余项的全部半范赋 Fréchet 拓扑（余项范数是 $L^2$ 型的，截断尾项收敛；若 $E_0\ne\varnothing$，紧集外恰为 Kerr 的数据不稠密），$\mathcal U$ 为在固定阶 $d$ 上小的开集。读过的陈述：小性只要求在固定阶 $d$，结论 $h$ 在 $K^+$ 处属于 $H_b^{\infty,2+\epsilon_K}$，即时间区域紧空间内 $O(t^{-2-\epsilon_K})$，且任意阶 $(t\partial_t,\partial_x)$ 导数保持该衰减，解一直给到视界内 $r=\mathfrak m_0$；其说明 (1) 称 Dafermos–Luk 的 (4.2)–(4.3) 满足。$\mathcal U'$：紧集外恰为 Kerr 的数据。脉冲的 $O(\delta^2)$ 荷改变中，质量、角动量在该类允许范围内；线动量会产生 $r^{-1}$ 阶 boost 项，不在该类中，需用三参数的奇宇称附加脉冲把线动量调为零（$|S|^2$ 取偶，交叉项 $\int S\cdot S_jn_i$ 非退化，隐函数定理）。
对应关系：(S1) 需要定理结论在固定阶上对数据局部一致；(S2) 即 $H_b^{\infty,\cdot}$ 结论；(S3) 在较强的权（$q\ge7$）下由 2604.04877 Proposition 6.56 给出（还含 $(\Omega^2\nabla\!\!\!/_4)^k$），此处衰减较慢，要按同一方案重做。尚未核对：(α) (S1) 的局部一致性与连续性（定理以"存在"形式陈述，但其证明中 Nash–Moser 一步注明所得解满足 tame 估计，由此应得局部一致界；对数据的连续性未核）；(β) $\mathcal U'$ 在 $\mathfrak M$ 中稠密的细节：在半径 $\rho$ 处截断并胶合 Kerr，线动量误差 $o(\rho^{-2-\epsilon_0})$、质心误差 $o(\rho^{-1-\epsilon_0})$ 用换一张渐近适配的 Cauchy 面消去，量级上与权相容，未写全；(γ) $\Sigma_0$ 处从调和规范到双零规范的转换；(δ) (S3) 在较慢衰减下的写出。因此定理 G′ 标为条件性。

**注（用逐母线判据的平行证明，互相印证）.** 若改用 Y. Li（hexagon 2612.01346, Theorem 4.1、4.2）的局部判据"正测度族穿越 ⇒ 终点标签处 $\int|\hat\chi|^pdV<\infty$（$1<p\le2$）"，坏集可取
$$\mathfrak B'_{K,l,n}=\Big\{x:\ \Big|\Big\{y\in K:\int_{-1/n}^0|\chi_x(V,y)|^{p_l}dV\le n\Big\}\Big|\ge\tfrac1n\Big\},$$
由 Fatou 与上半连续性它是闭集。若 $x_R\in\mathfrak B'$，则在测度 $\ge\frac1n$ 的 $y$ 上 $|\int\psi(v-R)X_{x_R}(v,y)dv|\le C_ne^{-2\kappa_-(1-1/p_l)R}$，而 (12)（或 (13) 加引理 7）逐点给出 $\ge c\delta w$，矛盾。所以定理 G、G′ 也可由该文判据加本节的脉冲输运得到；两条判据（本稿 D″ 与该文 4.1）的证明彼此不同。该文假设 (4.1) 中的角向 Lipschitz 包络与 $\int(V_*-V)M^2dV<\infty$ 在 Dafermos–Luk 界下成立（$M=|V|^{-1}\sup|\nabla\!\!\!/^{\le1}X|$，该矩即 $\int\sup|\nabla\!\!\!/^{\le1}X|^2dv$）。

### 7″.4 拼成整体陈述：双端近 Kerr 数据（条件性）
**引理 8（外区不贡献正测度，证明概要）.** 设外区在 (S) 意义下趋于次极端 Kerr，$|\partial_{t^*}(g-g_{Kerr})|\lesssim\langle t^*\rangle^{-1-\nu}$ 于 $r\le R_0$。则对任何 $C^0\cap W^{1,1}_{loc}$ 延拓的未来边界图，使 $\iota^{-1}\sigma_x$ 最终停留在外区（黑洞区之外）的 $x$ 组成零测集。
*概要.* 对几乎每个 $x$，$\int_{\sigma_x}\mathsf Gd\tau<\infty$，且总固有时有限。取 $N$ 为一致类时、在 $\mathcal H^+$ 附近为红移场的向量场，$e=-g(T,N)\sim dt^*/d\tau$。令 $E=-g(T,\partial_t)$、$L=g(T,\partial_\varphi)$。$|dE/d\tau|\le C\mathsf Ge+C\langle t^*\rangle^{-1-\nu}e^2$，在 $r\le R_0$ 上 $|dL/d\tau|$ 同样；在 $r\ge R_0$ 上 $e\sim E$，每次回到 $r=R_0$ 时 $|L|\le CR_0e$。次极端 Kerr 外区中 $\sqrt{\Delta}\,e\lesssim|E|+|L|$，而近视界出射部分由红移衰减、入射部分很快穿过 $\mathcal H^+$，故 $e\le C(|E|+|L|+e_0)$。以 $e\,d\tau\sim dt^*$ 换元，Gronwall 给 $e$ 沿 $\sigma_x$ 有界。于是 $t^*\to\infty$ 需要无穷固有时，矛盾；$t^*$ 有界而 $r\to\infty$ 同理被排除。$\square$

**推论 G2.** 设 $\mathfrak M$ 为双端渐近平坦光滑真空数据，$\mathcal U$ 为双端 Kerr（$0<|a_0|<M_0$）数据的邻域，两端都满足 (S)，且 1710.01722 Theorem 3 成立并带一致界。则存在剩余集 $\mathcal G\subset\mathcal U$，使 $x\in\mathcal G$ 的最大整体双曲发展**作为 $C^0$ 且 $\Gamma\in L^2_{loc}$ 的时空未来不可延拓**（对过去方向取时间反演，再交一次剩余集）。
*证明.* 边界图上几乎每个 $x$ 的 $\sigma_x$ 进入黑洞区（引理 8）并到达分岔 $\mathcal{CH}^+$；由定理 G′（沿 $u$ 输运到整段 $\mathcal{CH}^+$）与推论 D2 的角点论证，这样的 $x$ 为零测集，与边界图有正测度矛盾。（引理 8 只有概要；用测地线替代它的办法见 §7″.5 末注。）$\blacksquare$
这是原猜想限制到双端旋转 Kerr 邻域的情形（[O] 已先声称 $p=2$ 的无条件版本，见 §7″.5），此处的全部条件是 (S) 与 Dafermos–Luk 预告的 Theorem 3。单端坍缩与远离 Kerr 的数据不在其中。

### 7″.5 与 OpenAI 预印本 [O] 的关系，以及两解比较法（条件性）
[O] 的检验量是小环路和乐，本稿的检验量是母线上的剪切积分。下面用后者接 [O] 的背景包。同轮 A 席命题 F 已用 [O] 自己的和乐论证得到一切 $p>1$（条件：振幅指数可变）；此处是另一条证明，写成于读过 A 席命题 F 与 [O] §1–§2、§3.2–3.3 以及 §4–§6 的主要陈述之后。

**推论 G3.** 设 [O] 的 Prop. 2.2、2.3、Lemma 2.4、Prop. 4.1、Thm 5.1、Prop. 6.1 成立，并设 (O4)：[O] Prop. 2.2 的双零规范在 $\{u\le u_2,\ v\le CT\}$ 上按 $C^\infty$ 连续依赖于初值。记 $\kappa$ 为 $a\asymp e^{-\kappa(u+v)}$ 的速率，$A_T=e^{-\alpha T}$ 为波包振幅。则对满足 $\kappa(1-\frac1p)>\alpha$ 的 $p$，$\mathcal U_\varepsilon$ 中有未来 $C^0\cap W^{1,p}_{loc}$ 延拓的初值为贫集。[O] 的 $\alpha=\kappa/4$ 直接给出一切 $p>\frac43$；若 $\alpha$ 可取任意小正数（[O] 对外区如此陈述，对内区只写了 $\kappa/4$），则给出一切 $p>1$。

*证明.* 由嵌套性可设 $p\le2$。
(1) *覆盖。* 设 $x$ 有这样的延拓。[O] Prop. 3.4 的构造只用 $\tilde\Gamma\in L^1$（本席逐段读过其 Lemma 3.3 与 (3.4)–(3.9)：$L^2$ 只在首句用来推出 $L^1$），给出截面测度为正的一族有限寿命类时测地线，终点在延拓边界上；由 [O] Prop. 2.3，除零测集外都是分支型：$v\to\infty$，$u\to u_\infty<\infty$。（[O] 的比较发展 $P_x$ 可能是最大发展 $\mathcal M_x$ 的真子集，测地线首次离开 $P_x$ 时可能仍在 $\mathcal M_x$ 内。为此把 $\iota|_{P_x}:P_x\to\tilde M$ 本身看作整体双曲时空 $P_x$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓：无论首次离开点在 $\mathcal M_x$ 内还是在其边界上，都是 $\partial^+\iota(P_x)$ 的点；$P_x$ 以整个桥为 Cauchy 面。以下 $\mathcal M$ 都换成 $P_x$。）取其中一条分支测地线，它在图卡中斜率一致类时地到达边界点 $\tilde p\in\partial^+\iota(P_x)$；由 A 席命题 C（见推论 G⁺），$\tilde p$ 的边界图卡中附近**一切竖线**都有 $v\to\infty$ 且 $u$ 有界地小于 $u_2$。这正是 hexagon:2612.01346 所需的正测度竖直观察者族，其 (2.4) 给出终端标签 $y=(u_\infty,\theta_\infty)$ 的分布 $\nu\le C\,dy$、$\nu\ne0$，故被穿越的标签集有正 Lebesgue 测度。（该文的族由图卡竖线给出，不能直接代入测地线族，所以这一步需要命题 C。）令 $V=-e^{-\kappa v}/\kappa$。[O] (2.5) 给出 $|\chi_v|+|\nabla\!\!\!/\chi_v|\le C(q+g(v))$，$g$ 的单位胞上确界可和，故包络 $M(V)=C|V|^{-1}(q+g)$ 满足 $\int M\,dV<\infty$，$\int|V|M^2dV=C\int(q+g)^2dv<\infty$，$\partial_u\chi$ 的界来自零结构方程。于是 Li hexagon:2612.01346 Theorem 4.1、4.2 适用：对 $\nu$-几乎每个标签，从而在一个正 Lebesgue 测度的标签集 $J$ 上，$\int e^{\kappa(p-1)v}|\chi_v(v,y)|^pdv<\infty$。以下取 $J$ 的密度点 $y_*$，并取任一以 $y_*$ 为终端标签的分支测地线（从 $y_*$ 附近的晚期点沿任一有界类时方向向过去延伸到 $\Sigma$ 即得），[O] Lemma 2.4 对它给出观察管；这条测地线只用来标记位置，不要求它与延拓有关。
(2) *可数检验。* 对标签图卡中的有理球 $K$ 与 $n\in\mathbb N$，令 $\mathfrak B_{K,n}$ 为如下 $x$ 的集合：$K$ 落在 $x$ 的某个 [O] Lemma 2.4 观察盒族的标签投影内，且
$$\Big|\Big\{y\in K:\int_n^\infty e^{\kappa(p-1)v}|\chi_v|^pdv\le n\Big\}\Big|\ge\tfrac9{10}|K| .$$
在 $y_*$ 周围取小球 $K$ 并取 $n$ 大，知 (1) 中的 $x$ 属于某个 $\mathfrak B_{K,n}$（两种光学次序各取一族）。不要求 $\mathfrak B_{K,n}$ 闭。
(3) *无处稠密。* 设 $\mathfrak B=\mathfrak B_{K,n}$ 在非空开集 $\mathcal O$ 中稠密。取 $x_0\in\mathfrak B\cap\mathcal O$，对它作 [O] 的波包数据 $d_T\in\mathcal O$（$T$ 大），再由稠密性与 (O4) 取 $x_T\in\mathfrak B\cap\mathcal O$，使在 $K\times(T+J)$ 上 $x_T$ 与 $d_T$ 的剪切及标签之差 $\le e^{-\kappa T}$。两个好集在 $K$ 中的交测度 $\ge\frac7{10}|K|$；对其中的 $y$，Hölder 不等式给
$$\int_{T+J}|\chi_v[x_T]-\chi_v[x_0]|\,dv\le C_n\,e^{-\kappa(1-1/p)T}.$$
另一方面 $\chi_v=\frac12\partial_v\gamma$（$v$ 方向无平移），由 [O] (4.3)(4.4)(5.2)，波包频率 $\lambda=e^{\nu T}$，
$$\chi_v[d_T]-\chi_v[x_0]=-\tfrac12A_T\lambda\sin(\lambda v)\,p_0+O(A_Te^{o(T)})+O(A_T^{1+c}),\qquad|p_0|\ge e^{-o(T)},$$
左端积分 $\ge c\,A_T\lambda e^{-o(T)}\ge A_T=e^{-\alpha T}$。因 $\alpha<\kappa(1-\frac1p)$，$T\to\infty$ 时矛盾。$\blacksquare$

*改进之处与局限.* 与 §7″.2–3 相比，同时把 $x_0$ 与 $x_T$ 都取在坏集中，$x_0$ 自身的剪切也指数小，所以**不需要**矩滤波、引理 7，也不需要未知的 $\mathfrak m$。与 [O] 相比，检验只涉及一条母线上的一阶量，步骤 (3) 较短，代价是需要 (O4)（[O] 用测地线种子而不是光学标签来匹配两解，正是为了避开它）。(O4) 其实只涉及紧部分：$K$ 中的出射锥 $\{u=\text{const}\}$ 与角标签由 $\{u+v=0\}$ 上 $u\in K_u$ 的紧片决定，而 (11) 型积分对 $V$ 的正则重参数化不敏感；所以只需要该紧片及其上的 $(u,\theta)$ 连续依赖于初值，然后对有限的 $v\le CT$ 用 Cauchy 稳定性。[O] 没有陈述其规范构造的这种连续性。[O] 及其两篇伴随稿未经评审，本席只读了上列陈述，没有复核它们的证明；最重的输入是其外区稳定性。

**推论 G3′（去掉 (O4)）.** 推论 G3 在没有 (O4) 时仍成立。
*证明.* 每个 $x\in\mathcal U_\varepsilon$ 带自己的规范 $\mathcal G_x$（[O] Prop. 2.2），不要求对 $x$ 连续。正则标架 $E_3=\partial_u+b$，$E_4\sim a^{-1}\partial_v$。沿分支测地线 $\gamma_w$，$-g(\dot\gamma,E_3)=p$ 与 $-g(\dot\gamma,E_4)\sim(1+|P|^2)/p$ 都有正的上下界（[O] (2.12)）。
(2′) *检验。* 指标为种子空间的有理球 $O$、整数 $n$（一切低阶几何界、$p,|P|$ 的上下界 $\le n$）、整数 $N$、有理数 $\tau_*$。$\mathfrak B_{O,n,N,\tau_*}$ 为如下 $x$ 的集合：$O$ 落在 $x$ 的一个观察管内；$w\in O$ 的测地线寿命都 $>\tau_*$，且在固有时 $\tau_*$ 之后处于管的末段；并有标签集 $J_x$，$\int|\chi_V|^pdV\le N$ 于 $J_x$ 的每条母线的末段，且 $w\in O$ 在 $\tau_*$ 之后经过的标签中不属于 $J_x$ 者的测度 $\le\epsilon_n|O|_{\rm lab}$，$\epsilon_n$ 是只依赖几何界 $n$（不依赖 $N$）的小数，故先定 $n$、再取 $N$ 大，不循环；$|O|_{\rm lab}$ 为这些标签所占球的体积。取种子球 $O$ 以终端标签为 $y_*$ 的分支种子为心（先取 $O$ 小，再取 $\tau_*$ 晚，使标签漂移 $\ll$ $O$ 的尺度），由 $y_*$ 是 $J$ 的密度点知可数个检验覆盖一切可延拓的 $x$。
(3′) *匹配。* 设 $\mathfrak B$ 在 $\mathcal O$ 中稠密，$x_0\in\mathfrak B\cap\mathcal O$，$d_T$ 为其波包，$x_T\in\mathfrak B\cap\mathcal O$ 在有限区域 $\{v\le T+C\}$ 上与 $d_T$ 任意接近，坐标 $(u,v,\theta)$ 取自 $d_T$ 的规范（对 $x_T$ 只是近似双零）。按 [O] Prop. 6.3，取 $\{v=T\}$ 上相同的数值状态。$\gamma_w$ 到达该处的固有时在两解中近乎相等，$T$ 大时 $>\tau_*$，故两者都在各自规范的末段。
记 $\mathcal G'=\mathcal G_{x_T}$ 的标架为 $E'$。$E_4,E_3,E'_4$ 相对 $\dot\gamma$ 都有界，所以在该点
$$E'_4=\mu\big(E_4+c^AE_A+\tfrac14|c|^2E_3\big),\qquad C_n^{-1}\le\mu\le C_n,\ |c|\le C_n .$$
$g(E_4',E_3)=-2\mu$ 有非零下界，故沿 $E'_4$ 把 $\{v=T\}$ 投到 $\mathcal G'$ 标签是 Jacobi 行列式有上下界的局部微分同胚；于是坏标签（$\notin J_{x_T}$）对应的状态只占 $\le C_n\epsilon_n$。对 $x_0$ 同样。取 $\epsilon_n$ 小，存在公共状态，位置 $q$，使两解中过 $q$ 的规范母线 $\ell_0$（$x_0$）、$\ell'$（$x_T$）都是好的。
(4′) *比较。* 在长 $e^{-o(T)}$ 的 $v$ 窗口上，$\ell'$ 与 $\ell_0$ 偏离 $(u_q,\theta_q)$ 只有 $O(e^{-\kappa T+o(T)})$，且 $\ell'$ 的仿射参数满足 $dV'\sim e^{-\kappa T}dv$。Hölder 给 $\int|\chi'_v|dv\le C_{n,N}e^{-\kappa(1-1/p)T}$，**不论** $V'(q)$ 本身是否小；$\ell_0$ 同样。取 $\psi=\eta(v)\cos(\lambda v)$ 乘 Riccati 方程 $\partial_v\chi_v+O(1)\chi_v+\chi_v^2=-\alpha_v$ 并分部积分，
$$\Big|\int\psi\,\alpha'_v|_{\ell'}dv\Big|+\Big|\int\psi\,\alpha_v|_{\ell_0}dv\Big|\le C_n\lambda e^{o(T)}e^{-\kappa(1-1/p)T}.$$
曲率在固定 $E_3$ 的零旋转下 $\Psi_0'=\mu^2(\Psi_0+4c\Psi_1+6c^2\Psi_2+4c^3\Psi_3+c^4\Psi_4)$，而在 $v$ 归一化下 $\Psi_{1},\dots,\Psi_4$ 项比 $\Psi_0$ 项多出因子 $e^{-\kappa T+o(T)}$（有限阶跳跃量都是 $e^{o(T)}$，每少一个 $E_4$ 少一个 $a^{-1}$）。屏标架取沿母线平行、在 $q$ 处与坐标标架对齐者；它相对坐标标架的转动率为 $O(|\chi_v|)$，$x_0$ 沿 $\ell_0$ 的 $L^1_v$ 量指数小，$x_T$ 的至多再加 $A_T\lambda e^{o(T)}$，乘以 $|\alpha_v|\le e^{o(T)}$ 后仍比 $A_T\lambda^2$ 小一个因子 $e^{o(T)}\lambda^{-1}$。所以在此误差内 $\alpha'_v|_{\ell'}=\alpha_v[x_T](u_q,v,\theta_q)+O(e^{-\kappa T+o(T)})$，归一化因子已吸收 $\mu$。由 [O] (6.7)，
$$\alpha_v[x_T]-\alpha_v[x_0]=\pm\tfrac12A_T\lambda^2\cos(\lambda v)p_0+O(A_Te^{o(T)}),$$
与 $\psi$ 配对的主项 $\ge cA_T\lambda^2e^{-o(T)}$。合并得 $A_T\lambda\le C_ne^{o(T)}e^{-\kappa(1-1/p)T}+\cdots$，在 $\alpha<\kappa(1-\frac1p)$ 时矛盾。$\blacksquare$

所以在 [O] 的背景包与波包实验（$\alpha=\kappa/4$，照原文）成立的前提下，$0<|a|<M$ 的双端 Kerr 邻域内泛型光滑数据的最大发展对一切 $p>\frac43$ 没有未来 $C^0\cap W^{1,p}_{loc}$ 延拓；与 [O] 的差别只在 $\frac43<p<2$。论证只涉及一个渐近平坦端与 $i_+$ 附近的楔形区，所以 E 席命题 11 的局部化（含单端情形，仅限经该楔形区到达的边界点）对它同样适用。

**注（振幅指数可任意小，故 $p>1$）.** 本席另读了 [O] §5.1、§5.2 开头、§5.3 的定稿部分与 §5.4，检查 $\alpha=\kappa/4$ 是否必需。用到 $\alpha$ 之处为：bootstrap 尺度 $e^{-\alpha T/2}$（(5.8)）；高阶界要求 $P_N\nu<\alpha/2$；Gronwall 指数在 (5.48)–(5.49) 中靠支集分数 $\varrho$ 与增长容差取小，先给定 $\alpha$ 再取它们即可；插值条件 (5.50) 即 $2(1-\vartheta)\alpha>(1+c_1)\alpha$，关于 $\alpha$ 齐次；二次缺陷不含 $a^{-1}$（(4.23) 后的说明）。没有看到 $\alpha$ 的正下界，与 A 席 §8.2 的独立阅读一致。若确实如此，Theorem 5.1 对每个固定 $\alpha\in(0,\kappa/4]$ 成立，G3′ 就给出**一切 $p>1$**。这是对原文的阅读判断，原文没有这样陈述。

**注（对 Li 判据的依赖可替换）.** G3、G3′ 步骤 (1) 引用了未经评审的 hexagon:2612.01346。若改用 A 席定理 A′（(2.3) 式：存在正测标签集 $A$ 使 $\int(\|\chi\|^2_{L^2(A)}/H)^pdV<\infty$，$H\le C/|V|$），取 $H=C/|V|$、$\chi=|V|^{-1}\chi_v$、$dV=\kappa|V|dv$，窗口上得 $\int\|\chi_v\|^2_{L^2(A)}dv\le Ce^{-\kappa(1-1/p)T}$，即振幅界 $e^{-\kappa(1-1/p)T/2}$。其余论证不变，条件变为 $\alpha<\frac\kappa2(1-\frac1p)$：在 $\alpha$ 可任意小时仍覆盖一切 $p>1$；照 $\alpha=\kappa/4$ 则只到 $p>2$（$p=2$ 恰为临界，波包频率增益 $\lambda=e^{\nu T}$ 使 $A_T\lambda e^{-o(T)}\gg e^{-\kappa T/4}$，故 $p=2$ 仍成立）。本席核对了 A 席 §4、§5.1–5.4′ 的证明：沿 $L$ 的标架导数不含 $\chi$；$V$ 与 $V/2$ 两时刻比较给 $S^*(V/2)\le S^*(V)+d(V)$；换元因子 $2^{-1/p}<1$ 使递推求和；取 $\varphi=\varphi_0\chi$ 由弱变强；体积论证给出穿越标签上 $\Psi_0>0$。未发现错误。$A$ 有正测度，取它的密度点作 $y_*$，(2)、(2′) 的检验可照样写出。

**注（(S) 可放宽）.** 在定理 G′ 中改用 $\delta=e^{-\alpha R}$、$w=e^{-\alpha'R}$，$0<k\alpha'<\alpha$（$k$ 为 $\mathcal O$ 所用半范的阶），$\alpha+\alpha'<2\kappa_-(1-\frac1p)$，则 (S2)(S3) 中的常数只需次指数增长 $e^{o(R)}$：引理 6 的末项 $(e^{o(R)}w^{1/2})^j$ 对固定的 $j>2+2\alpha/\alpha'$ 即 $\ll\delta w$，引理 7 的滤波项 $w^{k_0+2}e^{o(R)}$ 对 $k_0+1>\alpha/\alpha'$ 即 $\ll\delta w$，其余不变。放宽后的 (S2) 与 [O] Prop. 2.2 的界同型（低阶有可和包络，固定高阶为 $e^{o(T)}$），所以除 Hintz、Szeftel 外，[O] 的背景包也可作为 (S) 的来源；(S3) 对脉冲解族的一致性对应其 Lemma 5.2（该引理对其波包族陈述，用于这里的窄脉冲需重做）。

**推论 G⁺（"零测"加强为"没有"；借用 A 席命题 C）.** 定理 G 的剩余集中的数据，没有任何 $C^0\cap W^{1,p}_{loc}$ 延拓（$p>1$）具有如下边界点 $\tilde p$：存在到端点仍为类时的 $C^1$ 未来曲线 $\tilde\gamma\to\tilde p$，其原像满足 $V\to0$、$\lim u<u_f$。定理 G′ 在 (S) 下同样加强。
*证明.* A 席命题 C：设双零区中 $\Omega,b,\gamma$ 连续非退化到 $V=0$，$\underline\chi,\eta,\underline\eta,\zeta,\underline\omega$ 有界，$\int\sup|\chi|dV<\infty$，且该区因果凸、未来曲线只能经 $u=u_f$ 离开。若延拓有上述 $\tilde p$，则 $\tilde p$ 的边界图卡中，对一切充分小的 $x$，竖线 $\sigma_x$ 都有 $V\to0$ 与 $\lim u<u_f$。于是到达 $\mathcal{CH}^+\cap\{u<u_f\}$ 的点含有边界图的一个非空开集，三维测度为正，与定理 G 矛盾。$\blacksquare$
命题 C 的机制（原稿 A.md §3，归功于 A 席）：竖线段上两点间的极大测地线贴近竖线；沿它 $|d\log\dot u|\le C(\dot u+\dot V+|\chi|\dot V)d\tau$，故 $u$ 沿竖线逐尺度近仿射；从高度 $f(x)-2^{-j}16\rho$ 起二进迭代，$u$ 的增量按 $(2/3)^j$ 几何衰减，所以 $u$ 不会越过 $u_f$。本席逐步核对了该证明（联络各项的 $\dot u$、$\dot V$ 因子、$\sigma\ge\frac23$ 时的比值、起始两点的因果夹逼、连续性论证），未发现错误。
同样，定理 A⁺、推论 D1 的"零测"也可加强为"没有"。（A 席 §8.4 命题 H 以定理 D 的步骤 1–5 与 (12) 为前提，把定理 G 推到 $L(\log^+L)^M$ 端点；本席读过，其中对本稿陈述的引用准确。）
*与命题 E 相容。* 那里的像是尖形域 $|\tilde u|<U'|\tilde V|^k$，$k>1$；端点处类时的曲线满足 $d\tilde u/d\tilde V\ge c>0$，必从侧面 $|u|=U$ 离开，所以 $V\to0$ 的曲线都不在端点处类时，角点不是经该片到达的 $\partial^+$ 点。因此逐曲线判据在"端点处类时"的定义下为真（命题 C 加定理 D），在只要求"类时曲线有极限点"的定义下为假（命题 E）。

**注（推论 G2 中引理 8 的替代）.** [O] Prop. 3.4 是局部论证，只用 $\tilde\Gamma\in L^1$ 与整体双曲性，不涉及 Kerr：任何 $C^0\cap W^{1,1}_{loc}$ 未来延拓都给出截面测度为正的一族有限寿命类时**测地线**，在图卡中斜率一致类时地终止于边界图。于是在推论 G2 中不必对任意竖线证引理 8，只需：(i) 始终留在外区的类时测地线寿命无穷（引理 8 的论证取 $\mathsf G=0$，不再有"几乎每个 $x$"的问题）；(ii) 落到角点（$u,v$ 同时 $\to\infty$）的测地线为零测（[O] Prop. 2.3，或推论 D2）。余下至少有一条测地线经 $\mathcal{CH}^+$ 内部到达；命题 C 的证明只需到达曲线一致类时，故与推论 G⁺ 矛盾。

### 7″.6 末态 $a=0$ 的数据无处稠密（条件性，证明概要）
**命题 9.** 设 $\mathcal U\subset\mathfrak M$ 开，(S1)(S2) 成立，只是允许 $0\le|a_x|<M_x$（含 Schwarzschild 末态）；并设 (J)：对 $x_0\in\mathcal U'$ 与下述 $x_{\pm\delta}$，视界上的解对 $\delta$ 有三阶 Taylor 展开，系数界为 $R^C$，且二阶系数中的主部由末态 Schwarzschild 上的线性传播给出（相对误差 $o(1)$）。则 $\{x\in\mathcal U:a_x=0\}$ 无处稠密。
*概要.* 该集合闭（$a_x$ 连续）。设它含开集 $\mathcal O$，取 $x_0\in\mathcal O\cap\mathcal U'$。取线性化解脉冲 $h_R$，支在 $r\in[R,R+1]$，入射，角向 $\ell=2$、方位模 $m=2$ 且圆极化（只含 $e^{i(m\varphi-\omega v)}$，$\omega>0$ 为主的部分及其复共轭），令 $x_{\pm\delta}=x_0\pm\delta h_R+\delta^2k_R+O(\delta^3R^C)$ 为精确约束解，修正支在 $r\ge R$，$\delta=R^{-M}$，$M$ 大使 $x_{\pm\delta}\in\mathcal O$。由依赖域，视界在 $v\le R$ 部分三解相同，故其角动量 $J_{\mathcal H}(R)$（取 $\varphi$ 为末态对称轴方向的渐近 Killing 场）相同；此后沿 $\mathcal H^+$ 的挠率方程给
$$J_\infty(x)-J_{\mathcal H}(R)=\int_R^\infty\mathcal F[x]\,dv,\qquad\mathcal F=\text{剪切 }\sigma\text{ 与 }\mathcal L_\varphi\gamma\text{ 的二次式（加上可积的 }\varphi\text{ 非 Killing 误差）}.$$
代入 $\sigma=\sigma_0\pm\delta\sigma_1+\delta^2\sigma_2$，其中 $\sigma_0$ 为 $x_0$ 的尾巴。一次项 $\pm\delta\int\mathcal F(\sigma_0,\sigma_1)$ 的大小无法与 $\delta^2$ 比较（尾巴只有固定幂次衰减，而 $\delta$ 比它小得多），但它在二阶差分中**抵消**：
$$J_\infty(x_\delta)+J_\infty(x_{-\delta})-2J_\infty(x_0)=2\delta^2\Big(\int\mathcal F(\sigma_1,\sigma_1)dv+O(\|\sigma_0\|_{L^2(v\ge R)}\|\sigma_2\|)\Big)+O(\delta^3R^C).$$
圆极化时 $\int\mathcal F(\sigma_1,\sigma_1)$ 等于被吸收的角动量 $\frac m\omega\times$ 被吸收的能量，符号确定，高频时透射系数有正下界，故 $\ge c>0$；第二项含尾巴因子，趋于零（要求 $\|\sigma_2\|$ 有界或只以小于尾巴衰减的幂次增长）。取 $R$ 大，右端 $\ne0$，所以三个末态角动量不能同时为零，与 $\mathcal O\subset\{a_x=0\}$ 矛盾。$\square$
**由此**：在 (S)、(J) 下，Schwarzschild 数据邻域中的泛型数据满足 $a_x\ne0$，并且（定理 G′ 用于 $\{a_x\neq0\}$，推论 G⁺）没有经 $i_+$ 附近 $\mathcal{CH}^+$ 段到达的 $C^0\cap W^{1,p}_{loc}$ 延拓边界点，$p>1$。
*未写全之处*：(J)；末态对称轴与角动量矢量的定义（$a_x=0$ 时可任取一轴，只比较该分量）；$\|\sigma_2\|$ 的界。二阶差分的作用在于不必比较脉冲与背景尾巴的大小。

## 8. 首个实质缺口
从已证结果到原命题：
1. **（首个）(S) 的核实**：定理 G 的泛型性在视界特征数据空间中；Cauchy 数据到视界数据的映射不是开映射，剩余集不能拉回。定理 G′ 直接在 Cauchy 数据空间中作 Baire 论证，只剩输入 (S)。近次极端 Kerr（$a\ne0$）时它应由 Hintz 2606.28253 / Szeftel 2609.40068 得出，未核的四项 (α)–(δ) 列在 §7″.3 末；远离 Kerr 的大数据没有任何此类结果。若接受 [O]，则近 Kerr 双端情形（$p=2$，未来方向）已被覆盖，首个缺口移到下面第 2、3 项。
2. **$\mathcal{CH}^+$ 的其余部分与整体**：$u\ge u_f$ 的部分只要 (G1)(G2) 型界成立，定理 D″ 与 (12) 的输运照样适用；双端近 Kerr 时由此得推论 G2（依赖尚未发表的 Dafermos–Luk Theorem 3 与概要级的引理 8）。但单端坍缩中 $\mathcal{CH}^+$ 与中心之间的边界、奇性类空部分都未控制。
3. **大数据终态**：原题要求一切泛型渐近平坦数据；是否都趋于次极端旋转 Kerr、裸奇点是否泛型地不出现，均未触及。

4. **$a=0$ 附近**：[O] 不含非旋转中心。本稿 G′ 的局部形式可用于 Schwarzschild 数据的邻域 $\mathcal U$ 中的开集 $\mathcal U_{\ne0}=\{x:a_x\ne0\}$（在 (S1) 下 $a_x$ 连续）：若 $\{a_x=0\}$ 无处稠密，则 $\mathcal U$ 中泛型数据没有经 $i_+$ 附近 $\mathcal{CH}^+$ 段到达的 $C^0\cap W^{1,p}_{loc}$ 延拓边界点。无处稠密性在附加条件 (J) 下由命题 9（概要级）给出，并与 Dafermos–Holzegel–Rodnianski–Taylor 2104.08222 的余三维图像相符（该文没有陈述它）。即使如此，$|a_x|$ 很小时 $\mathcal{CH}^+$ 之外的未来边界（预期含类空或类 BKL 部分）完全没有控制，所以得不到整体不可延拓。

## 9. 引用的公开定理与假设
- Dafermos–Luk 1710.01722：数据以多项式速率趋于次极端 Kerr（$0<|a|<M$），$\mathcal{CH}^+$ 存在，度量 $C^0$ 延拓。事件视界侧用 2604.04877 所引 [22]（视界附近区域；本席未见全文，按 2604.04877 的转述使用）。
- Luk–Sbierski 2604.04877v1：用其 Theorem 4.35，Propositions 4.40、5.2、5.4、8.45、8.54，式 (7.79)–(7.85)、(8.20)–(8.23)、(8.41)–(8.43)、(8.52)–(8.61)。**不用** Lemma 8.55 与 Theorem 4.38 的陈述。
- Sbierski 2604.06283 Theorem 2.2（线性下界）；2409.18838 Theorem 3.14、Remark 3.18（只用于 $C^{0,1}_{loc}$ 逐曲线结论）。
- 未来边界坐标图与 Lipschitz 图：Sbierski，2511.13422 中列为 Proposition 2.5，2409.18838 中列为其文献 [29] 的 Proposition 2.2；假设是 $\mathcal M$ 时间定向、整体双曲、延拓度量 $C^0$。
- 定理 G 只用上界：Dafermos–Luk、[22]、2604.04877 Theorem 6.7 与 Proposition 4.40。
- 定理 G′ 另用：Mao–Tao 2210.09437、Mao–Oh–Tao 2308.13031（局部化约束解）；(S) 的来源 Hintz 2606.28253 Theorem 13.1、Szeftel 2609.40068（均为预印本，只读了主定理陈述）。
- [O]：OpenAI, *Generic Future Inextendibility with Square-Integrable Connection Near a Fixed Kerr Spacetime*, 2026-09-23（refs/openai/kerr.pdf），只用于 §7″.5。同日两篇伴随稿：*Generic $C^1$ Future Inextendibility Near Rotating Subextremal Kerr Spacetimes*、*Quantitative Near-Kerr Evolution and Generic $C^2$ Future Inextendibility*（只见摘要），[O] 的背景包取自它们。
- 相关先例：Iarochkin–Mamleev–Solganik–Yurov, Zenodo 25620798（2026-12-25；据 A、E 席转述，Luk–Sbierski 时空的 $C^0\cap W^{1,p}$、$p>1$，覆盖推论 D1，本席未见原文）；Y. Li, hexagon 2612.01346、2612.02652、2612.01235；Luk 1311.4970。
- 定理 D 除第四条外只用逐点几何恒等式、Fubini、Chebyshev、Lebesgue 点定理。

## 10. 未核实项
- 2604.04877 是预印本；定理 A、A⁺、D1 依赖其 §5–§8.2 的估计。所列编号读过陈述与相关证明页，没有逐行复验。
- (F1)、(8.21) 的常数在 $\varepsilon$ 球内一致、$\lim\Pi_x$ 对 $x$ 连续，由"尾一致小加有界 $v$ 连续"得到，原文没有写成陈述。
- 引理 3 中 $\mathcal H^+$ 上全部横截导数的衰减按标准零结构/Bianchi 方程论证，未逐项列出。
- Pretorius–Israel 函数在外部区整体光滑、Hertz 势公式 $\dot\psi_0=c_0D^4\bar\Psi$ 为引用。
- 恒等式 (7)(8) 在 Minkowski 光锥叶状结构加常向量 $T$（$\mathsf G=0$）下做过数值核对，逐分量吻合。
- D2 对双端内部的应用需要角附近 (9) 的可积性，按 Dafermos–Luk 的 $L^1_u$、$L^1_V$ 估计应成立，未逐项核对。
- 定理 G 的证明用到：Dafermos–Luk 与 [22] 的界关于数据大小线性、对平移后的数据一致适用；数据面从类空 $\Sigma_0$ 换为 $\mathcal H^+\cup\underline C$ 时按 2604.04877 §6.1 的转述。[22] 全文未见。
- 定理 G 步骤 (b) 中约束重解引起的 $v\le R$ 处 $O(\delta^2)$ 改变，用数据半范的连续依赖处理，没有逐项写出。
- 引理 5–7 与定理 G、G′ 是本席在本轮推出的，只经自查，没有第二人复核。标架恒等式 (7)(8) 另在一个随机双零度量加随机 $T$（$\nabla T\ne0$）上用 30 位精度数值核对，残差与 $\zeta$ 项一致；命题 E 的坐标变换与真空方程用符号计算核对。
- 窄脉冲输运 (12) 的机制在 Reissner–Nordström 内区型模型方程 $\partial_u\partial_v\psi=W(u+v)\psi$（$\ell=2$）上做过数值检验：$R=15,30,60$ 时输运因子与误差对 $R$ 完全一致；$w=1,0.5,0.25$ 时相对误差 $0.79,0.49,0.28$，输运因子 $0.52,0.84,0.95$，与 $O(w)$ 误差、$\Lambda\to1$ 相符。更窄的窗口 $w=0.2,0.1,0.05$ 给误差/$w$ 分别约 $1.17,1.25,1.30$（$\ell=2$）与 $3.1,3.7,4.1$（$\ell=4$），即误差线性于 $w$。换内外视界半径 $(0.2,1.8)$、$(1.0,1.4)$ 与加密网格后结论不变。
- G3 步骤 (1) 的初稿把测地线族直接代入 hexagon:2612.01346 的判据，与该文竖直观察者族的假设不符；核对该文 §2 时发现，已改为经由 A 席命题 C。
- 命题 9 只是概要，依赖未验证的 (J)，写于主攻最后阶段。核对过的两点：$h=c(v)\cos(2\varphi-\omega v)$ 对**任意**包络 $c$ 有 $\langle\partial_\varphi h\,\partial_vh\rangle=-\omega c^2$（符号确定，符号计算）；Schwarzschild 上 $\ell=2$ Regge–Wheeler 方程的视界透射率在 $M\omega=0.4,0.6,1,2$ 时为 $0.690,0.999,1.000,1.000$（数值）。
- G3′ 用到的两点做过数值检验：(i) 固定 $E_3$ 的零旋转（$c=(0.7,-1.1)$）作用于随机 Weyl 张量再作 boost $\epsilon^{-1}$，$\alpha$ 的相对改变为 $\approx0.50\,\epsilon$（$\epsilon=10^{-1},10^{-2},10^{-3}$）；(ii) 同一 Reissner–Nordström 内区模型中，宽 1、频率 $\lambda$ 的振荡波包，$\lambda=10,20,40$ 时输运因子 $0.71,0.94,0.99$，相对误差约 $6.5/\lambda$，$R=20$ 与 $40$ 的结果相同。(iii) 同一模型中加背景尾巴 $v^{-4}$ 与振幅 $e^{-\alpha T}$ 的波包，两解剪切差的窗口 $L^1$ 范数与界 $e^{-\kappa(1-1/p)T}$ 之比：$\alpha=\kappa/4$ 时对 $p=1.4,1.5,2$ 随 $T$ 指数增长、对 $p=1.1,1.2,1.3$ 指数衰减（分界 $\frac43$）；$\alpha=\kappa/20$ 时对所试 $p\ge1.1$ 都增长。模型检验不替代证明。
- 引理 8 只是概要，未写全 Kerr 测地流的有界性细节；§7″.5 末注给出只需测地线版本的替代，同样未写全。
- 推论 G⁺ 依赖 A 席命题 C，本席核对过一遍，未经第三人复核。数值旁证：在带弱零因子 $e^{\pm(2/\log(1/|V|)+0.3u)}$ 的双零度量中，类时测地线从 $V_0=-10^{-2},-10^{-4},-10^{-6}$ 到 $V\to0$，$\dot u$ 的相对变化与引理所给误差量 $e$ 之比为 $0.59,0.76,0.80$，有界。
- 定理 G′ 中 $\theta_*$、标架对 $x_R$ 与 $x_0$ 的差别按 $D=O(\delta w)$ 处理，未展开。
- 查新：判据部分的先例为 hexagon 2612.01346（只读了引言、§2–§4 的陈述与主要证明，未逐行复核）；2609.05167 与 Cameron–Sbierski 只处理球对称延拓类。对"Kerr Cauchy 视界的 Baire 泛型性"，本席自己的检索没有找到先例，但 A、E 席找到了 [O]，说明检索不全面；同轮 C 席定理 H 也独立得到视界特征数据空间中的稠密 $G_\delta$ 结论（方法不同：证 (4.3) 下界泛型）。
- 推论 G3 在主攻最后阶段写成，只自查过一遍；(O4) 未核，但 G3′ 给出不用它的证明；G3′ 写于 00:05 左右，只自查一遍，其中对 [O] 高阶界用于 $x_T$（$d_T$ 的有限区域近似）的部分按 [O] §2.5、Prop. 6.3 的陈述使用。波包剪切公式中的规范余项 $O(A_Te^{o(T)})$ 由 [O] (4.15) 取 $r\le1$ 与 (4.18) 得到。
- §4 中 Lemma 8.55 的反例，E 席独立核过，结论一致。

## 11. 试过但失败或放弃的路线
- **直接证明"可延拓数据集"是 $F_\sigma$**（那样原猜想等价于稠密性）：用 $\|g-m\|_{L^\infty}\le\delta$、$\|\partial g\|_{L^2}\le N$ 的弱紧性取极限，卡在 $d\iota_n$ 无一致界，且像中围绕延拓曲线的邻域半径是函数，不能用可数个参数控制。
- **逐曲线判据**：先试图证明"平均剪切 $\notin L^2_V$ ⇒ 任何类时曲线不能经此离开"。一维模型给出 boost 因子 $e^{-\beta}\in H^1_V$ 的约束，但 $\underline\chi=0$ 时允许 $z=|V|^s$，$s>1/2$，由此反得命题 E 的反例，遂改为零测版本。
- **时间平移固定解**代替射入脉冲：其 $\Sigma$ 数据在过去视界/分岔球附近按 $e^{\kappa_+R}$ 增长，高阶半范下失效。
- **由定理 A 拉回到 Cauchy 数据**：缺开映射性质。
- **只用 Dafermos–Luk 一致上界证 (L)**（后由引理 5、6 绕过：窄窗口 $w=R^{-1}$ 加有限次有导数损失的迭代，不需要粗略 Gronwall）：需要 $R^{-2\kappa_-C_2}\ll a_R\ll R^{-CC_2}$，要求粗略增长指数 $C<2\kappa_-$，粗略 Gronwall 给不出。
