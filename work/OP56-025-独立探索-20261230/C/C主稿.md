# 在任意延拓坐标中排除正测度的弱零奇性出口

C 组负责人独立推导，2026-12-30，北京时间。以下为局部障碍和整体充分条件。这里的整体条件尚未对题面 X 的剩余集证明，故不是原猜想的证明。

## 1. 结论与量词

设 (M,g) 是光滑整体双曲时空。取其未来类时切丛上的光滑测度类。以下用满切丛而非单位壳，仿射参数相差常数不改变有限寿命。称一个开标架坐标区为下文第 3 节的弱零奇性区域，如果它满足该节上界及几乎处处下界。第 5 节验证 Luk–Sbierski 的特征数据区域给出这种例子。

**定理 A**　设有一个光滑开等距嵌入到连续非退化、联络局部属于 $L^2$ 的延拓。在任一相对紧延拓坐标图内，考虑满足下列条件的未来类时测地线初向量。

1. 测地线在有限仿射时刻离开 M，尾段在该图的紧子集中，延拓坐标速度有界。
2. 尾段进入一个指定的弱零奇性区域，趋向其 $v=0$ 边界，且 $(u,\theta)$ 留在内紧子集。

这些初向量的测度为零。允许可数个这样的区域取并。条件 1 只需尾段留在图内紧子集且速度有界，无须预先知道延拓中的极限点为光滑边界点。

**推论 B**　若几乎所有有限未来仿射寿命的类时测地线都满足条件 2（允许可数个区域），则不存在上述未来延拓。过去同理。几乎处处指初向量的光滑测度类，不要求每条不完整测地线分类。也可排除另一类已知不能有这种延拓端点的测地线。

本论证不用边界坐标唯一性，不要求延拓满足方程。定理 A 不排除某条例外测地线在一个同时含别种出口的延拓中有极限，尤其不能把它写成“每条锚定曲线都无极限”的局部定理。

## 2. 延拓迫使正测度的测地线以有界速度离开

设有未来延拓。在一个未来边界图内，取小的空间立方体 $Q$，图 $t=f(x)$ 属于 $\partial\iota(M)$，图下的局部区域属于 $\iota(M)$，$f$ 为 Lipschitz 函数，$\partial_t$ 未来类时。这是整体双曲连续延拓的标准未来边界图结论，见 Sbierski [S] 命题 1.3。缩小 $Q$ 使相关区域在图内相对紧。以下只用图下的光滑度量。

取坐标速度 $w=(w^0,w')$ 在 $(1,0)$ 的一个小闭球 $D$ 中，使所有 $w$ 一致未来类时，且 $w^0-\operatorname{Lip}(f)|w'|\ge c>0$。对 $\epsilon>0$ 小，从
\[
 A_\epsilon=\{x\in Q,\ \epsilon/2<f(x)-t<\epsilon,\ w\in \tfrac12 D\}
\]
出发，$\tfrac12D$ 表示同心缩半。仿射测地流以首次脱离 $D$ 或首次抵达边界为止，至多运行 $T_\epsilon=2\epsilon/c$。在此之前 $f(x)-t$ 以至少 $c$ 的速率下降，空间移距 $O(\epsilon)$。若提前终止而速度没有脱离 $D$，坐标位置有极限，极限只能在图上，否则光滑测地流可继续。若上述两种退出均未发生，则时间上界与图差为正矛盾。

满切丛的测地流保持
\[
 d\mu=|\det g|\,dt\,d^3x\,d^4w .
\]
这是余切丛 Hamilton 流在度量同构下的 Liouville 测度。$\mu(A_\epsilon)\gtrsim\epsilon$。在停止前 $|\dot w|\le C|\widetilde\Gamma|$。固定流时在未停集合上换元，再对流时积分，得到
\[
 \int_{A_\epsilon}\int_0^{\tau(z)}|\dot w|\,ds\,d\mu(z)
 \le C T_\epsilon\int_{\{x\in Q',\,0<f(x)-t<\epsilon\}}
                       |\widetilde\Gamma|\,dt\,d^3x=o(\epsilon),
\]
其中 $Q'$ 是略大的固定立方体，$\tau$ 为停止时间。这里 $L^1_{\rm loc}$ 已足够。脱离 $D$ 需速度总变差至少半个球半径，故其初向量测度为 $o(\epsilon)$。余下正测度的初向量抵达图，速度有界，且 $-g(w,w)$ 在一个固定正紧区间。此即推论 B 需要的正测度供给。任一真延拓至少有一时向边界，可从嵌入像内外之间的分段类时路径取首次退出。

## 3. 标架假设

在 $K^\circ\times(-a,0)_v$ 上写 $y=(u,\theta^1,\theta^2)$，所有估计局限在较小的紧盒上，$0<a<1$。采用 [S] 的记号但把第二零坐标记作 $v$。
\[
 g=-2\lambda^2(du\otimes dv+dv\otimes du)+
       \gamma_{AB}(d\theta^A-b^A dv)(d\theta^B-b^Bdv),\quad
 N=\partial_u,\quad L=\lambda^{-2}(\partial_v+b^A\partial_A).
\]
系数在闭盒上连续，$\lambda>0,\gamma>0$，$g(N,L)=-2$，二者均未来。$e_A$ 为球面正交单位标架，$V=(N+L)/2$ 为单位类时。所有分量大小用此零标架的欧氏范数。记 $r=-v,\ t=-\kappa^{-1}\log(\kappa r)$，其中 $\kappa>0$，取 $a$ 足够小使 $t>1$。下文的 $t$ 只在本坐标区使用。设

* $\nabla N,\nabla L$ 的分量均有界，唯一允许例外为 $\chi_{AB}=g(\nabla_{e_A}L,e_B)$，其中 $|\chi|\le H(v)$，$H\in L^1(-a,0)$ 且 $r H(v)\le C$。
* 取正函数 $m\asymp r^2$，置 $\alpha_{AB}=R(L,e_A,L,e_B)$，$F=m\alpha$。用 $\not\nabla$ 表示球面投影联络。要求
\[
 |F|\le C,\qquad
 |\not\nabla_{\!S} F|+r|\not\nabla_L F|\le B(t),\qquad
 \int_{t_0}^\infty e^{-\kappa t}(1+t)^{2q}B(t)^2\,dt<\infty .
\]
其中 $q\ge0$ 固定。
* 对几乎所有 $y$，
\[
                   \int_{t_0}^\infty t^q |F(t,y)|^2\,dt=\infty. \tag{1}
\]

允许各紧盒分开取常数。该条件使用归一化曲率的正平方，不依赖选取极化。

沿任一满足条件 2 的类时测地线，取单位速度 $U=A N+B_0 L+X$，$X$ 切球面，$E=-g(V,U)=A+B_0$。有 $|X|^2\le4AB_0$ 且 $B_0=\lambda^2\dot v$。故
\[
 |(\log E)^{\cdot}|\le C(E+H(v)\dot v).
\]
这来自 $\dot E=-g(\nabla_U V,U)$，坏项只是 $O(H|X|^2)$。$E\le C(\dot u+\dot v)$，积分即得尾段 $E$ 有界，常数可依赖测地线。此估计同 [S] 命题 3.6。若延拓坐标速度也有界，则两套标架之间的 Lorentz 变换有界，因为其中一对对应的单位类时向量在各自标架中均有界，稳定子为紧群。等价地，可在两边都补全以该速度为首向量的有界正交标架。


## 4. 截断、曲率配对和迹

任取相对紧的延拓坐标图 $P$，$\phi\in C_c^\infty(P)$ 与 $\psi\in C_c^\infty(K^\circ)$ 均非负。以 $J=d\iota$ 记坐标变换的微分，在图内令
\[
 Z=\psi(y)\phi(\iota)\eta(|JV|_{\rm Eucl}^2),
\]
其中 $\eta\in C_c^\infty(\mathbb R)$ 非负，图外补零。这里对 $V$ 的像截断而不对任意旋转的全部标架求导。在截断和其导数的支集内，$J$ 及逆变换在两套标架中一致有界。事实上目标图上度量和逆度量在紧子集有界，$JV$ 为有界单位类时向量，故其正交补的正交单位向量一致有界。写 $G=|\widetilde\Gamma|\circ\iota$ 于一个略大的紧子集，外面置零。因等距嵌入及体积的等价性，$G\in L^2(dv\,dy)$。

**迹。** 由等距映射的联络变换式
\[
 D_X(JV)=J(\nabla_X V)-\widetilde\Gamma(JX,JV)
\]
和 $\partial_v=\lambda^2L-b^A\partial_A$，得 $|\partial_vZ|\le C(1+H+G)$，故 $Z$ 有有界的几乎处处径向迹 $Z_0(y)$，亦有 $L^1_y$ 收敛。

**配对。** 取非负光滑函数 $\xi_n(t)$，在固定左端附近和 $t\ge n+1$ 为零，在 $[t_0+1,n]$ 为一，导数一致有界。置 $w_n=r\,t^q\xi_n(t)$。在图中以逆变张量
\[
 T_n=w_n Z\,\sum_{A,B} F^{AB}
                 JL\otimes Je_A\otimes JL\otimes Je_B
\]
与延拓曲率配对，在像外补零。各 $n$ 的支集在光滑内部为紧集。将 $F$ 的球面指标用球面度量升起。按定义，取一致的曲率号约定，有
\[
 \int \widetilde R_{ijkl}T_n^{ijkl}\,d{\rm vol}_{\tilde g}
   =\int w_n Z\,m^{-1}|F|^2\,d{\rm vol}_g\ge 0 . \tag{2}
\]

现证左端一致有界。曲率坐标式中二次项由 $\int G^2$ 控制。两个形如 $\widetilde g_{\ell h}\partial_i\widetilde\Gamma^h_{jk}$ 的项分部积分，打在度量和体积密度上的项仍由 $\int G^2$ 控制，其余只需控制 $T_n$ 在第一或第二槽的散度。等价地可用协变散度，代价为 $O(G|T_n|)$。经等距映射拉回，只涉及沿 $L$ 或 $e_A$ 的导数和收缩。具体地，若把 $F^\sharp$ 看作两个指标都切于球面的时空张量，则
\[
 |\nabla_X F^\sharp|\le C\big(|\not\nabla_X F|+(1+H)|F|\big)
 \quad(X=L,e_1,e_2).
\]
这是对两个指标各自分解法分量的结果，法分量由 $\nabla_X L,\nabla_X N$ 控制。对于第二槽散度，第一导数指标和一个球面指标缩并，球切部分只用 $\not\nabla_{\!S}F$。对可能的法向导数，法分量来自对“该槽与 $N,L$ 正交”求导，亦只需 $\nabla N,\nabla L$ 和 $F$。同理 $\operatorname{div} L=O(1+H)$。因此两种散度都不需要 $\not\nabla_N F$。又 $|Lw_n|\le C(1+t)^q,\ e_A w_n=0$ 及 $|XZ|\le C(1+H+G)$。得到两个散度统一的坐标界
\[
 C\big[(1+t)^q(1+B(t))+G\big]
\]
（用到 $rH\le C$ 及 $r(1+t)^q$ 有界）。此式在 $dv\,dy$ 中一致属于 $L^2$，所以与 $G$ 的乘积一致可积。此处“可积”只需积分一致有界。全过程只在光滑内部做分部积分。将 (2) 用 Fatou 引理传到极限，因 $m\asymp r^2,\ dv=\kappa r\,dt$，得到
\[
                 \int Z\,t^q |F|^2\,dt\,dy<\infty . \tag{3}
\]
由 (1) 和径向迹的存在，$Z_0=0$ 几乎处处。故
\[
                \int_{-2\delta}^{-\delta}\int Z\,d{\rm vol}_g=o(\delta). \tag{4}
\]

**从测地线得到反向体积界。** 若定理 A 的例外初向量集有正测度，按可数耗尽截取有限正测度集 $D_0$，使余寿命至多 $T<\infty$，在一段统一正长度的末段中延拓图位置、坐标速度、$y$ 及 $JV$ 都留在各自固定紧子集。可同时保证末段起点 $v\le-\delta_0<0$，且 $\dot v\le C$，由第 3 节的估计逐条成立再取可数并即可。取 $\phi,\psi,\eta$ 在相应紧子集上为一。最大寿命函数及上述条件可测，例如用流的开定义域和有理参数时刻表示。对每条测地线，其在 $-2\delta<v<-\delta$ 的这段停留时间至少 $\delta/C$。固定仿射时刻 $s$，在该末段的初向量子集上用测地流换元，像的速度纤维在固定紧集，故由 Liouville 测度不变性和 Fubini，
\[
 \delta\mu(D_0)/C
 \le C' T\int_{-2\delta}^{-\delta}\int Z\,d{\rm vol}_g .
\]
与 (4) 矛盾，定理 A 和推论 B 得证。

同一论证可直接处理延拓图里一族竖直类时线。若正三维测度的竖线尾段趋向上述边界，沿几乎每条线 $G$ 对坐标时间可积，由归一化速度的加速度范数 $\lesssim G$，第 3 节的对数微分不等式右侧只增加可积项。再用竖线的 Fubini 换掉测地流换元，仍与 (4) 矛盾。


## 5. 检查旋转黑洞特征数据的适用范围

只引用 [LS] 的特征数据假设及其中的上游估计，不把它们推广到题面 X。下述编号以 arXiv:2604.04877v1 为准。取该文 $\underline u=t,\ \underline u_{\rm CH^+}=v,\ \kappa=2\kappa_-$，本文 $u$ 不变，$\theta$ 为其视界角坐标。取 $N={}^{[2]}e_3,\ L={}^{[2]}e_4,\ m=\Omega^4$，这里 $\Omega$ 是未紧化的动力学 lapse，$\lambda$ 为紧化后的 lapse。只在 $-\infty<u<u_f$ 的内紧区间工作。用其 (4.36)、(4.37)、定理 4.35、命题 4.40、8.45 及 8.54 可得第 3 节上界。具体而言，$\Omega^2\asymp r$，$e'_4=\Omega^2 L$，(4.41) 正给出 $H$ 可积和其余零联络分量有界（$L$ 仿射），命题 8.45 第 5 项给出 $rH\lesssim1$。命题 8.54 第 1 项给出 $F,\not\nabla_S F,\not\nabla_{e'_4}F$ 的 $L_t^2 L_{u,S}^\infty$ 界。$|F|$ 的一致界也由此得出，沿 $e'_4$ 的流积分 $|F|^2$ 的导数，使用 $e'_4 t=1$ 和 Cauchy–Schwarz 即可。

关键是把 [LS] 定理 8.47 的“每个开集”加强为 (1)。单用定理陈述不够，以下用该文 §8 的估计来证。

**第一步。** 在 [LS] 的中间超曲面 $\Gamma$ 上，记 $s=v_+$，角坐标为 $\omega=(\theta_{\rm BL},\phi_=)$。由 (8.33)、(8.34)、(8.36)，有
\[
 \psi_0(s,\omega)=\sum_{j=-2}^2 c_j(s)Y^{[2]}_{j2}(\omega)+h(s,\omega),\qquad
 \int^\infty s^q |c(s)|^2\,ds=\infty,\qquad
 \int^\infty\!\!\int s^q |h|^2\,d\omega\,ds<\infty .
\]
相位已收入 $c_j$。对任意 $\delta>0$，当可测集 $D\subset S^2$ 面积至少 $\delta$ 时，
\[
 \int_D\left|\sum c_jY^{[2]}_{j2}\right|^2d\omega\ge C_\delta |c|^2,\qquad C_\delta>0 .
\]
否则取单位系数收敛子列。极限是非零解析组合，在除两极外的球面上零集零测，故其模长小于充分小正数的集合面积小于 $\delta/2$，与 $L^2$ 收敛矛盾。于是即使 $D=D_s$ 随 $s$ 变化，只要面积有统一正下界，$\int^\infty\int_{D_s}s^q|\psi_0|^2$ 仍发散。再由 (8.43) 及该式后的全局可积误差估计，在这些集合上 $\psi_0$ 换成 $|F|$ 仍发散。

**第二步。** 在视界角坐标中取任意正面积可测集 $E$，可缩到单张图的紧子集。将 $[t_1,\infty)\times E$ 沿 [LS] §8.1 的映射 $\Pi:(t,\theta)\mapsto(s,\omega)$ 送到 $\Gamma$。由 (8.20) 至 (8.23) 附近的估计，$\partial_t s$ 上下有正界，$s\asymp t$，$\Pi$ 为单射且体积 Jacobian 上下有正界（在角图中亦可用标准球面积）。对充分大的每个 $s$，每个 $\theta\in E$ 有唯一解 $t_s(\theta)\ge t_1$。固定 $s$ 的角映射 $\theta\mapsto\omega(t_s(\theta),\theta)$ 的 Jacobian 正是全 Jacobian 除以 $\partial_t s$ 的绝对值，故其像面积有统一正下界。用第一步及换元得
\[
 \int^\infty\int_E t^q |F(u_\Gamma(t,\theta),t,\theta)|_\gamma^2\,d\theta\,dt=\infty
\]
（函数 $u_\Gamma$ 已包含 [LS] 的角变换）。因此对几乎每个 $\theta$ 此一维积分发散。若有正测度的有限积分例外集，则可再截出积分一致有界的正测度集，矛盾。

**第三步。** [LS] 第 124 页 (8.52) 到 (8.53) 之间的逐点 Grönwall 不等式，连同第 125 页对 I、II 的积分估计，给出
\[
 |F(u_\Gamma(t,\theta),t,\theta)|^2
   \le C|F(u,t,\theta)|^2+\mathcal E(t,\theta),\qquad
 \int^\infty\int t^q\mathcal E(t,\theta)\,d\theta\,dt<\infty .
\]
这里把非负误差积分的上端放到 $u_f$，紧角图上体积密度等价，常数对给定紧 $u$ 区间一致。于是 (1) 成立。这个推导不用 [LS] 引理 8.55 或定理 4.38 的振荡积分论证。

## 6. 射程

由此，在 [LS] 假设成立的黑洞内部小片中，任意连续、局部平方可积联络的延拓都无法由正测度的有界速度类时测地线从该片退出。若能另证泛型真空初值的几乎所有不完整类时测地线均终止于这样的片或其他已可排除的区域，即由推论 B 收卷。特征数据条件的泛型实现、一般大初值黑洞及其他终局的分类在此均未证明。只给一个有此行为的片，不能排除从别处延拓。

[S] J. Sbierski, *Lipschitz inextendibility of weak null singularities from curvature blow-up*, [arXiv:2409.18838](https://arxiv.org/abs/2409.18838).

[LS] J. Luk, J. Sbierski, *The formation of a weak null singularity in the interior of generic rotating black holes*, [arXiv:2604.04877v1](https://arxiv.org/abs/2604.04877v1).

[DL] M. Dafermos, J. Luk, *The interior of dynamical vacuum black holes I*, [arXiv:1710.01722](https://arxiv.org/abs/1710.01722), §1.4.1，第 21 页 Conjecture 3。


### 对照和优先权

独立推导后查旧组汇总所引文献。OpenAI [固定 Kerr 的预印本](https://github.com/openai/math/tree/main/preprints/Generic-Future-Inextendibility-with-Square-Integrable-Connection-Near-a-Fixed-Kerr-Spacetime-September-23-2026) §3 已用边界图、相空间平均从弱延拓取得正测度的受控观测者，§7 用平均 holonomy。其定理 1.2 的端权是 $1,2$，限于双端固定严格转动次极端 Kerr 桥邻域。Yangcheng Li [hexagon:2612.01346v1](https://hexagonmath.org/pdf/2612.01346v1) §§2–5 已有观测者、体积与光学能量传递，应用对象是双分支都满足剪切条件的 Luk 特征数据。不能将这里的测度供给或一般“用紧截断处理坐标”的想法当成首创。本文具体使用的是归一化曲率本身作张量测试，及把 [LS] 的 $\ell=2$ 估计沿可测截面传到几乎每条视界射线。未作穷尽优先权判断。


另经 C1 提醒，已核题录及摘要。Iarochkin–Mamleev–Solganik–Yurov [2026-12-22 公开稿](https://zenodo.org/records/25620798) 已主张 [LS] 的旋转内部加文中相应输入下所有 $p>1$ 的局部排除，且讨论更细的端点尺度。故这里的 LS 应用保留为直接的正测度证明，不计优先。引用 [LS] 时要保留其对未发表上游结果的依赖；若不接受上游，可以把所列几何、曲率估计作为明示假设。
