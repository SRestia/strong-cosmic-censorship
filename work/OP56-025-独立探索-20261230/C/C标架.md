# 不依赖终局模型的曲率积分必要条件

2026-12-30，C 组负责人。此稿不假定双零坐标、渐近模型、对称性或视界存在。目标是从原时空内部检出连续非退化且联络局部平方可积的延拓。下面的结论本身不用真空，只在应用时考虑真空。

## 1　光滑标架丛上的函数

设 $(M,g)$ 为四维光滑整体双曲时空，$\mathcal F$ 为其正交时间定向标架丛。写 $z=(x,e_0,\ldots,e_3)$，$e_0$ 未来单位类时。用标准平移水平场 $H_i$，即速度 $e_i$、标架平行的提升；另取六个固定的基本垂直场。以这十个场为正交单位基的黎曼度量记为 $b$，距离为 $d_b$。$d\mu=d{\rm vol}_g\,d\lambda$，其中纤维上 $d\lambda$ 为 Lorentz 群 Haar 测度（用局部正交标架识别）。$H_i$ 对 $\mu$ 无散。可在给定点取一阶平行的局部基，在该点水平场的底分量的一阶底导数和垂直分量及其纤维导数都为零，立即得到此式。

记 $\mathcal R=(R_{ijkl})$ 和 $\nabla\mathcal R$ 为该标架中曲率和一阶协变导数的数组，以数组欧氏范数计。置
\[
 A=(1+|\mathcal R|^2)^{1/2},\qquad B=(1+|\nabla\mathcal R|^2)^{1/2},\qquad
 h=\min\{A^{-1/2},A/B\}.
\]
若 $\partial_b$ 是 $(\mathcal F,d_b)$ 的度量完备化所添点，则定义
\[
 \rho(z)=\min\left\{\operatorname{dist}_b(z,\partial_b),
                     \inf_{z'}\big(d_b(z,z')+h(z')\big)\right\}.  \tag{1}
\]
空边界距离照例取无穷。只在同一连通分支取下确界。于是 $0<\rho\le h\le1$ 且 $\rho$ 为 1-Lipschitz 函数，正性由内紧小球上 $h$ 正下界和离球距离得到。度量 $\rho^{-2}b$ 完备。确实其 Cauchy 列亦为 $b$-Cauchy，且 $\log\rho$ 在新距离下 1-Lipschitz，故不可能到达 $\partial_b$。当地紧完备长度空间的 Hopf–Rinow 定理给出紧支 Lipschitz 截断 $\chi_j\to1$，$0\le\chi_j\le1,\ |H_i\chi_j|\le C/\rho$。取该距离的半径 $j,2j$ 截断即可。

**定理 1**　如果 $\iota$ 为题面的延拓，在任一延拓坐标紧集 $P$ 及任意 $D<\infty$ 上，有
\[
 \int_{\{z:\ \iota x\in P,\ |\iota_*e_i|\le D,\ 0\le i\le3\}}
             \rho^2|\mathcal R|^2\,d\mu \ <\ \infty .             \tag{2}
\]
这里及下文坐标大小用普通欧氏范数。若同一紧集由多个图覆盖，逐图取内紧子集。

**证明。** 取延拓坐标图上位置和标架数组的光滑紧支函数，拉回为 $\eta$，在 (2) 的区域为 1。令 $E_i^\alpha=(\iota_*e_i)^\alpha$，在支集内记 $G=|\widetilde\Gamma|$。因 $H_i E_j^\alpha=-\widetilde\Gamma^\alpha_{\beta\gamma}E_i^\beta E_j^\gamma$，有 $|H_i\eta|\le C(1+G)$。又有
\[
 \int_{\mathrm{supp}\,\eta}(1+G^2)\,d\mu<\infty .
\]
的确底体积在该图紧集与 Lebesgue 测度等价，纤维体积一致有界，可用连续的目标正交标架将其置于 Lorentz 群一个固定紧集。

在延拓坐标中展开曲率。对 $C_{jkl}=\widetilde g_{\alpha\delta}
 E_l^\alpha \widetilde\Gamma^\delta_{\beta\gamma}E_j^\beta E_k^\gamma$，选取匹配号约定，有
\[
 \mathcal R_{ijkl}=H_i C_{jkl}-H_j C_{ikl}+O(G^2),\qquad |C_{jkl}|\le C G.
\]
这只用了 $\partial\widetilde g=\widetilde\Gamma*\widetilde g$ 和上述 $H_i E_j$ 公式。按 $i,j,k,l$ 求和配对
$\eta^2\chi_j^2\rho^2\mathcal R_{ijkl}$（此处把截断序号和指标分开理解）。无散分部积分后，仅用
\[
 |\rho^2\mathcal R|\le1,\qquad
 |H_i(\rho^2\mathcal R)|\le 2\rho|\mathcal R|+\rho^2 B\le3\rho A.
\]
因 $\chi_j$ 在原标架丛中紧支，分部积分无边界项，Lipschitz 权可直接弱求导。令 $I_j=\int\eta^2\chi_j^2\rho^2|\mathcal R|^2\,d\mu$，各项给出
\[
 I_j\le C\int_{\mathrm{supp}\,\eta}(1+G^2)\,d\mu+
 C\int_{\mathrm{supp}\,\eta}|\eta\chi_j|\,\rho |\mathcal R|G\,d\mu .
\]
特别是导数打在 $\chi_j$ 上的项含 $\rho^2/\rho=\rho$，由末项支付。吸收再取 Fatou 引理得 (2)。$\square$

## 2　只用原时空的结论

**定理 2**　若有未来弱延拓，则在 $\mathcal F$ 中有正 $\mu$ 测度的初标架，使 $H_0$ 的正向寿命 $T$ 有限且
\[
                \int_0^T \rho(z_s)^2|\mathcal R(z_s)|^2\,ds<\infty ,
                \qquad z_s=\exp(sH_0)z.                          \tag{3}
\]
等价地，可在原 Cauchy 超曲面上的单位未来类时初相和任意空间正交补架中检验“几乎处处”版本，空间转动不影响 (1) 的等价类。若右边想只用曲率而非延拓坐标，(1)、(3) 已完全内禀。

**证明。** 用 [C主稿 §2](C主稿.md) 的边界图停止论证，取速度在未来类时紧球且终止于图的正测度初相，同时由该论证的 $\int G$ 估计删掉沿线 $G$ 不可积的零集。按常数单位化，用径向分解或 Fubini 可得单位壳正测度的初相。取任意正交空间补架，其在图中有界，沿轨道平行移动后仍有界，由单位类时向量在图中有界及稳定子紧即知。按可数个常数截断，得初标架正测度子集，有统一速度、图和时间上界。固定流时在存活集合用 $\mu$ 不变换元，并积至时间上界，(2) 给出 (3) 几乎处处。单位速测地线在过去与初始 Cauchy 面横截，必要时先取延拓图在其时序未来。沿光滑紧初段续回，积分只增有限值。流箱分解给截面上的正测度。$\square$

因此，只要在题面 $X$ 的某一数据上，几乎所有有限寿命类时测地线都违反 (3)，便已排除该时向延拓。惟 (3) 在光滑 Kerr 的可延拓片中当然可以成立。它不能自动消灭光滑或较弱曲率爆破的出口。

## 3　如何核对尺度

若沿某条尾段取 $\tau=T-s$，对每个晚时 $s$，在 $z_s$ 的 $c\tau$ 标架丛球上具备
\[
 \operatorname{dist}_b(z_s,\partial_b)\ge c\tau,\qquad
 |\mathcal R|\le C\tau^{-2},\qquad |\nabla\mathcal R|\le C A/\tau,
\]
则由 (1) 得 $\rho(z_s)\ge c'\tau$。若另有
$\int_0^{\tau_0}\tau^2|\mathcal R(z_{T-\tau})|^2\,d\tau=\infty$，则该线被 (3) 排除。可容许常数含对数损失并相应改变末积分。此核法须控制邻球，不能只用中心值。定理 1 的取证也可不用 (1) 中的 $h$，只要另造正的 Lipschitz 尺度 $\rho\le1$ 使三条用到的乘积界和截断性质成立。

上述条件不是 [C主稿](C主稿.md) §5 所引 [LS] 结论的直接重述。[LS] 的主项准许零点，分量和导数的相对界在附近未必成立。对该类用主稿的有向测试更方便。
