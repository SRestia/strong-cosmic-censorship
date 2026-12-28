# 研究席 I：引理 P1、P2 的完整证明，去掉"正测度"的部分结果，初值空间的检查

## 0. 时间记录
- 准备始 2026-12-26 23:33:56；主攻始 23:37；主攻止：2026-12-27 00:05（有效主攻约 30 分钟，未用满 60 分钟；主结果写完、通读自查一遍后停）。
- 中断：无。23:48 收到负责人传话，改为：先查 L §14，再写 P1、P2，再试去掉正测度。
- 读过：补充席说明、D.md（23:49 版）、L.md（23:49 版）、refs/2308.13031，另取 arXiv 1301.1072、2009.08968 核对定理陈述。

## 1. 一句话结论
没有解决原猜想，也没有完整得到 (R1)。得到的是：
1. **P1、P2 成立**，写成命题 1、2，且 P1 在一个更简单、控制更强的初值空间 $\mathscr D_*$ 中成立（不再需要 D 的 Morrey 范数）。连同 D 的 P3、引理 C(1)、C′，**定理 N′（可见边界点在每个图卡中三维零测，延拓类为纯 $C^0\cap W^{1,2}_{loc}$）在 $\mathscr D_*$ 中成立**；全链条我逐步读过，没有发现缺口，但尚无第三人复审。
2. **定理 3（新，去掉"正测度"的部分结果）**：泛型初值下，任何 $C^0\cap W^{1,2}_{loc}$ 延拓的**任何**可见边界点附近，可见区域的四维体积沿好环半径 $T\to\infty$ 比 $T$ 的任何负幂都小。所以多项式慢关闭（极端视界型）的可见点，哪怕只有一个，也被排除。
3. **定理 3′（新）**：把定理 3 的单个脉冲换成逐个累加约 $T^{1+\pi}$ 个脉冲后，指数关闭（次极端型）与 $e^{-t^m}$ 关闭的零测可见点也被排除，只要关闭是"正则"的（可见体积在固定倍数的盒之间可比到 $t$ 的幂）。
4. **命题 4（负面，重要）**：一切满足 $h-\delta=O(r^{-1})$ 的初值（几乎所有教科书意义的渐近平坦初值）合起来在 $\mathscr D_*$ 中是贫乏集。因此这些"泛型"结论对经典渐近平坦初值本身不作断言，只给出稠密性（推论 5）。

## 2. 约定与初值空间
记号同 D.md §2、§3。$B_t=\{\rho\le t\}$，$A_t=\{\rho\ge t\}$，$S_t=\partial B_t$，$F_t=\partial J^+(A_t)$；$k$ 为 $S_t$ 的内向零法向，$-g(k,n_\Sigma)=1$；$E(\theta,s')=\exp_\theta(s'k)$；$\mathcal A$ 为面积元，$\mathcal A(\theta,0)=1$。$l$ 为另一零方向，$g(k,l)=-1$。

**空间 $\mathscr D_*$.** 固定 $\frac12<q<1$，$0<w<q-\frac12$，再取 $q<q'<1$。
$$\|(h-\delta,K)\|_*=\sup\langle x\rangle^q|h-\delta|+\|\langle x\rangle^w(\partial h,K)\|_{L^2}\quad(\text{每个端上}).$$
$\mathscr D^\infty$：光滑真空初值，$|\partial^\alpha(h-\delta)|=O(|x|^{-1-|\alpha|})$，$|\partial^\alpha K|=O(|x|^{-2-|\alpha|})$。$\mathscr D_*$ 为 $\mathscr D^\infty$ 在 $C^\infty_{loc}(\Sigma)+\|\cdot\|_*$（及度量局部一致正定）下的闭包。它可分、完备可度量；元素是光滑完备真空初值，且 $\|\cdot\|_*$ 的尾趋于零。"泛型"指剩余集。
**好环.** $\{t/2\le|x|\le4t\}$ 为好环，若每个端上 $D$ 与平坦数据的尺度不变 $C^{m_0}$ 距离 $\sum_{|\alpha|\le m_0}|x|^{|\alpha|}(|\partial^\alpha(h-\delta)|+|x||\partial^\alpha K|)\le t^{-q'}$（$m_0$ 固定大）。$\mathscr G_J=\{$有 $t\ge J$ 的好环$\}$ 开且含 $\mathscr D^\infty$，故 $\mathscr G_\infty=\bigcap_J\mathscr G_J$ 剩余，且 $\mathscr D^\infty\subset\mathscr G_\infty$。好环中 $S_{t'}$（$t'\in[t,2t]$）沿 $k$ 的初始扩张 $<0$，由 Raychaudhuri，$\mathcal A$ 沿生成元**不增**且 $\le1$。
（D 的空间 $\mathscr D$ 多一个 Morrey 范数；D 的 P1 在 $\mathscr D$ 中也对。这里换空间是因为 $\mathscr D_*$ 更简单，且允许尺度临界强度的脉冲，这是定理 3 需要的。）

## 3. 对 L §14 的检查（未见硬伤）
- (1) $H^3$-a.e. 边界点 $\int_{B_r}|\tilde\Gamma|^2=o(r^3)$：对。(2) Riccati：$|D\varphi|$ 的方程系数正确，$\int_{B}I\,dx\le C(b^4)^{1/2}(\varepsilon_1b^2)^{1/2}=C\varepsilon_1^{1/2}b^3$ 正确。(3) 用到 $\mathcal A\ge\mathcal A^*$，它来自好环上的初始扩张 $<0$，对。
- D 的引理 C′ 是另一条独立的路（固定紧集、$s\to0$，沿 $V''$ 的竖线对 $\log H$ 积分，方程对 $H$ 只差一个可积项 $\int H\le Cb$）。我独立推出同一论证，它不需要 $\varepsilon_1$ 小，也不需要好点条件；下面定理 3 用的是它，因为零测可见点未必满足 $r^{-2}\int|\Gamma|^2\to0$。
- D 引理 C(1) 可以更短：用"菱形引理"（L §1 引理 0）知图卡因果菱形等于 $M$ 中的菱形，故时间分离 $\tau(c_j,q)$ 在两图卡中相等，且 $|\tau^2+\eta(q-c_j,q-c_j)|\le C\varepsilon_0b^2$；沿 $c_6$ 到 $q$ 的类时直线段作连续性论证，闭性由"图上的点不是 $M''$ 的点"给出。只用 $|\tilde g-\eta|\le\varepsilon_0$。

## 4. 命题 1（P1，一般密度，尺度临界）
**设定.** $D=(h,K)\in\mathscr D_*$，$t$ 为大的好环半径，$t'\in[t,2t]$。$\mathsf a_0\ge0$ 光滑，紧支于 $S_{t'}$，$P$ 为 $\mathrm{supp}\,\mathsf a_0$ 附近切于 $S_{t'}$ 的单位对称无迹光滑张量场，$\Gamma_0\in C_c^\infty(0,1)$，$\int\Gamma_0=0$，$\Gamma_1'=\Gamma_0$，$\Gamma_1\in C_c^\infty(0,1)$。$\rho$ 遍历二进数，
$$\mathfrak e=\sum_{\rho\le 8t}\rho^{-1}\sup_x\int_{S_{t'}\cap B_\rho(x)}\mathsf a_0^2\,d\theta .$$
若 $\mathsf a_0^2\le E$ 且 $\int\mathsf a_0^2\le E\mathbf a$，则括号内 $\le E\min(C\rho^2,\mathbf a)$，故 $\mathfrak e\le CE\,\mathbf a^{1/2}$。

**命题 1.** 存在普适 $c_0>0$，若 $t$ 大、$\mathfrak e\le c_0$，则对小 $s$ 存在光滑 $D_s\in\mathscr D^\infty$：
(a) $D_s=D$ 于 $B_{t'}$，且在 $S_{t'}$ 处无穷阶相切；
(b) 在外侧法距离 $z\in(0,s)$ 的层内，$h_s=h+s^{1/2}\mathsf a_0P\Gamma_1(z/s)+h_2$，$K_s=K-\frac12s^{-1/2}\mathsf a_0P\Gamma_0(z/s)+K_2$（号取为内行），且 $|\nabla_{tan}^i\partial_z^jh_2|\le C_{ij}s^{1-j}$，$|\nabla_{tan}^i\partial_z^jK_2|\le C_{ij}s^{-j}$（$C_{ij}$ 依赖 $D,t,\mathsf a_0$，不依赖 $s$）；
(c) $\limsup_{s\to0}\|D_s-D\|_*^2\le o_{t\to\infty}(1)+C\,t^{2w}\!\int\mathsf a_0^2+C(t^q\mathfrak e)^2$。

*证明.*
**1° 解算子.** Mao–Oh–Tao 2308.13031 Lemma 2.5：对凸锥 $C$，$S_c,T_c$ 是与核（$-1$、$-2$ 次齐次，原点外光滑，支于 $C$）的卷积，$\partial_i\partial_jS_c^{ij}f=f$，$\partial_iT_c^{ij}f=f^j$。取窄锥 $C_j$（轴 $c_j$，盖满方向球）与零次齐次单位分解 $\chi_j$，支集在 $c_j$ 附近，$\mathsf Sf=\sum_jS_{c_j}(\chi_jf)$，$\mathsf Tf=\sum_jT_{c_j}(\chi_jf)$。$y\in\mathrm{supp}\chi_j$、$x-y\in C_j$ 时夹角 $<60^\circ$，故 $|x|^2\ge|y|^2+|x-y|^2$。所以 $\mathsf Sf(x)$ 只用 $\{|y|\le|x|\}$ 中的 $f$，积分收敛，$\mathrm{supp}f\subset\{|x|\ge t'\}$ 时支集不变；$\partial\partial\mathsf Sf=f$，$\partial\mathsf Tf=f$。**不需要矩条件，电荷变化由 $r^{-1}$ 尾吸收。**
约束写成（$\tilde h=h-\delta$，系数为 $\tilde h$ 的光滑函数；未知量用迹反转）
$$\partial_i\partial_jh_{ij}-\Delta\mathrm{tr}h=\partial(\tilde h\,\partial h)+\partial h\,\partial h+KK,\qquad \partial_iK_{ij}-\partial_j\mathrm{tr}K=\partial(\tilde hK)+\partial h\,K.\tag{4.1}$$

**2° 外部规整化.** 在每个端上取截断 $\tilde\chi=1$（$|x|\le3t$），$=0$（$|x|\ge3.5t$），令 $h^\sharp=\delta+\tilde\chi(h-\delta)$，$K^\sharp=\tilde\chi K$。残差支于好环，尺度不变大小 $\varepsilon=Ct^{-q'}$。在尺度不变的加权 $C^{m,\alpha}$ 空间 $|\partial^\alpha u|\lesssim\varepsilon\,t\,|x|^{-1-|\alpha|}$ 中用 $\mathsf S,\mathsf T$ 作压缩（二次源 $\lesssim\varepsilon^2t^2|x|^{-4}$，$\mathsf S$ 后 $\lesssim\varepsilon^2t|x|^{-1}$），得 $D^\flat\in\mathscr D^\infty$，$D^\flat=D$ 于 $B_{3t}$，且在 $|x|\ge t/2$ 上
$$|x|^{|\alpha|}\big(|\partial^\alpha(h^\flat-\delta)|+|x||\partial^\alpha K^\flat|\big)\le C\varepsilon\,t/|x| .\tag{4.2}$$
$\|D^\flat-D\|_*\le(D\text{ 在 }|x|\ge3t\text{ 的尾})+Ct^{q-q'}+Ct^{w+1/2-q'}\to0$（$w+\frac12<q<q'$）。以下对 $D^\flat$ 加脉冲。

**3° 范数.** 对 $R=2^kt'$ 与支于 $|x|\ge t'$ 的 $F$，令 $F_{\rho,R}=\sup_{|x|\sim R}\big(\rho^{-1}\int_{B_\rho(x)}|F|^2\big)^{1/2}$（$\rho\le R/4$），$n_R(F)=\sum_{\rho\le R/4}F_{\rho,R}$（**先取 sup 再对尺度求和**）。
$$\|u\|_Z=\sup_R(R/t)^q\big(\sup_{|x|\sim R}|h_2|+n_R(\partial h_2)+n_R(K_2)\big).$$
**双线性估计.** 每个 (4.1) 右端的项经 $\mathsf S,\mathsf T$ 后，$Z$ 范数 $\le C\|u\|_Z\|u'\|_Z$。核按 $|x-y|\le R/8$（近）与 $|y|\sim R'\le R$、$|x-y|\gtrsim R$（远）分开。近处，略去指标 $R$：
 (α) $|\mathsf S\partial(\tilde hF)|\le C\sup|\tilde h|\sum_\rho\rho^{-2}\int_{B_\rho}|F|\le C\sup|\tilde h|\sum_\rho F_\rho$（Cauchy–Schwarz：$\rho^{-2}\rho^{3/2}\rho^{1/2}=1$）。
 (β) $TG$，$T$ 为 $-3$ 次齐次、球面平均零的核加 $c\delta$，$G=\tilde hF$（给出 $\partial\mathsf S\partial(\tilde hF)$、$\mathsf T\partial(\tilde hF)$）：$B_{2\rho}$ 内用 $L^2$ 有界性，外面逐点 $\sum_{\sigma>\rho}\sigma^{-3}\sigma^{3/2}\sigma^{1/2}G_\sigma$，故 $(TG)_\rho\le C\sum_{\sigma\ge\rho}(\rho/\sigma)G_\sigma$，对 $\rho$ 求和得 $\le C\sum_\sigma G_\sigma$。
 (γ) $|\mathsf S(FG)|\le C\sum_\rho\rho^{-1}\int_{B_\rho}|FG|\le C\sum_\rho F_\rho G_\rho\le Cn(F)n(G)$。
 (δ) $Q=\partial\mathsf S(FG)$ 或 $\mathsf T(FG)$，核 $\le|x-y|^{-2}$。令 $m=|FG|dx$，$m_\rho=\sup_x\rho^{-1}m(B_\rho(x))\le F_\rho G_\rho$。因 $|\cdot|^{-2}*|\cdot|^{-2}=C|\cdot|^{-1}$，$B_{2\rho}$ 内质量的贡献满足 $\int_{B_\rho}\le C\,m(B_{2\rho})\sup_y\sum_{\sigma\le4\rho}\sigma^{-1}m(B_\sigma(y))$，外面逐点 $\le C\sum_{\sigma>\rho}\sigma^{-1}m_\sigma$；故
 $$Q_\rho\le C\Big(m_{2\rho}\sum_\sigma m_\sigma\Big)^{1/2}+C\sum_{\sigma>\rho}(\rho/\sigma)m_\sigma,\qquad \sum_\rho Q_\rho\le C\big(n(F)n(G)\big)^{1/2}\sum_\rho(F_\rho G_\rho)^{1/2}+C\,n(F)n(G)\le C\,n(F)n(G).$$
 远处，$|y|\sim R'\le R$ 的环对 $|x|\sim R$ 处的贡献：(γ)(δ) 为 $R^{-1}\int_{|y|\sim R'}|FG|\le(R'/R)n_{R'}(F)n_{R'}(G)$（(δ) 为逐点值乘 $R$，$n_R$ 对常数函数 $g$ 为 $\simeq Rg$）；(α)(β) 为 $(R'/R)^2$ 倍。乘 $(R/t)^q$，用 $\|\cdot\|_Z$ 的权，$\sum_{R'\le R}(R/t)^q(R'/R)(t/R')^{2q}\le C$（$\frac12<q<1$）。
 $\chi_j$ 与 $\partial$ 的交换子多 $|y|^{-1}$、核降一阶，同样估计。∎(3°)
由 (4.2)，$D^\flat$ 在 $|x|\ge t'$ 上的同型量 $\sup|\tilde h^\flat|+n_R(F^\flat)\le C\varepsilon t/R$，故"$D^\flat\times u$"的算子范数 $\le C\varepsilon\to0$。

**4° 源.** 令 $(h^{(1)},K^{(1)})=D^\flat+$脉冲，其中 $z$ 为 $h^\flat$-法坐标，$P$ 关于 $h^\flat$ 切向无迹。在 $D^\flat$ 处线性化的约束作用于脉冲 $\dot h=s^{1/2}\mathsf a_0P\Gamma_1$、$\dot K$：$\mathrm{tr}\dot h=\mathrm{tr}\dot K=0$；$\mathrm{div}\,\dot h$ 的切向分量只含切向导数，法向分量为第二基本形式与 $\dot h$ 的缩并，故 $\mathrm{div}\,\mathrm{div}\,\dot h=O(s^{-1/2})$，同理 $\mathrm{div}\dot K=O(s^{-1/2})$。所以**与 $D^\flat$ 交叉的项没有 $s^{-1}$ 或 $s^{-3/2}$ 阶**。残差 $=f_1+\mu+\partial\Xi$：$f_1=O(s^{-1/2})$ 支于厚 $s$ 的层；$\mu=O(s^{-1}\mathsf a_0^2)$，$|\mu|\le Cs^{-1}\mathsf a_0^2(|\Gamma_0|^2+|\Gamma_1|^2+|\Gamma_1\Gamma_0'|)$；$\Xi$ 为脉冲自乘 $\tilde hF=O(1)$，支于层。
脉冲：$F=s^{-1/2}\mathsf a_0P\Gamma_0$ 满足 $\int_{B_\rho}|F|^2\le C\int_{S_{t'}\cap B_{2\rho}}\mathsf a_0^2$（$\rho\ge s$），$\rho<s$ 时 $\le C\sup\mathsf a_0^2\,\rho^3/s$，后者对 $n$ 的贡献 $O_{\mathsf a_0}(s^{1/2})$。故由 $\sum_\rho(\rho^{-1}E_\rho)^{1/2}$ 与 Cauchy–Schwarz：对 $\mathsf a_0^2\le E$、总量 $\le E\mathbf a$ 的情形 $n(F)\le C(E\mathbf a^{1/2})^{1/2}$（两端几何级数）。【一般 $\mathsf a_0$ 时以 $\mathfrak e_{1/2}:=(\sum_\rho(\rho^{-1}\sup\int_{B_\rho}\mathsf a_0^2)^{1/2})^2$ 代替 $\mathfrak e$；本稿只用 $\mathsf a_0^2\le E$ 的情形，两者都 $\le CE\mathbf a^{1/2}$，以下 $\mathfrak e$ 一律指这个上界。】
$\mathsf S\mu,\partial\mathsf S\mu,\mathsf T\mu$：同 (γ)(δ)，$Z$ 范数 $\le C\mathfrak e$。$f_1$ 与 $\Xi$：$o_s(1)$（厚 $s$ 的层上 $L^1_z$ 范数为 $O(s^{1/2})$；$\Xi$ 有界，$\sum_\rho(\rho^{-1}\min(\rho^3,s\rho^2,s))^{1/2}\to0$）。
**5° 压缩.** $u=(\mathsf S,\mathsf T)[\text{残差}+(D^\flat+\text{脉冲})\times u+u\times u]$。线性系数 $\le C(\varepsilon+\mathfrak e^{1/2})\le\frac14$，故有唯一小解，$\|u\|_Z\le C\mathfrak e+o_s(1)$。于是 $\sup|x|^q|h_2|\le Ct^q\mathfrak e+o_s(1)$；$\int_{|x|\sim R}|F_2|^2\le CR\,n_R^2$，$\sum_RR^{2w+1}(t/R)^{2q}\|u\|_Z^2\le Ct^{2w+1}\|u\|_Z^2\le C(t^q\|u\|_Z)^2$（$2w+1<2q$）；脉冲自身给 $t^{2w}\int\mathsf a_0^2$。得 (c)。
**6° 层内正则性.** 先取 $u=O(s)$、$\partial u=O(1)$ 的自洽假设：$u\times$脉冲给出的 $\partial(h_2F)$、$F_2F$ 分别为 $O(s^{1/2})$ 的全导数与 $O(s^{-1/2})$，不破坏它。 沿球面的旋转场与核的交换子仍是同次齐次、同支集的核，故各阶切向导数满足同一主部的线性方程，压缩常数与 $s$ 无关，在 $Z$ 中一致有界。在 $|x|-t'=z\in(0,s)$ 处只用 $|x-y|\le Cz$ 的源。对切向光滑的层状源 $g(z',\theta)$：$-2$ 次核在平面 $\{z=const\}$ 上可积（锥与球面横截），故 $\partial\mathsf S\mu=O(\int_0^z|\mu|dz')=O(1)$，$\mathsf S\mu=O(s)$；对支于半空间锥内的 $-3$ 次核 $\mathcal K$，$\int_{\{z=1\}}\mathcal K=\int_{S^2}\mathcal K=0$（中心投影），故它把层状函数映为 $O(\sup|g|+s\sup|\nabla_{tan}g|)$，没有对数；球面与平面之差多一个因子 $z$。每个 $\partial_z$ 至多损失 $s^{-1}$。得 (b)。
**7° 光滑与归属.** $s$ 固定时整个方程按半径三角化，$\partial^\alpha u$ 满足主部相同、非齐次项只含低阶导数的线性方程，逐阶在 $\{|x|\le R\}$ 上封闭，$u\in C^\infty$，支于 $|x|\ge t'$，故在 $S_{t'}$ 无穷阶为零。源在 $|x|\ge4t$ 外只剩 $O(|x|^{-2-2q})$ 的二次项，$2q>1$，代回得 $u=O(|x|^{-1})$，在二进环上重标度得各阶衰减。故 $D_s\in\mathscr D^\infty$。∎

**因果上哪些区域不变.** $D_s=D$ 于 $B_{t'}$，故 $\mathcal C:=M_D\setminus J^+(A_{t'})$ 等距含于 $M_{D_s}$，是两者公共的开过去集，$\partial\mathcal C=F_{t'}$。$A_{t'}$ 上处处可能变（长程尾与 2° 的外部替换），但只影响 $J^+(A_{t'})$。

## 5. 命题 2（P2，薄层）
**核对过的引用.** Luk–Rodnianski 1301.1072 Theorem 3 及 2009.08968 Theorem 3.2、3.3（已读原文）：$[0,I]\times[0,\epsilon]\times\mathbb S^2$ 上的特征初值，两张初始零面上 $\Omega=1$、$b=0$（长方向），光滑数据满足：度量、$\log\Omega$ 属 $L^\infty W^{3,2}$；$\eta,\underline\eta$、两个迹属 $L^\infty W^{3,2}$，Gauss 曲率属 $L^\infty W^{2,2}$；两个剪切与 $\omega,\underline\omega$ 只需在各自方向上属 $L^2W^{3,2}$；界为 $D_0$。则存在只依赖 $D_0,I$ 的 $\epsilon>0$，光滑解存在且唯一，同型范数 $\le C(D_0,I)$。**短方向剪切的 $L^2$ 界不需要小。**

**命题 2.** 设 $\mathcal K=\{E(\theta,s'):\theta\in\bar O,0\le s'\le\bar s(\theta)\}$ 紧，严格在割点前，$\mathsf a_0$ 支于 $O$，$D_s$ 如命题 1。则 $s\le s_0(D,\mathcal K,\mathsf a_0)$ 时，$M_{D_s}$ 含光滑层 $\mathcal L_s\cong\mathcal K\times[0,s]$，$\{v=0\}=\mathcal K\subset\partial\mathcal C$，$v$ 为横截零测地线（切向 $l$）的参数。沿 $l$ 平行的标架 $(k,e_A,l)$ 中：
 (a) $\underline{\hat\chi}_{AB}=s^{-1/2}\mathsf a_0\mathcal A^{-1/2}P_{\parallel,AB}\,\Gamma_0(v/s)\cdot c+r_s$，$\|r_s\|_{L^2(\mathcal L_s)}\to0$，$c\ne0$ 为只由归一化定的常数，$P_\parallel$ 为沿 $k$ 平行移动；
 (b) 度量在 $\mathcal L_s$ 上一致收敛到 $\mathcal K$ 上的值，其余联络系数 $O(1)$，除 $R(l,e_A,l,e_B)$ 外曲率分量在 $L^2(\mathcal L_s)$ 中为 $O(1)$，即平均量级 $s^{-1/2}$。
常数依赖 $D,\mathcal K,\mathsf a_0$。**不要求 $\mathsf a_0$ 小，小只对 $s$ 要求。**

*证明.*
**1° $\Sigma$ 附近厚 $s$ 的区域.** 在 $\theta_c\in\bar O$ 处用坐标 $x=\theta_c+s\hat x$。由命题 1(b)，重标度数据为 $\hat h=\delta+s^{1/2}\mathsf a_0P\Gamma_1(\hat z)+O(s)$，$\hat K=-\frac12s^{1/2}\mathsf a_0P\Gamma_0(\hat z)+O(s)$，$C^m$ 意义。$\eta+s^{1/2}\mathsf a_0P\Gamma_1(\hat z+\hat\tau)$（冻结 $\theta_c$ 处的 $\mathsf a_0P$）是线性化方程的精确 TT 解，代入 Einstein 方程误差 $O(s)$（二次项与切向变化各为 $O(s)$）。单位尺度区域上的 Cauchy 稳定性给出解 $=\eta+s^{1/2}\mathsf a_0P\Gamma_1(\hat z+\hat\tau)+O(s)$。切向导数 $\partial_\theta$ 作用于重标度方程时方程族对 $\theta_c$ 光滑，故各阶 $\partial_\theta$ 保持同样的界。还原尺度：在从 $S_t$ 出发、$l$ 方向的外行零锥段 $\mathcal N=\{0\le v\le s\}$ 上，$\underline{\hat\chi}=cs^{-1/2}\mathsf a_0P\Gamma_0(v/s)+O(1)$，其余联络系数及其各阶角导数 $O(1)$；度量变化 $O(s^{1/2})$，Gauss 曲率 $O(1)$（只含切向导数）。所以 $\mathcal N$ 上的数据满足引用定理的界，$\int_0^s|\underline{\hat\chi}|^2dv\le C\sup\mathsf a_0^2$，与 $s$ 无关。
**2° 长方向数据与闭曲面延拓.** $F_t$ 的截面 $E(\cdot,s')$，$s'$ 仿射，故 $\Omega=1,b=0$。固定 $\theta_0\in\bar O$。取 $\theta_0$ 的圆盘 $U_1\Subset U_2$（小）。在 $\mathbb S^2$ 上给自由数据：初始截面上 $(\gamma,\mathrm{tr}\chi,\mathrm{tr}\underline\chi,\eta)$ 光滑延拓，在 $U_1$ 为真值，$\mathrm{tr}\chi$ 在 $U_2$ 外取 $\theta_0$ 处的值；共形类由沿 $s'$ 的剪切决定，在 $U_1$ 用真剪切 $\hat\chi$，在 $U_2$ 外用 0，中间取 $\zeta\hat\chi$，$0\le\zeta\le1$（在 $U_2$ 的正交标架中截断，再积分出 $\hat\gamma$；$\zeta=0$ 处 $\hat\gamma$ 不随 $s'$ 变，与全局共形类相容）。$\partial_{s'}^2\sqrt{\mathcal A}=-\frac12\zeta^2|\hat\chi|^2\sqrt{\mathcal A}$，由 Sturm 比较，$\sqrt{\mathcal A}$ 不小于未截断的解；后者在 $U_2$ 上于 $[0,\bar s+\delta]$ 为正（割点前没有共轭点，紧性，$U_2$ 小）。故延拓数据光滑、非退化，$\mathrm{tr}\underline\chi,\eta$ 由沿 $s'$ 的线性 ODE 解出，全部界有限。$\mathcal N$ 方向同样把 $\gamma,\underline{\hat\chi}$ 截断延拓。应用引用定理，$I=\bar s+\delta$，$s\le\epsilon$：得 $[0,I]\times[0,s]\times\mathbb S^2$ 上的光滑解。
**3° 影响域.** 度量为 $-4\Omega^2ds'dv+\gamma(d\theta-b\,ds')^2$（$b=0$ 于 $v=0$，$|b|\le Cs$）。因果曲线满足 $|d\theta-b\,ds'|^2\le C\,ds'\,dv$，总角位移 $\le C(\sqrt{sI}+sI)\to0$。故 $U_0\Subset U_1$ 上的解只依赖 $U_1$ 上的真数据；不同 $\theta_0$ 的局部解由唯一性在重叠处一致，有限个覆盖 $\bar O$，得层 $\mathcal R_s$。
**4° $\mathcal R_s$ 在 $M_{D_s}$ 中.** 令 $M^*$ 为 $\mathcal C$、1° 的薄区域与 $\mathcal R_s$ 之并。(i) *跨 $F_t$ 光滑*：$D_s-D$ 在 $S_t$ 无穷阶为零，故 $\mathcal N$ 上数据在 $v=0$ 的各阶 $v$-导数与 $D$ 相同；$F_t$ 上各阶横截导数由从该角点出发的线性 ODE 决定，故与 $M_D$ 的相同。(ii) *整体双曲*：$\mathcal R_s$ 中过去不可延因果曲线沿 $s',v$ 不增，由 3° 不从侧面离开，必到 $\mathcal N$ 或 $F_t$，随后进入薄区域或 $\bar{\mathcal C}$，最后与 $\Sigma$ 的开子集 $\Sigma'=\mathrm{int}B_t\cup(\bar O$ 的外侧小邻域$)$ 恰交一次（侧边略收缩使 $M^*$ 开）；(iii) *Hausdorff*：不同局部块按坐标 $(\theta,s',v)$ 粘合，割点前 $E$ 为嵌入，$\mathcal K$ 有管状邻域。故 $M^*$ 是 $D_s|_{\Sigma'}$ 的整体双曲发展，由极大性嵌入 $D(\Sigma')\subset M_{D_s}$。
**5° 主项.** 由定理的估计 $\|\partial_v\gamma\|_{L^2_v}\le C$，度量在 $v\le s$ 内变化 $\le Cs^{1/2}$；$\eta,\underline\eta,\mathrm{tr}\chi,\mathrm{tr}\underline\chi$ 一致有界。结构方程（$\Omega=1+O(s^{1/2})$）
$$\nabla_k\underline{\hat\chi}+\tfrac12\mathrm{tr}\chi\,\underline{\hat\chi}=\nabla\hat\otimes\underline\eta+\underline\eta\hat\otimes\underline\eta-\tfrac12\mathrm{tr}\underline\chi\,\hat\chi+2\omega\underline{\hat\chi}$$
中，$\omega$ 在 $v=0$ 为零且 $\partial_v\omega$ 有界于相应范数，故右端在 $L^2(\mathcal L_s)$ 中为 $O(s^{1/2})$；$\frac12\mathrm{tr}\chi=\partial_k\log\mathcal A^{1/2}$。积分得 (a)。(b)：Gauss、Codazzi 方程把其余曲率分量用联络系数及其一阶角导数表示；双零标架与 $l$-平行标架之差为 $O(s)$ 加固定光滑变换。∎

**对 D §6.3 的评语.** D 的 P1、P2 正确。需要补写的只有上面的 4°（层确实落在 $M_{D_s}$ 内）和 1° 中"其余系数 $O(1)$ 而非 $O(s^{-1/2})$"的理由，这里已补。D §6.5(4) 的开性宜用序列写：若不存在合格的 $(s,\mathcal O')$，则有 $s_k\to0$ 与 $D''_k\in E_i$，$D''_k$ 与 $D_{s_k}$ 在所需紧集上的 $C^k$ 距离 $\le1/k$ 的任意函数；P3 的证明对 $D''_k$ 逐字成立，矛盾。

## 6. 定理 N′ 在 $\mathscr D_*$ 中，与定理 3
**定理 N′（D 的定理 N / L §14，换到 $\mathscr D_*$）.** 存在 $\mathscr D_*$ 的剩余集，使其中初值的 MGHD 的任何 $C^0\cap W^{1,2}_{loc}$ 延拓，可见边界点在每个边界图卡中三维零测。
*与 D §6.5 的差别只在 (2)*：$\mathsf a_0^2=e_0\simeq C(n,m,b)y(T)/T$，支集面积 $\le1$，故 $\mathfrak e\le Ce_0$，命题 1(c) 右端 $\le o(1)+Ct^{2w}y(T)/T+C(T^{q-1}y(T))^2\to0$。其余逐字不变（好环的定义只用到初始扩张 $<0$）。∎

**定理 3.** 设 $V$ 为 $(b,\varepsilon_0)$ 图卡，$u_t=(f-W_t)^+$ 为剩余时间，$y_\rho(t)=\int_{|x|<\rho}u_t\,dx$。存在 $\mathscr D_*$ 的剩余集 $\mathscr G$，使 $D\in\mathscr G$ 时，对任何 $C^0\cap W^{1,2}_{loc}$ 延拓、任何可见边界点 $p$、任何 $N$，存在以 $p$ 为原点的图卡与 $\rho>0$，使
$$y_\rho(2T)\le T^{-N}\quad\text{对一切充分大的好环半径 }T .$$
特别地 $u_{2T}(p)\le CT^{-N/4}$。（$D\in\mathscr G_\infty$ 有无穷多个好环半径；$D\in\mathscr D^\infty$ 时一切大 $T$ 都是。）

*证明.*
**(1) 可用的脉冲.** 设 $t\in[T,2T]$，$\Theta\subset S_t$ 可测，其生成元在割点前、在图卡 $\{|x|\le1.4b\}$ 内上升高度 $\ge h:=C_2\varepsilon_0b$ 到终点 $s^*_\theta$，这一段仿射长 $\Delta s_\theta$，$\mathcal A^*=\mathcal A(\theta,s^*)\le1$。记 $\mathbf a=\int_\Theta\mathcal A^*d\theta$，$\mathbf v=\int_\Theta\mathcal A^*\Delta s_\theta d\theta$。取 $\mathsf a_0^2\approx E\mathcal A^*\mathbf 1_\Theta$，$E=\epsilon_TT^{-q}\mathbf a^{-1/2}$，$\epsilon_T\to0$ 任意慢。则 $\mathfrak e\le CE\mathbf a^{1/2}=C\epsilon_TT^{-q}$，$T^{2w}\int\mathsf a_0^2\le T^{2w}E\mathbf a\to0$（$\mathbf a\le C_{b}$，因 $\mathbf ah\le C\int\!\!\int\mathcal A\omega\,ds\,d\theta\le Cb^3$），故由命题 1，$D_s$ 与 $D$ 任意近。由 P3、引理 C(1)（终端高度差在 $V''$ 中 $\ge h-2C\varepsilon_0b\ge h/2$）、引理 C′ 与 Cauchy–Schwarz（$\mathbf a^2\le\mathbf v\int\mathcal A^*/\Delta s$），层在任何容许图卡 $V''$ 中的 $H^1$ 能量
$$\ge c\int_\Theta E\mathcal A^*\frac{(h/2)^2}{\Delta s_\theta}d\theta\ \ge\ c\,h^2\epsilon_TT^{-q}\,\mathbf a^{3/2}/\mathbf v .\tag{6.1}$$
（$\mathsf a_0$ 光滑化、$\Theta$ 换成紧子集、用引理 C′ 去掉小测度集，都与 D §6.5(1)(3) 相同；这些步骤对固定 $T$ 进行，然后 $s\to0$，不需要 $\Theta$ 的面积有一致下界。）
故：**若沿某列好环半径有 $\mathbf v=o(T^{-q}\mathbf a^{3/2})$，则 (6.1) 可趋于无穷，$D$ 的任意小邻域中有非空开集与图卡类 $E_i$ 不交。**
**(2) $\mathbf a$ 的下界.** 取 $\Theta=\Theta_{t,\rho}$ 为割点前击中 $\Phi=\{|x|<\rho,\,u_t>0\}$ 上前沿的生成元，$s^*$ 为首次击中。由 $dx\simeq\mathcal A\omega\,ds\,d\theta$ 与 $\mathcal A$ 不增，$|\Phi|\le C\rho\,\mathbf a$。设 $U=\max_{|x|\le\rho}u_t$ 在 $x_1$ 达到。$u_t,W_t,f$ 都 Lipschitz，故在 $B(x_1,cU)\cap\{|x|<\rho\}$（体积 $\ge cU^3$）上 $u_t\ge U/2$，前沿高度变化 $\le CU$，每条生成元在其上 $\int\omega ds\le CU$，故 $cU^3\le CU\mathbf a$。于是
$$\mathbf a\ge cU^2,\qquad y_\rho(t)\le U|\Phi|\le C\rho\,U\,\mathbf a\le C\rho\,\mathbf a^{3/2}.\tag{6.2}$$
**(3) 扫过的体积.** 令 $\rho_0=b$，$\rho_m=\rho_{m-1}-1.2h$，$m\le\mathsf M=c/\varepsilon_0$，$\rho_{\mathsf M}\ge b/100$。击中 $\{|x|<\rho_m\}$ 的生成元向过去下降 $h$ 时留在 $\{|x|<\rho_{m-1}\}$ 且在前沿上。由 D (3.4) 与 $\mathcal A\ge\mathcal A^*$，$\int_t^{t'}\mathbf v^{(m)}_\tau d\tau\le C\,y_{\rho_{m-1}}(t)$。
**(4) 迭代.** 设 $D$ 不满足 (1) 末的条件：存在 $c_D>0$，对所考虑的一切大的好环 $T$、一切 $t\in[T,2T]$、$m\le\mathsf M$，$\mathbf v^{(m)}_t\ge c_DT^{-q}(\mathbf a^{(m)}_t)^{3/2}\ge c\,T^{-q}y_{\rho_m}(t)$。在 $[t_{m-1},t_m]$，$t_m=T(1+m/\mathsf M)$ 上积分，由 $y$ 的单调性
$$y_{\rho_m}(t_m)\le C\,\mathsf M\,T^{-(1-q)}\,y_{\rho_{m-1}}(t_{m-1}),\qquad\text{故}\quad y_{\rho_{\mathsf M}}(2T)\le(C\mathsf MT^{-(1-q)})^{\mathsf M}.$$
延拓度量连续，$\varepsilon_0$ 可取任意小（图卡随之缩小），$\mathsf M$ 可任意大，取 $\mathsf M(1-q)>N$。
**(5) 范畴.** 图卡类以 $(\varepsilon_0=1/j_1,b=1/j_2,n,\mathcal N_i)$ 编号，可数。令 $E_i^{slow,N}$ 为 $D\in E_i$ 且有一个该类图卡，原点可见，并沿无穷多个好环半径 $y_{b/100}(2T)>T^{-N}$（$c\,j_1(1-q)>N$）者。由 (4) 对这列 $T$ 的逆否，对每个 $c$ 都有其中任意大的 $T$ 及某 $t,m$ 使 $\mathbf v\le cT^{-q}\mathbf a^{3/2}$，即 (1) 末的条件成立。与 D §6.5 同样，$E_i^{slow,N}\cap\mathscr G_\infty$ 无处稠密。对 $i,N$ 取可数并的余集。最后 $y_\rho\ge cu_{2T}(p)^4$。∎

**推论（极端型可见点）.** 若可见点 $p$ 处剩余时间沿好环半径 $\ge cT^{-\kappa}$，$\kappa$ 任意固定，则这种延拓在 $\mathscr D_*$ 中泛型地不出现，**哪怕可见集只含一条零生成元**。极端视界内部 $\kappa=1$。

**定理 3′（累加许多时刻的脉冲；正则关闭的可见点）.** 固定 $N,\pi\in\mathbb N$。称可见点 $p$ 为 **$(N,\pi)$-正则关闭**，若对一切足够小的图卡尺度 $b$（$p$ 为原点）存在 $t_0$，使
$$y_{b/100}(t+t^{-\pi})\ \ge\ t^{-N}\,y_b(t)\quad(t\ge t_0),\qquad\text{且}\quad y_b(t)\le t^{-N_1}\ (t\ge t_0),\tag{6.3}$$
$N_1=N_1(N,\pi,q)$ 为下面选定的大数。则存在 $\mathscr D_*$ 的剩余集，其中初值的任何 $C^0\cap W^{1,2}_{loc}$ 延拓都没有正则关闭的可见点（任何 $N,\pi$）。
(6.3) 第一式允许指数关闭 $y\sim e^{-\kappa t}$（次极端型）与 $y\sim e^{-t^{m}}$，任何 $m$；第二式只是说关闭快于幂次（慢的情形由定理 3 处理）。可见集可以是零测的。

*证明.*
**(1) 每步的增益.** 取 $\varepsilon_0$ 小使 $\mathsf M=c/\varepsilon_0>4N/(1-q)$，$\rho_m$ 如定理 3 (3)，$h=C_2\varepsilon_0b$。设 $T\ge t_0$ 大，$t\in[T,2T]$，$\tau=(4T)^{-\pi}/\mathsf M$。由 (6.3)，存在 $m\le\mathsf M$ 使 $y_{\rho_m}(t+m\tau)\ge T^{-(1-q)/4}c\,y_{\rho_{m-1}}(t+(m-1)\tau)$。在这个长 $\tau$ 的窗口的后半段有时刻 $t_*$ 使 $\mathbf v^{(m)}_{t_*}\le C\tau^{-1}y_{\rho_{m-1}}$。令 $\kappa_T=cT^{-(1-q)/4}$，则 $y_{\rho_m}(t_*)\ge\kappa_Ty_{\rho_{m-1}}$。对 $S_{t_*}$ 上相应的 $\Theta$，若 $\mathbf a\le T^{-N_2}$ 则不变；否则取 $\Theta'\subset\Theta$，$\mathbf a'=T^{-N_2}$，$\int_{\Theta'}\mathcal A^*/\Delta s\ge(\mathbf a'/\mathbf a)\,\mathbf a^2/\mathbf v$。取 $E=\epsilon T^{-q}(\mathbf a\wedge\mathbf a')^{-1/2}$。第一种情形由 (6.2) $\mathbf a^{3/2}\ge cy_{\rho_m}$；第二种由 $y_{\rho_m}\le CU\mathbf a$ 与 $U\le Cy^{1/4}\le T^{-N_1/4}\le\mathbf a'^{1/2}$（取 $N_1\ge2N_2$）。两种情形层在任何容许图卡中的能量都
$$\ge\ \mathbf g:=c\,h^2\,\epsilon\,T^{-q}\,\kappa_T\,\tau .\tag{6.4}$$
**(2) 逐个加脉冲.** 设 $E'$（具有给定指标 $i,N,\pi,t_0,b$ 且满足 (6.3) 的初值）在某非空开集 $\mathcal O$ 中稠密。取 $D_1\in E'\cap\mathcal O\cap\mathscr G_\infty$，$T\ge t_0$ 为其大的好环半径（环取为 $[T/2,16T]$，不影响 §2），$\epsilon=T^{-(1-q)/4}$。归纳：$D_k\in E'\cap\mathcal O$，它在 $\{t_{(k-1)}+\tau/4\le|x|\le16T\}$ 上仍满足好环界（差普适倍数）。对 $D_k$ 的图卡用 (1)，从 $t=t_{(k-1)}+\tau/4$ 起，得时刻 $t_{(k)}$，$\tau/4\le t_{(k)}-t_{(k-1)}\le2\mathsf M\tau$，加脉冲得 $D_{k,s}$，$s=s_k$ 极小。由稠密性取 $D_{k+1}\in E'$ 充分接近 $D_{k,s_k}$。
 - *前面各层保留*：$F_{t_{(j)}}$ 在割点前的紧片与 $J^+(A_{t})$（$t>t_{(j)}$）不交（从 $A_{t_{(j)}}$ 的内点出发不能零地到达 $\partial J^+(A_{t_{(j)}})$），故 $s_j$ 小时第 $j$ 层与后面各次改动的影响域不交；层能量下界是开条件。所以对 $D_{k+1}$ 附近任何 $D''\in E_i$ 的图卡，$k$ 个互不相交的层各贡献 $\ge\mathbf g$。
 - *外部*：第 $k$ 步的 2° 改为把 $D_k$ 在 $[8T,16T]$ 内粘到 $D_{k-1,s_{k-1}}$（$k=1$ 时粘到平坦数据）；两者在该环上可取得任意接近，故这一步的误差任意小。
 - *好环界*：第 $j$ 次修正在距脉冲 $d$ 处满足 $|\partial^\alpha u_j|\le C_\alpha\epsilon T^{-q}\mathbf a_j^{1/2}d^{-1-|\alpha|}$（核在源外光滑），$d\ge\tau/4$，$\mathbf a_j\le T^{-N_2}$，步数 $\le CT/\tau$。$N_2=N_2(\pi)$ 大时总和 $\le T^{-q'-m_0-1}$，初始扩张仍 $<0$。
 - *总扰动*：同样的求和给 $\|D_{k,s}-D_1\|_*\le C\epsilon+o_T(1)$，与 $k$ 无关（每点至多一个脉冲给出 $C\epsilon$，其余为小尾；$L^2$ 部分 $\sum_jT^{2w}E_j\mathbf a_j\le T^{2w-q+1+\pi}CT^{-N_2/2}$）。故始终在 $\mathcal O$ 内。
**(3) 求和.** $t_{(k)}$ 从 $T$ 到 $2T$ 至少走 $cT/(\mathsf M\tau)$ 步，总能量
$$\ge\ c\,\frac{T}{\mathsf M\tau}\,\mathbf g\ \ge\ c(b,\varepsilon_0)\,\epsilon\,\kappa_T\,T^{1-q}\ =\ c\,T^{(1-q)/2}\ \to\infty,$$
而 $E_i$ 的图卡要求能量 $\le n$。$T$ 大时矛盾。故 $E'$ 无处稠密；指标可数。∎

**现在 (R1) 还剩什么.** 泛型 $D\in\mathscr D_*$ 若仍有可见边界点 $p$，则可见集零测，且对每个 $N,\pi$，(6.3) 在小图卡中失效。由定理 3（沿好环半径）关闭快于一切多项式；（定理 3 只沿好环半径给出这一点，而 (6.3) 第二式要求一切大 $t$，这个小差别也留在缺口里；）失效的方式是：存在任意大的 $t$，把盒缩小 100 倍并等待 $t^{-\pi}$ 的时间，可见体积减少的倍数超过任何固定幂 $t^N$。即可见管在图卡的固定高度尺度内超多项式地收窄，或在时间上作超多项式的突跳。

**为什么这个方法到此为止.** 孤立可见点附近，可用的生成元束截面可能只有 $r^2\approx U^2$。脉冲要在图卡中产生固定能量，束内能量须 $e\gtrsim n\Delta s/b^2$；而约束方程的可解性（$\mathfrak e\simeq e/r$ 小）要求 $e\ll r$，这是环箍条件：$e\gtrsim r$ 时脉冲在 $\Sigma$ 附近就可能形成俘获面，不再是小扰动。当 $U$ 关闭快于多项式、截面仅为 $U^2$ 时 $\Delta s\sim U/(\text{关闭率的倒数})$，两者只差 $T$ 的幂，方向不利。定理 3′ 用时间上的累加补回了这个 $T$ 的幂，但累加要求相邻两盒的可见体积可比到幂次，这正是 (6.3)。（若 $V$ 上曲率有界，菱形 $J^+(z)\cap I^-(p)$ 自动有抛物宽度，$\mathbf a\gtrsim Ub$，不会剩下；$C^0\cap W^{1,2}$ 度量没有这种保证。这句是量级判断。）

## 7. 初值空间的检查
**良定性.** $\mathscr D_*$ 的元素是光滑约束解，MGHD 由 Choquet-Bruhat–Geroch 存在唯一，不需要无穷远条件。拓扑细于 $C^\infty_{loc}$；对 $M_D$ 的紧集 $Q$，$J^-(Q)\cap J^+(\Sigma)$ 紧，故 Cauchy 稳定性成立，本文只用到这一点。Baire 适用。没有核实的是外区的整体性质：$\mathscr D_*$ 中泛型元素在远处的曲率不受控，我不知道其零无穷远是否完备，也不排除远处有许多局部坍缩。
**无穷远处控制了什么.** $h-\delta=o(r^{-q})$，$q<1$ 可任意接近 1；$\partial h,K$ 的加权 $L^2$，$w<q-\frac12$。不控制的是二阶以上导数（以及一阶导数的逐点大小）。
**常见初值都在里面.** Kerr（任意 $a,M$）、紧支扰动、$O_\infty(r^{-1})\times O_\infty(r^{-2})$ 的数据都在 $\mathscr D^\infty$ 中，且 $\mathscr D^\infty$ 稠密。

**命题 4.** $\{D\in\mathscr D_*:\ \sup|x|\,|h-\delta|<\infty\}$ 在 $\mathscr D_*$ 中贫乏；特别地 $\mathscr D^\infty$ 贫乏。
*证明.* $F_n=\{|h-\delta|\le n|x|^{-1},|x|\ge n\}$ 闭。任一非空开集含某 $D\in\mathscr D^\infty$，$|h-\delta|\le C_D|x|^{-1}$。取 $\psi$ 为支于 $\{1<|x|<2\}$ 的非零光滑 TT 张量，$h^{(1)}=h+AR^{-1}\psi(x/R)$，$K^{(1)}=K$。扰动的 $\|\cdot\|_*$ 为 $O(AR^{q-1}+AR^{w-1/2})\to0$。$\psi$ 为 TT，残差只有双线性项，尺度不变大小 $O((A^2+AC_D)R^{-2})$；§4 的 1°、5°（逐点版本）给出支于 $|x|\ge R$ 的修正 $|h_2|\le C(A,C_D)R^{-2}\cdot R/|x|$。取 $A\max|\psi|>2(n+C_D)+1$，$R$ 大，新数据在该开集中而不属于 $F_n$。故 $F_n$ 无内点。∎

**含义.** (i) $\mathscr D_*$ 中的剩余集（对 D 的 $\mathscr D$ 同样）可以完全避开经典渐近平坦初值，故定理 N'、3 **不能**读成"泛型的经典渐近平坦初值不可延拓"。(ii) 仍有的实际内容是稠密性与稳健性：

**推论 5.** 对每个图卡类 $E_i^+$、每个经典初值 $D_0\in\mathscr D^\infty$ 与 $\epsilon>0$，存在 $D'\in\mathscr D^\infty$，$\|D'-D_0\|_*<\epsilon$，在任意指定紧集上 $C^\infty$ 地 $\epsilon$-近，以及 $D'$ 的 $\mathscr D_*$-邻域 $\mathcal O'$，使 $\mathcal O'\cap\mathscr G_\infty\cap E_i^+=\emptyset$；因 $\mathscr D^\infty\subset\mathscr G_\infty$，$\mathcal O'$ 中没有经典初值属于 $E_i^+$。
即：对经典初值，"具有给定大小的 $C^0\cap W^{1,2}$ 图卡且可见集正测度"这一性质可被任意小的经典扰动破坏，且破坏是开的。但"对所有 $i$ 同时破坏"需要无穷多个频率递增的脉冲，叠加后不再是经典初值。这是本方法对常用光滑加权拓扑无效的确切原因，与 D §7.2 引用的 Dafermos–Luk 的批评一致。
(iii) 局部没有选择余地（L §15），所以弱化只发生在无穷远处。

## 8. 极端 Kerr 端
**覆盖.** 定理 N'、3 对端不作任何假设，故含极端 Kerr 端、双端、多端与单端。以极端 Kerr 数据 $D_K$ 本身为例：$D_K$ 有光滑延拓，所以 $D_K$ 属于例外集；定理说它在 $\mathscr D_*$ 中有任意小的扰动破坏任一给定大小的图卡。
**与极端 RN 结果的相容性.** 球对称（或固定阶可微、衰减良好的扰动下）极端 RN 内部 Cauchy 视界可作 $C^0\cap W^{1,2}$ 延拓（Gajic；Gajic–Luk 1709.09137）。没有矛盾，理由有三：
 1. 极端端的放大是多项式的：来自 $r\sim T$ 的生成元 $\Delta s\sim T^{-2}$，能量放大 $\sim T^2$。本证明在 $r\sim T$ 处放能量密度 $e_0\sim y(T)/T\sim T^{-2}$、厚度 $s$ 的脉冲，而 $s$ 在 $T$ 之后选，没有下界。它在 $\|\cdot\|_*$ 中小；但 $\partial^kh\sim s^{1/2-k}T^{-1}$，在任何控制二阶以上导数的加权范数中不小。Gajic、Gajic–Luk 的数据类控制这些导数。所以泛型性是由"无穷远处可任意高频"实现的，不是由极端端自身的不稳定性实现的。
 2. 换成常用的光滑加权拓扑后，本方法在极端端失效，而且结论本身在"保持极端"的初值子类里可能为假；只能寄希望于泛型初值不终于极端 Kerr（未证，属终态问题）。次极端端有指数放大，胜过以 $T$ 的幂为频率的代价，这是 L §4、§21 能用强拓扑的原因。
 3. RN 是电真空，不是本题的真空类；只能作类比。对应的真空对象是极端 Kerr，其非线性内部稳定性我没有核实到公开定理。

## 9. 首个实质缺口
就 (R1) 而言：可见集零测、且 (6.3) 对一切 $N,\pi$ 失效的可见点，即可见管在固定高度尺度内超多项式地收窄（§6）。要去掉它，需要在能量 $e\gtrsim r$ 的强场区做脉冲，或证明真空 $C^0\cap W^{1,2}$ 图卡中可见管自动有抛物宽度。
就原猜想而言：这个缺口不是主要障碍。D §6.5 末的化约只用"几乎处处"，定理 N' 已足够；主要障碍仍是局部边界 (LOC)，以及本方法只在弱于常用的拓扑中有效（命题 4）。

## 10. 未核实项
- 命题 1 的 3° 是自足的（只用核的大小与 $L^2$ 有界性），但由我一人推导，最该复查的是 (δ) 与远处求和、6° 的"无对数"。
- 命题 2 的 5° 中 $\omega$ 与 $\nabla\underline\eta$ 的界取自 2009.08968 Theorem 3.3 的 (3.10)–(3.17)，pdf 转文本后符号有缺损，按文意读出。
- 定理 3′ 写成较紧凑的形式；最该复查的是 (2) 中好环界与总扰动的求和，以及 (6.3) 的类指标在逐步替换 $D_k$ 时确实一致。
- 定理 3、3′ 依赖 D 的 P3、引理 C(1)、C′ 与 (3.1)–(3.4)；我逐步读过，未见错误，但没有第三人复审定理 3。
- 极端 Kerr 的 $\Delta s\sim T^{-2}$ 按 $u\sim1/T$ 的量级估计，未在度量上逐项计算。
- 没有做数值或符号计算；没有做系统的优先权检索。

## 11. 试过并放弃的路线
1. *用坐标函数的 Hessian 直接测剪切*（$\nabla^2x(e_A,e_B)$ 对 $v$ 振荡积分）：需要零旋转参数的切向导数，不如 D 的曲率检验张量直接。
2. *用下半连续泛函的连续点*（取 $H^1$ 能量最小的图卡，使所需能量增量可任意小）：能去掉"固定能量 $n$"，但增量仍须与 $T$ 无关，管状支集的环箍障碍不变。
3. *把定理 B 的无穷层迭代搬到扰动后的图卡*：第 $j$ 层高度 $\delta_j\to0$，而图卡转换只有 $C\varepsilon_0b$ 的 $C^0$ 控制，更小尺度上转换的 boost 每层可增长 $C\varepsilon_0|\Lambda|^3$，不能一致控制；因此只能做 $c/\varepsilon_0$ 层，得到"快于一切多项式"而不是完全排除。若延拓度量有 Dini 连续模，引理 C(2) 控制所有尺度，这个障碍消失，但环箍障碍仍在。
4. *同时（而非逐个）放许多时刻的脉冲*：较早的脉冲改变其后整个 $J^+(A_{t_1})$ 的几何，后面的可见管随之改变。改成逐个选取，每步换用新初值自己的图卡，并把关闭率的一致界写进可数的类指标，就得到定理 3′。
5. *不用好环，直接处理初始扩张为正的方向*：$\mathcal A$ 不再单调，早段截面可任意小，坏点集无法排除。好环的泛型性（D §6.5）恰好绕开。
