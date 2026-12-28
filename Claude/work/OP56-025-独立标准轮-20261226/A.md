# 研究席 A：任意 $C^0\cap W^{1,p}_{loc}$ 延拓（$p>1$）不能越过弱零奇性 Cauchy 视界

## 时间记录
- 准备始 2026-12-26 23:03:08
- 主攻始 23:09:18
- 主攻止 2026-12-27 00:09:20（主攻 60.0 分钟，含边做边写稿的时间，两者没有分开计）
- 异常：上下文自动压缩四次；时钟未停，未扣除，也没有空等

## 一句话结论
原猜想（Dafermos–Luk Conj. 3，一般大初值，含单端坍缩）**未解决**。本稿自己证出的是局部环节：任意 $C^0\cap W^{1,p}_{loc}$ 延拓（不设对称性、不设场方程、不设与参考延拓等价）不能越过 (a) Luk–Sbierski 与 Gurriaran 时空的 Cauchy 视界（$p>1$，定理 B、B′），(b) Luk 2018 的真空弱零奇性（$f_i^{-2}\notin L^p$，含 $p=2$ 即其 Remark 6，定理 E）。

**优先权（23:41 后才检索到，证明完成在先、彼此独立）：(b) 与 (a) 的 Luk–Sbierski 部分都已有人先公布**，见 §8.1。Li（Zenodo 25110872，2026-12-12）已否定回答 Remark 6；Iarochkin 等（Zenodo 25620798，2026-12-25）已给出 (a) 的 $p>1$；OpenAI（2026-09-23 预印本）已宣称 Kerr 附近双端泛型初值的 $C^0\cap W^{1,2}_{loc}$ 不可延拓。这三份均未经同行评审。命题 C 也被 25620798 的 Theorem 3.1（在其假设下）与同轮 C 席引理 2 覆盖。所以 A、B、C、E 应视为独立重证，不是新结果。可能还有增量、但未做充分查新的是：B′（Gurriaran 时空，一切 $p>1$）、A″（$L\log^ML$ 判据用于 Luk 2018 类与 Gurriaran 时空）、命题 F（把 OpenAI 的 $p=2$ 降到一切 $p>1$，条件性）、命题 H（视界特征数据泛型的 $L\log^ML$ 端点，$M$ 充分大，条件性，依赖同轮 B 席的脉冲论证）。

---

## 1. 定义与约定

**三个门槛。** $C^2$ 延拓 $\Rightarrow$ $C^0\cap W^{1,2}_{loc}$ 延拓（即度量连续、非退化、$\tilde\Gamma\in L^2_{loc}$）$\Rightarrow$ $C^0$ 延拓。所以"$C^0\cap W^{1,2}_{loc}$ 不可延拓"强于"$C^2$ 不可延拓"，弱于"$C^0$ 不可延拓"。DL 证明了 Kerr 型 Cauchy 视界处最后一种为假；此处处理中间门槛，且对一切 $W^{1,p}_{loc}$, $p>1$。因 $W^{1,p}_{loc}\subset W^{1,p'}_{loc}$ ($p'<p$)，$p$ 越小结论越强。$p=1$ 时结论为假（DL 的延拓本身即 $C^0\cap W^{1,1}_{loc}$），所以 $p>1$ 在 $L^p$ 标度内是最优范围。

**延拓。** $(M,g)$ 光滑、时间定向、整体双曲，$\iota:M\to\tilde M$ 光滑等距嵌入，$\tilde g\in C^0\cap W^{1,p}_{loc}$ 非退化 Lorentz，$\partial\iota(M)\neq\emptyset$。$\tilde\Gamma$ 指图卡中的 Christoffel 符号。$\iota(M)$ 开且 $\tilde g|_{\iota(M)}$ 光滑，下面全部求导都在 $\iota(M)$ 内进行，是经典的；$W^{1,p}$ 只用来说 $\tilde\Gamma\in L^p$。未来边界 $\partial^+\iota(M)$：光滑类时曲线 $\tilde\gamma:[-1,0]\to\tilde M$，$\tilde\gamma([-1,0))\subset\iota(M)$ 未来定向，$\tilde\gamma(0)\notin\iota(M)$ 的端点全体。

**原猜想的数据空间、拓扑与"泛型"（本稿采用的读法）。** 数据空间：$\Sigma$ 上光滑、完备、渐近平坦的真空初值 $(h,K)$，$\Sigma$ 单端（如 $\mathbb R^3$）或双端。拓扑：由可数个加权 $C^k$ 半范 $\sup\langle x\rangle^{a+|\alpha|}|\partial^\alpha(h-\delta)|$、$\sup\langle x\rangle^{a+1+|\alpha|}|\partial^\alpha K|$（$a\in(\frac12,1]$ 固定，$\alpha$ 任意）与局部一致正定性给出，约束解集是完全可度量空间（故为 Baire 空间）。"泛型"指含有剩余集。不取"开稠密"：在只控制紧集的 $C^\infty_{loc}$ 或弱 Sobolev 拓扑中，已有预印本称可光滑延拓的数据在无 KID 数据附近稠密（§8.1，Zenodo 25630230），那里开性表述为假。本稿对这个空间中的原猜想**没有**证明任何泛型结论；命题 F、H 的数据空间各自另行说明。

**边界图卡**（Sbierski，见 2409.18838 Prop. 1.3）：对 $\tilde p\in\partial^+\iota(M)$ 和任意 $\delta>0$ 有图卡 $x=(x_0,\vec x)$，$\tilde p=0$，$|\tilde g-\eta|<\delta$，且有 Lipschitz 函数 $f$，图卡内 $\{x_0<f(\vec x)\}\subset\iota(M)$，$\{x_0=f(\vec x)\}\subset\partial^+\iota(M)$，图像无时（achronal）。$\delta$ 小则 $\mathrm{Lip}f\le 2$。记竖线 $c_{\vec x}(s)=\iota^{-1}(s,\vec x)$, $s<f(\vec x)$；它是 $M$ 中未来定向、未来不可延的类时曲线。

**弱零区 $N$。** $N\subset M$ 开，坐标 $(u,V,\theta)\in(u_-,u_+)\times(-V_0,0)\times S^2$，
$$g=-2\Omega^2(du\,dV+dV\,du)+\gamma_{AB}(d\theta^A-b^AdV)(d\theta^B-b^BdV),$$
$e_3=\partial_u$，$e_4=\Omega^{-2}(\partial_V+b^A\partial_A)$，$g(e_3,e_4)=-2$，$L:=\Omega^2e_4$。于是 $e_4=-2\nabla u$ 为仿射测地。以 $E_A$ 记球面切向单位正交标架，联络为（系数的符号不影响论证）
$$\nabla_4e_4=0,\quad \nabla_4e_3=2\underline\eta^AE_A,\quad \nabla_3e_3=-2\underline\omega e_3,\quad \nabla_3e_4=2\eta^AE_A+2\underline\omega e_4,$$
$$\nabla_Ae_4=\chi_A{}^BE_B-\zeta_Ae_4,\quad \nabla_Ae_3=\underline\chi_A{}^BE_B+\zeta_Ae_3,\quad \nabla_AE_B=\nabla\!\!\!\!/_AE_B+\tfrac12\chi_{AB}e_3+\tfrac12\underline\chi_{AB}e_4 .$$

假设（常数在 $u$ 的紧区间上一致）：
- **(N1)** $\Omega,b,\gamma$ 连续且非退化地延拓到 $V=0$。
- **(N2)** $|\underline\chi|+|\eta|+|\underline\eta|+|\zeta|+|\underline\omega|\le C$，$\int_{-V_0}^0\sup_{u,\theta}|\chi|\,dV\le C$。
- **(N3)** 对每个 $\kappa>0$：$|\chi|+|\nabla\!\!\!\!/\chi|\le C_\kappa|V|^{-1-\kappa}$；且 $\int\sup(|\beta|+|\nabla\!\!\!\!/\chi|)dV\le C$（$\beta$ 为 $R(e_4,\cdot,E_1,E_2)$ 型分量）。
- **(N4)** $N$ 在 $M$ 中因果凸；从 $N$ 出发的未来定向因果曲线在 $M$ 中只能经 $u=u_+$ 离开 $N$。于是停留在 $\{u\le u'\}$, $u'<u_+$ 的未来不可延类时曲线必有 $V\to0$，且 $(u,\theta)$ 收敛（2409.18838 §2.3）。

**越过。** 称延拓 $\iota$ *越过 $\mathcal{CH}_N:=\{V=0\}$*，若存在 $\tilde p\in\partial^+\iota(M)$ 与定义中的 $\tilde\gamma\to\tilde p$，使 $\iota^{-1}\tilde\gamma$ 末段在 $N$ 中且 $V\to0$，$\lim u<u_+$。

**随动坐标。** 取 $V=-V_1$ 处的角坐标，沿 $L$ 平移得 $\vartheta$，则 $L=\partial_V|_{u,\vartheta}$。取 $V=-V_1$ 处局部光滑正交标架并解
$$\nabla_4E_A=\underline\eta_Ae_4\qquad(\text{即 }\nabla\!\!\!\!/_4E_A=0).$$
记 $\partial_B=\partial_{\vartheta^B}=\varepsilon_B{}^AE_A$（$\partial_{\vartheta^B}$ 切于 $S_{u,V}$，因 $L(u)=0$, $L(V)=1$）。由 $[L,\partial_B]=0$ 得 $L\varepsilon_B{}^A=\Omega^2\varepsilon_B{}^C\chi_C{}^A$，由 (N2) $\varepsilon,\varepsilon^{-1}$ 一致有界。记 $a_B=g(\nabla_{\partial_B}E_1,E_2)$，则
$$La_B=\Omega^2\big(R(e_4,\partial_B,E_1,E_2)+\underline\eta_1\chi_{B2}-\underline\eta_2\chi_{B1}\big),$$
由 (N3) $a_B$ 有界；同理 $\partial_\vartheta\varepsilon$ 有界（$\partial_\vartheta\log\Omega^2=\eta+\underline\eta$ 有界）。体积 $dvol=2\Omega^2\sqrt\gamma\,du\,dV\,d\vartheta$ 与 $du\,dV\,d\vartheta$ 一致可比。

---

## 2. 主要结果

**定理 A（剪切的反向正则性）。** 设 $N\subset M$ 满足 (N1)–(N4)，$p>1$，$\iota$ 是越过 $\mathcal{CH}_N$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓。则存在正测度的生成元集合 $A\subset\{(u,\vartheta)\}$、$V_1>0$ 与 $\kappa>0$ 使
$$\int_A\int_{-V_1}^0|V|^{1-\kappa}|\chi|^2\,dV\,du\,d\vartheta<\infty .\tag{2.1}$$
若再设 $g$ 真空且 $m(V):=\sup(|V|^2|\alpha|+|V|^3|\nabla\!\!\!\!/_4\alpha|)\in L^2(dV/|V|)$，$\sup|V|^2|\alpha|<\infty$，则对一切 $q\ge0$
$$\int_A\int_{-V_1}^0|V|^3\big(\log\tfrac1{|V|}\big)^q|\alpha|^2\,dV\,du\,d\vartheta<\infty .\tag{2.2}$$

（令 $v\sim\log(1/|V|)$，(2.1) 说 $\chi_v\sim|V|\chi$ 在 $A$ 上按 $L^2$ 指数衰减，而 Price 型尾项只有多项式衰减。）

**定理 A′（最优指数版）。** 设 (N1),(N2),(N4) 及 (N3) 的可积性部分，且 $|\chi|+|\nabla\!\!\!\!/\chi|\le H(V)$，$1\le H(V)\le C/|V|$。设 $1\le p<\infty$，$\iota$ 是越过 $\mathcal{CH}_N$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓。则存在正测度 $A\subset\{(u,\vartheta)\}$ 与 $V_1>0$ 使
$$\int_{-V_1}^0\Big(\frac{\|\chi(V)\|^2_{L^2(A)}}{H(V)}\Big)^p\,dV<\infty .\tag{2.3}$$
特别地，若对每个正测度 $A$ 有 $\|\chi(V)\|_{L^2(A)}^2\ge c_AH(V)^2$（$V$ 近 0，$c_A>0$），则 $H\in L^p$。（$H(V)$ 可直接取 $\max(1,\sup_{K}(|\chi|+|\nabla\!\!\!\!/\chi|)(V))$，只要它 $\le C/|V|$。结论不是逐生成元的 $\int|\chi|^pdV<\infty$；逐生成元版本见 Li 的稿件。）

**定理 A″（$p=1$ 端点的对数版）。** 假设同定理 A′，$M>0$，但把 $\tilde\Gamma\in L^p_{loc}$ 换成 $\tilde\Gamma\in L(\log^+L)^M_{loc}$，即 $\int_K|\tilde\Gamma|(\log^+|\tilde\Gamma|)^M<\infty$ 对图卡中每个紧集 $K$ 成立。则存在正测度 $A$ 与 $V_1$ 使
$$\int_{-V_1}^0\Big(\log\frac1{|V|}\Big)^M\frac{\|\chi(V)\|^2_{L^2(A)}}{H(V)}\,dV<\infty .\tag{2.4}$$
- 在定理 E 的假设下，若对 $i=1,2$ 有 $\int f_i^{-2}(\log\frac1{x_*-x})^M=\infty$，则没有 $\tilde g\in C^0$、$\tilde\Gamma\in L(\log^+L)^M_{loc}$、$\partial^+\neq\emptyset$ 的延拓。反之若某侧积分有限，参考延拓在该侧前沿处的联络属于此类。所以判据在前沿上是精确的。
- 在定理 B′ 的假设下，$M\ge5+12/N$ 时没有这样的延拓越过视界，$N\geq3$ 为原文 Prop. 6.2.19 中 $\chi$ 所允许的角导数阶数（原文假设的正则性越高，$N$ 越大）。
证明见 5.4″。

**定理 B（Luk–Sbierski 时空）。** 设 $(M,g)$ 如 2604.04877 Theorem 1.2，满足其 §4.1 的全部假设 (4.1)–(4.6)（含 $s=+2$ Teukolsky 场的下界 (4.3)）。则对任何 $p>1$，$(M,g)$ 没有越过 $\mathcal{CH}^+\cap\{u<u_f\}$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓。特别地 $p=2$：没有连续、Christoffel 符号局部平方可积的延拓越过它。

**命题 C（$C^0$ 刚性，独立于 $W^{1,p}$）。** 设 $N$ 满足 (N1),(N2),(N4)，$\iota$ 为 $C^0$ 延拓，越过 $\mathcal{CH}_N$ 于 $\tilde p$。则 $\tilde p$ 的某边界图卡中，对一切充分小的 $\vec x$，$c_{\vec x}$ 都止于 $\mathcal{CH}_N$，且 $\limsup_{\vec x\to0}\lim_su(c_{\vec x}(s))\le\lim_s u(c_0(s))$。即被越过的边界点集在 $\partial^+\iota(M)$ 中开。

**定理 B′。** 2603.17911 Theorem 4.5.1 的时空在 $(Q_{\pm1},Q_{\pm2})\neq0$ 时也有同样结论，见 §6.5。

**定理 E（Luk 的真空弱零奇性）。** 设 $(M,g)$, $0<u<u_*$, $0<\underline u<\underline u_*$ 是 1311.4970 Theorem 2 给出的真空解（其 $f_1,f_2,\epsilon$ 假设全部成立），并且存在 $S^2$ 上 a.e. 为正的可测函数 $c_1,c_2$ 使
$$|\chi(0,\underline u,\theta)|\ge c_1(\theta)f_1(\underline u)^{-2},\qquad|\underline\chi(u,0,\theta)|\ge c_2(\theta)f_2(u)^{-2}.$$
设 $1<p<\infty$（$p=1$ 时前提为空，因该文假设 $f_i^{-2}\in L^1$），$f_1^{-2}\notin L^p(0,\underline u_*)$，$f_2^{-2}\notin L^p(0,u_*)$。则 $(M,g)$ 没有 $\partial^+\iota(M)\neq\emptyset$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓。
- $p=2$：条件是 $\int f_i^{-4}=\infty$，与该文 Theorem 4 及 §4 的数据一致（那里 $|\hat\chi|\approx f_1^{-2}$，下界常数只在有限个点退化）。
- $f_i(x)^2=(x_*-x)\log^{2q}\frac1{x_*-x}$, $q>\frac12$：对一切 $p>1$ 成立。

证明见 §6.6。

**定理 D（双端情形的条件性整体结论）。** 见 §7。

---

## 3. 命题 C 的证明

**引理 3.1（近仿射）。** 边界图卡中设 $a=(s_a,\vec x)$，$c=(s_a+t,\vec x)$，$b=(s_a+\sigma t,\vec x)$, $0<\sigma<1$，$a,c\in\iota(N)$。令 $e:=\Delta u+\Delta V+\int_{V(a)}^{V(c)}\sup|\chi|dV$（$\Delta=$ 从 $a$ 到 $c$ 的增量）。$\delta,e$ 小时
$$\Big|\frac{u(b)-u(a)}{u(c)-u(a)}-\sigma\Big|\le C(\sqrt\delta+e).$$

*证明.* 记 $\mathcal U=\{x_0<f\}$。考虑 $\mathcal U$ 内从 $a$ 到 $c$ 的未来因果曲线。它们的 $\vec x$ 偏移 $\le Ct$，不碰图卡侧面；又全在 $J_M^+(a)\cap J_M^-(c)$ 中，由整体双曲性该集紧，故极限仍在 $\iota(M)$，从而（$\iota(M)\cap$图卡中 $c$ 的过去位于 $\mathcal U$）在 $\mathcal U$。光滑度量下长度上半连续，故存在极大者 $\zeta$，它在开集 $\mathcal U$ 中局部极大，长度 $\ge$ 竖线段长度 $\ge(1-C\delta)t>0$，故为类时测地线。以 $x_0$ 作参数，
$$(1-C\delta)t\le\int\sqrt{-\tilde g(\zeta',\zeta')}\,dx_0\le\int\sqrt{1+C\delta-(1-C\delta)|\vec x'|^2}\,dx_0\le\sqrt t\Big(t+C\delta t-c\!\int|\vec x'|^2\Big)^{1/2},$$
所以 $\int|\vec x'|^2\le C\delta t$，$|\vec x(\zeta)-\vec x|\le C\sqrt\delta\,t$。前后两段的固有长度各不超过 $(1+C\delta)\times$ 高度差，和 $\ge(1-C\delta)t$，故固有时 $\tau$ 与高度差相差 $\le C\delta t$。取 $C'$ 大，令 $\zeta^\pm$ 为 $\zeta$ 上高度 $s_a+\sigma t\pm C'\sqrt\delta t$ 处的点（越出端点时用 $a$ 或 $c$ 代替），则 $\zeta^-\le b\le\zeta^+$，连接线段斜率 $\le\frac12$，位于后一端点的过去，故在 $\mathcal U$ 中。$u$ 沿未来因果曲线不减，得 $u(\zeta^-)\le u(b)\le u(\zeta^+)$。

由 (N4)，$\zeta\subset N$。设 $Y=\dot\zeta=Y^3e_3+Y^4e_4+Y^AE_A$，$Y^3,Y^4>0$，$|Y^A|^2=4Y^3Y^4-1$。由 $\nabla_YY=0$，$-2\frac{d}{d\tau}Y^4=g(Y,\nabla_Ye_3)$，$-2\frac d{d\tau}Y^3=g(Y,\nabla_Ye_4)$。代入联络表，$\nabla_Ye_3$ 不含 $\chi$，各项均含因子 $Y^4$；$\nabla_Ye_4$ 各项均含因子 $Y^3$，唯一含 $\chi$ 的项满足 $|\chi_{AB}Y^AY^B|\le4|\chi|Y^3Y^4$。故
$$\Big|\frac{d}{d\tau}\log Y^4\Big|\le C(Y^3+Y^4),\qquad \Big|\frac d{d\tau}\log Y^3\Big|\le C(Y^3+Y^4+|\chi|Y^4).$$
而 $du/d\tau=Y^3$，$dV/d\tau=\Omega^{-2}Y^4$，右边积分 $\le Ce$。于是 $Y^3$ 在 $\zeta$ 上相对变化 $\le Ce$，$u\circ\zeta$ 关于 $\tau$ 近仿射，与夹逼合并即得。$\square$

*命题 C 证明.* 取以 $\tilde p$ 为中心、$\delta$ 小的边界图卡。先证 $c_0$ 末段在 $N$ 且止于 $\mathcal{CH}_N$：$c_0(s)$ 在 $\tilde\gamma(0)$ 的类时过去，由开性 $c_0(s)\ll\tilde\gamma(s')$ 对某 $s'<0$；又 $\tilde\gamma(s_1)\ll\tilde p$，故 $s$ 近 0 时 $\tilde\gamma(s_1)\ll c_0(s)$；(N4) 给出 $c_0(s)\in N$，$u(c_0(s))\le\lim u(\tilde\gamma)$，不可延故 $V\to0$。记 $u_0=\lim_{s\to0}u(c_0(s))<u_+$。

令 $|\vec x|\le\rho$，$z_j=(f(\vec x)-2^{-j}16\rho,\vec x)$。因 $|f(\vec x)|\le2\rho$，有（必要时常数略放大使斜率严格小于 $\frac12$）$(-20\rho,0)\ll z_0\ll z_1\ll(-4\rho,0)$，所以 $z_0,z_1\in N$，$u(z_1)\le u_0$，
$$u(z_1)-u(z_0)\le m(\rho):=u(c_0(-4\rho))-u(c_0(-20\rho))\to0,\qquad |V(z_0)|\le|V(c_0(-20\rho))|\to0 .$$
断言 $d_{j}:=u(z_{j+1})-u(z_j)\le(2/3)^jm(\rho)$，且 $c_{\vec x}$ 到 $z_{j+1}$ 为止在 $N$ 中。设对 $j$ 成立。让 $c$ 沿 $c_{\vec x}$ 从 $z_{j+1}$ 上升到 $z_{j+2}$；只要 $u(c)-u(z_{j+1})\le d_j$，引理 3.1（$a=z_j,b=z_{j+1}$，$\sigma\ge2/3$，$e$ 由 $4m(\rho)+|V(z_0)|+\int_{V(z_0)}^0\sup|\chi|$ 控制）给出
$$u(c)-u(z_{j+1})\le\frac{1-\sigma+C(\sqrt\delta+e)}{\sigma-C(\sqrt\delta+e)}d_j\le\tfrac23d_j .$$
由连续性，此式一直成立到 $c=z_{j+2}$，途中 $u\le u_0+3m(\rho)<u_+$，故不离开 $N$。求和得 $c_{\vec x}$ 上 $u\le u_0+3m(\rho)<u_+$，由 (N4) $V\to0$。$\square$

> 这一步替代了"$C^1$ 结构等价"：在 $C^0$ 层面过渡映射的导数可以无界，但 $u$ 沿图卡竖线总是逐尺度近仿射。

---

## 4. 几乎每条竖线上标架有界

记 $O=\iota^{-1}(\text{图卡})\cap N$。向量 $Z$ 的图卡分量为 $Z^a=Z(x^a)$。定义
$$Q:=1+\sum_{\mu}\sum_a(e_\mu^a)^2,\qquad e_\mu\in\{e_3,e_4,E_1,E_2\}.$$

**引理 4.1.** 设 $\tilde\Gamma\in L^1$（图卡内）。对几乎每个小 $\vec x$，$\sup Q(c_{\vec x}(s))<\infty$（$s$ 在 $f(\vec x)$ 附近）。

*证明.* 由 Fubini，对 a.e. $\vec x$，$\int|\tilde\Gamma|(s,\vec x)ds<\infty$。令 $X=\partial_0$，$Y$ 与标架 $P$ 沿 $c_{\vec x}$ 平行，$Y$ 为单位未来类时向量。图卡分量满足 $\dot P=-\tilde\Gamma(\partial_0,P)$，故 $P$ 与 $\{\partial_a\}$ 相互一致有界，$-g(X,Y)\le K$。双曲几何给出 $K'$ 使 $K'Y-X$、$K'X-Y$ 皆未来因果，因此 $X^3\le K'Y^3$，$Y^4\le K'X^4$ 等。令 $Z=Y^3+Y^4=-\frac12g(Y,e_3+e_4)$。则
$$|\dot Z|=\tfrac12|g(Y,\nabla_X(e_3+e_4))|\le C(X^3+X^4)Z+\tfrac12|\chi_{AB}X^AY^B|,$$
$$|\chi_{AB}X^AY^B|\le4|\chi|\sqrt{X^3X^4Y^3Y^4}\le4K'|\chi|X^4Y^3 .$$
因 $X^3=du/ds$，$X^4=\Omega^2dV/ds$，有 $\int(X^3+X^4+|\chi|X^4)ds\le C(1+\int\sup|\chi|dV)<\infty$，所以 $Z$ 有界。$Z=-g(Y,T)/2$（$T=e_3+e_4$，$g(T,T)=-4$）有界意味着 $P$ 与 $\{e_\mu\}$ 间的 Lorentz 变换有界（2409.18838 Lemma 3.1）。合并即得。$\square$

---

## 5. 定理 A 的证明

不妨缩小 $p$ 并固定 $1<p<2$。

**5.1 加权截断函数。** 取 $\kappa_0\in C_c^\infty(\text{图卡})$，$0\le\kappa_0\le1$，在 $\tilde p$ 附近为 1。令
$$\Psi:=\kappa_0(x)Q^{-3}\ \text{于}\ O,\qquad\Psi:=0\ \text{于}\ N\setminus O .$$
$\Psi$ 在 $N$ 上光滑（$\mathrm{supp}\,\kappa_0$ 是图卡中的紧集，$\iota$ 连续）。令 $G:=1_{\iota^{-1}(\mathrm{supp}\kappa_0)}|\tilde\Gamma|$。$\iota$ 单射且保体积，故 $G\in L^p(du\,dV\,d\vartheta)$（在紧角域与紧 $u$ 区间上）。

由 $Z(e_\mu^a)=(\nabla_Ze_\mu)^a-\tilde\Gamma^a_{bc}Z^be_\mu^c$ 及联络表：
- 沿 $L$：$\nabla_4e_4=0$，$\nabla_4E_A=\underline\eta_Ae_4$，$\nabla_4e_3=2\underline\eta^AE_A$，**不出现 $\chi$**；
- 沿 $\partial_B$：系数由 $C(1+|\chi|)$ 控制（用 $a_B$ 有界）。

固定 $C\in\{1,2\}$，令 $p^a:=\Psi e_4^a$，$q_a:=\Psi\,\tilde g(E_C,\partial_a)$（零延拓）。于是全部 $\Psi,p^a,q_a$ 有界且
$$|L\Psi|+|Lp^a|+|Lq_a|\le C(1+G),\qquad|\partial_B\Psi|+|\partial_Bp^a|+|\partial_Bq_a|\le C(1+|\chi|+G).\tag{5.1}$$
（$Q^{-3}$ 吸收了 $\tilde\Gamma$ 项中 $Q$ 的至多 $5/2$ 次幂；**无需 $Q$ 有界**。）

又 $\sum_a\tilde g(E_C,\partial_a)\partial_Be_4^a=g(E_C,\nabla_{\partial_B}e_4)+O(Q^{3/2}G)=\chi(\partial_B,E_C)+O(Q^{3/2}G)$，且 $\sum_a\tilde g(E_C,\partial_a)e_4^a=0$，故
$$\sum_aq_a\,\partial_Bp^a=\Psi^2\chi(\partial_B,E_C)+O(G).\tag{5.2}$$

**5.2 双时刻估计。** 设 $K_0$ 为紧的 $(u,\vartheta)$ 坐标块，$\mathcal F$ 为支于 $K_0$、$|\varphi|\le1$、关于 $\vartheta$ 的 Lipschitz 常数 $\le1$ 的函数 $\varphi(u,\vartheta)$ 全体（对 $u$ 只需可测）。令
$$S_\varphi(V)=\int\varphi\,\Psi^2\chi(\partial_B,E_C)(V)\,dud\vartheta,\quad g_0(V)=\int_{K_0}G(V)dud\vartheta\in L^p_V,$$
$$B(V,V')=\int\varphi\sum_aq_a(V)\,\partial_Bp^a(V')\,dud\vartheta .$$
由 (5.2)，$B(V,V)=S_\varphi(V)+O(g_0(V))$。取 $V'=V/2$（$V<V'<0$）。沿固定 $(u,\vartheta)$ 积分 (5.1)：$|p(V')-p(V)|+|q(V')-q(V)|\le\min(C,D)$，$D=C\int_V^{V'}(1+G)$，$\|D\|_{L^1(K_0)}\le C|V|^{1-1/p}$。分部积分得
$$|B(V,V')-B(V,V)|=\Big|\int(p^a(V')-p^a(V))\,\partial_B(\varphi q_a(V))\Big|\le C|V|^{-1-\kappa}|V|^{1-1/p}+Cg_0(V),$$
$$|B(V',V')-B(V,V')|\le C|V|^{-1-\kappa}|V|^{1-1/p}+Cg_0(V').$$
故对 $\varphi\in\mathcal F$ 一致地
$$|S_\varphi(V/2)|\le|S_\varphi(V)|+d(V),\quad d(V)=C\big(|V|^{-\kappa-1/p}+g_0(V)+g_0(V/2)\big).\tag{5.3}$$
取 $\kappa$ 小、$1<r\le p$ 使 $r(\kappa+1/p)<1$，则 $d\in L^r(-V_1,0)$。令 $S^*=\sup_{\mathcal F}|S_\varphi|$（在 $V<0$ 局部有界），$I_k=(-2^{-k}V_1,-2^{-k-1}V_1)$，$s_k=\|S^*\|_{L^r(I_k)}$。变量代换 $V\to V/2$ 给
$$s_{k+1}\le2^{-1/r}\big(s_k+\|d\|_{L^r(I_k)}\big),$$
故 $(s_k)\in\ell^r$，即
$$\Big|\int\varphi\Psi^2\chi(\partial_B,E_C)dud\vartheta\Big|(V)\le(\|\varphi\|_\infty+\mathrm{Lip}_\vartheta\varphi)\,S^*(V),\qquad S^*\in L^r(-V_1,0),\ r>1.\tag{5.4}$$
这里不需要极限 $p(0^-),q(0^-)$ 的任何切向正则性。

**5.3 由弱到强。** 取 $0\le\varphi_0\in C_c^\infty(K_0)$，对每个 $V$ 把 $\varphi=\varphi_0\,\chi(\partial_B,E_C)(\cdot,V,\cdot)$ 代入 (5.4)。由 (N3) 及 $\varepsilon,\partial_\vartheta\varepsilon,a$ 有界，$\|\varphi\|_\infty+\mathrm{Lip}_\vartheta\varphi\le C|V|^{-1-\kappa}$，对 $B,C$ 求和：
$$\int\varphi_0\Psi^2|\chi|^2dud\vartheta\,(V)\le C|V|^{-1-\kappa}S^*(V).$$
乘 $|V|^{1-\kappa'}$ 积分，$\int|V|^{-\kappa-\kappa'}S^*dV<\infty$（Hölder，$(\kappa+\kappa')r'<1$）。故
$$\int\!\!\int\varphi_0\Psi^2|V|^{1-\kappa'}|\chi|^2\,dV\,du\,d\vartheta<\infty.\tag{5.5}$$

**5.4 $\Psi$ 在正测度生成元上有正极限。** 由 (5.1)，$L\Psi\in L^1$，故对 a.e. $(u,\vartheta)$ 存在 $\Psi_0=\lim_{V\to0}\Psi$。设 $\Psi_0=0$ a.e.（于每个坐标块）。由命题 C 与引理 4.1，存在 $R$、紧集 $K_0$ 和正测度集 $E_R$（在 $\kappa_0=1$ 的区域内），使 $\vec x\in E_R$, $f(\vec x)-1/R<s<f(\vec x)$ 时 $c_{\vec x}(s)\in N$，$(u,\vartheta)\in K_0$，$Q\le R$。此时 $dV/ds\le CR$，所以 $|V(c_{\vec x}(s))|\le CR(f(\vec x)-s)$。于是对小 $h$，层 $\{f(\vec x)-h<s<f(\vec x),\vec x\in E_R\}$ 的体积 $\ge c\,h|E_R|$，且含于 $\{|V|\le CRh,\ \Psi\ge R^{-3}\}$。即
$$\frac1{CRh}\int_{-CRh}^0\big|\{(u,\vartheta)\in K_0:\Psi(V)\ge R^{-3}\}\big|dV\ge c_R>0\quad\forall h\ \text{小},$$
而 $\Psi(V)\to0$ a.e. 推出被积函数 $\to0$，矛盾。所以某坐标块中 $|\{\Psi_0>0\}|>0$。由此取正测度 $A$、$c>0$、$V_1$ 使 $\varphi_0=1$ 于 $A$ 且 $\Psi(V)\ge c$ 于 $A\times(-V_1,0)$。(5.5) 给出 (2.1)。

**5.4′ 定理 A′ 的证明.** 5.1 与 5.4 只用 $\tilde\Gamma\in L^1$，不变。在 5.2 中用 $|\chi|+|\nabla\!\!\!\!/\chi|\le H$，并直接保留 $\|D\|_{L^1(K_0)}\le C(|V|+\int_V^{V/2}g_0)$：
$$d(V)=C\big(H(V)+H(V/2)\big)\Big(|V|+\int_V^{V/2}g_0\Big)+C(g_0(V)+g_0(V/2))\le C\Big(1+\frac1{|V|}\int_V^{V/2}g_0+g_0(V)+g_0(V/2)\Big).$$
由 Hölder，$\sum_k\|d\|^p_{L^p(I_k)}\le C(1+\|g_0\|^p_{L^p})$。于是 (5.3) 的递推取 $r=p$ 仍有因子 $2^{-1/p}<1$，得 $S^*\in L^p(-V_1,0)$。在 5.3 中代入 $\varphi=\varphi_0\chi(\partial_B,E_C)$，其 $\|\cdot\|_\infty+\mathrm{Lip}_\vartheta\le CH(V)$，得 $\int\varphi_0\Psi^2|\chi|^2\le CH(V)S^*(V)$。配合 5.4 即 (2.3)。$\blacksquare$

**5.4″ 定理 A″ 的证明.** 记 $w(V)=(\log\frac1{|V|})^M$，$V_1<\frac12$。先证 $\int w\,g_0\,dV<\infty$：在 $\{G\le|V|^{-1/2}\}$ 上 $Gw\le|V|^{-1/2}w$ 可积；在 $\{G>|V|^{-1/2}\}$ 上 $w<(2\log G)^M$，$Gw\le2^MG(\log^+G)^M$ 可积。5.1、5.4 只用 $\tilde\Gamma\in L^1$，不变。5.4′ 的 $d$ 满足
$$\|d\|_{L^1(I_k)}\le C\big(2^{-k}+\|g_0\|_{L^1(I_k\cup I_{k+1})}\big)$$
（对 $\frac1{|V|}\int_V^{V/2}g_0$ 换序积分），所以 $\sum_kk^M\|d\|_{L^1(I_k)}<\infty$。递推在 $r=1$ 时为 $s_{k+1}\le\frac12(s_k+\|d\|_{L^1(I_k)})$；当 $k\ge k_M$ 时 $(k+1)^M\le\frac32k^M$，故 $(k+1)^Ms_{k+1}\le\frac34k^M(s_k+\|d\|_{L^1(I_k)})$，求和得 $\sum k^Ms_k<\infty$，即 $\int wS^*dV<\infty$。5.3 给出 $\int\varphi_0\Psi^2|\chi|^2\le CH(V)S^*(V)$，即得 (2.4)。

*定理 E 情形*：由 6.6 (2)，$\|\chi\|^2_{L^2(A)}\ge c_AH^2$，$H=C(1+f_1^{-2})$，(2.4) 给出 $\int wf_1^{-2}<\infty$，矛盾；另一侧对称；角球面部分只用 $\tilde\Gamma\in L^1$。反向：$u\le U_1$ 时参考坐标中 $|\Gamma|\le C(1+f_1^{-2})\le C|V|^{-1}$，故 $\log^+|\Gamma|\le\log\frac1{|V|}+C$。
*定理 B′ 情形*：先改进 $X=|V|\chi$ 的上界。原文 Cor. 9.1.2 给出 $\|\bar\Omega^4\alpha\|_{L^2(S(u,v))}\lesssim v^{-6}$；代入 6.5 (4) 的方程 $\partial_vX=-\lambda X-\lambda\Omega^2X\!\cdot\!X-(\lambda\Omega^2)^{-1}\bar\Omega^4\alpha$，因 $|X|\lesssim v^{-2-\delta/3}$，二次项被 $-\lambda X$ 吸收，得 $\|X\|_{L^2(S)}\lesssim v^{-6}$。与 $\|X\|_{H^N(S)}\lesssim v^{-2-\delta/3}$（Prop. 6.2.19，$\chi_{\mathcal K}$ 部分为 $O(|V|)$）插值并用 $H^3(S)\subset C^1(S)$：$\|X\|_{C^1(S)}\lesssim v^{-6(1-3/N)}v^{-2\cdot3/N}=v^{-6+12/N}$。取 $H=C(1+|V|^{-1}v^{-6+12/N})$。下界：6.5 (4) 的配对若不用 (6.2)，给出 $cT^{-12}\le CT^{-6}\int_B\int_T^{T+1}(|X|+|X|^2)$，即 $\int_T^{T+1}\|X\|^2_{L^2(B)}dv\ge cT^{-12}$。而 (2.4) 左边 $\gtrsim\int v^{M+6-12/N}\|X\|^2_{L^2(A)}dv$，$M\ge5+12/N$ 时发散（对 $u$ 用 Fubini：几乎每个使 $|A_u|>0$ 的 $u$ 上积分已发散）。这与 Iarochkin 等在 Luk–Sbierski 类中的精确门槛 $b-1$（尾项 $|h|\sim s^{-b}$，此处 $b=6$）一致。本稿没有核对参考延拓在 $M<5$ 时属于 $L(\log^+L)^M$，故不声称 $5$ 是精确门槛。$\blacksquare$

**5.5 曲率形式。** 真空且 $\nabla\!\!\!\!/_4E=0$ 时 $L\chi_{AB}=-\Omega^2(\alpha_{AB}+\chi_{AC}\chi_{CB})$。令 $\ell=|V|^3(\log\frac1{|V|})^q$，
$$J=\int\!\!\int\varphi_0\Psi^2\ell\,\Omega^2|\alpha|^2=-\int\!\!\int\varphi_0\Psi^2\ell\,\alpha\cdot L\chi-\int\!\!\int\varphi_0\Psi^2\ell\,\Omega^2\alpha\cdot(\chi\chi).$$
第二项：$\ell|\alpha|\le C|V|^{1-\kappa}$（$|\alpha|\le C|V|^{-2}$），由 (5.5) 有限。第一项对 $V$ 分部积分（截到 $V_b<0$）：(i) $L\Psi^2$ 项 $\le\int\!\int C|V|^{-\kappa}(\log)^q(1+G)<\infty$；(ii) $L(\ell\alpha)$ 项 $\le C\int\!\int\varphi_0\Psi^2(\log)^qm(V)|\chi|\le C(\int\!\int\varphi_0\Psi^2|V|^{1-\kappa'}|\chi|^2)^{1/2}(\int(\log)^{2q}|V|^{\kappa'}m^2\frac{dV}{|V|})^{1/2}<\infty$；(iii) 边界项 $\le C|V_b|(\log)^q(\int\varphi_0\Psi^2|\chi|^2(V_b))^{1/2}$，由 (5.5) 沿某列 $V_b\to0$ 趋零。故 $J<\infty$，得 (2.2)。$\blacksquare$

---

## 6. 定理 B 的证明

**6.1 假设核对**（DN 坐标取 2604.04877 §4.2.5 的 $(u,V=\underline u_{\mathcal{CH}^+},\theta_{\mathcal{CH}^+})$，$v:=\underline u$，$|V|\sim e^{-cv}$）。
- (N1)：其 Theorem 4.35（来自 1710.01722 Theorem 16.14）。
- (N2)：其 Prop. 4.40 (4.41)。
- (N3)：其 Prop. 6.56（任意阶、任意方向导数的估计，$\Omega^2_{\mathcal K}$ 加权的 $\chi$ 族）和 Prop. 8.54（$\|\Omega^2\beta\|_{L^1_vL^\infty}$，$\|\nabla\!\!\!\!/^k(\Omega^2\nabla\!\!\!\!/_4)^j(\Omega^4\alpha)\|_{L^2_vL^\infty}\lesssim1$, $j+k\le1$）配球面 Sobolev。因 $|V|\sim\Omega^2$（紧 $u$ 区间），得 $|\chi|+|\nabla\!\!\!\!/\chi|\lesssim|V|^{-1}$ 及 $\int\sup(|\chi|+|\nabla\!\!\!\!/\chi|)dV<\infty$（$v$ 权指数 $(q^--3)/2>1$）。$m\in L^2(dv)$，且由 $j\le1$ 的一维 Sobolev，$m$ 中的 $|V|^2|\alpha|$ 有界。
- (N4)：$\mathcal M^{[2]}$ 是 $M$ 中的未来集，$u,V$ 沿未来因果曲线不减。取 $u_+=u_f$。

**6.2 引理（正测度集上的爆破）。** 对每个正测度 $A\subset K_u\times S^2$，
$$\int_A\int^\infty v^q|\Omega^4\alpha|^2\,dv\,du\,d\theta=\infty .\tag{6.1}$$
（原文 Theorem 8.47 只对开集陈述；下面是同一论证的加强。）

*证明.* 由 Fubini 只需对固定 $u$ 和正测度 $B\subset S^2$（可设离开两极）证明。
(a) 原文 (8.52) 后的 Grönwall 逐点不等式（反向用）给出 $|\Omega^4\alpha|^2(\Sigma)\le C|\Omega^4\alpha|^2(u,v,\theta)+\mathrm{Err}(v,\theta)$，其中 $\Sigma$ 点与 $(u,v,\theta)$ 在同一条 $e_3$ 线上，而原文对 I、II 的估计说 $\int\!\int_{S^2}v^q\mathrm{Err}<\infty$（该估计在全球面上成立）。所以只需证 $\Sigma$ 上、$B$ 沿 $e_3$ 线投影处的爆破。
(b) 原文 (8.43) 及其后的估计：$|\psi_0|^2\le C|\Omega^4\alpha|^2+\mathrm{Err}'$，$\int v_+^q\mathrm{Err}'<\infty$，$\psi_0$ 为主零标架中的动力学 Teukolsky 场。
(c) 原文 (7.79),(7.80),(7.85)：$\psi_0=\sum_{|m|\le2}f_m(v_+)Y^{[2]}_{m2}(\theta,\varphi_=)+\mathrm{err}$，$\int v_+^q\|\mathrm{err}\|^2_{L^2(S^2)}<\infty$，$\int v_+^q\sum|f_m|^2=\infty$（相位 $e^{im(\cdot)v_+}$ 并入 $f_m$）。
(d) 投影映射 $k_{v_+}:\theta_=\mapsto\theta_{\mathcal{CH}^+}$ 由原文 (8.20)–(8.28) 一致双 Lipschitz 且当 $v_+\to\infty$ 时逐点收敛到 $k_\infty$。以连续函数在 $L^1$ 中逼近 $1_B$，得 $1_B\circ k_{v_+}\to1_B\circ k_\infty=1_{B_\infty}$ 于 $L^1(S^2)$，$|B_\infty|>0$。
(e) $Y^{[2]}_{m2}$ 在极点外实解析且线性无关，非零实解析函数的零点集零测，故 Gram 矩阵在 $B_\infty$ 上正定：$\int_{B_\infty}|\sum f_mY_m|^2\ge2c\sum|f_m|^2$；由 (d) 当 $v_+$ 大时 $\int_{k_{v_+}^{-1}(B)}|\sum f_mY_m|^2\ge c\sum|f_m|^2$。乘 $v_+^q$ 积分为 $\infty$，扣去 (a)–(c) 的有限误差即得。$\square$

**6.3 结论。** 若有越过的 $C^0\cap W^{1,p}_{loc}$ 延拓，定理 A 的 (2.2) 在某正测度 $A$ 上成立。因 $|V|\sim\Omega^2$，$|V|^3|\alpha|^2dV\sim|\Omega^4\alpha|^2dv$，$\vartheta\leftrightarrow\theta_{\mathcal{CH}^+}$ 沿 $L$ 线一致双 Lipschitz 且收敛（原文 (4.42)），与 (6.1) 矛盾（$1_A$ 的收敛按 (d) 处理）。$\blacksquare$

**注 1（"越过"的定义不可随意放宽）.** 这里要求 $\tilde p\in\partial^+\iota(M)$（有光滑类时曲线到达）。任何带未来边界的延拓都有这种点，所以对整体不可延拓性足够。2604.04877 Part 3 的写法较弱："存在类时测地线 $\gamma$，$\iota\circ\gamma$ 在 $\tilde M$ 中有极限"。两者在 $C^0$ 类中**确实不等价**：Cameron–Sbierski 2511.13422 Example 4.1 的"角延拓"把有限 $u$ 段上所有等 $u$ 射线送到同一点 $\tilde p$，且 $\tilde p\notin\partial^+$，$\iota(M)$ 在 $\tilde p$ 附近是切于类光方向的尖角。直接计算（$p=u|v|^\alpha$, $q=-|v|^{1-\alpha}$，$dp\,dq\sim du\,dv$，$\partial_pg_{qq}\sim|q|^{-1}$，$\partial_q\sim|v|^\alpha\partial_v$）表明：若面积半径在 $v=0$ 上与 $u$ 无关，$\alpha\to1$ 时角延拓对任意有限指数都属于 $W^{1,p}_{loc}$，即使 $\partial_vr\sim1/(|v|\log^2|v|)$。所以对有限 $u$ 块和"测地线有极限"的写法，$C^0\cap W^{1,p}$ 不可延拓性不能只由剪切爆破推出。本稿**不**声称排除这种退化极限；它不影响命题 C、定理 A、B、D，因为那里的 $\tilde p\in\partial^+$。命题 C 正说明 $\partial^+$ 点处不会发生这种坍缩。

**引理 6.4（与"测地线有极限"写法的关系）.** 设 $\iota$ 为 $C^0$ 延拓，$\Sigma$ 为 $M$ 的 Cauchy 超曲面，$\gamma:[0,1)\to M$ 未来不可延类时曲线，$\iota\circ\gamma(s)\to\tilde p$。若 $\tilde p\notin\overline{\iota(\Sigma)}$，则 $\tilde p\in\partial^+\iota(M)$。

*证明.* 取 $\tilde p$ 的近 Minkowski 图卡 $U$，$U\cap\iota(\Sigma)=\emptyset$。$s$ 近 1 时 $\gamma(s)\in I^+(\Sigma)$，$\iota\gamma(s)\in U$。从 $\iota\gamma(s)$ 出发、留在 $U$ 中的过去定向类时曲线若离开 $\iota(M)$，则其首段在 $M$ 中过去不可延，必交 $\Sigma$，矛盾。所以 $I^-(\iota\gamma(s),U)\subset\iota(M)$。对 $q\in I^-(\tilde p,U)$，由开性 $q\in I^-(\iota\gamma(s),U)$（$s$ 近 1），故 $I^-(\tilde p,U)\subset\iota(M)$；直线段给出到 $\tilde p$ 的光滑类时曲线。又 $\gamma$ 不可延，$\tilde p\notin\iota(M)$（若 $\tilde p=\iota(q)$ 则 $\gamma(s)\to q$）。$\square$

因此定理 B（以及下面的 B$'$）也排除 2604.04877 写法中的一切延拓，**除非**极限点 $\tilde p$ 同时是每个 Cauchy 超曲面之像的聚点。角延拓正是这种情形。

**注 1′（条件性加强）.** 若采用 Iarochkin 等 Zenodo 25620798 的 Theorem 3.1（未经评审；我读了其 §3 的论证，未逐式复核），则在 $u\to-\infty$ 一直延伸的整块区域上，任何沿 $u$ 有界的连续曲线到达的极限点都有下方图形邻域，因而 $\tilde p\in\partial^+\iota(M)$，角延拓不出现。该定理只用 (N1)、$\Omega^2$ 对 $u$ 一致的上下界和 (N2)。Gurriaran 时空满足这些条件：$|\log(\bar\Omega^2/\bar\Omega^2_{\mathcal K})|\lesssim1$（原文 (6.2.18)）与 $\bar\Omega_{\mathcal K}^2\sim e^{-|\kappa_-|(u+v)}$（原文 (3.3.26)）在整个 $II\cup III$ 上一致。所以在该定理成立的前提下，定理 B 和 B′ 对"$\iota\circ\gamma$ 有极限"的写法也成立。

### 6.5 定理 B′（从 $\{r=r_{\mathcal A}\}$ 上的多项式渐近数据出发，Gurriaran 2603.17911 的时空）

**定理 B′.** 设 $(\mathcal A,g,k)$ 满足 2603.17911 Theorem 4.5.1 的假设（$0<|a|<M$，$\varepsilon$ 小，$\mathcal A$ 上 $A$ 的主项为 $\underline u^{-6}\sum_{|m|\le2}Q_m(\cdots)$），且 $(Q_{-2},Q_{-1},Q_1,Q_2)\neq0$。则对一切 $p>1$，其 MGHD 没有越过 $\mathcal{CH}^+\cap\{u<u_f\}$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓。（原文结论是 Lipschitz 不可延拓。）

*证明.* 记 $v=\underline u$，$\bar\Omega$ 为原文双零叶状结构的 lapse，$|V|=e^{-\lambda v}$，$\bar\Omega^2=\lambda|V|\Omega^2$；$e_4=-2\nabla u$ 与 §1 相同。

*(1) 假设.* (N1) 来自 1710.01722（原文引为黑箱，对 $\Sigma_0\cap\{u<u_f\}$ 的发展适用）；原文 (4.4.3) 与 Prop. 6.2.19、(3.3.28) 给出 $|\underline\chi|,|\eta|,|\underline\eta|,|\underline\omega|\lesssim1$ 及 $\bar\Omega^2|\nabla\!\!\!\!/^{\le k}(\chi-\chi_{\mathcal K})|\lesssim v^{-2-\delta/3}$，$\chi_{\mathcal K}$ 光滑有界，故 $\int\sup(|\chi|+|\nabla\!\!\!\!/\chi|)dV\lesssim1$, $|\chi|+|\nabla\!\!\!\!/\chi|\lesssim|V|^{-1}$；$\beta$ 由 Codazzi 方程控制。即 (N2),(N3)。(N4) 因 $II\cup III$ 是 $\Sigma_0\cap\{u<u_f\}$ 的 MGHD，只能经 $u=u_f$ 离开。所以若有越过，定理 A 的 (2.1) 成立；只用 (2.1)，不用 $\nabla\!\!\!\!/_4\alpha$ 的界。由 Fubini 固定 $u$ 与正测度 $B\subset S^2$（离开极点）使
$$\int_B\int e^{\kappa\lambda v}|X|^2dv\,d\vartheta<\infty,\qquad X:=|V|\chi .\tag{6.2}$$

*(2) 沿 $e_3$ 输运.* 原文 (9.1.5)：$|\nabla\!\!\!\!/_3(h\,\bar\Omega^4\alpha)|\le C|u|^{-2-\delta/3}v^{-6-2\delta/3}$，$h=\exp\frac12\int\mathrm{tr}\underline\chi\sim1$（对 $u\to-\infty$ 一致）。原文 (9.2.19)（把积分终点 $u_f$ 换成 $u'$，其证明不变）：对 $u'\le u_f$，
$$\|\bar\Omega^4\alpha-\Xi\|_{L^2(S(u',v))}\le C_Qv^{-6}|u'|^{-1}+Cv^{-6-\delta/3},\tag{6.3}$$
$C_Q$ 与 $u'$ 无关，$\Xi$ 为原文 (9.2.3) 的主项。令 $a_0(u,v,\cdot)$ 为 $\Xi(u',v,\cdot)$ 沿 $e_3$ 线的平行移动。则在 $u$ 处
$$\bar\Omega^4\alpha=\tfrac{h(u')}{h(u)}a_0+\mathcal E,\qquad\|\mathcal E\|_{L^2(S^2)}\le C_Q'v^{-6}|u'|^{-1}+C_{u'}v^{-6-\delta/3}.\tag{6.4}$$

*(3) 下界，常数与 $u'$ 无关.* 原文 (9.2.29)–(9.2.36) 中 Kerr 部分的计算给出（$X_<$ 有界，且在离开极点处非零）
$$\Xi(X_<,X_<)=v^{-6}\Big(\sum_{m}Q_mF_m(\theta)e^{im\omega(u'+v)}Y^{+2}_{m2}(\cos\theta)e^{im\varphi_-}+O(\bar\Omega^2)+O_Q(|u'|^{-2-\delta/3})\Big),$$
$F_0=0$，$F_m\ne0$（$m\neq0$，离开极点），在 $\theta$ 上解析。$(\theta,\varphi_-)$ 作为 $\theta_{\mathcal{CH}^+}$ 的函数当 $v\to\infty$ 时收敛，极限映射与“固定的 Kerr 映射 $k_0$ 复合一个依赖 $u'$ 的 $\varphi$ 旋转”相差 $O(|u'|^{-2-\delta/3})$（原文 (6.2.33),(9.2.38)；Kerr 中由定常、轴对称性 $\varphi_--\varphi_{\mathcal{CH}^+}\to f(\theta)-cu'$）。被复合的是连续函数，故此差与上式的 $O_Q$ 项在 $|u'|$ 大时都可吸收。旋转只改变系数的相位，不改变 $|Q_m|$；相位在紧集上取值，故按 6.2 (d)(e) 的 Gram 矩阵论证，存在 $c(B)>0$ **与 $u'$ 无关**，使 $|u'|$ 充分大且 $v\ge v_0(u')$ 时 $\int_B|a_0|^2\ge c(B)v^{-12}$。

*(4) 矛盾.* 选 $u'$ 足够负，使 (6.4) 中 $C_Q'^2|u'|^{-2}\ll c(B)$，然后固定 $u'$。真空中 $L\chi=-\Omega^2(\alpha+\chi\cdot\chi)$（标架 $\nabla\!\!\!\!/_4E=0$），即
$$\partial_vX=-\lambda X-\lambda\Omega^2X\!\cdot\!X-\lambda\Omega^2|V|^2\alpha,\qquad\lambda\Omega^2|V|^2\alpha=(\lambda\Omega^2)^{-1}\bar\Omega^4\alpha .$$
取 $\eta\in C_c^\infty(0,1)$, $\eta\ge0$，$\eta_T=\eta(\cdot-T)$。与 $\eta_Ta_0$ 配对并对 $v$ 分部积分。沿随动曲线 $|\nabla\!\!\!\!/_{\partial_v}a_0|\le C_{u'}v^{-6}$：主项本身在 Kerr 中光滑；平行移动与 $\nabla\!\!\!\!/_{|V|L}$ 的交换子由 $|V|\Omega^2(|\sigma|+|\eta||\underline\eta|)$ 与 $|V||\partial_ub||\nabla\!\!\!\!/a_0|$ 控制，均有界（$|V||\sigma|\lesssim1$）。于是由 (6.2)
$$\Big|\int_B\!\int\eta_T(\lambda\Omega^2)^{-1}\bar\Omega^4\alpha\cdot a_0\,dv\Big|\le C_{u'}T^{-6}\int_B\int_T^{T+1}(|X|+|X|^2)\le C_{u'}e^{-\kappa''T}.$$
另一方面代入 (6.4)，权 $w=(\lambda\Omega^2)^{-1}h(u')/h(u)$ 介于两个与 $u'$ 无关的正常数之间，
$$\int_B\!\int\eta_T\,w|a_0|^2\le C_{u'}e^{-\kappa''T}+C\Big(\int_B\!\int\eta_T|a_0|^2\Big)^{1/2}\Big(\int\!\!\int\eta_T|\mathcal E|^2\Big)^{1/2},$$
故 $c(B)T^{-12}\lesssim C_{u'}e^{-\kappa''T}+C_Q'^2|u'|^{-2}T^{-12}+C_{u'}T^{-12-2\delta/3}$；$T\to\infty$ 与 $u'$ 的选取矛盾。（$B$ 在 $\vartheta$ 与 $\theta_{\mathcal{CH}^+}$ 坐标间的移动按 6.2 (d) 处理。）$\blacksquare$

条件 $(Q_{\pm1},Q_{\pm2})\ne0$ 只排除 $\mathbb C^5$ 中的复余维 4 子空间；但"泛型 Cauchy 初值在 $\mathcal A$ 上产生这种渐近"仍未证。

### 6.6 定理 E 的证明

$V=\underline u-\underline u_*$，$U=u-u_*$。

*(1) 前沿 $\{V=0,u\le U_1<u_*\}$ 满足 (N1)–(N4).* (N1)：该文 Theorem 3。$f_1$ 递减且 $\int f_1^{-2}<\infty$，故 $|V|f_1^{-2}(V)\le\int_V^0f_1^{-2}\le C$，即 $f_1^{-2}\le C|V|^{-1}$。Theorem 5 给出 $\eta,\underline\eta$ 有界（含三阶以下角向导数的 $L^2(S)$ 界）；其 (58) 给出 $u\le U_1$ 时 $\underline\chi,\underline\omega$ 及三阶以下角向导数的 $L^\infty L^2(S)$ 界。对 $\nabla\!\!\!\!/_3\chi=\nabla\!\!\!\!/\eta+K+\eta\eta+(\underline\chi,\underline\omega)\cdot\chi$ 交换 $\nabla\!\!\!\!/^i$, $i\le3$，在固定 $\underline u$ 上从 $u=0$ 积分：右边最高阶项 $\nabla\!\!\!\!/^4\eta,\nabla\!\!\!\!/^3K$ 由 (17),(18) 中带权 $f_2(u)$ 的 $L^\infty_{\underline u}L^2_uL^2(S)$ 范数控制（$u\le U_1$ 时权有下界），Grönwall 与初值假设得
$$\sup_{u\le U_1}\|\nabla\!\!\!\!/^i\chi\|_{L^2(S)}(\underline u)\le C(1+f_1^{-2}(\underline u)),\quad i\le3 .$$
由球面 Sobolev，$|\chi|+|\nabla\!\!\!\!/\chi|\le C(1+f_1^{-2})\le C|V|^{-1}$，且对 $V$ 可积；$\beta$ 由 Codazzi 控制。标架换成 §1 的归一化（$e_4=-2\nabla u$）只乘有界的 $\Omega$ 幂，$\underline\omega$ 有界而奇异的 $\omega$ 不出现。角坐标换成沿 $e_3$ 平移的（如该文 Prop. 34 的证明）。(N4)：$u,\underline u$ 沿因果曲线不减；$M$ 的因果菱形落在 $(u,\underline u)$ 紧矩形上，故整体双曲。

*(2) 爆破在每个正测度集上成立.* 由同一方程的逐点形式，$|\nabla\!\!\!\!/_3\chi|\le C(|\chi|+1)$, $u\le U_1$，沿 $e_3$ 线积分得 $|\chi|(0,\underline u,\theta)\le C(|\chi|(u,\underline u,\Phi_{u,\underline u}\theta)+1)$，$\Phi_{u,\underline u}:S_{0,\underline u}\to S_{u,\underline u}$ 为 $e_3$ 流，用沿 $L$ 平移的坐标 $\vartheta$ 表示时一致双 Lipschitz 且当 $\underline u\to\underline u_*$ 时收敛（$b$ 及其 $\underline u$、角向导数有界）。设 $B\subset S^2$ 正测度。取 $c_0>0$ 使 $\{c_1\ge c_0\}$ 与 $\Phi_{u,\underline u_*}^{-1}(B)$ 之交有正测度；按 6.2(d) 的 $L^1$ 收敛，$V$ 近 0 时 $|\{c_1\ge c_0\}\cap\Phi_{u,\underline u}^{-1}(B)|\ge\mu>0$，故
$$\int_B|\chi|^2(u,\underline u,\vartheta)d\vartheta\ge c\,\mu c_0^2f_1^{-4}(\underline u)-C .$$
对 $u$ 用 Fatou 引理（$\liminf_{V\to0}f_1^4\|\chi\|^2_{L^2(A)}\ge\int\liminf>0$），对每个正测度 $A\subset(0,U_1)\times S^2$ 有 $\|\chi(V)\|^2_{L^2(A)}\ge c_Af_1^{-4}$（$V$ 近 0；$f_1^{-2}\notin L^p$ 且单调，故 $f_1^{-2}\to\infty$，常数 $C$ 被吸收）。取 $H=C(1+f_1^{-2})$，由 (1) $H\le C/|V|$，定理 A′ 给出 $f_1^{-2}\in L^p$，矛盾。所以没有 $C^0\cap W^{1,p}_{loc}$ 延拓越过 $\{V=0,U<0\}$；对称地（交换 $u,\underline u$）也没有越过 $\{U=0,V<0\}$ 的。

*(3) 角球面 $U=V=0$.* 设 $\tilde p\in\partial^+\iota(M)$，取边界图卡与 $c_0$。$c_0$ 未来不可延，$u,\underline u$ 单调有界，只能止于两前沿之一或角球面；前者（取定义中的类时曲线为 $c_0$）已排除。设 $c_0$ 止于角球面。对小 $\vec x$，如命题 C 证明，$c_0(-20\rho)\ll z_0\in c_{\vec x}$，故 $c_{\vec x}$ 末段在 $\{|U|,|V|\ \text{小}\}$ 中，它止于 $\partial^+\iota(M)$ 的一点，由 (2) 也只能止于角球面。该文 Theorem 5 与 Remark 7 给出
$$\int\sup_{u,\theta}|\chi|\,d\underline u+\int\sup_{\underline u,\theta}(|\underline\chi|+|\underline\omega|)\,du<\infty,\qquad|\eta|,|\underline\eta|\le C$$
直到角球面。§7 (3) 的论证（引理 4.1 的推广加体积计数 $ch|E_R|\le C_Rh^2$）给出矛盾。$\blacksquare$

**备注.** 下界条件在加权范数的小扰动下保持，所以该类数据含有（该文范数意义下的）相对开集。门槛最优：若 $f_1^{-2}\in L^p$，则 $(u,V,\vartheta)$ 坐标中除 $\partial_V$ 导数（$\lesssim f_1^{-2}$，$u\le U_1$）外度量的一阶导数有界，参考延拓在前沿处为 $W^{1,p}_{loc}$。只有一侧数据奇异时，同一证明给出不能越过该侧前沿。

**注 2.** 只用到"被越过的正测度生成元上 (2.1) 失败"。因此对任何满足 (N1)–(N4) 的 DL 型视界，只要剪切在每个正测度生成元集上不按 $|V|^{-\kappa}$ 的幂次好于临界，就有同样结论。(2.1)、(2.3) 没有用到真空方程，所以 Einstein–Euler（2506.16635）、Einstein–Vlasov（2611.15318）的弱零奇性应可同样处理；其假设未逐条核对，不列为定理。

---

## 7. 定理 D（双端情形，条件性）

设 $(M,g)$ 是双端渐近平坦真空初值的极大整体双曲发展，并且
- (D1) 两个外区 $J^-(\mathcal I^+_{R,L})$ 各自未来类时测地完备；
- (D2) 每条不含于单个外区的未来不可延类时曲线，末段落入 $N_R,N_L$ 或 $N_B$。$N_R$ 满足 (N1)–(N4)，$N_L$ 满足其镜像，$N_B=(-\epsilon,0)_U\times(-\epsilon,0)_V\times S^2$ 是 $M$ 中未来集，度量 $C^0$ 延拓到闭包，$\int\sup(|\chi|)dV$、$\int\sup(|\underline\chi|+|\underline\omega|)dU$ 有限，其余系数有界；$N_B$ 在 $V=0,U<0$（及镜像）处局部属于 $N_R$（$N_L$）型；
- (D3) 两支视界上 (6.1) 型爆破对每个正测度生成元集成立。

**则对一切 $p>1$，$(M,g)$ 没有未来边界非空的 $C^0\cap W^{1,p}_{loc}$ 延拓。**

*证明.* 设 $\tilde p\in\partial^+\iota(M)$，取边界图卡和 $c_0$。
(1) $c_0\subset$ 外区 $\mathcal E$（过去集）。如引理 3.1，取 $\mathcal U$ 中从 $a=c_0(-r)$ 到 $c_0(s)$ 的极大测地线 $\zeta_s\subset\mathcal E$，令 $s\to0$ 取极限曲线 $\zeta$（$a$ 到 $\tilde p$）。长度上半连续给出 $L(\zeta)\ge(1-C\delta)r$。$\zeta$ 在 $\iota(M)$ 内的首段是因果极大测地线；离开 $\iota(M)$ 后只能停在无时图像上，那里 $|\vec x'|\ge1-C\delta$ a.e.，由 $\int|\vec x'|^2\le C\delta r$ 其高度占比 $\le C\delta$，故首段长度为正，是类时测地线，未来不可延、长度有限（$\zeta$ 离开后不会再回到 $\iota(M)$：若 $w\in\partial$ 在 $\zeta$ 上先于 $y\in\iota(M)$，则逼近点 $w_n\in J^+_M(a)\cap J_M^-(y')$，$y'\gg y$，该集紧，$w\in\iota(M)$，矛盾），且由 $\zeta(\tau)\ll\zeta(\tau')\in\overline{\mathcal E}$ 知含于 $\mathcal E$。与 (D1) 矛盾。
(2) $c_0$ 止于 $\{V=0,U<0\}$ 或镜像：定理 A 的 (2.2)（相应 $\alpha$ 上界并入 (D2)）与 (D3) 矛盾。
(3) $c_0$ 止于分歧球 $U=V=0$。$c_0(s)$ 的未来含于 $N_B$，故邻近的 $c_{\vec x}$ 末段皆在 $N_B$ 中；由 (2) 它们都止于分歧球。引理 4.1 的证明中多出的项 $\underline\chi_{AB}X^AY^B$、$\underline\omega X^3$ 由 $C|\underline\chi|X^3Z$、$|\underline\omega|X^3Z$ 控制，$\int\sup(|\underline\chi|+|\underline\omega|)X^3ds<\infty$，结论照旧。取 $E_R$，$|E_R|>0$，高 $h$ 的层体积 $\ge ch|E_R|$，但含于 $\{|U|,|V|\le CRh\}$，体积 $\le C_Rh^2$，矛盾。$\blacksquare$

(D1) 在小扰动下由 Kerr 外区稳定性类结果预期；(D2) 的分歧球部分即 1710.01722 Theorem 3，文中标为 in preparation；(D3) 需要 (4.3)–(4.5) 型下界。三者本稿都**没有**证明。对 $|a|\ll M$，外区稳定性已有文献，2603.17911 §4.5 把它与 1710.01722 接起来，余下的条件是分歧球部分和 Price 型主项渐近（定理 B′ 的输入）。

---

## 7A. 命题 G：类空方向上的 I 型边界点（针对缺口第 2 项的局部结果）

设 $(M,g)$ 光滑、整体双曲，$\tau(q)$ 为从 $q$ 出发的未来类时曲线长度的上确界。称 $q$ 为 *$(r_1,r_2,K,k)$-I 型*，若 $\tau(q)<\infty$ 且存在 $q$ 处单位正交标架 $F$，使 $z\mapsto\exp_q(\tau(q)z^\mu F_\mu)$ 在 $|z|<r_2$ 上是到像的微分同胚，并且
(i) $\tau(q)^{-2}g$ 在 $z$ 坐标中的分量的 $C^3$ 范数 $\le K$ 且与 $\eta$ 相差 $\le\frac1{100}$；(ii) $|\mathrm{Riem}|_F(q)\ge k\,\tau(q)^{-2}$；(iii) $|z_1|,|z_2|<r_1$ 时 $J^+_M(z_1)\cap J^-_M(z_2)$ 含于 $|z|<r_2$ 的像。
（对非平坦 Kasner 时空，由标度齐性，所有点对同一组常数满足此条件。）

**命题 G.** 设 $\iota$ 为 $C^0$ 延拓，$\tilde p\in\partial^+\iota(M)$，边界图卡中 $\tilde g(0)=\eta$，且存在 $\varepsilon>0$ 使 $f(\vec x)\le(1-\varepsilon)|\vec x|$（$\vec x$ 近 0）。则对任意固定 $(r_1,r_2,K,k)$，$s$ 充分近 0 时 $c_0(s)$ 不是 $(r_1,r_2,K,k)$-I 型。（不需要 $W^{1,p}$，也不需要场方程。）

*证明.* 设沿 $h_j\to0$，$q_j=(-h_j,0)$ 是 I 型。
*(1) 尺度.* 图卡中因果曲线斜率 $\le1+o(1)$，故 $J_M^+(q_j)$ 中的点满足 $-h_j+(1-o(1))|\vec x|\le x_0<(1-\varepsilon)|\vec x|$，于是 $|\vec x|\le2h_j/\varepsilon$，即 $J^+_M(q_j)$ 含于大小 $C_\varepsilon h_j$ 的盒中。所以 $(1-o(1))h_j\le\tau(q_j)\le C_\varepsilon'h_j$。取子列 $\tau(q_j)/h_j\to\theta>0$，令 $y=x/\tau(q_j)$；$\tau^{-2}g$ 在 $y$ 坐标中的分量在 $|y|\le C$ 上一致趋于 $\eta$。
*(2) 时间间隔.* 对 $J_M^+(q_j)$ 中 $A\le B$，$d_j(A,B)$（$\tau^{-2}g$ 的时间间隔）与 $|B-A|_\eta:=\sqrt{-\eta(B-A,B-A)}$ 之差一致趋于 0：上界因所有因果曲线都在盒中；下界因 $B-A$ 类时时，$A$ 到 $B$ 的直线段在 $B$ 的过去，由图像无时性它在 $\iota(M)$ 中。
*(3) 极限.* 由 (i)，取子列，$z$ 坐标中的度量在 $C^2$ 中趋于 $G$，$\mathrm{Riem}_G(0)\ne0$，故 $G$ 在 0 附近不平坦。取 $I^+(0)$ 中靠近 0 的小凸开集 $\Omega\subset\{|z|<r_1\}$，$\Omega\subset\{\mathrm{Riem}_G\neq0\}$。由 (iii)，$\Omega$ 中点对的 $d_j$ 只由 $|z|<r_2$ 内的曲线决定，故 $d_j\to d_G$（在因果点对上一致）。
*(4) 等度连续.* 设 $\Phi_j:\Omega\to\{|y|\le C\}$ 为坐标变换。取 $a=z-\epsilon e_0$, $b=z+\epsilon e_0$, $e=a+re_0$，$r$ 固定，$\epsilon\to0$，记像为 $A,B,E$。若 $|B-A|\not\to0$（沿某列 $j\to\infty,\epsilon\to0$），取极限：$d(a,b)\le C\epsilon$ 使 $n=\lim(B-A)$ 为非零未来类光向量；$v=\lim(E-B)$ 类时，因 $d(b,e)\ge cr$；又 $d(a,e)-d(b,e)\le C\epsilon$ 给出 $|n+v|_\eta=|v|_\eta$。但 $|n+v|^2_\eta=|v|^2_\eta-2\eta(n,v)>|v|_\eta^2$，矛盾。所以 $|B-A|\le\omega(\epsilon)$。$|z'-z|\le\epsilon/4$ 时 $z'\in J(a,b)$，像落在 $A,B$ 之间的因果菱形中，故 $|\Phi_j(z')-\Phi_j(z)|\le2\omega(\epsilon)+o(1)$。
*(5) 平坦性.* 取子列 $\Phi_j\to\Phi$ 一致，$\Phi$ 连续，且 $z_1\le z_2$ 时 $|\Phi(z_2)-\Phi(z_1)|_\eta=d_G(z_1,z_2)$。设 $S$ 为 $\Phi(\Omega')$（$\Omega'\subset\Omega$ 小开集）的仿射包，取维数最小的 $\Omega'$，则对其任何更小开子集仿射包仍为 $S$。固定 $z_*\in\Omega'$，在 $I^-(z_*)\cap\Omega'$ 中取有限个 $p_i$ 使 $\Phi(p_i)$ 张成 $S$。对 $z$ 近 $z_*$，$d_G(p_i,z)^2-d_G(p_0,z)^2$ 光滑，且等于 $2\eta(\Phi(p_i)-\Phi(p_0),\Phi(z))$ 加常数。所以 $\Phi$ 模去 $\eta|_S$ 的根后光滑，记为 $\bar\Phi$。由 $d_G(z,z+sv)=s\sqrt{-G(v,v)}+O(s^2)$ 得 $G(v,v)=\eta(d\bar\Phi v,d\bar\Phi v)$ 对一切类时 $v$ 成立，从而 $G=\bar\Phi^*\eta$。$G$ 非退化，故 $\dim S=4$，$\bar\Phi=\Phi$ 是局部微分同胚，$G$ 在 $z_*$ 附近平坦。这与 $\Omega\subset\{\mathrm{Riem}_G\ne0\}$ 矛盾。（$G$ 只是 $C^{2,\alpha}$，上面的"光滑"读作 $C^1$ 即可：$C^1$ 等距保持曲率。）$\blacksquare$

**推论.** 若对 a.e. $\vec x$，$c_{\vec x}$ 末段由 I 型点组成（常数可依赖 $\vec x$），则在 a.e. $\vec x$ 处 $f$ 可微且图像的切平面对 $\tilde g$ 是类光的。（$f$ 是 Lipschitz 的，a.e. 可微；图像无时，故切平面不是类时的；若切平面类空，在该点作线性坐标变换后命题 G 的证明适用，只需把竖线换成一条固定的类时直线。）所以 I 型边界若能被 $C^0$ 越过，只能以几乎处处类光的方式。

*意义与限度.* 它说明缺口第 2 项中"类空且标度不变地爆破"的边界点即使在 $C^0$ 类中也不可越过。它**没有**处理：(a) 图像在 $\tilde p$ 处切于类光方向的点；(b) 曲率爆破慢于 $\tau^{-2}$、尺度退化或 BKL 型振荡而常数不一致的点；(c) 一般大初值的边界是否属于以上哪一类。Schwarzschild 的 $C^0$ 不可延拓（Sbierski）是已知的更强结果，因为它不预设类空性；含负指数的 Kasner 也已有无条件的结果（Miethke 2408.05257，只看了摘要）。检索一次未见命题 G 这种判据的陈述，但没有做充分查新。

---

## 8. 引用的公开定理
| 引用 | 用途 | 已核对的假设 |
|---|---|---|
| Sbierski 边界图卡（2409.18838 Prop. 1.3） | 图卡、$f$ Lipschitz、无时 | 只需 $\tilde g\in C^0$、$M$ 整体双曲、$\tilde p\in\partial^+$（据 25620798 的文献表，该文已刊 Invent. Math. 243 (2026)） |
| 2409.18838 Lemma 3.1 | Lorentz 变换由时向量内积控制 | 纯代数 |
| 1710.01722 Thm 16.14, 17.1 | (N1)、量级 | 紧 $u$ 区间；已发表（Ann. of Math. 202(2), 2025） |
| 2603.17911 Thm 4.5.1, 4.6.4, (4.4.3), (9.1.5), (9.2.17)–(9.2.36) | 定理 B′ | $0<|a|<M$，$\varepsilon$ 小，$\mathcal A$ 上主项渐近，预印本 |
| 1311.4970 Thm 2, 3, 5，(17),(18),(58) | 定理 E | $f_i$ 递减、$f_i^{-2}$ 可积、$\epsilon$ 小；已发表（JAMS 2018） |
| 2604.04877 Thm 4.35, Prop. 4.40, 6.56, 8.45, 8.54, §7.4, §8.1–8.2 | (N2),(N3),(6.1) | 需 (4.1)–(4.6)，$q\ge7$，次极端且 $a\ne0$，预印本 |

### 8.1 最接近的先行工作（均为公开页面与 PDF，已读陈述，未复核证明）
| 来源 | 陈述 | 与本稿的关系 |
|---|---|---|
| OpenAI, *Generic Future Inextendibility with Square-Integrable Connection Near a Fixed Kerr Spacetime*, 2026-09-23（github.com/openai/math） | 固定 $M>0$, $0<|a|<M$，双端 Kerr 桥数据的 $p_{10}$ 小邻域内，MGHD 有未来 $C^0\cap W^{1,2}_{loc}$ 延拓的光滑真空数据在加权光滑拓扑下为贫集 | 覆盖原猜想在 Kerr 附近的 $p=2$ 情形，强于本稿的条件性定理 D。不含大初值、单端、$a=0$、极端 |
| Y. Li, Zenodo 25110872, 2026-12-12 | Luk 2018 时空，逐生成元 $\int|\hat\chi|^p=\infty$（$1<p\le2$，两侧），无未来 $C^0\cap W^{1,p}_{loc}$ 延拓 | 先于定理 E。其假设是逐生成元发散，弱于定理 E 的剖面下界；方法不同（光学能量转移） |
| Y. Li, Zenodo 25243096, 2026-12-15 | Rosen 平面波的 Sobolev 谱；因果可达而非类时可达的边界点 | 与注 1 的角延拓问题相关 |
| Y. Li, Zenodo 25084916, 2026-12-11 | 双端球对称 Einstein–Maxwell–标量场，谱恰为 $\{1\}$，延拓不设对称 | 非真空 |
| Iarochkin–Mamleev–Solganik–Yurov, Zenodo 25620798, 2026-12-25 | Luk–Sbierski 时空，任意端点（连续曲线可达，含 2604.04877 的写法），无 $L^p$ 联络，$p>1$；另在对事件视界尾项的附加条件下给出 $L\log^ML$ 的精确门槛；全部以其列出的 (F1)–(F12) 为条件 | 先于并强于定理 B；A″ 是同类判据用于别的时空类（端点概念更宽，利用 $u\to-\infty$ 排除角延拓）。其 Theorem 3.1（边界局部同胚于 $\{v=0\}$）在其假设下也蕴含本稿命题 C；同轮 C 席引理 2 是局部块上的同类结论。命题 C 因此不主张优先权 |
| Iarochkin–Mamleev–Solganik–Yurov, Zenodo 25630230, 2026-12-25 | 含 Taub 足迹、可光滑延拓的真空数据集：在 $C^\infty_{loc}$（非紧）与 $W^{2,q}\times W^{1,q}$（$q<\frac32$）中于无 KID 数据附近稠密；在 $C^\infty_{loc}$ 中贫乏；紧流形上对一致收敛闭 | 与延拓判据无重叠，但约束原猜想中"泛型"的含义：在这些弱拓扑中不能取"开稠密"，只能取剩余集，或改用控制无穷远的强拓扑 |
| A. A. A. M. Alneel, Zenodo 21706736、21706748, 2026-07-30 | 摘要自称证明一般渐近平坦真空泛型数据的强、弱宇宙监督，含 $C^0$ 不可延拓 | **不采信**。其 Lemma 2.2 把 Riemann–Penrose 不等式写成 $R_{AH}\ge2M_{ADM}$，方向相反（正确的是 $R\le2M$），而弱监督部分全靠它；$C^0$ 不可延拓的结论也与 1710.01722 的 $C^0$ 稳定性不合。21706748 全文 3 页已读，21706736 只看了摘要 |
| Cameron–Sbierski 2609.05167；Sbierski 2409.18838 | 强球对称的 $L^s$；无对称 Lipschitz | 前身 |

### 8.2 命题 F（条件性：Kerr 附近泛型数据，一切 $p>1$）
**命题 F.** 假定上表 OpenAI 预印本（下称 [O]）的 Prop. 2.2、2.3、Lemma 2.4、Prop. 4.1、Thm 5.1、Prop. 6.1–6.3 成立，并且其中振幅 $A_T=e^{-\varpi T}$ 的 $\varpi=\eta/4$ 可换成任意 $\varpi\in(0,\eta/4]$。则在 [O] Theorem 1.2 的同一邻域 $\mathcal U_\varepsilon$ 中，存在剩余集，其中每个数据的 MGHD 对**一切** $p>1$ 都没有未来 $C^0\cap W^{1,p}_{loc}$ 延拓。

*证明（只写需要改动处）.* 固定 $1<p\le2$，$\vartheta_p=1-\frac1p$。
(i) [O] Lemma 3.3、Prop. 3.4 只用 $\tilde\Gamma\in L^1$，照旧给出正测度的有限寿命测地线族。Definition 3.5 中把图卡的 $L^2$ 界换成 $L^p$ 界，得可数检验族 $\mathcal E_p(O,B)$。
(ii) [O] (7.16) 对 $|\Gamma_c|^p$ 同样成立，故 $\int I_e^p\,d\mu_T\le C/r$，$r=e^{-\eta T}$。取 $R_T=r^{-1/p-\vartheta_p/8}$，例外集测度 $\le Cr^{p\vartheta_p/8}\to0$。
(iii) 取 $l_T=r^{\vartheta_p/4}$，$\varpi=\eta\vartheta_p/4\le\eta/8$，即 $A_T=r^{\vartheta_p/4}$。停止条件 $l r R_T\le Cr^{\vartheta_p}\to0$，环路不离开图卡。环路和乐 $|H-\mathrm{Id}|\le Cl_TrR_T$，二次系数
$$|D|\le Cl_T^{-1}rR_T+Q_Tl_T^{16}=Cr^{5\vartheta_p/8}+Q_Tr^{4\vartheta_p}=o(A_T).$$
(iv) 与 [O] Thm 7.4 相同：两份可延拓数据在匹配状态上曲率块之差 $>A_T$，矛盾，所以 $\mathcal E_p(O,B)$ 无处稠密。
(v) 对 $p_n=1+\frac1n$ 取可数并；$W^{1,p}_{loc}\subset W^{1,p_n}_{loc}$（$p\ge p_n$）给出一切 $p>1$。$\square$

*关于 $\varpi$ 可变的依据与未核处.* 我读了 [O] §4–§7 中出现振幅的估计：(4.8)–(4.13)、(4.23)、(5.8)、(5.29)、(5.49)、(6.7) 的误差都是 $A_T^2e^{\kappa T}$ 型，损失 $\kappa$、频率指数 $\nu$、支集容差都在 $\varpi$ 之后取小；没有出现 $A_T^2/a$ 或 $\varpi$ 的正下界。信号 (6.4) 是 $A_T\omega^2e^{-o(T)}\gg A_T$，与 $\varpi$ 无关。(PDF 转文本丢失了部分希腊字母，$\varpi,\eta,\nu$ 的对应是按上下文还原的。)00:02 再核：[O] §1.2 的来源表写明，外区与入口准备对每个固定的正振幅指数都成立；只有内区比较 Thm 5.1 写成固定的 $\eta/4$。内区证明的闭合只要 $e^{-(2-2\kappa)\varpi T}$ 型的二次误差、$2(1-\vartheta)>1+c_1$（其 (5.50)）和自举尺度 $A_T^{1/2}$，各容差都在 $\varpi$ 给定之后选取，换成更小的 $\varpi$ 后同样可选。看不出障碍，但没有逐行复核 [O] 及其两篇伴随稿，故命题 F 只作条件性结论。

*方法的边界.* $p=1$ 时 $\vartheta_p=0$，和乐没有 $r$ 的幂次增益，论证失效，这与 $p=1$ 时结论为假相符。它也不能直接给出 $L\log^ML$ 型端点：对数增益只是 $T^{-M}$，而构造中的损失是 $e^{\kappa T}$。

### 8.3 与同轮其他席的交叉核对（23:54:19 之后才读；上面的定理均在此前写成）
- **B 席定理 D/G 的"零测"可加强。** 本稿命题 C 说：若 $\tilde p\in\partial^+\iota(M)$ 是经 $\mathcal{CH}_N$ 到达的，则边界图卡中 $\tilde p$ 附近**一切**竖线都止于 $\mathcal{CH}_N$。所以"经 $\mathcal{CH}_N$ 到达的边界点在每个图卡中零测"立即推出"没有这样的边界点"。在 (N1),(N2),(N4) 下，B 席定理 G 的结论因此可写成：剩余集中的数据没有越过 $\mathcal{CH}^+\cap\{u<u_f\}$ 的 $C^0\cap W^{1,p}_{loc}$ 延拓（§1 意义）。B 席命题 E 的平面波例子与此不矛盾，那里的极限点不在 $\partial^+$ 中。
- B 席其后（B.md §7″.5 末）独立逐步核对了命题 C，未发现错误，并据此写出同样的加强（其推论 G⁺）。命题 F 所得的 $p>1$，B 席另有一条用单条生成元剪切的条件性证明（其推论 G3，需要额外假设 (O4)）。
- **E 席定理 5（23:57:51 所读版本）** 要求端点也类时，即 $\tilde p\in\partial^+$，与本稿命题 C 加定理 A 的结论一致，方法不同。我 23:54 读到的较早写法没有这个限制，那种写法会被角延拓反驳；E 席已自行改正，两席现在没有冲突。
- **命题 F 的指数由 E 席独立重算过**（E.md §5.4 末：例外集测度 $r^{p\vartheta/8}$、和乐误差 $r^{5\vartheta/8}\ll r^{\vartheta/4}$），结论一致；振幅指数可取任意小这一点，两席都只是没有看到下界，并未证明。
- **命题 G 与 C 席定理 K、D 席命题 6 重叠。** 对精确 Kasner，$\mathrm{vol}\{\tau\le\delta\}\sim\delta^2=o(\delta)$，而类空图像下方厚 $\delta$ 的层体积 $\ge c\delta$，两行即得类空点不可越过，比命题 G 简单。命题 G 的不同之处只在于不要求体积退化，而要求标度一致的非平坦有界几何。C 席定理 K 的动量估计 $\Lambda\le C_zL(t)$、剩余固有时下界与终端带体积比较，我逐步核过，未发现错误。
- **D 席定理 N** 若成立，则在它的弱权拓扑下，把缺口第 2 项缩小到"局部"边界点（过去与 $\Sigma$ 的交相对紧）。其几何输入定理 B 的步骤 1–3（面积凹性、等周两分支、$K^{\sum(3/4)^m}$ 迭代）我逐步核过，未发现错误；§6 的定理 N 只通读，另核了引理 P1 中脉冲的 Morrey、加权 $L^2$ 与二阶项标度（$N^2\lesssim t^{2q_1}e_0$，$t^qe_0$），其余没有逐式复核，不作担保。
  *与命题 C 合用（条件性推论）*：设 $N$ 满足 (N1),(N2),(N4)，且 $\mathcal{CH}_N$ 的每个点的时序过去与 $\Sigma$ 之交都不是相对紧的（D 席意义下的"可见"；邻近 $i^+$ 的 $\mathcal{CH}^+\cap\{u<u_f\}$ 属于此类）。若 D 席定理 N 成立，则在其空间 $\mathscr D$ 中存在剩余集，其中每个数据的 MGHD 都没有越过任何这种 $\mathcal{CH}_N$ 的 $C^0\cap W^{1,2}_{loc}$ 延拓。理由：命题 C 说，若越过一点，则边界图中一个非空开集的点都经 $\mathcal{CH}_N$ 到达，因而都可见，其三维测度为正，与定理 N 的"可见点零测"矛盾。这里不需要接近 Kerr，也不需要剪切下界；代价是拓扑较弱（无穷远处不控制高阶导数；D 席自己也写明，不应把它当作常用加权光滑拓扑下猜想的回答），且定理 N 未经独立复核。
- 除 §8.4 的命题 H（明写为依赖 B 席论证）外，本稿没有使用其他席的任何结论。

### 8.4 命题 H（条件性：视界特征数据泛型，$L\log^ML$ 端点；用到 B 席的论证，23:59 写）
记号按 B.md：$\mathfrak X_{q_0}$ 为 B 席 §2 的事件视界特征数据空间，其拓扑的半范只含权指数 $q<q_0$，而导数阶任意。

**命题 H.** 假定 B 席定理 D 的步骤 1–5 与定理 G 的脉冲展开 (12) 成立。则存在只依赖 $q_0$ 的 $M_*$，使对 $M>M_*$ 有剩余集 $\mathcal G_M\subset\mathfrak X_{q_0}$：$x\in\mathcal G_M$ 的发展没有 $\tilde g\in C^0$、$\tilde\Gamma\in L(\log^+L)^M_{loc}$ 且越过 $\mathcal{CH}^+\cap\{u<u_f\}$ 的延拓（"越过"按本稿 §1）。

*证明.* 记 $w(V)=(\log\frac1{|V|})^M$，$\mathsf G$ 为延拓图卡中的联络大小。
*(i) 判据的对数版.* 如 5.4″，$\int\!\!\int w\,\mathsf G1_Q<\infty$。B 席步骤 1、3、4 只用 $\mathsf G\in L^1$；步骤 2 用 Hölder 处改用 $\int_{|V|\le CLd}\mathsf G\to0$（$d\to0$）与 Chebyshev。步骤 3 右端 $O(1+\mathsf G1_Q)$ 对权 $w$ 可积。把 $\mathfrak m^V$ 换成极限 $\mathfrak m^0$ 的误差，用 $|\chi|=\mathsf X/|V|$、$dV/|V|\sim dv$ 换序得
$$\int w\,\frac{\sup\mathsf X}{|V|}\int_V^0\!\!\int_K(1+\mathsf G1_Q)\,dV'dV\le C\int\!\!\int_K(1+\mathsf G1_Q)(V')\Big[\int^{v(V')}v^M\sup\mathsf X\,dv\Big]\le C\|\sup\mathsf X\|_{L^1_v}\int\!\!\int_K w\,(1+\mathsf G1_Q)<\infty .$$
所以若越过的边界点有正测度，则存在紧盒 $K$ 与 $0\ne\mathfrak m\in L^\infty(K)$，使
$$\sup_{\|\varrho\|_{C^1_c(K)}\le1}\int w(V)\Big|\int_K\varrho\big(\bar s_*\mathfrak m+\tfrac12\mathrm{tr}\chi_*\overline{\mathfrak m}\big)\Big|dV<\infty .$$
*(ii) 贫乏性.* 以此式左端 $\le n$ 代替 B 席 (11) 定义坏集，闭性仍由弱* 紧性与 Fatou 引理得到。设坏集含开集 $\mathcal O$，取 $x_0,x_R$ 如 B 席定理 G，脉冲宽 $w_0=w_0(n)$ 固定，振幅 $\delta=R^{-M_0}$。因宽度固定、半范的权指数 $<q_0$，$x_R-x_0$ 在每个半范下为 $O(R^{C(q_0)}\delta)$，幂次 $C(q_0)$ 与导数阶无关（常数可依赖阶数）：横截导数沿视界满足 $\mathcal L_X\Xi+j\kappa_+\Xi=\cdots$，$j\ge1$ 时源为窄脉冲则响应随后指数衰减，只有有限个 $j\le0$ 的量要从无穷积分并可能损失 $R$ 的幂次。这一点未逐阶写出。所以只依赖 $q_0$ 的某个 $M_0$ 就使 $x_R\in\mathcal O$（$R$ 大），并使二次误差 $\delta^2R^{C}\ll\delta$。于是坏集定义给 $|\int\psi(v-R)\mathcal A\,dv|\le C_nR^{-M}$，(12) 给下界 $c_n\delta=c_nR^{-M_0}$。$M>M_*:=M_0$ 时矛盾。
*(iii)* 由命题 C，"零测"升级为"没有"。$\blacksquare$

*说明.* (a) $M_*$ 没有定量。量级上，定宽脉冲在权 $v^q$ 下的半范平方为 $R^{q}\delta^2$，$q<q_0$，故拓扑只要求 $M_0\ge q_0/2$；若 (12) 的二次误差损失 $R^C$ 满足 $C<q_0/2$，则可取 $M_*=q_0/2$。这个 $C$ 没有核算，所以只是预期。论证在权指数无上界的拓扑（例如 $C^\infty$ 加一切多项式权）中失效，因为那时 $M_0$ 随 $\mathcal O$ 增大。(b) $M$ 不能任意小：$\mathfrak X_{q_0}$ 中剪切满足 $\int v^{q-2}\mathsf X^2dv<\infty$，故 $M<(q_0-3)/2$ 时 $\int v^M\mathsf Xdv<\infty$，参考延拓的剪切分量已属于该类；若其余联络分量也可积（未核对），真正的门槛就不低于 $(q_0-3)/2$。（预期，未证：改用 $\sim R^{1-o(1)}$ 个间隔 $\gg\log R$ 的脉冲组成的脉冲串，半范条件变成 $R^{1+q}\delta^2\to0$，而坏集条件与 $\sum_j|\int\psi_j\mathcal A|\gtrsim R^{1-o(1)}\delta$ 比较，应得 $M>(q_0-1)/2$ 即可。这要求各脉冲的线性误差不累积，即 (12) 对脉冲串成立，我没有验证。）**与已有门槛对照（00:07 核对）**：Iarochkin 等 Zenodo 25620798 Theorem 1.3 对 Luk–Sbierski 类的单个时空给出可容许的 $M$ 上界 $q/2$，附加尾项上界时精确门槛为 $a=(q-1)/2$；上面单脉冲的 $q_0/2$ 与脉冲串预期的 $(q_0-1)/2$ 恰与之相合。该文以 $\int s^q|h|^2ds=\infty$ 型假设处理单个时空，命题 H 则不设下界而给剩余集。(c) 该空间是视界数据，不是 Cauchy 数据；与原命题的泛型性仍隔着缺口第 1 项。(d) B 席 (12) 我只通读过，没有逐式复核，所以列为条件性。

## 9. 首个实质缺口（离原命题）
1. **泛型性**：本稿没有证明泛型 Cauchy 初值会在视界上给出 (4.2)–(4.5)。Kerr 附近的双端情形由 OpenAI 预印本用另一条路线（波包加 Baire 纲）宣称解决（$p=2$，未经评审），不需要 Price 型下界。
2. **边界其余部分**：对任意大初值及单端坍缩，$u\ge u_f$ 之后的内区边界（类空奇性、可能的局部裸奇性、视界尾端）没有描述，也没有 $C^0\cap W^{1,2}$ 排除。定理 A、B 只覆盖邻近 $i^+$ 的 $\mathcal{CH}^+\cap\{u<u_f\}$。
3. 外区完备性（弱宇宙监督型输入）对大初值未知。

补充第 2 项的困难：即使边界点处图像是类空的，也不能用"MGHD 极大性加局部适定性"排除延拓。$C^0\cap W^{1,2}_{loc}$ 度量在类空切片上至多给出 $H^1\times L^2$ 级数据，低于现有真空方程局部适定性所需的 $H^2$ 级（有界 $L^2$ 曲率），所以那里需要另一种爆破输入。命题 G 在曲率标度不变地爆破时提供了这种输入，其余情形仍空缺。

为什么 [O] 的波包加 Baire 纲路线不能直接搬到大初值：它在 Cauchy 视界处靠蓝移因子 $r^{-1}=e^{\eta T}$ 把 $C^\infty$ 小扰动放大成与 $W^{1,p}$ 不相容的平均和乐。对一般初值，若延拓边界点附近没有已知的蓝移或曲率放大机制，小扰动在那里可以仍然可延，论证没有输入。缺的正是"任意 $C^0\cap W^{1,2}_{loc}$ 可延边界点附近，某个开稠密扰动族必产生不可积联络"这一条。对从无穷远可见的边界点，同轮 D 席的定理 B、N 给出了一个候选（无限长零生成元上的自动蓝移加短脉冲，弱权拓扑；定理 B 的主要步骤我核过，定理 N 只通读）；对过去与 $\Sigma$ 的交相对紧的局部边界点，我不知道任何候选证明。

局部裸奇性的部分对拓扑敏感：在球对称 Einstein–标量场模型中，2605.16235（只读了摘要与引言）宣称连续自相似裸奇性在与背景同正则性的局部 Hölder 拓扑中非线性稳定，而 Christodoulou 1999 的不稳定性用更粗糙的扰动。所以单端坍缩中即使要排除这类边界，也只能指望光滑初值加剩余集意义下的泛型性，真空中没有对应定理。

通往原命题的首个实质缺口是第 2 项（离开固定 Kerr 邻域）。

## 10. 未核实项
- 2604.04877、2603.17911 是预印本，本稿把其定理当黑箱；(8.52) 后的误差估计 I、II 只按原文陈述使用。B 席指出 2604.04877 v1 的 Lemma 8.55 按印刷陈述为假（$f=v^{-1}\ell(y)$，$\int_K\ell=0$）；我对照原文 p.126 核过，反例成立。该文 Lipschitz 结论用到此引理，本稿的定理 B 不用，只用 Theorem 8.47 的强 $L^2$ 爆破与 Prop. 8.54。
- 联络表（$\nabla_4e_4=0$，$\nabla_4E_A$ 仅有 $e_4$ 及球面分量，$\eta+\underline\eta=\partial\log\Omega^2$ 等）用 sympy 对一般双零度量核过；其余为手工推导。

- 数值旁证（非证明）：在 $\gamma'\sim1/(|V|\log^2|V|)$ 的平面波型度量上，类时测地线的 $\log Y^3$ 变差不超过 $4\int|\chi|dV$ 且与 boost 无关，与引理 3.1 一致；$X'=-\lambda X-f$，$f\sim v^{-6}$ 的模型中 $\int v^{M+6}X^2dv$ 的二进增量在 $M=5$ 附近由减转增，与 A″ 的 $M\ge5+12/N$ 相容。含二次项 $X\!\cdot\!X$ 的 $2\times2$ 张量模型（积分到 $v=2560$）给出同样结果：$v^6|X|\to1.16$（线性预测 $1.159$），二进增量在 $M=4.5$ 递减、$M=5$ 趋于常数、$M=5.5$ 递增。
- **尺度自检**：若 $|\chi|\sim|V|^{-a}$, $a<1$，参考延拓属于 $W^{1,p}$ ($p<1/a$)，而 (2.1) 对小 $\kappa$ 成立，相容；若 $|\chi|\sim|V|^{-1}\log^{-2}$，(2.1) 对一切 $\kappa>0$ 发散，与 2609.05167 球对称判据 $\int|\partial_vr|^s=\infty$ 一致。
- **优先权检索**：arXiv API 六次（最后一次 00:07）、Zenodo API 六次（最后一次 00:01）、网页搜索九次。命中见 §8.1。前四次 arXiv 与网页检索未命中 Zenodo 与 OpenAI 的稿件，说明只查 arXiv 不够。Li 的三篇稿件其实就在本目录 refs/hex_*（hexagon 2612.01235、2612.01346、2612.02652）里，我直到 23:48 才打开；之前的证明没有用到它们。
- §8.1 各稿只读了陈述与部分证明，没有复核其正确性。
- 命题 H 写于 23:59，只自查一遍；其输入（B 席定理 D 步骤 1–5、定理 G 的 (12)）未逐式复核，$M_*$ 未定量。
- 00:03 核对 openai/math 仓库当前目录（最近更新 2026-12-20）：宇宙监督仍只有第 264 项，即固定次极端旋转 Kerr 双端桥附近的 $C^2$、$C^1$、$C^0\cap W^{1,2}_{loc}$ 三稿；目录中未见大初值、单端坍缩或 $p<2$ 的稿件。
- 23:57 补查：Gunara 2610.35012（2026-10-26）证明完整 Kerr 时空（含环奇点的解析延拓）的 $C^0$ 不可延拓，障碍在环奇点，不涉及 MGHD 越过 Cauchy 视界，与本题不冲突；只读了摘要与定理陈述。
- 00:08 补查 arXiv：2612.31023（2026-12-18）对 $S^3$-Gowdy 真空时空证明剩余集意义下的 $C^2$ 强宇宙监督，有对称性、紧切片、门槛为 $C^2$，不覆盖本题；只看了定理 1.1 附近。另四组检索式未见新的 $C^0\cap W^{1,p}$ 结果。

## 11. 试过并放弃的路线
- *先证过渡映射一致有界*：对 $L^p$ 联络不成立。Fubini 只给 a.e. 竖线的有限界，坏线可以稠密；$\log|\Lambda|$ 型尖点与 $C^0\cap W^{1,p}$ 相容。改用权 $Q^{-3}$ 后不需要。
- *取边界极限 $\Lambda_0(u,\theta)$ 再与 $\hat\chi$ 配对*：$\Lambda_0$ 至多约 $H^{1/2-}$，配对恰好临界，不能直接收尾。改用双时刻 $B(V,V')$ 与二进求和，绕开极限的正则性。
- *直接用曲率积分 (4.39)*：其中 $\int\mathrm{tr}\chi\,\hat\chi$ 不是 $L^2_V$，须先有 (5.5) 的改进。
- *把结论写成"测地线在 $\tilde M$ 中无极限"*：被 2511.13422 的角延拓机制挡住（见 §6 注 1），故改用标准的 $\partial^+$。
- *用无穷/一致正体积排除角延拓型极限点（$\tilde p\notin\partial^+$）*：1+1 维可行（2511.13422 Prop. 4.4）；3+1 维中图卡竖线对应的过去曲线可以贴近 $J^-(p)$ 边界上带角动量的类光生成元，因果菱形体积按 $L^4$ 缩小，不产生矛盾。未完成，故只留引理 6.4 的部分结论。
- *用体积或拓扑排除单点穿越*：能量计数在 $p<4$ 时允许孤立的无穷 boost；改用引理 3.1 的测地近仿射性后得到解决。
