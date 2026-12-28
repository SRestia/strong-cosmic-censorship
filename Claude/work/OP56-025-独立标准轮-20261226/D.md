# 研究席 D：任意渐近平坦初值的自动蓝移与"可见边界"的 $H^1$ 不可延拓

## 0. 时间记录
- 准备始 2026-12-26 23:03:11；主攻始 2026-12-26 23:06:30；主攻止 2026-12-27 00:06:34；有效 60.0 分钟（边推导边写稿，写稿时间没有分开计，已含在内）
- 异常：无工具中断；其间发生过两次上下文自动压缩（23:40 前后、00:00 前后），时钟未停，没有空等。
- 纪律：只用题面、refs/、公开论文与自己的推导；23:51:30（主攻满 45 分钟）之前未读其他席；23:51:54 之后读了 A、B、C、E 的部分内容。由此得到两条线索并在正文注明：OpenAI 近 Kerr 预印本（A、E；其"两个发展相减"的想法用于 §6.7），终端带体积（C §4bis，启发了 §6.6 命题 6）。

## 1. 一句话结论
没有证明或否定原猜想。得到下列不假定对称、接近 Kerr 或次极端性的结果。定理 B、L 对**全体**光滑完备渐近平坦真空初值成立；定理 N 对一个明确空间中的**泛型**初值成立，其证明最长，依赖两条技术引理 P1、P2（已给出证明，未经第二人审）。

- **定理 N（非线性，贫乏性）**：在一个明确写出的完备可分度量初值空间 $\mathscr D$（紧集上 $C^\infty$，无穷远处只用能量型/Morrey 型弱权范数）中，除一个贫乏集外，$(M,g)$ 的任何 $C^0\cap W^{1,2}_{loc}$ 延拓（恰为原题门槛）的边界几乎处处由**局部**点组成：从无穷远可见的边界点在每个边界图卡里是三维零测集。于是在 $\mathscr D$ 中原猜想等价于只涉及局部边界点的命题 (LOC)，后者又由紧球初值上的一个命题推出（§6.5 推论）。证明在 §6；其中 P1、P2 用到 Mao–Oh–Tao 的锥支解算子与 Luk–Rodnianski 的低正则特征存在定理。
- **定理 L（线性，完整证明）**：对每个这样的 $(M,g)$、每个 $C^0$ 延拓、每个从无穷远可见的边界点 $p$（不需要正测度），弱权能量空间中的 generic 光滑波 $\Box_g\varphi=0$ 在 $p$ 的任何邻域都不属于 $H^1$。
- **定理 B（几何，完整证明）**：上述现象的来源。任何可见边界点邻域内都有来自半径 $\sim T$ 处的零测地线，其"频率对坐标时间的积分"$\ge c_0T$，$c_0$ 为普适常数。

- **定理 N$_S$（条件性）**：若可见边界处有指数蓝移且几何常数只有子指数增长（条件 (EB)，未对动态解验证），则定理 N 的结论在通常的加权 $C^\infty$ 拓扑下也成立，不需要 Price 律下界（§6.7）。
- **命题 6（$C^0$ 门槛，完整证明）**：局部边界点中的类空点，可由 $M$ 的内蕴体积条件 $\mathrm{vol}\{\tau\le\delta\}=o(\delta)$ 排除。于是在该条件下，(LOC) 只剩局部的**零**边界。

没有覆盖：$P\cap\Sigma$ 相对紧的边界点（局部裸奇性、单端坍缩中心发出的零边界）；以及在无穷远处控制所有导数的更强拓扑（$\mathscr D$ 的泛型初值在无穷远处高阶导数一般不衰减）。近 Kerr 双端、加权光滑拓扑的情形，另有 OpenAI 预印本（2026-09-23，未经评审）宣称解决，见 §7、§10；本稿与它互补，不替代它。

## 2. 定义与约定
**初值与发展。** $\Sigma$ 为三维流形，紧集之外是有限个渐近平坦端；$(h,K)$ 光滑、完备、满足真空约束。$(M,g)$ 为极大整体双曲发展。$\rho:\Sigma\to[0,\infty)$ 光滑真映射，在端上 $\rho=|x|$，且 $\rho\ge t_*$ 时 $\tfrac12\le|\nabla\rho|_h\le2$。记
$$B_t=\{\rho\le t\},\quad S_t=\{\rho=t\},\quad A_t=\{\rho\ge t\},\quad \nu=\nabla\rho/|\nabla\rho|.$$
**延拓。** $\iota:M\to\tilde M$ 等距开嵌入，$\tilde g$ 连续非退化，$\iota(M)\neq\tilde M$。三个门槛：(a) $C^0$ 且 $\tilde\Gamma\in L^2_{loc}$（即 $\tilde g\in C^0\cap W^{1,2}_{loc}$，原题）；(b) 单纯 $C^0$；(c) $C^2$。延拓不要求满足 Einstein 方程。不失一般性只讨论未来边界 $\partial^+M$（过去方向作时间反演）。

**边界图卡**（Sbierski，见 2409.18838 Prop. 1.3）。对 $p\in\partial^+M$ 与任意 $\varepsilon_0>0$，存在以 $p$ 为原点的图卡 $(x_0,x)$，$|\tilde g_{\mu\nu}-\eta_{\mu\nu}|\le\varepsilon_0$，及 Lipschitz 函数 $f$，$f(0)=0$，使 $\{x_0<f(x)\}\subset I^+(\Sigma,M)$，而 $\{x_0=f(x)\}\subset\partial^+M$ 是非时序的。以下 $\varepsilon_0$ 取充分小的普适常数，使图卡内因果曲线满足 $|dx/dx_0|\le1.1$；于是 $|f(x)-f(x')|\le1.1|x-x'|$。取 $b$ 小，图卡包含 $\{|x_0|,|x|\le 20b\}$，记 $V=\{x_0<f(x)\}$ 为图下区域。$V$ 在图卡内是**过去集**：从 $V$ 内点出发的过去因果曲线在图卡内不穿过图（否则与图非时序矛盾）。$V$ 中趋于图的点列离开 $M$ 的每个紧集。常数 $C,c$ 均为普适常数，除非注明。

**可见。** $p$ 称为**从无穷远可见**，若 $P=I^-(\gamma,M)$ 满足 $P\cap\Sigma$ 在 $\Sigma$ 中不相对紧，$\gamma\subset M$ 为终于 $p$ 的类时曲线；否则称为**局部**。取 $\gamma=\{x=0\}$ 得同一个 $P$（终于 $p$ 的两条类时曲线在 $\tilde g(p)=\eta$ 的图卡里最终可用直线段互相连接，直线段由过去集性质留在 $V$ 内）。

## 3. 几何部分

### 3.1 可见边界点必在零生成元上
**命题 1.** 设 $p$ 可见。则在上述图卡中存在 Lipschitz 曲线 $a\mapsto(-a,\xi(a))$，$0\le a\le b$，$\xi(0)=0$，$|\xi'|\le1.1$，整条落在边界图 $\{x_0=f(x)\}$ 上。特别地，若在 $\tilde g(p)=\eta$ 的图卡中 $f(x)\ge-\sigma|x|$（某 $\sigma<1$，$x$ 近 $0$），即边界在 $p$ 处严格类空，则 $p$ 是局部的。

*证明.* 整体双曲性给出 $J^+(A_t)$ 闭，且对 $q\in M$，$J^-(q)\cap\Sigma$ 紧。$p$ 可见等价于对一切 $t$ 有 $\{x=0,x_0<0\}\cap J^+(A_t)\ne\emptyset$。令 $q_t=(W_t(0),0)$ 为该直线首次进入 $J^+(A_t)$ 的点；由 $J^-(q)\cap\Sigma$ 紧，$W_t(0)\uparrow0$。$q_t\in\partial J^+(A_t)$，故有零测地线从 $A_t$ 到 $q_t$；向过去追踪，它在图卡内留在 $V$ 中（过去集），因 $V\subset I^+(\Sigma)$ 而必须先离开图卡，且斜率 $\le1.1$，故可用 $a=-x_0$ 参数化到 $a=b$。Arzelà–Ascoli 取极限得 $\xi$。若某点 $q=(-a,\xi(a))\in V$，取 $\kappa$ 小使 $q^+=(-a+\kappa,\xi(a))\in V$；对大 $t$ 该零测地线经过 $I^-(q^+)$，故 $q^+\in J^+(A_t)$ 对一切大 $t$ 成立，与 $J^-(q^+)\cap\Sigma$ 紧矛盾。所以整条曲线在图上。若 $f\ge-\sigma|x|$，在越来越小的图卡中斜率上界趋于 $1$，$-a=f(\xi(a))\ge-\sigma(1+o(1))a$，矛盾。∎

### 3.2 首达前沿
对 $|x|\le 10b$ 令 $W_t(x)=\inf\{x_0:(x_0,x)\in V\cap J^+(A_t)\}$（空集时为 $+\infty$），$\Omega_t=\{x:W_t(x)<f(x)\}$，$u_t=(f-W_t)^+$。由 $J^+$ 是未来集，$V\cap J^+(A_t)=\{x_0\ge W_t(x)\}$。

(i) $u_t$ 是常数 $2.2$ 的 Lipschitz 函数：从 $(W_t(x),x)$ 沿斜率 $1.1$ 的直线上升，只要未碰到图就仍在 $J^+(A_t)$ 中；结合 $f$ 的 Lipschitz 性即得。同理 $W_t$ 在 $\Omega_t$ 内（局部地）$1.1$-Lipschitz。
(ii) $W_t$ 关于 $t$ 单调不减，且对每个 $x$，$u_t(x)\to0$（$t\to\infty$）：$(f(x)-\kappa,x)\in M$ 的过去与 $\Sigma$ 交紧。由 Dini 定理，在 $|x|\le4b$ 上一致收敛。
(iii) **生成元。** $q=(W_t(x),x)$，$x\in\Omega_t$，有零测地线 $\eta$ 从 $S_t$ 到 $q$，切向 $k$ 与 $S_t$ 正交并在 $\Sigma$ 上指向 $-\nu$（否则移动起点可使 $q\in I^+(A_t)$，或使到达更早）。规范化 $-g(k,n_\Sigma)=1$ 于 $S_t$。令 $\omega=-g(k,\partial_{x_0})>0$。
(iv) **首达时刻的导数。** 若 $t\mapsto W_t(x)$ 在 $t$ 可微且有限，则
$$\partial_tW_t(x)=\frac{1}{|\nabla\rho|\,\omega}\Big|_{\text{起点},\ q}.\tag{3.1}$$
*证.* 令起点沿 $X=\nabla\rho/|\nabla\rho|^2$ 移动 $\delta$（正负均可），终点沿 $\partial_{x_0}$ 移动 $\sigma\delta$。沿 $\eta$ 取变分场 $Z$ 使 $g(Z,k)$ 为仿射参数的仿射函数，$g(Z,k)|_0^{end}=-\sigma\omega+1/|\nabla\rho|$（因 $g(X,k)=-1/|\nabla\rho|$）。变分曲线切向量的模平方为 $2\delta\,g(Z',k)+O(\delta^2)$，当 $\delta(\sigma-\frac1{|\nabla\rho|\omega})>0$ 时为负，曲线类时。故对两种符号的 $\delta$ 都有 $W_{t+\delta}(x)\le W_t(x)+\delta/(|\nabla\rho|\omega)+o(\delta)$。可微点处两侧不等式给出等式。∎
(v) **面积元。** 前沿 $F_t=\partial J^+(A_t)$ 上，用 $\theta\in S_t$ 与仿射参数 $s$ 参数化：$E(\theta,s)=\exp_\theta(sk_\theta)$，$0<s<s_c(\theta)$（割参数）。在 $\{s<s_c\}$ 上 $E$ 为单射浸入。割点集是可测函数图像在光滑映射下的像，投影到 $x$-空间为零测。设 $\mathcal A(\theta,s)$ 为横截面积元，$\mathcal A(\theta,0)=1$。Raychaudhuri 方程与 $\mathrm{Ric}(k,k)=0$ 给出
$$\partial_s^2\sqrt{\mathcal A}\le0,\qquad \mathcal A>0\ (0\le s<s_c)\ \Rightarrow\ \mathcal A(\theta,s)\ge(s/s^*)^2\mathcal A(\theta,s^*)\quad(0\le s\le s^*).\tag{3.2}$$
(vi) **投影公式。** 用 $d^4x(\partial_0,k,J_1,J_2)=|\det g|^{-1/2}|g(\partial_0,k)|\,\mathrm{area}(J_1,J_2)$（$J_i\perp k$ 为 Jacobi 场）得，在前沿上
$$dx=|\det g|^{-1/2}\,\mathcal A\,\omega\,ds\,d\theta .\tag{3.3}$$
又高度微分 $da:=dx_0|_\eta=k^0ds$，$k^0/\omega\in[1-C\varepsilon_0,1+C\varepsilon_0]$。
(vii) **体积导数。** 设 $\Pi\subset V$ 开，每条竖线与 $\Pi$ 交为区间，$y_\Pi(t)=|\Pi\cap J^+(A_t)|_{\mathbb R^4}$。由 (3.1)、单调函数的 Lebesgue 定理与 Fubini，
$$y_\Pi(t)-y_\Pi(t')\ \ge\ \tfrac12\int_t^{t'}\!\!d\tau\int_{\{x:(W_\tau(x),x)\in\Pi\}}\frac{dx}{\omega}\ \ge\ c\int_t^{t'}\!\!d\tau\int d\theta\int_{\{s:E(\theta,s)\in\Pi\}}\mathcal A\,ds .\tag{3.4}$$

### 3.3 定理 B（自动 $H^1$ 型蓝移）
**定理 B.** 设 $(M,g)$ 如 §2（只用到：光滑、整体双曲、零方向 $\mathrm{Ric}\ge0$），$p$ 为某个 $C^0$ 延拓的可见边界点，$b$ 充分小。则存在 $T_0$，对每个 $T\ge T_0$ 存在 $t\in[T,2T]$ 与 $F_t$ 的一条生成元 $\eta$（在 $S_t$ 上 $-g(k,n_\Sigma)=1$）使
$$\int_{\eta\cap V_b}\omega\,da\ \ge\ c_0\,T,\qquad V_b=V\cap\{x_0>-b,\ |x|<4b\},$$
$c_0>0$ 为普适常数。

*证明.* 设对某个 $T$，一切 $t\in[T,2T]$ 的一切生成元都满足 $\int_{\eta\cap V_b}\omega\,da\le\Lambda$。要证 $T\ge T_0$ 时 $T/\Lambda\le C$。

**层.** 取 $\delta_j=c_1b/(j+1)^2$，$a_0=-b$，$a_{j+1}=a_j+2\delta_j$，$\beta_0=b$，$\beta_{j+1}=\beta_j-2\delta_j$，$c_1$ 小使 $a_j\le-b/2$，$\beta_j\ge b/2$。令
$$\Pi_j=V\cap\{x_0>a_j,\ |x|<2(\beta_j-x_0)\},\quad y_j(t)=|\Pi_j\cap J^+(A_t)|,\quad \Phi_j(t)=\{x:(W_t(x),x)\in\Pi_j\}.$$
$\Pi_{j+1}\subset\Pi_j\subset V_b$（$x_0>-b$ 时 $|x|<4b$）。因斜率 $1.1<2$，$\Pi_j$ 中点的过去因果曲线在到达高度 $a_j$ 之前留在 $\Pi_j$。$y_j$ 关于 $t$ 不增，关于 $j$ 不增。

**步骤 1：$-\dot y_j\ge \frac{c\,\delta_j^2}{\Lambda b}|\Phi_{j+1}|$**（按 (3.4) 的积分意义）。固定 $\theta$，$Z_\theta=\{s<s_c:E(\theta,s)\in\Pi_{j+1}\}$，取 $s^*\in Z_\theta$ 使 $\mathcal A(s^*)\ge\frac12\sup_{Z_\theta}\mathcal A$。生成元从 $E(\theta,s^*)$ 向过去走，在 $\Pi_j$ 内下降到高度 $a_j$（参数 $s_->0$，因 $V\subset I^+(\Sigma)$），高度差 $\ge2\delta_j$。Cauchy–Schwarz：
$$4\delta_j^2\le\Big(\int_{s_-}^{s^*}k^0ds\Big)^2\le(s^*-s_-)\int(k^0)^2ds\le C(s^*-s_-)\int_{\eta\cap V_b}\omega\,da\le C\Lambda(s^*-s_-).$$
由 (3.2)，$\int_{s_-}^{s^*}\mathcal A\,ds\ge\mathcal A(s^*)\frac{s^{*3}-s_-^3}{3s^{*2}}\ge\frac13\mathcal A(s^*)(s^*-s_-)\ge c\frac{\delta_j^2}{\Lambda}\sup_{Z_\theta}\mathcal A$。另一方面由 (3.3)，$|\Phi_{j+1}|\le C\int d\theta\,\sup_{Z_\theta}\mathcal A\int_{Z_\theta}\omega ds\le Cb\int\sup_{Z_\theta}\mathcal A\,d\theta$（高度沿生成元单调，总变化 $\le Cb$）。代入 (3.4)。

**步骤 2：等周.** 对每个 $t$，下列之一成立：
 (I) $|\Phi_{j+1}(t)|\ge c(\delta_{j+1}/b)^{3/4}y_{j+2}(t)^{3/4}$；
 (II) 存在 $x$，$|x|\le4b$，$u_t(x)\ge\delta_{j+1}$，并且 $y_{j+1}(t)\ge c\,\delta_{j+1}^4$。
设 $x$ 是对 $y_{j+2}$ 有贡献的竖线：$f(x)>a_{j+2}$，且线上有 $\Pi_{j+2}\cap J^+(A_t)$ 的点。若有这样的 $x$ 使 $W_t(x)\le a_{j+1}+\delta_{j+1}$，则 $u_t(x)\ge\delta_{j+1}$；点 $(a_{j+1}+\frac32\delta_{j+1},x)$ 周围半径 $\delta_{j+1}/32$ 的球由 (i) 及 $f$ 的 Lipschitz 性落在 $\Pi_{j+1}\cap J^+(A_t)$ 中，得 (II)。否则每个这样的 $x$ 满足 $W_t(x)>a_{j+1}+\delta_{j+1}$；令 $r=\frac1{16}\min(u_t(x),\delta_{j+1})$，则 $B(x,r)\subset\Phi_{j+1}$（用 $W_t$ 的 Lipschitz 性与 $\beta_{j+1}-\beta_{j+2}=2\delta_{j+1}$），故 $|\Phi_{j+1}|\ge cr^3$，从而该竖线的贡献 $\le\min(u_t(x),Cb)\le C\frac{b}{\delta_{j+1}}|\Phi_{j+1}|^{1/3}$。这些 $x$ 本身属于 $\Phi_{j+1}$，积分得 $y_{j+2}\le C\frac b{\delta_{j+1}}|\Phi_{j+1}|^{4/3}$，即 (I)。

**步骤 3：迭代.** 令 $\tau_m=2T-2^{-m}T$，$Y_m=b^{-4}y_{2m}(\tau_m)\le C$，$K=T/\Lambda$（可设 $K\ge1$）。在 $[\tau_m,\tau_{m+1}]$ 上取层 $j=2m$。若某时刻 (II) 发生，由单调性 $Y_m\ge c(m+1)^{-8}$；否则由步骤 1、2(I) 与 $y_{2m+2}(t)\ge y_{2m+2}(\tau_{m+1})$，
$$Y_m\ \ge\ c\,K\,2^{-m}(m+1)^{-6}\,Y_{m+1}^{3/4}.$$
取 $T_0$ 使 $t\ge T_0$ 时 $\sup_{|x|\le4b}u_t<\delta_1$（由 (ii)），则 $m=0$ 时 (II) 不发生。设 $m^*\ge1$ 为首个发生 (II) 的 $m$（可为 $\infty$）。若 $m^*<\infty$，
$$Y_0\ge\prod_{m<m^*}\big(cK2^{-m}(m+1)^{-6}\big)^{(3/4)^m}\cdot\big(c(m^*+1)^{-8}\big)^{(3/4)^{m^*}}\ge cK^{4(1-(3/4)^{m^*})}\ge cK .$$
若 $m^*=\infty$，用 $p$ 可见：$W_{2T}(0)<0$，故 $\zeta:=\inf_mY_m\ge b^{-4}|\bigcap_j\Pi_j\cap J^+(A_{2T})|>0$（该交含 $x=0$ 竖线顶端附近的开集）；于是 $Y_0\ge cK^{4(1-(3/4)^M)}\zeta^{(3/4)^M}$，令 $M\to\infty$ 得 $Y_0\ge cK^4$。无穷乘积收敛因 $\sum(3/4)^m(m+\log(m+1))<\infty$。两种情形都与 $Y_0\le C$ 比较得 $K\le C$。∎

*注.* 证明的要点是 $\zeta$ 不进入最终常数，因此可见部分可以任意薄（甚至只是一条零线），剩余时间可以任意快地趋于零。Malament–Hogarth 型蓝移（Earman–Norton 1993；Etesi–Németi gr-qc/0104023 Prop. 6）只给单个观者处频率积分发散；它不直接给出测地线在盒内停留期间的 $\int\omega\,da$，后者才对应 $H^1$ 时空范数。
*量级.* 由 (3.1)，沿固定 $x$ 有 $\int^\infty\frac{dt}{|\nabla\rho|\omega}\le Cb$，这已提示 $\omega\gtrsim t$（平均意义）；反过来 $u_t\sim1/\log t$ 型的衰减对应 $\omega\sim t\log^2t$，所以在这个层次的论证里线性下界至多差对数因子。极端 RN 给 $\omega\sim t^2$，次极端给指数。
*核对例.* 取 $\Sigma=\{x_0=-\sqrt{1+r^2}\}\subset\mathbb R^{1+3}$，$M=I^-(0)$，$\rho$ 为双曲距离，$f=-|x|$。$F_t$ 为 $x_0=-e^{-t}-r$，故 $W_t=-e^{-t}-|x|$，$u_t=e^{-t}$，$\partial_tW_t=e^{-t}$；直接计算规范化 $-g(k,n_\Sigma)=1$ 给 $\omega=e^t$，与 (3.1) 一致；$\mathcal A=r^2/\sinh^2t$，(3.3) 即 $r^2drd\Omega$；$\int\omega da\sim be^t\ge c_0t$。数值上 $t=1.5,3,6$ 时 $-\dot y$ 与 $\int d\theta\int\mathcal Ads$ 相对差 $<10^{-6}$，$\int\omega da=0.24,8.0,200$。所有边界点可见，且边界由零线组成，与命题 1 一致。（此例 $\Sigma$ 非渐近平坦，但定理 B 只用整体双曲、非紧、$\mathrm{Ric}(k,k)\ge0$ 与 $|\nabla\rho|$ 的上下界。）

## 4. 定理 L（线性，无条件）
取 $0\le w<\frac12$。$\mathscr X_w$ 为 $(\varphi_0,\varphi_1)\in C^\infty(\Sigma)^2$ 中 $\|\cdot\|_w^2=\int_\Sigma\langle\rho\rangle^{2w}(|\nabla\varphi_0|^2+\varphi_1^2)<\infty$ 者，拓扑为 $C^\infty_{loc}$ 加 $\|\cdot\|_w$，是 Fréchet 空间（故为 Baire 空间）。$w<\frac12$ 恰好允许 $\varphi_0\sim r^{-1}$ 的尾。

**定理 L.** 设 $(M,g)$ 为**任意**光滑渐近平坦真空初值的极大整体双曲发展，$\tilde M$ 为其任一 $C^0$ 延拓。存在 $\mathscr X_w$ 的剩余集 $\mathscr R$（依赖 $\tilde M$），使对 $\varphi\in\mathscr R$ 所生成的 $\Box_g\varphi=0$ 的解、对**每个**从无穷远可见的 $p\in\partial^+M$ 及 $p$ 的每个邻域 $U$，都有 $\varphi\notin H^1(U\cap M)$。

*证明.* $\tilde M$ 有可数拓扑基，只需对一个含可见点 $p$ 的开集 $U$（闭包紧、含于一个图卡）证明 $Z=\bigcup_nZ_n$ 贫乏，$Z_n=\{\|\partial\varphi\|_{L^2(U\cap M)}\le n\}$。$Z_n$ 闭（紧集上解连续依赖数据，再用 Fatou）。取 $b$ 小使 $V_b\subset U$。由定理 B 取 $T_k\to\infty$，$t_k\in[T_k,2T_k]$ 与生成元 $\eta_k$，$\int_{\eta_k\cap V_b}\omega da\ge c_0T_k$；截取紧段仍 $\ge\frac12c_0T_k$。
*高斯束.* 由 Sbierski 1311.2477 Thm 2.1、2.44（对任意整体双曲流形，时间函数取 $\Sigma$ 为一水平集，紧段上几何常数有限），存在 $\Box\varphi=0$ 的光滑实解 $\varphi_{k}$，数据支于 $\eta_k(0)\in S_{t_k}$ 的任意小邻域，$\int_\Sigma|\nabla\varphi_k|^2+(n\varphi_k)^2=1$，且在紧段的管状邻域上按能量逼近 $\mathrm{Re}(\mathsf a e^{i\lambda\phi})$；首阶输运方程为 $\mathrm{div}(|\mathsf a|^2k)=0$。流 $\lambda^2|\mathsf a|^2k$ 过 $\Sigma$ 的通量为 $1+o(1)$，故 $\lambda\to\infty$ 时
$$\int_{V_b}(\partial_{x_0}\varphi_k)^2d\mathrm{vol}\ \ge\ \tfrac12\int_{\text{紧段}}g(\partial_{x_0},k)^2ds-o(1)\ \ge\ c\int\omega\,da-o(1)\ \ge\ cT_k .$$
而 $\|\varphi_k\|_w^2\le CT_k^{2w}$。若 $Z_n$ 有内点，则含某个 $\varphi_*+\{\|\cdot\|_{C^m(B_R)}<\delta,\|\cdot\|_w<\delta\}$；$k$ 大时 $\varphi_k$ 的数据在 $B_R$ 外，$\delta'\varphi_k/\|\varphi_k\|_w$ 属于该邻域，从而 $\|\partial\varphi_k\|_{L^2(U\cap M)}/\|\varphi_k\|_w\le2n/\delta'$，与左端 $\ge cT_k^{1/2-w}\to\infty$ 矛盾。∎

*注 1（次极端性在哪里不可缺）.* 定理 L 对极端情形也成立，因为拓扑不控制无穷远处的高频。极端 Reissner–Nordström 内部，紧支光滑数据的波在 Cauchy 视界处可以是 $H^1$（Gajic）；所以换成对数据所有导数加权的光滑拓扑后，一般可见边界点不再有此结论。所需放大率：定理 B 只给 $\int\omega da\gtrsim T$（多项式），高斯束所需的频率下限依赖 $M$ 在 $\eta_k$ 附近的几何，没有一致上界；光滑加权拓扑要求放大胜过频率的任意次幂，这正是次极端（指数放大）与终态信息进入之处。
*注 2.* 与 Dafermos–Shlapentokh-Rothman（1805.08764，$\Lambda>0$ 固定背景的粗糙数据）思想相近；此处背景任意，$\Lambda=0$。

## 5. 正测度可见边界的定量版与图卡刚性

**命题 5.** 设 $p$ 为可见集 $\mathcal V=\{x:(f(x),x)\text{ 可见}\}$ 的聚点使 $m:=|\mathcal V\cap\{|x|<b/8\}|>0$（$\mathcal V$ 正测度时，取 $\mathcal V$ 的 Lebesgue 密度点作原点即可）。令 $\Pi=V\cap\{x_0>-b,|x|<2(b-x_0)\}$，$y=y_\Pi$，则 $y(t)\to0$。设 $T$ 大。存在 $t\in[T,2T]$ 与可测 $\Theta_{g}\subset S_t$，使
$$\int_{\Theta_g}\mathcal A^*_\theta\,d\theta\ge c\,m/b,\qquad \Delta s_\theta\le \frac{C\,b\,y(T)}{m\,T}\ (\theta\in\Theta_g),$$
其中每条 $\theta$-生成元在割点前从高度 $-b$ 走到高度 $\ge-b/4$ 的某点 $E(\theta,s^*_\theta)$，$\Delta s_\theta$ 是这一段的仿射长，$\mathcal A^*_\theta=\mathcal A(\theta,s_\theta^*)$。因此 $\int\omega^2ds\ge cb^2/\Delta s_\theta\ge c\,b\,m\,T/y(T)$。若 $S_t$ 沿 $k$ 的初始扩张 $\le0$，则 $\mathcal A\le1$，$|\Theta_g|\ge cm/b$。

*证明.* $y(t)\to0$ 由 §3.2(ii)。$|x|<b/8$ 时 $f\ge-b/7$，故 $T$ 大时在 $\mathcal V\cap\{|x|<b/8\}\subset\Omega_t$ 上 $W_t\ge-b/4$。由 (3.4) 存在 $t\in[T,2T]$ 使 $\int d\theta\int_{\Pi}\mathcal A ds\le Cy(T)/T$。令 $\Theta_X$ 为在割点前击中 $X=\{|x|<b/8\}\cap\mathcal V$ 上前沿的 $\theta$；对这样的 $\theta$，在击中 $X$ 的参数 $s$ 中取 $s^*_\theta$ 使 $\mathcal A(\theta,s^*_\theta)$ 不小于上确界的一半。由 (3.3) 与 $\int\omega ds\le Cb$， $m\le Cb\int_{\Theta_X}\mathcal A^*d\theta$；如步骤 1，$\int_{\Theta_X}\mathcal A^*_\theta\Delta s_\theta d\theta\le Cy(T)/T$。对测度 $\mathcal A^*d\theta$ 用 Chebyshev 即得。Cauchy–Schwarz 给 $\int\omega^2ds\ge c(\Delta a)^2/\Delta s$。扩张 $\le0$ 时由 (3.2) $\sqrt{\mathcal A}$ 凹且初始不增，故 $\mathcal A\le1$。∎

**引理 C（图卡的 $C^0$ 刚性）.** 称图卡 $V$ 为 **$(b,n)$ 型**：满足 §2 各条（$|\tilde g-\eta|\le\varepsilon_0$，图卡含 $\{|x_0|,|x|\le20b\}$），且 $\int_V|\partial g|^2\le n$。设 $V\subset M$、$V''\subset M''$ 为两个 $(b,n)$ 型图卡，$\mathcal C$ 同时是 $M,M''$ 的开过去集且度量相同；$\mathcal C$ 含紧板 $\mathcal S=\{-9b\le x_0\le-4b,|x|\le3.5b\}$（$V$ 坐标），且两图卡在 $\mathcal S$ 上坐标相差 $\le\varepsilon_0b$。则 $\mathcal C\cap V\cap\mathcal R$，$\mathcal R=\{x_0\ge-2.5b,|x|\le1.7b\}$，含于 $V''$，且坐标转换 $\varphi$ 在其上满足 $|\varphi-\mathrm{id}|\le C\varepsilon_0b$。对调 $V,V''$ 亦然。

*证明.* 取参考点 $c_1=(-8b,0)$，$c_{1+i}=(-6b,be_i)$ $(i=1,2,3)$，$c_5=(-7b,0)$，$c_6=(-4.5b,0)$。对 $q\in\mathcal C\cap V\cap\mathcal R$ 取从 $c_6$ 到 $q$ 的直线段 $q(\sigma)$；它类时，由过去集性质留在 $V\cap\mathcal C$。令 $D(\sigma),D''(\sigma)$ 为 $V$、$V''$ 图卡内 $\bigcup_j J^+(c_j)\cap J^-(q(\sigma))$。若 $D(\sigma)=D''(\sigma)$，则 $c_j$ 到 $q(\sigma)$ 的图卡内时间分离在两边相等；由 $|g-\eta|\le\varepsilon_0$，其平方与 $-\eta(q-c_j,q-c_j)$ 相差 $\le C\varepsilon_0b^2$（下界用直线段）。五个方程相减是关于 $q$ 的非退化线性方程组（$c_j-c_1$ 张成 $\mathbb R^4$），得 $|\varphi(q)-q|\le C\varepsilon_0b$。使 $D=D''$ 的 $\sigma$ 之集含 $\sigma=0$（$\mathcal S$ 上假设）。开：两者为紧集，离图卡侧面有定距，图卡内因果过去上半连续。闭：极限点在 $M''$ 的紧集中，其坐标不能趋于图 $f''$，离侧面有定距，故仍在 $V''$。∎

坐标转换的**导数**不受 $C^0$ 接近控制（boost 可以很大）。下面的引理用 $H^1$ 界补上，这是能处理原题正则性的关键。

**引理 C′（boost 界）.** 在引理 C 情形下，设 $\mathcal K'\subset\bar{\mathcal C}\cap V$ 紧，位于 $\{-b\le x_0,|x|\le1.4b\}$。令 $C_{\mathcal K}$ 为 $V$ 的 Christoffel 符号在紧集 $J^-(\mathcal K')\cap\{x_0\ge-2.5b\}$ 上的上界。对 $q\in\mathcal K'$，令 $G(q)=\int_0^{b}|\Gamma''|^2d\sigma$ 为沿 $V''$ 的竖直线 $q-\sigma\partial_0''$ 的积分，$H=-g(\partial_0'',\partial_0)$。则
$$H(q)\le C\exp\big(C\,C_{\mathcal K}\,b+C\,b^{1/2}G(q)^{1/2}\big).$$
*证明.* 该线段是过去类时曲线，留在 $\bar{\mathcal C}$ 中，由引理 C 也留在 $V\cap\mathcal R$。沿它
$$\Big|\frac{dH}{d\sigma}\Big|\le|g(\nabla_{\partial_0''}\partial_0'',\partial_0)|+|g(\partial_0'',\nabla_{\partial_0''}\partial_0)|\le C|\Gamma''|H+C\,C_{\mathcal K}H^2,$$
因为 $\partial_0$ 在 $V''$ 中、$\partial_0''$ 在 $V$ 中的分量都 $\le CH$（两者均为近单位类时向量）。又 $V$-高度沿线变化率与 $H$ 可比，由引理 C 总变化 $\le(1+C\varepsilon_0)b$，故 $\int_0^bHd\sigma\le Cb$。所以沿线 $|\Delta\log H|\le Cb^{1/2}G^{1/2}+C\,C_{\mathcal K}b$，且存在 $\sigma$ 使 $H\le C$。∎

**引理 C″（小能量下的普适 boost 界）.** 存在普适常数 $\varepsilon_1,C_2$。设引理 C 情形成立，且两图卡都满足 $\int|\Gamma|^2\le\varepsilon b^2$，$\varepsilon\le\varepsilon_1$。则对 $\mathcal C$ 的前沿 $\partial\mathcal C\cap\{-b\le x_0'',|x''|\le1.4b\}$ 上的点，除去 $dx''$-测度 $\le C\varepsilon b^3$ 的集合外，$H\le C_2$。
*证明.* 沿 $V''$ 竖直线，$|\partial_\sigma\log H|\le C|\Gamma''|+C|\Gamma_V|H$，$\int_0^bHd\sigma\le Cb$，故线上有点使 $H\le C_2/2$。若端点 $H>C_2$，则有一段上 $H\in[C_2/2,C_2]$ 且 $\log H$ 改变 $\log2$，于是 $\int_0^b(|\Gamma''|^2+|\Gamma_V|^2)d\sigma\ge c/b$。两图卡的体积元都与度量体积元可比，且 $\Gamma_V$ 只在公共区域上取值，故对 $x''$ 积分该量 $\le C\varepsilon b^2$；Chebyshev 给坏集测度 $\le C\varepsilon b^3$。$H$ 关于两图卡对称，对调后得坏集的 $dx$-测度同样 $\le C\varepsilon b^3$。∎
条件 $\int|\Gamma|^2\le\varepsilon b^2$ 总可安排：$\Gamma\in L^2$ 时 $\int_{\rm graph}dx\int_{B_b(x)}|\Gamma|^2\le Cb^3\cdot o(1)$，故对几乎每个边界点，有任意小的 $b$ 使它成立。引理 C″ 的常数不依赖 $\mathcal K$，适合定量化（§7 第 2 条）；定理 N 的证明只用引理 C′。

## 6. 定理 N（非线性，贫乏性）

### 6.1 初值空间
端上取背景 $\delta$。固定 $q_1<\frac12<q<2q_1$，$0<w<\frac12$，$1<\lambda<2$（例如 $q_1=0.45,\ q=0.6,\ w=0.1,\ \lambda=1.5$）。对张量 $F$ 令
$$N(F)^2=\sup_{|x|\ge2}|x|^{2q_1}\Big(\sup_{r\le1}r^{-\lambda}\!\!\int_{B_r(x)}\!|F|^2+\sup_{1\le r\le|x|/4}r^{-1}\!\!\int_{B_r(x)}\!|F|^2\Big),$$
$$\|(h-\delta,K)\|_X=\sup\langle x\rangle^q|h-\delta|+N(\partial h,K)+\|\langle x\rangle^w(\partial h,K)\|_{L^2}\quad(\text{端上}).$$
$\mathscr D^\infty$：光滑真空初值，$|\partial^\alpha(h-\delta)|=O(|x|^{-1-|\alpha|})$，$|\partial^\alpha K|=O(|x|^{-2-|\alpha|})$。$\mathscr D$：$\mathscr D^\infty$ 在"$C^\infty_{loc}(\Sigma)$ + $\|\cdot\|_X$ + $h$ 局部一致正定"下的闭包。$\mathscr D$ 的元素是光滑、完备的真空初值，$h-\delta=O(|x|^{-q})$，$q>\frac12$，$\partial h,K\in L^2$，标量曲率可积，ADM 质量有定义（$R$ 的散度主项加 $L^1$ 误差，交叉边界项在典型球面上 $\lesssim r^{1/2-w-q}\to0$）。$\mathscr D$ 是可分完备可度量空间（闭包中元素的 $X$-尾趋于零），故 Baire 定理成立。**"泛型"指 $\mathscr D$ 中的剩余集。** 该拓扑在每个紧集上是 $C^\infty$，在无穷远处不控制二阶以上导数；这是定理成立的关键，也是它弱于通常加权光滑拓扑表述之处。

### 6.2 陈述
**定理 N.** 存在 $\mathscr D$ 的剩余集 $\mathscr G$，使对 $(h,K)\in\mathscr G$ 及 $(M,g)$ 的**每个** $C^0\cap W^{1,2}_{loc}$ 延拓（原题门槛 (a)，无附加连续模假设），在每个边界图卡中，$\partial^+M$（及 $\partial^-M$）的从无穷远可见的点是三维零测集。换言之：泛型初值的任何 $C^0\cap W^{1,2}_{loc}$ 延拓的边界几乎处处由局部点（$P\cap\Sigma$ 相对紧）组成。
不假定对称、接近 Kerr、次极端性、外部收敛或任何终态信息。

### 6.3 两条技术引理
设 $D\in\mathscr D$，$t$ 大，$D$ 在环 $\{t/2\le|x|\le4t\}$ 上按尺度不变 $C^{10}$ 范数与平坦数据相差 $\le t^{-1/2}$（"好环"）。取开集 $O\subset S_t$，$|O|\le1$，$0\le\mathsf a_0\le e_0^{1/2}$ 光滑、支于 $O$；$P$ 为 $O$ 上切于 $S_t$ 的单位对称无迹张量场；$\Gamma_0\in C_c^\infty(0,1)$ 非零且 $\int\Gamma_0=0$。

**引理 P1（约束的单侧扰动）.** 若 $t$ 大、$e_0\le1/t$，则对 $s\to0$ 存在光滑 $D_s\in\mathscr D$：$D_s=D$ 于 $B_t$；在 $S_t$ 外侧法距离 $z\in(0,s)$ 内，$\partial_zh_s$ 与 $-2K_s$（取内行号）的奇异部分为 $s^{-1/2}\mathsf a_0P\,\Gamma_0(z/s)$，其余部分在该层内的 $L^2$ 范数 $\to0$；且
$$\limsup_{s\to0}\|D_s-D\|_X^2\le C\big(t^{2q_1}+t^{2w}\big)e_0+C(t^qe_0)^2 .$$
*证明.*
**(i) 源.** 取 $S_t$ 的 $h$-法坐标 $z$，$h^{(1)}=h+s^{1/2}\mathsf a_0P\Gamma_1(z/s)$，$\Gamma_1'=\Gamma_0$（$\int\Gamma_0=0$ 使之紧支），$K^{(1)}$ 取内行号。代入约束：$s^{-3/2}$ 阶项因 $P$ 切向无迹而相消；余下 $f=f_1+\mu+\partial(\cdot)$，其中 $f_1=O_{\mathsf a_0}(s^{-1/2})$ 支于厚 $s$ 的层，$\mu=O(s^{-1}\mathsf a_0^2|\Gamma_0|^2)$，全导数项为 $\partial(\tilde hF)$，$\tilde h=O(s^{1/2})$，$F=O(s^{-1/2})$。对与 $s$ 无关的常数，$|\mu|(B_r)\le Ce_0\min(r^2,1)$。

**(ii) 解算子.** 以 $\pi=K-(\mathrm{tr}K)h$、$\mathsf g=h_2-(\mathrm{tr}h_2)\delta$ 为未知量，$\delta$ 处线性化约束为 $\partial_i\pi_{ij}=\cdot$，$\partial_i\partial_j\mathsf g_{ij}=\cdot$。Mao–Oh–Tao Lemma 2.5 给出 $S_c,T_c$：平移不变，核齐次（次数 $-1$、$-2$）、原点外光滑、支于以 $c$ 为轴的窄凸锥。取零次齐次单位分解 $\chi_j$，$\mathrm{supp}\chi_j$ 在 $c_j$ 附近，$Sf=\sum_jS_{c_j}(\chi_jf)$。锥与径向夹角 $\le60^\circ$，故 $Sf(x)$ 只依赖 $f$ 在 $\{|y|\le|x|\}$ 的值：支集保持在 $\{|x|\ge t\}$，且整个构造**按半径三角化**。不需要任何矩条件。

**(iii) 双线性估计.** 记 $\varphi(r)=r^\lambda$ ($r\le1$)，$=r$ ($r\ge1$)；$\|u\|_Y=\sup|x|^q|h_2|+N(\partial h_2,K_2)$，取于 $\{|x|\ge t\}$。方程为
$$u=S(f)+S\partial(\tilde hF)+S(FG),$$
每个双线性项至少一个因子来自 $u$，其余来自 $D$ 或脉冲。设 $|\tilde h|\le|x|^{-q}$，$N(F),N(G)\le1$。用二进球分解，$|x|=R$，$\rho$ 遍历二进数。

- $S\partial(\tilde hF)$（核 $|x-y|^{-2}$）：近处 $\lesssim R^{-q-q_1}\sum_{\rho\le R}\rho^{-2}\rho^{3/2}\varphi(\rho)^{1/2}\lesssim R^{-q-q_1}\log R$（用 $\lambda>1$）；$|y|\ll R$ 处 $\lesssim R^{-2}\sum_{\rho\le R}\rho^{-q}\rho^{2-q_1}\lesssim R^{-q-q_1}$。
- $\partial S\partial(\tilde hF)$：平均零的 $-3$ 次齐次核加 $c\delta$。近处在 $B_r(x)$ 上拆成 $B_{2r}$ 内外两部分：内部用 $L^2$ 有界性得平方积分 $\lesssim\varphi(r)$，外部逐点 $\lesssim\sum_{\rho>r}\rho^{-3}\rho^{3/2}\varphi(\rho)^{1/2}\lesssim r^{-3/2}\varphi(r)^{1/2}$（$\varphi(\rho)\rho^{-3}$ 几何衰减），平方乘 $r^3$ 得 $\varphi(r)$；故 $N\lesssim R^{-q}$；$|y|\ll R$ 处逐点 $\lesssim R^{-1-q-q_1}$，对 $N$ 贡献 $\lesssim R^{-q}$。
- $S(FG)$（$h$ 分量，核 $|x-y|^{-1}$）：由 Cauchy–Schwarz，$\int_{B_r(x)}|FG|\le R^{-2q_1}\varphi(r)$。近处 $\lesssim R^{-2q_1}\sum_{\rho\le R}\rho^{-1}\varphi(\rho)\lesssim R^{-2q_1}\log R$；$|y|\ll R$ 处 $\lesssim R^{-1}\sum\rho^{1-2q_1}\lesssim R^{-2q_1}$（$2q_1<1$）。
- $\partial S(FG)$ 与 $K_2$ 分量（核 $|x-y|^{-2}$）：令 $m=|FG|dx$。在 $B_r(x)$ 上，$m|_{B_{2r}}$ 的贡献平方积分 $\lesssim\iint|y-y'|^{-1}dm\,dm\lesssim m(B_{2r})\sup_y\sum_{\rho\le4r}\rho^{-1}m(B_\rho(y))\lesssim R^{-4q_1}\varphi(r)\log R$；球外的贡献逐点 $\lesssim R^{-2q_1}\max(r^{\lambda-2}\mathbf 1_{r\le1},r^{-1}\mathbf 1_{r\ge1})$，平方乘 $r^3$ 后 $\lesssim R^{-4q_1}\varphi(r)$（用 $\lambda\ge1$）。故 $N\lesssim R^{-q_1}\log^{1/2}R$。
- $\chi_j$ 与 $\partial$ 的交换子多一个 $|y|^{-1}$、核少一阶奇性：近处同上；$|y|\ll R$ 处为 $R^{-1}\sum_{t\le\rho\le R}\rho^{1-q-q_1}\lesssim R^{-1}(R^{1-q-q_1}+t^{1-q-q_1})\log R$，乘 $R^q$ 后因 $q<1$ 仍 $\lesssim t^{-q_1}\log t$。

因 $q<2q_1$，全部双线性映射在 $Y$ 上的范数 $\lesssim\vartheta(t):=t^{-(2q_1-q)}\log t\to0$（乘以 $1+\|D\|_X$）。脉冲 $N^2\lesssim t^{2q_1}e_0$ 与 $s$ 无关：这正是取 Morrey 范数的原因（$L^p$，$p>2$ 随 $s\to0$ 爆破；$L^2$ 不能封闭二次项）。源项：$\|S\mu\|_Y\lesssim t^qe_0+t^{q_1}e_0$，$f_1$ 与全导数项贡献随 $s\to0$ 趋零。压缩映射给出唯一小解 $u$，$\|u\|_Y\lesssim t^qe_0+o(1)$（用 $\,t^{q_1}e_0\le t^qe_0$，$t\ge1$）。加权 $L^2$ 部分：$\partial S\partial(\tilde hF)$ 用 $A_2$ 权 $|x|^{2w}$；$\partial S(FG)$ 在 $|x|\sim R$ 上近处平方积分 $\lesssim\|F\|^2_{L^2}R^{-2q_1}\log R$，$|y|\ll R$ 处逐点 $R^{-2}\|FG\|_{L^1}$，加权求和因 $w<\frac12$ 收敛。这给出所述 $X$ 界。

**(iv) 层内结构.** 核支于与 $S_t$ 横截的外向锥，故 $|x|-t=z$ 处的值只用到 $|x-y|\lesssim z$ 的源。对切向光滑的层状源，$\partial S\mu=O(1)$，没有对数；对 $\partial S\partial$，一侧支集加平均零推出核在每个平面 $z=$ 常数上积分为零（球心投影），故它作用于层状函数仍有界。所以层内 $h_2=O_{\mathsf a_0}(s)$，$(\partial h_2,K_2)=O_{\mathsf a_0}(1)$，其 $L^2$（层）范数 $\to0$。旋转场 $X$ 与齐次核卷积的交换子仍是同次齐次核卷积，故 $X^ku$ 满足同一主部的线性方程，主部压缩常数与 $s$ 无关：各阶切向导数关于 $s$ 一致有界；每个 $z$ 导数至多损失 $s^{-1}$。

**(v) 光滑性与归属.** 对固定 $s$，$\partial^ku$ 满足主部相同的线性方程，非齐次项只含低阶导数；由按半径三角化，可在每个 $\{|x|\le R\}$ 上逐阶封闭，$u\in C^\infty$，且 $C^k(B_R)$ 界只依赖 $D$ 在 $B_R$ 的有限阶范数与 $\|D\|_X$。$D\in\mathscr D^\infty$ 时，$FG=O(|x|^{-2-2q})$，$2q>1$，于是 $S(FG)=O(|x|^{-1})$，再代入一次并在二进环上重标度，得 $\mathscr D^\infty$ 的衰减。一般 $D$ 取 $D_j\in\mathscr D^\infty\to D$，由压缩的连续依赖性与上述局部界，$D_{j,s}\to D_s$ 于 $\mathscr D$，故 $D_s\in\mathscr D$。∎

**引理 P2（紧零超曲面片上的短脉冲）.** 设 $\mathcal K=\{E(\theta,s'):\theta\in\bar O,0\le s'\le\bar s(\theta)\}\subset F_t$ 紧，且严格在割点之前。则对 $s$ 充分小（依赖 $D,\mathcal K,\mathsf a_0$），$M_{D_s}$ 含层 $\mathcal L_s\cong\mathcal K\times[0,s]$：$v$ 为横截零测地线 $l$ 的参数，$v=0$ 为 $\mathcal K$；沿 $l$ 平行的标架 $(k,e_A,l)$ 中度量一致收敛到 $\mathcal K$ 上的值；$\underline{\hat\chi}(e_A,e_B)=g(\nabla_{e_A}l,e_B)^\wedge=s^{-1/2}\mathsf a_0\mathcal A^{-1/2}P_{\parallel}\Gamma_0(v/s)+o_{L^2}(1)$，其余联络系数 $O(1)$，除 $\underline\alpha$ 外曲率分量 $O(s^{-1/2})$。
*证明.* 这是短脉冲问题，关键是**不要求 $e_0$ 相对于 $\mathcal K$ 的几何常数为小**，只要求 $s$ 小。这正是 Luk–Rodnianski 的低正则存在定理（1301.1072 Thm 2；光滑数据的表述见 2009.08968 Thm 3.2、3.3，已核对陈述）：在 $\mathbb S^2$ 上双零坐标中，若 $\hat\chi$ 沿短方向只有 $L^2$ 界 $D_0$、其余系数 $L^\infty$ 界 $D_0$（各带三阶角向导数），另一方向长度 $I$ 任意有限，则解存在于 $[0,I]\times[0,\epsilon]\times\mathbb S^2$，$\epsilon=\epsilon(D_0,I)$，并有与该 $L^2$ 界匹配的估计。脉冲的 $\int_0^s|\underline{\hat\chi}|^2dv=O(1)$ 与 $s$ 无关，故 $s\le\epsilon$ 时适用。
(i) *影响域.* $\mathcal K$ 紧且在割点前，故深度 $v$ 处的点其过去与 $A_t$ 的交落在起点 $\theta$ 的邻域内，直径随 $v\to0$ 一致趋零。问题可对 $\theta$ 局部化，有限个局部解由唯一性粘合。
(ii) *$\Sigma$ 附近.* 以 $s$ 为单位重标度，由 P1(iv) 数据与平坦数据在 $C^k$ 中相差 $O(s^{1/2})$，Cauchy 稳定性给出 $\bar O$ 的 $100s$-邻域中的解；切向导数一致有界。由此得到从 $S_t$ 出发的外行锥段 $v\in[0,s]$ 上的特征数据：$\underline{\hat\chi}=O(s^{-1/2})$，其余 $O(1)$（$\mathrm{tr}\underline\chi$ 由 Raychaudhuri 积分）。
(iii) *闭曲面延拓.* 长方向的数据是 $F_t$ 在 $\theta_0$ 附近的内蕴几何。自由数据为行列式归一的角向度量 $\hat\gamma(\theta,s')$ 与角截面 $s'=0$ 上的 $\gamma,\mathrm{tr}\chi,\mathrm{tr}\underline\chi,\eta$。在 $\theta_0$ 的小邻域保留真值；向外先过渡到 $\theta_0$ 处的值，再在正交标架中把剪切乘以截断 $0\le\zeta\le1$，延到整个 $\mathbb S^2$，初始扩张取 $\theta_0$ 处值。由 $\partial^2\sqrt{\mathcal A}=-\frac12|\hat\chi|^2\sqrt{\mathcal A}$ 与 Sturm 比较，截断只减弱聚焦，故到 $\bar s(\theta_0)$ 前（略延长）$\mathcal A\ge c>0$，数据满足定理假设，$I=\bar s$。由 (i) 与依赖区域，原邻域内的解不受延拓方式影响。
(iv) *一致收敛.* 度量的 $\partial_v$ 在 $L^2_v$ 中有界，故在 $v\le s$ 内变化 $O(s^{1/2})$；$\eta,\mathrm{tr}\chi$ 等 $L^\infty$ 有界；由 Codazzi 与 Gauss 方程，除脉冲方向的 $\underline\alpha$ 外曲率为 $O(s^{-1/2})$。双零标架与 $l$-平行标架在层内相差 $O(s)$ 加固定光滑变换。
(v) *主项.* 沿 $k$ 的输运方程中唯一的 $O(s^{-1/2})$ 右端是 $-\frac12\mathrm{tr}\chi\,\underline{\hat\chi}$，被 $\mathcal A^{1/2}$ 吸收：$\partial_{s'}(\mathcal A^{1/2}\underline{\hat\chi})=O(1)$（平行标架，仿射规范）。∎

### 6.4 引理 P3（$H^1$ 范数的几何下界）
**引理 P3.** 在 P2 情形下，设 $V''\subset M_{D_s}$ 为 $(b,n)$ 型图卡，与 $D$ 的图卡 $V$ 满足引理 C 的假设（$\mathcal C=M_D\setminus J^+(A_t)$），$\mathcal K'\subset\mathcal K\cap V\cap\{-b\le x_0\le-b/4,|x|\le1.4b\}$ 紧。固定常数 $H_1$，令 $\mathcal K'_{H_1}=\{q\in\mathcal K':H(q)\le H_1\}$，$\omega''=-g(k,\partial_0'')$。则
$$\mathcal E'':=\int_{\mathcal K'_{H_1}}\mathsf a_0(\theta)^2\,\omega''^2\,ds'd\theta\ \le\ C(\Gamma_0)\,n+o_{s\to0}(1),$$
$C(\Gamma_0)$ 与 $D,\mathcal K,H_1$ 无关，$o(1)$ 依赖它们。

*证明.* 设 $E_a=(k,e_A,l)$ 为 P2 的标架，$J_a$ 为 $E_a$ 在 $V''$ 中的分量。在 $\mathcal K'_{H_1}$ 上 $|J|,|J^{-1}|\le C_1=C_1(\mathcal K,H_1)$，与 $s$ 无关。沿 $l$：$\partial_vJ_a^\mu=-\Gamma''^\mu(J_l,J_a)$；层体积元为 $\simeq dK\,dv$，$dK=\mathcal A\,ds'd\theta$，$\int dK\int_0^s|\Gamma''|^2dv\le Cn$，故 $\int_0^s|\Gamma''|dv\le s^{1/2}(\int_0^s|\Gamma''|^2dv)^{1/2}$ 除 $dK$-测度 $O(ns/\kappa^2)$ 的 $q$ 外 $\le\kappa$（$\kappa=\kappa(C_1)$ 固定小），对其余 $q$ 有 $|J|\le2C_1$ 于整条横截线，且该线留在 $V''$（位移 $O(s)$；像在 $M_{D_s}$ 的紧集中，不能碰到图 $f''$）。
取截断 $\zeta=\zeta(J)$（$|J|,|J^{-1}|\le2C_1$ 时为 $1$，超过 $4C_1$ 时为 $0$），并乘固定光滑截断 $\chi(x'')$ 与 $\mathcal K$ 上的切向截断（在 $\mathcal K'$ 上为 1）。令 $k''=k/\omega''$，$l''$ 为 $\mathrm{span}(k,\partial_0'')$ 中满足 $g(k'',l'')=-1$ 的零向量，$e_A''=e_A+c_Ak\perp\partial_0''$；它们是 $J$ 与 $g''$ 的光滑函数，在 $V''$ 中分量由普适常数界定，且 $l''=\omega''(l+c^Ae_A+\frac12|c|^2k)$。取
$$\Psi=s^{1/2}\,\zeta\chi\,\mathsf a_0\mathcal A^{-1/2}\,\Gamma_0'(v/s)\,P^{AB}\ l''\otimes e''_A\otimes l''\otimes e''_B .$$
在 $V''$ 坐标中 $\mathrm{Riem}=\partial\Gamma''+\Gamma''*\Gamma''$，分部积分得
$$\Big|\int\langle\mathrm{Riem},\Psi\rangle\Big|\le C\int|\Gamma''||\partial''\Psi|+C\int|\Gamma''|^2|\Psi| .$$
*左端.* $R(l,e_A,l,e_B)=-\partial_v\underline\chi_{AB}+O(|\underline\chi|^2)$（符号按约定），主项 $s^{-3/2}\mathsf a_0\mathcal A^{-1/2}P_{AB}\Gamma_0'(v/s)$。故 $\langle\mathrm{Riem},\Psi\rangle$ 的主项为 $s^{-1}\zeta\chi\,\omega''^2\mathsf a_0^2\mathcal A^{-1}\Gamma_0'^2\ge0$，积分为 $c(\Gamma_0)\tilde{\mathcal E}(1+o(1))$，$\tilde{\mathcal E}=\int\overline{\zeta\chi}\,\omega''^2\mathsf a_0^2\,ds'd\theta$，$\tilde{\mathcal E}\ge\mathcal E''-o(1)$（上划线为对 $v$ 的加权平均）。其余曲率分量与 $|\underline\chi|^2$ 项为 $O(s^{-1})$，乘 $|\Psi|\le C_{1}s^{1/2}$ 与层体积 $O(s)$，贡献 $O(s^{1/2})$。
*右端.* $\int|\Gamma''|^2|\Psi|\le C_1s^{1/2}n$。$\partial''\Psi$ 中 $\Gamma_0''$ 项：$|\partial''v|\le C\omega''$，该项 $L^2$ 范数平方 $\le C(\Gamma_0)\tilde{\mathcal E}$。其余项 $\le C_1|s^{1/2}|(|\Gamma''|+s^{-1/2}+1)$（$\partial''J=O(|\Gamma''|+|\nabla E|)$，$|\nabla E|=O(s^{-1/2})$），与 $|\Gamma''|$ 配对 $\le C_1(s^{1/2}n+n^{1/2}s^{1/2})\to0$。
合并：$c\tilde{\mathcal E}\le C n^{1/2}\tilde{\mathcal E}^{1/2}+o(1)$。∎

### 6.5 定理 N 的证明
**可数分解.** 令 $\mathfrak M=\{(D,q):D\in\mathscr D,\ q\in I^+(\Sigma)\subset M_D\}$，用 $(D,x,v)\mapsto\exp^D_x(v)$ 赋商拓扑（该映射为开映射），第二可数。图卡 $V$ 限制在 $\mathcal S$ 上给出 $\mathcal S\to\mathfrak M$ 的连续映射，此类映射的空间（紧开拓扑）第二可数。故对固定 $n\in\mathbb N$，$b=1/j$，可用可数多个小邻域 $\mathcal N_i$ 覆盖全部 $(D,V|_{\mathcal S})$，使同一 $\mathcal N_i$ 中任意两者（经 Cauchy 稳定性的近等距比较）在 $\mathcal S$ 上坐标相差 $\le\varepsilon_0b$。令 $E_i$ 为存在 $(b,n)$ 型图卡 $V$ 使 $(D,V|_{\mathcal S})\in\mathcal N_i$ 的 $D$ 之集；$E_i^+\subset E_i$ 要求该 $V$ 还满足 $|\mathcal V\cap\{|x|<b/8\}|>0$。$\mathcal V=\bigcap_t\Omega_t$ 是 $G_\delta$ 集，可测。若 $D$ 有某个延拓其可见集在某图卡中正测度，在密度点取小盒，知 $D\in\bigcup_iE_i^+$。

**好环.** $\mathscr G_J=\{D:\exists R\ge J,\ [R/2,8R]\text{ 为好环}\}$ 开；含 $\mathscr D^\infty$，故稠密。$\mathscr G_\infty=\bigcap_J\mathscr G_J$ 是剩余集。

**断言.** 对每个 $i$ 及非空开集 $\mathcal O\subset\mathscr D$，有非空开集 $\mathcal O'\subset\mathcal O$ 使 $\mathcal O'\cap E_i^+\cap\mathscr G_\infty=\emptyset$。由此 $E_i^+\cap\mathscr G_\infty$ 无处稠密，$\bigcup_iE_i^+$ 贫乏，定理得证。

若 $\mathcal O\cap E_i^+\cap\mathscr G_\infty=\emptyset$，取 $\mathcal O'=\mathcal O$。否则取 $D$ 属于它，$V$ 为相应图卡，$m=|\mathcal V\cap\{|x|<b/8\}|>0$。
(1) *选方向.* 取好环半径 $T=R$ 充分大。好环上 $S_t$ 沿 $k$ 的初始扩张为 $-\frac2t(1+o(1))<0$，由命题 5 有 $t\in[T,2T]$、$|\Theta_g|\ge cm/b$、$\Delta s_\theta\le Cb\,y(T)/(mT)$。取紧集 $\Theta_c\subset\Theta_g$，$|\Theta_c|=c'\min(m/b,1)$，使终点参数连续依赖 $\theta$（Lusin），再取小开邻域 $O$，$|O|\le2|\Theta_c|$，使相应生成元段全都严格在割点之前，得紧集 $\mathcal K$。$\mathcal K'$ 为 $\theta\in\Theta_c$、高度从 $-b$ 到 $-b/4$ 的部分（$|x|\le1.4b$ 自动成立）。
(2) *选能量.* $\mathsf a_0^2\le e_0$，支于 $O$，在 $\Theta_c$ 上 $=e_0$，$e_0=C_*(n,m,b)\,y(T)/T$。因 $y(T)\to0$，$e_0=o(1/T)$，于是 $(t^{2q_1}+t^{2w})e_0+(t^qe_0)^2\to0$，由 P1，$T$ 大、$s$ 小时 $D_s\in\mathcal O$。
(3) *矛盾.* 设 $D_s\in E_i$，图卡 $V''$。$\mathcal C=M_D\setminus J^+(A_t)$ 是 $M_D$ 与 $M_{D_s}$ 公共的开过去集（因 $D_s=D$ 于 $B_t$），$\mathcal K\subset\partial\mathcal C$；$T$ 大时 $\mathcal S$ 的像在 $\mathcal C$ 中。引理 C 给出 $\mathcal K'\subset V''$（取极限）及 $|\varphi-\mathrm{id}|\le C\varepsilon_0b$。故对每个 $\theta\in\Theta_c$，
$$\int_{\mathcal K'_\theta}\omega''ds'\ \ge\ c\,\Delta a''_\theta\ \ge\ c(\tfrac34b-C\varepsilon_0b)\ \ge\ c_2b .$$
由 (3.3)（用于 $V''$，前沿 $\partial\mathcal C$ 在 $V''$ 中同样是 Lipschitz 图），$\{q\in\mathcal K':G(q)>G_0\}$ 上 $\int\mathcal A\omega''ds'd\theta\le Cn/G_0$（Chebyshev：$V''$ 竖直线 Fubini）。$\mathcal A\ge c_{\mathcal K}>0$ 于 $\mathcal K'$，取 $G_0=G_0(\mathcal K,n)$ 大，则至少一半 $\theta\in\Theta_c$ 在 $\{G\le G_0\}$ 上仍有 $\int\omega''ds'\ge\frac12c_2b$。由引理 C′，$\{G\le G_0\}\subset\mathcal K'_{H_1}$，$H_1=H_1(\mathcal K,G_0)$ 与 $s$ 无关。Cauchy–Schwarz：
$$\mathcal E''\ \ge\ e_0\cdot\tfrac12|\Theta_c|\cdot\frac{(c_2b/2)^2}{\sup\Delta s_\theta}\ \ge\ c\,e_0\,|\Theta_c|\,\frac{b\,m\,T}{y(T)}\ =\ c\,C_*|\Theta_c|bm .$$
取 $C_*$ 使右端 $\ge2C(\Gamma_0)n+2$，与 P3（$s\to0$）矛盾。故存在小 $s$ 使 $D_s\notin E_i$。
(4) *开性.* 对固定的这个 $s$，论证只用到 $M_{D_s}$ 的一个紧子集（$\mathcal S$ 的像、$\mathcal K$、层 $\mathcal L_s$ 及它们在 $\Sigma$ 之后的过去），所有不等式严格。对 $D_s$ 的小邻域 $\mathcal O'\subset\mathcal O$ 中的 $D''$，由 Cauchy 稳定性把 $V$ 的相关紧部分、$\mathcal K$ 与 $\mathcal L_s$ 近等距地移到 $M_{D''}$，同一论证给出 $D''\notin E_i$。∎

**推论（化约）.** 称 (LOC)：对 $\mathscr D$ 中泛型 $D$，$(M,g)$ 没有 $C^0\cap W^{1,2}_{loc}$ 延拓，使某边界图卡中局部边界点有正三维测度。则在 $\mathscr D$ 中，**原猜想 $\Longleftrightarrow$ (LOC)**（$\Leftarrow$：延拓若存在则有边界图卡，图卡底有正测度，由定理 N 其中几乎处处为局部点）。更细一点：在图卡中 $L_R:=\{x:P_x\cap\Sigma\subset B_R\}=\{x:W_R(x)\ge f(x)\}$ 是闭集，局部点集为 $\bigcup_{R\in\mathbb N}L_R$。于是 (LOC) 等价于可数多个命题 (LOC$_R$)，$R\in\mathbb N$：泛型 $D$ 没有使 $|L_R|>0$ 的 $C^0\cap W^{1,2}_{loc}$ 图卡。$x\in L_R$ 时 $P_x\subset D^+(B_R)$，故 (LOC$_R$) 由下述只涉及 $D|_{B_R}$ 的更强命题推出：泛型紧球数据的 $D^+(B_R)$ 中，不存在形如 $V\cap\bigcup_{x\in L}P_x$（$|L|>0$）且 $\int|\partial g|^2<\infty$ 的区域，其中 $V$ 为 $C^0$ 图卡。（(LOC$_R$) 本身不完全只依赖 $D|_{B_R}$，因为图卡在 $L_R$ 之外的部分可伸出 $D^+(B_R)$。）这个紧球命题与无穷远处渐近性、Kerr 稳定性都无关。

### 6.6 对 (LOC) 的进一步拆分：类空部分有内蕴的体积判据（$C^0$ 门槛）
对边界图几乎每点 $f$ 可微（Rademacher）；图非时序，故切平面（关于 $\tilde g$）或类空或零。分别称**类空点**、**零点**。由命题 1 的论证，可见点不可能严格类空（局部 $f\ge-\sigma|x|$ 时）。令 $\tau(q)$ 为 $M$ 中从 $q$ 出发的未来类时曲线长度上确界。

**命题 6.** 设 $\tilde M$ 为任一 $C^0$ 延拓，某边界图卡中 $L_R$ 内类空点有正三维测度。则
$$\liminf_{\delta\to0}\ \delta^{-1}\,\mathrm{vol}_g\{q\in D^+(B_R):\tau(q)\le\delta\}>0 .$$
等价地：若沿某列 $\delta_j\to0$ 左端体积为 $o(\delta_j)$，则任何 $C^0$ 延拓（更不必说 $C^0\cap W^{1,2}_{loc}$）的 $L_R$ 几乎处处由零点组成。
*证明.* 对 $\sigma,1/k$ 有理，令 $E_{k,\sigma}$ 为 $L_R$ 中满足下述条件的 $x$：在以 $(f(x),x)$ 处 $\tilde g=\eta$ 的线性规范化坐标下，$|f(x')-f(x)|\le(1-2\sigma)|x'-x|$ 对 $|x'-x|<1/k$ 成立。类空点集含于可数个 $E_{k,\sigma}$ 之并，故某个有正测度；在它的密度点取新图卡，线性规范化并缩小，使 $|\tilde g-\eta|\le\varepsilon\ll\sigma$，此时对该图卡中正测度多的 $x\in E$ 有 $|f(x')-f(x)|\le(1-\sigma)|x'-x|$。对 $x\in E$、$0<s<s_0$，取 $q=(f(x)-s,x)$。从 $q$ 出发的未来因果曲线升高 $h$ 时 $|\Delta x|\le(1+C\varepsilon)h$，留在 $V$ 中要求 $-s+h<(1-\sigma)(1+C\varepsilon)h$，故 $h\le2s/\sigma$；它不碰图卡侧面，所以整条留在图卡中，长度 $\le Cs/\sigma$，即 $\tau(q)\le Cs/\sigma$。又 $x\in L_R$ 给出 $q\in P_x\subset D^+(B_R)$。于是 $\{\tau\le\delta\}\cap D^+(B_R)$ 含 $\{(f(x)-s,x):x\in E,0<s<c\sigma\delta\}$，体积 $\ge c\sigma|E|\delta$。∎

*核对.* Schwarzschild $r\to0$ 的有界 $t$ 区域：$\tau\sim r^{3/2}$，体积 $\sim r^3\sim\delta^2=o(\delta)$；非平坦 Kasner：$\tau\sim t$，体积 $\sim t^2$。二者都属"塌缩"，其类空边界点被排除（$C^0$ 门槛）。正则类空切片（可延拓）给出体积 $\sim\delta$，判据不误判。更一般地，设某区域 $t\in(0,T]$ 有零位移叶层 $g=-n^2dt^2+\bar g_t$，体积元 $n\,w(t,x)\,dt\,dx$，奇点在 $t\to0$（时间朝 $t$ 减小）。沿 $x=$ 常数有 $\tau\ge\int_0^tn\,ds$，故 $\{\tau\le\delta\}\subset\{\int_0^tn\,ds\le\delta\}$，体积 $\le\delta\int\sup_{\int_0^tn\le\delta}w\,dx$。所以只要空间体积密度 $w\to0$（在紧的 $x$-区域上受控收敛），体积条件就成立，不需要收缩率信息：任何"挤压"型类空奇性在 $C^0$ 门槛下都没有正测度的类空延拓边界点。这与可延拓的挤压例子相容：平坦 Kasner $(1,0,0)$、Milne、Misner、Taub–NUT 都有 $w\to0$，它们的延拓边界恰为零面或光锥。因此"类空/零"的二分是真实的分界，零的部分不能只靠体积排除。
零点情形不能同样处理：若边界为零超平面，深度 $s$ 处 $\tau\sim(sb)^{1/2}$，体积 $\sim\delta^2$，与塌缩类空奇性同阶。
*先例.* 用体积与固有时间之比判断低正则不可延拓的思想已有：P. Le 2507.23097、2508.03263 比较小时序菱形的体积与顶点距离（与此处的终端带不同）；Cacciatori–Ursino 2308.00080v3 对真空 $T^3$-Gowdy 用"边界类时领带的体积"对"收缩角锥的体积"得 $C^2$ 不可延拓，与此处的体积比较同类（经 C 席引用得知，已看摘要与该步证明）；同轮席 C 的定理 K 在 $W^{1,1}$ 级用终端带体积（此线索来自读 C.md §4bis，命题 6 的证明是我另写的）。命题 6 只是把它写成对任意 $M$ 与局部可见性分解相容的形式。同轮席 A 的命题 G 用另一判据（曲率 I 型爆破）得到同样的"只能以几乎处处类光的方式越过"，与此处互相印证：体积条件管"挤压"，I 型条件管"标度不变的曲率爆破"，两者互不包含。

**综合.** 由此，在 $\mathscr D$ 中，若泛型 $D$ 满足体积塌缩条件（对每个 $R$ 沿某列 $\delta_j$ 为 $o(\delta_j)$），则原猜想等价于 (LOC-n)：泛型 $D$ 没有 $C^0\cap W^{1,2}_{loc}$ 延拓，使边界图卡中**局部的零点**有正测度。也就是说，剩下的只有局部裸奇性或坍缩中心发出的零边界。体积塌缩条件本身对泛型大初值未知。

### 6.7 加权光滑拓扑下的条件性版本（指数蓝移时）
令 $\mathscr D_S$ 为强渐近平坦真空初值，拓扑取全部加权半范 $p_k=\sup_{|\alpha|\le k}(|x|^{1+|\alpha|}|\partial^\alpha(h-\delta)|+|x|^{2+|\alpha|}|\partial^\alpha K|)$ 与 $C^\infty_{loc}$。它是 Fréchet 空间闭子集的开子集，Baire。

**条件 (EB)（对 $D$ 与图卡 $V$，$|\mathcal V\cap\{|x|<b/8\}|\ge cb^3$，$\int_V|\Gamma|^2\le\varepsilon b^2$）.** 有 $\kappa>0$，$T_j\to\infty$，$t_j\in[T_j,2T_j]$，$\Theta_j\subset S_{t_j}$ 紧，使
 (1) $\int_{\Theta_j}\mathcal A^*_\theta d\theta\ge cb^2$，$\Delta s_\theta\le e^{-\kappa T_j}$，且 $\mathcal A_\theta\ge\frac12\mathcal A_\theta^*$ 于高度 $[-b,-b/4]$ 段；
 (2) *子指数几何*：对任意 $\delta>0$、$N\in\mathbb N$，令 $s=e^{-\delta T_j}$，$\mathsf a_0=s^N\bar{\mathsf a}$（$0\le\bar{\mathsf a}\le1$，在 $\Theta_j$ 上为 1），存在 $D_j\in\mathscr D_S$，$D_j=D$ 于 $B_{t_j}$，$p_k(D_j-D)\le s^{N-k-1}e^{o(T_j)}$，且两个发展含 P2 型的层，用 $(\theta,s',v)$ 识别；横截方向 $l$ 与截面标架可选得适应于 $V$：高度 $[-b,-b/4]$ 段上 $(\omega^{-1}k,e_A,\omega l)$ 在 $V$ 中的分量 $\le C$（等价于 $V$ 中的 $k$-旋转参数 $|c^A|\le C/\omega$；于是层在 $V$ 中的厚度 $\lesssim s/\omega$，不会离开图卡）；在各自沿 $l$ 平行延拓的标架中，两个度量之差 $\le s^{1/2}\mathsf a_0e^{o(T_j)}$，标架的切向协变导数、$R_D$ 的分量、$\bar{\mathsf a}$ 的导数都 $\le e^{o(T_j)}$；曲率差满足
 $$R_{D_j}(l,e_A,l,e_B)-R_D(l,e_A,l,e_B)=-s^{-3/2}\mathsf a_0\mathcal A^{-1/2}P_{AB}\Gamma_0'(v/s)+O(s^{-1/2}\mathsf a_0e^{o(T_j)}),$$
 其余分量之差 $O(s^{-1/2}\mathsf a_0e^{o(T_j)})$；上述条件对 $D_j$ 的小邻域中的初值仍成立（有限区域 Cauchy 稳定性）。

**定理 N$_S$（条件性）.** 设 $\mathcal U\subset\mathscr D_S$ 开，且每个 $D\in\mathcal U$ 的每个上述类型的 $C^0\cap W^{1,2}_{loc}$ 图卡都满足 (EB)。则 $\mathcal U$ 中有剩余集，其中每个 $D$ 的任何 $C^0\cap W^{1,2}_{loc}$ 延拓的可见边界点在边界图卡中为三维零测集。不需要任何 Price 律型下界。

*证明.* 可数分解同 §6.5，$E_i^+$ 中另要求 $\int_V|\Gamma|^2\le\varepsilon b^2$ 与 $|\mathcal V\cap\{|x|<b/8\}|\ge cb^3$（在密度点取小 $b$ 总可安排，见引理 C″ 后）。设 $\mathcal O\subset\mathcal U$ 开，$D\in\mathcal O\cap E_i^+$，图卡 $V$。$\mathcal O$ 只检验有限个 $p_k$；取 $N\ge k+3$，再取 $\delta$ 使 $2\delta N<\kappa/2$，则 $j$ 大时 $D_j\in\mathcal O$。断言 $D_j$ 的小邻域与 $E_i^+$ 不交。设 $D''$ 在该邻域中、属于 $E_i^+$，图卡 $V''$。
*两个图卡、同一个检验系数.* 由引理 C、C″，除前沿上 $dx$-测度 $\le C\varepsilon b^3$ 的集合外 $H\le C_2$。在层上（参数 $(\theta,s',v)$）令 $J_V$ 为 $D$ 的平行标架在 $V$ 中的分量，$l_V,e_{V,A}$ 为 §6.4 用 $\partial_0$ 规范化的标架，$l_V=\omega(l+c^Ae_A+\frac12|c|^2k)$，$e_{V,A}=e_A+c_Ak$，系数是 $J_V$ 的函数。用**同一组系数函数**在 $D$ 与 $D''$ 上定义
$$\Psi=s^{1/2}\mathsf a_0\mathcal A^{-1/2}\,\zeta\,\chi\,\Gamma_0'(v/s)P^{AB}\,l_V\otimes e_{V,A}\otimes l_V\otimes e_{V,B},$$
$\zeta$ 为截断，依赖两图卡间规范化标架的变换矩阵（$|\cdot|\le2C_2$ 处为 1）。在支集上 $\Psi$ 在两图卡中的分量都 $\le Cs^{1/2}\mathsf a_0\mathcal A^{-1/2}$。
*上界（对每个图卡分别用）.* 分部积分得 $|\int\langle\mathrm{Riem},\Psi\rangle|\le C\|\Gamma\|_{L^2}\|\partial\Psi\|_{L^2}+C\|\Gamma\|_{L^2}^2\|\Psi\|_\infty$。$\partial\Psi$ 的主项来自 $\Gamma_0'(v/s)$，平方积分 $\le C\mathsf M$，$\mathsf M:=\int\mathsf a_0^2\bar\zeta\,\omega^2ds'd\theta$；系数的导数 $\lesssim|\Gamma_V|+|\Gamma''|+\omega e^{o(T_j)}$（沿 $l$ 平行，故只有切向导数进入），贡献 $\le Cs^{1/2}s^Ne^{o(T_j)}+C s\,e^{o(T_j)}\mathsf M^{1/2}$。因此两个积分都 $\le C(b,\varepsilon)\mathsf M^{1/2}+o(1)$。
*下界（对差）.* 背景曲率对两者相同，相减后只剩脉冲：$\int\langle\mathrm{Riem}_{D''},\Psi\rangle-\int\langle\mathrm{Riem}_D,\Psi\rangle\ge c(\Gamma_0)\mathsf M(1-o(1))-o(1)$；误差来自其余分量（相对大小 $s\,e^{o(T_j)}$）与 $R_D$ 乘体积元之差（$\omega^2s^{1/2}\mathsf a_0\cdot s^{1/2}\mathsf a_0e^{o(T_j)}$，对 $v$ 积分后相对大小 $s^2e^{o(T_j)}$）。
*矛盾.* 于是 $\mathsf M\le C(b,\varepsilon)$。另一方面 $dx\simeq\mathcal A\omega ds'd\theta$，坏集贡献 $\int_{\rm bad}\mathcal A\omega ds'd\theta\le C\varepsilon b^3$，由 (1) 对加权测度 $\mathcal A^*d\theta$ 至少一半的 $\theta\in\Theta_j$ 有 $\int_{\rm good}\omega ds'\ge cb$，故（$\mathcal A^*\le1$）
$$\mathsf M\ge s^{2N}\int_{\rm half}\frac{(cb)^2}{\Delta s_\theta}d\theta\ge cb^4\,e^{(\kappa-2\delta N)T_j}\to\infty .\ ∎$$

*说明.* (a) 用"两个可延拓发展相减"消去背景这一步，思路取自上述 OpenAI 预印本（它用平均和乐，此处用积分型弱曲率检验）；我读到它之后才写出本节。 (b) (EB) 只含上界型信息与指数蓝移，预期对次极端 Kerr 型 Cauchy 视界成立；这里**没有**对任何一类动态解验证 (EB)，所以不声称新的无条件结论。 (c) 极端情形 $\kappa=0$，论证失效，与 Gajic–Luk 的 $W^{1,2}$ 可延拓结果相容。 (d) 与 OpenAI 稿相比，本条件版不限于固定 Kerr 的邻域，把"远离 Kerr 的可见边界"归结为 (EB)。同轮席 E 的命题 11 把 [OpenAI] 的论证局部化到 $i_+$ 附近（含单端），席 B 的推论 G3 也用两解比较；它们的假设写成双零结构，结论更具体，本节只用边界图卡与前沿、假设更抽象。三者写作时间交错，不主张先后。

## 7. 首个实质缺口与通往原命题的距离
1. **首个实质缺口：(LOC)。** 对 $P\cap\Sigma\subset B_R$ 的局部边界点没有任何排除机制。§3 的放大来自"无穷长的信号源在有限时间内收完"；局部类中信号源的总长可以有限，迭代的输入 $K=T/\Lambda$ 不能任意大。(LOC) 包含：渐近平坦真空坍缩中局部裸奇性后的边界（弱宇宙监督的局部形式）、单端坍缩中心发出的零边界、以及"类空边界处度量仍 $C^0\cap H^1$"的可能性。后者即使用有界 $L^2$ 曲率定理也排除不了：该定理的延拓准则需要切片上曲率 $L^2$ 有界，$\Gamma\in L^2$ 比它低一阶导数。
   为什么蓝移在这里原则上不够：若边界在 $p$ 附近严格类空且图卡光滑到边界，则 (3.1) 中 $\partial_tW_t$ 有正的上下界，$\omega$ 有界，没有放大。§6.6 命题 6 用体积条件处理其中的类空部分，但该条件对泛型大初值未知；零的部分完全没有处理。所以 (LOC) 需要一个非蓝移的机制（例如 $C^0\cap H^1$ 正则性下真空方程的刚性或适定性），我没有找到可用的现成工具。
   对局部的零边界（例如局部裸奇点 $p_0$ 发出的 Cauchy 视界），蓝移可以是无穷的，但方式不同（以下为启发式判断，未证）：信号源集中在 $\Sigma$ 的一个紧位置附近，与临界光线距离 $d$ 处的光线，其放大率在自相似模型中是 $d$ 的负幂 $d^{-\beta}$；而 $C^\infty_{loc}$ 拓扑下支于宽 $d$ 区域的小扰动，振幅必须小于 $d$ 的任意次幂。因此第 3–6 节的机制对局部零边界在光滑拓扑下不够，只在正则性低于某个由 $\beta$ 决定的有限阶时才够。这与球对称标量场的已知情形相符：Christodoulou 的不稳定性用粗糙（BV 导数）扰动证明，而 2605.16235 宣称这类自相似裸奇性在局部 Hölder 拓扑中非线性稳定，也说明 (LOC) 的零部分不是技术性遗漏。另一个佐证（只看了摘要）：球对称尘埃坍缩的裸奇性 Cauchy 视界附近，几何光学蓝移一致有界（1311.0268），即局部零边界甚至可以完全没有放大。An–Wu 2607.07134（只看了摘要）对 Einstein–标量场构造了无对称的裸奇性解，在内 Cauchy 视界处证到的是 $C^{1,\kappa/(1-\kappa)+}$ 不可延拓，这个门槛比 $C^0\cap W^{1,2}_{loc}$ 要求的延拓光滑得多；就我所知，没有结果说明这类边界在原题门槛下不可延拓。所以 (LOC) 的零部分若成立，应来自这类初值的非泛型性，而不是边界本身的奇性强度。
2. **拓扑。** $\mathscr D$ 在无穷远处不控制高阶导数。Dafermos–Luk（1710.01722 §1.4.1，"Instability"一段）对线性问题已指出：泛型有限能量解在 Cauchy 视界处不属于 $H^1_{loc}$ 可由 Gauss 束论证推出（Sbierski），但认为这个类过大，真正关心的是局域（正则）初值。定理 N 是这一现象的非线性、无背景假设版本，所以同样的批评适用：它按题面"适当拓扑"的字面要求给出泛型性，但**不应**当作对常用加权光滑拓扑下猜想的回答。换成 $C^\infty$ 加权拓扑后，可用频率受限（无穷远处尺度 $t$ 的扰动只能取 $\lambda\le t^{o(1)}$ 个波长），短脉冲近似是否有效取决于 $\mathcal K$ 附近的几何，需要指数蓝移（次极端性）与外部定量信息；极端 RN 内部紧支光滑扰动可 $W^{1,2}$ 延拓（Gajic CMP 2017；Gajic–Luk 1709.09137，$C^{0,1/2}\cap W^{1,2}$），说明此时一般可见边界点处结论本身可能不成立，只能指望外部的泛型性（趋于次极端 Kerr）来补。
   *一条补法（后来写成 §6.7 的条件性定理 N$_S$；下面保留当时的思路与障碍）.* 若 $D$ 的可见边界有指数蓝移（$\Delta s_\theta\le e^{-\kappa T}$，次极端 Kerr 内部即如此），而 $\mathcal K$ 附近在平行标架中的几何常数只是 $e^{o(T)}$，则可取脉冲宽 $s=e^{-\delta T}$、振幅 $\mathsf a_0$ 为 $s$ 的正幂。所需条件是 $\mathsf a_0^2e^{\kappa T}\to\infty$，这与对数据加有限阶、任意多项式权的导数范数趋零相容。所以在次极端情形，Baire 泛型的不可延拓性原则上**不需要** Price 律型的下界，只需上界型的几何控制。障碍：P3 中背景曲率与检验张量配对的误差，相对主项约为 $e^{o(T)}s^2/\mathsf a_0$（$V''$ 的标架只有 $H^1$ 正则性，不能靠消失矩继续降阶），故现有论证要求 $\mathsf a_0\gg s^2$，至多容许控制约两阶导数（$h$ 的 $C^2$ 级）的加权拓扑，到不了 $C^\infty$。补上它需要一个能把脉冲与背景分开的下界估计。
   *后来查到（23:52，由 A、E 两席稿件的引用得知，随后自行核对了原文陈述与引言）：* OpenAI 预印本 *Generic Future Inextendibility with Square-Integrable Connection Near a Fixed Kerr Spacetime*（2026-09-23，github.com/openai/math，未经同行评审）声称对每个固定 $0<|a|<M$ 在双端 Kerr 桥数据的加权**光滑**邻域内证明了此结论，方法正是"晚期波包 + Baire 纲"。它解决上述障碍的办法是比较**两个**可延拓发展在匹配观测点处的曲率块：背景项相消，每一个又由平均和乐估计为 $o(A_T)$。所以上面的思路不是新的；若该文成立，"拓扑"缺口在近 Kerr 双端情形已被填上，而本稿只在"不假定接近 Kerr"这一点上与它互补。
3. **定理 N 的核对。** P1、P2 与开性步骤需独立复审，见 §8。

## 8. 未核实项
- P1：证明按估计逐条写出，但全程由我一人推导；最该复查的是 (iii) 的 Morrey 双线性估计、(iv) 的"层状源无对数"与 (v) 的光滑性传播。
- P2：归结为引用 Luk–Rodnianski 定理；最该复查的是 (iii) 角向截断后的数据确实满足其全部假设，以及双零规范到平行标架的转换。
- 定理 N$_S$ 的证明写得较简，其中适应标架与截断的导数估计需复查；(EB) 未在任何动态解上验证，连精确 Kerr 也只是预期。唯一手算过的是其中 (1) 的模型：次极端 RN（非真空）的径向线 $v=T$，$k=-\partial_r$，在 Cauchy 视界正则的图卡里 $k^u=2/|F|\sim e^{\kappa_-(u+T)}$，故 $\omega\sim e^{\kappa_-T}$，$\Delta s\sim e^{-\kappa_-T}$；极端 RN 中 $|F|\sim (u+T)^{-2}$，只有 $\Delta s\sim T^{-2}$。数值核对：$Q/M=0.8$ 时 $T=40$ 到 $100$ 的指数率为 $3.750$，$\kappa_-=3.750$；$Q=M$ 时 $T=10^3$ 到 $10^5$ 的幂次为 $1.985,\,1.998$。
- 若 P1 或 P2 有误，定理 N 随之待定；定理 B、L、命题 1、5、6 与引理 C、C′、C″ 不受影响。
- 引理 P3 依赖 P2 的输出形式，本身的论证已写全。
- $\mathfrak M$ 的第二可数性与 $\mathcal N_i$ 的构造只写到一般拓扑层面；"开性"一步 (4) 用 Cauchy 稳定性的标准陈述。
- 定理 L 用 Sbierski 的高斯束定理（1311.2477 Thm 2.1、2.44，已核对陈述），对紧测地线段使用，条件 (2.3)/(2.47) 因紧性成立。
- 其他机器核对：平面模型 $h=\delta+s^{1/2}\mathsf a(x,y)P\Gamma_1(z/s)$、$K=\pm\frac12\partial_zh$ 的约束残差（sympy 展开，$s=10^{-2},10^{-4},10^{-6}$ 单点取值）：哈密顿与法向动量约束 $\sim s^{-1}$，切向动量约束 $\sim s^{-1/2}$，无 $s^{-3/2}$ 项，且两个 $s^{-1}$ 项之比为 $2$，正是零型能量–动量源的形式；层平均为 $-\mathsf a^2\int\Gamma_0^2\,dZ$（数值积分核对），即修正 $u$ 须补上正质量。与 P1(i) 一致。另对闵氏空间中椭球族 $S_t$ 数值核对了 (3.1)，四个随机点上差商与公式在六位小数内一致；又在 Schwarzschild（视界内 $r=1.2M$ 的竖直线，$\Sigma$ 为静态切片，$t=10M,50M,400M$）核对，两边均为 $(1-2M/t)^{-1}$；对一个轴偏离法向的锥支核 $\chi(z/|z|)z_iz_j|z|^{-3}$ 数值核对了 P1(iv) 用到的事实（二阶导核在平面上的积分为零，相对误差 $<10^{-9}$）。命题 6 的对照（1+1 维闵氏区域，$\delta=0.1,0.03,0.01$）：图 $f=\frac12\sin x$ 的 $\mathrm{vol}\{\tau\le\delta\}/\delta\approx0.96,0.96,0.92$，光锥 $f=-|x|$ 为 $0.076,0.025,0.007$，符合类空与零的二分。P2(iii) 的 Sturm 比较随机试 400 组剪切，无反例；引理 C 的五点反解随机试 2 万点（$b=1$），误差 $\le300\,\varepsilon_0$，故 $\varepsilon_0$ 须取得相应小（约 $10^{-4}$ 量级，仍是普适常数）。其余没有数值验证；没有第二人审过。

## 9. 用到的公开定理及其假设
- Sbierski 边界图卡：2409.18838 Prop. 1.3（$C^0$ 延拓、$M$ 整体双曲）。
- Sbierski 高斯束：1311.2477 Thm 2.1、2.44（时间定向整体双曲流形；紧段上几何常数有限）。
- Raychaudhuri 方程、割点与焦点的标准事实、整体双曲时空中 $J^\pm$(紧/闭集) 的闭性。
- Mao–Oh–Tao 2308.13031 Lemma 2.5（平坦背景线性化约束的锥支解算子，已核对陈述），用于 P1。
- Luk–Rodnianski 1301.1072 Thm 2 / 2009.08968 Thm 3.2、3.3（$\mathbb S^2$ 上双零特征初值，剪切沿短方向只需 $L^2$ 界，另一方向长度任意有限；已核对陈述），用于 P2。
- Calderón–Zygmund 算子的 $L^2$ 与 $A_2$ 加权 $L^2$ 有界性，用于 P1（Morrey 界已在文中直接证出）。
- Rademacher 定理、Lebesgue 密度定理，用于命题 6。
- Baire 范畴定理、Lusin 定理。

## 10. 优先权与相近工作
- 单观者的无界蓝移：Earman–Norton 1993、Etesi–Németi gr-qc/0104023 Prop. 6（Malament–Hogarth 时空）。
- 具体背景（RN、Kerr，含极端）上高斯束能量无界：Sbierski 1311.2477 Thm 3.7、3.16 及其极端版注记；Dafermos–Luk 1710.01722 §1.4.1 提到用此论证推出泛型有限能量波的爆破。
- 粗糙数据使蓝移不稳定性恢复：Dafermos–Shlapentokh-Rothman 1805.08764（$\Lambda>0$，线性）；球对称非线性版 Rossetti 2506.08075。
- **近 Kerr 情形的已宣称结果**：上述 OpenAI 预印本（Theorem 1.2：$p_{10}$ 小邻域、加权光滑拓扑、贫乏性、未来方向、原题门槛）。它在拓扑上强于定理 N，在初值范围上窄于定理 N（只含固定次极端旋转 Kerr 的邻域）。定理 N 的"晚期脉冲 + Baire"骨架与它同类，我在写成定理 N 之后才得知；证明细节未核。
- 本稿看来新的部分（做过若干次网页与 arXiv 检索，未见同样陈述；仍属有限检索，不作优先权断言）：对任意可见边界点、任意 $C^0$ 延拓的定理 B（含不依赖剩余时间衰减速度的迭代）；引理 C′ 的 boost 界；把因果律（前沿之前几何不变）与单侧短脉冲结合得到的、不假定接近 Kerr 的非线性贫乏性定理 N。

## 11. 试过但放弃的路线
0. *用体积判据排除局部的零点。* 若图上从 $p$ 出发没有零线段，则深度 $s$ 的点的未来在 $V$ 中高度 $h(s)\to0$，希望由此得 $\mathrm{vol}\{\tau\le\delta\}\gg\delta^2$，与塌缩奇性的 $\delta^2$ 矛盾。但 $\tilde g$ 只连续时 $\tau^2\lesssim s\,h+\epsilon(h)h^2$（$\epsilon$ 为连续模），第二项在 $h(s)$ 衰减慢时占优，得不到结论；即使 $\tilde g$ 为 Lipschitz 也只在 $h(s)\lesssim s^{1/2}$ 时可行。
1. *直接对 $E_{x,v,n}$ 证闭且无内点。* 在 $H^1$ 型拓扑中演化不连续（需 $H^2$ 级），在 $C^\infty$ 型拓扑中扰动又不够强。改用"紧集上 $C^\infty$、无穷远处弱"的拓扑后两者相容，因为扰动支集趋于无穷。
2. *高频极限加零尘回馈（Burnett/Touati）。* 回馈会改变生成元到达位置，选方向成为不动点问题，且焦散处无存在性。改用只从 $S_t$ 外侧入射的薄脉冲后，前沿之前的几何精确不变，回馈问题消失。
3. *只对一条测地线放薄束。* 束半径 $r_0$ 必须远小于几何尺度，环形约束要求能量 $\ll r_0$，与需要的能量 $\sim 1/T$ 冲突。改为在 $S_t$ 上一族面积有正下界的方向上放密度 $o(1/T)$ 的脉冲；代价是需要可见集正测度。
4. *用出射频率 $\omega$ 逐点有下界。* $\Gamma\in L^2$ 不控制沿单条测地线的频率。改用 $(\Delta a)^2\le\Delta s\int\omega^2ds$，仿射长 $\Delta s$ 与图卡无关。
5. *先假设延拓有 Dini 连续模以界定坐标转换的导数。* 引理 C′ 用 $\int H\,d\sigma\le Cb$ 与 $H^1$ 界代替，不再需要。
6. *单用均匀的 $\int\mathcal A\,ds$ 估计处理极薄可见集。* 会剩下"剩余时间双指数衰减"的例外；§3.3 的迭代把它去掉（线性情形）。非线性情形的零测可见集不影响 (LOC) 等价性。
