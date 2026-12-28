# 研究席 C：否定方向审查，以及由此转出的正面定理

## 0. 时间记录
- 准备始 2026-12-26 23:03:11；主攻始 23:10:17；主攻止 2026-12-27 00:10:21；有效 60.1 分钟。
- 异常：无工具中断；三次上下文压缩（时钟未停，压缩所占时间未单独计出）。23:19 骨架落盘（定理 A 的五步证明已完整成形）；**23:23 之后**才查到公开的高度相关先前工作（§8），此后稿件里凡借用均注明。

## 1. 一句话结论
没有否定原猜想，也没有证明它。得到：
(i) 对 Luk–Sbierski 2604.04877 Theorem 1.2 所覆盖的整类解（趋于次极端旋转 Kerr、视界上 s=+2 Teukolsky 场有假定上下界），弱零奇性 $\{\underline u_{CH}=0,u<u_f\}$ 不仅 $C^{0,1}_{loc}$ 不可延拓，而且 **$C^0\cap W^{1,s}_{loc}$ 不可延拓，任意 $s>1$**（含 Christodoulou 门槛 $s=2$），对延拓不设对称、场方程或边界辨识假设（定理 A+B）。并且所需的下界在视界特征数据的自然完备空间中是稠密 $G_\delta$ 条件（定理 H）。局部的"剪切 ⇒ 不可延拓"传递，Y. Li (hexagon 2612.01346, 2026-12) 已先有结果；本稿是另一条证明，并把它接到 2604.04877 的假设类上（同一时空类的 $p>1$ 结论，Iarochkin 等 Zenodo 25620798 已于 2026-12-25 先公布；近 Kerr 双端的 $s=2$ 泛型结论另有 OpenAI 2026-09-23 预印本，见 §8）。
(i′) 类空挤压奇性的一般 $C^0\cap W^{1,1}_{loc}$ 不可延拓判据（定理 K）：只用体积密度与最大收缩率，延拓不设对称或场方程。应用（均为"对该类中每个解"，除非注明泛型）：
- **单端 AF 坍缩的模型（定理 Q、推论 Q′）**：球对称 Einstein–无质量标量场，凡无裸奇性的光滑 AF 初值（Christodoulou：BV/AC 类中泛型），其 MGHD 未来不可延拓；对每个初值，延拓边界几乎处处只能来自中心裸奇性的零边界。
- 泛型 $T^3$-Gowdy 真空（定理 P）；真空 Bianchi IX 的二分：可延拓当且仅当为 Taub–NUT（定理 O）。
- 稳定大爆炸，扰动不设对称的开集（推论 R）；Fournodavlos–Luk 的无对称真空渐近 Kasner 解（推论 R′）。
- Alexakis–Fournodavlos 极化轴对称近 Schwarzschild 真空解（定理 N）；在外部输入下给出该对称类中双端 AF 数据的 Conjecture 3 结论（推论 N′）。

(i″) 组装工具：命题 T（外区不提供延拓，不用测地完备性）、推论 D″（几乎处处口径的归约）、§9 的单端条件性蕴含链；定理 I 把慢衰减 AF 数据的泛型下界条件性地归约为上界与渐近线性。

(ii) 一个字面层面的反例：若"渐近平坦"只要求完备且含一个 AF 端，而允许别的完备端，则命题在紧支扰动意义下稳定地为假（命题 E）。这**不是**对原题的否定，它说明原题必须理解为所有端都渐近平坦。
(iii) 其余反例机制逐条审查见 §6。

## 2. 定义与约定
**量词。** 数据：$(\Sigma^3,h,k)$ 光滑、完备、满足真空约束，$\Sigma\setminus K$ 为有限个 AF 端之并。$\mathcal D$ 为这类数据之集。猜想要求在某个"适当"拓扑下存在 residual（或开稠）的 $\mathcal G\subset\mathcal D$，使 $\mathcal G$ 中数据的 MGHD 不可延拓。
**延拓。** $\iota:(M,g)\to(\hat M,\hat g)$ 光滑等距嵌入，$\hat M$ 为同维连通光滑流形，$\hat g$ 连续非退化，$\iota(M)\subsetneq\hat M$ 开。三个门槛：
- $C^0$：只要 $\hat g$ 连续；
- $C^0\cap W^{1,s}_{loc}$：另要求图册中 $\partial\hat g\in L^s_{loc}$（$\hat g$ 连续时等价于 $\hat\Gamma\in L^s_{loc}$）；$s=2$ 为原题；
- $C^2$。
**未来边界** $\partial^+\iota(M)$：点 $\hat p\in\hat M\setminus\iota(M)$，存在 $C^1$ 类时曲线 $\sigma:[-1,0]\to\hat M$（端点处切向量也类时），$\sigma([-1,0))\subset\iota(M)$ 且在 $M$ 中未来指向，$\sigma(0)=\hat p$。整体双曲 $M$ 若有 $C^0$ 延拓，则 $\partial^+\cup\partial^-\neq\emptyset$（Sbierski 1507.00601）。所以只需排除各类 $\partial^\pm$ 点。
**注意**：若只要求"某条因果曲线的像收敛"，而不要求 $\hat p\in\partial^+$，结论不成立：Cameron–Sbierski 2511.13422 Example 4.1 的角点延拓可把所有 $u=$const 线并到一点，那里没有端点处类时的穿越曲线。
**常用图**（Sbierski 2409.18838 Prop. 1.3）：$M$ 整体双曲，$\hat p\in\partial^+\iota(M)$，则对任意 $\delta$ 有图 $(y^0,\vec y)$，$\hat p=0$，$\hat g(\hat p)=\eta$，$|\hat g-\eta|<\delta$，图内有 Lipschitz 函数 $f$，$\hat U_<:=\{y^0<f(\vec y)\}\subset\iota(M)$，图像 $\{y^0=f\}\subset\partial^+\iota(M)$ 且无时序关联。以下把 $\iota$ 略去，$\omega(r)\to0$ 表示 $\hat g$ 在所论点处的连续模，$e_0=\partial_{y^0}$。

## 3. 定理 A（抽象传递定理）
**设置 (N)。** $N=I_u\times(-v_0,0)_v\times S$，$S$ 为曲面（$S^2$，或坐标圆盘内部的紧子集上工作），
$$g=-2\Omega^2(du\,dv+dv\,du)+\gamma_{AB}(d\theta^A-b^Adv)(d\theta^B-b^Bdv),$$
$v<0$ 时光滑，$\Omega,b,\gamma$ 连续非退化地延到 $v=0$。$e_3=\partial_u$，$e_4=\Omega^{-2}(\partial_v+b^A\partial_A)$，$e_A=\partial_{\theta^A}$；$g(e_3,e_4)=-2$，$\nabla_{e_4}e_4=0$。在紧子集上
- (H1) $|\eta|+|\underline\eta|+|\underline\omega|+|\underline\chi|+|{\not\Gamma}|\le C$；
- (H2) $\int_{-v_0}^0\sup_{u,\theta}(|\chi|+|\partial_\theta b|)\,dv\le C$；
- (H3) $|\chi|+|\partial_\theta\chi_{AB}|\le C/|v|$。

设 $M$ 整体双曲，$N\subset M$ 开且因果凸（$x,y\in N\Rightarrow J_M(x,y):=J^+(x)\cap J^-(y)\subset N$）。

**定理 A。** 设 $\iota:M\to\hat M$ 是 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$，$\hat p\in\partial^+\iota(M)$，其穿越曲线 $\sigma$ 最终在 $N$ 中，且 $v\circ\sigma\to0$，$u\circ\sigma\to u_0\in \mathrm{int} I_u$。则 $\sigma$ 在 $\bar N=N\cup\{v=0\}$ 中有极限 $\tilde p=(u_0,0,\theta_0)$，且存在 $\tilde p$ 在 $\{v=0\}$ 中的邻域 $W$，使得对几乎所有以 $p_1\in W$ 为终点的 $e_4$-积分曲线，
$$\int|\chi|^{s'}dv<\infty,\qquad \forall\, s'\le s,\ s'<2 .$$

### 3.0 归约到 $M=N$，以及 $\bar N$ 中的初等事实
**不失一般性 $M=N$。** $N$ 因果凸，故 $J_N(x,y)=J_M(x,y)$ 紧，$N$ 自身整体双曲；$\iota|_N$ 是 $N$ 的延拓，且 $\hat p\in\partial^+\iota(N)$（$\sigma$ 最终在 $N$ 中，$\hat p\notin\iota(N)$）。以下 $M:=N$。这一步是必要的：在原来的 $M$ 中，$\{v=0\}$ 上靠近 $\tilde p$ 的点可能是 $M$ 的内点（例：$M=\mathbb R^{1+3}\setminus J^+(\tilde p)$，$N=\{v<0\}$），此时"边界映入图像"对 $\iota(M)$ 不真，但对 $\iota(N)$ 真。归约后，$z_n\in N$ 且 $v(z_n)\to0$ 时 $z_n$ 在 $M$ 中不收敛。
(F1) 因果未来曲线满足 $\dot u,\dot v\ge0$，$|\dot\theta-b\dot v|^2_\gamma\le4\Omega^2\dot u\dot v$，故 $|\Delta\theta|\le C(\Delta v+\sqrt{\Delta u\Delta v})$。所以 $x_n,y_n\to p_1\in\{v=0\}$ 时 $J_M(x_n,y_n)\to p_1$；而 $\Delta v\to0$、$\Delta u$ 有界时 $\Delta\theta\to0$。
(F2) 设 $x\in N$，$z_n\in N$，$z_n\to p_1\in\{v=0\}$，$\ell_n=d_M(x,z_n)\ge\ell_0>0$。则存在 $p_1$ 的邻域 $V$，$V\cap N\subset I^+(x)$。记作 $x\triangleleft p_1$。
*证。* 取单位速极大测地线 $\sigma_n$（在 $N$ 中）。$E=\sigma^4+\sigma^3$（对 $e_4,e_3$ 的分量）满足
$|\tfrac{d}{ds}\log E|\le C(E+|\chi|\dot v)$：含 $\chi$ 的唯一项是 $\chi_{AB}\sigma^A\sigma^B$，而 $|\sigma^A|^2\le4\sigma^3\sigma^4$（2409.18838 Prop. 3.6 的计算）。$\int E\,ds\le C(\Delta u+\Delta v)\le C$，故 $\log E$ 的总变差 $\le C$，又 $\ell_n\ge\ell_0$，所以 $E\le C/\ell_0$，$\dot u,\dot v\ge c(\ell_0)$。取弧长距终点 $\delta$ 处的点 $a_n$，$\delta$ 固定且小：切向量落在（近常度量的）类时锥的紧部分，坐标位移 $X_n$ 满足 $-g(X_n,X_n)\ge\delta^2/2$，$|X_n|\le C\delta$。于是从固定的 $a_n$（$n$ 大）到 $p_1$ 附近任何 $y\in N$ 的坐标直线段类时，且因 $v$ 沿线递增而留在 $N$ 中。$\square$

### 3.1 第一步：局部化与 $C^0$ 边界辨识
**引理 1。** 设 $\hat q$ 在图像上，球 $B$ 足够小，$x,y\in\hat U_<\cap B$，$y-x$ 满足 $|\Delta\vec y|\le\frac12\Delta y^0$。则 $J_M(x,y)$ 含于图内以 $x$ 为心、半径 $C|y-x|$ 的球，从而 $d_M(x,y)^2=-\eta(y-x,y-x)(1+O(\omega))$。
*证。* 线段 $c:[0,1]$ 类时。它在 $\hat U_<$ 内：若线段上有 $z^0\ge f(\vec z)$，则 $z$ 正下方（或等于 $z$）的图像点 $\ll y\ll y$ 正上方的图像点，违反无时序关联。令 $a_*$ 为使 $J_M(x,c(a'))$（$a'\le a$）含于开球 $B_{C|y-x|}(x)$ 的 $a$ 的上确界。含于图内时，它只由图内因果曲线组成，因而含于严格更小的闭球 $\bar B_{C'|y-x|}$；$J_M(x,c(a_*))=\overline{\bigcup_{a<a_*}J_M(x,c(a))}$，仍在此闭球中；由整体双曲性 $\bigcap_{a>a_*}J_M(x,c(a))=J_M(x,c(a_*))$ 紧，故可越过 $a_*$。所以 $a_*=1$。时间间隔的公式由与两个常度量 $\eta_{\pm C\omega}$ 比较得到。$\square$

记 $c_t=-te_0$。因 $\sigma$ 在端点处类时，图内有 $\sigma(s_1)\ll c_t\ll\sigma(s_2)$（先取 $s_1$，再取 $t$ 小，再取 $s_2$ 近 0），由 (F1) 得 $c_t\to\tilde p$。由引理 1，$d_M(c_t,c_{t'})\ge t/2$（$t'\to0$），故 $c_t\triangleleft\tilde p$。

**引理 2。** 存在 $\tilde p$ 的邻域 $W_0\subset\bar N$，使 $\iota|_{W_0\cap N}$ 连续延拓到 $W_0$，把 $W_0\cap\{v=0\}$ 映入图像；且对其中每个 $p_1$，竖直曲线 $\iota(p_1)-te_0\to p_1$。
*证。* (a) 设 $z_n\in N$，$z_n\to\tilde p$，$\iota(z_n)\to\hat z$，$\hat z$ 在图像上、离 $\hat p$ 足够近。记 $d_t=\hat z-te_0$，$\rho=|\hat z-\hat p|$。由引理 1，$c_{20\rho}\ll d_{10\rho}\ll c_{\rho'}$（$\rho'\ll\rho$），所以 $d_{10\rho}\in N$；$n$ 大时 $d_{10\rho}\le d_t\ll z_n$，故 $d_t\in N$ 对一切 $t\le10\rho$。$d_t$ 是 $M$ 中未来不可延的类时曲线，$u,v$ 单调有界，所以 $d_t\to\tilde q=(u',0,\theta_0)$，$u'\le u_0$（(F1)；若 $\tilde q\in N$ 则 $\hat z\in\iota(M)$，矛盾）。
*若 $u'<u_0$*：取 $x=d_t=(u_x,v_x,\theta_x)$。由引理 1，$n$ 大时 $d_M(x,z_n)\le2t$，且 $t''\to0$ 时 $d_M(x,d_{t''})\ge t/2$。令 $\varepsilon=u'-u_x\to0\ (t\to0)$。(F1) 给出 $t^2\le C\varepsilon|v_x|$。另一方面从 $x$ 到 $z_n$ 的坐标直线段 $\Delta u\approx u_0-u'=:U_0$，$\Delta v\approx|v_x|$，$|\Delta\theta|\le C(|v_x|+\sqrt{\varepsilon|v_x|})$，在 $t$ 小时类时，长度 $\ge c\sqrt{U_0|v_x|}$。于是 $2t\ge c\sqrt{U_0|v_x|}\ge c'\sqrt{U_0/\varepsilon}\,t$，$\varepsilon\to0$ 矛盾。
*所以 $u'=u_0$，$\tilde q=\tilde p$*：$d_t\triangleleft\tilde p$（(F2)，用 $d_M(d_t,d_{t''})\ge t/2$），$c_\tau\triangleleft\tilde p$。对任意固定 $\tau$，取 $t$ 小有 $c_\tau\ll d_t$，再取 $\tau''$ 小有 $d_t\ll c_{\tau''}$，故 $d_t\in J_M(c_\tau,c_{\tau''})\subset B_{C\tau}(\hat p)$。$\tau$ 任意，$\hat z=\hat p$。
(b) 若 $\iota$ 在 $\tilde p$ 处无极限 $\hat p$，则有 $y_n\to\tilde p$，$\iota(y_n)\notin B_\rho(\hat p)$（$\rho$ 可任意小）。在 $W_n\cap N$（$W_n\downarrow\tilde p$ 连通）内用道路连接 $c_{t_n}$ 与 $y_n$，取首次到达 $\partial B_\rho$ 的点 $z_n$。道路在图内不能越过图像（图像不在 $\iota(M)$ 中），故 $\iota(z_n)\in\hat U_<$；其极限 $\hat z$ 若在 $\hat U_<$ 中则 $z_n$ 收敛于 $M$ 内点，矛盾；所以 $\hat z$ 在图像上，由 (a) $\hat z=\hat p$，矛盾。
(c) 对 $\tilde p$ 附近的 $p_1$，$\iota(y_n)$（$y_n\to p_1$）的任一聚点 $\hat z$ 离 $\hat p$ 近且在图像上。同 (a)，$d_{10\rho}\in N$，$d_t\ll y_n$，故 $d_t\in N$，$d_t\to\tilde q_1$，且 (a) 的第一情形论证给出 $\tilde q_1=p_1$。以 $d_t$ 代替 $c_t$ 重复 (a)(b)，得唯一性与连续性。$\square$

### 3.2 第二步：沿 $e_4$-线的图位移满足 $\varepsilon^{1+o(1)}$
由 (H2)，$e_4$ 的流延拓为到 $\{v=0\}$ 的双 Lipschitz 同胚，每个 $p_1$ 是唯一一条 $e_4$-线 $z(\tau)$ 的终点；$\tau\in[-\varepsilon_0,0)$ 为仿射参数，$d\tau=\Omega^2dv$。固定 $p_1\in W_0$，作线性变换使 $\hat g(\iota(p_1))=\eta$，令 $y(\tau)=\iota(z(\tau))-\iota(p_1)$，$h(\varepsilon)=|y^0(-\varepsilon)|$。

**引理 3。** $h(\varepsilon/2)/h(\varepsilon)\to\frac12$。于是对任意 $\kappa>0$ 有 $h(\varepsilon)\le C_\kappa\varepsilon^{1-\kappa}$。
*证。* 令 $r=|y(-\varepsilon)|$，$q=\iota(p_1)-C_0re_0$（$C_0$ 固定大），由引理 2 $q\to p_1$。令 $D(\tau)=d_M(q,z(\tau))^2$，$\tau\in[-\varepsilon,0)$。
*(内蕴侧)* $D$ 局部 Lipschitz，在可微点由第一变分，对任一极大测地线 $\sigma:[0,1]\to N$（$q\to z(\tau)$），$D'(\tau)=-2g(\dot\sigma(1),e_4)=4\sigma^3(1)$，$\sigma^3=\dot u$。且 $\int_0^1\dot u\,dt=U:=u(p_1)-u(q)$，与 $\tau$ 无关，因为 $e_4$-线上 $u$ 不变。又
$$-2\tfrac{d}{dt}\sigma^3=g(\dot\sigma,\nabla_{\dot\sigma}e_4)=\chi_{AB}\sigma^A\sigma^B+O(1)\,|\sigma^A|\sigma^3+O(1)(\sigma^3)^2,$$
没有 $(\sigma^4)^2$、$\sigma^4\sigma^A$ 项（$\nabla_{e_4}e_4=0$，$g(\nabla e_4,e_4)=0$）。用 $|\sigma^A|^2\le4\sigma^3\sigma^4$ 得 $|\tfrac{d}{dt}\log\sigma^3|\le C\big((1+|\chi|)\sigma^4+\sigma^3\big)$，积分 $\le C\big(\int_{v(q)}^0(1+\sup|\chi|)dv+U\big)=o(1)$。故 $\sigma^3(1)=U(1+o(1))$，对 $\tau$ 一致，
$$D(\tau)=D(0^-)-4U|\tau|(1+o(1)).$$
*(图侧)* $\iota\circ z$ 因果，故 $-\eta(y,y)\ge-C\omega r^2$，$|y(\tau)|\le2r$；又不能有 $-\eta(y(\tau),y(\tau))\ge\delta r^2$，否则图内直线段给出 $z(\tau)\ll z(\tau')$（$\tau'\to0$），与 $u$ 相同矛盾。故 $\eta(y,y)=o(r^2)$。引理 1 给出
$$D(\tau)=C_0^2r^2-2C_0r|y^0(\tau)|+o(r^2).$$
比较并取 $\tau\to0$：$2C_0r|y^0(\tau)|=4U|\tau|(1+o(1))+o(r^2)$。$\tau=-\varepsilon$ 处 $|y^0|=(1+o(1))r/\sqrt2$，所以 $U\varepsilon\sim r^2$，进而 $|y^0(-\varepsilon/2)|=(\frac12+o(1))|y^0(-\varepsilon)|$。迭代得结论。$\square$

(此引理只用 $C^0$。它与 2511.13422 Example 5.2 的 $C^1$-不等价延拓相容：该处 $h(\varepsilon)\sim\varepsilon|\log\varepsilon|$。)

### 3.3 第三步：几乎每条 $e_4$-线上标架有界
缩小图使 $\hat\Gamma\in L^s$。体积元在 $\iota$ 下不变，在流坐标 $(u,v,\varphi)$（$\varphi$ 沿 $e_4$-线不变）中与 $du\,dv\,d\varphi$ 可比，故对 a.e. $(u,\varphi)$，$G:=(\int|\hat\Gamma|^sdv)^{1/s}<\infty$。令 $\mathcal E_\mu=\iota_*e_\mu\in\mathbb R^4$（图分量），$\mathcal E=(\mathcal E_3,\mathcal E_4,\mathcal E_1,\mathcal E_2)$。
沿线 $\frac{d}{d\tau}\mathcal E_4=-\hat\Gamma(\mathcal E_4,\mathcal E_4)$，$|\mathcal E_4|\le2\mathcal E_4^0$，故 $w=1/\mathcal E_4^0$ 满足 $|w'|\le C|\hat\Gamma|$，$w\in W^{1,s}$，$w(0)$ 存在。若 $w(0)=0$，则 $w\le CG|\tau|^{1-1/s}$，从而 $h(\varepsilon)=\int_{-\varepsilon}^0\mathcal E_4^0\ge c\,\varepsilon^{1/s}$；取 $\kappa<1-1/s$ 与引理 3 矛盾。所以 $\mathcal E_4$ 有界。再由
$\frac{d}{d\tau}\mathcal E_\mu=\mathcal E_\nu(\Gamma^{(1)})^\nu_{4\mu}-\hat\Gamma(\mathcal E_4,\mathcal E_\mu)$，其中 $\Gamma^{(1)}_4$ 的分量由 $\chi,\underline\eta,\partial_\theta b$ 控制，属 $L^1$，得：**对 a.e. $(u,\varphi)$，$\mathcal E$ 在线上有界且 $v\to0$ 时收敛到可逆矩阵 $\mathcal E^0(u,\varphi)$。**

### 3.4 第四步：角向短线段平均
固定 $u$（a.e.）。令 $\kappa_k\in C_c^\infty(\mathbb R^{16})$，$|\mathcal E|\le k$ 时为 1，$|\mathcal E|\ge2k$ 时为 0；$H^a=\kappa_k(\mathcal E)\mathcal E_4^a$。$\partial_{\varphi^C}=J_C^D\partial_{\theta^D}$，由 (H2) $J,J^{-1}$ 有界且 $v\to0$ 时一致收敛。由
$$e_D(\mathcal E_\mu^a)=\mathcal E^a_\nu(\Gamma^{(1)})^\nu_{D\mu}-\hat\Gamma^a(\mathcal E_D,\mathcal E_\mu),\quad
\nabla_De_4=\chi_D{}^Be_B+O(1)e_4,\ \nabla_De_B=\tfrac12\chi_{DB}e_3+O(1),\ \nabla_De_3=O(1),$$
得
$$\partial_{\varphi^C}H^a=J_C^D\,\mathcal W^{aE}_{\ B}(\mathcal E)\,\chi_E{}^B\big|_{E=D}+O_k(1)+O_k(|\hat\Gamma|),$$
其中 $\mathcal W$ 是 $\mathcal E$ 的有界连续函数，$|\mathcal E|<k$ 时该主项就是 $J_C^D\chi_D{}^B\mathcal E_B^a$。
沿 $\varphi^C$ 方向从 $\varphi_0$ 起长 $\ell=|v|^{1/2}$ 的线段取平均：左边 $\le C_k/\ell$。由 (H3)，$\chi_D{}^B$ 在线段上的振幅 $\le C\ell/|v|=C|v|^{-1/2}$。$F_v(\varphi):=J\mathcal W(\mathcal E(v,\varphi))$ 一致有界，且 a.e. 收敛到 $F_0$；令 $S_{t}=\sup_{|v|<t}|F_v-F_0|$，$S_t\to0$ a.e.，一维极大算子 $\mathcal M_C$ 在 $L^2$ 有界，故 $\mathcal M_CS_t\to0$ a.e.，再加 Lebesgue 微分，对 a.e. $\varphi_0$ 平均值 $\to F_0(\varphi_0)$。取 $k>|\mathcal E^0(\varphi_0)|$。因 $\mathcal E^0_1,\mathcal E^0_2$ 线性无关、$J$ 可逆，
$$|\chi(v,\varphi_0)|\le C(\varphi_0)\Big(|v|^{-1/2}+\sum_C\mathcal M_C\big(|\hat\Gamma\circ\iota|(u,v,\cdot)\big)(\varphi_0)\Big),\qquad |v|<v_1(\varphi_0)$$
（$o(1)|\chi|$ 已吸收）。$\mathcal M_C$ 在 $L^s$（$s>1$）有界，故右端第二项对 a.e. $(u,\varphi_0)$ 属 $L^s(dv)$，第一项属一切 $L^{s'}$，$s'<2$。**定理 A 证毕。** $\blacksquare$

## 4. 定理 B（用于 2604.04877 的整类解）
**定理 B。** 设 $(\mathcal M,g)$ 为 2604.04877 Theorem 1.2 的解（其 §4.1 的 (4.1)–(4.6) 成立，$q\ge7$），或 $M$ 为整体双曲真空时空，含与该解 $\mathcal M$ 中 $D^+$ 区域等距的因果凸开集。则对任意 $s>1$，不存在 $C^0\cap W^{1,s}_{loc}$ 延拓 $\iota$ 及 $\hat p\in\partial^+\iota(M)$，使穿越曲线满足 $\underline u_{CH}\to0$ 且 $\lim u<u_f$。特别地该段 Cauchy 视界在 Christodoulou 门槛 $s=2$ 下不可延拓。

*证。* 记 $v=\underline u_{CH}=-\frac1{2\kappa_-}e^{-2\kappa_-\underline u}$，$x=\underline u$，$\lambda=2\kappa_-$，$|v|\sim e^{-\lambda x}$，$V_q:=L^2(x^qdx)$。
**(4.1) 假设核对。** 坐标 $(u,v,\theta_{CH})$ 中度量的连续延拓：其 Theorem 4.35。(H1)(H2)：Prop. 4.40 的 (4.41)(4.42)，$\not\Gamma$ 有界：(8.60)。(H3)：$\Omega^2\chi$ 与 $\Omega^2\not\nabla\chi$ 在 $L^\infty$ 有界（Prop. 8.45(5)；(6.57) 带角导数加 (6.33) 球面 Sobolev，背景量光滑有界），且 $\Omega^2\sim e^{-\lambda x}\sim|v|$ 于紧 $u$ 区间。因果凸：$y\in D^+(\Sigma_0)$ 时 $J^-(y)\cap J^+(\Sigma_0)\subset D^+(\Sigma_0)$。取穿越点附近的紧小块为 $N$。

**(4.2) 逐点下界。** 令 $f=\Omega^4\alpha$（在 $CH$ 坐标/标架中的分量）。**断言**：对 a.e. $(u,\theta_{CH})$，$\int^\infty x^q|f|^2dx=\infty$。
若不然，有某 $u_1<u_f$ 与正测集 $E\subset S^2$，在 $E$ 上该积分有限。他们的 Bianchi 传输估计（(8.52)–(8.53) 上方的逐点 Grönwall 不等式）逐 $(\underline u,\theta_{CH})$ 给出
$$|f|^2\big|_\Gamma\le C|f|^2(u_1)+\mathrm{err}(\underline u,\theta_{CH}),\qquad \int_{S^2}\!\!\int x^q\,\mathrm{err}<\infty,$$
所以在 a.e. $\theta\in E$，沿 $\Gamma$ 上对应的曲线 $f\in V_q$。由 (8.43) 及其后误差估计（Fubini），同样 $\psi_0\in V_q(dv_+)$。以 $v_+$ 为参数，该曲线为 $(v_+,\vartheta_=(v_+;\theta))$，(8.21)(8.22) 说明 $\vartheta_=(v_+;\theta)\to\Theta(\theta)$，$\Theta$ 双 Lipschitz。(7.79)(7.80)(7.85) 给出 $\Gamma$ 上
$$\psi_0=\sum_{|m|\le2}F_m(v_+)Y^{[2]}_{m2}(\vartheta_=)+R,\quad \iint v_+^q|R|^2<\infty,\quad \sum_m\int v_+^q|F_m|^2=\infty$$
（旋转相位并入 $F_m$）。由 Fubini 与 Jacobi 行列式 $\sim1$，对 a.e. $\theta\in E$，$R$ 沿曲线属 $V_q$，故 $\sum_mF_mY_m(\vartheta_=(v_+;\theta))\in V_q$。五个函数 $Y^{[2]}_{m2}$ 在去极点的球面上实解析且线性无关，故在正测集 $\Theta(E)$ 上线性无关，可取 $\theta^1,\dots,\theta^5\in E$ 使 $\det[Y_m(\Theta(\theta^j))]\ne0$。$v_+$ 大时矩阵 $[Y_m(\vartheta_=(v_+;\theta^j))]$ 一致可逆，解出 $F_m\in V_q$，矛盾。断言得证。（这里不需要他们的 Lemma 8.55，见 §7。）
从固定 $\theta_{CH}$ 的线换到 $e_4$-线：两者终点相同时角差 $O(|v|)$，而 $\not\nabla f\in L^2_xL^\infty$（Prop. 8.54(1)），差可忽略。

**(4.3) 与定理 A 矛盾。** 若延拓存在，取 $s'=\min(s,3/2)$，定理 A 给出 $\{v=0\}$ 的一个开集中 a.e. 线上 $\int|\chi|^{s'}dv<\infty$。令 $X=|v||\chi|$，$X\le C$，$dv=\lambda|v|dx$（常数归一），则 $\int X^{s'}e^{(s'-1)\lambda x}dx<\infty$，故对一切 $p$，$\int x^pX^2dx<\infty$，$\int x^p|\chi|dv<\infty$。
流坐标中 $\partial_v\chi_{AB}=\Omega_{CH}^2(\chi\gamma^{-1}\chi-\alpha)_{AB}$。令 $\hat\alpha=v^2\alpha$，$|\hat\alpha|\sim|f|$，$\hat\alpha,\partial_x\hat\alpha\in L^2_xL^\infty$（Prop. 8.54(1)、(8.59)），$\hat\alpha$ 有界。于是
$$\int x^q|\hat\alpha|^2dx=\int x^q\hat\alpha\cdot v^2\big(\chi\gamma^{-1}\chi-\Omega_{CH}^{-2}\partial_v\chi\big)dx .$$
第一项 $\le C\int x^qX^2dx<\infty$。第二项用 $dx=dv/(\lambda|v|)$ 对 $v$ 分部积分，$|v||\partial_v\log\Omega^2_{CH}|\le C$，得
$$\le C\int x^q|\hat\alpha||\chi|dv+C\int x^q|\partial_x\hat\alpha|\,X\,dx+\text{边界项}\le C+C\|\partial_x\hat\alpha\|_{L^2}\Big(\int x^{2q}X^2dx\Big)^{1/2}<\infty,$$
边界项 $x^q|\hat\alpha|X$ 沿某序列趋于 0。（从 $\theta_{CH}$ 分量换到流坐标分量时，$\partial_x\hat\alpha$ 多出 $O(|v||\partial_\theta b|)\hat\alpha=O(1)\hat\alpha$，它只与 $X$ 配对，已含在第一个积分的形式中。）故 $\int x^q|f|^2<\infty$ 于开集中 a.e. 线，与 (4.2) 矛盾。$\blacksquare$

### 4.4 定理 H：在视界特征数据空间中，下界假设是泛型的
固定 $0<|a|<M$，$q\ge7$，$q_-<q$ 充分接近 $q$，$I_0$ 大，$\epsilon$ 小。令 $\mathfrak D$ 为 2604.04877 §4.1 规范中、在 $\{s=0\}\cup\{\underline u=1\}$ 上的光滑特征数据，满足 (4.1)、(4.6)（右端 $<\epsilon$）及 (4.2)(4.4)(4.5) 左端有限，**不**要求 (4.3)。拓扑：上述各加权范数之差加 $C^\infty_{loc}$ 收敛。约束方程在此拓扑下闭，范数下半连续，故 $\mathfrak D$ 是完备度量空间的开子集，为 Baire 空间；它含精确 Kerr 数据。

**定理 H。** 满足 (4.3) 的数据构成 $\mathfrak D$ 的稠密 $G_\delta$ 集。于是对 $\mathfrak D$ 中泛型数据，定理 B 的结论成立：弱零奇性段上没有任何 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$。

*证。* 记 $\psi=R(\mathbf e_4,\mathbf m,\mathbf e_4,\mathbf m)$，$F_m=\langle\psi|_{\mathcal H^+},Y^{[2]}_{m2}\rangle$。$\mathcal G_n=\{\exists T:\int_1^T\underline u^q\sum_m|F_m|^2d\underline u>n\}$ 开，(4.3) 恰是 $\bigcap_n\mathcal G_n$。只需证稠密。
设 $D\in\mathfrak D$ 不满足 (4.3)，即 $F_m\in L^2(\underline u^q)$。对 $\delta>0$ 作 $D_\delta$ 如下。
*(i) 视界上 $\psi$ 可自由指定。* $\mathbf m$ 切于 $\mathcal H^+$，其 $\mathbf e_4$ 分量因曲率反对称而不起作用。给定 $\psi$，$\alpha_{AB}$ 由 $\alpha(\hat{\mathbf m},\hat{\mathbf m})=\psi$ 与 $\mathrm{tr}_\gamma\alpha=0$ 代数地、光滑地由 $(\psi,\gamma)$ 决定。再从 $\underline u=\infty$ 向回解
$$\mathcal L_{e_4}\gamma=2\chi,\qquad \mathcal L_{e_4}\chi=\chi\gamma^{-1}\chi+2\kappa_+\chi-\alpha,\qquad \gamma\to\gamma_{Kerr},\ \chi\to0,$$
$\chi=\int_{\underline u}^\infty e^{-2\kappa_+(\underline u'-\underline u)}(\alpha-\chi\gamma^{-1}\chi)d\underline u'$（沿生成元），压缩映射给出唯一衰减解，迹部分即 Raychaudhuri 方程。$\zeta$ 与 Kerr 的差同样由无穷远积分得到；$\underline\chi$ 等 boost 权为负的量有红移阻尼，由 $S_1=\{s=0,\underline u=1\}$ 的初值正向解出。取 $D_\delta$ 与 $D$ 在 $S_1$ 上的 $\underline\chi$ 及 $\{\underline u=1\}$ 上的剪切种子相同，其余由约束确定，得光滑相容数据。
*(ii) 扰动。* 令 $\psi_\delta=\psi+\delta\,\Phi$，$\Phi=\zeta(\underline u)\,\underline u^{-(q+1)/2}\,Y^{[2]}_{22}(\theta,\varphi_+)$，$\zeta$ 截断，在 $\underline u\ge3$ 为 1、$\underline u\le2$ 为 0。于是 $\int\underline u^q|\Phi|^2=\infty$，而 $\int\underline u^{q_-}|\Phi|^2<\infty$，$\int\underline u^q|\partial_{v_+}\Phi|^2<\infty$，$\mathbb S_{(>2)}\Phi=0$，对 $\widetilde Z$ 导数亦然。因 $F_m\in L^2(\underline u^q)$，$D_\delta$ 满足 (4.3)。
*(iii) 横向导数。* 令 $X_j=\partial_r^j$ (线性化 $\psi$ 差)$|_{r_+}$。对 (2.82) 作用 $\partial_r^j$ 并取 $r=r_+$：
$$\big[2(r_+^2+a^2)\partial_{v_+}+2a\partial_{\varphi_+}+2(r_+-M)(j-1)\big]X_{j+1}=-\big[\mathring{\Delta}_{[2]}+c_j\big]X_j-\partial_{v_+}\big(\text{$X_j,X_{j-1}$ 的有界系数组合}\big).$$
$X_0=\delta\Phi$ 的角动量 $m=2$，$\sin^2\theta,\cos\theta$ 只与 $\partial_{v_+}$ 同现，且保持 $m$。左端在 $\partial_{v_+}=0$ 时的乘子为 $4ia+2(r_+-M)(j-1)$，因 $a\neq0$ 对每个 $j$ 都**非零**，所以可逆而不损失衰减：$X_{j+1}=\delta\,c_{j+1}\underline u^{-(q+1)/2}Y^{[2]}_{22}+O(\delta\,\underline u^{-(q+3)/2})$（乘子实部为正的情形另加指数小的齐次解）。故 $X_j$ 对 (4.2)(4.4)(4.5) 的贡献都有限且为 $O(\delta^2)$。（选 $m=0$ 会在 $j=1$ 处共振并损失一个幂次，因此取 $m=2$。）
*(iv) 非线性误差。* 两组数据的其余差别是"$\delta\underline u^{-(q+1)/2}$ 型量 × 几何与 Kerr 之差"，后者在 $L^2$ 意义下带权 $\underline u^{q_--2}$，由 Sobolev 逐点 $O(\underline u^{-(q_--2)/2})$，$q\ge7$ 时比主项多衰减 $>2$ 个幂次；即使零 boost 权的量积分损失一个幂次，仍在权 $\underline u^q$ 下可积。对其余几何量（$\gamma,\zeta,\nabla_3^j\chi$ 等）之差：线性部分全为 $m=\pm2$，沿生成元的输运 $\partial_{v_+}+\frac{a}{r_+^2+a^2}\partial_{\varphi_+}$ 在其上乘子非零，逐级积分都不损失幂次，故仍为 $O(\delta\underline u^{-(q+1)/2})$；二次部分多衰减 $>2$ 个幂次，足以补偿逐级积分中至多两级（$\zeta$、零 boost 权的 $\nabla_3\chi$ 一级）的损失，都在 (4.1) 的权 $\underline u^{q_--2}$ 下可积。以上范数均为 $O(\delta)$。故 $D_\delta\to D$ 于 $\mathfrak D$。$\blacksquare$

**注（测度意义）。** 视界上 $\psi$ 可自由指定，且 (4.3) 不成立当且仅当 $\mathbb S_{(2)}\psi\in L^2(\underline u^qd\underline u)$，这是 $\psi$ 的一个真线性子空间条件；沿 (ii) 的一维方向 $\delta\mapsto\psi+\delta\Phi$，至多一个 $\delta$ 使 (4.3) 不成立。所以例外集不仅第一纲，而且沿该方向的每条直线只交一点（prevalence 意义下可忽略）。

定理 H 是量词完整的泛型陈述，但空间 $\mathfrak D$ 是**视界特征数据**，且 (4.4)(4.5) 的较快衰减已写入空间；它不是渐近平坦 Cauchy 数据中的泛型性。(iv) 中逐项范数比较按常规省略。

### 4.5 定理 I：把 Cauchy 数据的"泛型下界"归约为上界与渐近线性（条件性）
目的：说明首个缺口中的"下界的泛型性"不需要非线性 Price 律的精确尾，只需外区上界加误差控制，至少在衰减较慢的 AF 数据类中如此。

**引理 J（Baire 归约）。** $\mathcal X$ 为 Baire 空间，$F:\mathcal X\to L^2_{loc}([1,\infty))$ 连续，$\|F\|_q^2=\int\underline u^q|F|^2$。若对稠密多的 $D\in\mathcal X$ 与任意 $n$，$D$ 的任意邻域内有 $D'$ 使 $\|F(D')\|_q>n$（不必为 $\infty$），则 $\{\|F\|_q=\infty\}$ 是稠密 $G_\delta$。*证。* $\{\|F\|_q>n\}=\bigcup_T\{\int_1^T\underline u^q|F|^2>n\}$ 开且稠。$\blacksquare$
（所以每一步只需要**有限多个紧支脉冲**，不需要构造有确切幂律尾的非线性解。）

**数据类。** 固定 $2\le N<4$，$2N\in\mathbb Z$，令 $q:=2N+3\in\{7,8,9,10\}$。$\mathcal X_N$：次极端旋转 Kerr（$a\ne0$）附近的光滑 AF 真空数据，偏差 $\tilde h,\,r\tilde k$ 及其 $(r\partial)^{\le J}$ 导数为 $O(\epsilon r^{-N})$，配上确界型加权拓扑（加 $C^\infty_{loc}$）；它是完备度量空间的开子集。

**假设。**
- **(E1)** 对 $D\in\mathcal X_N$，外区存在且渐近次极端旋转 Kerr，视界数据满足 (4.1)(4.2)(4.4)(4.5)(4.6)（指标 $q$）；$F(D)=(\langle\psi|_{\mathcal H^+},Y^{[2]}_{m2}\rangle)_m$ 作为 $\mathcal X_N\to L^2_{loc}$ 的映射连续。
- **(E2)** 存在与 $K$ 无关的 $C_0(D)$，使对下面的 $h=\delta\sum_{j=J_0}^{J_0+K}h_j$，$\|F(D+h)-F(D)-F^{lin}_{Kerr}(h)\|_q\le C_0$，其中 $F^{lin}_{Kerr}$ 是 $D$ 的末态 Kerr 上的线性响应（$D+h$ 理解为加上二次的约束修正）。
- **(E3)** 线性低频响应：尺度 $R$ 的脉冲满足 $F^{lin}_{Kerr}(h_R)(v)=c_*R^{-N-2}\mathcal T(v/R)+O_{L^2}(\cdot)$，误差在 $\|\cdot\|_q$ 中随 $R\to\infty$ 可和，$\mathcal T\not\equiv0$ 为 $h_R$ 在闵氏空间原点产生的 $l=2,m=2$ 潮汐曲率剖面，$c_*$ 为静态潮汐解在视界的值。

**定理 I。** 设 (E1)–(E3)。则 $\mathcal X_N$ 中泛型（稠密 $G_\delta$）数据满足 (4.3)，因而其 MGHD 在 $i^+$ 附近的 Cauchy 视界段对任意 $s>1$ 无 $C^0\cap W^{1,s}_{loc}$ 延拓。
*证。* 取固定的 $l=2,m=2$ 紧支线性真空扰动 $h_*$（支集在 $1\le r\le2$），$h_j=R_j^{-N}h_*(\cdot/R_j)$，$R_j=B^j$，$B$ 大。它们在 $\mathcal X_N$ 范数下一致有界、支集互不相交，故 $\|h\|_{\mathcal X_N}\le C\delta$，与 $K$ 无关。由 (E3)，$f_j=F^{lin}(h_j)$ 满足
$$\|f_j\|_q^2\to|c_*|^2\int v^qR_j^{-2N-4}|\mathcal T(v/R_j)|^2dv=|c_*|^2\int x^{2N+3}|\mathcal T(x)|^2dx=:b>0,$$
因为 $q+1=2N+4$：**权 $q=2N+3$ 恰是尺度不变的**。$B$ 大时 $f_j$ 近乎正交，$\|\sum_{j\le K}f_j\|_q^2\ge\frac b2K-C$。由 (E2)，$\|F(D+h)\|_q\ge\delta(\frac b2K-C)^{1/2}-C_0-\|F(D)\|_q$；若 $\|F(D)\|_q<\infty$，取 $K$ 大即超过 $n$，而 $D+h$ 与 $D$ 的距离 $\le C\delta$。用引理 J，再用定理 B。$\blacksquare$

**$c_*\ne0$ 的验证。** $\mathring\Delta_{[2]}Y^{[2]}_{m2}=0$，故 (2.82) 的 $l=2$ 静态方程为 $\Delta y''+[-2(r-M)+2iam]y'-4y=0$。在 $r_+$ 处正则（指标 0）的解是四次多项式
$$y={}_2F_1\!\Big(-4,1;\,-1+\tfrac{2iam}{r_+-r_-};\,-\tfrac{r-r_+}{r_+-r_-}\Big),\qquad y(r_+)=1,$$
$am\ne0$ 时良定，且 $r^4$ 系数非零（已用 sympy 代入方程核对）。所以单位强度的 $m=2$ 潮汐场在视界上给出有限非零的 $\psi$。（$m=0$ 时参数为 $-1$，超几何级数无定义，相应 $\psi|_{\mathcal H^+}=0$，与 4.4(iii) 的共振一致。）
**(E3) 的频域数值核对（非证明）。** 对 $l=m=2$ 数值积分 Kerr 径向 Teukolsky 方程，以静态多项式的 $r^4$ 系数归一，与平直正则解在 $\omega r=60$ 处比较振幅：$M\omega=0.08,0.04,0.02,0.01,0.005$ 时，比值在 $a/M=0.3$ 为 $2.070,1.388,1.174,1.083,1.041$，在 $a/M=0.7$ 为 $1.470,1.212,1.101,1.048,1.023$，在 $a/M=0.95$ 为 $1.287,1.147,1.073,1.035,1.016$，与 $1+O(M\omega)$ 一致。
**(E3) 误差可和的启发。** $l=2$ 紧支脉冲的平直潮汐剖面满足 $\hat{\mathcal T}(\omega)=O(\omega^{2l+1})$ 或更高，Kerr 与平直响应之比为 $1+O(M\omega\log\omega)$，首个非解析项给出 $(v/R)^{-(2l+3)}$ 或更快的尾，相对幅度 $O(R^{-1}\log R)$；对 $q\le10$ 有 $2(2l+3)=14>q+1$，故误差在 $\|\cdot\|_q$ 中为 $O(R^{-1}\log R)$，对 $R_j=B^j$ 可和。
**(4.4)(4.5) 的自洽性。** $l\ge3$ 的脉冲多得 $(r_+/R)^{l-2}$，$\partial_v$ 多得 $R^{-1}$，所以 (E1) 中的改进衰减与该类数据的尺度相容；$N=2$ 对应 $q=7$，与 2604.04877 Remark 4.8 对 Gajic–Kehrberger 型数据给的 $q=7$ 相符。
**局限。** (E1)–(E3) 都未在此证明。(E1) 的现状：Hintz 2606.28253（预印本，全次极端 Kerr 非线性稳定性）给出度量偏差 $O(t^{-2-\delta})$，并称其技术可达 $t^{-3}$；在本节的尺度计数中，数据 $O(r^{-N})$ 对应潮汐响应 $t^{-N-2}$，而 $q\ge7$ 需要 $\psi\sim t^{-4}$（$N\ge2$），所以从 $t^{-3}$ 到 $t^{-4}$ 的衰减改进（至少对相容的数据类）加上 (4.4)(4.5) 正是 (E1) 目前缺的部分。更要注意：其 Theorem 13.5/Remark 13.6 指出 $t^{-3}$ 系数由非纯规范的 $l=2$ 零能态 $(\mathsf S_2,\mathsf V_2)$ 携带，是否泛型非零未定；若非零，则 $\psi\sim t^{-3}$、$q=5$，**落在 2604.04877 的假设 $q\ge7$ 之外**，那时须先把其内部估计推广到 $q=5$（不稳定性机制只会更强，但上界更弱）。$N\ge4$（含紧支扰动、指数加权、共形正则类 $q=11$）时脉冲的贡献弱于背散射尾，本论证失效，仍需真正的晚时尾下界。

**适用范围。** 覆盖：所有端点在 $\{\underline u_{CH}=0,\,u<u_f\}$ 的 $\partial^+$ 点，任意 $C^0\cap W^{1,s}$ 延拓，$s>1$。不覆盖：$u\ge u_f$ 的边界（在附加结构假设下由推论 B′ 覆盖）、另一侧视界、两侧交汇球、类空部分、外区以外的一切；也没有证明"泛型 AF 初值满足 (4.1)–(4.5)"。

### 4.6 命题 M：奇性沿 Cauchy 视界向未来传播，越过 $u_f$
**命题 M。** 设真空区域 $N$ 满足 §3 的设置与 (H1)，且在紧子集上 $|\not\nabla\eta|+|K_{Gauss}|\le C$。则对任意 $u_1,u_2\in I_u$ 与固定 $\theta$，
$$\int|\chi|^{s'}(u_1,v,\theta)\,dv=\infty\iff\int|\chi|^{s'}(u_2,v,\theta)\,dv=\infty,\qquad s'\ge1.$$
*证。* 零结构方程给出 $\nabla_3\hat\chi=-\frac12\mathrm{tr}\underline\chi\,\hat\chi-\frac12\mathrm{tr}\chi\,\hat{\underline\chi}+\not\nabla\hat\otimes\eta+\eta\hat\otimes\eta+2\underline\omega\hat\chi$，$\nabla_3\mathrm{tr}\chi=2\rho-\hat\chi\cdot\hat{\underline\chi}-\frac12\mathrm{tr}\underline\chi\mathrm{tr}\chi+2\underline\omega\mathrm{tr}\chi+2\,\mathrm{div}\,\eta+2|\eta|^2$，而 Gauss 方程 $\rho=-K+\frac12\hat\chi\cdot\hat{\underline\chi}-\frac14\mathrm{tr}\chi\mathrm{tr}\underline\chi$（系数约定不影响论证）。所以沿 $e_3=\partial_u$（$\theta$ 不变）有线性系统 $\nabla_3\chi=\mathcal A\chi+\mathcal B$，$\mathcal A,\mathcal B$ 有界。Grönwall：$|\chi|(u_2,v,\theta)\le C(|\chi|(u_1,v,\theta)+1)$，且可反向。$\blacksquare$

**推论 B′。** 设 $M$ 为真空整体双曲时空，$i^+$ 附近为定理 B 的情形，且其 Cauchy 视界在 $u\in(-\infty,u_*)$ 上（$u_*$ 任意，可远大于 $u_f$）仍是满足 (H1)–(H3) 与 $|\not\nabla\eta|+|K|\le C$（在 $u$ 的紧集上局部一致）的零边界，邻域因果凸。则整段 $\{u<u_*\}$ 上无 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$。
*证。* (4.2)(4.3) 逐生成元地给出：$u<u_f$ 时对 a.e. $(u,\theta)$，$\int|\chi|^{s'}dv=\infty$，$1<s'<2$（(4.3) 的逆否命题，在每条 $u$ 固定的线上成立）。命题 M 传到一切 $u<u_*$ 的 a.e. $\theta$，再用定理 A。$\blacksquare$
因此弱零奇性段的不可延拓性只会随 Cauchy 视界本身的 $C^0$ 双零结构一起终止，在 $u_f$ 处不会消失。

## 4bis. 定理 K：类空挤压奇性（Kasner / BKL 型）在 $C^0\cap W^{1,1}_{loc}$ 下不可延拓
**设置。** $N=(0,T)\times U$，$U$ 为 3 维流形，$g=-n^2dt^2+g_{ij}(t,x)dx^idx^j$，未来为 $t\downarrow0$，$e_0=-n^{-1}\partial_t$，$\mathcal K=\frac12\mathcal L_{e_0}g$。$N$ 为整体双曲 $M$ 中的因果凸开集。设有常数 $C$ 与可测函数 $\pi,w\ge0$：
- (K1) $C^{-1}\le n$，体积密度 $n\sqrt{\det g_{ij}}\le C\,w(t)$（对 $U$ 上一固定光滑密度）；
- (K2) $\mathcal K(X,X)\ge-\frac{\pi(t)}{n}|X|^2$，$|\bar\nabla n|_g\le\pi_1(t)$，$\pi_1\in L^1(0,T)$；$\pi$ 是最大收缩率。令 $L(t)=\exp\int_t^T\pi$；
- (K3) $U$ 紧，或 $\int_0^Tn\,L\,dt<\infty$ 对 $\sup_xn$ 成立（渐近静默）；
- (K4) $\displaystyle\liminf_{t\to0}\frac{\int_0^tw\,ds}{\int_0^tL^{-1}ds}=0$。

**定理 K。** 不存在 $C^0\cap W^{1,1}_{loc}$（从而任意 $C^0\cap W^{1,s}_{loc}$，$s\ge1$，含 $s=2$）延拓 $\iota$ 与 $\hat p\in\partial^+\iota(M)$，使穿越曲线沿 $t\to0$ 趋于 $U$ 的点（$U$ 紧时即 $t\to0$）。
*证。* 同 3.0 设 $M=N$，取未来边界图，竖直线 $c_z(y^0)=(y^0,z)$，$y^0<f(z)$。
*竖直线都落入 $t\to0$。* 对穿越曲线 $\sigma$，$c_0(-r)\gg\sigma(s)$（$r$ 小），故沿 $c_0$ 有 $t\to0$。由 (K2)，$g(t)\ge L(t)^{-2}g(T)$，因果曲线满足 $|dx|_{g(T)}\le nL\,|dt|$，所以 (K3) 使从 $c_0$ 末段附近出发的因果曲线停在紧集 $U'\subset U$ 中；$z$ 近 $0$ 时 $c_z$ 是 $N$ 中不可延的未来曲线，$t$ 单调，若 $t\to t_*>0$ 则它在 $N$ 中收敛，矛盾。
*动量控制。* $\hat\Gamma\in L^1$，由 Fubini，对 a.e. $z$，单位切向 $\mathbf T$ 的加速度 $A=\nabla_{\mathbf T}\mathbf T$ 满足 $\int|A|\,d\tau\le C\int|\hat\Gamma|dy^0<\infty$（欧氏型范数 $|\cdot|_{\mathbf T}$）。写 $\mathbf T=\Lambda(e_0+v)$，$\Lambda=-g(\mathbf T,e_0)$，则
$$\tfrac{d\Lambda}{d\tau}=-g(A,e_0)-\Lambda^2\big(v\cdot\bar\nabla\log n+\mathcal K(v,v)\big),\qquad |dt|=\tfrac{\Lambda}{n}d\tau,$$
故 $\frac{d}{d\tau}\log\Lambda\le2|A|+\frac{\Lambda}{n}(\pi+\pi_1)$，积分得 $\Lambda\le C_zL(t)$。取 $j$ 大使 $E_j=\{z:C_z\le j\}$ 有正测度。
*体积比较。* 沿 $c_z$（$z\in E_j$）处于 $t$ 时，剩余固有时间 $=\int_0^t\frac{n}{\Lambda}ds\ge c_j\int_0^tL^{-1}ds$。取 (K4) 中实现下极限的 $t_k$，令 $\delta_k=c'c_j\int_0^{t_k}L^{-1}$，$c'$ 小。终端带 $B_k=\{z\in E_j,\ f(z)-\delta_k<y^0<f(z)\}$ 中剩余固有时间 $<c_j\int_0^{t_k}L^{-1}$，故 $B_k\subset\iota(\{t<t_k\}\times U')$。体积在等距下不变：
$$c\,\delta_k|E_j|\le\mathrm{vol}(B_k)\le C\int_0^{t_k}w\,dt,$$
由 (K4) 得 $|E_j|=0$，矛盾。$\blacksquare$

**推论 L。**
1. *Kasner 型。* $w=t$（CMC 型规范 $\sqrt{\det g}\lesssim t$），$\pi=\bar p/t+L^1$，$\bar p<1$：$L\sim t^{-\bar p}$，比值 $\sim t^{2}/t^{1+\bar p}=t^{1-\bar p}\to0$。覆盖所有非平坦真空 Kasner 指数（$p_{\max}<1$）、指数随 $x$ 变但 $\sup p_{\max}<1$ 的渐近 Kasner 奇性，以及 Schwarzschild 的 $r=0$（$\bar p=\frac23$）。不设延拓对称，不用曲率爆破。平坦情形 $(1,0,0)$（可延拓）恰为等号，说明 (K4) 锐。稳定大爆炸类见推论 R。
2. *一般充分条件。* **(K4′)** $w(t)L(t)\to0$ 蕴含 (K4)，因为 $\int_0^tw=\int_0^t(wL)L^{-1}\le\sup_{s\le t}(wL)(s)\int_0^tL^{-1}$。若 $w$ 是体积密度、$\vartheta$ 为平均收缩率之和（$n=1$ 时 $w=\exp(-\int_t^T\vartheta)$），则 $wL=\exp\big(-\int_t^T(\vartheta-\pi)\big)$：**只需"除最大者外其余两个收缩率之和"的积分发散**，无需收敛到单个 Kasner。CMC 型 $w=t,\pi=\bar p(t)/t$ 时即 $\int_0(1-\bar p)\frac{ds}s=\infty$。
3. *相容性检查。* 1+1 维 $-dt^2+t^{2p}dx^2$：$w=t^p,L=t^{-p}$，比值恒 $\sim1$，不矛盾，与该度量确有 $C^0\cap W^{1,2}$ 延拓（2208.07752 §6）相符。Misner（$a=t$ 于圆上）与 Taub–NUT 的比值也不趋于 0，与其可延拓相符。Milne 宇宙（$K=-1,a=t$，$U=\mathbb H^3$）有 $wL\to0$ 却光滑可延拓：它不满足 (K3)（$\int L\,dt=\infty$ 且 $U$ 非紧），说明 (K3) 不可省。平直 FLRW $a=t^p$，$0<p<1$：比值 $t^{2p}\to0$ 且 (K3) 成立，与已知的不可延拓结果相符；Milne 的紧双曲商 $a=t$ 满足 (K3)，比值 $t^2\to0$，判为不可延拓，而非紧的 Milne 可延拓，二者差别恰由 (K3) 区分。
4. *局部性。* 定理 K 只用 $\hat p$ 附近竖直线所及的区域；$\bar p<1$ 时 $\int nL\,dt<\infty$，故只要某个因果凸块 $(0,T)\times U$ 上有 (K1)(K2)(K4)，不论外部（例如渐近平坦外区）如何，该块的奇性都不能被穿越。

（数值旁证，非证明：对平面对称弱零模型 $f'\sim1/(|v|\log^2|v|)$ 检验了引理 3 的渐近线性，$r=10^{-2}\to10^{-6}$ 时偏差由 $3\cdot10^{-4}$ 降到 $2\cdot10^{-5}$；对 Kasner 指数检验了 $t^2/\int_0^tL^{-1}$ 的衰减；对 BKL 弹球映射 4 组随机初值、40 个弹跳，$\int(1-p_{\max})\,ds/s$ 增至 $10^9$ 以上，仍持续增长。）
**优先权说明。** Kasner 的 $C^0$ 不可延拓已由 Miethke 2408.05257 证明，Schwarzschild 由 Sbierski 证明，翘曲积型类空奇性见 2607.14741，都比推论 L.1 对相应精确解的结论更强；定理 K 的内容在于不要求对称或精确解。竖直观察者的加速度估计取自 Li 2612.01346 Lemma 2.1 的思路；"终端带体积"比较在 2308.00080v3（Gowdy，$C^2$）与 Li Lemma 2.2（角点）中已有，$C^0$ 类的体积–距离比判据见 2507.23097、2508.03263。未见到此陈述，但只作了有限检索。

**推论 R（稳定大爆炸：无对称的开集）。** Fournodavlos–Rodnianski–Speck 2012.05888 Theorem 6.1（$1+D$ 维 Einstein–标量场/真空，次临界广义 Kasner 的小扰动，$\mathbb T^D$，**扰动不设对称**；$D=3$ 含标量场情形非空）与 Theorem 6.6（3+1 维极化 $U(1)$ 真空，任意 $\max|q_I|<1$ 的 Kasner 附近）给出的每个解，过去方向没有 $C^0\cap W^{1,1}_{loc}$ 延拓（时间反向套用定理 K），延拓不设对称或场方程。所以在这些初值的**整个开集**上（不只泛型），大爆炸奇性在 Christodoulou 门槛下不可穿越。
*证。* 其规范为 CMC、零位移，$tr k=-1/t$。(6.3b)：$|n-1|\le C\mathring\epsilon t^\sigma$，$|e_In|\le C\mathring\epsilon t^{\sigma-q}$，$q<1$，故 $|\bar\nabla n|_g\in L^1(dt)$；(6.4a)：$|tk_{IJ}-\kappa_{IJ}(x)|\le C\mathring\epsilon t^\sigma$，$\kappa$ 的特征值为 $-q_I^{(\infty)}(x)$，由 (6.6) $\sup_x\max_Iq_I^{(\infty)}=:\bar p<1$，故 $\pi=\bar p/t+O(t^{\sigma-1})$，$L\le Ct^{-\bar p}$；$\partial_t\log\sqrt{\det g}=n/t$ 给体积密度 $\le Ct$。空间紧，(K3) 成立；(K4) 比值 $\le Ct^{1-\bar p}\to0$。定理 K 的证明与维数无关。$\blacksquare$（原文结论为 $C^2$ 不可延拓。）

**推论 R′（3+1 真空、无对称、空间变化的 Kasner 指数）。** Fournodavlos–Luk 2003.13591 Theorem 1.1 构造的解 $g=-dt^2+\sum a_{ij}t^{2\max(p_i,p_j)}dx^idx^j$（$\mathbb T^3$，$p_1(x)<p_2(x)<p_3(x)<1$，无任何对称，3 个函数自由度；非泛型）在 $t\to0$ 方向无 $C^0\cap W^{1,1}_{loc}$ 延拓。
*证。* $n=1$，零位移，$\mathbb T^3$ 紧。令 $\omega^i=t^{p_i}dx^i$，$g$ 的空间部分系数为 $a_{ij}t^{|p_i-p_j|}\to\mathrm{diag}(c_{ii})$，由其 (2.8)，$|k_i{}^j-t^{-1}\kappa_i{}^j|\le Ct^{-1+\varepsilon}\min(1,t^{2p_i-2p_j})$，$\kappa_i{}^i=-p_i$（近似解；真解与之差为 $t$ 的高次幂，其 (4.11)，$N_0$ 任意），换到 $\omega^i$ 标架后分量乘 $t^{p_j-p_i}$（$p_j<p_i$ 时由上式的 $\min$ 补偿，余 $t^{p_i-p_j}$；$\kappa$ 的非对角元只有 $i<j$，乘后趋于 0），第二基本形式为 $-\frac1t(\mathrm{diag}(p_i)+O(t^{\varepsilon'}))$，故最大收缩率 $\pi=\frac{\max_xp_3}t+O(t^{\varepsilon'-1})$，体积密度 $\sim t^{\sum p_i}=t$。用推论 L.1。$\blacksquare$（数值核对一例：$p=(-0.3,0.4697,0.8303)$、非对角 $c_{ij}$，$t=10^{-2},10^{-5},10^{-10}$ 时 $\frac t2g^{-1}\partial_tg$ 的特征值收敛到 $p_i$，体积密度$/t\to\sqrt3$。）

**注（带小位移的变体）。** 若 $e_0$ 是类时**测地**单位场，$t$ 为时间函数，$|e_0t|\sim1$，且对 $v\perp e_0,|v|\le1$ 有 $|v(t)|\le Ct^{\kappa}$（$\kappa>0$），$g(\nabla_ve_0,v)\ge-\pi(t)|v|^2$，$\pi\le C/t$，则证明不变：$\bar\nabla\log n$ 项消失，$|dt|=\Lambda(|e_0t|+O(t^\kappa))d\tau$ 只给 $\log\Lambda$ 带来 $\int t^{\kappa-1}dt<\infty$ 的误差。

**定理 N（近 Schwarzschild 真空类空奇性）。** 设 $(\mathcal M,g)$ 是 Alexakis–Fournodavlos 2004.00692 Theorem 1.1/2.2 给出的极化轴对称真空发展（$\{r=\epsilon\}$ 上 Schwarzschild 数据的小扰动，奇性在 $\{r=0\}$）。则不存在 $C^0\cap W^{1,1}_{loc}$ 延拓使 $\partial^+$ 点由 $r\to0$ 的类时曲线到达。对延拓不设任何对称。特别地在 Christodoulou 门槛 $W^{1,2}$ 下不可延拓。
*证。* 按其 (2.10)–(2.12)，$\partial_r$ 的积分曲线为类时测地线，取 $e_0=-(\frac{2M}r-1)^{1/2}\partial_r$ 与 $t=\int_0^r(\frac{2M}{r'}-1)^{-1/2}dr'\sim cr^{3/2}$。空间长度尺度 $r^{\alpha},r^{\beta},r^{\gamma}$，$\alpha,\beta$ 接近 1，$\gamma$ 接近 $-\frac12$（扰动小则任意接近），渐近式可求导。故最大收缩率 $\pi=(\frac23\sup(\alpha,\beta)+o(1))/t$，$\bar p<\frac34+o(1)<1$；体积密度 $w=t^P$，$P=\frac23\inf(\alpha+\beta+\gamma)$ 接近 1，所以 $P>\bar p$，(K4) 的比值为 $t^{P-\bar p}\to0$。交叉项：$g(\partial_T,e_0)=O(r^{-1/2+3/8})$，$|\partial_T|\sim r^{-1/2}$，故 $|v(t)|\le Cr^{3/8}$，变体条件成立。(K3)：$\int L\,dt<\infty$ 因 $\bar p<1$，且估计在 $T\in\mathbb R$ 上一致。用定理 K。$\blacksquare$

**推论 N′（渐近平坦 Cauchy 数据；条件性）。** 对 Schwarzschild 双端数据的足够小、极化轴对称的真空扰动，设 (a) 2004.00692 Corollary 1.5 成立（它依赖 Klainerman–Szeftel 的外区稳定性与 Dafermos–Luk 当时**仅宣布**的内部红移区稳定性），(b) 停留在外区的类时测地线完备（由外区可积衰减率与近似 Killing 能量可得，此处作为假设）。则 MGHD 无 $C^0\cap W^{1,s}_{loc}$ 延拓，$s\ge1$。
*证。* 若 $\partial^+\ne\emptyset$，有未来不完备类时测地线 $\gamma\to\hat p$；由 (a)(b) 它进入黑洞内部，后者是未来集且其中不可延因果曲线都有 $r\to0$；按推论 D 证明中的换端点论证得到一个由 $r\to0$ 类时曲线到达的 $\partial^+$ 点，与定理 N 矛盾。过去方向由时间反演。$\blacksquare$
这是一类**渐近平坦 Cauchy 数据**上（在该对称类中为开集，且对每个数据而非仅泛型）Conjecture 3 的结论，延拓不设对称；但极化轴对称强制 $J=0$、末态 Schwarzschild，在全体数据中无内点。

**定理 O（真空 Bianchi IX：Christodoulou 门槛下的二分）。** 设 $M=(t_-,t_+)\times SU(2)$（或其有限商）为真空 Bianchi IX 初值的极大整体双曲发展。则下列等价：(i) 初值为 Taub–NUT 型；(ii) $M$ 可作 $C^\infty$ 延拓；(iii) $M$ 有 $C^0\cap W^{1,s}_{loc}$ 延拓（某个 $s\ge1$）。延拓不设任何对称或场方程。特别地，在齐次数据中，对开稠的非 Taub–NUT 初值，$M$ 双向 $C^0\cap W^{1,1}_{loc}$ 不可延拓；对 Bianchi VIII 的紧空间商，非 NUT 型时向奇性方向同样成立。
*证。* (i)⇒(ii)⇒(iii) 已知/平凡。设非 Taub–NUT 而有 (iii)。每个 $\{t\}\times G$ 为紧 Cauchy 面，$\partial^\pm$ 点必由 $t\to t_\pm$ 到达；两端对称，考虑 $t\to t_-$，令 $t$ 改记为到奇点的固有时间。Ringström (gr-qc/9911115) Lemma 2：左不变基下度量与第二基本形式同时对角，$n=1$，无位移，收缩率 $k_i=\vartheta(\Sigma_{ii}+\frac13)$，$\vartheta>0$，$\sum k_i=\vartheta$。(K1)–(K3) 成立（$G$ 紧），$\pi=k_{\max}\ge\vartheta/3>0$，$w=\exp(-\int\vartheta)$。由 (K4′) 只需证
$$\int(\vartheta-k_{\max})dt=3\int_{-\infty}\Big(1-\frac{k_{\max}}{\vartheta}\Big)d\tau=+\infty,\qquad dt=\tfrac3\vartheta d\tau .$$
*负部可积。* $k_{\max}/\vartheta\le\frac{1+2|\Sigma|}3$，$|\Sigma|^2=\Sigma_+^2+\Sigma_-^2$。令 $P=(N_1N_2N_3)^{1/3}$，方程 (14) 给 $P'=qP$，$q=2|\Sigma|^2\ge0$。由约束 (16)，排序 $N_3\ge N_2\ge N_1$ 时 $|\Sigma|^2-1\le\frac32N_1(N_2+N_3)$；$N_3\le2$ 时右端 $\le CN_1\le CP$，$N_3\ge2$ 时 Lemma 6 给 $N_2\ge N_3/10$，故 $N_1N_3\le10P^3/N_3\le5P^3$；总之 $\le CP$（$P$ 有界）。负部只在 $|\Sigma|>1$ 即 $q>2$ 时非零，故 $\int\big(1-\frac{k_{\max}}\vartheta\big)_-d\tau\le C\int_{q>2}P\,d\tau\le\frac C2\int qP\,d\tau=\frac C2\int P'd\tau<\infty$。（Bianchi VIII 时约束直接给 $|\Sigma|\le1$，无负部。）
*正部发散。* Ringström Theorem 5：非 Taub–NUT（非 NUT）解的 $\alpha$-极限集含**非平坦**的 Kasner 圆点 $x_*$。在 $x_*$ 处 $k_{\max}/\vartheta<1$，故在 $x_*$ 的球 $B_\rho$ 上 $1-k_{\max}/\vartheta\ge c>0$。向量场在有界集上有界，轨道有一列 $\tau_j\to-\infty$ 进入 $B_{\rho/2}$，每次在 $B_\rho$ 中停留至少 $d>0$，总和发散。用定理 K，矛盾。$\blacksquare$
（Taub–NUT 时轨道趋于平坦点 $(-1,0)$，上述积分收敛，与其可延拓一致：判据恰好分开两类。Ringström 原结论是 $C^2$ 不可延拓；这里只用他的动力学引理，把门槛降到 $C^0\cap W^{1,1}$。未见到先前陈述，检索有限；Gunara 2609.11979 对 Bianchi II 有 $C^0$ 不可延拓结果。）
数值核对（非证明）：积分 (14)–(16)，某组一般初值在 $|\tau|=5,20,60,150,300$ 处 $\int(1-k_{\max}/\vartheta)$ 为 $-0.008,0.031,0.166,2.78,11.5$，负部总和停在 $0.018$；Taub 初值则停在 $-0.019$ 不再变化。第二组独立代码：对 Taub 初值加 $3\%$ 扰动，$|\tau|=10,50,200,600,1500$ 处为 $-0.031,-0.014,0.058,0.40,28.9$；加 $30\%$ 扰动为 $1.2,2.6,17.8,52.7,97.1$；精确 Taub 恒为 $-0.035$。约束误差 $<2\cdot10^{-8}$。（一组初值因溢出失败，未计。）
*其余 A 类。* 对 Bianchi I、II、VI$_0$、VII$_0$、VIII 真空解的紧空间商，约束直接给 $|\Sigma|\le1$，无负部；只要向奇点的 $\alpha$-极限集含一个非平坦 Kasner 点，同一证明给出该方向 $C^0\cap W^{1,1}_{loc}$ 不可延拓。（数值：Bianchi VIII 三组随机初值，负部为 0，$|\tau|=400$ 时积分为 $17.0,80.4,10.2$，仍在增长。）
这是闭空间切片上的结论，非 AF；但它是 BKL 振荡机制在"无对称延拓 + Christodoulou 门槛"下的一个严格实例，支持"类空振荡奇性不是反例来源"。

**定理 P（泛型 $T^3$-Gowdy：非齐次、允许尖峰）。** 设 $(M,g)$ 为真空 $T^3$-Gowdy 初值的极大整体双曲发展，面积坐标
$$g=A^2(-dt^2+d\theta^2)+t\big[e^P(dx+Qdy)^2+e^{-P}dy^2\big],\quad A=t^{-1/4}e^{\lambda/4},\quad \lambda_t=t(P_t^2+P_\theta^2+e^{2P}(Q_t^2+Q_\theta^2)),\ \lambda_\theta=2t(P_tP_\theta+e^{2P}Q_tQ_\theta),$$
$v_\infty(\theta)$ 为渐近速度。
(a) 若有 $C^0\cap W^{1,1}_{loc}$ 延拓（不设对称、不设场方程）且 $\hat p$ 为 $t\to0$ 方向的边界点，则 $\hat p$ 附近的竖直线的角端点充满 $S^1$ 的一个非退化区间，且几乎每条竖直线的角端点处 $v_\infty=1$。
(b) 若 $\{v_\infty<1\}$ 在 $S^1$ 中稠密，或 $v_\infty\neq1$ 处处成立，则 $M$ 双向 $C^0\cap W^{1,1}_{loc}$ 不可延拓。特别地对 Ringström (Annals 170 (2009), Cor. 1) 的泛型初值集（$C^1\times C^0$ 开、$C^\infty$ 稠；其中每个解处处 $v_\infty\in(0,1)\cup(1,2)$）成立：**在 $T^3$-Gowdy 类中，强宇宙监督在 Christodoulou 门槛下成立。**
*证。* 用到的已知事实（Ringström 2009 Annals §1.3–1.4：Theorem 1、Proposition 1、Proposition 4、Corollary 1 及其后的 Remark；原证在其 CPAM 2006 与 CQG 2004 文）：对每个 $\theta_0$，在锥 $D_t(\theta_0)=\{|\theta-\theta_0|\le t\}$ 上一致地 $t^2(P_t^2+e^{2P}Q_t^2)\to v_\infty(\theta_0)^2$，$t^2(P_\theta^2+e^{2P}Q_\theta^2)\to0$；$v_\infty$ 上半连续；$t\to\infty$ 方向因果测地完备。
因果曲线满足 $|d\theta/dt|\le1$，故 $t\to0$ 时有角端点 $\Theta$，且曲线停在 $D_t(\Theta)$ 中；$(x,y)$ 在紧环面上。竖直线 $c_z$ 都趋于 $t=0$，$z\mapsto\Theta(z)$ 连续。在 $D_t(\theta_0)$ 中（$v=v_\infty(\theta_0)$）：
- $t\,\partial_t\log A\to\frac{v^2-1}4$，$t\,\partial_\theta\log A\to0$，故 $A=t^{(v^2-1)/4+o(1)}$，锥内一致；
- $\frac12h^{-1}\partial_th=\frac1{2t}I+\frac12\begin{pmatrix}P_t&e^PQ_t\\e^PQ_t&-P_t\end{pmatrix}$，最大收缩率 $\frac{1+v+o(1)}{2t}$；$\theta$ 方向为 $\frac{v^2-1+o(1)}{4t}$。令 $m(v)=\max(\frac{1+v}2,\frac{v^2-1}4)$；
- 位移为零，$n=A$，$\bar\nabla\log n$ 项贡献 $|\partial_\theta\log A||dt|=o(1)\frac{|dt|}t$。

由定理 K 的动量估计，a.e. $z$：$\Lambda\le C_zt^{-m-o_z(1)}$，处于 $t$ 时的剩余固有时间 $\int A\Lambda^{-1}ds\ge c_zt^{\frac{v^2-1}4+m+1+o_z(1)}$，$v=v_\infty(\Theta(z))$。
*若正测度的 $z$ 有 $v\neq1$*：由 Egorov 取正测度 $E$，其上 $|v-v_0|\le\varepsilon$（$v_0\ne1$），$C_z$ 与 $o_z(1)$ 一致控制（$\le\varepsilon$）。高 $\delta$ 的终端带的像落在 $\{s<t,\ \theta\in\bigcup_{z\in E}D_s(\Theta(z))\}$ 中，体积 $\int A^2s\,ds\,d\theta\le Ct^{\frac{v_0^2-1}2+2-C\varepsilon}$，而带的图体积 $\ge c\delta|E|$，$\delta\sim t^{\frac{v_0^2-1}4+m_0+1+C\varepsilon}$。指数差（$v_0\le3$ 时 $m_0=\frac{1+v_0}2$）
$$\tfrac{v_0^2+3}2-\tfrac{v_0^2+2v_0+5}4=\tfrac{(1-v_0)^2}4>0$$
（$v_0>3$ 时差为 $1$），$\varepsilon$ 小时令 $t\to0$ 得矛盾。所以 a.e. $z$ 有 $v_\infty(\Theta(z))=1$。
*若正测度的 $z$ 有同一个 $\Theta=\theta_0$*：像在单个锥 $D_s(\theta_0)$ 中，体积多一个因子 $s$，指数差为 $\frac{(1-v)^2}4+1>0$（$v=1$ 也成立），矛盾。故 $\Theta$ 不是常值，图连通，像为非退化区间 $J$。(a) 得证。
(b)：若处处 $v_\infty\ne1$，直接与 (a) 矛盾。若 $\{v_\infty<1\}$ 稠密，由上半连续它又是开集，故 $J\cap\{v_\infty<1\}\ne\emptyset$ 相对开，其 $\Theta$-原像为非空开集，正测度，与 (a) 矛盾。$t\to\infty$ 方向由类时测地完备性排除。$\blacksquare$
（真尖峰处 $v_\infty\in(1,2)$，无需单独处理。指数差恰在平坦 Kasner $v=1$ 处退化，与平坦 Kasner 可延拓一致。Ringström 原定理为 $C^2$；2308.00080v3 在 $\{v_\infty\neq1\}$ 稠密下证 $C^2$ 不可延拓，其"锥体积"论证与此处的单点情形同源；本定理把门槛降到 $C^0\cap W^{1,1}$，未见先前陈述，检索有限。）

**定理 Q（单端渐近平坦坍缩的球对称模型：Einstein–无质量标量场）。** 设 $(M,g,\phi)$ 为 $\mathbb R^3$ 上光滑、渐近平坦、球对称 Einstein–无质量标量场初值的极大整体双曲发展，且无（局部）裸奇性：即中心处没有从中心首奇点 $b_\Gamma$ 发出的零边界段，从而（Christodoulou；边界分类见 Kommemi）内部未来边界只由 $b_\Gamma$、$r=0$ 奇性 $\mathcal S$、$i^+$ 构成，或中心一直正则到 $i^+$。则 $M$ **没有 $\partial^+\neq\emptyset$ 的 $C^0\cap W^{1,1}_{loc}$ 延拓**，从而无 $C^0\cap W^{1,s}_{loc}$ 延拓（任意 $s\ge1$，含 $s=2$）。延拓不设对称或场方程。由 Christodoulou (Annals 149, 1999)，在其 BV/绝对连续初值类中有裸奇性的例外集具正余维，所以这是单端 AF 坍缩中 Conjecture 3 的球对称标量场类比（未来方向；过去方向对时间反演初值用同一结论）。

*证。* 取 $g=-\Omega^2du\,dv+r^2\gamma_{S^2}$，$R=r^2$，单位使 $Ric=2d\phi\otimes d\phi$。方程（已用 sympy 由度量直接核对）：
$$R_{uv}=-\tfrac12\Omega^2,\quad \partial_v\log\Omega^2=\frac{R_{vv}}{R_v}-\frac{R_v}{2R}+\frac{2R\phi_v^2}{R_v}\ (\text{对 }u\text{ 同}),\quad \partial_u(R\phi_v)=\tfrac12(R_u\phi_v-R_v\phi_u),\ \partial_v(R\phi_u)=\tfrac12(R_v\phi_u-R_u\phi_v).\tag{Q1}$$
**步 1：$\mathcal S$ 附近的估计。** 设 $p_0\in\mathcal S$，$u,v$ 均有限。$p_0$ 附近的点都在俘获区：每条出射线在有限 $v$ 到 $r=0$，故某处 $R_v<0$，由 $R_{vu}<0$ 和 Raychaudhuri 此后保持。又 $R_u\le R_u(\cdot,v_1)\le-c$，故 $u_1<u_{p_0}$ 时 $R(u_1,v)\ge c(u_{p_0}-u_1)$ 对 $v<v_{p_0}$ 成立，由延拓原理射线 $u=u_1$ 越过 $v_{p_0}$ 仍正则（对 $v$ 同理），所以 $p_0$ 有过去边界落在正则区紧集内的邻域。其中：
(a) Raychaudhuri 给出 $\partial_u\log(\Omega^2/|r_u|)=r\phi_u^2/r_u\le0$，故 $\Omega^2\le C|r_u|$，对称地 $\Omega^2\le C|r_v|$；所以 $\int\Omega^2du,\int\Omega^2dv\le Cr$ 趋于 0，$R_u,R_v$ 有界，连续延拓到 $\mathcal S$，且 $\le-c<0$。于是 $R\in C^1$ 直到边界，$\mathcal S$ 是 $C^1$ 类空曲线，且 $\Omega^2\le CR^{-1/2}$。
(b) 令 $a=R\phi_v/|R_v|$，$b=R\phi_u/|R_u|$。(Q1) 给出
$$\partial_ua=\frac{|R_u|}{2R}(b-a)-\frac{\Omega^2}{2|R_v|}a,\qquad \partial_vb=\frac{|R_v|}{2R}(a-b)-\frac{\Omega^2}{2|R_u|}b,$$
系数符号都好，极值原理得 $|a|,|b|\le C$，即 $|\phi_u|+|\phi_v|\le C/R$。
(c) $\partial_uR_{vv}=-\frac12\partial_v\Omega^2$，$|\partial_v\Omega^2|\le\Omega^2(C|R_{vv}|+C/R)$，由 Grönwall 与 $\int R^{-3/2}du\le CR^{-1/2}$ 得 $|R_{vv}|+|R_{uu}|\le CR^{-1/2}$。于是
$$|\partial_u\log\Omega^2|+|\partial_v\log\Omega^2|\le\frac CR,\qquad \partial_v\log\Omega^2=\frac{|R_v|}{2R}-\frac{2R\phi_v^2}{|R_v|}+O(R^{-1/2})\le\frac{|R_v|}{2R}+O(R^{-1/2}).$$
**步 2：能量型动量估计。** 设竖直线 $c_z$ 终于 $P\in\mathcal S$（其 $u,v$ 单调，故有极限）。用**常数**重标使 $R_u(P)=R_v(P)=-1$，令 $\mathsf s=-(u-u_P)-(v-v_P)>0$，$x=(u-u_P)-(v-v_P)$，$\hat\Omega=\Omega/2$，则 $g=\hat\Omega^2(-d\mathsf s^2+dx^2)+R\gamma_{S^2}$，沿线 $|dx|\le|d\mathsf s|$，且由 (a) $R=\mathsf s(1+o(1))$，由 (c)
$$\mathsf p:=\mathsf s\,\partial_{\mathsf s}\log\hat\Omega\ge-\tfrac14-o(1),\qquad o(1)\text{ 对 }P\text{ 局部一致}.$$
令 $\mathcal E=g(\mathbf T,\partial_{\mathsf s})=\hat\Omega\Lambda>0$（$-\partial_{\mathsf s}$ 指向未来），$A=\nabla_{\mathbf T}\mathbf T$，$a_*^2=R|\dot\sigma|^2$，$\Lambda^2=1+\hat\Omega^2\dot x^2+a_*^2$。由 $\frac{d}{d\tau}g(\mathbf T,\partial_{\mathsf s})=\frac12(\partial_{\mathsf s}g)(\mathbf T,\mathbf T)+g(A,\partial_{\mathsf s})$，
$$\frac{d\log\mathcal E}{|d\log\mathsf s|}\le\frac{(\frac12+o(1))a_*^2-\mathsf p(1+a_*^2)}{\Lambda^2}+C|A|\frac{d\tau}{|d\log\mathsf s|}\le\tfrac34+o(1)+C|A|\frac{d\tau}{|d\log\mathsf s|},$$
因为 $\Lambda^2\ge1+a_*^2$。这里没有 $\partial_x\log\Omega$ 项。对 a.e. $z$，$\int|A|d\tau<\infty$（$\hat\Gamma\in L^1$，Fubini），所以 $\mathcal E\le C_z\mathsf s^{-3/4-\varepsilon}$，而 $\frac{d\tau}{|d\mathsf s|}=\hat\Omega^2/\mathcal E\ge c_z\hat\Omega^2\mathsf s^{3/4+\varepsilon}$。
**步 3：局部体积比较。** 设正测度的 $z$ 的端点 $P(z)\in\mathcal S$。取正测度 $E$，其上 $C_z\le j$，且 $P(E)$ 在 $\mathcal S$ 的紧弧中。令 $\mu=P_*(dz|_E)$（$\mathcal S$ 用弧长参数）。对 $\mu$-a.e. $P_0$，$\liminf$ 意义下 $\mu(I_\rho(P_0))\ge c_0\rho$ 对一切小 $\rho$ 成立（$\frac{d\lambda}{d\mu}<\infty$ $\mu$-a.e.，Besicovitch）。考虑 $z\in E$，$P(z)\in I_\rho(P_0)$ 的竖直线位于 $\{\rho/2<R<\rho\}$ 中的部分 $\mathcal B_\rho$，它落在 $\mathcal Q_\rho=\{\rho/2<R<\rho\}\cap\{$距 $P_0$ 坐标 $\le C\rho\}$ 中；由 (c) $\Omega^2$ 在 $\mathcal Q_\rho$ 上彼此可比，记其大小为 $\Omega_\rho^2$。
上界：$\mathrm{vol}(\mathcal B_\rho)\le\mathrm{vol}(\mathcal Q_\rho)\le C\Omega_\rho^2\cdot\rho\cdot\rho^2$（$R\sim\rho$，坐标面积 $\sim\rho^2$）。
下界：图中体积 $\ge c\int dz\,\tau(c_z\cap\{\rho/2<R<\rho\})\ge c\,\mu(I_\rho)\,\Omega_\rho^2\,\rho^{7/4+\varepsilon}\ge c\,\Omega_\rho^2\,\rho^{11/4+\varepsilon}$。
因此 $\rho^{3}\ge c\rho^{11/4+\varepsilon}$，取 $\varepsilon<\frac14$，$\rho\to0$，矛盾。所以 a.e. 竖直线不终于 $\mathcal S$。
**步 4：其余端点。** *引理 T*：$\hat z\mapsto I^-_M(c_{\hat z})$ 在小图的图像点上是单射。（若相同，则 $c_{\hat z_1}(t)\ll c_{\hat z_2}(t')\ll c_{\hat z_1}(t'')$，由引理 1 $c_{\hat z_2}(t')\in B_{Ct}(\hat z_1)$，令 $t\to0$。）终于 $b_\Gamma$ 的线都有同一个时序过去 $I^-(b_\Gamma)$（经过中心轴可到达任意角度）；终于 $i^+$ 的线同样（在 $u<u(i^+)$ 内可先到达任意角度，再延迟到充分大的 $v$）。所以至多两个 $\hat z$ 属于这两类。
最后，终于 $\mathcal I^+$（$u\to u_1<u(i^+)$，$v\to\infty$）的线对 a.e. $z$ 不存在：令 $p=\frac12\Omega^2\dot v$，则 $\dot p\le\big(|\partial_u\log\Omega^2|+\tfrac{2|r_u|}r\big)\dot u\,p+C|A|p$，在 $\mathcal I^+$ 附近、有限 $u$ 区间上右端系数有界而 $u$ 总变化有限，故 $p$ 有界，$\Omega^2\sim1$ 使 $\dot v$ 有界，$v$ 不能在有限固有时间内到 $\infty$。竖直线也不能终于 $M$ 内点。于是 a.e. $z$ 无处可终，矛盾。$\blacksquare$

**推论 Q′（去掉无裸奇性假设）。** 对 $\mathbb R^3$ 上**每个**光滑 AF 球对称标量场初值、任意 $C^0\cap W^{1,1}_{loc}$ 延拓和任意 $\hat p\in\partial^+\iota(M)$，$\hat p$ 附近几乎每条竖直线都终于从中心首奇点 $b_\Gamma$ 发出的零边界段（Kommemi 1107.0949 记号下的 $\mathcal S^1_\Gamma\cup\mathcal{CH}_\Gamma\cup\mathcal S^2_\Gamma$ 及其端点，不含 $b_\Gamma$ 本身）。*证。* 步 1–4 都是局部的，排除了其余全部边界分量；由 Kommemi 的边界分解，其余分量只有 $\mathcal S$、$i^+$、$\mathcal I^+$ 与 $\mathcal{CH}_{i^+}\cup\mathcal S_{i^+}$；电荷为零时最后两者为空，因为 $R_{uv}<0$ 处处成立，黑洞内每条出射线在有限 $v$ 到 $r=0$（Christodoulou；按已发表结论引用）。$\blacksquare$ 所以在该模型中，强宇宙监督（$C^0\cap W^{1,s}$，$s\ge1$）的失效**必然**伴随局部裸奇性。

（注：步 1–3 不需要 Kasner 渐近的极限存在，$\mathsf p\ge-\frac14$ 正是 Raychaudhuri 的符号；Schwarzschild 取等号。An–Zhang 对该模型已有 $\phi$ 与曲率的多项式上界，Li–Van de Moortel 2304.04802 类工作有 Kasner 型描述；此处 (a)–(c) 自给自足。延拓"门槛 $W^{1,1}$、不设对称"的陈述未见先前文献，检索有限。数值旁证：双特征网格 500×500 一例，$R=0.007$ 处 $a=0.270$，$R\partial_v\log\Omega^2/|R_v|=0.369$，预测 $\frac12-2a^2=0.354$ 加 $O(R^{1/2})$；无标量场时为 $0.535\to0.5$。）

（步 2 的动量恒等式已用 8 条随机加速曲线、$\mathsf p=-\frac14,\frac12$、且 $\Omega$ 显含 $x$ 的度量数值核对，两边相符到 $10^{-15}$，确无 $\partial_x\log\Omega$ 项。指数的锐性：Schwarzschild 内部有角动量的测地线 $\Lambda\sim R^{-1/2}\sim\mathsf s^{-1/2}$，$\hat\Omega\sim\mathsf s^{-1/4}$，$\mathcal E\sim\mathsf s^{-3/4}$，恰好达到步 2 的上界；体积比较的余量为 $\mathsf s^{1/4}$。加宇宙常数时 $R_{uv}=-\frac12\Omega^2(1-\Lambda_cR)$，在 $R\to0$ 附近同一证明成立。）

**命题 T（外区不提供延拓；不用测地完备性）。** 设 $M$ 整体双曲，外区 $\mathcal D=I^-(\mathcal I^+)$ 满足：(T1) $\mathcal D$ 中每条未来不可延的类时曲线，若停留在 $\mathcal D$，则或 $u\to u_1$ 有限、$v\to\infty$（趋于 $\mathcal I^+$），或 $u\to u(i^+)$、$v\to\infty$（趋于 $i^+$）；(T2) 趋于 $i^+$ 的每条类时曲线的时序过去都是整个 $\mathcal D$；(T3) 对每个 $u_1<u(i^+)$，在 $\{u\le u_1\}$、$r$ 大处 $r\sim v$， $g$ 有双零形式 $-2\Omega^2(du\,dv+dv\,du)+\gamma_{AB}(d\theta^A-b^Adv)(d\theta^B-b^Bdv)$，$\Omega^2\sim1$，$|\partial_u\log\Omega^2|+|\partial_u\gamma|_\gamma\le C(u_1)$，$|\partial_ub|_\gamma\le C(u_1)r^{-1}$。则对任意 $C^0\cap W^{1,1}_{loc}$ 延拓和 $\hat p\in\partial^+\iota(M)$，几乎每条 $\hat p$ 附近的竖直线离开 $\mathcal D$ 而进入黑洞区。
*证。* 由引理 T，至多一个 $\hat z$ 的竖直线趋于 $i^+$。趋于 $\mathcal I^+$ 的：令 $p=-g(\mathbf T,\partial_u)=2\Omega^2\dot v$，记 $\xi^A=\dot\theta^A-b^A\dot v$，$|\xi|^2_\gamma\le4\Omega^2\dot u\dot v=2\dot up$，则
$$|\dot p|\le\tfrac12|(\partial_ug)(\mathbf T,\mathbf T)|+C|A|p\le C\big(|\partial_u\log\Omega^2|\dot u\,p+|\partial_u\gamma|_\gamma|\xi|^2+|\partial_ub|_\gamma|\xi|\dot v\big)+C|A|p .$$
前两项 $\le C\dot u\,p$；第三项 $\le Cr^{-1}|\xi|p$，而 $|\xi|\le C(\dot u\dot v)^{1/2}$，$r\sim v$，故 $\int r^{-1}|\xi|d\tau\le C\big(\int\dot u\,d\tau\big)^{1/2}\big(\int v^{-2}\dot v\,d\tau\big)^{1/2}<\infty$。于是 $\log p$ 有界，$\dot v$ 有界，有限固有时间内 $v\not\to\infty$，矛盾。$\blacksquare$
（球对称时 $b=0$，(T1)–(T3) 对定理 Q 的类自动成立。）**后果**：推论 N′ 中的假设 (b)（外区类时测地完备）可以换成 (T1)–(T3)，后者只是外区稳定性定理的渐近内容，不涉及测地线。

**推论 D′（扩充的归约）。** 设 $M$ 整体双曲，$\iota$ 为 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$，$\hat p\in\partial^+\iota(M)$。在 $\hat p$ 的足够小的图中，不可能有竖直线终于 (I) 满足定理 A 且剪切 a.e. $L^{s'}$ 发散的弱零面，或 (II) 满足定理 K 的类空挤压部分；也不可能所有竖直线终于 (III) 定理 C 型角点球。所以潜在的延拓只能发生在边界的**一整块开片**都不属于 I、II、III 的地方；I 与 II 之间若只由有限多个满足 (F1)(F2) 的 2-球衔接，则衔接处自动排除。
*证。* 每条竖直线的终点本身是 $\partial^+\iota(M)$ 的点，对它用 A 或 K；III 用定理 C 的单射论证（有限并：图像由有限个闭集覆盖，某一个有内点）。$\blacksquare$

**推论 D″（组装形式，几乎处处口径）。** 设 $M$ 整体双曲，$\iota$ 为 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$，取 $\hat p\in\partial^+\iota(M)$ 的足够小的图。则下列竖直线的集合都是（三维）零测的：(1) 终于可数多个 (I) 型弱零面片者；(2) 终于可数多个 (II) 型类空片，或球对称且满足定理 Q 步 1 之 (a)(c) 估计的类空奇性者；(3) 时序过去属于某个可数集合者（如 $i^+$、$b_\Gamma$）；(4) 在命题 T 的假设下终于 $\mathcal I^+$ 者；(5) 终于可数多个满足定理 C 假设的角点球者。所以**要证明 $M$ 未来不可延拓，只需证明其内部未来边界除去"TIP 在任意边界图中只占零测竖直线"的一部分之外，由可数多个 (1)(2)(5) 型片组成**。
*证。* (1)(2) 由定理 A、K、Q；(3) 由引理 T，每个 TIP 至多对应一条竖直线；(4) 命题 T；(5) 令 $\Lambda=-\frac12g(\mathbf T,e_3+e_4)$，由 $|\chi_{AB}T^AT^B|\le4|\chi|T^3T^4$ 等得 $\frac{d}{d\tau}\log\Lambda\le C(|A|+a(v)\dot v+\underline a(u)\dot u+\dot u+\dot v)$，对 a.e. 竖直线可积，故 $\Lambda\le C_z$，$\dot u+\dot v\le C_z$。若这样的线有正测度，取正测集 $E$ 使 $C_z\le j$，高 $r$ 的终端带体积 $\ge cr|E|$，而它含于 $\{|u|+|v|\le Cjr\}$，体积 $\le C_jr^2$，$r\to0$ 矛盾（与 Li 2612.01346 Lemma 2.2 同一思路）。竖直线总数为正测度，不可能全部落入零测集。$\blacksquare$
**注（下一个可检验的模型）。** Van de Moortel 2510.07431 构造的单端 AF 带电标量场黑洞，内部边界为弱奇异 $\mathcal{CH}_{i^+}$ 与 $\mathcal S$，交汇附近 Kasner 指数逐点非退化、只在交汇处退化到 $(1,0,0)$；他证明了 $C^2$ 不可延拓。推论 D″ 指出，把门槛降到 $C^0\cap W^{1,s}$、延拓不设对称，只差两点：$\mathcal S$ 中段（既不靠近 $\mathcal{CH}_{i^+}$ 也不靠近中心）的 (II) 型估计，以及交汇球 $\mathcal{CH}_{i^+}\cap\mathcal S$ 只吸收零测的竖直线。本稿未证这两点。这正是真空坍缩预期边界结构的球对称原型。
**引理 V（$r=0$ 交汇球的定量限制，只用零能量条件）。** 设球对称 $g=-\Omega^2du\,dv+r^2\gamma_{S^2}$ 满足零能量条件，$p_*=(u_*,v_*)$ 为边界点，菱形 $D=\{u_1<u<u_*,v_1<v<v_*\}\subset M$，$D$ 及 $\{u_*\}\times(v_1,v_*)$ 上 $r_u,r_v<0$，$r\to0$ 于 $p_*$，且 $\Omega^2/|r_u|\le C$ 于 $\{u=u_1\}$。对任意 $C^0$ 延拓，令 $\tau_z(\rho)$ 为终于 $p_*$ 的竖直线 $c_z$ 从 $r=\rho$ 起的剩余固有时间，$\ell(\rho)=|\{v\in(v_1,v_*):r(u_*,v)<\rho\}|$。则对 a.e. 这样的 $z$，$\liminf_{\rho\to0}\tau_z(\rho)/(\rho^3\ell(\rho))<\infty$。
*证。* Raychaudhuri：$\partial_u\log(\Omega^2/|r_u|)\le0$，故 $D$ 中 $\Omega^2\le C|r_u|$。$r$ 沿 $u$ 递减，所以 $D\cap\{r<\rho\}$ 的 $v$-投影含于 $\{r(u_*,v)<\rho\}$，体积 $\le C\iint|r_u|r^2du\,dv\le C\rho^3\ell(\rho)$。令 $E_{K,\rho}=\{z:\tau_z(\rho)\ge K\rho^3\ell(\rho)\}$。这些竖直线顶部高 $cK\rho^3\ell$ 的一段落在 $D\cap\{r<\rho\}$ 中，故 $cK\rho^3\ell|E_{K,\rho}|\le C\rho^3\ell$，$|E_{K,\rho}|\le C/K$；由 Fatou，$|\{\liminf>K\}|\le C/K$，令 $K\to\infty$。$\blacksquare$
对照：Schwarzschild 型奇性处测地线的 $\tau(\rho)\sim\rho^{3/2}$。（数值旁证：Kruskal 内部以 $r=0$ 上一点为 $p_*$ 的菱形中，$\rho=0.2,0.1,0.05,0.025$ 时体积与 $\rho^3\ell(\rho)$ 之比为 $4.96,4.98,5.00,5.01$。）所以若交汇点处 $r=0$，则只要 $W^{1,1}$ 动量估计能给出 $\tau_z(\rho)\gg\rho^3\ell(\rho)$（允许很强的蓝移），交汇球就只吸收零测的竖直线；若交汇点处 $r>0$，则属弱零型角点，须另用 (5)。这把上述第二个缺点化为一个幂次比较，但所需的动量估计未证。
*幂次的启发式检查（非证明）。* 若终点附近近似为指数 $(p_x,p,p)$、$p_x+2p=1$、$p_x\ge p>0$ 的 Kasner，则 a.e. 竖直线的剩余固有时间 $\gtrsim t^{1+p_x}$，而终于同一点的线都在过去菱形中，其 $x$ 宽度 $\sim t^{1-p_x}$，菱形顶部体积 $\sim t^{2+(1-p_x)}$。指数差 $2(1-p_x)=4p>0$ 对所有非平坦指数成立，只在 $(1,0,0)$ 处消失；所以对一个交汇球而言，障碍只在退化速率有多快，这与 2510.07431 中"只在交汇处退化"恰好对上。指数随 $\varsigma=|\log t|$ 退化时，同样的计数给 $\log(\tau/\mathrm{vol})\simeq2\int(1-p_x)\,d\varsigma$，所以排除交汇球的启发式条件就是 $\int^\infty(1-p_x)\,d\varsigma=\infty$，与类空片的 (K4′) 同一条件（$1-p_x\sim\varsigma^{-b}$ 时即 $b\le1$）。

## 5. 角点、类时测地线归约、a.e. 边界平坦性
**定理 C（分岔角点）。** 设 $M$ 整体双曲，因果凸开集 $N'=\{(u,v,\theta)\in(-1,0)^2\times S^2\}$ 上 $g$ 取 §3 的双零形式，$\Omega,\gamma,b$ 连续非退化延到 $[-1,0]^2\times S^2$，且
$|\chi|\le a(v)$，$|\underline\chi|+|\underline\omega|\le\underline a(u)$，$|\eta|+|\underline\eta|\le C$，$a,\underline a\in L^1$。设 $\iota$ 为任一 $C^0$ 延拓。若某 $\hat p\in\partial^+\iota(M)$ 的穿越曲线趋于角点球 $\{u=v=0\}$，则 $\hat p$ 的任意邻域中有 $\partial^+\iota(N')$ 的点，其竖直穿越曲线终于某个开面 $\{v=0,u<0\}$ 或 $\{u=0,v<0\}$。
*证。* 同 3.0，以 $N'$ 代替 $M$。取 $\hat p$ 的未来边界图。(F1) 不变；(F2) 的能量估计变为 $|\frac d{ds}\log E|\le C(E+a(v)\dot v+\underline a(u)\dot u)$，仍可积，故 (F2) 在角点成立（终端直线段上 $u,v$ 递增，留在 $N'$）。对 $\hat p$ 附近图像点 $\hat z$，如引理 2(a) 开头，$d_t=\hat z-te_0\in N'$，且收敛到 $\overline{N'}$ 的点。假设所有 $\hat z$ 都对应角点，得映射 $\hat z\mapsto\Theta(\hat z)\in S^2$。
*单射*：若 $\Theta(\hat z_1)=\Theta(\hat z_2)=\theta$，记两条竖直线 $c_t,d_t$，由 (F2) $c_\tau\triangleleft(0,0,\theta)$、$d_t\triangleleft(0,0,\theta)$，于是 $c_\tau\ll d_t\ll c_{\tau''}$，引理 1 给出 $d_t\in B_{C\tau}(\hat z_1)$，$\tau\to0$ 得 $\hat z_1=\hat z_2$。
*连续*：$\hat z_n\to\hat z$ 时，固定 $t$，$n$ 大有 $d_t\ll\hat z_n-t''e_0$，(F1) 给出 $|\Theta(\hat z_n)-\theta(d_t)|\le C(|v|+\sqrt{|u||v|})(d_t)$，令 $t\to0$。
图像是 3 维拓扑流形，不能连续单射入 $S^2$（区域不变性）。矛盾。$\blacksquare$

**推论 D（归约）。** 设 $M$ 为 MGHD，$\mathcal B\subset M$ 为开未来集（$I^+(\mathcal B)\subset\mathcal B$），使得 (1) 每条未来不完备、未来不可延的类时测地线进入 $\mathcal B$；(2) $\mathcal B$ 中每条未来不可延的类时曲线要么终于满足定理 A 假设的面片，且在该面 a.e. $e_4$-线上 $\int|\chi|^{s'}dv=\infty$（某 $s'\le s$，$s'<2$），要么终于两个这样的面之间、满足定理 C 假设的角点球。则 $M$ 没有 $\partial^+\neq\emptyset$ 的 $C^0\cap W^{1,s}_{loc}$ 延拓。对过去同理。
*证。* 若 $\partial^+\ne\emptyset$，由 Galloway–Ling–Sbierski (1704.00353, Thm 2) 有未来不可延类时测地线 $\gamma$ 在 $M$ 中而 $\iota\circ\gamma\to\tilde p\in\partial\iota(M)$；端点在有限固有时间到达，故 $\gamma$ 不完备，进入 $\mathcal B$。$\gamma$ 在 $\tilde p$ 处可能趋于类光，故换端点（此补法与 E.md 同）：取 $\tilde p$ 的图与稍上方的 $\tilde q$，$x_n=\gamma(s_n)\to\tilde p$，线段 $[x_n,\tilde q]$ 对大 $n$ 一致类时。若它们都含于 $\iota(M)$，则 $x_n$ 都在紧集 $J_M(x_1,\tilde q)$ 中（$x_1\le x_n\le\tilde q$），与 $\tilde p\notin\iota(M)$ 矛盾；故有一条线段从 $x_n\in\mathcal B$ 出发，首次在 $\hat p\in\partial^+\iota(M)$ 离开 $\iota(M)$，端点处类时，且此前都在 $\mathcal B$ 中。对 $\hat p$ 用定理 A 或 C+A。$\blacksquare$
（对双端、内部未来边界恰为 $CH_L\cup S^2\cup CH_R$ 且外区类时测地完备的黑洞，这给出 Christodoulou 意义的未来不可延拓性；但"双端近 Kerr Cauchy 初值整体落入此情形"需要 Dafermos–Luk 尚未发表的后续部分及外区非线性稳定性与下界，本稿不声称。）

**例（球对称 Einstein–Maxwell–标量场，校准用）。** 对 2609.05167 Cor. 4.2 所述的两端次极端 RN 小泛型扰动，$\Omega,r$ 连续延到分岔 Cauchy 视界，$\eta=\underline\eta=0$，$\partial_\theta$ 项为零，$|\partial_vr|\lesssim|v|^{-1}|\log|v||^{-p}$（$p>1$），且对任意 $s>1$，$\inf_u\int|\partial_vr|^sdv=\infty$；外区类时测地完备。推论 D 直接给出：**全局未来无 $C^0\cap W^{1,s}_{loc}$ 延拓，$s>1$，延拓不设对称**。这是该模型中 Conjecture 3 的完整类比；Y. Li 2612.01235 已先得到同类结论，此处只说明定理 A、C 的假设在真实的 AF Cauchy 问题中可以同时满足。

**命题 G（对任意延拓的必要条件，不需场方程）。** 设 $\iota$ 为 $C^0\cap W^{1,2}_{loc}$ 延拓，图与 $f$ 如 §2。则对 $\mathcal H^3$-a.e. 图像点 $\hat q$：$r^{-3}\int_{B_r(\hat q)}|\hat\Gamma|^2\to0$。从而对任意固定 $\varphi\in C_c^\infty(B_1)$，$\varphi_r=\varphi((\cdot-\hat q)/r)$，弱曲率分量 $|\langle\widehat{Riem},\varphi_r\rangle|=o(r^{5/2})$，即尺度 $r$ 的平均曲率为 $o(r^{-3/2})$，比尺度不变速率 $r^{-2}$ 小 $r^{1/2}$。
*证。* 图像为有限 $\mathcal H^3$ 测度的 Lipschitz 面，$|\hat\Gamma|^2\in L^1(dy)$ 且图像 Lebesgue 测度为零；标准密度定理（对 $F\in L^1$，$\limsup r^{-3}\int_{B_r}|F|>0$ 的点集 $\mathcal H^3$-零，在 $F$ 的 Lebesgue 零测支撑外）给出第一式。$\widehat{Riem}=\partial\hat\Gamma+\hat\Gamma\hat\Gamma$，由 Cauchy–Schwarz $\le\|\hat\Gamma\|_{L^2(B_r)}\|\partial\varphi_r\|_{L^2}+\|\hat\Gamma\|^2_{L^2(B_r)}\|\varphi\|_\infty=o(r^{3/2})O(r)+o(r^3)$。$\blacksquare$
这是图分量意义下的陈述；未控制提升时不能直接换成 $M$ 自然标架中的曲率。1+1 维 $-dt^2+t^{2p}dx^2$（$1/3<p<1$）有 $C^0\cap W^{1,2}$ 延拓（Sbierski 2208.07752 §6），尽管曲率为 $p(p-1)t^{-2}$，说明这一点不可省。

## 6. 否定机制逐条审查
**6.1 量词。** (a) "适当拓扑"是存在量词：若任选拓扑（如离散拓扑），一个可延拓数据就构成开集，命题平凡为假；这不公允。(b) 反过来，紧支 LF 拓扑（基准数据 $D_0$ 加 $C_c^\infty$ 扰动的解集 $\mathcal X=\bigcup_K\mathcal X_K$）中，只要每个 $\mathcal X_K$ 闭且在任意紧集之外仍有任意小的非平凡紧支扰动，则 $\mathcal X_K$ 无处稠密，$\mathcal X$ 在自身中是第一纲的，"residual"变成空话（任何子集都 residual）。因此在 LF 拓扑下泛型必须取"开稠"，不能取 Baire 泛型。(c) 质量、角动量连通分支：强衰减或紧支拓扑固定 $(M_{ADM},J_{ADM})$，但末态 $(M_f,a_f)$ 仍随辐射改变，看不到任何理由使 $a_f=0$ 或 $|a_f|=M_f$ 在分支内成为开条件（启发式，非定理）。

**命题 E（端条件是必需的）。** 存在光滑完备真空数据 $(\Sigma,h,k)$，$\Sigma\cong\mathbb R\times S^2$，一端 AF（恰为 Schwarzschild），另一端完备、渐近双曲面型，使得**每一个**与它相差紧支的真空数据的 MGHD 都有 $C^\infty$ 真延拓。故若"渐近平坦"只指"完备且含 AF 端"，三个门槛下的猜想在紧支 LF 拓扑中都为假。
*证。* 在 Kruskal 时空（$m>0$）中取光滑类空面 $\Sigma$：右侧与 $\{T=0\}$ 重合，左侧渐近于左未来零无穷的一个截面，即在左外区渐近零锥 $\{\tilde u=\tilde u_0\}$ 且 $\tilde u>\tilde u_0$（如闵氏中的双曲面 $t=\sqrt{1+r^2}$ 对 $\tilde u=t-r$，$\tilde u_0=0$）。诱导度量完备。$D^-(\Sigma)$ 的过去边界含锥 $\{\tilde u=\tilde u_0\}$ 的远端。取其上 $p$，$r(p)=r_p$ 大；从 $p$ 出发的未来因果曲线只能在 $r\gtrsim r_p$ 处碰到 $\Sigma$（闵氏模型：$J^+(p)\cap\Sigma=\{t-x^1\le1/(2r_p)\}$，迫使 $r\ge r_p(1-o(1))$；Schwarzschild 远区同理），且 $J^+(p)\cap\Sigma$ 无界。给定扰动支集 $K$，取 $r_p$ 足够大及 $p$ 的小邻域 $O$，使 $O\cap D(\Sigma)\subset D(\Sigma\setminus K)$。新 MGHD $M'$ 含与旧者等距的 $D(\Sigma\setminus K)$。令 $\hat M=M'\cup_{O\cap D(\Sigma)}O$。它是 Hausdorff 的：若 $x_n\in O\cap D(\Sigma)$ 同时收敛到 $y\in O\cap\partial D(\Sigma)$ 与 $y'\in M'$，则由 $y'\in M'$，$J^+(x_n)\cap\Sigma$ 落在固定紧集中；由 $x_n\to y$，$J^+(x_n)\cap\Sigma$ 含任意远的点，矛盾。$\hat M$ 是光滑真空真延拓。$\blacksquare$
在原题约定（$\Sigma\setminus K$ 全为 AF 端）下此构造失效：AF 端没有这种"零锥被截断"的 Cauchy 视界。

**6.2 晚时尾与指数加权拓扑。** 加强数据在 $i^0$ 的衰减不会使视界上的尾变指数小：线性理论中紧支数据的泛型解仍为多项式尾。定理 B 的门槛极宽：只要 a.e. 线上 $|\chi|\gtrsim|v|^{-1}|\log|v||^{-p}$，任何 $p$ 都使 $\int|\chi|^{s'}dv=\infty$ 对一切 $s'>1$。要使剪切落入 $L^2$，尾需小于约 $e^{-\kappa_-\underline u}$。故"多项式尾不够强"的机制被排除。非线性下"紧支/指数加权泛型扰动 ⇒ (4.3)"未证。

**6.3 怪异光滑结构（无穷大提升）。** 弱零奇性确有与标准延拓 $C^1$-不等价的 $C^0$ 延拓（2511.13422 Ex. 5.3），因此"换一个图使 $\Gamma$ 变成 $L^2$"原是真实的否定候选。定理 A 将其排除：$C^0$ 只允许提升按 $|v|^{-o(1)}$（平均意义）增长，而 $W^{1,s}$ 会使任何发散提升至少为 $|v|^{-(1-1/s)}$，二者不容；余下 a.e. 有界提升不能抹去 $\chi$。

**6.4 极端末态。** Gajic–Luk 1709.09137：球对称极端 RN 内部的 Cauchy 视界可作 $C^{0,1/2}\cap W^{1,2}_{loc}$ 延拓；Czimek 2610.35836 构造了单端 AF 真空数据，其 MGHD 含恰为极端 Kerr 的事件视界。所以 Christodoulou 门槛下，极端黑洞是真实的可延拓例子（若胶合终端球出发的内向零锥上也取 Kerr 数据，则特征初值唯一性使 $i^+$ 附近的内部等距于 Kerr 的一块，因而那里光滑可延拓；仅视界为 Kerr 而不指定内向锥则推不出这一点；其数据是否 $C^\infty$ 本稿未核）。它们预期为余维 $\ge1$，不构成开集。次极端的精确 Kerr 胶合（Kehle–Unger 2304.08455 Cor. 1，$C^2$ 度量）同理。

**6.5 裸奇性。** 这是最值得警惕的机制。球对称 Einstein–标量场中，Zheng 2605.16235（线性部分与 Singh 合作 2605.16095）声称：Christodoulou 的 $k$-自相似裸奇性在**与背景同阶**的局部 Hölder 拓扑 $C^{1,k^2/(1-k^2)}_{loc}$ 中非线性稳定，$0<k^2\ll1$；低于该正则性则不稳定。因此"适当拓扑"对裸奇性型 Cauchy 视界是决定性的，若允许有限正则的数据空间，标量场类比在某些拓扑下应为假。对原题：背景数据不光滑，故不落入"光滑真空初值"；真空的 Rodnianski–Shlapentokh-Rothman 解也只有有限正则性，其同阶正则稳定性未见证明；光滑裸奇性（临界坍缩型）预期余维 1。结论：在光滑类中未得反例；**若把题面放宽为有限 Hölder 正则真空数据，这是最可能的否定路线**，缺的是 RSR 型解内区加外区的同阶正则非线性稳定性。（定理 Q 假设里排除的正是这类解；按其证明，球对称标量场单端坍缩中，**裸奇性是 $C^0\cap W^{1,1}$ 门槛下唯一剩下的反例来源**。非对称方面，2607.07134（只读引言与 Remark 20）称对特定非球对称特征初值构造了 Einstein–标量场裸奇性，并证内 Cauchy 视界在 $C^{1,\frac{\kappa}{1-\kappa}+}$ 级不可延拓；该门槛高于 $C^0\cap W^{1,2}$，其主定理 (3) 陈述度量 $g$ 与 $\phi$ 连续延拓到 $\{u=0,v>0\}$，(4) 中爆破的是**二阶**导数，形如 $|(\Omega^{-1}e_3)^2\phi|$ 至少 $(-u)^{-1+2\delta}$ 型。若一阶量（$\Gamma$、$\partial\phi$）确如该幂次所示可积地有界，则这些解在 Christodoulou 门槛下穿过内 Cauchy 视界**可延拓**；该文未作此陈述，此处只是由幂次作的推测。所以它不否定 Christodoulou 表述的泛型形式（初值为专门构造、有限正则），但提示这一反例来源不限于球对称。）

**6.6 紧致生成视界（Misner、Taub–NUT 型）。** 可用局部化胶合把闭流形或球上的局部数据嵌入 AF 数据，所以 AF 猜想（允许任意拓扑）蕴含局部版本：若有局部数据的开集，其延拓点 $p$ 的 $J^-(p)\cap\Sigma$ 避开一个小球，则经连通和胶合会得到 AF 反例。但已知此类视界都带 Killing 场或高度对称，未见真空稳定例。没有严格排除。

**6.7 两侧交汇处。** 定理 C：角点不能单独提供 $C^0$ 延拓，必须连带开面上的边界点，后者由定理 A 处理。

**6.8 类空部分、小片延拓。** 定理 A/B/K 是局部的：延拓只在任意小片上存在也被排除。类空奇性凡满足 (K1)–(K4) 者由定理 K 排除；泛型真空坍缩的类空部分是否满足它们未知（正是 BKL 图景）；可严格检验的模型类（近 Schwarzschild 极化轴对称、Bianchi IX、泛型 $T^3$-Gowdy 含尖峰）都满足（定理 N、O、P），而失败的恰是 Taub–NUT、平坦 Kasner 等本来可延拓的非泛型解。

**6.9 shell-crossing。** 尘埃的稳定可延拓性来自物质密度的线性退化焦散；真空中对应物只能是度量自身在 $W^{1,2}$ 以上仍正则而整体双曲性失效，即正则 Cauchy 视界或裸奇性，归入 6.5、6.6。局部存在定理（如 $H^2$ 曲率-$L^2$ 理论）只提示（非证明）普通焦散不是真空 MGHD 边界的来源。

**6.10 色散与开集上的正面。** Christodoulou–Klainerman 小数据：MGHD 类时测地完备，故 $C^0$ 不可延拓（Galloway–Ling–Sbierski）。所以猜想的否命题（"泛型可延拓"）为假，且任何反例开集必远离平凡数据。

## 7. 对 2604.04877 的一处核对意见（请负责人复核）
其 Lemma 8.55（p.126）写作：若 $\int_1^\infty\big|\int_K\int_1^{\underline u}e^{\kappa\underline u'}[\mathfrak af+\mathfrak b\bar f]d\underline u'dy\big|^2e^{-\kappa\underline u}d\underline u<\infty$，则 $\int_K\int\underline u^p|f|^2<\infty$。按字面不成立：取 $\mathfrak a=1,\mathfrak b=0$，$f=\underline u^{-1}s(y)$，$s$ 光滑、$\int_Ks=0$、$s\not\equiv0$，左边为 0，而 $p\ge1$ 时右边为 $\infty$；所有假设都满足。证明最后一步把 $y$-依赖的 $\bar f$ 提出了 $\int_K$。因此 Theorem 4.38 对"每个"乘积紧集 $K$ 的陈述，其书面证明有缺口。应可修补：他们的应用只需每个邻域内存在某个 $K$，可像 Prop. 8.29 那样选小集合避免五模抵消。**定理 B 不使用该引理或 Theorem 4.38**，只用 §4 中逐点的断言。

## 8. 用到的公开结果与优先权
- 使用：Ringström 关于 $T^3$-Gowdy 的渐近速度、泛型性与未来完备性定理（仅定理 P；陈述已对照 Annals 2009 原文 §1.3–1.4，证明未核）；Ringström gr-qc/9911115（Lemma 2、6，Theorem 5；仅定理 O）；Alexakis–Fournodavlos 2004.00692（Theorem 1.1、2.2，Corollary 1.5；仅定理 N、推论 N′）；Fournodavlos–Rodnianski–Speck 2012.05888（Theorem 6.1、6.6；仅推论 R）；Fournodavlos–Luk 2003.13591（Theorem 1.1，(2.8)(4.11)；仅推论 R′）；Christodoulou Annals 149 (1999) 与 Kommemi 1107.0949 的边界分解（仅定理 Q、推论 Q′）；Li 2612.01346 Lemma 2.1 的观察者估计思路（仅定理 K）；Sbierski 2409.18838（Prop. 1.3 未来边界图；Prop. 3.6 能量计算；流同胚 Remark 3.22）；Luk–Sbierski 2604.04877（(4.1)–(4.6)、Thm 4.35、Prop. 4.40、(6.57)、(7.79)(7.80)(7.85)、(8.21)(8.22)、(8.43)、(8.52)(8.53)、Prop. 8.45、Prop. 8.54、(8.59)(8.60)）；Galloway–Ling–Sbierski 1704.00353；Hardy–Littlewood 极大定理；区域不变性。
- 2604.04877 的上界部分依赖 Dafermos–Luk 第二篇（其文献 [22]，标为 in preparation (2026)），定理 B 继承这一依赖。
- **先前工作（负责人原题面未列）**：
  1. Y. Li, *Sobolev inextendibility and the sharp endpoint for bifurcate vacuum weak null singularities*, hexagon 2612.01346（2026-12）：对 Luk 2018 的分岔特征真空类，在两侧生成元剪切平方发散下排除 $C^0\cap W^{1,2}_{loc}$ 未来延拓，不设对称；$1<p\le2$ 亦有；局部几何传递定理不需场方程。文中明言不是泛型 Cauchy 数据或 Kerr 内部的定理。同作者 2612.01235（双端球对称 EMS，延拓不设对称，谱恰为 $\{1\}$）、2612.02652（平面波）。
  2. GitHub `tomato414941/truth-mines` PR #1365（2026-12-24）、#1624（2026-12-26 01:21 UTC）：Lean 形式化的条件性判据，针对 Luk–Sbierski 型五模尾，附加"连通分支限制"与逐点包络假设。
  Li 的 Theorem 4.2 / Corollary 4.4（单面、正测度族版本）的局部假设是抽象给出的，其中要求 $|D_K\chi|\le c(1+|\chi|)$ 逐点成立（$K\parallel e_3$），由零结构方程这归结为 $\not\nabla\eta$、$K_{Gauss}$ 有界，而 2604.04877 Prop. 8.45(7)(8) 正给出这两个界，所以看来成立；于是用它代替定理 A，再加本稿 (4.2)(4.3)，很可能给出定理 B 的第二条证明（其余假设未逐条核对）。这也意味着定理 B 中属于本稿的部分主要是 (4.2)(4.3) 的接口，而非传递机制本身。
  3. **（23:55 后经 A.md、E.md 得知，并直接核对了其摘要与定理范围）** OpenAI, *Generic Future Inextendibility with Square-Integrable Connection Near a Fixed Kerr Spacetime*（2026-09-23，未经评审）：对每个固定的 $0<|a|<M$，双端 Kerr 桥数据的 $p_{10}$ 小邻域中，MGHD 有未来 $C^0\cap W^{1,2}_{loc}$ 延拓的光滑真空数据在加权光滑拓扑下为贫集。若正确，它解决原猜想的"近 Kerr 双端、未来方向"情形，**强于并覆盖本稿定理 B、H、I 在该邻域内的用途**（$s=2$）；不含单端坍缩、大初值、$a=0$、极端。
  4. Iarochkin–Mamleev–Solganik–Yurov, Zenodo 25620798（2026-12-25）：Luk–Sbierski 类时空，以十二条估计为条件，任何 $p>1$ 都不允许 $p$-可积联络，另有对数门槛。**它先于定理 B**；定理 B 应视为独立重证。
  我只读了这些的摘要、定理陈述和 Li 文部分证明，未审其正确性。
- Hintz 2606.28253 声称与 Dafermos–Luk 的结果合并，得到近次极端旋转 Kerr 数据的 Cauchy 视界**无条件 $C^0$ 稳定**，即 $C^0$ 版猜想在近 Kerr 双端数据的开集上为假。这与本题的 $W^{1,2}$ 门槛不冲突，但说明"单纯 $C^0$"版应视为已被否定（以这些预印本正确为前提）。本稿未核其证明。
- 因此 **定理 A 的结论类型不是首创**。本稿的增量至多是：不同的证明（位移律 + 短线段平均，不用光学流）；以因果凸性代替连通分支限制；把 2604.04877 的假设直接接到 $C^0\cap W^{1,s}$ 结论。定理 H、I、K、N、O、P、Q、引理 V 与推论 Q′、R、R′ 未见先前陈述（有限检索），其中方法来源已在各处注明。优先权须由负责人再查。

## 9. 首个实质缺口（通往原命题）
（若接受 OpenAI 2026-09-23 预印本，则近旋转次极端 Kerr 双端的 $s=2$ 未来方向已闭合，首个缺口直接变为**单端坍缩与大初值**：真空坍缩内部边界中，不由弱零面、挤压类空面组成的部分（尤其是从中心发出的局部零边界，即裸奇性或正则 Cauchy 视界）泛型不存在。这在球对称标量场模型中就是 Christodoulou 1999 的定理，在真空中没有对应物。以下按不依赖该预印本的口径叙述。）
（球对称 Einstein–标量场模型中，单端坍缩的对应命题已由定理 Q 闭合，外部输入只有 Christodoulou 的无裸奇性泛型性与边界分类；真空无对称情形的缺口如下。）
**缺"泛型 AF 真空初值的 MGHD，其每条不完备类时测地线都落入推论 D 的两种情形之一（或终于 $C^0\cap W^{1,2}$ 不可延拓的奇性）"。** 最先缺的一步：由泛型 Cauchy 数据推出视界上的 (4.1)–(4.6)（即使在 Kerr 附近）。在视界特征数据层面，(4.3) 的泛型性已由定理 H 给出；对慢衰减 AF 类，定理 I 把它归约为上界 (E1) 与渐近线性 (E2)(E3)，这三条是当前最具体的缺口（外区稳定性本身已有 Hintz 2606.28253，但其衰减率 $t^{-2-\delta}$ 低于 $q\ge7$ 的要求）；其后是单端坍缩中弱零奇性之后的边界结构：需证明它除可忽略部分外由定理 A 或定理 K 型的片组成（推论 D′），以及泛型无裸奇性、无正则紧致生成视界、末态为次极端旋转 Kerr。

**单端坍缩的条件性蕴含链（供组装用）。** 设 $\mathcal V$ 为光滑 AF 真空初值空间（Baire）中的开集，其中泛型（剩余集）数据的 MGHD 满足：
1. 外区：命题 T 的 (T1)–(T3)；
2. 存在 $u_f$ 使 $\{u<u_f\}$ 段 Cauchy 视界不吸收正测度的竖直线（定理 B+I，或 B.md 定理 G′、E.md 命题 11 / OpenAI 稿的方法，任取其一）；
3. $u_f$ 之后仍为弱零面的部分：剪切 a.e. $L^{s'}$ 发散（由第 2 条的定理 B 版本加命题 M 自动传播；若第 2 条只用 Baire 版本得到，则须另行对每个 $u$-紧段重复该论证）；
4. 类空部分由可数多个满足定理 K（或其位移变体）假设的块覆盖；
5. 其余边界（弱零与类空的交汇球、中心首奇点等）只对应可数个 TIP，或只吸收零测竖直线；没有从中心发出的局部零边界。

则由推论 D″，$\mathcal V$ 中泛型数据的 MGHD 没有 $\partial^+\ne\emptyset$ 的 $C^0\cap W^{1,2}_{loc}$ 延拓；若 $\mathcal V$ 的时间反演 $\{(h,-k)\}$ 也满足同样假设，取两个剩余集之交即得双向结论。球对称标量场模型中 1、4、5 由定理 Q 与 Christodoulou 定理满足，2、3 为空。真空中 4、5 完全未知，**这两条就是单端情形的实质缺口**：第 4 条是泛型 BKL/Kasner 型上界（只需 (K4′) 的积分发散，不需收敛），第 5 条是真空弱宇宙监督型命题。

## 10. 未核实项
- 2604.04877 内部的非线性估计（及其引用的未发表 [22]）未独立复核；(H3) 中 $\partial_\theta\chi$ 的界由 (6.57) 高阶版本推得，未逐项追常数。
- 6.4 中 Czimek 数据的光滑性；6.5 的两篇预印本；6.6 的胶合细节。
- 定理 P 引用的 Ringström 各定理只核对了陈述，未核证明；定理 N 所用主曲率渐近即其 (1.23)(1.24)（$K_{22}\sim d_2\sqrt{2M}r^{-3/2}$，$|K_{12}|$ 低阶），推论 R 所用估计即 2012.05888 的 (6.3b)(6.4a)(6.6)，推论 R′ 所用为 2003.13591 的 (1.4)(1.5)(2.8)，陈述均已对照原文，其证明未核；R′ 中"真解与近似解之差为 $t$ 的任意高次幂"即其 (4.11)（$N_0$ 可任取）加 Sobolev。
- 本席在 2026-12-27 00:05 之后把定理 Q 的步 1–4 从头重核一遍（符号、指数、测度论），未发现错误；这是自核，不是独立审稿。
- 定理 Q：Christodoulou/Kommemi 的边界分类与泛型性按已发表定理引用；光滑初值类内部的泛型性（而非 BV/AC 类）未核。
- 定理 I 的 (E1)–(E3)、推论 N′ 的外部输入 (a) 及 (T1)–(T3)、定理 H(iv) 的逐项范数比较、推论 D″ 注中 2510.07431 的构造，均未核。Hintz 2606.28253、OpenAI、Iarochkin 等预印本只读了陈述。
- 6.1(b) 中"任意紧集外有任意小紧支真空扰动"由局部化胶合（Corvino–Schoen、Chruściel–Delay）在无局部 Killing 初值时成立，未写细节。

## 10bis. 交叉阅读记录
23:55:17 之后（主攻满 45 分钟）读了 A.md 前半及 §8、B.md 的摘要与 §7′.3、D.md 和 E.md 的摘要。影响：§8 第 3、4 条的线索来自 A、E；定理 K、N–Q、C 及 §3–§5 的主要证明在此之前已落盘，未受影响；之后改动的是推论 D 的换端点（见该处）、命题 T、推论 D″ 的"几乎处处"口径（与 B.md 定理 D 的口径一致）。另逐步复核了 D.md 定理 B（§3.2–3.3：首达时刻导数、投影公式、层迭代与等周两分支）和 B.md 定理 D（§7′.2 步骤 0–5），未发现错误；另读了 B.md §7″.1–7″.2（定理 D″、G），未见错误但未逐项核范数；复核了 E.md 命题 10（时间反演、去掉可定向性），成立，且 OpenAI 稿 Definition 1.1 要求端点处类时，与本稿 $\partial^+$ 一致；E.md 命题 11：步骤 (1)、(4) 的逻辑核过，成立（(1) 中"末段留在楔内"可直接由边界同胚 $j^{-1}$ 的连续性得到），步骤 (2)(3) 原稿自述为改动清单，未核；复核了 D.md 命题 6（体积条件排除 $C^0$ 级的类空延拓点），成立，它与定理 K 互补：命题 6 门槛更低（单纯 $C^0$）但不管零点，定理 K 需要 $W^{1,1}$ 但对边界点的类空/零性质不加区分。两者合用：定理 K、Q、P、R 的类中，任何 $C^0$ 延拓的边界几乎处处为零点（只要体积条件成立），而 $W^{1,1}$ 时完全没有延拓；未复核 D.md §6 的其余各节与 B.md §7″.3 以后。与 B.md 命题 E 的对照：该处平面波有 $C^0\cap W^{1,2}$ 延拓且所有 $u,\theta=$ 常数的曲线趋于延拓中的点，但像在尖端是与类光方向相切的尖形域 $\{|\tilde u|<U'|\tilde V|^k\}$，$k>1$，没有端点处类时的 $C^1$ 曲线能从像内到达尖端，故这些点不属于本稿的 $\partial^+$；定理 A 与它不矛盾，且它再次说明 §2 中"端点处类时"的要求不可省。由 Galloway–Ling–Sbierski，任何未来可延拓的 $M$ 都有本稿意义的 $\partial^+$ 点，所以整体不可延拓结论不受影响。

## 11. 试过但放弃的路线
1. 对 Kasner 类空奇性用 $C^0\cap W^{1,2}$ 尺度论证：$\int\!\!\int|\hat\Gamma|^2t\,dt\,dx<\infty$ 给出 a.e. 共动线上提升 $N\to\infty$，但型 D 情形（双重主零方向）不能由弱曲率配对得矛盾；且 Kasner 的 $C^0$ 不可延拓性已有 Miethke 2408.05257。放弃；后改用体积比较，得定理 K，绕开了曲率配对。
2. 直接用弱曲率配对排除弱零奇性：同尺度平均 $\alpha\sim v^{-2}|\log v|^{-p}\gg r^{-3/2}$ 在提升有界时矛盾，但提升控制是关键，遂转为定理 A 的路线。
3. 利用非唯一性构造"更好的光滑结构"来否定猜想：被引理 3 堵死。
