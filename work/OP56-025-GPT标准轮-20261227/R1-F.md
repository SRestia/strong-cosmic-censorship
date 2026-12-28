# R1 F　囚禁弱视界的真空刚性

2026-12-27 UTC。读席位与指定交接 00:33:56 起，主攻计时 00:34:23 起。模型档位未见独立回显。工作区间、结论和边界在稿尾续记。

## 1　局部双零管内的零剪切迹

旧组 J.md Y4 只由前沿面积得到弱零膨胀，J4 的 (S) 要求零剪切。以下不假定切向导数的任何增长率，改用内部双零管。差别在于一族光滑无焦的逼近前沿及其归一需要另证。结论可局部化，横截面无需闭。后者重要，因渐近平坦 MGHD 内本就不可能有无边界紧类空超曲面，其向初始面的投影将开且闭。

**假设 D。** 取有限长周期 $v$ 及二维开截面 $S$，或对某个微分同胚取映射环面，在所论小管上存在一列 $v$ 方向不变的光滑截断函数，内层的支集在外层恒为一的区域内。半开管 $0<r\le r_*$ 完全在光滑真空侧，度量写作

$$
g=2a\,dv(dr+\kappa r\,dv)+
\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv),\qquad \kappa>0.
$$

$a,\gamma,\beta$ 在内部光滑，连续且 $W^{1,2}$ 到 $r=0$，$a>0,\gamma>0,\beta(0)=0$，前两项在极限仍正。$D$ 比单侧 Gauss 零图的内容不同，尤其 $a$ 允许非恒定，另一族零面是覆叠中的 $re^{\kappa v}=\mathrm{const}$。截断条件在普通积管自动。记

$$
n=\partial_v+\beta-\kappa r\partial_r,\quad
T=\tfrac12(\partial_v\gamma+\mathcal L_\beta\gamma-\kappa r\partial_r\gamma),\quad
\theta=\operatorname{tr}_\gamma T,\quad d\mu_r=dv\,dA_\gamma.
$$

**命题 1。** 在任一内管，$\partial_v\gamma(0)=0$ 分布成立，故连续的界面度量逐点不随 $v$ 变。另有

$$
\int\theta_+\,d\mu_r\le Cr,\qquad
\int_0^R\int(|\theta|+|T|^2)\,d\mu_r\,\frac{dr}r
\le CR+C\int_0^{2R}\|\beta(r)\|_{L^1}\frac{dr}r=o(\sqrt R).
$$

右边允许取较大管的范数。若 $\|\beta(r)\|_1=O(r)$ 或整管闭且不用角截断，后一式右端可取 $CR$。

**证明。** 取 $t=-\kappa^{-1}\log(r/r_*)$。$n=\partial_t+\partial_v+\beta$；由 $n^\flat=a e^{-\kappa v}d(re^{\kappa v})$ 得 $\nabla_n n=(n\log a-\kappa)n$。Raychaudhuri 方程给

$$
q=\theta/a,\quad H=|T|^2/a,\qquad nq=-\kappa q-H,\qquad H\ge aq^2/2.
$$

每一内管有 $|q|\le C$。确实对 $t\gg1$，$\beta=o(1)$ 使穿过每点的轨迹向前后各一单位均在较大管内，$e^{\kappa(t-t_0)}q$ 的导数不大于其平方的负常数倍。正值往前追溯一单位，负值顺流一单位，均不能爆破。

用固定截断 $\eta\ge0$，记 $E_m=\int\eta q_+^m d\mu_r$。体积导数公式为

$$
\frac d{dt}\int h\,d\mu_r=\int(nh+\theta h)d\mu_r .
$$

取 $m=2,\eta=\chi^2$，利用 $\theta q_+^2-2q_+H\le0$ 及上界，

$$
E_2'+2\kappa E_2\le\int|\beta\eta|q_+^2\,d\mu_r
\le\tfrac\kappa2 E_2+C\int|\beta|^2d\mu_r.
$$

这里 $\beta\eta$ 表示方向导数。Hardy 给 $\int^\infty e^{\kappa t}\|\beta\|_2^2dt<\infty$，故 $\int^\infty e^{\kappa t}E_2dt<\infty$。换较内层截断，$E_1'+\kappa E_1\le C\int_{\mathrm{supp}\,\eta}(q_+^2+|\beta|^2)d\mu_r$，积分得 $E_1\le Cr$。

对横截仿射方向 $l=a^{-1}\partial_r$ 取 $S_l=(2a)^{-1}\partial_r\gamma,\ X=\operatorname{tr}S_l$。$lX=-|S_l|^2$，所以 $X$ 的每层 $L^1$ 一致有界，由固定深度的值及 $W^{1,2}$ 即得。因 $\partial_r d\mu_r=aX d\mu_r$，$\int\eta(d\mu_r-d\mu_0)=O(r)$。再以 $h=\eta$ 使用体积导数公式，积分到任意未来时刻，用 $\theta_+$ 的界，得到所称的 $|\theta|$ 积分界。对 $q$ 的输运式乘内层截断，时间上从 $r=2R$ 的零截断过渡到 $r=R$ 的一，再在更深处截去，导数有界。由 $q$ 有界和 $|q|\le C|\theta|$ 得 $H$ 的同一界。Hardy 及 Cauchy–Schwarz 给尾部 $\int_0^{2R}\|\beta\|_1 dr/r=o(\sqrt R)$。

最后把 $2T$ 的定义在 $[R/2,R]$ 以 $dr/r$ 平均。$T,r\partial_r\gamma$ 的贡献趋零。$\mathcal L_\beta\gamma$ 配光滑测试张量后分部，所得 $\beta\,\partial\gamma/r$ 及 $\beta/r$ 的 $dr$ 积分分别由两 $L^2$ 和绝对连续性趋零。剩下 $\partial_v\gamma(0)=0$。证毕。

这个论证使用了两族横截方向的 Raychaudhuri，未用其余真空方程。首个限制是 D 的获得。单有连续非退化且联络平方可积的图卡，不自动允许这一选规或在选规后保持 Sobolev 正则性。

## 2　单侧仿射图的局部挠率界

改用 Gauss 零图 G，在上一节同类积管中写
$$
g=2dv(dr-\psi dv)+\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv).
$$
$\psi,\gamma,\beta$ 连续且 $W^{1,2}$ 到界面，$\psi(0)=0,\gamma(0)>0,\beta(0)=0$，截断条件如上。相对 J4 的记号 $\psi=\phi+\tfrac12|\beta|^2$。设 $L=\partial_r,\ n=\partial_v+\beta+\psi L,\ S=\partial_r\gamma/2,\ X=\operatorname{tr} S,\ \zeta=-\gamma\partial_r\beta/2$。$n$ 未必测地。
 
**命题 2。** 若 $|\psi|\le Cr$ 或 $|\phi|\le Cr$，在任一内管有
$$
\int_0^R\int|\zeta|^2d\mu_r dr\le C R,\qquad
\|\beta(R)\|_{L^2(d\mu_R)}\le C R.
$$
此处不要求 (S)、平行标架或整管紧，补旧组 J4 定理 1(b) 的局部版本。

**证明。** 用 $A=\sqrt{\det\gamma}$，$K$ 为二维高斯曲率。两式
$$
\partial_r\zeta+X\zeta=dX-\operatorname{div}S,\qquad
(\partial_v+\operatorname{div}_x\beta\,\cdot)(AX)+\partial_r(\psi AX)
=A(K+\operatorname{div}\zeta-|\zeta|^2)
$$
分别是 $\operatorname{Ric}_{rA}=0$ 及交叉聚焦方程，第二式第一项表示 $\partial_v(AX)+\partial_A(\beta^A AX)$。用 $A'=AX$ 和二维标量曲率变分，
$$
\partial_r(AK)=\partial_A\{A(\operatorname{div} S-dX)^A\},\qquad
\partial_r[A(K+\operatorname{div}\zeta)]=-2\partial_A(AS^{AB}\zeta_B).
$$
后一恒等式亦见旧组 I3 的曲率分部，E 席独立发来一般式。右端在 $r$ 上以 $W^{-1,1}$ 的散度表示可积，故 $A(K+\operatorname{div}\zeta)$ 对固定光滑测试函数在各层一致有界，弱极限存在。取 $v$ 不变的非负角截断 $\eta$，把交叉聚焦方程从 $0$ 积至 $R$。$\int |X|d\mu_r\le C$ 且 $X_-\le C$ 来自 $X'=-|S|^2$ 和 $S\in L^2$。因此 $\psi AX$ 的底边项趋于零，顶边项 $-\int\eta\psi Xd\mu_R\le CR$，第二种假设用 $\int|\beta(R)|^2\le R\int_0^R\int|\partial_r\beta|^2$。侧向项 $\int_0^R\int X\,\beta\eta\,d\mu_rdr=o(R)$ 由 Hardy 与 Cauchy–Schwarz。遂得首式，再对 $\beta$ 积分得次式。证毕。

附记，00:41:32 至 00:46:43 UTC 间，单个短思考后时钟跳变 5 分 11 秒，按中断保守扣除。

## 3　初始角图的精确平方恒等式

以下仍取 G，$|\psi|\le Cr$，另加 $\partial_v A(0)=0$。此为零膨胀迹，尚未用零剪切。若满足旧组 J.md 的 T3 或 L 席 R1-L §2 的适用条件，周期性给出该等式。令 $T=\frac12(\partial_v\gamma+\mathcal L_\beta\gamma)+\psi S,\ \theta=\operatorname{tr}T$。固定正深度 $r_*$，记
$$
D=(AK)(r_*),\quad W^i=(A\zeta^i)(r_*)+2\int_r^{r_*} AS^{ij}\zeta_j\,ds,\quad
P(r)=\frac1r\int_0^r(W-2A\zeta^\sharp)\,ds,\quad a=A\gamma^{-1}.
$$
这里及以后各场在积分深度取值，$D$ 是密度。由命题 2 的证明，$A(K+\operatorname{div}\zeta)=D+\partial_i W^i$。另一个交叉方程
$$
\partial_r(A\theta)=A(K-\operatorname{div}\zeta-|\zeta|^2)
$$
亦可直接用 $\theta=\partial_v\log A+\operatorname{div}\beta+\psi X$ 对 $r$ 微分并代入命题 2 的第二式得到。$\psi X$ 在 $r\to0$ 的 $L^1_{v,x}$ 意义下归零，其余两项乘 $A$ 的分布迹是 $\partial_v A(0)=0$。故
$$
A\theta=rD+r\partial_i P^i-\int_0^r A|\zeta|^2 ds. \tag{3.1}
$$
这对几乎每个初始标号 $v=v_0$ 和所有 $0<r<r_*$ 在角变量分布意义成立，先取有理深度再用正深度光滑性。

在此零片上取正光滑初始图 $r=f(x)=R e^{-u(x)}$，$p=df$。其未来零法向以 $dv=1$ 归一，取 $k=n-p^\sharp-\tfrac12|p|^2 L$。图上角切向 $e_A+f_A L$，故第一基本形式正是 $\gamma(f)$。膨胀记 $\theta_f$。恒有
$$
\begin{aligned}
A(f)\theta_f&=(A\theta)(f)-2A(f)\zeta^\sharp(f)\cdot p
 +\tfrac12 (AX)(f)|p|_{\gamma(f)}^2-\partial_i(a(f)^{ij}p_j),\\
\frac{A(f)\theta_f}f
&=D+\partial_i\{a(f)^{ij}u_j+P(f)^i\}
 -\frac1f\int_0^f A|\zeta-(I-sS)du|^2\,ds. \tag{3.2}
\end{aligned}
$$
外层 $\partial_i$ 包括图函数的导数，$S$ 在平方中升一指标后作用于余切向量。

第一式可沿瞬时流 $\partial_v f=\psi-\beta p+\frac12|p|^2$ 对 $A(f)$ 和角流 $\beta-p^\sharp$ 作体积变分。第二式把 (3.1) 用于 $f$，再用
$$
W(f)-P(f)=\frac2f\int_0^f A(I-sS)\zeta^\sharp ds,\qquad
\partial_r\big[r(1-rX/2)a\big]= A(I-rS)^2\gamma^{-1}.
$$
后式由 $a'=Xa-2AS^\sharp,\ X'=-|S|^2,\ S^2=XS-(\det S)I$ 得。积分下端为零，因为面积平方根凹性给 $rX=o(1)$ 一致。关于 $P$ 的分布运算只涉及与 $r$ 无关的一个 $L^2$ 余项除以 $r$，所以代入光滑正 $f$ 有意义。

**平滑版本。** 在固定 $cR\le f\le CR$ 上，对 $P(r,x)$ 在 $x$ 用正核卷积得 $P_\rho$。给定任意 $\delta>0$，$\rho$ 足够小（可依赖 $R$）时，对一切此类 $f$ 统一有
$$
A(f)\theta_f/f\le D+\delta+\partial_i\{a(f)^{ij}u_j+P_\rho(f)^i\}. \tag{3.3}
$$
证明时将右减左展开成 $du$ 的二次式。卷积前它等于 (3.2) 的非负平方。卷积后与在固定 $f,du$ 下把原二次式对 $x$ 卷积相比，各阶系数误差均 $o_\rho(1)$，因为 $A\theta,a,W,\partial_r(rP)$ 在此正深度带光滑。即使 $du$ 无界，常数余量 $\delta$ 也够。事实上二次部一致正定，记卷积后常数项 $H=(f^{-1}\int_0^f A|\zeta|^2 ds)*\rho$。线性系数至多 $\epsilon H^{1/2}+C_{\epsilon,R}$，因为 $W(f)-P(f)$ 的下端小区间可用上面第二条恒等式和 Cauchy–Schwarz，余段一致有界。$H$ 大时有固定正定余量，$H$ 有界时只在有界 $du$ 上取最小值即可。

附记，00:47:53 至 00:53:08 UTC 第二次跳时，保守再扣 5 分 15 秒；01:03:03 至 01:08:31 跨一次长段落工具调用再扣 5 分钟。累计 15 分 26 秒。

## 4　选取几乎等距的初始图族

令 $R\downarrow0,\ \epsilon=\sqrt R,\ \mathfrak L=1+|\log R|$。可选 $v_0=v_0(R)$ 及一族在稍大角盘上光滑、对 $0\le t\le1$ 严格单调的初始图
$$
f(t,x)=R e^{-u(t,x)},\qquad -1\le u\le 8,\quad q=u_t>0,
$$
使
$$
\begin{gathered}
\|u(0)\|_2^2+\int\!\!\int (q-2)^2\,dxdt\le C\epsilon\mathfrak L,\qquad
\int\sup_t |d_x u|^2 dx\le C\mathfrak L,\\
u\le4\quad\Longrightarrow\quad
(\theta_f)_+\le C(-f_t)/\epsilon. \tag{4.1}
\end{gathered}
$$
$u>4$ 的部分将在后续使用水平截断。构造不用切向导数增长条件。

**系数界。** 在 $-1\le z\le 5$ 写 $a(z,x)=a(Re^{-z},x),\ P(z,x)=P_\rho(Re^{-z},x)$，用 (3.3) 的平滑版本。选 $v_0$ 使
$$
\int \sup_z |P|^2 dx +\iint |P_z|^2 dzdx\le C\mathfrak L,\qquad
\sup_x\int |a_z|^2 dz=o(1). \tag{4.2}
$$
后式由 $rX=o(1)$ 及 $\int_0^R r|S|^2dr=o(1)$ 逐线一致而得。后一个界也可用 $X'=-|S|^2$ 分部及 $\int X=\log(A(R)/A(0))$。首式先取 $v$ 平均。$W(r)$ 在角变量和 $v$ 的联合 $L^2$ 范数平方为 $O(1+|\log r|)$，由 $\int_r^{r_*}|S\zeta|\le C(\int_r^{r_*}|\zeta|^2/s\,ds)^{1/2}$ 及命题 2 的层和即得。$P$ 用 Jensen，$P_z=P-W+2A\zeta^\sharp$ 在平滑前成立，最后用一维 Sobolev 及 Fubini。可以在初始片上定出 $\rho$，卷积不增加这些界（用略大角盘）。

角域以截断加常矩阵延成二维环面。在 $z\ge 5$ 令 $P=0$，$a=a(5,x)$，用 $4<z<5$ 作平滑过渡，$a$ 的变化一致 $o(1)$，所以 (4.2) 保持。$z<-1$ 一侧也平滑延长。令 $d_0$ 是大于 $D+1$ 的固定正常数。记
$$
\mathcal L w=d_0+\partial_i(a^{ij}(w,x)w_j+P^i(w,x)).
$$
取光滑非增 $\lambda(z)\ge0$，在 $z\ge0$ 为零，$z\le-1$ 时为充分大的常数（允许依赖 $R$，压住 $\epsilon\|(\partial_i P^i)(z,\cdot)\|_\infty$）。解
$$
u_*= \epsilon\mathcal L u_*+\lambda(u_*),\qquad
u(0)=u_*,\qquad u_t=2+\epsilon\mathcal L u+\lambda(u).
$$
椭圆式冻结系数后解带单调零阶项的方程，$H^1$ 一致界与紧嵌入用 Schauder 不动点，再由标量一致椭圆散度式的 Hölder 正则性与 Schauder 估计自举光滑。极值给 $-1\le u_*\le5$。抛物式是光滑系数的一致抛物标量散度方程；极值原理给 $-1\le u\le 5+(2+\epsilon d_0)t\le8$，有界性和通常的标量抛物 Hölder、Schauder 估计给到 $t=1$ 的延续。对固定 $R$ 的常数不要求一致。$q(0)=2+u_*\ge1$，而
$$
q_t=\epsilon\operatorname{div}[a\,dq+(a_z du+P_z)q]+\lambda'(u)q,
$$
故 $q>0$。由 (3.3)，$u\le4$ 时 $\theta_f\le f q/(\epsilon A(f))$。

**统一估计。** 具体选 $\lambda=0$ 于 $z\ge-1/2$。用 $u_*$ 测试椭圆式得到
$$
\int(u_*^2+\epsilon |du_*|^2+\lambda(u_*))dx\le C\epsilon\mathfrak L.
$$
故 $\int u_* dx=O(\epsilon\mathfrak L)$。在抛物过程中 $\lambda(u)\le\lambda(u_*)$，所以 $\int(q-2)dx=O(\epsilon\mathfrak L)$ 且非负。用 $\log(1+q)$ 测试微分方程，记 $I=\iint |dq|^2/(1+q)\,dxdt$。在 $t=0$，熵 $\int[(1+q)\log(1+q)-q]$ 超过常数 $q=2$ 的量至多 $C\epsilon\mathfrak L$，由 Taylor 和上述两界。终点熵由 Jensen 不低于常数值。故
$$
I\le C\mathfrak L+C\iint (|a_z|^2|du|^2+|P_z|^2)q\,dxdt.
$$
逐点 $qdt=du$ 表示对 $u$ 值作变量替换。由 (4.2) 右端至多 $C\mathfrak L+o(1)\int\sup_t |d_xu|^2 dx$。又因 $\int_0^1 qdt\le9$，积分 $d_xu=d_xu_*+\int_0^t d_xq$ 并 Cauchy–Schwarz，后一个积分至多 $C(\mathfrak L+I)$，吸收得所称角梯度界。

最后用 $q$ 测试 $u_t$ 的方程。以 $qdt=du$，$\int q\lambda(u)dt\le9\lambda(u_*)$。对空间散度项先在 $x$ 分部，再用
$$
(a\,d_xu+P)\cdot d_xq=\partial_t\{\tfrac12 a(d_xu,d_xu)+P\cdot d_xu\}
 -q\{\tfrac12 a_z(d_xu,d_xu)+P_z\cdot d_xu\}.
$$
两端及体项的积分均为 $O(\mathfrak L)$，由 (4.2) 和刚得出的 $\int\sup_t|d_x u|^2$ 直接控制，故 $\int q(q-2)\le C\epsilon\mathfrak L$。减去 $2\int(q-2)\ge0$ 得 (4.1)。证毕。

以上构造亦允许 $\epsilon\downarrow0$ 不同速率，只须 $\epsilon\mathfrak L\to0$，其余估计按原式保留。

## 5　改用类时最优输运得到单侧零管刚性

本节独立于 §§1–4。前述从零面出发的方案遇到割触及仿射速度很小的区域，单有 $o(1)$ 的例外集体积不足以让 Hessian 与图上联络配对。本节直接在内部光滑真空度量上作类时最优输运，使用其各时刻的四维体积密度界。关键做法是同时在一个固定角盘里填入许多抛物尺度小格，由所有小格合成一个计划，不能逐格套用体积界。

### 5.1　陈述

沿用 G 的单侧 Gauss 零图
$$
g=2dv(dr-\psi\,dv)+\gamma_{ij}(dx^i-\beta^i dv)(dx^j-\beta^j dv).
$$
$0<r<r_*$，$x$ 在二维开盘，$v$ 在有限实区间或周期积管，$\gamma>0$ 到边界，$\beta(0)=\psi(0)=0$，各分量内部光滑，到界面 $C^0\cap W^{1,2}$。只用类时 Ricci 非负。增加如下关于一个标量分量的假设，任一内区均可用
$$
|\psi|\le Cr,\quad k\in L^\infty_{v,x},\qquad
R^{-1}\int_{0<r<R}|\psi_r-k(v,x)|^2\,dv\,dx\,dr\longrightarrow0. \tag{5.1}
$$

**定理 F。** 在周期积管，$\gamma(0,v,x)$ 与 $v$ 无关。此处不要求两族光滑零面，不预设面积迹恒定，不要求 $\kappa$ 为正或非零，不控制 $\gamma_r,\beta_r$ 的逐点大小或任何切向增长率。局部实区间上的结论见 (5.10)。

(5.1) 不是一般弱延拓的已知结论。它包括 $\psi_r\to-\kappa$ 一致的情形。证明不依赖 §3 的初始图变换，也不以 §4 的进一步收敛预期为前提。

### 5.2　使用的输运事实与局部化

在光滑整体双曲时空，取固定 $0<p<1$，以通常时距 $\tau$（非未来因果对取零）定义连续收益
$$
c(P,Q)=(\tau(P,Q)^p-\sigma^p)_+,\qquad\sigma>0.
$$
对紧支、绝对连续、有界密度的两端概率，在所有计划中最大化收益。只取最优计划的正收益部分 $\pi$，保留原质量。它对自己的边缘在未来因果计划中亦为 $\tau^p$ 最优，否则替换即改进收益。其支撑在 $\{\tau\ge\sigma\}$。若各最优类时线上的 Ricci 非负，则按仿射比例 $s\in[0,1]$ 的插值测度有密度
$$
\|\rho_s\|_\infty\le
\|\rho_{\rm start}\|_\infty^{1-s}\|\rho_{\rm end}\|_\infty^s. \tag{5.2}
$$
右端可用全量两端的密度，均相对同一常数倍的 Lorentz 体积。

依据 [McCann 1808.01536, Thm. 7.1](https://arxiv.org/pdf/1808.01536#page=51)，把归一后的 $\pi$ 分成分离的块，插值互相奇异。紧支内代价有界且严格类时，所需对偶值有限。由其 [Cor. 5.11 与 Prop. 6.1](https://arxiv.org/pdf/1808.01536#page=43)，各块几乎每条线上 $-\log J_s$ 凸，由密度换元得 (5.2)，块的归一因子抵消。雅可比证法只用线上的 Ricci，故可在辅助时空中使用。这里核对的是原文陈述和推论所需条件。

取 $v$ 覆叠中的一个固定有界窗，令 $r=R\rho,\ x=x_j+\sqrt R X$，用 $g/R$ 算时距。写
$$
g/R=2dv(d\rho-\Psi dv)+G_{ij}(dX^i-B^i dv)(dX^j-B^j dv),\qquad
\Psi=\psi/R,\quad G=\gamma,\quad B=\beta/\sqrt R.
$$
记号可因各小格平移原点改变。两端 $\rho$ 在固定正紧区间，$v$ 先后有正间隔。每条相连的因果线都满足
$$
c\le\rho\le C,\quad
\int|X_v-B|^2dv\le C,\quad
\operatorname{diam} x\le C\sqrt R+C\sup|\beta|=o(1). \tag{5.3}
$$
由 $\rho_v\le\Psi-\tfrac12|X_v-B|_G^2$ 和 $|\Psi|\le C\rho$ 得，$dv=0$ 段只降低 $\rho$。可把较大角盘外平滑补成二维环面，保留这些粗界，取 $v$ 有界开窗、$e^{-C_1v}\rho$ 在有界正开区间，$C_1>C$。后者严格向未来递减，前者单调，因果菱形紧，得到整体双曲辅助区。由 (5.3) 从内盘到内盘的因果线不经过补入区。

### 5.3　类时速度的平均闭合

取较小的固定宏观角盘 $U$。假设两端概率对 $dv\,d\rho\,dx$ 的密度有与 $R$ 无关的界。注意这里是物理角变量 $x$，不是 $X$。可允许界依赖下节的格形参数和 $U$。因为 $A\,dv\,d\rho\,dx$ 是 $g/R$ 的常数倍体积，(5.2) 给出对所有仿射时刻同样的结论。以下对正收益计划 $\pi$，可去掉质量 $o(1)$ 的一部分，使其余测地线上同时有
$$
\begin{array}{c|ccccccc}
 F & B &\Psi_\rho-k(v,x)&\Psi-\rho k(v,x)&
 \partial_X\Psi&\partial_X B&\partial_X G&B_\rho\quad;\quad G_\rho\\
 \|F\|_{L^2(ds)} &o(1)&o(1)&o(1)&o(R^{-1})&o(R^{-1/2})&o(1)&o(1)\quad;\quad o(R^{1/2})
\end{array} \tag{5.4}
$$
因为将这些平方逐时平均，由 (5.1)、$W^{1,2}$ 和 $\beta(0)=0$ 直接得到各尺度的小 $o$。例如 $\partial_X\Psi=R^{-1/2}\partial_x\psi$，而 $G_\rho=R\partial_r\gamma$，$d\rho=dr/R$。除以各显示尺度后再用 Markov。

这些都是仿射时间 $s$ 下的估计。设 $w=dv/ds>0,\ P=G(X_v-B,\cdot)$，线的固有长 $\ell\ge\sigma$，由
$$
-2\rho_v+2\Psi=|P|^2_{G^{-1}}+\ell^2/w^2
$$
得 $\ell\le C,\ \int w\,ds+\int w^{-1}ds+\int |P|^2 w\,ds\le C$。故有起点 $s_*$ 处 $c\le w\le C,\ |P|\le C$。测地线方程的径向、角向动量式分别为
$$
\begin{split}
-(\log w)_v&=\Psi_\rho+P_i\partial_\rho B^i-\tfrac12 (\partial_\rho G)(P^\sharp,P^\sharp),\\
(wP_i)_v/w&=-\partial_{X_i}\Psi-P_j\partial_{X_i} B^j+\tfrac12(\partial_{X_i}G)(P^\sharp,P^\sharp).
\end{split} \tag{5.5}
$$
可对拉格朗日量 $w\,\dot\rho-\Psi w^2+G(\dot X-Bw,\dot X-Bw)/2$ 直接取变分。

先从 $s_*$ 向两侧延续于 $C_*^{-1}\le w\le C_*$ 内，$C_*$ 固定大常数。令 $M=\sup |P|$ 为所论段的欧氏上界。对 $|wP|^2$ 用第二式，$\int |P|^2dv\le C$，由 Cauchy–Schwarz 即
$$
M^2\le C_{*}'\{1+\|\partial_X\Psi\|_2+
M\|\partial_X B\|_2+M^2\|\partial_X G\|_2\},
$$
故 $M=o(R^{-1/2})$。代回第一式给
$$
\int|(\log w)_v+k(v,x(v))|\,dv=o(1).
$$
特别 $G_\rho$ 项至多 $C\|G_\rho\|_2 M=o(1)$。因 $k$ 有界，取足够大的固定 $C_*$ 即闭合整个 $[0,1]$。还得到 $\operatorname{diam}X\le C$，$\int|B|^2dv=o(1)$。这一步不能以单条光线的 $L^2$ 假设代替 (5.4)。

### 5.4　模型窗与格形

选 $x_*$ 为 $x\mapsto k(\cdot,x)$ 在 $L^2_v$ 的 Lebesgue 点，缩小上述盘 $U$ 到 $x_*$。各极限均依次取 $R\downarrow0$、$U\downarrow\{x_*\}$，最后才缩小格内试验大小 $\delta$。严格说可依每个 $\delta$ 对 $U,R$ 作对角选取。置
$$
k_*(v)=k(v,x_*),\qquad m(v)=e^{-\int^v k_*},\quad du=dv/m(v),\quad z=m(v)\rho,\quad G_*(u)=\gamma(0,v,x_*).
$$
于是 $du\,dz=dv\,d\rho$，模型度量为 $2du\,dz+G_*(u)dX^2$。对所论平均可把 $k(v,x)$ 替换为 $k_*(v)$，因为密度界在下述构造中仅按 $C_\delta/|U|$ 增长，且由 (5.3) 因果线始终在 $2U$。这一步替换后，上一小节对余下测地线给
$$
u(s)=u(0)+s\Delta u+o(1),\qquad du/ds=\Delta u+o(1),
$$
因 $d_v\log(w/m)=o_{L^1}(1)$。原度量中 $B$ 变为 $mB$，$\Psi$ 变为 $m^2(\Psi-k_*\rho)$，在每条保留的线上分别为 $L^2$ 小和 $L^1$ 小。

固定 $u_0<u_1,\ z_0>z_1>0$，$u_s=(1-s)u_0+s u_1,\ z_s=(1-s)z_0+s z_1$。记
$$
M_s=\int_{u_0}^{u_s}G_*^{-1}(u)du,\quad
H=H^\top,\quad D_1=I+\lambda M_1 H,\quad D_s=I+\lambda M_s H
$$
其中 $\lambda$ 可正可负，绝对值充分小。角盘内置完整的周期小格，中心 $x_j$ 间距 $L\sqrt R$，$L$ 大过上面的 $\operatorname{diam}X$ 粗界再留余量。起端与终端各格分别取
$$
|u-u_i|\le\delta,\quad |z-z_i|\le\delta,\quad
x=x_j+\sqrt R\,\delta D_i\,y,\qquad y\in\mathbb B^2,\quad i=0,1.
$$
赋予 $du\,dz\,dx$ 均匀概率，各端同格等质量。取 $0<\sigma<\ell_*/2$，其中 $\ell_*^2=-2(u_1-u_0)(z_1-z_0)$。小 $\delta$ 时各端按上述顺序分离。$L$ 可事先固定，因为 (5.3) 及 $\int|B|^2dv\le1$ 给出的 $\operatorname{diam}X$ 不依赖网格、$\delta$ 或密度界。$R$ 足够小时总密度界为 $C_\delta/|U|$。由 (5.3)–(5.5)，最优计划中正收益且属于保留部分的线只能连接同一格。

在下文用 $o_{R,U}(1)$ 表示先取前两极限的误差。对这些线有
$$
\ell^2=-2\Delta u\,\Delta z-\Delta u\,E+o_{R,U}(1),\qquad
E=\int_{u(0)}^{u(1)}G_*(X_u,X_u)\,du .
\tag{5.6}
$$
直接在 $u$ 参数下对固有长归一式积分即可。$E$ 一致有界，且
$$
E\ge \delta^2 Q(y,Y)-O(\delta^3),\quad Q(y,Y)=(Y-y)^\top M_1^{-1}(Y-y),
\quad Y=D_1 y_1,
$$
其中 $y=y_0$，$y_i$ 是两端格内的单位圆盘坐标。真实端点区间的最小能量把 $M_1$ 换为该区间上 $G_*^{-1}$ 的积分，差为 $O(\delta)$。最小路径有 $G_*X_u$ 恒定，能量余项恰为相对于它的速度差平方积分。

### 5.5　近最优性强制中间格形

先给试配。端点的 $u,z$ 作平移，角标号 $y_1=y_0$。用上面的最小路径插值 $X$。在每个固定 $u$ 及固定端点平移偏差下，轨迹的角映射是接近恒等的线性同构，所有小格合起来有 $C_\delta/|U|$ 的宏观密度界。由于
$$
\sup_{0<\rho\le C}|B|^2\le C\int_0^{CR}|\beta_r|^2dr,\qquad
\sup_{0<\rho\le C}|\Psi-\rho k|^2
\le (C/R)\int_0^{CR}|\psi_r-k|^2dr,
$$
除质量 $o_{R,U}(1)$ 外，沿这些试配角路径的误差亦小，且与正紧窗内的 $\rho$ 选择无关。在原度量沿试配路径解
$$
z_u=m^2(\Psi-k_*\rho)-\tfrac12 G(X_u-mB,X_u-mB)-\tfrac12 c^2,
$$
调整常数 $c$ 使到达指定终点。事实上在模型值两侧各取稍小的固定偏差，积分误差由上述一致界控制，轨道不离较大正紧窗，介值定理即给 $c^2=-2\Delta z/\Delta u-E/\Delta u+o_{R,U}(1)$。故试配的收益至少是
$$
\ell_*^p-\sigma^p-c_*\delta^2\langle Q(y,D_1y)\rangle-O(\delta^3)-o_{R,U}(1),
\quad c_*=\tfrac p2 \ell_*^{p-2}(u_1-u_0)>0. \tag{5.7}
$$
尖括号指单位圆盘均匀平均。

反向上界，用 $F(a,b)=(2ab)^{p/2}$ 在 $(a,b)=(\Delta u,-\Delta z)$ 正象限上的凹性和 (5.6) 对能量项的上切线。若保留部分质量为 $1-\eta$，则全计划收益至多
$$
\ell_*^p-\sigma^p-(\ell_*^p-\sigma^p-C\delta)\eta
-(c_*-C\delta)\int_{\rm retained}E\,d\pi +o_{R,U}(1).
$$
因为纵向增量在全计划上的平均恰等于中心增量，删去质量 $\eta$ 只改变一阶偏差 $O(\eta\delta)$。删去的正收益例外质量为 $o_{R,U}(1)$，其时距有界。由 $M_1^{-1}D_1$ 对称正定，同分布的 $y_0,y_1$ 满足
$$
\langle Q(y_0,D_1y_1)\rangle_\pi
=\langle Q(y,D_1y)\rangle+
\langle(y_1-y_0)^\top M_1^{-1}D_1(y_1-y_0)\rangle_\pi
$$
（此式对全计划，跨格只用各自格内坐标）。比较 (5.7)，去掉的角项乘 $\delta^2$ 后仅 $O(\eta\delta^2)$，故
$$
\eta+\delta^2\int_{\rm retained}|y_1-y_0|^2d\pi+
\int_{\rm retained}(E-E_{\min})d\pi
\le C\delta^3+o_{R,U}(1). \tag{5.8}
$$

于是仿射比例 $s$ 时质量 $1-o(1)$ 在各格如下放宽的窗口中
$$
|u-u_s|,|z-z_s|\le(1+o(1))\delta,\qquad
X\in\delta(D_s\mathbb B^2+o(1)\mathbb B^2).
\tag{5.9}
$$
确实，$u$ 已知近似匀速，$z$ 由归一式与 $E=o(\delta)$ 得出；角位置用最小路径及 (5.8) 的平方余项。在这里和下式中，小 $o$ 按 $R,U,\delta$ 顺序，先前的 $o_{R,U}(1)$ 可以对每个 $\delta$ 取得比任意指定的 $\delta$ 幂小。

### 5.6　体积不等式

记 $A_i=\sqrt{\det G_*(u_i)}$，并类推定义 $A_s$。若格数为 $N$，写 $V=N(2\delta)^2R\delta^2|\mathbb B^2|$。则对 $A\,du\,dz\,dx$，两端密度上界分别为 $(1+o(1))/(V A_i\det D_i)$，而 (5.9) 总体积不超过 $(1+o(1))V A_s\det D_s$。应用 (5.2) 再令误差消失即得
$$
\boxed{\quad A_s\det(I+\lambda M_s H)
\ge A_0^{1-s}\,[A_1\det(I+\lambda M_1 H)]^s.\quad} \tag{5.10}
$$
任意有限实区间及上述参数均成立。

周期积管取覆盖空间上任意有限窗。置 $\lambda=0$，$\log A$ 关于 $u$ 凹。每个 $v$ 周期平移对应 $u$ 上保持定向的仿射重参数，端值相同，故该凹函数恒定（任取同一轨道三个连续周期点，凹性取等）。对 $\lambda=0$ 在两侧取导，得 $\operatorname{tr}(M_s H)=s\operatorname{tr}(M_1 H)$。对称 $H$ 任意，故 $M_s=sM_1$，再由 $G_*$ 连续得其为常数。这对几乎每个 $x_*$ 成立，连续性去掉余下零测集，证毕。

**边界。** 以上得到的是弱视界的内蕴等距流，不能推断内部时空有 Killing 场。单侧 G 及 (5.1) 均未从任意延拓条件中推出。前面 §§1–4 无论是否有进一步应用，均不作为本节证明的依赖。

## 6　取消法向极限条件，以标量导数有界代替

**定理 F′。** 在真空中，定理 F 的 (5.1) 可整体换成
$$
|\psi_r|\le C. \tag{6.1}
$$
允许任意振荡，不要求其符号。定理 F′ 使用本稿 §2，不依赖 §§3–4。理由是高角频、低 $v$ 频的部分受 $R_{nn}=0$ 控制，高 $v$ 频的部分沿类时输运轨迹积分消去。以下给出细节。记物理角坐标为 $x$，$\rho=r/R$，仍用 $\Psi=\psi/R$。所有 $L^p$ 若不另说均对固定有界窗的 $v,x,\rho$，只在 $\rho$ 有正上下界的内窗上作平滑。使用输运之前先固定宏观盘。

### 6.1　角低频

保留 §2 记号，并设 $b=\psi_r$。两条真空式为
$$
\begin{aligned}
b_r&=-K+\theta X-S:T+3|\zeta|^2,\\
\Delta_\gamma\psi&=n\theta-b\theta+|T|^2-2\zeta\cdot d_x\psi.
\end{aligned} \tag{6.2}
$$
核算可用 $\nabla_nL=-bL+\zeta^\sharp,\ \nabla_Ln=-\zeta^\sharp,\ \nabla_nn=bn+\nabla_\gamma\psi$，及
$\nabla_A n=T_A{}^B e_B-\zeta_A n,\ \nabla_A L=S_A{}^B e_B+\zeta_A L$。将 $\operatorname{Ric}(Y,Z)=\operatorname{div}(\nabla_Y Z)-Y\operatorname{div} Z-\operatorname{tr}(\nabla Y\nabla Z)$ 分别用于 $(n,L)$ 和 $(n,n)$，前者再用交叉聚焦式。

由首式及 §2 曲率分部，$\partial_r(Ab)=\partial_i(A\zeta^i-W^i)+F$，其中 $F\in L^1(dv\,dx\,dr)$，且 $W(r)$ 强收敛于 $W(0)$ 于 $L^1_{v,x}$，因 $\partial_r W=-2AS\zeta$。所以 $b$ 有分布迹 $k\in L^\infty$。在 $r$ 积分两次，并用 $A\to A_0$ 一致，有
$$
A_0(\Psi-\rho k)=o_{L^1}(1)+
 R\operatorname{div}_x\{\mathcal U_R-\tfrac12\rho^2W(0)+o_{L^1}(1)\},
\qquad\|\mathcal U_R\|_2\le C,
$$
后一个界正是命题 2 给 $\zeta$ 的界。用固定光滑截断局部化，导数落在截断的项仍可并入小误差。令 $P_{<K}$ 为角变量光滑低通，$\delta_0>0$ 固定，$K_0=\delta_0/R$。则
$$
\limsup_{R\to0}\|P_{<K_0}(\Psi-\rho k)\|_1\le C\delta_0. \tag{6.3}
$$
这里用角卷积核一阶导数的 $L^1$ 为 $O(K_0)$，且 $[P_{<K_0},A_0]$ 作用在有界函数上由一致连续性趋零。固定的 $k$ 的高频余项趋零。

### 6.2　角高频而时间频率不高的部分

先用 $\chi$ 作固定紧截断，在所需内窗为一，$\chi$ 可选成 $v,x,\rho$ 变量的乘积。取光滑带通分解 $\sum_{K\ge K_0}\Delta_K=1-P_{<K_0}$，$K=2^jK_0$。令 $S_h$ 表示仅按 $\rho$ 卷积，尺度 $h>0$ 固定小；$P^v_{\le\omega}$ 是时间低通。对任意固定大数 $N$ 有
$$
\sum_{K\ge K_0}\big\|S_h P^v_{\le N\sqrt R K}\Delta_K(\chi\Psi)\big\|_1\to0. \tag{6.4}
$$

证明。取 $a^{ij}=\gamma^{ij}$（此处不含面积因子），角区外平滑延为常矩阵，不影响内窗。在固定 $v,\rho$ 切片，将带通乘子除以 $-a^{ij}\xi_i\xi_j$，得到输出点冻结系数的算子 $T_K$。其核和关于矩阵参数的导数（固定有限阶）均由 $C_m(1+K|x-y|)^{-m}$ 控制，一阶核导数多一个 $K$。故在体积范数下
$$
\|\Delta_K w -T_K(a^{ij}\partial_{ij}w)\|_1
\le C K^{-2}\|\partial_x a\|_2\|\partial_x w\|_2 .
$$
确实，系数差 $a(x)-a(y)$ 乘二阶导数，分部一次，利用平移的 $L^2$ 差分界。对 $w=\chi\Psi$，两范数依次 $o(R^{-1/2}),o(R^{-3/2})$。故误差总和为 $o(1)$。这里须先在角向冻结，再作时间和径向低通。

由 (6.2) 第二式，$a^{ij}\partial_{ij}w$ 是以下四类之和
$$
R^{-1}\{\partial_v(\chi\theta)+\partial_i(\chi\beta^i\theta)
+\partial_\rho(\chi\Psi\theta)+\mathcal R\},
\qquad \|\mathcal R\|_1=o(R^{-1}).
$$
含两个物理一阶导数的项（包括角联络乘 $\partial_x\psi$）由 $W^{1,2}$ 立即给出后一界。其余项只含固定截断导数与有界系数。注意 $\|\theta\|_2=o(R^{-1/2}),\ \|\beta\|_2=O(R)$，后者由命题 2。分别把导数移到核上：
* 时间低通核给出 $N\sqrt R K$，故第一项的界为 $R^{-1}K^{-2}N\sqrt R K\,o(R^{-1/2})$。若导数落在冻结参数，还给出 $CR^{-1}K^{-2}\|\partial_v a\|_2\|\theta\|_2$。
* 角散度项给 $CR^{-1}K^{-1}\|\beta\|_2\|\theta\|_2$，因对输入变量分部不打到冻结参数。
* 径向项给 $C R^{-1}K^{-2}(h^{-1}+\|\partial_\rho a\|_2)\|\theta\|_2$，其中 $\|\partial_\rho a\|_2=o(\sqrt R)$。
* 最后一项给 $CR^{-1}K^{-2}\|\mathcal R\|_1$。

求和均为 $o(1)$。证明了 (6.4)。

### 6.3　高时间频率沿输运线消失

余项为 $\partial_v H_R$，其中
$$
H_R=S_h\sum_{K\ge K_0}\partial_v^{-1}
(1-P^v_{\le N\sqrt R K})\Delta_K(\chi\Psi).
$$
有
$$
\|H_R\|_\infty+\|\partial_\rho H_R\|_\infty\le C_h\frac{\sqrt R}{N\delta_0},
\quad
\|\sup_\rho|\sqrt R\,\partial_x H_R|\|_{L^2_{v,x}}\le C_h/N.
$$
首式按带求和，时间高通原函数的卷积核 $L^1$ 界为 $C/(N\sqrt R K)$，可由继续作时间 dyadic 分解得到。次式先用角频率有限重叠和 Plancherel，再用径向平滑。对 (6.3)、(6.4) 经过 $S_h$ 的误差也可在 $L^1_{v,x}$ 内取 $\sup_\rho$，因为径向平滑核可在估计中用 $C_h$ 代替。

由此对任何曲线族，只要
$$
\int |X_v|^2dv+\operatorname{TV}(\rho)\le C,\quad
\mathbb E\int F(v,x(v))\,dv\le C_1\|F\|_{L^1_{v,x}}\quad(F\ge0),
$$
便有
$$
\mathbb E\sup_{J}\left|\int_J(\Psi(v,\rho(v),x(v))-\rho(v) k(v,x(v)))dv\right|\to0. \tag{6.5}
$$
$J$ 遍取线上的子区间。取绝对连续曲线即可。确实，沿路径对 $\partial_v H_R$ 作一次分部，上面两界将代价控制为 $o(1)+C_{h,C,C_1}/N$。其余误差为 $C h+C_{h,C_1}\delta_0+o(1)$，因 $\Psi$ 对 $\rho$ 一致 Lipschitz。先取 $R$ 极限，再放大 $N$，最后缩小 $\delta_0,h$。同样结论允许固定 Lipschitz 的时间权乘被积函数，且估计在给定角路径时对一切满足全变差界的径向路径同时成立。

### 6.4　改动仿射速度结论

将 (6.5) 用于 §5 的两族线。最优测地线的 (5.4) 去掉第二三列，$w$ 的闭合只用 $|\Psi_\rho|\le C$，故 (5.2) 可换用 $dv$，角路径满足 §6.3。试配线在 §5.5 已有角密度界。两者的 $\rho$ 全变差都由 (5.3) 或其直接的试配版本控制。用 $k_*$ 替换 $k$ 的步骤保持不变。由此试配仍有 (5.7)。

在最优测地线上不预设 $u$ 近似匀速。令 $d=du/ds$，它已有正上下界。将 (5.6) 改为
$$
\ell^2=-2\Delta u\,\Delta z-\Delta u E-\ell^2 D_w+o_{R,U}(1),\qquad
D_w=\Delta u\int_0^1\frac{ds}{d}-1\ge c\int_0^1|d-\Delta u|^2ds.
$$
这来自归一式积分、(6.5) 和 $1/d$ 的一致严格凸性。比较收益时 $\ell\ge\sigma$，所以 (5.8) 左边还可加上 $c\int_{\rm retained} D_w\,d\pi$。从而除去消失质量，$\|d-\Delta u\|_2=o(\delta)$，由归一式在部分区间的积分与 (6.5) 也得 $z$ 在每个中间时刻距匀速插值 $o(\delta)$。于是 (5.9)、(5.10) 和结论不变。证毕。

## 7　进一步取消标量导数有界，仅留线性消失上界

以下为更强的独立推导，关键估计在 §§7.2–7.4，尚需同行核对。它保留 §5 的单侧 Gauss 零坐标假设和各分量 $C^0\cap W^{1,2}$，但只用
$$
|\psi|\le Cr. \tag{7.1}
$$
**定理 F″（候选）。** 真空下，(7.1) 即足以代替定理 F 的 (5.1)。因此在周期积管有弱视界零剪切。下面给出证明。

### 7.1　所需的路径估计

仍写 $\rho=r/R,\ \Psi=\psi/R,\ b=\psi_r$，在稍大的固定正 $\rho$ 区间工作。所有空间范数按 $v,x,\rho$，$x$ 用原角坐标。小 $o$ 随 $R\to0$，先固定宏观角盘。由 §6.1，$Ab$ 的分布迹存在，因该处的 $F$ 中 $A_r b$ 仍是 $L^1$。此迹为 $A_0 k,\ k\in L^\infty$。确实，$Ab$ 的径向平均与 $A_0\psi/r$ 在 $L^1$ 中相差 $o(1)$，由 $\|A-A_0\|_2=o(\sqrt R),\ \|b\|_2=o(R^{-1/2})$，平均前按层取范数或直接在 $0<r<R$ 上用 Hardy 都可。$|\psi/r|\le C$ 给出断言。

考虑任意族绝对连续的路径，参数区间可变但在固定 $v$ 窗内，$X=x/\sqrt R$（可加常平移）。假设
$$
\mathbb E\int F(v,x(v),\rho(v))dv\le C\|F\|_1\quad(F\ge0),\quad
\int|X_v|^2dv+\operatorname{TV}(\rho)\le C,\quad
\|X_v\|_\infty+\|\rho_v\|_2\le C R^{-1/2}. \tag{7.2}
$$
这里允许次概率，包括止于某一时刻的路径。则
$$
\mathbb E\sup_J\left|\int_J(b-k)\,dv\right|\to0,\qquad
\mathbb E\sup_J\left|\int_J(\Psi-\rho k)\,dv\right|\to0. \tag{7.3}
$$
第二式由第一式沿 $\rho\mapsto t\rho$，$t\in[\delta,1]$，积分并用有界变差分部得出。固定 $\delta>0$ 时各界和换元一致，$0<t<\delta$ 的总贡献直接用 (7.1) 控制。

### 7.2　密度乘子和径向分解

置 $\Pi=A\Psi,\ B_0=Ab,\ D_0=(\partial_\rho A)\Psi$（本节 $B_0$ 与角移 $B$ 无关）。则 $B_0=\partial_\rho\Pi-D_0$，$\Pi$ 有界，$\|D_0\|_2=o(\sqrt R)$。角低频有
$$
\limsup_{R\to0}\|P_{<c/R}(B_0-A_0 k)\|_1\le Cc. \tag{7.4}
$$
这里 $c$ 任意固定小常数。证明同 (6.3)，只需积分一次，不需换出面积因子。加固定截断后同样成立。

在正紧窗上，另有
$$
\partial_\rho B_0=R\operatorname{div}_x U+T+F,\qquad
\|U\|_2+\|T\|_2\le C,\quad\|F\|_1=o(1). \tag{7.5}
$$
若直接对 (6.2) 应用曲率分部，$U$ 中的 $W$ 只有 $O(\sqrt{|\log R|})$ 界。为此先将等式减去其关于 $\rho$ 的光滑加权平均，权函数 $h$ 在同一较大正窗内紧支且积分一。左端减去的平均为 $\int h''\Pi+h'D_0\,d\rho$，可移到 $T$。$W-\int hW$ 则有一致 $L^2$ 界，因同层 $\int s|S|^2ds$ 逐线有界，且 $\int|\zeta|^2ds/s$ 在 $v,x$ 的 $L^1$ 有界。其余项乘 $R$ 后在缩放窗上 $L^1$ 趋零。

乘固定光滑紧截断 $\chi(v,x,\rho)$，将
$$
B_c=\chi B_0-\chi_\rho \Pi
=\partial_\rho(\chi\Pi)-2\chi_\rho\Pi-\chi D_0
$$
平滑零延至欧氏空间。(7.5) 对 $B_c$ 仍成立，因为径向微分不再含 $\chi_\rho B_0$。截断在目标窗恒一。对 $B_c$ 作低通时，扣去 $-\chi_\rho\Pi$ 项在内窗恒为零，因低通只在 $x$ 变量作，截断取乘积形。

角带通的另一估计来自 $R_{nn}=0$。对任意上述固定截断 $\chi$，$K\ge c/R$ 为 dyadic 角频率，
$$
\Delta_K(\chi\Pi)=(RK^2)^{-1}\partial_v L_K+K^{-1} Z_K+E_K, \tag{7.6}
$$
其中所有右项可再投影到稍宽的同角频带，且
$$
\Big(\sum_K\|L_K\|_2^2\Big)^{1/2}=o(R^{-1/2}),\qquad
\left\|\left(\sum_K |Z_K|^2\right)^{1/2}\right\|_{6/5}=o(R^{-1}),\qquad
\|E_K\|_1=K^{-2}o(R^{-2})
$$
一致成立。说明如下。$a=\gamma^{-1}$，按 (6.2) 展开
$$
a^{ij}\partial_i\partial_j(\chi\Pi)
= R^{-1}\partial_v(\chi A\theta)+\partial_i Z^i+E,\quad
\|Z\|_{6/5}=o(R^{-1}),\quad\|E\|_1=o(R^{-2}).
$$
角域外的固定系数延拓只需在冻结算子中使用。注意
* $R^{-1}\beta\theta$ 由 $\|\beta\|_3=O(R^{2/3})$ 和 $\|\theta\|_2=o(R^{-1/2})$；角二阶导数打在 $A$ 的部分可作一次散度，$\|\nabla_x A\|_2=o(R^{-1/2})$。
* $\Psi\partial_r(A\theta)$ 用 (3.1) 的微分式 $\partial_r(A\theta)=D+\operatorname{div}_x(W-2A\zeta^\sharp)-A|\zeta|^2$，它不依赖初始面积迹。移出角散度时 $\|\nabla_x\Psi\|_2=o(R^{-3/2})$ 与 $O(\sqrt{|\log R|})$ 的积足够。
* 其余两导数项形如 $R^{-1}|\partial g|^2$（物理未伸缩导数），均为 $o(R^{-2})$ 于 $L^1$。固定切断产生的低阶项有同样的界。

现在用 §6.2 的输出点冻结算子 $T_K$。冻结误差为 $K^{-2}o(R^{-2})$，$\partial_v$ 移至输出时多出的一项亦然，因为 $\|\partial_v a\|_2\|\theta\|_2/R=o(R^{-2})$。归一后的带通对 $\chi A\theta$ 和 $Z$ 分别是零阶平滑带通，固定矩阵参数时由 Littlewood–Paley 得两条平方函数界。对参数求有限阶导数仍一样，再对矩阵参数用 Sobolev 嵌入即可取输出点值。稍宽再投影同理由标准矢量值卷积估计，或在固定输出频带作随机符号和。

### 7.3　分频与高时间频率原函数

下面所有求和以光滑 dyadic 分解进行，$\rho$ 频率记为 $J\ge1$，首带 $J=1$ 含零频。置 $L=RK\ge c$。取大参数 $M$ 使 $Mc>10$，再取更大的 $N$。分三部分。

**(i) $J>ML$。** 用 (7.5) 对 $B_c$ 反演 $\partial_\rho$。$U,T$ 给 $L^2$ 界 $C_c/M$，由 Plancherel 及带重叠。$F$ 给 $L^1$ 小量，因 $\sum_{K,J>ML}J^{-1}<\infty$（此处指 $K\ge c/R$ 再对 $J>MRK$ 求和）。此部分可直接在路径上取绝对值。

**(ii) $J\le ML,\ |\tau|\lesssim \omega,\quad\omega=N\sqrt R\, K L/J$。** $\tau$ 为时间频率。低通取平滑乘子 $P^v_{\le\omega}$。用 $B_c=\partial_\rho(\chi\Pi)-2\chi_\rho\Pi-\chi D_0$ 与 (7.6)。$L_K$ 的系数不超过 $C\omega J/(R K^2)=C N\sqrt R$，故 $L^2$ 趋零。$E_K$ 项在 $L^1$ 由
$\sum_{K\ge c/R} C ML K^{-2}o(R^{-2})=o(1)$ 控制。$Z_K$ 的系数至多 $CJ/K\le C M R$，故在 $L^{6/5}$ 趋零。这一项的求和可把稍宽角频带分成有限个不交色组。各色先将 $Z_K$ 相加，其 $L^{6/5}$ 范数由平方函数反向估计控制。再施加分片乘子，每个角带为
$$
K^{-1}\sum_{J\le ML} \Delta^\rho_J P^v_{\le\omega}\partial_\rho
$$
（无 $\partial_\rho$ 的一项同理）。除以 $M R$ 后，符号在每个坐标 dyadic 矩形上有一致的 Marcinkiewicz 导数界，因为各频块支撑重叠有界，归一符号大小 $\lesssim J/(ML)$，每一频率偏导只付该方向带宽的倒数。由乘子定理得所称求和。$D_0$ 小量直接用 $L^2$。

**(iii) $J\le ML,\ |\tau|\gtrsim\omega$。** 即上一低通的余部。此部分写为 $\partial_v H_R+e_R$，其中
$$
\|e_R\|_1=o(1),\qquad
\|H_R/\sqrt R\|_2+
\|\partial_\rho H_R/\sqrt R\|_2+
\|\sqrt R\,\partial_x H_R\|_2
\le C_{c,M}/N+o(1). \tag{7.7}
$$
所有乘子的尺度可直接核算如下。以 $(1,\partial_\rho,R\partial_x)/\sqrt R$ 作用到时间原函数，单块乘子在 $B_c$ 上的系数至多
$$
C\frac{1+J+L}{\sqrt R\,\omega}
\le C_{c,M}\frac{J}{N L}.
$$
其卷积核 $L^1$ 也有同一界，按时间频率继续分解即可。对 $J=1$，直接用 $B_c=\partial_\rho(\chi\Pi)-2\chi_\rho\Pi-\chi D_0$ 和 Plancherel。对其余带用 (7.5) 反演 $\partial_\rho$，则 $U,T$ 部分的系数至多 $C_{c,M}/N$，$L^2$ 平方可和。
 
在 $J>\max(1,L^{3/4})$ 的带把 $F$ 的贡献留在原函数之外作为 $e_R$，代价为 $\sum J^{-1}\|F\|_1=o(1)$。在 $1<J\le L^{3/4}$ 的带不分出 $F$。记本带作用上述三项乘子到 $B_c$ 的结果为 $Z$。由 (7.5)，$Z=Z_2+Z_1$，其中 $Z_2$ 为已有平方和估计的 $U,T$ 部分，$\|Z_1\|_1\le C_{c,M}\|F\|_1/(NL)$。

另一方面由 $B_c$ 的 $\Pi$ 表示，$Z=Z_\infty+Z_D$，其中 $D_0$ 部分 $Z_D$ 有 $L^2$ 小平方和，$\|Z_\infty\|_\infty\le C_{c,M}J^2/(NL)$。故
$$
\|Z\|_2^2\le C(\|Z_D\|_2^2+\|Z_2\|_2^2+\|Z_\infty\|_\infty\|Z_1\|_1).
$$
只须分 $|Z|$ 是否大于 $2\max(|Z_D|,|Z_2|)$。最后一项对这些带可和，因为 $\sum_{L\ge1}\sum_{J\le L^{3/4}} J^2/L^2<\infty$ 是 dyadic 求和。至此得 (7.7)。

### 7.4　沿线积分及速度闭合

(i)(ii) 和 (7.4) 的误差沿路径绝对值可积，期望上限为 $C c+C_c/M$。在把 $B_0$ 换回 $b$ 时，用一个固定径向平均 $\bar A(v,x)=\int h(\rho) A(v,R\rho,x)d\rho$，$h$ 非负。以 $\bar A$ 代 $A$ 乘 $b$ 的 $L^1$ 误差为 $o(1)$，因为 $\|A-\bar A\|_2=o(\sqrt R)$，$\|b\|_2=o(R^{-1/2})$。迹 $A_0 k/\bar A$ 与 $k$ 一致相差 $o(1)$（取本质上确界）。

对 (iii) 沿 (7.2) 的曲线把 $\bar A^{-1}\partial_v H_R$ 分部。径向与角向项的绝对值积分期望至多 $C_{c,M}/N+o(1)$，由 (7.2)、(7.7) 直接 Cauchy–Schwarz。打在 $\bar A^{-1}$ 上的项为 $o(1)$，因为 $\|\partial_{v,x}\bar A\|_2=o(R^{-1/2})$ 且 $|dx/dv|\le C$。

端项也可控，不需曲线长度下界。令 $h_1=H_R/\bar A$ 沿线，$h_1'=g_1+g_2$，其中 $g_2$ 取 (iii) 的整块在 $B_c$ 上的投影除以 $\bar A$，$g_1$ 包含刚才的链式项及 $e_R/\bar A$ 的误差。由 Plancherel 与 (7.2)，$\mathbb E\|g_2\|_2^2=o(R^{-1})$，而 $\mathbb E\|h_1\|_2^2=O_{c,M,N}(R)$。利用
$$
\operatorname{osc}h_1\le C\{\|g_1\|_1+(\|h_1\|_2\|g_2\|_2)^{1/2}\}
$$
即得预期端项界。此不等式可在从最大绝对值到其减少 $\operatorname{osc}h_1/4$ 的区间用 Cauchy–Schwarz。先取 $R\to0$，再 $N\to\infty$，再 $M\to\infty$，最后 $c\to0$。由此证明 (7.3)。

在 §5.3 原来的启动段中，(5.4) 仅取 $B,\partial_X\Psi,\partial_X B,\partial_X G,B_\rho,G_\rho$ 六项，均仍由 $W^{1,2}$ 给出。$w$ 在暂定正上下界时，角动量估计仍给 $\sup|P|=o(R^{-1/2})$，$|B|\le o(R^{-1/2})$ 来自连续性。故 $X_v=B+P^\sharp$ 的 $L^2$ 有界及上确界界均成立。$\rho_v=\Psi-|P|^2/2-\ell^2/(2w^2)$ 给 (7.2) 所需两界。因 (5.2)，限制到启动段的曲线族满足占据密度界。于是 (7.3) 使
$\int_J b\,dv$ 在每个子区间都由 $\|k\|_\infty |J|+o(1)$ 控制（去掉消失质量）。再由 (5.5) 闭合。

### 7.5　试配轨迹的密度

(7.3) 的第二式还要用于 §5.5 的试配，那里原来只保证角密度。固定起端 $u$ 的共同偏差，选择试配的恒定速度 $c_{\rm test}$ 略小于模型给出的值。模型端点在 $z$ 上作同一平移，故该速度可依赖 $u$ 偏差和格内角标号，**不依赖初始 $z$**。仍用试配的角路径 $X(v)$，沿其解
$$
\rho_v=\Psi-\tfrac12G(X_v-B,X_v-B)-\frac{c_{\rm test}^2}{2m^2}.
$$
初始半径的变分导数 $J=\partial_{\rho_{\rm start}}\rho$ 满足
$$
(\log J)_v=b-\tfrac12 G_\rho(X_v-B,X_v-B)+G(X_v-B,B_\rho).
$$
先限于稍大正紧窗并假定 $C_*^{-1}\le J\le C_*$，首次出界即止。此时三维 $(x,\rho)$ 在每一 $v$ 的密度有界，因为角映射与初始半径无关、有统一 Jacobian 比，径向映射单调。故有 (7.2) 的密度界和 $\int (|B|^2+|B_\rho|^2+R^{-1}|G_\rho|^2)dv=o(1)$（去掉消失质量），且 $|B|=o(R^{-1/2})$。模型角速有界。上式给 $\|\rho_v\|_1\le C,\ \|\rho_v\|_2=o(R^{-1/2})$。由 (7.3) 及 Cauchy–Schwarz，$\log J$ 的变化绝对值至多 $C+\|k\|_\infty\Delta v$，闭合暂定界。

(7.3) 第二式又保证轨道在模型轨道附近，故径向大窗亦不触及。这里用 $m$ 的时间权及 $k(v,x)$ 到 $k_*(v)$ 的宏观平均，和 §5 相同。上述界对起端 $u$ 偏差一致。比模型略小的速度使终点 $z$ 略高于指定值，再以 $dv=0$ 径向未来零段接上。代价取速度趋于模型值的极限即可。由此恢复 (5.7)。对最优计划的保留路径，(7.3) 给仿射线上的 $\Psi$ 误差在部分区间积分中消失，并给 $w/m$ 近似恒定。§5 其余论证保持，定理 F″ 得证。

**时间补记。** 01:24:33 至 01:29:48、01:30:31 至 01:35:47 各跨一次短工具调用，分别保守扣 5 分钟，累计扣 25 分 26 秒。

## 8　有限实窗上的弱 Raychaudhuri 与非闭回归

对 §§5–7 各自覆盖的实窗取结论 (5.10)。这里给出不需要周期性的推论。以 $u$ 表示 §5.4 的仿射时间，$\gamma_*=G_*$，$A_*=\sqrt{\det\gamma_*}$，$a=\log A_*$。则在内窗
$$
a\in W^{1,\infty}_{\rm loc},\qquad \gamma_*\in W^{1,2}_{\rm loc},\qquad
-a''\ \ge\ \tfrac14\operatorname{tr}[(\gamma_*^{-1}\gamma_*')^2]\,du .\tag{8.1}
$$
界对几乎每条线局部一致（统一仿射归一、正定界和 $k$ 界）。前两式是沿线正则性，不是角正则性。

**证明。** 取 $[u-h,u+h]$ 的中点。记
$$
N_\pm=h^{-1}\int_{I_\pm}\gamma_*^{-1},\qquad
C=(N_-+N_+)^{-1/2}N_-(N_-+N_+)^{-1/2}=\tfrac12 I+D
$$
其中 $I_\pm$ 为左右半段。换基后 (5.10) 给出
$$
a(u)-\tfrac12(a(u-h)+a(u+h))\ge
\tfrac12\log\det J-\log\det(I-C+CJ)
$$
对恒等附近的任意对称正定 $J$ 成立。证明中只用 $M_1^{-1}D_1$ 对称正定及端点插值矩阵一致可逆，所以恒等附近可统一选取。由连续性，小 $h$ 时可取 $J=C^{-1}(I-C)$，右端成为 $-\tfrac12\log\det(I-4D^2)\ge 2\operatorname{tr}(D^2)$。

$a$ 凹，故内段 Lipschitz。将上式乘 $2/h^2$ 并对内段积分，左边由 $-a''$ 的局部总质量控制。于是 $(N_+-N_-)/h$ 有一致 $L^2$ 界，分布收敛于 $(\gamma_*^{-1})'$，得 $\gamma_*^{-1}\in W^{1,2}$。再由差商或几乎处处可微，
$$
h^{-1}D\to -\tfrac14\gamma_*^{1/2}(\gamma_*^{-1})'\gamma_*^{1/2}.
$$
将同一不等式与非负光滑测试函数配对，Fatou 给 (8.1)。证毕。

**回归推论。** 设边界上有光滑非零切场 $V$，在局部上述图中为 $\partial_v$，且所用图间 $k$ 给同一仿射时间的正仿射变换（例如由同一流的回归截面，图变换是 $v$ 平移、角变量按固定微分同胚变化、深度不变）。用 $V$ 和屏幕面积确定连续的正三维密度 $\mu$。设紧可测集 $K$ 向过去不变，其中几乎每条线的过去仿射时间无穷。后一个条件例如在弱迹 $k\le0$ 沿线成立，或 $\psi\le0$ 的保深度图中成立。则 $K$ 上几乎每条线的内蕴屏幕度量在向过去输运下恒定。在 $\operatorname{int}K$ 及 $K$ 内 $\mu|_K$ 的支撑上，此结论逐点成立。
 
证明时有限个局部图逐段拼接 (8.1)，同一流管前后屏幕基的变换沿线固定，故 $a$ 仅加常数。用有理时刻的流映射和 Fubini 可去掉不适用的零测线。因 $-\!a''\ge(a')^2/2$，$\sqrt{A_*}$ 凹，过去无穷且正，遂非增（未来向）。因此每个固定 $t>0$ 的过去流 $\Phi_{-t}$ 相对 $\mu$ 的 Jacobian 至少一。它把 $K$ 单射到自身，故 Jacobian 在 $K$ 上几乎处处等于一。取可数时刻再由连续性补齐全部时刻，(8.1) 即给屏幕度量恒定。最后用流和度量的连续性取支撑。此推论本身不把正测的 $K$ 提升为有内点。

## 9　不用 Gauss 坐标的版本

**定理 F3。** 假定在光滑坐标 $v,r,x^1,x^2$ 中 $r=0$ 是界面，$v$ 为时间坐标（$dv$ 的度量对偶类时），$\partial_v$ 在 $r=0$ 是未来零生成方向。角向度量正定，$r>0$ 为内部，$g(\partial_v,\partial_r)>0$ 于界面。度量内部光滑、满足类时 Ricci 非负，连续非退化且 $W^{1,2}$ 到界面。只对光滑定义函数 $r$ 的法向平方长度增加
$$
|g^{rr}|\le Cr,\qquad
\frac1R\int_{0<r<R}|\partial_r g^{rr}-h(v,x)|^2\,dv\,dx\,dr\to0,
\qquad h\in L^\infty. \tag{9.1}
$$
则周期积管上屏幕度量不随 $v$ 变。本定理不要求 $r$ 线测地，不需横截零面族，也不要求第二基本形式的迹有界。时间坐标是指局部的，周期管取覆叠。若 $g^{rr}$ 单独 $C^1$ 到界面，局部可先将 $v$ 换成 $v-\lambda r$ 使 $dv$ 类时，(9.1) 保持。一般只对满足 (9.1) 的所选坐标陈述。

**证明。** 作代数分解
$$
g=2a\,dv\,dr-2\psi\,dv^2+d\,dr^2+
\gamma_{ij}(dx^i-\beta^i dv-c^i dr)(dx^j-\beta^j dv-c^j dr).
$$
近界面 $a,d>0$ 且一致离零，$\beta(0)=\psi(0)=0$。各系数仍连续且 $W^{1,2}$。$2\psi=(a^2+2\psi d)g^{rr}$，故 (5.1) 成立，$k=a_0^2h/2$，其中 $a_0=a(0,v,x)$。按 §5.2 伸缩得
$$
g/R=2a\,dv\,d\rho-2\Psi\,dv^2+R d\,d\rho^2+
G_{ij}(dX^i-B^i dv-\sqrt R\,c^i d\rho)(dX^j-B^j dv-\sqrt R\,c^j d\rho).
$$

对因果曲线，
$$
2a\rho_v+R d\rho_v^2+|X_v-B-\sqrt R\,c\rho_v|_G^2\le2\Psi .
$$
故 $\rho_v\le C\rho$，且 $\int (|\rho_v|+R\rho_v^2+|X_v-B|^2)dv\le C$ 对相连两端的曲线成立。于是 (5.3) 及局部化仍成立，(5.2) 的体积因子改为 $A\sqrt{a^2+2\psi d}$。缩放的 $a,d,c,G$ 均有 (5.4) 中的 $G$ 导数界。

沿保留的最优线记 $w=dv/ds,\ P=G(X_v-B-\sqrt R\,c\rho_v,\cdot),\ y=\rho_v,\ j=a+Rd y-\sqrt R\,c\cdot P$，则
$$
Rdy^2+2ay+|P|_{G^{-1}}^2+\ell^2/w^2=2\Psi,\qquad
(wj)_v/w=\mathcal E_\rho,\qquad (wP_i)_v/w=\mathcal E_{X^i},
$$
其中
$$
\mathcal E_\alpha=y\,a_\alpha+\tfrac12 R y^2 d_\alpha-\Psi_\alpha
+\tfrac12 G_\alpha(P^\sharp,P^\sharp)-P\cdot(B_\alpha+\sqrt R\,y c_\alpha).
$$
$\ell\in[\sigma,C]$，积分 $\int(|P|^2+w^{-2}+|y|)dv\le C$。如 §5.3 可找到 $w$ 双侧受控且 $P,y$ 有界的起点，从而在该点 $y$ 是二次方程靠近有限根的分支。

暂取 $w$ 双侧受控且 $M=\sup|P|\le \varepsilon_0/\sqrt R$，$\varepsilon_0$ 先取固定充分小。判别式 $a^2+Rd(2\Psi-|P|^2-\ell^2/w^2)$ 保持正，故仍在原分支，$|y|\le C(1+|P|^2)$。$\mathcal E_\alpha$ 中 $a_\alpha,d_\alpha,G_\alpha,c_\alpha$ 的系数均至多 $C(1+|P|^2)$。于是同 §5.3 的角动量平方估计给
$$
M^2\le C\left[1+o(R^{-1})+Mo(R^{-1/2})+(1+M^2)o(1)\right].
$$
所以 $M=o(R^{-1/2})$，$j=a+o(1)$，$\int|\mathcal E_\rho+k(v,x)|dv=o(1)$。用 $(\log(wj))_v=\mathcal E_\rho/j$ 闭合 $w$，再将 $a_0,k$ 换到宏观盘中心 $x_*$。这一计算不需 $a$ 的时间导数。

令 $a_*(v)=a_0(v,x_*)$，将 §5.4 的变换改成
$$
m=\exp\left(-\int^v k_*/a_*\right),\qquad du=(a_*/m)dv,\qquad z=m\rho.
$$
于是 $du\,dz=a_* dv\,d\rho$，$du/ds$ 近似恒定。$R\int y^2dv=o(1)$，因为 $R\sup|y|=o(1)$，$\int |y|dv\le C$。所以代入固有长归一式时 $Rd y^2,\sqrt R\,c y$ 的影响分别在 $L^1,L^2$ 消失，(5.6) 不变。

对 §5.5 的试配，指定模型角路径，在原坐标解
$$
2ay+Rdy^2+|X_v-B-\sqrt R\,c y|_G^2-2\Psi
=-(a_*/m)^2 c_{\rm test}^2 .
$$
取靠近有限根的分支，判别式一致正，因为 $\sqrt R |X_v-B|=o(1)$ 一致，$a$ 一致正。$\int\sup_\rho |B|^2dv=o(1)$ 在保留的试配角线上成立，故 $|y|\le C(1+|B|^2)$ 给 $\int|y|$ 有界且 $R\int y^2=o(1)$。如 §5.5，取 $c_{\rm test}$ 在模型值两边，再由连续依赖和介值定理命中**精确终点**（$dv=0$ 在本图中不能接出零段）。所需误差在所有这些试探速度上统一。若 $a_*$ 只连续，仍可用普通微分方程连续依赖，$k_*$ 只进入模型的积分。于是模型窗试配下界、最优性比较均保持。所用体积在 $u,z,x$ 中的因子趋于 $A_*$，故 (5.10) 及 §8 的推论保持，证毕。

补记，01:39:41 至 01:44:53 短调用再跳五分钟，累计保守扣 30 分 26 秒。

## 10　一般图的角流只需双 Lipschitz

进一步说明 §9 的坐标要求如何放松。此处只用 (9.1)，不用 §§6–7。取光滑环境坐标 $(v,y,x)$，$v$ 是时间坐标，图为 $y=f(v,x)$，$f\in C^1\cap W^{2,2}_{\rm loc}$，$r=f(v,x)-y$。仍设图为零，$r>0$ 是光滑侧，方向取使下式中 $a_0>0$ 的一侧，$g$ 到界面有原正则性。写成 §9 的代数分解，但不假定 $\beta_0=\beta(0)=0$。零生成方向即 $\partial_v+\beta_0^i\partial_{x^i}$。假定存在生成元的流管
$$
x=\Phi_v(\xi),\qquad \partial_v\Phi_v=\beta_0(v,\Phi_v),\qquad
(v,\xi)\longmapsto(v,\Phi_v(\xi))\ \text{局部双 Lipschitz}.
$$
只需一个这样的选择。各结论在较小流管上应用；为论周期情形，可在覆盖空间任意有限窗使用，若需多个图则要求各图共用 $v,r$ 和流标签（下述证明先陈述单个积管）。

**定理 F4。** 在 (9.1) 与上面的假设下，对几乎每个 $\xi$，拉回的屏幕度量
$$
\overline G(v,\xi)=(D_\xi\Phi_v)^\top\gamma(0,v,\Phi_v(\xi))D_\xi\Phi_v
$$
在仿射时间 $du=(a_*/m)dv$ 有局部 $W^{1,2}$ 代表元并满足 (8.1)。这里 $a_*, k_*$ 为 $a_0,k$ 在相应物理角路径上的值，$m=\exp(-\int k_*/a_*)$。如果 $v$ 周期且标签也按同一周期返回，则各角截面间的流映射是连续屏幕度量的局部长度等距。

**坐标和输运。** 变换到 $r$ 后各度量分量仍为 $C^0\cap W^{1,2}$。类时输运事实应用于光滑侧原时空本身。可取如下局部整体双曲区，无需把非光滑坐标当光滑图。取 $v$ 有界开窗与 $e^{-C_1v}\rho$ 的正开区间，角域用流标签 $\xi$ 的盘。对任一因果曲线，§9 的不等式给出 $|x_v|\le C$，而对有规定两端的曲线有
$$
\int(|\rho_v|+R\rho_v^2+|x_v-\beta|^2/R)dv\le C .
$$
由于 $\beta-\beta_0$ 一致趋零，$|\xi_v|\le C|x_v-\beta_0|$ 给出总标签偏移 $o(1)$。最后的点态不等式直接比较此曲线与经过当前点的流线，利用逆映射 Lipschitz 即得。若窗很长，只需将其划成有限个短窗，单窗角盘半径按大于角速度上界的速度递减，使因果菱形远离角侧壁。或在一个有界长窗上用以下统一办法：取略缩小的标签盘，要求到其侧壁的余量严格超过
$$
C_2\big(\sqrt R +\sup|\beta-\beta_0|\big)(v-v_-)
+C_2\sqrt R\,\big(b_+-e^{-C_1v}\rho\big)
$$
其中 $v_-,b_+$ 分别为窗初时与径向上限。由 §9 的因果不等式，$|\xi_v|\le C(\sup|\beta-\beta_0|+\sqrt R[1-\partial_v^{\rm path}(e^{-C_1v}\rho)])$，此处 $\partial_v^{\rm path}$ 表示沿曲线导数。取 $C_2$ 足够大，该余量减右边沿未来不增，所以因果菱形紧含于开域。这样得到的开集是原时空的光滑整体双曲子时空。

在 $\xi$ 盘中放置 §5.4 的小格，用 $\xi=\xi_j+\sqrt R Y$。**取动量时仍使用物理角变量 $X=x/\sqrt R$**，不对流的角导数再求导。§9 的速度估计中 $B=\beta/\sqrt R$ 不再小；改用 $\widetilde B=(\beta-\beta_0)/\sqrt R$，它与原 §5 的 $B$ 有相同的层平均小性及一致 $o(R^{-1/2})$ 界。动量 $P$ 本身仍取 $G(X_v-B-\sqrt R\,c\rho_v,\cdot)$。速度估计中只需 $P$ 的能量与 $B$ 的径向、角向导数，后者来自原 $\beta$ 的 $W^{1,2}$ 界，不对 $\beta_0$ 微分。若初始图不光滑，动量式仍沿几乎每条输运线成立。具体地，变换后的协动量是在原光滑协动量上乘坐标变换的一阶导数。对固定 $R$，紧块内所用最大类时段的仿射坐标速度有界（紧集上辅助速度的对数对弧长导数有界，弧长由时间窗控制）。将 $f$ 光滑逼近于 $C^1$ 和 $W^{2,2}$，由 (5.2) 和 Fubini，变换的一阶导数沿几乎每条线可取子列在一维 $W^{1,2}$ 收敛。因此坐标动量变换的乘积法则及欧拉方程沿这些线成立。此步不要求该仿射速度初界随 $R$ 一致。

由此得 $w$ 的正上下界及 $\sup |P|=o(R^{-1/2})$。对保留的曲线，
$$
Y_v=(D_\xi\Phi_v)^{-1}(X_v-\beta_0/\sqrt R),\qquad
\int |Y_v|^2dv\le C.
$$
链式法则由双 Lipschitz、Rademacher 和占据密度界成立。仍不能跨格。对试配路径，$X_v-\beta_0/\sqrt R=D_\xi\Phi_v Y_v$ 有界（在联合几乎处处的试配线上成立），用 $\widetilde B$ 代替原 §9 试配估计中的小移位即可。

**端点和角能量。** 取 $\xi_*$ 是拉回的 $k_*$、$\overline G$、$|\det D_\xi\Phi_v|$ 对 $L^1_v$ 的同时 Lebesgue 点。沿保留的线，$a_0,k$ 仍可换为标签中心的值。有效屏幕矩阵沿每条线为 $G_{\rm path}(u)=\overline G(v,\xi(v))$。它及其逆都与中心值在 $L^1_u$ 中相差 $o_{R,U}(1)$（去掉消失质量），但不能径直把它和 $|Y_u|^2$ 相乘后取极限。故在 (5.6) 中保留
$$
E=\int G_{\rm path}(Y_u,Y_u)\,du .
$$
对每条线，把这个已给定的时间矩阵视为系数，仅利用二次型配方。能量下界只涉及 $\int G_{\rm path}^{-1}du$，它已收敛。相对于配方的最小轨迹，能量差仍精确为速度偏差平方积分，最小轨迹本身由逆矩阵的原函数一致收敛。试配中 $Y_u$ 一致有界，故角能量可以直接换到中心。试配的径向方程现在允许时间上的可测系数，正紧窗内对半径局部 Lipschitz，连续依赖仍成立。

取 $u_0,u_1,u_s$ 均为中心体积因子及矩阵的 Lebesgue 时刻。端点时窗先按共同的 $u$ 平移偏差删掉相对长度 $o_\delta(1)$ 的集合，使两端的中心面积因子与目标值差 $o_\delta(1)$。这不改变试配的时差及角分布。其次删掉两端任一拉回体积因子与中心值差过大的**成对**标号。固定 $\delta$ 时再删的质量为 $o_{R,U}(1)$，先取宏观 Lebesgue 极限即可。两端保留标号仍按标签坐标的均匀测度归一化。由此 (5.7) 的误差在前两极限中消失，比较中的同分布配方保持（角均匀性的误差也只在前两极限中）。(5.2) 给所需密度上界。中间窗体积估计只用积分，按相同的 Lebesgue 极限，先用全宏观盘积分误差，再用中心时间的 Lebesgue 点性质。故 (5.10) 对几乎处处三元组成立。

$\log A_*$ 因此有凹代表元。可先对几乎处处 $h$ 的中点式与光滑测试函数配对，沿好 $h\to0$ 即得分布凹性。§8 的矩阵差商估计同样有效：即使 $C$ 不一致靠近 $I/2$，取 $J=I-\epsilon(C-I/2)$，$\epsilon>0$ 固定充分小，右端由 Taylor 仍不小于 $c\operatorname{tr}(C-I/2)^2$，得到 $W^{1,2}$ 代表元。此时可恢复连续版本的 (5.10) 及 (8.1)。

周期时应用 §5.6，得 $\overline G$ 不随 $v$ 变（联合几乎处处）。因此几乎所有截面对之间的双 Lipschitz 转移，其导数几乎处处等距。这给出连续屏幕度量的局部长度等距：在小盘内冻结两边连续度量，由几乎处处导数上界及线段平移可得局部 $1+o(1)$ Lipschitz 界，对逆映射相同，细分曲线取极限。再用转移映射及物理截面度量的连续性由稠密时刻达到全部时刻。证毕。

这里的 $C^1\cap W^{2,2}$ 图、双 Lipschitz 流和 (9.1) 都是附加条件。该证明没有声称它们在任意 $C^0\cap W^{1,2}$ 延拓中成立。

## 11　法向平方的单侧条件和子列

**定理 F5。** 在 §§9–10 中 (9.1) 可同时放宽为
$$
(g^{rr})_+\le r H(v),\quad H\in L^1_{\rm loc},\qquad
\lim_{j\to\infty}\frac1{R_j}\int_{0<r<R_j}|\partial_r g^{rr}-h(v,x)|\,dv\,dx\,dr=0,\quad h\in L^1_{\rm loc},
\tag{11.1}
$$
只需有这样一列 $R_j\downarrow0$。在 $r=\mathrm{const}$ 类空时第一条自动成立。结论沿每条合乎 §10 的几乎处处轨迹局部成立；若只知 $h$ 局部可积，则 §8 的常数可依赖轨迹，不宣称一致。此处 $H$ 取非负。在多个窗拼接时，要求同一个 $h$，但子列可因所论有界窗而异。

**证明。** 先缩小宏观流管并固定 $v$ 窗。由 $2\psi=(a^2+2\psi d)g^{rr}$，$\psi_+\le CrH(v)$。同一子列上 $\psi_r$ 仍有层平均 $L^1$ 迹 $k=a_0^2h/2$。乘积导数中 $g^{rr}\partial_r(a^2+2\psi d)$ 的贡献由 Hardy 和 $W^{1,2}$ 给 $o(1)$，无须 $|g^{rr}|/r$ 一致有界。任一所需正紧 $\rho$ 窗的上界若为 $C_0$，只须在整个输运证明中取 $R=R_j/C_0$。

(5.3) 用 $\rho_v\le C H(v)\rho$，改取 $e^{-\int^v(C H+1)}\rho$ 为严格递减量。控制角侧壁时将线性的 $v-v_-$ 换成 $\int_{v_-}^v(1+H)$ 即可。对任一相连的因果线，
$$
\int(|y|+R y^2+|P|^2+|\Psi|)dv\le C,\qquad y=\rho_v .
$$
这里 $\int\Psi_+$ 由上界，$\Psi_-\le C|y|$ 由因果不等式。再由 $\sup|\Psi|=o(R^{-1})$ 有 $\|\Psi\|_{L^2(dv)}=o(R^{-1/2})$。这些粗界不依赖小格角标号。

在 §9 速度启动段取 $M\le\varepsilon_0 R^{-1/2}$，则判别式仍离零，且
$$
|y|\le C(1+|P|^2+|\Psi|),\qquad
\|y\|_{L^2(dv)}\le C(1+M)+o(R^{-1/2}),\qquad R|y|=O(1).
$$
因此角动量积分中，四类系数的 $L^2(dv)$ 上界改为 $C(1+M)+o(R^{-1/2})$，乘 $P$ 时至多再损失 $M$。导数界为 $o(1)$，仍得 $M^2=o(R^{-1})$，随之 $R\sup |y|=o(1)$。径向动量方程只需 $\int |\Psi_\rho-k(v,x)|dv=o(1)$，由 (11.1) 和启动段上的密度界做到。

在 $w$ 暂定界内就把 $k$ 换成中心 $k_*$。具体而言，$C_*$ 由中心线上 $\|k_*\|_{L^1_v}$、试验时空窗与固有长上下界先选定。对任意固定格形参数，先按此 $C_*$ 取宏观盘充分小，再取缩放足够深，使启动段上的误差去掉消失质量后一致小。占据密度至多损失 $C_*$ 的固定倍数，这是先后次序的原因。由此闭合 $w$，其余推理不变。试配时
$$
\sup_{\rho\le C_0}|\Psi-\rho k(v,x)|
\le R^{-1}\int_0^{C_0R}|\psi_r-k|dr
$$
在 $v,x$ 上 $L^1$ 趋零，故沿保留试配线一致控制积分。试配的 $R\sup|y|=o(1)$ 同样由连续性及有限根分支，$\int |y|$ 有界由上式。$m$ 现在绝对连续、连续正且有正下界，所需坐标变换和原函数估计仍成立。证毕。

## 12　允许角流的 Lipschitz 常数在时间上无界

**定理 F6（周期结论）。** 在定理 F5 的周期图中，假设 $\Phi_v$ 是连续的生成元流管，标签和 $v$ 同周期回归，且有以下性质：
* 在较小盘上，几乎每个 $v$ 的 $\Phi_v$ 和逆映射 Lipschitz 常数均不超过 $L(v)$，$1\le L\in L^2_{\rm loc}(dv)$。
* $|\det D_\xi\Phi_v|$ 几乎处处一致有正上下界。

则所有截面间的流映射仍为局部长度等距。因此原来按时刻仅有平方可积的 Lipschitz 界可提升为一致界。第二条可改为弱面积守恒
$\partial_v A_0+\partial_i(A_0\beta_0^i)=0$。这里 $A_0(v,x)=\sqrt{\det\gamma(0,v,x)}$ 是物理角坐标中的密度。

**角坐标计算。** 由于 $\partial_v\Phi_v=\beta_0\circ\Phi_v$ 连续，若 $\xi(v)$ 是 Lipschitz 曲线，
$$
|\Phi_{v+h}(\xi(v+h))-\Phi_v(\xi(v))|
\le C |h|+L(v)|\xi(v+h)-\xi(v)|.
$$
对物理角 Lipschitz 曲线的逆像也有同型界，先在时刻 $v$ 比较 $x(v)$ 和 $\Phi_v(\xi(v+h))$。差商给出局部绝对连续性，沿几乎处处可微的截面作链式法则时，把时间增量在 $\xi(v+h)$ 上取，用右端连续性。因此具有占据密度的路径族可以作 §10 的链式法则。对恒定 $x$ 先用逆像差商还得到 $\Phi_v^{-1}$ 关于 $(v,x)$ 局部 $W^{1,2}$ 且 $\partial_v\Phi_v^{-1}+D_x\Phi_v^{-1}\beta_0=0$。

若给定弱面积守恒，可用 $\varphi(v,\Phi_v^{-1}(x))$ 作测试，因为它是 $W^{1,1}$，而散度场有界。由此拉回测度 $\Phi_v^*(A_0\,dx)$ 不随时间变化。在任一正常双 Lipschitz 截面其密度有正上下界，故第二条成立。

**辅助区。** 对所有标定在正紧径向窗内的相连因果曲线，物理 $x$ 的速度一致有界，且
$\int |x_v-\beta_0|^2dv=o(1)$，故总标签漂移至多 $\|L\|_2\,o(1)$。即使 $L$ 不一致有界，仍有局部整体双曲区。可在展开管内选择稍大的开集 $O_-=O_+$，二者均取两端试验窗的开邻域并，角域略大，径向取值仍在固定正紧窗，令
$$
\mathcal D=I^+(O_-)\cap I^-(O_+).
$$
这里时间余量可依赖 $R$ 且任意小，每个端点由开性自动在 $\mathcal D$ 内。

任何 $O_-\to O_+$ 因果曲线都由径向界和总标签漂移紧含于展开管。故 $\mathcal D$ 内任一因果菱形的极限点仍在展开管，且由时间传递仍在 $\mathcal D$，从而菱形紧。局部时间函数保证强因果。若辅助区不连通，可在各连通分支分别用 (5.2)，因为正收益部分只能在同一分支内输运，试验紧集也只交有限个分支。这一局部化办法同样可用于 §§9–11。

**试配。** 保留轨迹的 $\int |X_v-\beta_0/\sqrt R|^2dv\le C$，故 $\operatorname{diam}Y\le C\|L\|_2$，仍可排除跨格。沿保留线的有效屏幕矩阵和逆矩阵的算子范数由 $C L(v)^2$ 控制。在中心标签及邻近宏观盘，其在时间的 $L^1$ 意义下均可比较。端窗与中窗用 §10 的体积处理。只需改试配的角插值，使其物理速度始终允许用 §9 的有限根。记 $D(u)=\overline G(u,\xi_*)^{-1}$，$I$ 为给定起终时刻的实际 $u$ 区间，以
$$
\mathbf1_{\{L(v(u))\le K\}}D(u)
\left(\int_I\mathbf1_{\{L(v(u'))\le K\}}D(u')du'\right)^{-1}
$$
作用于角位移得到试配角速度，先固定大 $K$。对应标签角路径是 Lipschitz 的，物理 $X_v-\beta_0/\sqrt R$ 有界，且插值矩阵在小 $\lambda$ 下仍一致可逆。由占据密度和中心 Lebesgue 性质，试配线上的角能量可取中心值。

在 $R$ 极限和宏观盘极限后令 $K\to\infty$。正定与可积性保证上式中的积分矩阵趋于 $\int_I D$，故试配达到所需模型能量。因为中心矩阵现在只知可积，把 (5.7)–(5.8) 中因变动时间端点而产生的 $O(\delta^3)$ 换为 $o(\delta^2)$ 即可。对保留测地线，§10 的沿线配方仍然成立，能量差处理位置误差时使用
$$
\int |Y_u-\widetilde Y_u|du
\le \left(\int\|G_{\rm path}^{-1}\|du\right)^{1/2}
(E-E_{\min})^{1/2},
$$
其中 $\widetilde Y$ 是配方得到的最小轨迹。于是仍有 (5.10)。取 $\lambda=0$ 及周期性得中心面积因子恒定。对几乎每组三元组在 $\lambda=0$ 两侧取导便得 $M_s=sM_1$，不必预先假定中心矩阵一致正定，只须其与逆几乎处处正定且可积。于是 $\overline G$ 不随时间变。由正常时刻之间的等距性和连续性，对全部时刻得局部长度等距，证毕。

## 13　改用运动着的格心，无预设光滑或双 Lipschitz 生成流

以下是普通图卡方向的进一步结果。保留 §10 的图正则性和 (11.1)，但完全去掉给定流管的假设。设 $\beta_0$ 的**角向**一阶弱导数属于 $L^2(dv\,dx)$，而
$$
\partial_v A_0+\operatorname{div}_x(A_0\beta_0)=0
\tag{13.1}
$$
分布成立。后式是弱面积守恒，可能由旧组 J.md 的 T3 或本组 L 的面积不等式另行获得。这里既不要求角区为闭，也不要求轨道回归。这两条均写为假设，不能从原题正则性直接读取。

**定理 F7。** 在上述条件下，记 $\gamma_0=\gamma(0,v,x)$，有分布等式
$$
\partial_v(A_0\gamma_0)+\partial_i(A_0\beta_0^i\gamma_0)
=-A_0\big[(D_x\beta_0)^\top\gamma_0+\gamma_0 D_x\beta_0\big]. \tag{13.2}
$$
即弱面积守恒提升为整个屏幕度量的输运恒等式。更具体地，局部保持 $A_0 dx$ 的生成元轨迹族上，几乎每条轨迹 $c$，以
$$
C_c(v)=D_x\beta_0(v,c(v)),\qquad
F_c'=C_c F_c,\quad F_c(v_{\rm ref})=I
$$
定义的线性输运满足 $F_c^\top\gamma_0(v,c(v))F_c$ 恒定。这一步不把几乎处处的线性输运自动当成处处光滑流。

### 13.1　可用的中心轨迹

只需在较小角盘和短时间内证明。存在有限测度的轨迹族 $c'=\beta_0(v,c)$，各时刻边缘在大盘由 $A_0 dx$ 控制且在小盘等于它。确实，在略大时空窗将 $(A_0,A_0\beta_0)$ 平滑，取二者比为速度，输运参考时刻中间盘上的平滑质量。由 (13.1) 和统一速度界，只要时间短就有上述边缘性质的平滑版。轨迹测度的弱极限给出所需结论，因为速度一致收敛。若从已给的局部保持面积的轨迹族出发，以下同样成立。

沿几乎每条轨迹，$C_c\in L^2_v$，且
$$
A_0(v,c(v))\det F_c(v)=\mathrm{const}. \tag{13.3}
$$
为证第二式，仅对 $A_0$ 取角向卷积 $A_\ell$。沿路径的导数是
$$
\int\nabla\eta_\ell(x-z)\cdot[\beta_0(v,x)-\beta_0(v,z)]A_0(v,z)\,dz,\quad x=c(v).
$$
在 $dv\,dx$ 的 $L^1$ 中它趋向 $-A_0\operatorname{div}\beta_0$。将 $A_0(v,z)$ 换成 $A_0(v,x)$ 的误差由一致连续性和 $\|D_x\beta_0\|_1$ 控制，主项直接分部。边缘密度上界把误差传给轨迹族。沿子列在轨迹上积分取极限，得 (13.3)。

在去掉任意小质量后，各剩余轨迹之间有统一双侧距离比界
$$
C^{-1}|c_1(v_{\rm ref})-c_2(v_{\rm ref})|\le
|c_1(v)-c_2(v)|\le C|c_1(v_{\rm ref})-c_2(v_{\rm ref})|.
\tag{13.4}
$$
这是因为 $\int M_x|D_x\beta_0|(v,c(v))\,dv$ 的轨迹平均有界，$M_x$ 为角向 Hardy–Littlewood 极大函数。对两个当前点，速度差由距离乘两点上述极大函数之和的固定倍数控制，在嵌套球上用 Poincaré 并求和即可；取连续代表元。限制到沿线积分有界的集合，双向 Grönwall 给 (13.4)。

固定任意大 $D$，对中心 $c$ 的微观管，定义
$$
b_R(v,c,Z)=\frac{\beta_0(v,c(v)+\sqrt R Z)-\beta_0(v,c(v))}{\sqrt R}.
$$
则
$$
\int\!\!\int_{|Z|\le D}|b_R-C_c Z|^2dZ\,dv\to0,\qquad
\int\!\!\int_{|Z|\le D}|k(v,c(v)+\sqrt R Z)-k(v,c(v))|dZ\,dv\to0
\tag{13.5}
$$
在轨迹平均下成立，前者由 $L^2$ 差商与平移连续性，后者由 $L^1$ 平移连续性，均使用边缘密度上界。可在 (11.1) 的子列中再取子列，使 (13.5) 对整数 $D$ 沿几乎每条线成立。径向需要更大常数倍时可预先取 $R_j/j$ 并同时使 $j$ 乘以 (11.1) 的平均误差仍趋零（抽稀原列再编号）。

以上述轨迹测度的递增紧子集穷尽到满测度，使 (13.4)、(13.5) 在各子集上一致成立，且轨迹到 $C_c,k(\cdot,c(\cdot))$ 的映射在 $L^2_v,L^1_v$ 中连续。只用 Egorov 和 Lusin。取每个子集限制测度支撑中的任意 $c_*$，今后取该子集里靠近 $c_*$ 的轨迹，最后缩邻域。于是沿这些轨迹的 $C_c,k$ 一致接近中心的 $C_*,k_*$，在各自的时间范数下理解。这会替代 §5 的宏观盘。参考时刻的可用中心集合有正面积，因为所取轨迹族有正质量，边缘密度有界。按上述方式选的 $c_*$ 占轨迹满测度。

### 13.2　格心和试配

固定 $c_*$，用 $a_*=a_0(v,c_*(v)),\ k_*=k(v,c_*(v))$ 作 §9 的纵向变换。模型屏幕取
$$
G_*(u)=F_*^\top\gamma_0(v,c_*(v))F_*,\qquad F_*=F_{c_*}.
$$
$F_*$ 连续可逆且 $W^{1,2}_v$，先用光滑可逆 $F^{(m)}\to F_*$ 于 $W^{1,2}$。用 (13.4) 在参考片的可用集合中选极大分离点族，间距 $C L\sqrt R$，使所有时刻格心 $c_j(v)$ 两两相距至少 $L\sqrt R$。大参数 $L$ 后定。格数 $N$ 有 $0<c_{U,L}\le NR\le C_L$，下界由极大性给出的覆盖，上界由分离性，$U$ 表示当前固定的轨迹邻域。

端窗用 §5.4 的 $u,z$ 与 $y$，按 $(u,z,y)$ 均匀概率，相同格质量。物理端点改为
$$
x=c_j(v)+\sqrt R F^{(m)}(v)\delta D_i y.
$$
试配整个角轨迹也用 $x=c_j(v)+\sqrt R F^{(m)}(v)Y_{\rm mod}(v)$，其中 $Y_{\rm mod}$ 是 §5.5 的最小能量插值（其两端为 $\delta D_i y$）。该族在任意固定纵向偏差下的物理角密度有一致上界，可依赖 $U,L,\delta$。任意轨迹上写 $Z=(x-c_j(v))/\sqrt R$，则
$$
X_v-B=Z_v-b_R(v,c_j,Z)-\widetilde B .
$$
在试配线上 (13.5) 使第二项可于 $L^2_v$ 中换成 $C_*Z$，先放缩放极限再缩轨迹邻域。确实，空间密度界乘各微观管误差之和，由 $dx=R\,dZ$ 和 $NR\le C_L$ 仍趋零；而 $C_{c_j}-C_*$ 的时间范数本身逐中心一致小。$k$ 项同理。对最后一项仍用 §9 的 $\sup_\rho|\widetilde B|$ 估计。固定 $m$ 时 $\sqrt R|X_v-B|=o(1)$ 一致，来自连续性及 $Z_v$ 有界。所以可按 §11 试配速度、命中终点。角能量在 $m\to\infty$ 后趋于模型能量，因为 $Z_v-C_* Z\to F_* (Y_{\rm mod})_v$ 于 $L^2_v$。顺序为 $R\to0,U\downarrow\{c_*\},m\to\infty,\delta\to0$。

### 13.3　先反向控制速度上界

§9 的动量估计需要先知道最优线属于哪个移动格，若先将 $k$ 换成某一格心上的值就会循环。以下只用单侧 $(g^{rr})_+\le r H(v)$ 启动，先从一条线内部的正常点反向走到起端，不预设格心。

在物理坐标中沿相连的类时线有
$$
\int(|y|+|P|^2+R y^2)dv\le C,\qquad |y|\le C/R,\quad |P|\le C/\sqrt R,
$$
后两个界由原物理图中 $v$ 时间坐标给出的因果速度界。取 §9 的正常起点 $s_*$，那里 $c\le w\le C,\ |y|+|P|\le C,\ j\ge c$。可在每条线上可测地选取，例如放宽常数后取第一个满足的有理标号。只做上界启动，向过去续至 $w=C_*$ 或到起端，$C_*$ 固定足够大。所有 (5.4) 中的角导数及 $a,d,G,c$ 等的径向导数界在该段的 $L^2(dv)$ 仍成立，所需仅为 $w$ 上界及 (5.2)。再有
$$
\|b\|_{L^2(dv)}=o(R^{-1/2}),\qquad
\int |b-k(v,x(v))|dv=o(1).
$$
全都只删去消失质量。记 $J=wj$。

于是
$$
\int|J_v+w b|dv=o(1),\qquad \|(wP)_v\|_{L^2(dv)}=o(R^{-1}).
\tag{13.6}
$$
第一项由 §9 的 $\mathcal E_\rho$：$y,Ry^2,|P|^2,\sqrt R |P|\,|y|$ 的 $L^2$ 均为 $O(R^{-1/2})$，与对应系数 $o(\sqrt R)$ 配对。另有 $\|P\|_2\le C,\ \|B_\rho\|_2=o(1)$。第二项用同一批因子的 $L^\infty$ 都为 $O(R^{-1})$，对应角导数的 $L^2$ 均为 $o(1)$，另用 (5.4) 对 $\partial_X B,\partial_X\Psi$ 的界。由于 $\|wP\|_2\le C$，从正常起点积分 $|wP|^2$ 得 $\sqrt R\,\sup |wP|=o(1)$。

在 $J<0$ 的集合，由 $j=a+Rdy-\sqrt R c\cdot P$ 可知 $R|y|+\sqrt R|P|\ge c$。该集合的 $dv$ 长度至多 $CR$。因此 $\int_{\{J<0\}} w|b|dv=o(1)$，结合 (13.6) 得 $J_-=o(1)$ 一致。由归一式平方配方
$$
(J+\sqrt R\,c\cdot wP)^2=w^2(a^2+2R d\Psi)-R d(|wP|^2+\ell^2),
$$
故 $w\le C J_++o(1)$。又 $k_+\le C H(v)$，故从正常点反向积分 (13.6) 得
$$
J(v)\le C+o(1)+C\int_v^{v_*} H\,J_+\,dv'.
$$
Grönwall 给与 $C_*$ 无关的主上界，取 $C_*$ 足够大就可一直回到起端。

### 13.4　移动格的定位及正向控制

从起端所属格 $j$ 起算。首先在已控的起端至正常点这段，随后在由正常点向未来续至 $w=C_*$ 或终端的合并段，证明
$$
|Z|\le D,\qquad Z=(x-c_j(v))/\sqrt R
$$
对去掉消失质量的最优线成立。第二段也可预先取停止，只用上界，不预设 $w$ 有正下界。粗径向因果窗由 §11 给出，整体大角盘的选择只用物理速度界（在短窗内取比此速度更快收缩的锥管）。不必先有角流的点态正则性。

确实，先到达 $|Z|=D$ 即停止，$D$ 固定大。写
$$
Z_v=P^\sharp+\sqrt R c\,y+\widetilde B+b_R(v,c_j,Z),
\qquad \widetilde B=(\beta-\beta_0)/\sqrt R
$$
（式中 $c$ 为 §9 的度量系数）。前两项的 $L^2_v$ 有固定界，第三项 $L^2_v$ 趋零，由 (5.2) 和 $W^{1,2}$。最后一项由 (13.5) 换成 $C_{c_j} Z$，$L^2_v$ 误差仍趋零。为避免中心标号对占据估计的影响，可将各中心在 $D$ 管中的误差平方逐个延零后相加，所得单个时空函数控制每条线各自的误差平方。其积分由 $NR$ 有界及 (13.5) 的一致性趋零。此处只需 $R$ 极限，$U$ 等均先固定。(5.2) 的固定常数可以很大，但不进入主项。Grönwall 给出的 $Z$ 上界只依赖初始窗大小、粗因果界与各 $\|C_{c_j}\|_1$ 的统一界，以及已趋小的加性误差。故先选 $D$ 大于这一主界加二，再选 $L>2D$ 并保证端窗在各自的 $D$ 管内，即可排除退出，也排除了保留的完整线上跨格。

同一求和方法和 (13.5) 的第二式给出停止段上的
$$
\int |b-k_*|dv=o_{R,U}(1).
$$
由平方配方和 $J_-=o(1)$，有 $w=J/a+o(1)$ 一致。因此
$$
J_v=-(k_*/a_*)J+o_{L^1}(1)
$$
在相同极限下成立，使用 $\int |k_*|<\infty$ 和 $a\to a_*$ 一致。这次从正常点向两侧积分，$J$ 的主上界与正下界只依赖中心、正常点的固定界及窗，故先取 $C_*$ 足够大就完成了正向控制。更精确地，$J/m$ 近似常数，$m=\exp(-\int k_*/a_*\,dv)$。从而 $du/ds=a_*w/m$ 也近似常数。这里 $m$ 作函数时与 $F^{(m)}$ 的逼近序号无关。

由 $w$ 的正下界知 $\sqrt R\sup|P|=o(1)$ 及 $j=a+o(1)$。因 $d$ 正且有正下界，$R\sup|y|=o(1)$，于是 $\sqrt R y=o_{L^2}(1)$。写 $Y=F_*^{-1}Z$，则上面的角速度式给
$$
P^\sharp=F_* Y_v+o_{L^2}(1),\qquad
\int |\Psi-\rho k_*|\,dv=o(1).
$$
第二式由 §11 的径向上确界估计和管中 $k$ 的估计。两式中的极限先 $R$ 后 $U$。这也给出了中间部分区间所需的积分误差控制。

### 13.5　结论

现在 (5.6) 的 $X$ 改成 $Y$，$E=\int G_*(Y_u,Y_u)du$。其两端坐标为 $F_*^{-1}F^{(m)}\delta D_i y_i$，再放 $m\to\infty$ 即与 §5 的端点相同。(5.7) 已由 §13.2 得到，故 (5.8) 和 (5.9) 在 $Y$ 坐标下成立。具体地，$E$ 的最小值用真实两端和真实 $u$ 区间计算，圆盘坐标二次型的误差为 $O(\delta^3)+o_m(1)$。定位中间截面时再加 $o_m(1)$ 即可。

体积方面，在 $x=c_j(v)+\sqrt R F_*(v)Y$ 时，
$$
A\sqrt{a^2+2\psi d}\,dv\,d\rho\,dx
=(1+o(1))R\sqrt{\det G_*(u)}\,du\,dz\,dY.
$$
这是逐片换元，无须对轨迹微分。端点改用 $F^{(m)}$ 的相对误差也趋零。故由 (5.2) 仍得 (5.10)。(13.3) 已说明面积因子恒定，取 $\lambda=0$ 两侧一阶导数，得 $M_s=sM_1$。任意两时刻和 $s$ 都可用，故 $G_*$ 为常矩阵。

这样，沿几乎每条中心轨迹有 $\gamma_0(v,c(v))=F_c^{-\top}\gamma_0(v_{\rm ref},c(v_{\rm ref}))F_c^{-1}$。对时间微分，与紧支测试函数沿轨迹的导数配对，最后利用已知的边缘密度积分，即得 (13.2)。右边沿轨迹绝对可积，由 $\gamma_0$ 有界和 $D_x\beta_0$ 的假设即可。缩小时空窗所得的局部恒等式可拼接。证毕。

## 14　由 F7 到真正的局部等距生成流

在二维屏幕上还能去掉 §13 中「几乎处处的线性输运」与几何等距之间的缝隙。关键是改用随时间变化的等温坐标。简单地从好集上的近似微分有界断言流 Lipschitz，会漏掉奇异导数。

**命题 F8。** 在 F7 条件下，存在联合局部双 Lipschitz 的生成流管，其时刻间的截面映射是连续屏幕度量的局部长度等距。局部每点经过的生成轨迹唯一。

只用 §13.1 的边缘性质、$\beta_0,\gamma_0$ 连续、$D_x\beta_0\in L^2$ 和沿线 $F_c^\top\gamma_0 F_c$ 恒定。本节平面拟共形的标准基础可参照 [Astala、Lassas、Päivärinta 的附录 B](https://www.mv.helsinki.fi/home/lassas/articles/Astala_Lassas_Paivarinta_MSRI_preprint.pdf) 及 Astala–Iwaniec–Martin《Elliptic Partial Differential Equations and Quasiconformal Mappings in the Plane》。只需紧支集 Beltrami 系数的主解、拟共形同胚的换元及求逆，和 Beurling 变换在 $1<p<\infty$ 的有界性。以下缩小角盘使所需的算子求逆都是 Neumann 级数。

### 14.1　复结构的输运

以 $z=x^1+i x^2$ 记角坐标。令 $b=\beta_0^1+i\beta_0^2$，
$$
D=\partial_v+b\partial_z+\bar b\partial_{\bar z},\qquad
\gamma_0=e^{2\omega}|dz+\mu\,d\bar z|^2,\quad |\mu|<1.
$$
在小窗上可先作固定线性变换，使中心 $\mu=0$，从而全窗 $\|\mu\|_\infty$ 任意小。沿几乎每条轨迹，$F_c$ 拉回的复余标架 $dz+\mu d\bar z$ 与初时者仅差复标量，因 $\det F_c>0$ 及等距性。沿线绝对连续，微分得
$$
D\mu=-b_{\bar z}-\mu\bar b_{\bar z}+\mu b_z+\mu^2\bar b_z. \tag{14.1}
$$
这里 $\bar b_z$ 表示 $(\bar b)_z$。确实，微分后的一形式 $db+(D\mu)d\bar z+\mu\,d\bar b$ 的第二系数等于第一系数乘 $\mu$。此式也在普通分布意义成立。沿轨迹先除以 $A_0(v,c(v))$，按 (13.3) 其倒数的导数为倒数乘 $\operatorname{div}\beta_0$，再分部并用边缘性质，得无权的 (14.1)。

### 14.2　等温坐标的物质导数

在小窗内以光滑截断将 $\mu,b$ 延为平面上的紧支函数，内窗不变，取 $b$ 的截断在 $\mu$ 截断的支集附近为一。于是
$$
r=D\mu+b_{\bar z}+\mu\bar b_{\bar z}-\mu b_z-\mu^2\bar b_z
$$
属于 $L^2(dv\,dx)$，在内窗为零。在每个时刻取主解
$$
h_{\bar z}=\mu h_z,\qquad h(v,z)=z+O(1/z)\quad(z\to\infty).
$$
在 $\mu$ 一致小的条件下，$h_z-1,h_{\bar z}$ 关于 $v$ 连续取值于 $L^4(\mathbb C)$。因 $h_{\bar z}=(1-\mu\mathcal S)^{-1}\mu$，$\mathcal S$ 是 Beurling 变换，$h_z-1=\mathcal S h_{\bar z}$。Cauchy 积分再给 $h$ 关于两变量连续。其逆也联合连续，由同胚性和无穷远处的一致归一即可。

断言 $w=Dh$ 满足
$$
w\in L^2_vL^4_x,\qquad \nabla_x w\in L^2_v L^{4/3}_x,\qquad
(\partial_{\bar z}-\mu\partial_z)w=r h_z. \tag{14.2}
$$
在光滑情形最后一式直接交换导数即得。此时 $w$ 无穷远为 $O(1/z)$，故
$$
w_{\bar z}=(1-\mu\mathcal S)^{-1}(r h_z),\qquad w_z=\mathcal S w_{\bar z}.
$$
右边第一式在 $L^{4/3}_x$ 可求逆；所需的小量只与 $\|\mathcal S\|_{4/3},\|\mathcal S\|_4$ 有关。由 Hölder 及平面齐次 Sobolev 嵌入即得上述一致界。

取光滑逼近 $\mu_n,b_n$ 一致收敛，并使 $D_x b_n\to D_x b,\ r_n\to r$ 于 $L^2$。这里先仅平滑 $\mu$ 的角变量，$D$ 与卷积交换的误差由
$$
C\,\sup_{|z-z'|\le\epsilon}|\mu(v,z)-\mu(v,z')|
\,\|\nabla_x b(v,\cdot)\|_2
$$
控制。将卷积差写成核导数与 $b$ 差的乘积及散度项，两部分中均可减去 $\mu(v,z)$，因常数的交换子为零。固定此尺度后 $\mu_\epsilon$ 的时间导数在 $L^2$，再将其和平面速度 $b$ 作常规平滑即可。所论时间窗略缩小。对应 $h_n\to h$ 局部一致，角导数于 $C_v L^4_{x,\rm loc}$ 收敛。故 (14.2) 可直接过极限，包括 $w=Dh$ 的识别。

对于几乎每个 $v$，在内窗的像上，
$$
V(v,\xi)=w(v,h(v,\cdot)^{-1}(\xi))
$$
有全纯代表元。具体地，对像中紧支光滑测试函数 $\varphi$ 作换元，
$$
\int V\varphi_{\bar\xi}\,d^2\xi
=\int w\,[h_z\partial_{\bar z}(\varphi\circ h)-h_{\bar z}\partial_z(\varphi\circ h)]\,d^2z
=-\int (\varphi\circ h)(h_z w_{\bar z}-h_{\bar z}w_z)\,d^2z=0 .
$$
分部由光滑逼近成立，角导数指数 $4$ 和 $4/3$ 恰共轭；末式使用 (14.2)。又 $\int |V|\,d^2\xi=\int |w|\det D_xh\,d^2z$ 在较小窗为 $L^2_v$，因 $\det D_xh\in L^\infty_v L^2_{x,\rm loc}$。故每个紧内盘上 $V$ 连同各有限阶空间导数在 $L^2_v L^\infty_\xi$，代表元可用圆盘平均选取。

### 14.3　回到物理角坐标

取足够短的时窗及像中的固定内盘，令 $\mathcal F_{t,s}$ 为 $\dot\xi=V(v,\xi)$ 从 $s$ 到 $t$ 的流。由上面的时间可积界，局部存在且为全纯双射到其像，微分不退化（对初值微分得到标量线性方程）。则
$$
\Phi_{t,s}=h(t,\cdot)^{-1}\circ\mathcal F_{t,s}\circ h(s,\cdot)
$$
是联合连续的局部拟共形同胚族。

沿 §13.1 的几乎每条轨迹 $c$，$h(v,c(v))$ 的时间导数等于 $w(v,c(v))=V(v,h(v,c(v)))$。这是由 $h$ 的联合连续性、局部 $W^{1,1}$ 及有界边缘密度，对常规平滑作链式法则再取极限所得。第二个等号使用拟共形换元和双向零测集性质。因此 $\Phi_{t,s}(c(s))=c(t)$。边缘在内窗为 $A_0\,dx$，故 $\Phi_{t,s}$ 将 $A_0(s,\cdot)\,dx$ 局部推至 $A_0(t,\cdot)\,dx$，且对每个起点，其时间轨迹满足积分式 $x(t)=x(s)+\int_s^t\beta_0(v,x(v))dv$，后者由连续性和满测度起点的稠密性得到。这里可取嵌套内盘，保证涉及的轨迹均留在大盘。

由复结构和等温坐标的定义，$\Phi_{t,s}$ 的角微分几乎处处把终端度量拉回为起端度量的正倍数。面积推前令此倍数为一。因此其微分及逆映射的微分几乎处处一致有界。两映射本已属局部 $W^{1,2}$，故是一致双 Lipschitz 的，结合生成方程得到联合双 Lipschitz。连续屏幕度量的局部长度等距性同 §10，从几乎处处等距微分得到。最后，任何生成路径 $q$ 都有
$$
|\Phi_{s,v+h}(q(v+h))-\Phi_{s,v}(q(v))|
\le C\,|q(v+h)-\Phi_{v+h,v}(q(v))|=o(|h|),
$$
因为比较的两条路径在 $v$ 处速度相同。故标签恒定，得唯一性。证明完毕。

此处没有对随时间变化的等温坐标预设时间导数；(14.2) 是主要补偿。作为独立命题，本节在几乎处处线性等距与面积守恒给定时，不需要时空本身的二阶方程。

## 15　从向过去囚禁和散度单侧界推出面积守恒

下面使用 §§13–14，在周期管中去掉 (13.1) 和给定的流。角区域可有边界，生成元无需各自闭合。

**定理 F9。** 在 §10 的图和 (11.1) 下，设各数据在覆盖空间以 $v$ 为周期变量，定义在有光滑边界的紧角盘 $K$ 的开邻域。设
$$
h\le0,\qquad D_x\beta_0\in L^2_{\rm loc},\qquad
\operatorname{div}_x\beta_0\le H_1(v),\quad H_1\in L^1_{\rm loc},
\qquad \beta_0\cdot\nu\ge0\quad\text{于 }\partial K .
\tag{15.1}
$$
$\nu$ 是向外法向，最后一项给出向过去囚禁。则 $K$ 内部有 F8 的结论，并且边界上 $\beta_0\cdot\nu=0$。第一项只要求弱法向迹的符号，例如 $g^{rr}\le0$ 即足够。倒数第二项不要求下界。仍不假定截面度量的角导数存在。

**证明的第一步。** 在任一短时间窗，若有生成轨迹的有限测度，其各时刻边缘由 $C\,dx$ 控制，即使不知 (13.1)，沿几乎每条这样的轨迹，仍有
$$
G_c=F_c^\top \gamma_0(v,c(v)) F_c,\qquad
F_c'=D_x\beta_0(v,c(v))F_c
$$
满足 (8.1)，纵向参数取 $du=a_0(v,c(v))\,dv/m$，$m=\exp(-\int k(v,c(v))/a_0(v,c(v))\,dv)$。事实上 §13.1 中略去 (13.3) 及其证明，只需边缘密度上界即可取得所有好集和移动格。§§13.2–13.5 直到 (5.10) 均保持，改以 §8 结束。该处的试验适用于任意两时刻及各个足够小的矩阵扰动，由紧窗的连续正定性，§8 的选取成立。不同时间窗沿同一轨迹拼接时 $F_c$ 只差右乘常矩阵，仿射时间只差正仿射变换。

**向过去的轨迹族。** 固定终端 $v=0$，终端质量为 $\mathbf1_K A_0(0,x)\,dx$，取生成路径测度延到整个 $v\le0$，使每个有限窗的边缘有一致有界密度。构造时在越来越长的有限窗平滑 $\beta_0$，使一致误差趋零，散度仍有同型的时间上界（将 $H_1$ 同时平滑）。在角边界附近给平滑速度加上沿外法向的趋零修正，用固定光滑延拓乘以一致误差的两倍即可。其散度增加量一致趋零。于是光滑向过去的流保持在 $K$ 内，其边缘有界性来自散度上界及常规 Jacobian 公式。在紧时间窗上用速度一致有界，取对角弱极限即得。记边缘为 $\rho(v,x)\,dx$，支持在 $K$，向外延为零。它在角邻域满足
$$
\partial_v\rho+\operatorname{div}(\rho\beta_0)=0.
$$
沿几乎每条路径，有
$$
\rho(v,c(v))\det F_c(v)=A_0(0,c(0)),\qquad F_c(0)=I,
\tag{15.2}
$$
关于几乎每个 $v\le0$ 成立。简证如下：取角卷积 $\rho_\epsilon$。其物质导数趋于 $-\rho\operatorname{div}\beta_0$ 于局部 $L^1$。为见这一点，用 (13.3) 证明中的卷积公式，将 $\rho(v,z)$ 换成 $\rho(v,x)$，其误差的 $L^1$ 至多为
$$
C\|\nabla_x\beta_0\|_2
\sup_{|y|\le\epsilon}\|\rho(\cdot,\cdot+y)-\rho\|_2=o(1)
$$
在固定有限窗上成立。沿轨迹分部时用有界边缘密度，卷积的终端值也沿终端边缘收敛。故沿几乎每条线有标量线性方程的绝对连续代表元，得到 (15.2)。

**过去仿射完备及质量比较。** 因 $k\le0$ 沿几乎每条线几乎处处成立，$v\le0$ 时 $m\le1$（终端归一），$a_0$ 又有一致正下界。故 $u\to-\infty$。取可数短窗拼接第一步，得
$$
\big(A_0(v,c(v))\det F_c(v)\big)^{1/2}
$$
是过去无穷区间上的正凹函数，遂沿未来非增。与 (15.2) 比较，得 $\rho(v,x)\le\mathbf 1_K A_0(v,x)$，先对几乎处处 $v$ 作为测度成立，再由边缘的弱连续性对所有 $v\le0$ 成立。

为得到反向不等式，对任一终端时刻 $s$ 重作上述论证。记 $\mathcal A(v)=\int_K A_0(v,x)dx$，则 $\mathcal A(v)\ge\mathcal A(s)$ 对所有 $v\le s$ 成立。周期性迫使 $\mathcal A$ 恒定。回到所构造轨迹族上，所有边缘均等于 $\mathbf 1_K A_0\,dx$。因此 (13.1) 在角内部成立，且零延度量密度也满足连续性方程。最后用角边界的薄层截断测试：对内点方程乘以距边界从 $0$ 到 $\epsilon$ 的光滑过渡，再与零延方程相减，$\epsilon\to0$ 给 $A_0\beta_0\cdot\nu=0$ 分布成立。由连续性即为逐点等式。内部应用 F7、F8 证毕。

这里尤应注意，如果只保留一个终端截面，周期性只立刻给各整周期截面的质量相等。上面遍取终端时刻，才得全部中间截面的质量相等。

### 15.1　把散度上界改为指数可积

**定理 F10。** F9 中 (15.1) 的散度条件可放宽为
$$
(\operatorname{div}_x\beta_0)_+\le H_1(v)+B(v,x),\qquad H_1\ge0,\quad
B\ge0,\quad H_1\in L^1_{\rm loc},\quad e^{\lambda B}\in L^1_{\rm loc} ,
$$
其中 $\lambda>0$ 可依赖有限窗。以下单独说明边缘密度不再一致有界时的处理。

在 F9 的每个平滑近似上，记光滑反向流为 $\Phi^n_{v,s}$，速度为 $\beta^n$，$\delta_n=\operatorname{div}\beta^n$。仍输运终端质量 $\mathbf1_K A_0(s,x)dx$，得路径测度 $\pi_n$ 和边缘 $\rho_n dx$。在任意固定有限窗上，$\delta_n^+\le H_1^n+B_n$ 有上述两积分界的一致版本，由 Jensen 即得，修正项可吸收到 $H_1^n$。反向时间的熵满足
$$
-\partial_v\int\rho_n\log\rho_n\,dx
=\int\rho_n\delta_n\,dx
\le \mathcal A(s) H_1^n(v)+\lambda^{-1}
\left(\int\rho_n\log\rho_n\,dx+\int_K e^{\lambda B_n}dx\right).
$$
同一上界适用于 $\int\rho_n\delta_n^+dx$。由 Grönwall，任一有限窗上的沿路径 $\delta_n^+$ 时间积分在 $\pi_n$ 下有一致的一阶矩。

取 $\pi_n$ 的路径弱极限 $\pi$。在固定窗 $[s-T,s]$，另保留 $\int_{s-T}^s\delta_n^+(t,c(t))dt\le M$ 的线，记子测度 $\pi_n^{T,M}$。每个时刻其边缘密度不超过 $e^M\sup A_0$，由光滑流的 Jacobian 公式。取正整数 $T,M$ 对角子列，得弱极限 $\pi^{T,M}\le\pi$，关于 $M$ 单调，且总质量亏损至多 $C_T/M$。因而在每个固定窗可直接对这些子测度用 F9 证明的第一步，得 $\pi$ 几乎每条线上有 (8.1)，且 $D_x\beta_0$ 沿线局部平方可积。取可数窗即得过去无穷区间上的正凹函数，故
$$
A_0(v,c(v))\det F_c(v)\ge A_0(s,c(s)),\qquad F_c(s)=I.
\tag{15.3}
$$

最后，不能假定全量边缘有界而直接引用 (15.2)。取非负连续 $\varphi$ 和 $v\in[s-T,s]$。平滑流的单射性给
$$
\int \frac{\varphi(c(v))}{A_0(s,c(s))}
\exp\!\left(-\int_v^s\delta_n(t,c(t))dt\right)d\pi_n^{T,M}(c)
\le \int_K\varphi(x)\,dx .
$$
对指数函数先在一个固定大常数处截顶。$\delta_n$ 的积分可换为任意充分接近 $\operatorname{div}\beta_0$ 的连续函数的积分，误差由截顶后的 Lipschitz 界、上述子测度的有界边缘及 $\delta_n\to\operatorname{div}\beta_0$ 于 $L^1$ 控制。此时可按路径弱收敛取极限，再去掉连续逼近与截顶。极限的指数即 $\det F_c(v)$。

用 (15.3) 代入，再令 $M\to\infty$，得
$$
\int \frac{\varphi(c(v))}{A_0(v,c(v))}\,d\pi(c)\le\int_K\varphi(x)\,dx .
$$
这正是 F9 所需的边缘测度比较。遍取终端、利用周期性和 F8 的步骤不变，证毕。

### 15.2　更弱的 Orlicz 条件

**定理 F11。** F10 的指数可积条件还可改为 $\Lambda(B)\in L^1_{\rm loc}$，其中连续凸严格递增函数 $\Lambda$ 满足 $\Lambda(0)=0$，大参数时 $\Lambda(t)\ge t^2$，以及
$$
\int_1^\infty\frac{dL}{1+\Lambda^{-1}(e^{2L})}=\infty .
$$
例如在充分大参数处取 $\Lambda(t)=\exp(\lambda t/\log(e+t))$ 即可（取大点以上的凸段，以下用割线连至原点）。

只需替换获得好轨迹族的第一阶矩。记反向时间 $\tau=s-v$，在光滑近似上沿每条线取
$$
L(\tau)=C_0+\int_0^\tau\delta_n^+(s-u,c(s-u))du,
\qquad \mathfrak f(L)=\int_{C_0}^L\frac{dz}{1+\Lambda^{-1}(e^{2z})}.
$$
取固定 $C_0$ 充分大，使当前位置密度 $\rho_n\le e^{L}$，且 $\Lambda^{-1}(e^{2C_0})$ 已在所需大参数范围。若 $B_n\le\Lambda^{-1}(e^{2L})$，则 $\partial_\tau \mathfrak f(L)\le H_1^n+1$。否则
$$
\rho_n B_n\le e^L B_n\le\Lambda(B_n)
$$
在当前位置成立。由于光滑近似流是单射，按位置积分可区分两类。故 $\int\mathfrak f(L(T))d\pi_n$ 仍有与 $n$ 无关的上界，由 $\int\Lambda(B_n)$ 的 Jensen 估计即可。F10 的质量亏损界换成 $C_T/\mathfrak f(C_0+M)$，仍趋零，后证不动。

**中断补记。** 约 01:57:25 至 01:58:36 UTC 跨一次上下文压缩，停于 §13.3，恢复时先核查稿尾，再续 §13.4 的移动格定位。为免多计，连同读回一并保守扣除 1 分 15 秒，总扣 31 分 41 秒。预计 02:06:04 满净时长。

## 16　对 (11.1) 的坐标反测

为判断普通图版本离原题还有多远，下面给出精确真空的坐标检验。即使角流很光滑、界面为光滑图、$r$ 层类空、法向平方有线性消失和一致导数上界，(11.1) 的子列条件也不在任意给定弱图自动成立。

取局部平坦的周期模型
$$
g=2\,dt(ds+\kappa s\,dt)+|dx|^2,\qquad t\in\mathbb R/2\pi\mathbb Z,\quad\kappa>0.
$$
平坦性可在覆叠直接令 $U=-e^{-\kappa t}/\kappa,\ Z=e^{\kappa t}s$，前项为 $2\,dU\,dZ$。取 $v=t-\lambda s$，$\lambda>0$，则 $v$ 为局部时间坐标，且
$$
g^{ss}=-2\kappa s,\quad g^{vs}=1+2\kappa\lambda s,\qquad
g^{vv}=-2\lambda-2\kappa\lambda^2s.
$$
最后指定 $s=r+f(v,r)$。记 $R_n=2^{-n},\ N_n=2^{\lfloor 3n/4\rfloor}$，$\chi$ 是 $(1/2,1)$ 内非零光滑紧支函数。在每个充分深的二进层 $R_n/2<r<R_n$ 取
$$
f(v,r)=\epsilon R_n N_n^{-1}\chi(r/R_n)\sin(N_n v),
$$
其余处，包括 $r\le0$，取零。此变换为 $C^1\cap W^{2,2}$，雅可比在边界为恒等，内部光滑。事实上在该层 $f_r=O(R_n^{3/4}),\ f_v=O(R_n)$，二阶导数 $f_{rr},f_{vr},f_{vv}$ 分别为 $O(R_n^{-1/4}),O(1),O(R_n^{1/4})$。故 $(v,r,x)$ 图上的度量满足要求的 $C^0\cap W^{1,2}$，且为分布真空（亦可只取有限层变换后按 $C^0\cap W^{1,2}$ 强收敛）。

而
$$
g^{rr}=\frac{g^{ss}-2f_v g^{vs}+f_v^2g^{vv}}{(1+f_r)^2},
\qquad
\partial_r g^{rr}=-2\kappa-2\epsilon\chi'(r/R_n)\cos(N_n v)+O(R_n^{3/4}).
$$
故取 $\epsilon>0$ 足够小，有 $-Cr\le g^{rr}\le-cr$，并且法向导数仍一致有界。弱分布的平均迹只能为 $-2\kappa$，由振荡项在 $v$ 分部即知。然而任意 $0<R\ll1$，在 $0<r<R$ 内都含一整层宽度至少 $R/4$ 的二进层，层上 $|\chi'(r/R_n)\cos(N_nv)|$ 的平均有正下界。因此 (11.1) 所需的强平均迹连子列也没有。

这只是检验命题对图的依赖。良好图 $s$ 本来存在，且该局部模型并非原题所需的渐近平坦泛型反例。它指出寻找真空方程强制的线性径向渐近时，应容许时间方向的全导数误差，或选择适配图。若直接要求指定 $r$ 图中所有径向导数强收敛，会把平坦真空也排除。

## 17　容许沿生成方向的任意快振荡

**定理 F12。** 在 F7–F11 内，(11.1) 可整体改用下述不同条件。直接用 §9 的 $\psi$，设 $b=\partial_r\psi$ 一致有界。存在 $k\in L^\infty_{\rm loc}(dv\,dx)$、$R_j\downarrow0$，使在每个固定的 $0<\rho<C$ 窗中
$$
b(v,R_j\rho,x)=k(v,x)+(\partial_v+\beta_0\cdot\nabla_x)T_j(v,\rho,x)+e_j(v,\rho,x),\qquad
\|e_j\|_1\longrightarrow0.
\tag{17.1}
$$
$T_j$ 可取在 $\rho>0$ 连续可微，满足
$$
\|T_j\|_\infty+\sqrt{R_j}\|\nabla_x T_j\|_\infty=o(1),\qquad
\sup_{c<\rho<C}|\partial_\rho T_j|=o(1)
\quad\text{对每个 }c>0 .
$$
F9–F11 的符号条件改为 $k\le0$。此处不要求时间导数趋零。§16 的反测图满足此条件：$\psi=-\kappa s-f_v+O(|s f_v|+f_v^2)$，可取 $T_j=-f_r(v,R_j\rho),\ k=-\kappa$。

**证明。** 先有 $|\Psi|\le C\rho$。§13.3 和 §13.4 的速度上界直接使用 $|b|\le C$，无需在此时换成 $k$，定位步骤保留。事实上此时 (13.6) 和平方配方已给
$$
J_v=-(b/a)J+o_{L^1}(1)
$$
在速度上界的停止段上成立，故 $J,w$ 双侧控制无须任何中心逼近。

在保留最优线上以及保留试配线上，令
$$
D_{\rm path}=\partial_v+x_v\cdot\nabla_x+\rho_v\partial_\rho,
\qquad
\int (|x_v-\beta_0|/\sqrt R+|\rho_v|)dv\le C.
$$
第二式在最优线上来自因果式及 $\widetilde B$ 控制，在试配线上来自 §13.2 及 §9 的有限根。于是沿最优线，在所有子区间上
$$
\int (b-k)\,dv=o(1)
$$
一致成立，因可用 $D_{\rm path}T_j$ 换出 (17.1) 的方向导数，且 $e_j$ 由占据密度排除。对两种路径又有
$$
\int (\Psi-\rho k)\,dv=o(1)
$$
同样在所有子区间成立。确实，改用 $\int_0^\rho T_j(v,\rho',x)d\rho'$ 作原函数，径向导数就是 $T_j$。严格地可先从小正数 $\eta$ 开始积分，遗漏部分直接由 $|b|+|k|\le C$ 付 $O(\eta)$。误差项的上界先对 $\rho'$ 绝对值积分再沿角路径积，即可只用角密度。这一步对所有试探径向线一致。

以上振荡误差绝对值的积分有界，故允许乘以任意固定连续时间权，只需用分段常数一致逼近。保留线上的 $a$ 可一致换成 $a_*$，$k$ 可在 $L^1$ 换成 $k_*$，仍由 (13.5)。于是 $\int b/a$ 在任一子区间的积分近似于 $\int k_*/a_*$，从 $J$ 的方程恢复 $du/ds$ 近似匀速。对于 $\Psi$，归一式及试配的纵向误差只要求部分区间积分，权为连续的中心函数。故 §§13–15 后续推导全部保持。证毕。

## 18　结论范围和复核顺序

1. 对已有单侧仿射 Gauss 图，若只假定 $\psi_r\to-\kappa$ 一致，§5 已覆盖，完全不用切向增长率，也不用 $\beta_r,\gamma_r$ 的点态界。该证明实际只要求类时 Ricci 非负和 (5.1)，不用 §§1–4。真空下更强的 §§6–7 分别放到 $|\psi_r|\le C$ 和 $|\psi|\le Cr$。后一个是本稿在这种图内最弱的标量条件，独立复核宜从 (7.5)–(7.7) 和试配 Jacobian 开始。§2 的局部挠率界在实窗可直接给原截断再乘固定 $v$ 截断，新增项由 $\int_0^R\int|X|\le CR$ 估计。
2. 不用 Gauss 图的最直接路线是 §§5、8、9 的缩放和试配，§10 关于初始图变换的说明，以及 §§11、13–15。若已有弱面积守恒，取 (11.1) 与 $D_x\beta_0\in L^2$，沿 §13 进入 §14 即得局部真正等距生成流。没有面积结论时，F11 在额外的向过去囚禁、标量迹符号及散度正部 Orlicz 条件下给出同一结果。§17 在另一种允许时间振荡的条件下也可用。§§6–7 的真空频率估计不参与这些普通图结论。
3. §16 给出对径向强迹假设的平坦反测。此例还表明在某给定图中不满足 (11.1)，与存在另一个满足 (11.1) 的图，二者可以同时发生。它不排除内蕴的选规定理。

**创新性及依赖。** §5.2 用的是已有类时输运的分解和密度界，§14 用已有平面拟共形理论。旧组 J、I、同轮 E 相关的零几何恒等式已在文中标注。这里的多单元合并试验、用仿射密度恢复沿线动量、§7 的频率论证、§13 移动格及 §14 在此问题中以物质导数恢复等距流是本席在本轮推得的候选论证。未作全面优先权调查，未独立复核上游文献的全部证明，也未由其他席完成本稿评审。尤其 F″ 的真空频率估计与 §13 的停止段控制，宜先于任何全局调用单独复核。

**首个实质缺口。** 原题只给出低正则延拓的排除目标。尚不能由任意这样的延拓取得本稿所需的单侧仿射图和线性消失界，也未能确保普通图上界面 $C^1\cap W^{2,2}$、(11.1) 或 (17.1) 及角漂移导数条件。仅从时空 $W^{1,2}$ 对边界取迹会损失半阶。即使获得弱视界上的几何等距，也只涉及内蕴屏幕，仍未推出内部时空的 Killing 场或可从渐近平坦初值扰动打破的约束。本席不改变原题的泛型或初值拓扑，未建立任何拓扑下的泛型结论，也未给出有相应稳定性的反例。

**再核 §14 的独立门槛。** 若另有办法直接沿保持面积的轨迹证明线性等距，§14 单独还可降到 $D_x\beta_0\in L^p$，任意 $p>1$。只须论 $1<p\le2$。选 $P>2p/(p-1)$，$q^{-1}=p^{-1}+P^{-1}$，则 $1<q<2,\ q^{-1}+P^{-1}<1$。缩盘后在 $P,q$ 两指数求逆。把该节 $h_z$ 的局部角指数改为 $P$，交换误差用 $L^p$，则 $\nabla_x w\in L^p_vL^q_x$、$w\in L^p_vL^{2q/(2-q)}_x$。换元分部可用 $1/q+1/P<1$，像上局部 $L^1$ 也因 $1/q-1/2+2/P<1$ 足够。其余步骤不动。§13 的试配使用速度误差平方，故不能据此把 F7 无条件推广到同样指数。

**符号核算。** §6 中 $n$ 不是测地，故 $\operatorname{div}n=\theta+b$。按文中 $\zeta=-\gamma\partial_r\beta/2$，有 $\operatorname{tr}(\nabla n)^2=b^2+|T|^2-2\zeta\cdot d_x\psi$，$\operatorname{tr}(\nabla n\nabla L)=T:S-2|\zeta|^2$。代回得 $0=b\theta+\Delta\psi-n\theta-|T|^2+2\zeta\cdot d_x\psi$ 和 $0=-b_r-bX+\operatorname{div}\zeta-nX-T:S+2|\zeta|^2$，用 §2 交叉聚焦式即 (6.2)。§16 使用相同的 $-2\psi$ 约定，在 $s=r+f$ 下精确为 $\psi=-\kappa s(1+\lambda f_v)^2-(1+\lambda f_v)f_v$，故 §17 例中 $k=-\kappa$。

**后续切口。** 若尝试在一般图上继续，建议先用 (17.1) 的曲线积分标准审查坐标补偿项。§16 中的纯规范高频恰由 $-f_r$ 消掉，真实真空图里要对 $b$ 分离出这种方向导数项。其次才是能否从面积守恒提升角漂移的一阶可积性。仅靠重新命名法向坐标或弱迹不够。

**首轮计时。** 2026-12-27 UTC 主攻 00:34:23 至 02:06:04。上述跳时及上下文压缩合计保守扣 31 分 41 秒，有效 60 分 0 秒。仅提交本轮研究稿。
