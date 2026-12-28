# OP56-025 R9 D 席　弱回返管、临界集中与泛型排除

2026-12-27 UTC 10:24:15 接手。按 [R9 全局审视](R9-全局审视.md)、席位说明 末段，负责人主攻约 10:29:11–11:29:11 UTC，读数间隔全部计自然经过时间。沿用 [R1 原题](R1-全局审视.md) 的 $X$、全部拓扑与双向延拓。以下先攻无内部射流匹配的面积与强迹问题，特别 [R8-D §13](R8-D.md) 尚欠的二次端点。各附加条件只用于相应局部命题。

## 1. 实际周期管中，无附加条件排除挠率振荡

这里使用 [R1-H H5](R1-H.md)、[R2-H H28](R2-H.md) 为上游候选。系数、逆系数在闭内片一致有界，$a>0,\gamma>0,\beta_0=0$，$v$ 周期，$\kappa>0$，$r>0$ 真空光滑，至零连续且 $W^{1,2}$，
\[
 g=2a\,dv(dr+\kappa r\,dv)+
     \gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv).
\]
沿用 H 的 $Q=\sqrt{\det\gamma},B=\gamma^{-1}\gamma_r/(2a)$，
$P=\gamma^{-1}(\partial_v+\mathcal L_\beta-\kappa r\partial_r)\gamma/2$，
$X=\operatorname{tr}B,Y=\operatorname{tr}P$，及
\[
  \zeta=(\gamma\beta_r/a+d_x\log a)/2,\qquad
  \eta=\zeta-d_x\log a .
\]
上游给出 $\eta$ 沿 $r\downarrow0$ 的分布迹 $\nu(x)\in L^2_{\rm loc}$，且在严格内盘上
\[
  \|\eta\|_{L^2(r<2R)}\le C\sqrt R,\qquad
  \|P\|_{L^2(r<2R)}\le C R.                                  \tag{1}
\]
所有积分默认 Lebesgue 坐标密度。

**命题 D95。** 不假定有界展开率、端面光滑或任何附加高阶可积性。在 $0<s<1$ 的内盘柱上，
\[
                   \eta(Rs,v,x)\longrightarrow \nu(x)
        \quad\text{强于每个 }L^p,\quad 1\le p<2.              \tag{2}
\]
更精确地，固定 $1/2<s<1$ 和严格内盘。记 $e(R)$ 为稍大盘中
$\|\partial g\|_{L^2(0<r<2R)}+\sqrt R$，趋于零。对每个 $0<\epsilon<1$，存在分解
\[
    \eta(Rs)-\nu = f_{2,R}+f_{1,R},\qquad
    \limsup_{R\downarrow0}\|f_{2,R}\|_2\le C\epsilon,\quad
    \|f_{1,R}\|_1\le C_\epsilon e(R)^2                       \tag{3}
\]
其中 $C$ 不依赖 $\epsilon$。因而 H28 的平方缺陷只能来自集中。即使没有逐层的一致可积性，若每个小 $R$ 的上述环上只要求
\[
  \lim_{h\downarrow0}\limsup_{R\downarrow0}
       \int_{|\eta(Rs)|>h/e(R)^2}|\eta(Rs)|^2\,ds\,dv\,dx=0, \tag{4}
\]
则 $\Lambda=0$。这里 $h$ 放在分子，条件仍不能由纯平方控制直接得到。

### 1.1 两条低阶方程

下文使用固定的 $0<s<2$ 坐标，$\nabla'=\sqrt R\,\partial_x$，不缩放相位 $v$。容许稍大内盘。第一条方程是
\[
  \partial_s\eta=\nabla'\cdot F + b_1,\qquad
              \|F\|_2\le C e,\quad \|b_1\|_1\le C e^2.       \tag{5}
\]
确实用 $a^{-1}\partial_r\zeta+ X\zeta=\operatorname{div}B-d_x X+B\,d_x\log a$，
减去 $d_x\partial_r\log a$ 并把所有角导写成坐标散度，$F$ 由 $\sqrt R$ 乘有界系数及一阶导数组成，$b_1$ 仅含 $R$ 乘一阶导数的二次式。积分到 $s=0$ 可用分布迹。乘固定角截断 $\psi$ 后仍同型，额外的 $\sqrt R F\cdot d\psi$ 在 $L^2$ 受 $C_\psi\sqrt R e$ 控制。

第二条方程是角无迹部
\[
        \mathscr D_{w}(\nabla')\eta
                    =\partial_s G + b_2,\qquad
         \|G\|_2\le C,\qquad\|b_2\|_1\le C e .                \tag{6}
\]
$w=(a,\gamma)$，$\mathscr D_w$ 取对称梯度的关于 $\gamma$ 无迹部并在光滑正交架中读两个分量，符号系数左乘。任意非零角频率处此二乘二符号可逆，逆有一致的 $-1$ 阶界。这由
\[
 D_LP+\tfrac12XP+\tfrac12YB
     =\tfrac12 K_\gamma I-\eta^\sharp\otimes\eta+
            (\operatorname{sym}\nabla^\gamma\eta)^\sharp
\]
乘 $\sqrt R$ 并取无迹部分得到。$G$ 是 $P/\sqrt R$ 乘有界系数，径向分部出系数导数时 $L^1$ 至多 $C\sqrt R\|\partial g(Rs)\|_2\|P(Rs)\|_2$，角联络项由 $C\sqrt R\|\partial g(Rs)\|_2\|\eta(Rs)\|_2$ 支付。这里所有范数都用 $ds\,dv\,dx$。


### 1.2 分离角频率和径向频率

固定 $\epsilon$。用有限个小角方块和光滑截断 $\psi$，在方块上等一、倍大方块支撑，重叠数一致。取各方块中心 $x_c$，令 $w_c(v)=w(0,v,x_c)$，保证 $R$ 足够小时每个支撑上 $|w-w_c|\le\epsilon$。这不对 $v$ 作微分。另取固定 $\chi(s)$，支于 $(1/4,2)$，等一于 $[1/2,1]$。以下在每个方块上记 $u=\chi\psi\eta$，零延拓至全角平面与径向直线。

取 $M=\epsilon/e$，以 $\theta=\sqrt R\,\xi$ 为角频率。$L_M$ 为 $|\theta|\le M$ 等一、$|\theta|>2M$ 等零的平滑低通，$H_M=1-L_M$。先处理低通。沿 (5) 从零积分得
\[
   L_M(\chi\psi(\eta-\nu)) = A+B,\qquad
   \|A\|_2\le CM\|\psi F\|_2+C_\epsilon\sqrt R e,\qquad
   \|B\|_1\le C\|\psi b_1\|_1 .
\]
这里用卷积核的统一 $L^1$ 界以及角微分的 $L^2$ 符号界，无需 $\nu$ 角可微。

对高通，在本方块上以 (5)、(6) 写成
\[
   \partial_s u=\nabla'\cdot F_*+B_*+C_*,
   \qquad
   \mathscr D_{w_c}(\nabla')u=\partial_s G_*+
                        \nabla'\cdot D_*+E_*+I_* .
\]
其中 $F_*=\chi\psi F,G_*=\chi\psi G$，
$\|D_*\|_2\le C\epsilon\|u\|_2$（把系数差的主部写成散度），
\[
       \|B_*\|_1\le C e^2,\quad \|E_*\|_1\le C e,\qquad
       \|C_*\|_2+\|I_*\|_2\le C_\epsilon .
\]
导到 $\psi,\chi$ 的项都归 $C_*,I_*$，导到系数差的项用 (6) 的角联络估计归 $E_*$。

令 $\tau$ 是 $s$ 频率，$\ell=1/\epsilon$。分解 $H_M$ 为
\[
         H_M\frac{\ell^2\tau^2}{|\theta|^2+\ell^2\tau^2}
           + H_M\frac{|\theta|^2}{|\theta|^2+\ell^2\tau^2}.
\]
第一部分代 $\partial_s u$ 方程，第二部分代冻结后的方程再乘 $\mathscr D_{w_c}(i\theta)^{-1}$。由 Plancherel，所有 $L^2$ 输入的输出之和的 $L^2$ 模至多
\[
 C\left(\ell\|F_*\|_2+\ell^{-1}\|G_*\|_2+\|D_*\|_2+
                   M^{-1}(\ell\|C_*\|_2+\|I_*\|_2)\right).
\]
两个 $L^1$ 输入的输出之和的 $L^1$ 模至多
\[
 C M^{-1}(\ell\|B_*\|_1+\|E_*\|_1)\le C_\epsilon e^2.
\]
最后的核界可直接看出。把角频率分到 $|\theta|\asymp 2^j M=N,\ j\ge0$，先反变换 $\tau$，分别有 $\operatorname{sgn}(s)e^{-|s||\theta|/\ell}$、$\ell^{-1}e^{-|s||\theta|/\ell}$ 乘零阶光滑角符号及固定常数。缩放角变量后，每片角卷积核的 $L^1$ 模至多
$C(1+N|s|/\ell)^4 e^{-cN|s|/\ell}$，第二项另乘 $\ell^{-1}$。积分 $s$ 后为 $C\ell/N,C/N$，可和。全部估计对冻结的 $v$ 一致。


最后扣掉 $H_M(\chi\psi\nu)$，其 $L^2$ 模在固定 $\epsilon$ 下趋零。在每个原方块上取所得分解，重叠处只取一个方块。低通的 $M\|\psi F\|_2$、高通的 $\ell^{-1}\|G_*\|_2$ 与 $\|D_*\|_2$ 按重叠数平方求和，合计至多 $C\epsilon$。其余 $L^2$ 项固定 $\epsilon$ 后趋零。$L^1$ 项只需有限和，得到 (3)。

因此 $\|\eta(Rs)-\nu\|_1\to0$ 在所述环上成立。由 (1) 插值，再对余下的小环二进求和，即得 (2)。若 (4) 成立，在阈值以下估计 $\int (\eta-\nu)\cdot\eta$，两部分分别给 $C\epsilon+o(1)$ 和 $C_\epsilon h$，阈值以上用 (4) 及 Cauchy。先 $R\to0$，再 $h\to0$，最后 $\epsilon\to0$，得平方范数强收敛，故 $\Lambda=0$。证毕。

**一个直接的充分条件。** 若 $\delta>0$，且在稍大环上
\[
 e(R)^{2\delta}\int_{1/2<s<1}|\eta(Rs)|^{2+\delta}\,ds\,dv\,dx\to0,       \tag{7}
\]
则由分布尾界得 (4)。这只对 $\eta$ 加条件，$e(R)$ 本身来自原图。若 $\gamma_0,a_0,d_0$ 全光滑，(4) 加上 H25 和 H20 给内侧 Killing 场，从而可接 [R3-H H29](R3-H.md) 的泛型排除。此处不要求另有一对内点射流相等。


## 2. 从两条角方程推出强迹。只需径向的面积模

本节给出另一条独立的办法。在 [R2-H H18](R2-H.md) 的双向面积模中，**删去沿 $n$ 的条件**。关键是二维角方程的复积分因子。仅用无迹方程时会遇到无界乘子值。标量方程代替相反方向的全流控制，并同时控制积分因子的正实部尾。

**命题 D96。** 取 H5 的管，设 $\gamma_0,a_0>0$ 光滑（$\gamma_0$ 表示正定角度量），$\beta/r$ 的分布迹 $d_0$ 光滑。在稍大内盘仅加
\[
 c_j=\sup_{v,x}\left(\int_{2^{-j-1}}^{2^{-j}}r|B|_\gamma^2\,dr\right)^{1/2},
                        \qquad \sum_{j\ge j_0}c_j<\infty .     \tag{8}
\]
则 $\Lambda=0$，相应内侧有 H20 给出的 Killing 场。特别 (8) 可用
$\sum_j(\sup_{r\in[2^{-j-1},2^{-j}]}|Q-Q_0|)^{1/2}<\infty$
替代。同 H18 §5.1，用 $X$ 单调、有统一下界及 $\partial_r\log Q=aX$，在前一较小相邻环积分得到 $r|X|$ 界，再积分 $X_r=-a|B|^2$ 即可。不用 $\mathcal J_1$ 模或 $P$ 的逐线界。

### 2.1 径向一次估计

沿用 H25 给出的 $\nu$ 及 $\xi=\nu+d_x\log a_0$。它们光滑，因为
$Q_0 d_0=Q_0\gamma_0^{-1}(d_xa_0+2a_0\nu)$。以下角坐标取 $\gamma_0=e^{2\lambda_0}I$。令 $\chi=\log(a/a_0)$，故 $\chi\to0$ 一致。用 $\|\cdot\|_{(R)}$ 表示内盘 $0<r<R$ 的 $L^2$ 模。先有
\[
   \|\zeta\|_{(R)}\le C\sqrt R,\qquad
   H=Q(K_\gamma-\operatorname{div}_\gamma\zeta)
                 =H_0+\operatorname{div}_x G,\quad
             \|G\|_{(R)}=o(\sqrt R).                         \tag{9}
\]
核查 H18 §5.2 在这里完全只用 (8)。真空给
\[
  \partial_r H=\operatorname{div}_x[
          a Q(2B\zeta-X\,d_x\log a)^\sharp],\qquad
  (\partial_v+\operatorname{div}_x(\beta\,\cdot)
       -\kappa r\partial_r-\kappa)Q_r=a(H-Q|\zeta|_\gamma^2).
\]
第一式自某固定小层 $\rho$ 向下积分，余项写为散度。以 $\psi$ 为固定角截断，$R_k=2^{-k}$，$\rho=R_{j_0}$，
$M_j=\sup_{j_0\le k\le j}R_k^{-1/2}\|\psi(|\eta|+|\zeta|)\|_{(R_k)}$。
在 $0<r<R_k$ 上，余项的向量场乘 $\psi$ 后模至多
$C\sqrt{R_k}(\sum_{i\ge j_0}c_i) M_j$。上方每环用 Cauchy，较小环只在 $r\le R_i$ 有贡献，额外的 $\sqrt{R_i}$ 正好抵掉 $\|B\|_{L^2_r}$ 上界的负幂。第二式测 $\psi^2$ 积分至 $R_k$，左边由 $\|Q_r(r)\|_{L^1_{v,x}}\le C$ 及 $\beta$ 有界给 $O(R_k)$。右边对散度分部，用 $d_xa=a(\zeta-\eta)$，得到
$M_j^2\le C_\rho+C(\sum_{i\ge j_0} c_i)(M_j+M_j^2)$，其中 $C$ 与 $\rho,j$ 无关。取 $j_0$ 大吸收。现在第一式可自零向上积分，每环付 $C c_i$ 的逐层 $L^2_{v,x}$ 代价。底端是光滑 $H_0=Q_0(K_0-\operatorname{div}_{\gamma_0}\xi)$，由 H25 的迹辨认或 H14 §1.2 的好列替换系数得到。于是 (9) 成立。


取角余标架 $e$，作径向平行搬运，$e(0)=e_0=e^{\lambda_0}I$。约定
$\nabla^\gamma e=\omega J e$，$J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$，平面星算子 $*_0(\alpha_1,\alpha_2)=(-\alpha_2,\alpha_1)$。由 (8)，沿每条线的 $|B|$ 积分尾一致趋零，所以 $e\to e_0$ 一致，$\|\partial_r e\|_{(R)}=o(1)$，$\|e-e_0\|_{(R)}=o(R)$。由 H18 §5.4 使用的精确式
\[
 \partial_r(\omega-*\zeta)=*a(2B\zeta-X\,d_x\log a)
\]
与 (9)，逐环积分后有
\[
 \omega=\omega_0+*_0(\zeta-\xi)+o_{L^2_{(R)}}(\sqrt R).        \tag{10}
\]
这里若先在正层作对称平方根余标架，把平行标架写成其旋转，旋角自零出发的积分一致趋零，故其角导在分布中趋零。对称平方根联络沿 $r\|\partial g(r)\|_2^2\to0$ 的列按系数替换有分布迹 $\omega_0$。上述微分式在分布中积分即给 (10)，也给出正层上的局部平方可积角弱导数。这一步不需要另一个方向的标架。

令 $A=e^{-\lambda_0}(e-e_0)$，$Z=(\operatorname{tr}A)I-A$。按 H18 §5.4 的外微分公式，有
\[
 \partial_j Z^j{}_i=-(\zeta-\xi)_i+o_{L^2_{(R)}}(\sqrt R).
\]
具体两个分量是 $\partial_1 A^2{}_2-\partial_2 A^2{}_1$ 和
$-\partial_1 A^1{}_2+\partial_2 A^1{}_1$。代入 $d e=\omega\wedge J e$ 给 $*_0(\omega-\omega_0)$ 加 $O(|A|(1+|\omega|))$。所以
\[
        W=-Z-\chi I,\qquad
        \operatorname{div}_{\rm eucl} W=\eta-\nu+o_{L^2_{(R)}}(\sqrt R),
 \quad \|W\|_{(R)}=o(R),\quad \|\partial_rW\|_{(R)}=o(1).    \tag{11}
\]

### 2.2 一个复势和一条实标量约束

用平面一形式 $\alpha\longleftrightarrow \alpha_1+i\alpha_2$，记
$D=\partial_1+i\partial_2$，$\bar D=\partial_1-i\partial_2$。以稍大盘的光滑截断 $\psi=1$ 于工作盘，取
\[
    u=D^{-1}\operatorname{div}_{\rm eucl}(\psi W),\qquad
    m=2\Re u+\chi .
\]
这里右边的两个实散度分量以复数表示。$u$ 是整个平面上的零阶乘子输出。于是
\[
 \begin{split}
    D u&=\eta-\nu+o_{L^2_{(R)}}(\sqrt R) \quad\text{在工作盘内},\\
    \|u\|_{(R)}&=o(R),\qquad \|\partial_r u\|_{(R)}=o(1),\qquad
             \|d_xu\|_{(R)}\le C\sqrt R .
 \end{split}                                                  \tag{12}
\]
第二行可在全平面使用，最末式由 $\|d_xu\|_2=\|Du\|_2$ 取得。$m$ 在工作盘也有第二行的界。$u$ 不要求一致有界。

以下固定非负 $\varphi(r/R)$，支于 $(1/4,2)$ 并在 $[1/2,1]$ 等一。写 $\int_R$ 为带该截断的积分，仅在严格内盘使用。若测试函数 $F$ 角向紧支，并有
\[
   \|F\|_\infty\le C_F,\qquad\|F\|_{(2R)}=o(R),\quad
   \|\partial_r F\|_{(2R)}=o(1),\quad \|d_xF\|_{(2R)}\le C_F\sqrt R,
                                                               \tag{13}
\]
则
\[
               \int_R F|\eta|^2=-\int_R d_xF\cdot d_x m+o(R).  \tag{14}
\]
此后无下标长度及内积均指平面欧氏。证明用
\[
  Q|\eta|_\gamma^2= H+\operatorname{div}_x[Q(\zeta+\eta)^\sharp]
                     -\partial_r(QY/a)-(\partial_r\log a)QY/a.
\]
(9) 给 $H$ 的贡献为 $o(R)$，径向项用 $\|Y\|_{(2R)}\le CR$ 与 (13) 分部，仍为 $o(R)$，包括径向截断项。角散度中 $Q\gamma^{-1}$ 可换成 $I$。最后
$\operatorname{div}_{\rm eucl}(2\eta+d_x\log a)=
 \Delta m+\operatorname{div}_{\rm eucl}(2\nu+d_x\log a_0)+
 \operatorname{div}_{\rm eucl}o_{L^2_{(2R)}}(\sqrt R)$，
因 $\Re(\bar D D u)=\Delta\Re u$。光滑项按 (13) 消失。证毕。


### 2.3 重启接续与复积分因子

11:06:32 UTC，按重启后派单接上 §2.2。原文保留，11:00:53–11:05:16 为全组暂停，新截止 11:33:34，前席最后落盘至接续之间不自报研究时长。以下继续证 D96。

对任意复数值 $Z$ 满足 (13)，有
\[
  \int_R \eta\big\{D Z-(\eta+2D\chi) Z\big\}=o(R).             \tag{15}
\]
这里的一形式用上文的复数表示，相乘不取共轭。先核对系数。取在余标架 $e$ 中为
$\left(\begin{smallmatrix}t_1&t_2\\t_2&-t_1\end{smallmatrix}\right)$
的无迹对称测试，$t=t_1+i t_2=\overline Z$。由 $\nabla e=\omega J e$，此时张量的协变导在同一标架中为
$dt-2i\omega t$，因协变导作用到两余指标给矩阵项 $-\omega[J,t]$。其散度在共形极限的主式是
$e^{-\lambda_0}(\bar D t-2i\overline\omega\, t)$，这里 $\overline\omega$ 是角一形式坐标分量的复共轭。用密度 $Q$ 测试 (6) 前的原张量方程，右端先对角导数作协变分部。曲率项消失；取反号后得到
\[
 \Re\int_R\{\eta(DZ+2i\omega Z)+\eta^2 Z\}=o(R).
\]
确实余标架和密度的无导系数换成极限由一致连续性及 (9)(10)(13) 支付，两个逆标架的共形因子与 $Q_0$ 抵消。左端径向分部的截断项及测试导数项由
$C\|P\|_{(2R)}(R^{-1}\|Z\|_{(2R)}+\|\partial_rZ\|_{(2R)})=o(R)$
控制，径向联络及系数导数项用 $\|\partial g\|_{(2R)}=o(1)$，$\|Z\|_\infty\le C_Z$。所有分部只在正层紧环上作，弱导数测试可先逼近。由 (10)，$\omega=i(\eta+D\chi)$ 加光滑项和 $o_{L^2}(\sqrt R)$，光滑项乘 $Z$ 可忽略。把 $Z$ 也换成 $iZ$ 即得 (15)。

记 $\rho$ 为内盘非负光滑截断。(14) 立即给两种大值估计，以下说在内盘上均允许更大一点的 $\rho$。
* 对任意固定 $h>0$，
\[
      \int_{R,\ \Re u>h}\rho |\eta|^2=o_h(R).                  \tag{16}
\]
用 $F=\rho b(m)$，$b$ 单调非降，在 $m\le0$ 为零，在 $m\ge h$ 为一。右边主项 $-\rho b'(m)|d_xm|^2$ 非正，余项 $o(R)$，且 $\chi=o(1)$ 一致。
* 若 $V$ 满足 (13) 的三个范数条件中除一致有界外的所有条件（即小 $L^2$、小径向导数和有界归一角导数），则对固定 $M\ge1$，
\[
  \limsup_{R\downarrow0}R^{-1}\!
       \int_{R,\ |V|\ge M}\rho |\eta|^2\le C_V/M.             \tag{17}
\]
取 $F=\rho b_0(|V|/M)$，$b_0$ 非负、在 $[0,1/2]$ 取零、在 $[1,\infty)$ 取一，应用 (14) 和 Schwarz。特别 $V=u$ 可用。界中常数独立于 $M$。

取复函数 $E(u)=\exp(u)$ 于 $\Re u\le1$，光滑截断为 $\Re u\ge2$ 时零。它和一阶导数有界。置
\[
           V=D^{-1}\bar D\,[\,\psi_1(\overline {E(u)}-1)\,],
\]
$\psi_1$ 是支于 (12) 工作盘、在 $\rho$ 附近为一的角截断。它是零阶乘子作用于 $L^2$，由 (12) 及复合函数链式法则，$V$ 可用 (17)。令 $V_M=V b_1(|V|/M)$，$b_1$ 在 $[0,1]$ 取一、在 $[2,\infty)$ 取零，介于二者之间。测试
\[
                        Z=\rho \exp(2\chi) E(u) V_M .
\]
对固定 $M$ 这是 (13) 许可的测试。在 $\Re u\le1$ 处，$DE=E\,Du$，$Du-\eta$ 的小误差及光滑 $-\nu$ 与有界且小 $L^2$ 的 $V_M$ 配对后，乘 $\eta$ 积分为 $o_M(R)$。在 $\Re u>1$ 处，导数及二次项的误差全由 (16) 及 Schwarz 给 $o_M(R)$。$\rho$ 的导数项同样消失。因此
\[
            \int_R \rho e^{2\chi} E \eta D V_M=o_M(R).
\]
把 $D V_M$ 换成 $D V$，用 (17) 及 $\|d_xV\|_{(2R)}=O(\sqrt R)$，归一化后的极限上界至多 $C/\sqrt M$。取 $M\to\infty$，再在 $\rho$ 的支集上用 $D V=\bar D \bar E$ 及 (16)，得到
\[
                  \int_R \rho |E|^2\, \eta(\bar\eta-\bar\nu)=o(R).
\]
此处 $e^{2\chi}$ 与一之差一致趋零。因 $\eta$ 有径向归一弱迹 $\nu$，$E-1$ 有小 $L^2$ 模且一致有界，亦有 $\int_R\rho |E|^2|\eta-\nu|^2=o(R)$。在 $|\Re u|\le M$、$\Re u\le1$ 上此权至少 $e^{-2M}$，其余区域用 (16)(17) 及 $\nu$ 光滑控制。先令 $R\downarrow0$ 再令 $M\to\infty$，即得无权强收敛。逐环相加给 $\Lambda=0$，由 H25 与 H20 得出 D96。证毕。

此处积分因子中的 $2\chi$ 和复指数的正号均取决于 (15)。若只把 $D\eta-\eta^2$ 当作普通平面微分式，会少掉两倍角余标架联络，(16) 就不再控制所需的指数尾。

## 3. 以整段的面积损失替代逐环平方根求和

**命题 D97。** D96 的 (8) 可另换为
\[
 d_j=2^{-j}+\sup_{r\le 2^{-j},v,x}|Q(r,v,x)-Q_0(x)|,\qquad
                 \sum_{l\ge l_0}\sqrt{2^l d_{2^l}}<\infty . \tag{18}
\]
特别，沿径向面积的模 $O(|\log r|^{-1-\delta})$（任意 $\delta>0$）已足够。这里给的是 (8) 的另一个替代，不声称两个充分条件逻辑等价。

**证明。** 由 $X$ 单调、下有界及 $Q_r=aQX$，每条线上有
\[
                  \int_0^{R_j}s|B|^2ds\le C d_j .            \tag{19}
\]
直接对 $-s X_r$ 分部即可，$s X(s)\to0$ 由单调性及 $Q$ 的连续性成立。记 $U=|\zeta|+|\eta|$。把 §2.1 向下估计中 $R_k$ 到 $\rho$ 的各环按指标 $N\le i<2N$ 分组，$N=2^l$，最末组可不完整。每组由 (19) 和 Cauchy 得
\[
  \left\|\int_{\text{组}}|B|\,\psi U\,ds\right\|_{L^2_{v,x}}
     \le C\sqrt{d_N}\left(\int_{\text{组}}\psi^2 U^2\,\frac{ds}{s}dv\,dx\right)^{1/2}
     \le C\sqrt{N d_N}\,M_j
\]
对 $k\le j$ 成立，$\psi$ 可取非负。对 $r<R_k$ 至 $R_k$ 的余段不用逐环，直接
\[
   \int_0^{R_k}\!\left|\int_r^{R_k}|B|\psi U\,ds\right|^2 dr
      \le C d_k\int_0^{R_k}\!\!\int_r^{R_k}\psi^2 U^2\frac{ds}{s}dr
      =C d_k\int_0^{R_k}\psi^2 U^2ds .
\]
故 (9) 的吸收仍成立。向上恢复 $G$ 时用相同的完整分组，各组代价 $C\sqrt{N d_N}$。又 $\int_{\rm 组}|B|ds\le C\sqrt{N d_N}$ 一致，故径向平行余架仍可从零起算且一致收敛，(10) 的源也逐组满足相同平方模界。余下直接由 §2.2–§2.3 得证。这个改进利用了同一径线上总的 $\int s|B|^2$ 很小，先对整组求和才取统一上界。


## 4. 一侧面积模下，去掉所有端面资料条件

**命题 D98。** 在 H5 的原弱管，仅加 (8) 或 (18)。$a_0,\gamma_0$ 都只要求原来的正连续性，不预给 $d_0$，也不要求共形坐标。则
\[
 \begin{split}
 &d_x\log a_0\in L^2_{v,x},\qquad
    \eta\to\nu(x),\quad \zeta\to\xi=\nu+d_x\log a_0
                       \quad\text{径向平均强 }L^2,\\
 &\beta(R)/R\to d_0=a_0\gamma_0^{-1}(\xi+\nu)
                        \quad\text{逐层强 }L^2 .
 \end{split}                                                     \tag{20}
\]
此外存在连续的极限正交余标架 $e_0$，有角外微分 $d_x e_0\in L^2_{v,x}$。该性质不等于 $e_0$ 的每个角导数均平方可积。在该标架中有 $\omega_0\in L^2$，$d_x e_0=\omega_0\wedge J e_0$，角曲率密度 $Q_0K_0=d_x\omega_0$ 按 $dx^1\wedge dx^2$ 识别。最后一个符号取 §2 的 $\nabla e=\omega Je$ 约定，例子 $e=e^\lambda I$ 给 $\omega=-*d\lambda$。并且 $\mathcal F/a_0$ 独立于相位（作为测度，等于 $dv$ 乘一个角测度），$\Lambda=0$。

**证明。** 此处只取 [H28](R2-H.md) 的弱迹和 H5 的基础估计。§2.1 从正层向下控制 $\|\zeta\|_{(R)}\le C\sqrt R$ 只用正层光滑性，D97 的变式也如此。因此 $d_x\log a$ 有平均弱 $L^2$ 迹 $d_x\log a_0$，与 $\zeta-\eta$ 的弱迹一致。这里及下文弱收敛亦可用 $r=Rs$ 在 $1/4<s<2$ 上理解，沿 $r\to0$ 的分布迹及统一环平方界给该版本。

这次从固定正层上的光滑余标架出发，沿 $r$ 平行搬运至零。由 (8) 或 (18) 和 (19) 有 $\int_0^R|B|ds=o(1)$ 一致，故 $e\to e_0$ 一致，$e_0$ 连续且可依赖 $v$。在正层上始终是光滑标架。按 (10) 前的微分式，$\omega-*\zeta$ 逐层强 $L^2$ 收敛至某个 $L^2$ 量 $A_0$，因为每组积分的范数代价可和。于是 $\omega$ 有平均弱迹 $\omega_0=A_0+*_0\xi$，并且
\[
     \omega=\omega_0+*_0(\zeta-\xi)+o_{L^2_{(R)}}(\sqrt R).     \tag{21}
\]
在 $d_x e=\omega\wedge J e$ 及 $QK=d_x\omega$ 取径向平均极限，得到上面两条外微分式，曲率密度与 H28 相合，因为正层表达一致且有分布迹。(9) 的 $H_0$ 此时为
$Q_0K_0-\operatorname{div}_x(Q_0\gamma_0^{-1}\xi)$，是一个固定 $L^2$ 场的角散度。故对 (13) 的任一测试，仍有 $\int_R F H_0=o(R)$，只需把 $d_x F(Rs)$ 在固定环上弱收到零。这一步无需将 $H_0$ 认成函数。与上面相同，凡有固定的 $L^2_{v,x}$ 场替代 §2 的光滑项，若要控制其与 $\eta F$ 的配对，用 $F(Rs)\to0$ 于测度、$F$ 一致有界及固定场的平方可积性即可。与 $d_xF$ 配对则用弱收敛。

### 4.1 局部冻结和统一误差

固定 $0<\delta<1$。将严格内片的相位角标分成有限个小盒，固定倍率扩大后重叠数统一有界。对每盒作固定保向角线性变换使该盒中心 $e_0=I$，扩大盒上 $|e_0-I|+|\gamma_0-I|\le\delta$。变换及逆一致有界，不依赖 $\delta$。可在相位上也分割，因为所测两条方程均不对测试作相位微分。以下所有误差的总量先对固定分割取 $R\downarrow0$，再让 $\delta\downarrow0$。记 $O_\Sigma(\delta)$ 表示各盒归一化误差的绝对值之和上极限至多 $C\delta$；若是 $L^2$ 模则取平方和开根，积分用 $dr/R$。

在各盒以 $A=e-e_0,\ Z=(\operatorname{tr}A)I-A$ 代替 §2 的矩阵，仍置 $W=-Z-\chi I$。由
\[
           d_x A=(\omega-\omega_0)\wedge J e_0
                                 +\omega\wedge J(e-e_0)
\]
和 (21)，换 $e_0,*_0$ 为欧氏值后，
$\operatorname{div}_{\rm eucl}W=\eta-\nu+O_\Sigma(\delta)$
于归一化 $L^2$。没有出现 $\partial_x\gamma_0$。在每个盒的扩大部上截断作 (12) 的 $u$。仍有 $\|u\|_{(2R)}=o_\delta(R),\|\partial_r u\|_{(2R)}=o_\delta(1)$，各盒 $\|d_xu\|_{(2R)}/\sqrt R$ 的平方和一致有界，且在工作区
\[
                   D u=\eta-\nu+O_\Sigma(\delta).             \tag{22}
\]
作用到截断的角导数乘 $W$ 是 $o_\delta(R)$，可先忽略。小盒内的 $\chi$ 依然是原 $\log(a/a_0)$，无坐标系数。

(14)(15) 在每盒的相应内区成立，积分除 $R$ 后余项为 $O_\Sigma(\delta)$。这里要求相应整族测试的统一上界及归一化角梯度的平方和上界均独立于 $\delta$，允许依赖固定的截断高度。核算时，在 (14) 只需冻结 $Q\gamma^{-1}$ 并代入 (22)；在 (15) 只需冻结余标架、无导系数及 (21) 的 $*_0$。所有这些误差只乘归一化 $L^2$ 量的两两乘积，故可按有限重叠及 Schwarz 求和。固定 $L^2$ 项按本节第一段后的说明消去。若有固定光滑截断的角导数，因先取 $R\downarrow0$，乘 $o_\delta(R)$ 的测试本身时仍趋零。各盒平面积分与原坐标积分之间有统一正的换元上下界，应用两式时始终使用各自的局部线性坐标。

### 4.2 消去全部集中

取各盒 $0\le\rho_i\le1$ 在原小盒上等一，支于 (22) 的内区，尚有几层扩大余量。用稍大截断，按 (16)(17) 得
\[
 \begin{split}
 \limsup_{R\to0}\sum_i R^{-1}\int_{R,\ \Re u_i>1}\rho_i|\eta|^2
                 &\le C\delta,\\
 \limsup_{R\to0}\sum_i R^{-1}\int_{R,\ |V_i|\ge M}\rho_i|\eta|^2
                 &\le C/M+C\delta .
 \end{split}
\]
第二式可取 $V_i=u_i$，也可取 §2.3 的 $D^{-1}\bar D[\psi_1(\bar E-1)]$。两者均有统一的归一化角导数平方和，故常数独立于 $\delta,M\ge1$（$\delta$ 在 $(0,1)$）。取 §2.3 的测试 $Z_i=\rho_i e^{2\chi}E(u_i)V_{i,M}$，同样有此界但常数可依赖 $M$。完全按 (15) 之后的分解，(22) 的误差与 $\Re u_i>1$ 上的误差分别在求和后至多 $C_M\delta$ 和 $C_M\sqrt\delta$。去掉 $V_{i,M}$ 的截断代价至多 $C(M^{-1}+\delta)^{1/2}$。因此
\[
 \limsup_{R\to0}\sum_i R^{-1}
   \int_R \rho_i |E(u_i)|^2 |\eta-\nu|^2
       \le C_M\sqrt\delta+C(M^{-1}+\delta)^{1/2}.
\]
为去权另取固定 $N>1$。在 $-N\le\Re u_i\le1$ 上右端只需乘 $e^{2N}$，其余区域的无权代价至多 $C/N+C\delta$，其中固定 $\nu$ 的代价在每个固定分割下趋零。覆盖目标内片后依次令 $\delta\downarrow0,\ M\to\infty,\ N\to\infty$。这给 $\eta$ 的强平均迹。

H28 现在给 $\Lambda=0$，且 $\mathcal F/a_0$ 为与相位无关的测度。按 H22 §9.1 保留 $aH$ 的整体取极限，因 $H_0$ 为固定 $L^2$ 场的散度而 $d_xa_0\in L^2$，有
\[
 \begin{split}
 \lim {\rm av}_R aQ|\zeta|_\gamma^2&=a_0 H_0+\mathcal F+\operatorname{div}_xG_0,\\
 \lim {\rm av}_R Q|\eta|_\gamma^2&=\bar H_0+\mathcal F/a_0 .
 \end{split}
\]
第二式的 $\bar H_0$ 既为测度又为 $L^2$ 场的散度。用角卷积逼近 $a_0$，可按任一解释乘 $a_0$。由 $G_0=a_0Q_0\gamma_0^{-1}(\xi+\nu)$，两式相减（第二式先乘 $a_0$）恰为 $a_0Q_0(|\xi|_{\gamma_0}^2-|\nu|_{\gamma_0}^2)$。故 $\zeta$ 同样强收敛，积分 $\beta_r=a\gamma^{-1}(\zeta+\eta)$ 即证 (20)。证毕。

这给 H27 所留的任意连续角面分支一条充分条件，并去掉另一个流的面积模。它并未单由 (20) 推出低正则端面上的 Killing 结论。需有可用的双支参照资料（如 D96），或另证低正则刚性。


## 5. 从相反的一族流入手

**命题 D99。** 在 H5 原管，令 $n=\partial_v+\beta-\kappa r\partial_r$。取 $a_0$ 联合光滑，$\gamma_0$ 可只连续，$d_0$ 无预设。置
\[
 t=n\log(a/a_0),\qquad
          \|t\|_{(R)}\,\|B\|_{(R)}=o(R).                     \tag{23}
\]
给一个便用的更强条件，即 $\|t\|_{(R)}=O(R)$，其中 $\|B\|_{(R)}=o(1)$ 为原管条件。对 $n$ 的每条轨道用深度 $s$ 作参数，在稍大角片要求
\[
 c_j'=\sup_{\text{轨道}}
    \left(\int_{2^{-j-1}}^{2^{-j}} |P|^2\,\frac{ds}{s}\right)^{1/2},
                       \qquad \sum c_j'<\infty.             \tag{24}
\]
那么仍有 (20)、$\Lambda=0$。**不要求径向面积模**。若 $\gamma_0,d_0$ 也光滑，接 H20、H29 可作泛型排除。

(24) 可由 $n$ 走一单位的实际角面积比 $\mathcal J_1$ 满足
$\sum_j\sqrt{\sup_{r\in I_j}|\log\mathcal J_1|}<\infty$
推出，推法见 H18 §5.1，关于 $Y$ 和 $P$ 的部分未用径向面积。也可直接把 (24) 放宽为
\[
 h_j=\sup_{\text{轨道}}\int_{0}^{2^{-j}} |P|^2\,\frac{ds}{s},
                \qquad \sum_l\sqrt{2^l h_{2^l}}<\infty .      \tag{25}
\]
直接按 §3 分组即可。以下证明中在原图使用 $dr\,dv\,dx$，换图后局部用 $dr\,dw\,dz$，两密度一致等价。

### 5.1 先在原图证明两平方缺陷相等

对两条交叉聚焦式中含 $Q_r$ 者除以 $a$，用固定光滑紧支角相位测试，从零积分至 $R$，取平均。精确地，
\[
   Q|\zeta|_\gamma^2
    = H-(\mathscr T-\kappa)(QX)-QX\,n\log a,\quad
   \mathscr T f=\partial_v f+\operatorname{div}_x(\beta f)
                                           -\kappa r\partial_r f .
\]
$H$ 有分布迹，$X\to X_0$ 于逐层 $L^1$，$(\mathscr T-\kappa)$ 中径向项是 $-\kappa\partial_r(r\,\cdot)$。最后一项的 $QX\,t$ 由 (23) 消失，剩下是 $Q_0X_0\partial_v\log a_0$。H28 给 $G_0=a_0Q_0\gamma_0^{-1}(\xi+\nu)$，其中 $\xi=\nu+d_x\log a_0$。故
\[
 \begin{split}
 \lim {\rm av}_R Q|\zeta|_\gamma^2
   &=H_0+a_0^{-1}(\kappa-\partial_v)(a_0 Q_0 X_0)
     =H_0+a_0^{-1}(\mathcal F+\operatorname{div}_xG_0),\\
 \lim {\rm av}_R Q|\eta|_\gamma^2
   &=\bar H_0+\mathcal F/a_0 .
 \end{split}
\]
相减正好是 $Q_0(|\xi|_{\gamma_0}^2-|\nu|_{\gamma_0}^2)$。第一式也先给 $\|\zeta\|_{(R)}=O(\sqrt R)$，故两平方的缺陷都为 $\Lambda$。只须证明 $\zeta$ 强平均收敛。此步只用 (23)，未用 (24)。

### 5.2 交换零方向而不假定换图保留整个 $W^{1,2}$

取相位
$w=-v-\kappa^{-1}\log r$（按周期），$z$ 为沿 $n$ 固定的角标，在一正层 $r_*$ 上取值。写
$x=F_r(w,z)$，因而 $F_r$ 是从 $r_*$ 到 $r$ 的 $n$ 角流。依 H5 可在稍小角片上全程使用。由 (24)，$\int_0^R|P|\,ds/s=o(1)$ 在每条轨道上一致成立（(25) 时按整组处理）。角流对初末度量的长度畸变及其逆一致有界，故各 $F_r$ 局部双 Lipschitz 常数一致。$F_r\to F_0$ 一致，且
\[
                      D_z F_r\to D_z F_0\quad\text{强 }L^2_{w,z}. \tag{26}
\]
事实上对两个小正层间的角流，长度畸变相对恒等趋零，角位移统一趋零；由 $\gamma_0$ 连续和相位不变，相对于初点 $\gamma_0$ 的长度畸变也一致趋零。展开 $|Df-I|_{\gamma_0}^2=|Df|_{\gamma_0}^2+2-2\operatorname{tr} Df$ 并用分布收敛，得相对角流的微分趋恒等于 $L^2$。用双向有界换元与复合即有 (26)。

撇号表示换图的量，横截面张量均按 $F_r$ 反拉。由 $dv=-dw-dr/(\kappa r)$ 及 $n z=0$，新度量仍是同型，$a'=a\circ F_r$（相位替换省略），
\[
 \begin{split}
 L'=-n/(\kappa r a),\qquad &n'=-\kappa r aL,\\
 B'=-P/(\kappa r a),\qquad &P'=-\kappa r a B,\qquad
        \zeta'=-\eta,\quad \eta'=-\zeta .
 \end{split}
\]
最后一对由 $g(\nabla_A L,n)=-\zeta_A$ 及交换时的因子 $1/a$ 直接得到。所有等式只在正层使用。$\gamma'=F_r^*\gamma$ 有统一连续极限，因为沿新径向的对数长度变化由 $\int |P|\,ds/s$ 一致控制。$B'\in L^2$：原 $q=-Y/(ar)$ 满足 $nq=|P|^2/(ar)$，按初标签 $w,z$ 积分，末层 $q$ 的 $L^1$ 经有界换元仍统一有界。因此 $\int |P|^2 ds/s^2$ 可积于初标签。又
\[
 \|P'\|_{(R)}\le CR\|B\|_{(R)}=o(R),\quad
 \|\zeta'\|_{(R)}+\|\eta'\|_{(R)}\le C\sqrt R .
\]
注意 $a'$ 本身可以没有零端连续迹，也不能把 $\partial_r a'$ 当成平方可积。

### 5.3 余标架和相位漂移的低阶项

由 §4 以正层开始平行搬运，$e'\to e'_0$ 一致，$\omega'-*'\zeta'$ 有逐层强 $L^2_{w,z}$ 极限，$H'=H'_0+\operatorname{div}_z G'$ 且 $\|G'\|_{(R)}=o(\sqrt R)$；这里直接积分 (9)(10) 前的微分式，(24) 或 (25) 正是作用在 $B'$ 上的一侧条件，$\sigma'=\zeta'-\eta'$ 已有平均 $L^2$ 界。由 (26)，$\zeta'$ 在归一化环上有弱迹 $\xi'=-F_0^*\nu$。说明换元的细节：在反拉配对中，角流及逆流一致收敛、微分和逆微分经换元强 $L^2$ 收敛到极限值，逆的断言可先以连续函数逼近固定极限微分，再用一致有界换元；行列式同理。故测任意固定光滑测试时可用 $F_0$ 替代 $F_r$。剩下 $w=-v-\kappa^{-1}\log R-\kappa^{-1}\log s$，沿任一相位平移收敛的子列用 H28 的归一环弱迹，因 $\nu$ 不依赖 $v$，所得极限相同。故 (21) 和 $H'_0$ 为固定 $L^2$ 场散度的结论仍成立。

取 $\chi'=\log(a/a_0)\circ F_r$，这里相位按上式替换。则
\[
 \|\chi'\|_{(R)}=o(R),\qquad
 \partial_r \chi'=-t/(\kappa r),\qquad
 \eta'=\zeta'-d_z\chi'-S_r,\qquad S_r=F_r^*(d_x\log a_0(v,\cdot)).
\]
$S_r$ 一致有界，且在 $r=Rs$ 的归一化固定环上为 $L^2$ 预紧族，由 (26)、$a_0$ 光滑及相位平移紧性立即得到。因此在 (22) 换图版，取
\[
          W'=-Z'_{\rm frame}-\chi' I,\qquad
          \nu'_R=\xi'-S_{Rs}
\]
便有 $D u'=\eta'-\nu'_R+O_\Sigma(\delta)$，且 $\eta'-\nu'_R$ 弱趋零。这里 $Z'_{\rm frame}$ 指 §4 的伴随矩阵。$\nu'_R$ 虽非固定，预紧性足以替代每处与固定 $L^2$ 项的配对。

### 5.4 径向测试误差的计数

(14)(15) 的证明只在支于 $R/4<r<2R$ 的环上使用径向导数。在此环中，$\partial_r\chi'$ 的 $L^2$ 模至多 $C\|t\|_{(2R)}/R$。由 (22) 所用的零阶乘子构造和链式法则，固定分割及固定的高度截断时，$u',m',E',V'$ 以及全部测试的径向导数都至多
\[
     o_\delta(1)+C_{\delta,M}\|t\|_{(2R)}/R
\]
于此环 $L^2$；$E'$ 的小模指 $E'-1$。另外 $\partial_r\log a'$ 多出 $-(n\log a_0)/(\kappa r)$，在该环上 $L^2$ 至多 $C/\sqrt R$，**不能直接乘 $P'$ 作小量估计**。但这项只乘原测试本身和 $P'$ 或 $Y'$，逐点系数至多 $C/R$，而原测试的 $L^2$ 模 $o_\delta(R)$，故积分仍为 $o_{\delta,M}(R)$。含上述径向导数的其它各项及 $t/r$ 部分乘上 $\|P'\|_{(2R)}$ 后由 (23) 得 $o_{\delta,M}(R)$。于是 (14)(15) 在小盒上的全部估计保持，$S_r$ 的出现正如原 $d_x\log a_0$，按预紧性处理。所有这些操作均在正层紧环上，没有对 $\partial_r a'$ 单独取至零的积分。

由 §4.2 得 $\eta'-\nu'_R\to0$ 强于固定归一化环上的 $L^2$。换元和 (26) 把这改写为原 $\zeta-\xi$ 的强平均迹。由 §5.1 同一缺陷，$\eta$ 也强收敛，遂得 (20)。证毕。

(23) 本身是混合小量，原 $W^{1,2}$ 仅给两因子均趋零，未保证有乘积相对 $R$ 的速率。交换零方向后即便 $\gamma'$ 有连续界面，$a'$ 仍可不停经过所有相位；故本节并未推出原题任意弱延拓在该交换下保留所需正则。


## 6. 反向流中不控制 lapse 沿流导数。以角导数的平方缺陷定量控制挠率

**命题 D100。** 在 H5 周期弱管，仅加 (24) 或 (25)，以及
\[
   \sigma=d_x\log a,\qquad \|\sigma\|_{(R)}\le C\sqrt R .
                                                               \tag{27}
\]
$a_0,\gamma_0$ 连续即可。无 (23)，无径向面积模。则 $\sigma_0=d_x\log a_0\in L^2_{v,x}$。取任意趋零序列使下列测度局部弱收敛，
\[
    \Sigma_R=\frac1R\int_{R/4}^{2R}
           Q|\sigma-\sigma_0|_\gamma^2\,dr\,dv\,dx
            \ \rightharpoonup\ \Sigma .
\]
在每个严格内片上有测度不等式
\[
                 (p_x)_*\Lambda\ \le\ C (p_x)_*\Sigma .         \tag{28}
\]
其中 $p_x$ 是忘掉相位的投影，$C$ 只需局部统一的常数，不依赖序列。因此只要 (27) 下某一列扩大环的 $\Sigma_R$ 在一角盘趋零，即有该盘 $\Lambda=0$。若 $\sigma$ 有强平均迹，还得完整的 (20)。若 $\gamma_0,a_0,d_0$ 光滑，(28) 右边的任一局部有界密度已由 H28 §16 和 H20 给内侧 Killing，继而在原 $X$ 的剩余集上排除。与 H36 的 (23) 不同，这里不要求 $\log(a(R)/a_0)/R$ 的角投影下界。

### 6.1 只对不含 lapse 的角势作径向微分

(27) 和 $a\to a_0$ 直接给 $\sigma_0$ 及其弱迹。用 §5.2 交换，$B'$ 可积平方，$\|P'\|_{(R)}=o(R)$，$\|\eta'\|_{(R)}+\|\zeta'\|_{(R)}=O(\sqrt R)$ 由 (27) 和 H5；不再用 §5.1。§5.3 的 $\omega'$ 和 $H'$ 估计仍成立。以下暂略新图的撇号，令
\[
    A=\zeta'-\xi',\quad
    S_r=F_r^*(d_x\log a_0(v,\cdot)),\quad
    \Sigma_*=\sigma'-S_r,\qquad
    B_*=\eta'-(\xi'-S_r)=A-\Sigma_* .
\]
这里 $A$ 对应原 $\eta-\nu$ 的负反拉再加 $o_{L^2}(1)$（归一化环）。$S_{Rs}$ 仍为归一环 $L^2$ 预紧族。事实上先以光滑一形式逼近 $d_x\log a_0$ 于 $L^2_{v,x}$，误差由统一双向换元及 (26) 前的双 Lipschitz 界控制，其余同 §5.3。故 $\xi',\xi'-S_{Rs}$ 在所有后续分部中仅给预紧的低阶项。$\Sigma_*$ 是原 $\sigma-\sigma_0$ 的精确反拉。

在 §4 的每一冻结盒中取 $W=-Z_{\rm frame}$，**不加** $-\chi I$，$u=D^{-1}\operatorname{div}(\psi W)$。于是 $Du=A+O_\Sigma(\delta)$（此处 $O_\Sigma$ 仍是 §4 的求和误差记号），$u$ 的径向导数有 $o_\delta(1)$ 模。照 (21)(22) 证明，固定紧工作区以稍大区覆盖时，
\[
 \limsup_{R\downarrow0}\sum_i R^{-1}\int |d_z u_i|^2
    \le C\limsup_{R\downarrow0}R^{-1}
          \int_{\rm 稍大区}|A|^2 + o_{\delta\to0}(1).          \tag{29}
\]
两边径向都在 $R/4<r<2R$，角势在整平面算。因为外微分差在冻结后主项是 $\zeta'-\xi'$，其余乘固定极限场的误差为 $o_\delta(1)$，乘小系数的误差在最后令 $\delta\to0$ 时消去。

### 6.2 改变测试密度的两个相消

对 (13) 型的实测试 $F$ 和复测试 $Z$，有如下两式（每式在冻结盒求和意义下先取 $R\to0$ 再取 $\delta\to0$，误差绝对值之和除 $R$ 趋零）：
\[
 \begin{split}
 \int_R F|A|^2 &=-\int_R d_z F\cdot(2d_z p-\Sigma_*)+o(R),
                                  \qquad p=\Re u,\\
 \int_R (A-\Sigma_*)\,(DZ-AZ)&=o(R).
 \end{split}                                                     \tag{30}
\]
测试自身的 $L^2$ 模为 $o_\delta(R)$，径向导数 $o_\delta(1)$，角导数归一化平方和只需有界，可依赖固定高度。这里不对 $a'$ 作径向微分。取正光滑 $h(v,x)$ 近似 $a_0$ 于一致范数，记 $h'=h(v,F_r(w,z))$，$\alpha=a'/h'$。在
\[
 \partial_r(Q'Y')=a'\{H'+\operatorname{div}(Q'(\eta'+\zeta')^{\sharp})
                                  -Q'|\eta'|^2\}
\]
中用 $F/h'$ 测试。$H'$ 项为 $o(R)$，因 $H'_0$ 是固定 $L^2$ 场的散度，$\alpha F$ 一致有界、趋零于测度且角导数归一化有界。右边散度分部时
$d_z\alpha=\alpha(\sigma'-d_z\log h')$，故
$\sigma'\cdot(\eta'+\zeta')=|\zeta'|^2-|\eta'|^2$ 恰把平方改成 $|\zeta'|^2$。固定 $h$ 的角导数经反拉有界，径向导数仅 $C_h/r$，后者只乘 $F$ 本身及 $Y'$，无损。无迹方程用 §2.3 的标架，测试变成 $\alpha Z$。径向分部前 $a'^{-1}$ 与 $\alpha$ 抵消，仍仅导到 $1/h'$；角分部的 $D\alpha$ 在 (15) 中把 $\eta'+2\sigma'$ 变成 $\eta'+\sigma'=\zeta'$。此处 (15) 的连接项用 $\omega'=*'\zeta'$ 加预紧低阶项。两式余下的 $\alpha$ 都可令 $h\to a_0$ 后一致换为一，因只乘归一化有界的两两乘积。固定 $h$ 的导数误差在这之前各自已消失。减去预紧低阶项、再用 $Du=A+O_\Sigma(\delta)$ 即得 (30)。具体地 $2A$ 与 $d_zF$ 的配对只取其梯度部分 $2d_z p$，因 $D u$ 中另一个分量为旋转梯度。

### 6.3 定量吸收

取原角盘内相对紧开域 $U\Subset V$，先令 $U$ 的边界对 $(p_x)_*\Lambda$ 零测。记
$E=(p_x)_*\Lambda(\overline V)$，
$S=(p_x)_*\Sigma(\overline V)$。
在新图对 $F_0^{-1}(\bar U)$（含全相位）作 §4 的小盒分割，扩大盒落在 $F_0^{-1}(V)$ 内。$\int_R|A|^2/R$ 的总上界为 $CE$，内区的下界为 $c(p_x)_*\Lambda(U)$，而 $\int_R|\Sigma_*|^2/R$ 总上界为 $CS$。这由 (26)、一致位移、两向有界换元及 H28 的平方平均迹得到。H28 在一般光滑环权 $\varphi(r/R)$ 仍给同一极限乘 $\int\varphi$，对阶梯函数先作差再一致逼近即可。下界也可先取 $U$ 内紧域再逼近。各常数可独立于 $U,V$ 选取，因为先固定内外区域及截断再取极限。

以下所有积分均先按盒相加、除以 $R$，沿所取列取上极限再令 $\delta\downarrow0$，局部使用前述若干层截断。若 $S>E$ 则已有所需的内域界，故设 $S\le E$。用 (30) 第一式测试 $\rho b(p)$，其中 $b$ 单调非降、在 $p\le0$ 取零、$p\ge1$ 取一，配方
$-2|dp|^2+dp\cdot\Sigma_*\le|\Sigma_*|^2/8$
给 $\{p>1\}$ 的 $|A|^2$ 总代价至多 $CS$。用 (17) 的测试于 $u_i$ 及 §2.3 的 $V_i=D^{-1}\bar D[\psi_1(\bar E(u_i)-1)]$，由 (29) 二者的归一化角导数平方和均至多 $CE$。故各自大于 $M$ 处的 $|A|^2$ 总代价至多 $CE/M$。这里及下文 $E(u)$ 表示 §2 的截断复指数，与无自变量的测度质量 $E$ 区分。

在 (30) 第二式中取 $Z=\rho E(u)V_M$。把 $A-\Sigma_*$ 换成 $A$ 的代价至多 $CM\sqrt{ES}$，因为 $\|DZ-AZ\|_2$ 归一化平方和开根至多 $CM\sqrt E$。在 $p>1$ 处 $DE-AE$ 的误差也至多 $CM\sqrt{ES}$（乘 $A V_M$ 后积分）；其余区由 $Du=A+O_\Sigma(\delta)$ 相消。去掉 $V_M$ 的截断仍损 $CE/\sqrt M$，用 $D V=\bar D\bar E(u)$ 后得
\[
    \sum_i R^{-1}\int_R \rho_i |E(u_i)|^2 |A|^2
              \ \lesssim\ M\sqrt{ES}+ E/\sqrt M
\]
按上述上极限理解。再由 $|u_i|>N$ 的估计去权，得到
\[
   (p_x)_*\Lambda(U)\le
       C\{ E/N+S+ e^{2N}(M\sqrt{ES}+E/\sqrt M)\}.              \tag{31}
\]
先固定 $N$ 再固定 $M$ 足够大，可将两个纯 $E$ 项的系数和压到 $1/4$ 以下，混合项用 Young 再损 $E/4+C_*S$，故右边至多 $E/2+C_*S$。令 $V$ 收缩到 $\bar U$，先取对两测度边界均零的 $U$ 得 (28)，再由测度正则性推广。证毕。

本命题不需要 $n\log a$ 的收敛率。只要 (24) 或 (25) 下仍有真实平方缺陷，则相同角盘上任意趋零尺度都必须看到可比较的 lapse 角导数平方缺陷（或该归一化角能量本身无界）。(30) 不能直接把 $\Sigma_*$ 删除；它同时出现于标量及无迹式，只有 (28) 这类小量吸收得到控制。


## 7. 完全无面积模时的标量分解

本节只用 H5。固定晚起层 $r_*$，沿 $n$ 时间 $t\ge0$ 写
$r_t=r_*e^{-\kappa t}$、$v=w+t$、$x=F_t(w,z)$，$J_t$ 是该映射用初末角度量计算的角 Jacobian（非上一节的换相位记号）。缩小标签域后角流逆在所需的末内盘上都有定义，任意时长的角漂移有统一小上界。置
\[
       q=-Y/(ar),\quad q\ge-c_0,\qquad
       \mu=\mathcal F/(a_0 Q_0)+ c_0\,dv\,dx.
\]
因此 $\mu$ 是 $q+c_0$ 的全序逐层弱测度迹。$q$ 随 $n$ 单调非降，$J_t$ 满足 $\dot J_t=Y J_t$，$Y_+\le Cr$，$|Y|\le C$。

**命题 D101。** 无需任何面积、曲率和端面正则的附加条件。
1. 存在统一常数 $C$ 使
\[
 C^{-1}\,dv\otimes (p_x)_*\mu
               \le\mu\le C\,dv\otimes (p_x)_*\mu               \tag{32}
\]
于内盘。特别 $\gamma_0,a_0,d_0$ 光滑时，$\mu$、$\Lambda$ 对相位角标 Lebesgue 测度均绝对连续。此结论不只约束 $\Lambda$ 的角投影。
2. 有 $q_*(w,x)\in L^1_{\rm loc}$，对任意有界连续 $h$，
\[
  \|h(q(r_t,v,x))-h(q_*(v-t,x))\|_{L^1_{v,x}}\to0 .            \tag{33}
\]
在 $h$ 恒等时，(33) 成立当且仅当 $q(r)$ 在内片渐近一致可积，成立时 $q_*$ 与相位无关且就是 $\mathcal F/(a_0 Q_0)$ 的密度。一般情形，$\mu$ 同时支配 $q_*+c_0$ 的全部相位平移。

**证明。** 对任意 $0\le h\le\tau$（一相位周期），沿 $n$ 走 $h$，$q+c_0$ 不减，角 Jacobian 有统一正下界。测非负紧支连续函数，角位移一致趋零，故极限 $\mu$ 至少为其相位平移的固定正倍。对所有 $h$ 成立，亦可取补足一圈的反向平移，平均即证 (32)。光滑资料时 H28 §16 给 $(p_x)_*(a_0\Lambda)$ 有 $L^1$ 密度，且由 H25 的公式 $\mu$ 与 $\Lambda/Q_0$ 只差光滑密度，故第一点得证。

对第二点，先证极限角流的一个几乎处处性质。$F_t\to F_\infty$ 一致，$J_t\to J_\infty$ 逐点且有界，后者由 $Y_+$ 可积直接得。$F_\infty$ 在初标签上局部有平方可积角微分。事实上 H19 的相对奇异值界
\[
          |D_z F_t|^2\le C(1+r_* q(r_t,w+t,F_t)^+)J_t
\]
只用沿线二维光学比较（[R2-H §6 (30)](R2-H.md)），未用光滑极限角度量；H5 的逐层积分给统一 $L^2_{w,z}$ 界。此处不需要 H19 在等温坐标下的 $D F-I$ 速率。二维行列式在分布中的极限由一因子一致收敛、另一因子角弱 $L^2$ 收敛识别，分部也只在角变量作。用
$\det D_zF_t=J_t\,Q(r_*,w,z)/Q(r_t,w+t,F_t)$
及 $\gamma_0$ 相位不变，即有
\[
  \det D_z F_\infty=J_\infty\,Q(r_*,w,z)/Q_0(F_\infty)
               \quad\text{几乎处处}.
\]
在末内盘的紧支测试上，由有限时换元及支配收敛，
$(w,F_\infty)_*(\det D_z F_\infty\,dw\,dz)=dw\,dx$。
于是对几乎每个 $(w,x)$，在一个满初标签测度集合中恰有一条 $J_\infty>0$ 的原像。为说明最后一步，在几乎每个固定 $w$ 上，把 $W^{1,2}$ 映射按角最大函数有界的集合分成可数个 Lipschitz 片，丢掉零测例外。对互不相交的片分别用面积公式，所计正 Jacobian 原像的重数就是上面推前的密度，故等于一。即使零测例外本身的像很大也不算入。联合可测性也可直接用角最大函数和 Lebesgue 点给出 Borel 片，或用上述推前的条件测度，几乎每个纤维上唯一的有效原像使条件测度为单点质量。

初标签上的 $q_t=q(r_t,w+t,F_t)$ 单调有极限 $q_\infty$，由 Fatou 及逐层 $L^1$ 界，
\[
                 \int J_\infty(q_\infty+c_0)<\infty
\]
（只计 $J_\infty>0$）。沿刚得到的原像给出 $q_*(w,x)$。对有界连续 $h$，用连续函数 $b(w,x)$ 在末盘 $L^1$ 逼近 $h(q_*)$。比较 $h(q_t)$ 与 $b(w,F_t)$，以有限时 Jacobian 积分，支配收敛给极限正是末盘上的逼近误差。可用固定末盘截断避免边缘。故有 (33)。任一相位平移都能沿一列 $t\bmod\tau$ 实现，截断 $q+c_0$ 再去截断即得支配。若有一致可积性，则去截断得强 $L^1$，而全序弱极限只有一个，故所有平移均相同。反向由 $L^1$ 函数的平移族一致可积直接成立。证毕。

### 7.1 只看面积收缩指数即可去掉移动相位及全部集中

**命题 D102。** 对 H5 的弱管，若在小深度整条 $n$ 流上
\[
   J_t/J_u\le C e^{\kappa(u-t)}\quad(0\le t\le u),\qquad
   \liminf_{t\to\infty}e^{\kappa t}J_t=+\infty
                   \quad\text{对几乎每个初标签},              \tag{34}
\]
则 (33) 对恒等函数成立，$\mathcal F/a_0$ 和 $\Lambda$ 独立于相位，前者为 $L^1$ 密度。特别只须所有区间的收缩指数严格小于 $\kappa$，如 $Y\ge-\kappa+\epsilon$，$\epsilon>0$；甚至统一界 $J_t/J_u\le C e^{\kappa(u-t)}/(1+u-t)$ 也足够。这里取得的是 $q$ 无集中，未断言 $\Lambda=0$。

证明先排除丢掉正体积初标签。由逐层 $\int |Y|\le C r$、换元和 Fubini，
\[
   \int |J_\infty-J_t|\,dw\,dz
     \le \int_t^\infty\!\!\int J_s |Y(r_s,w+s,F_s)|\,dw\,dz\,ds
     \le C r_t .
\]
故在 $\{J_\infty=0\}$ 上 $e^{\kappa t}J_t$ 的积分一致有界，第二条件及 Fatou 使该集零测。几乎每条初线于是 $q_\infty$ 有限。对固定初线及任意 $t$，取 $u\ge t$ 使
$e^{\kappa(u-t)}=\max(1,r_t q_\infty^+)$。
则
\[
 J_u/J_\infty\le \exp(C q_\infty^+ r_u)\le C',\qquad
 q_t^+\le\min(q_\infty^+,C/r_t).
\]
结合 (34) 的第一条件，
$J_t(q_t+c_0)\le C''J_\infty(1+q_\infty^+)$，
右端可积。有限时换元和支配收敛即可一致去截断。D101 给所有结论，最后 $\Lambda$ 的相位不变用 H28 的恒等式。证毕。

这段从 [R6-H §4、§10 附近的 (33)](R6-H.md) 发展而来，去掉了末映射先验单射、小缩放曲率、光滑导数增长界等输入。只对有界函数的移动相位强收敛无额外输入；(34) 并未由原弱管假设自动得到。


### 7.2 角投影绝对连续时，临界指数本身也足够

**命题 D103。** 若 $(p_x)_*\mu$ 对角 Lebesgue 测度绝对连续，则 D102 中可删除 (34) 的第二条件。特别在 $\gamma_0,a_0,d_0$ 光滑的弱管中，只要求 $Y\ge-\kappa$ 即得 (33) 对恒等函数成立。另一例是 $G_0=0$ 且其余界面系数仅连续，此时由 H5 全周期积分和 $X_0\in L^1$ 即有投影绝对连续。所有说法在有留白的末内域使用。

**证明。** 由 (32)，$\mu$ 在全部标签上绝对连续。记 $B_0=\{J_\infty=0\}$。在 D101 证明的可数角 Lipschitz 片上，$B_0$ 的末像 $(w,F_\infty(w,z))$ 是三维零测。确实固定几乎每个 $w$ 用面积公式计其二维像，再用 Fubini，联合像可按解析集测量。剔除的初标签零测部分不影响任何有限时积分。由 D102 首个积分界，
\[
          \sup_t\int_{B_0} e^{\kappa t} J_t<\infty .
\]
(34) 第一条件使 $e^{\kappa t}J_t\le C e^{\kappa u}J_u$ 对一切 $u\ge t$ 成立。因此在 $B_0$ 上
\[
 \sup_t J_t(q_t+c_0)
   \le C'\sup_t e^{\kappa t}J_t
   \le C''\liminf_{u\to\infty}e^{\kappa u}J_u \in L^1
\]
由 Fatou。非负测度 $1_{B_0}(q_t+c_0)J_t\,Q(r_*,w,z)\,dw\,dz$ 现在沿任一时列均可取弱收敛子列，极限在初标签上仍被支于 $B_0$ 的固定可积函数控制。另取子列使 $t\bmod\tau$ 收敛。由 $F_t\to F_\infty$ 一致，将该极限推到末盘并作对应相位平移，它必同时满足两条性质：集中于上述三维零测集的平移像；由初测度是全非负测度的子测度，它被 $Q_0\mu$ 支配。因此只能为零。对末像在任一严格内盘的 $B_0$ 上，遂有
\[
           \int_{B_0,\ F_\infty\ \text{居内}}(q_t+c_0)J_t\to0 .
\]
对该固定初标签子集，$J_t$ 自身积分也趋零。用 $|Y|\le C r_t(q_t+c_0+1)$ 在 D102 的首个积分中重做一次，得该子集上 $\int J_t=o(r_t)$。但 (34) 第一条件取起时零即给 $J_t\ge C^{-1}e^{-\kappa t}$，故这部分初标签零测。余下各线照 D102 的支配估计。证毕。

这里利用了 $B_0$ 上整族加权密度有共同可积上界，不能由末像零测一步断言有限时推前的极限也奇异。临界以上的收缩没有从此论证排除。


## R9 停点

原席 10:24:15 接题、10:29:11 起本轮主攻，原稿保留至 §2.2。重启补位席 11:06:32 UTC 接至 §2.3，按 11:33:34 转轮安排，预定补位主攻 27 分 02 秒；D103 推导落盘后回显为 11:35:43 UTC，实际补位至该读数自然经过 29 分 11 秒，间隔全计，超出部分只算本轮收尾。没有额外补时或另开轮。指定 High Fast，未另核平台档位。

最强的强迹结果为 D98（单侧径向面积模，界面资料可仅连续）及 D100（相反流的面积条件和 lapse 角能量缺陷），无附加面积条件时为 D101 的相位支配和逐标签强截断分解。D103 把 D102 在光滑资料下的面积收缩门槛推到临界。依赖 H5、H28 和 H19 的二维光学比较，光滑资料的泛型结论另依赖 H20、H29。没有由一般物理回返获得这样的周期双零管，更没有给出一般弱出口的否定。下一步可检验 D101 的非一致可积部分在临界以上能否仍由绝对连续性排除，以及 (30) 中剩余的 $\Sigma_*$ 是否由另一方向的实方程压低。未作优先权或独立终审。
