# R3 D　从非仿射截面到一般内图的横向比较

UTC 2026-12-27 14:02:48 接席。题面与量词见 [R1 全局审视](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。只在物理侧使用真空。本文区分光学函数、仿射坐标、边界为常坐标面三个条件。

## 1　光学横截，任意 lapse，未压平的 Lipschitz 顶图

在物理侧取
\[
 g=2a\,dr\,dv+H\,dv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^Bdv),
 \quad a>0,\quad \mu=\sqrt{\det q}.
\]
$r>f(v,y)$ 光滑真空，至 Lipschitz 图 $f$ 连续非退化且 $W^{1,2}$。所有常数只在略放大的内紧柱及其上有余量的径深范围取。$N=a^{-1}\partial_r=\nabla v$ 过去向，$L=\partial_v-b^A\partial_A-HN/2$ 未来向。用下标 $h$ 表在 $r=h(v,y)$ 取值，$d$ 仅为角微分。设顶图几乎处处零，及
\[
             \partial_v\mu_f-\partial_A\{\mu_f(b_f^A+
                      a_f q_f^{AB} f_B)\}=0.                       \tag{1}
\]
不要求 $b_f=0$ 或 $f$ 有二阶导数。对每张内侧局部 Lipschitz 图 $h$，在 $v$ 固定的切口以与 $N$ 配对为一的未来零法向 $L_h^\perp$ 定义屏幕膨胀密度 $\Theta_h$。明写为
\[
\begin{split}
 \Theta_h={}&\partial_v\mu_h-\partial_A[\mu_h(b_h^A+
                                  a_h q_h^{AB} h_B)]\\
 &+(\partial_r\mu)_h
  [-h_v+b_h\cdot dh+\tfrac12a_h |dh|_{q_h}^2-H_h/(2a_h)] .
\end{split}                                                       \tag{2}
\]
前两项是复合后的导数。末行方括号在零图上消失。由 $E_A=\partial_A+a_h h_A N$，
$L_h^\perp=L-(a_hdh)^\sharp-|a_hdh|^2N/2$，对切口面积取变分即得 (2)。

**命题 1。** 取图 $R_j>f$，各自内局部 Lipschitz，无需共同斜率上界，且 $\Theta_{R_j}\ge0$，$R_j\to R_\infty$ 内局部一致。则
\[
   \sup_j\int_{I\times D}\frac{|d(R_j-f)|^2}{R_j-f}<\infty.       \tag{3}
\]
几乎每个 $v$ 上，连通角域内若极限有严格脱开点，接触集的角面积为零。若极限在接触紧集附近还有正幂次的消失上界，则接触集 $\mathcal H^1$ 为零。此处不假设在把 $a$ 归一或把 $f$ 压平后仍有 $W^{1,2}$ 图卡。

### 1.1　先在内区做仿射距离插值

省略 $j$，取
\[
 D=\int_f^R a(r,v,y)\,dr,\qquad \int_f^{h_\lambda}a\,dr=\lambda D,
 \qquad 0<\lambda<1.
\]
以下 $D$ 表长度，角盘改记 $B$。令 $m=\log\mu$，
$U=q^{-1}q_r/(2a)$，$\ell=\operatorname{tr}U$，$\omega_A=g(\nabla_{\partial_A}N,L)$。对任一切口有
\[
  (\Omega_h)_A=g(\nabla_{E_A}N,L_h^\perp)=\omega_A(h)-a_h U_A{}^B(h)h_B.
\]
本步目标为
\[
       \int_{I\times B}\!\int_0^1
            |\Omega_{h_\lambda}+d\log D|^2\,d\lambda\,dv\,dy\le C_{I,B}.
                                                                    \tag{4}
\]
直接使用 $h_\lambda$ 的二阶导数没有根据。先固定 $R$ 并以 $f+\delta$ 为下端，记 $D_\delta,h_{\lambda,\delta}$。$\delta$ 小于内紧柱上 $\min(R-f)/2$。正内区局部可按仿射参数 $\rho=\int_{r_0}^r a\,dr$ 改坐标，基点 $r_0$ 固定，$v,y$ 不变。这只在每个固定的正内层上使用。由 [R1-L §4 (8)](R1-L.md) 的切口变分，在此路径上
\[
  D_\delta^{-1}\partial_\lambda\Theta_h
  =\mu_h\{K_h-\operatorname{div}_{q_h}Z^\sharp-|Z|^2_{q_h}\},
  \quad Z=\Omega_h+d\log D_\delta,\quad h=h_{\lambda,\delta}.         \tag{5}
\]
这里 $K_h$ 是 $q_h$ 的 Gauss 曲率。光滑化两端高度后取极限可得对 Lipschitz 两端的积分式。事实上固定 $\delta$ 后全部位于内区，光滑逼近共同 Lipschitz，梯度在任意有限 $L^p$ 中强收敛，(2) 及右侧的一阶散度表达均可传递。

用固定光滑内支 $\phi^2$ 测试。对所有切口的 $\int \phi^2\mu_h K_h$ 有与斜率无关的界。由二维正交架的曲率一形式，每个需要控制的项为 $B(q_h)\partial_A(q_h)$ 与光滑测试的配对。对任一分量 $G$，从固定内层 $r_*$ 积至图上，有
\[
  B_h\partial_A G_h=(B\partial_A G)_{r_*}
   +\partial_A\int_{r_*}^h B\partial_r G\,dr+
      \int_{r_*}^h(\partial_rB\partial_A G-\partial_A B\partial_rG)\,dr .
\]
故有界。上端项 $\langle\Theta_R,\phi^2/D_\delta\rangle\ge0$。下端取 $\delta\downarrow0$ 使
$\delta\int|\partial g(f+\delta,v,y)|^2dv\,dy=o(1)$，由竖线积分可取。末行 (2) 中的方括号在 $f+\delta$ 上的 $L^2$ 范数是 $o(\sqrt\delta)$，由顶图零向性、$df$ 有界与径向 Cauchy 得到。前两项由 (1) 在 $W^{-1,2}$ 中趋零。固定 $R$ 时 $D_\delta^{-1}$ 一致有界且在 $W^{1,2}_{v,y}$ 强收敛，由积分两端链式法则即可。下端项遂趋零。对 (5) 先按 $\lambda$ 积分，再用平方吸收测试导数，得 (4) 的内层版。令 $\delta\to0$，固定 $\lambda>0$ 时 $h_{\lambda,\delta}$ 局部一致及 $W^{1,2}$ 强收敛，按下式即可核实。Fatou 给 (4)。

### 1.2　径向吸收与移动迹

记 $E(v,y)=1+\int_f^{r_*}|\partial g|^2dr$。对几乎每根竖线
\[
   a_h\,dh=a_f\,df+\lambda dD-\int_f^h da\,dr,\qquad
   |D|\asymp R-f,\quad h-f\asymp\lambda D.                        \tag{6}
\]
仿射 Raychaudhuri 为 $N\ell=-|U|^2_q$，$Nm=\ell$。故 $\sup_r|\ell|\le CE$，并且
\[
 \int_f^{f+s}(r-f)|U|^2\,dr=o_s(1)
\]
在内紧柱上一致。后者以 $A=\int_f^r a$ 为竖线参数，对凹函数 $m(A)$ 用 $A/2,A,2A$ 的割线夹住 $A\ell(A)$，再分部，见 [R2-D §1.1](R2-D.md)。依 (6)，
\[
 Z=\omega(h)-U(h)\Big(a_f df-\int_f^h da\,dr\Big)
                  +(1-\lambda D U(h))d\log D .
\]
前两项平方乘 $D$ 后在 $\lambda$ 上的积分至多 $CE$。其中积分 $da$ 的部分用其平方 $\le (h-f)E$ 和前述加权估计。取固定小 $\lambda_0>0$，$\lambda_0^{-1}\int_0^{\lambda_0}|\lambda D U(h)|^2d\lambda$ 一致充分小。由 (4) 得
\[
             \int_{I\times B}|dD|^2/D\le C .
\]
由 (6) 取 $\lambda=1$ 并减去 $a_Rdf$，用 $|a_R-a_f|^2\le (R-f)E$，即得 (3)。同理 $z=h_\lambda-f$ 满足 $|dz|^2/z\le C(E+|dD|^2/D)$。

对几乎每个固定 $v$，于所用略大角盘可取子列使以上积分及 (4) 不积 $v$ 时仍一致有界，并使 $E\in L^1_y$。所有 $q_h$ 在稍小盘于 $H^{1/2}_y$ 强预紧。确实先平移 $s=r-f$，原分量复合后仍 $W^{1,2}$。把 $s<\epsilon$ 的系数冻结至 $s=\epsilon$，取一列 $\epsilon$ 使该层的角能量乘 $\epsilon$ 趋零。比较冻结前后在 $s=u+z(y)$ 的提升，$u\ge0$ 取固定窄柱。唯一额外的链式项代价为
\[
   \int_{z<\epsilon}|dz|^2\int_z^\epsilon|\partial_s q|^2ds\,dy
             \le o_\epsilon(1)\int |dz|^2/z .
\]
其余由体积分绝对连续性。固定 $\epsilon$ 后冻结系数在所用域内 Lipschitz，复合在 $W^{1,2}_y$ 有界。迹定理与紧嵌入即得结论。所有高度固定在正内层时对 $W^{1,2}$ 高度的链式法则直接使用光滑环境系数。逆分量和 $m_h$ 同理。

### 1.3　法联络的径向积分

沿 $r$ 有
\[
  \partial_r\omega=-a(\operatorname{div}_q U-d\ell+\ell\omega)-U\,da .
\]
在任一要计算的光滑内层取其本身为 $\rho=0$ 的仿射起层。固定 $\rho$ 切口上 $\Omega=\omega+U\int_{r_0}^r da\,dr$，在起层求径向导数，并用 [主攻 R7-L (4)](../OP56-025-GPT标准轮-20261227/R7-L.md) 第二式即得。因此
\[
 \mathcal W_A=\omega_A+\tfrac12 q^{BC}\partial_Bq_{CA}-\partial_A m,
 \quad |\partial_r\mathcal W|\le C|\partial g|^2,\quad
 \sup_r|\mathcal W|\le CE .
\]
换为切口全导数，
\[
 (\Omega_h)_A=\mathcal W_A(h)-a_h\ell(h)h_A
        -\tfrac12 q_h^{BC}\partial_B(q_h)_{CA}+\partial_A m_h .
\]
第二项按 $\lambda$ 平均绝对值，由 (6) 以 $CE$ 控制 $df$ 项，其余由 Cauchy 以
$C(E+\sqrt E\,|dD|/\sqrt D)$ 控制。这些项在所取子列一致可积。于是 $d\log D$ 为一致可积项和若干 $B\partial G$ 的 $\lambda$ 平均，$B,G$ 一致有界且在 $H^{1/2}$ 强预紧。以 [R1-D §8 (28)](R1-D.md) 的 Frostman 检验场除以 $1+|\log\epsilon|$ 配对，得到一致 $o(1)$。若有正 $\mathcal H^1$ 的幂次接触集，其卷积测度支撑上取充分大的 $j$ 使 $D_j\le C\epsilon^\alpha$，与一块严格脱开盘的对数差配对至少 $\alpha-o(1)$，矛盾。若只排正面积接触，可直接取固定光滑测试的对数差，散度解的配对一致有界，Fatou 即矛盾。可数内盘链及穷竭完成证明。

**假设范围。** 光学横截本身仍有要求。特别 $g_{rr}=g_{rA}=0$ 给同一族光滑无焦的径向线及屏幕坐标。任意延拓图未必有这些性质。

## 2　脱开区单独有符号时的非仿射恒等式

本节与 §1 分开，采用 [R3-L §§1–6](R3-L.md) 的停高策略，将其用于 $a$ 非常数。令 $f=0$，$b_0=H_0=0$，$\partial_v\mu_0=0$，$H_+\le Cr$。仍取 §1 的原图和正则性。为避免混淆记
\[
 A=N\mu=\mu\ell,\qquad M=\mu q^{-1},\qquad
 \mathcal C=\mu K+\partial_B(M^{BA}\omega_A),\qquad
 e=\mu|\omega|^2_q,\qquad V=L\log a.
\]
其中 $K$ 是常 $(r,v)$ 切口的 Gauss 曲率。先不对 lapse 加任何条件，有
\[
\begin{split}
 2a\omega&=q b_r-da,\\
 \partial_r\mathcal C&=-\partial_B
       (2a\mu U^{BA}\omega_A+\ell M^{BA}\partial_A a),\\
 e&=\mathcal C-\partial_v A+\partial_B(A b^B)
                     +\tfrac12\partial_r(HA/a)-A V .              \tag{7}
\end{split}
\]
第一式用 Koszul 和 $N=a^{-1}\partial_r$。第二式用 §1.3 及二维曲率变分
$\partial_r(\mu K)=\operatorname{div}_y(M(\operatorname{div}_q(aU)-d(a\ell)))$，括号内的 $U\,da$ 消掉。最后一式从 $\zeta=\omega+d\log a$ 开始。由常层切口的 (5) 有
\[
 \partial_r\Theta_r
 =a\mu(K-\operatorname{div}_q\zeta^\sharp-|\zeta|^2)
 =a\mathcal C-\partial_B(\mu\,\partial_r b^B)-a e .
\]
最后一个等号用 $a(\omega+\zeta)=q b_r$ 以及
$da\cdot(\omega+\zeta)-a|\zeta|^2=-a|\omega|^2$。代入
$\Theta_r=\partial_v\mu-\partial_B(\mu b^B)-HA/2$，展开 $a^{-1}\partial_v(aA)$ 等项，所余乘 $A$ 的项恰为 $-V$。

### 2.1　有条件的全接触排除

设进一步有
\[
  V\ge-C,\qquad
   G(v,y)=\sup_{0<t<r_*}\frac1t\int_0^t|d a|^2 dr\in L^1_{\rm loc}(v,y).
                                                                    \tag{8}
\]
只限制角导数的径向平均及一个方向的下界。允许 $a_r$ 无界、$V$ 上方无界，不需要 lapse 的二阶导数。令 $R\ge0$ 连续，接触集为 $I\times C$，接触附近 $R\le C_1\operatorname{dist}(y,C)^2$。在正部局部 Lipschitz，满足
\[
 R_v=b_R\cdot dR+\tfrac{a_R}{2}|dR|_{q_R}^2-H_R/(2a_R),
 \qquad \partial_v\mu_R-\partial_B(\mu_R b_R^B+a_R M_R^{BA}R_A)\ge0 .
                                                                    \tag{9}
\]
**命题 2。** 每个连通角域上接触只有全或空。无需正图逼近，不限 $C$ 的拓扑。

**证明。** 只写出 [R3-L §§3–6](R3-L.md) 中须改变或补证的估计。反设混合，取小盒 $R\le h\ll1$，内切盘切点及严格正角小盘 $B_+$，取 $\phi=\eta(v)^2\zeta(y)^2$，角截断径向非增，在所需内盘为一。仍记 $E=1+\int_0^{r_*}|\partial g|^2dr$。由 §1.2，
\[
  -C\le A\le CE,\qquad
 \sup_{r\le h}r|A|+\int_0^h(|A|+r|U|^2)dr\le\kappa(h)\to0
\]
一致。还可取 $\sup_{r\le h}|\mu_r^{\rm val}-\mu_0|\le\kappa(h)$，这里 $\mu_r^{\rm val}=\mu(r,v,y)$。对任一较小柱
\[
                    \sup_s\int |H(s)|/s\,dv\,dy<\infty              \tag{10}
\]
只取小正 $s$。事实上 [主攻 R11-T §2 (3)–(6)](../OP56-025-GPT标准轮-20261227/R11-T.md) 直接给 $g_{vv}/(as)$ 的分布迹。那里的 $H$ 是 $g_{vv}$。$|b(s)|^2/s\le CE$，而 $H_+\le Cs$，故用光滑非负测试覆盖内柱，即得 (10)。

对 $T=\max(R,\tau)$，$0<\tau<h$，记 $\langle\cdot\rangle_T$ 为 $0<r<T$ 的平均，$p_T=d\log T$，
$X_T=\int\phi |p_T|^2$，$Y_T=\int\phi\langle e\rangle_T$。由 (9) 及 $|b_R|^2\le CRE$，
$R_v\ge c|dR|^2-CRE$，故如 R3-L (13) 在角盘以 $B_+$ 作锚作加权 Poincaré，有
\[
              \int\phi |T_v|/T\le C_{\phi,+}(1+\sqrt{X_T}).         \tag{11}
\]
内盘用通常 Poincaré，外环从内盘沿半径分部，以截断非增性付 $\int\zeta^2|p_T|$。时间分部只对 $T$ 作。

首先控制新项。固定 $\tau$ 有
\[
 \int\phi\langle -A V\rangle_T\le C_\phi+C\int\phi\langle V\rangle_T
                       \le C_{\phi,+}(1+\sqrt{X_T}).               \tag{12}
\]
第一步用 $A\ge-C,\ V\ge-C$。第二步把 $V$ 中的 $(\log a)_v$ 变为
$\partial_v\langle\log a\rangle_T-(\log a_T-\langle\log a\rangle_T)T_v/T$
的平均表达，用 (11)。$b\cdot d\log a$ 的平均由 (8) 控制，径向项用
$T^{-1}\int_0^T |H\,a_r|\le C E$，由 Hardy 及 Cauchy。没有将 $a(v,y,0)$ 对 $v$ 求导。

由 (7) 第二式 $\mathcal C$ 有分布迹，平均后配 $\phi$ 如 R3-L (6)。新向量场模至多
$C|U|(|\omega|+|da|)$，乘 $(1-r/T)d\phi$ 的项由体能量控制，乘 $\phi (r/T)p_T$ 的项至多
$C\sqrt{\kappa(h)X_T}\sqrt{Y_T+\int\phi G}$。故
\[
 \int\phi\langle\mathcal C\rangle_T
   \le C_\phi+\tfrac14 Y_T+o_h(1)X_T .
\]
用 (7) 末式求 $Y_T$，体内截断项有界，移动端的贡献为
\[
  (A_T-\langle A\rangle_T)T_v/T
  -(A_T b_T-\langle Ab\rangle_T)\cdot p_T
                         +H_T A_T/(2a_T T).                       \tag{13}
\]
全式乘 $\phi$ 积分。下端 $HA/a$ 零迹由 $E$ 支配。$R\le\tau$ 时用 (10)、$A\ge-C$ 及 $H_+\le Cr$ 控制上界。在 $R>\tau$ 上由 (9)，(13) 等于
\[
 \tfrac12 A_R a_R R |p_R|_{q_R}^2
           +\langle Ab\rangle_R\cdot p_R-\langle A\rangle_R R_v/R.
\]
中项用 $|b(s)|\le CR(\langle e\rangle_R+G)^{1/2}$ 对 $s\le R$ 成立，由 (7) 首式。故 $|\langle Ab\rangle_R|\le C\kappa(h)(\langle e\rangle_R+G)^{1/2}$。末项在 $R_v\ge0$ 时用 $\langle A\rangle_R\ge-C$ 和 (11)。在 $R_v<0$ 时应避免两份 $L^1$ 量相乘。由 (9) 有 $|R_v|/R\le C(1+|b_R|^2/R)$，又 $|\langle A\rangle_R|\le CE$ 且 $R|\langle A\rangle_R|\le\kappa(h)$。由此该处代价至多 $CE+C\kappa(h)(\langle e\rangle_R+G)$。合并、吸收可得
\[
  Y_T+\int_{\{R>\tau\}}\phi(\langle A\rangle_R R_v/R)_+
            \le C_{\phi,+}(1+\sqrt{X_T})+o_h(1)X_T .               \tag{14}
\]

为返回真实端面，令 $m_R=(\mu_R-\mu_0)/R=\langle a A\rangle_R$。由 $A\ge-C$ 有
$-C'\le m_R\le C'(\langle A\rangle_R+C')$，故
$(m_R R_v/R)_+\le C'(\langle A\rangle_R R_v/R)_++C'|R_v|/R$。在 (14) 中可用 (11) 换为此量。再以 $f_\delta'(\tau)d\tau$ 平均，$f_\delta(t)=t^2/(t+\delta)^2$，$S=R+\delta$。由 $|b_R|^2/R^2\le C(\langle e\rangle_R+G)$ 得
\[
 \int\phi\left\{|b_R|^2/S^2+
        ((\mu_R-\mu_0)R_v/S^2)_+\right\}
          \le C_{\phi,+}(1+\sqrt{X_S})+o_h(1)X_S .
\]
用 $\phi/S$ 测 (9) 第二式，R3-L (10) 中所有 $M_R$ 只需换为 $a_R M_R$。越过 $C$ 的分部同样有效，因 $R_v\ge c|dR|^2-CRE$ 及平方接触，在稍短时间带上 $\int(|dR|^2+|R_v|)dv\lesssim\operatorname{dist}(y,C)^2(1+\int E\,dv)$。故宽度 $\epsilon$ 的角截断误差在固定 $\delta$ 时趋零。由椭圆性与小常数吸收，$X_S$ 一致有界。Fatou 后在内切盘的固定小扇形上沿几乎每根半径用 Cauchy，$\log R(t)$ 最多按 $\sqrt{\log(1/t)}$ 增长，与 $R(t)\lesssim t^2$ 矛盾。证毕。
