# R3 负责人　用真空方程控制随图改变的平移能量

与 [R2-L](R2-L.md) 分开。以下加强 [主攻 R11-P §9 末段](../OP56-025-GPT标准轮-20261227/R11-P.md) 的建议。不假设 $\sup_r |b|/r\in L^2_{v,y}$，也不需要在接触集附近拿到正图逼近。

## 1　结论与输入

在 $0<r<r_*$ 使用单侧真空仿射图
\[
 g=2dr\,dv+Hdv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv).
\]
物理侧光滑，至 $r=0$ 连续非退化且 $W^{1,2}$。$H_0=b_0=0$，$\partial_v\mu_0=0$，$\mu=\sqrt{\det q}$。暂取
\[
                 |H|+|b|^2\le C r .                              \tag{1}
\]
设在时间带和角盘内 $R\ge0$ 连续，零集为乘积 $I\times C$，$R$ 在正部局部 Lipschitz。在正部有
\[
  2R_v=-H_R+2b_R\cdot dR+|dR|^2_{q_R},\qquad
       \partial_v\mu_R-\partial_A(\mu_R b_R^A+M_R^{AB}R_B)\ge0,   \tag{2}
\]
$M=\mu q^{-1}$，下标 $R$ 为代值，$d$ 指角导数，$R_B=\partial_B R$。假设近接触集 $R\lesssim{\rm dist}(y,C)^2$。这些为 R11-P §§3–4 的脱开图条件，其中 (1) 暂把 $H$ 的单边控制加成双边。

**定理。** 在以上假设下同一连通角盘上不能同时有正值和零值。无需对接触集拓扑作限制。论证局部，只需在混合处的小盒中成立。

## 2　消掉纯角导数的径向恒等式

令 $U=q^{-1}q_r/2,\ \ell=\operatorname{tr} U,\ \omega=q\,b_r/2$。从 [主攻 R7-L (4)–(5)](../OP56-025-GPT标准轮-20261227/R7-L.md) 取
\[
 \mathcal C=\mu K+\partial_A(M^{AB}\omega_B),\qquad
 \partial_r\mathcal C=-2\partial_A(\mu U^{AB}\omega_B),\qquad
 \ell_r=-|U|^2.                                                    \tag{3}
\]
$K$ 是固定层二维高斯曲率。以 $e=\mu|\omega|_q^2$，$a=\partial_r\mu$。用 $\mu\theta=\partial_v\mu-\partial_A(\mu b^A)-Ha/2$ 代入 $\partial_r(\mu\theta)=\mu K-\partial_A(M^{AB}\omega_B)-e$，两处 $2M\omega=\mu b_r$ 恰消掉，得
\[
      e=\mathcal C-\partial_v a+\partial_A(a b^A)
                                      +\tfrac12\partial_r(Ha).      \tag{4}
\]
关键是同时用 (3) 与 (4)。前者单独只给角散度，后者单独仍有曲率。

在每一固定内紧盒上有
\[
 |a(r,v,y)|\le F(v,y)\in L^1,\quad a\ge-C,\quad
 \sup_{r\le h} r|a(r)|+
   \int_0^h\big(|a|+r|U|^2\big)\,dr\le \kappa(h)\to0               \tag{5}
\]
后者关于 $(v,y)$ 一致。第一组由 $\ell$ 单调及固定正层加 $\int|U|^2$ 得，第二组由 $\log\mu$ 一致连续和凹性，如 [R2-D §1.1](R2-D.md)。特别 $\int_0^h|\ell|$ 由端点差和负部一致下界控制。$\mathcal C$ 有分布迹 $\mathcal C_0$，因为 (3) 右侧为一固定 $L^1$ 场的角散度。$Ha$ 的零迹按 (1)、(5) 成立。

## 3　任意正停止高度上的估计

写 $\langle f\rangle_T=T^{-1}\int_0^T f(r,v,y)dr$，$0<\delta\le T(v,y)\le h$，$T$ 局部 Lipschitz。用 $\phi=\eta(v)^2\zeta(y)^2$，二者光滑内支，令 $p_T=d\log T$，
\[
             A_T=\int\phi\langle e\rangle_T,\qquad
             X_T=\int\phi |p_T|^2 .
\]
以下积分未标时按 $dv\,dy$。由 (3) 有精确配对
\[
 \int\phi\langle\mathcal C\rangle_T
 =\mathcal C_0[\phi]+2\int\!\int_0^T\mu U^{AB}\omega_B
         \big[(1-r/T)\partial_A\phi+\phi (r/T)(p_T)_A\big]\,dr .  \tag{6}
\]
左侧在零层先取常数下限趋零。证明可先截 $r>\epsilon$ 从 $\mathcal C(\epsilon)$ 积起，余项中 $(1-r/T)$ 在 $r=T$ 消失；初值测试乘 $(1-\epsilon/T)$ 的差由 (3) 在固定 $\delta,T$ 下趋零。因 $\int |U||\omega|<\infty$，第一误差有常数界。第二误差由 Cauchy 至多
\[
       C\sqrt{A_T}
       \left(\int\phi |p_T|^2\int_0^T (r^2/T)|U|^2dr\right)^{1/2}
                  \le C\sqrt{\kappa(h) A_T X_T}.
\]
这一步用的径向权不能换为 $T$。

对 (4) 作相同平均，移动上限带来的项全部列为
\[
\begin{split}
 A_T={}&\int\phi\langle\mathcal C\rangle_T+
   \int\big\{\phi_v\langle a\rangle_T-d\phi\cdot\langle ab\rangle_T\big\}\\
 &+\int\phi\left\{(a_T-\langle a\rangle_T)\frac{T_v}T
   -(a_T b_T-\langle ab\rangle_T)\cdot p_T+\frac{H_T a_T}{2T}\right\}.
                                                                    \tag{7}
\end{split}
\]
在此 $a_T=a(T,v,y)$。式 (7) 在固定 $\delta$ 下由光滑内层积分及 (5) 直接成立，不要求底层有经典导数迹。

先取 $|T_v|/T\le C(1+T|p_T|^2)$，常数与 $\delta$ 无关。末行第一项绝对值积分由 $C\int\phi F+C\kappa(h) X_T$ 控制，第三项由 $C\int\phi F$ 控制。中项用
\[
        |a_T b_T|^2+|\langle ab\rangle_T|^2\le C F\kappa(h).
\]
合并以上各界，吸收 $\tfrac12 A_T$，得到
\[
                      A_T\le C_\phi+o_{h\to0}(1) X_T .           \tag{8}
\]
小系数只依局部度量、(1) 及时间导数估计的常数，允许 $C_\phi$ 随所取内盒和测试改变。

## 4　穿过任意接触集

把 $R$ 限在接触点附近的一个内紧盒，$R\le h$，记 $T=\max(R,\delta)$，$S=R+\delta$，$0<\delta<h$。$T$ 局部 Lipschitz 且由 (1)–(2) 符合 §3 时间条件，$X_T\le4X_S$。由 $b_0=0$、径向积分和 (8)，
\[
        \int\phi\, |b_R/S|^2\le C A_T
                       \le C_\phi+o_{h\to0}(1)X_S.              \tag{9}
\]
关键是只需把 $T$ 伸过接触，(2) 不要求在 $T$ 上有膨胀符号。

用 $\phi/S$ 测 (2) 第二式，先把 $\mu_R$ 换成 $\mu_R-\mu_0$。为核对分部，由第一式 $R_v\ge c|dR|^2-C R$，故稍短时间带上逐角标 $\int |dR|^2dv\lesssim {\rm dist}(y,C)^2$，且 $\int |R_v|dv$ 有相同上界。两者均只在正部用。先避开距 $C$ 小于 $\epsilon$ 的区域，截断导数上的新增项绝对值至多
\[
   C_\delta\epsilon^{-1}
   \int_{\epsilon<{\rm dist}(y,C)<2\epsilon}
                       \int(|b_R|+|dR|)\,dv\,dy=o_\delta(1).
\]
所以固定 $\delta$ 先送 $\epsilon\downarrow0$ 可行，$dS$、$S_v$ 在零集取零即为相应弱导数。也可由 $\max(R,\epsilon)$ 逼近并用上述可积界与支配收敛。得到
\[
\begin{split}
  \int\phi M_R[p_S,p_S]\le{}&
       \int\phi(\mu_R-\mu_0)R_v/S^2
       -\int \phi\,\mu_R(b_R/S)\cdot p_S\\
     &-\int\phi_v(\mu_R-\mu_0)/S+
             \int d\phi\cdot(\mu_R b_R/S+M_R p_S).
                                                               \tag{10}
\end{split}
\]
$|\mu_R-\mu_0|\le\min(R F,\kappa(h))$，$|R_v|\le C(R+|dR|^2)$，故第一项为 $O_\phi(1)+O(\kappa(h)) X_S$，第三项有界。第二、四项由 (9) 和 $|d\phi|^2/\phi\le C_\phi$，任给固定小 $\gamma>0$，合计至多
\[
        C_{\phi,\gamma}+(\gamma+o_{h\to0;\gamma}(1)) X_S .
\]
由椭圆性，先固定 $\gamma$ 再选 $h$ 足够小，得 $X_S$ 一致有界。

若正区有内切盘碰到接触点，以切点为中心在盘内取任一小角扇形，$\phi$ 可取在该小邻域为一。用 Fatou 得正区上 $d\log R$ 平方可积。固定几乎每个内时刻和几乎每个扇内方向，用极半径 $t$ 沿射线作 Cauchy，得
\[
 |\log R(t)-\log R(t_0)|\le
     \left(\int_0^{t_0} s|\partial_s\log R|^2\,ds\right)^{1/2}
                          \sqrt{\log(t_0/t)} .
\]
与 $R\le Ct^2$ 矛盾。若正部和零部均非空，取靠近相对边界的正点，其到零集距离小于到角盘边缘距离，就有这样的内切盘。证毕。

以上也适用于任意处处正的 (2) 图列，所用量有共同上界时在小内盒得一致角对数能量。最直接的限制仍是需有仿射图、无源面积、真图的 (2) 及 (1)。一般连续 $W^{1,2}$ 延拓并未给出它们。

## 5　去掉 $H$ 下界

**加强定理。** §1 的 (1) 可改为
\[
                       H_++|b|^2\le Cr,                          \tag{11}
\]
即 [R11-P (6)](../OP56-025-GPT标准轮-20261227/R11-P.md) 原本的单边控制。无源面积、$W^{1,2}$ 仿射图、(2) 与接触条件保留。下面不使用 $\sup|H|/r$ 的任何函数界。

### 5.1　常数层有统一积分控制

在每个内紧角时盒 $K_0$，有
\[
       \sup_{0<s<s_0}\int_{K_0}|H(s,v,y)|/s\,dv\,dy<\infty .    \tag{12}
\]
事实上由 R7-L (4)
\[
   \partial_r(H_r-2\theta)
     =2\operatorname{div}_q\omega^\sharp-4|\omega|^2+
                                              2\operatorname{tr}(UB).
\]
右边是一个 $L^2$ 场的普通角散度加 $L^1$，因为 $B=q^{-1}(\partial_v q-\mathcal L_b q-Hq_r/2)/2$ 也是 $L^2$。配任一固定光滑内支 $\psi(v,y)$，$H_r-2\theta$ 的配对在各正层上一致有界。而
\[
 \theta=(\log\mu)_v-\partial_A b^A-b\cdot d\log\mu-H\ell/2
\]
在 $0<r<s$ 平均后与 $\psi$ 的配对也一致有界。前两项分部，后两项用 $b/r,H/r\in L^2$ 的一维 Hardy 和 Cauchy。于是 $\int\psi H(s)/s$ 一致有界，选非负 $\psi$ 覆盖 $K_0$ 并用 (11) 即得 (12)。这一步没有在移动层直接引用 (12)。

(6)–(7) 在 (11) 下仍为等式。其唯一要补的 $Ha$ 零迹由 $H$ 一致趋零与 $|a|\le F$ 支配成立。

### 5.2　正部配平

反设有混合接触，取近接触的小角盘，$\zeta$ 光滑径向递减非负截断，内盘为一，覆盖一个正小盘 $B_+$ 和一枚内切盘的切点。$B_+$ 及时间截断略留余量，故 $R\ge c_+>0$ 于 $B_+\times\operatorname{supp}\eta$。小盒上 $R\le h<1$，$h$ 可按需要缩小。对每个 $0<\tau<h$ 令 $T=\max(R,\tau)$。由 (2)、(11)，
\[
      R_v/R\ge -C,\qquad
   \int_{\{R>\tau\}}\phi |R_v/R|\le C_\phi-\int\phi_v\log T
                              \le C_{\phi,+}(1+\sqrt{X_T}).       \tag{13}
\]
第一项时间分部只对 $T$ 做，$T$ 局部 Lipschitz。末个不等式用每个 $v$ 的角加权 Poincaré
\[
  \int\zeta^2|\log T|\le C_{\zeta,+}
                     \left(1+\big(\int\zeta^2|p_T|^2\big)^{1/2}\right).
\]
在内盘用常规 Poincaré 及 $B_+$ 上的定界。在外环沿半径从某个内环平均积分，因 $\zeta$ 非增，代价至多常数乘 $\int\zeta^2|p_T|$。最后用 $|(\eta^2)'|\le C\eta$。这里无需先知道接触集面积为零。

在 $\{R\le\tau\}$ 上 (7) 末行只剩 $H_\tau a_\tau/(2\tau)$，上界为 $C F+C|H_\tau|/\tau$，因 $a_\tau\ge-C$，故总量由 (12) 支付。在 $\{R>\tau\}$ 上令 $m=\langle a\rangle_R=(\mu_R-\mu_0)/R$。式 (7) 末行花括号用 (2) 第一式**精确**成为
\[
         \frac{a_R R}2|p_R|_{q_R}^2+\langle ab\rangle_R\cdot p_R
                                    -m R_v/R .                   \tag{14}
\]
不能对 $a_R H_R/R$ 和 $a_R R_v/R$ 预先分别取绝对值。

由 $m\ge-C,\ |m|\le F,\ R_v/R\ge-C$，(13) 给
\[
    \int_{\{R>\tau\}}\phi\, (mR_v/R)_-
                         \le C_{\phi,+}(1+\sqrt{X_T}).
\]
把 (14) 最后一项的正耗散保留在左边，其余按 (5)–(8) 相同的估计吸收，得
\[
 A_T+\int_{\{R>\tau\}}\phi (mR_v/R)_+
       \le C_{\phi,+}(1+\sqrt{X_T})+o_{h\to0}(1)X_T .             \tag{15}
\]
小系数与 $\tau$ 和正盘下界无关。

### 5.3　选用同一对数权

仍令 $S=R+\delta$。以 $f_\delta(t)=t^2/(t+\delta)^2$ 及非负权 $f'_\delta(\tau)d\tau$ 在 $(0,h)$ 上积分 (15)。总权 $\le1$，且
\[
     \int_0^h f'_\delta(\tau)X_{\max(R,\tau)}d\tau
       =\int_{R>0}\phi f_\delta(R)|d\log R|^2=X_S .
\]
在 (15) 左侧第一项仅保留 $R>\tau$ 的部分，仍有 $|b_R|^2/R^2\le C\langle e\rangle_R$。由 Tonelli、Cauchy 得
\[
 \int\phi\left\{\frac{|b_R|^2}{S^2}
             +\left(\frac{(\mu_R-\mu_0)R_v}{S^2}\right)_+\right\}
       \le C_{\phi,+}(1+\sqrt{X_S})+o_{h\to0}(1) X_S .            \tag{16}
\]
$X_S$ 在每个固定 $\delta$ 时有限，见 §4 的角导数估计，那里只用了 (11)。式 (10) 仍然成立。用 (16) 分别付第一项及其余项中的平移，第二项的乘积用小常数 Young，和 §4 一样得到 $X_S\le C_{\phi,+}$，故推出相同的扇形矛盾。加强定理得证。

## 6　平移点态控制亦非必需

**再加强。** 若保留 $H_+\le Cr$，结论不需 $|b|^2\le Cr$。这里仍要求 (2)、接触集不随 $v$ 变及平方接触成立，不能借本节直接宣布 R11-P 构造这些对象时的其他用法也已消除。

令 $F_b=\int_0^{r_*}|\partial_r b|^2\,dr\in L^1_{v,y}$。径向 Cauchy 给 $|b_R|^2\le R F_b$，故
\[
              R_v\ge c|dR|^2-C R(1+F_b).
\]
§4 开头逐角标的 $\int |dR|^2+|R_v|$ 界右侧改乘 $1+\int F_bdv$。截断带误差仍趋零，由 $|b_R|\le C{\rm dist}(y,C)\sqrt{F_b}$ 和固定可积函数的绝对连续性即得。式 (13) 同样只增加固定的 $\int\phi F_b$ 界。(12) 的证明不变。

对 (14)，有
\[
     |\langle ab\rangle_R|
      \le C\langle e\rangle_R^{1/2}\int_0^R |a|dr
      \le C\kappa(h)\langle e\rangle_R^{1/2}.
\]
这里用 $\sup_{r<R}|b(r)|\le CR\langle e\rangle_R^{1/2}$。在 $m\ge0$ 且 $R_v<0$ 处，(2) 的配方给
\[
           m |R_v|/R\le C F+C |m| |b_R|^2/R
                         \le C F+C\kappa(h)\langle e\rangle_R.
\]
在 $m<0$ 处按原 (13) 处理。故所有新增项由小常数吸收，(15)–(16) 与结论不变。

## 7　主攻 P12.1 的 $H$ 只需单边

本节完全独立于 §§1–6，**不需要** $\partial_v\mu_0=0$。对照 [主攻 R12-P §§1–5](../OP56-025-GPT标准轮-20261227/R12-P.md) 使用其字母、角盘、真实未来前沿 $R$ 及 $h(\epsilon)\to0$。把该文 (1) 换为
\[
                    H_++|\beta|^2\le C r .                        \tag{17}
\]
则其 P12.1 的反向面积结论仍成立。理由是 §§2–4 的真实可达性只需允许取 $r'=-C_1(r+|y'|^2)$ 作严格类时路径，(17) 已足够。§5 的时间上界不再使用。以下给替换证明。它依赖**真实**前沿而非局部的 (7) 本身。

### 7.1　只计已达角面积

写 $D_t=\{y:R(t,y)>0\}$，$d\sigma_t=\mathbf1_{D_t}\mu_R(t,y)\,dy$。对 $\alpha\le t\le\gamma$，$D_t$ 在固定角标上随 $t$ 递增。这由实际可达点沿固定标号取上述路径即得。取一个固定角盘 $W_2$ 满足 $W_0\Subset W_2\Subset W_1$。在 $\epsilon$ 足够小时，任一 $\xi\ge0$ 光滑内支 $W_2$ 都有
\[
 \int\xi\,d\sigma_\gamma\le \int\xi\,d\sigma_\alpha+
  C\int_\alpha^\gamma\!\int_{D_t}
                   |d\xi|\big(\sqrt R+|d R|\big)\,dy\,dt .        \tag{18}
\]
**证明。** 从 $D_\gamma\cap W_2$ 上每个前沿点沿真实段向过去走，先前必有一段一直在 $W_1$ 穿过 $\alpha$ 层，由 P12.3 末段同一紧菱形论证且 $W_2$ 留有余量。每层横穿均为正图。取末角标 $y$ 并记这次逆行的角标 $Y_t(y)$。除零测外末层法向唯一，且在每个固定 $t<\gamma$ 上
\[
        (Y_t)_\#(\sigma_\gamma|_{W_2})\le\sigma_t .
\]
确实末层至 $A$ 有严格前段，内点既有前段又有后段，不能分支。固定 $t$ 的内点处用短前后锥得双侧二次支撑，可分片在有共同半径和 Hessian 界的集合上对法向作 Lipschitz 换元。于是二阶例外横穿到 $\gamma$ 的角像仍零测。起始在 $t$ 的几乎处处非正膨胀由 P12.3 的逐层结论给出，故上述射线仍在前沿的范围内其向未来面积比不增，焦点末像零测，正如该文 (8) 用的面积公式。这里仅用同一盒内的最后一段。沿段有 $Y'_t=-\beta_R-q_R^{-1}dR$。对 $\xi(Y_t)$ 用微积分基本定理，以末层面积积分再用上述逐层支配，得 (18)。这也避开在零集上对膨胀作任何假设。

由 P12 (3)，$D_\alpha\subset D_\gamma$ 及 $\mu_R$ 的一致收敛，(18) 给
\[
  c\int_{D_\gamma}\xi\,dy\le
     C\int |d\xi(y)|\, J(y)dy,\qquad
    J(y)=\int_\alpha^\gamma\mathbf1_{D_t}
                             (\sqrt R+|dR|)(t,y)dt .              \tag{19}
\]
常数 $c>0$ 也适用于仅在末层已达的角标。

### 7.2　按末层实际已达面积收缩

由 P12 (9) 下界，每个 $t_1\in(\alpha,\gamma]$ 几乎处处角标上
\[
    \int_\alpha^{t_1}\mathbf1_{D_t}(|dR|^2+R)(t,y)\,dt
                      \le C R(t_1,y) .                            \tag{20}
\]
只需在正部从内层积分再送至首次正时刻。可同时用于以下可数时刻。故 $J\le C\sqrt{h(\epsilon)}\,\mathbf1_{D_\gamma}$。在 (19) 中先取固定截断，得对于 $W_0$ 和 $W_2$ 中间的固定角盘 $B_{s_0}$，
\[
        m(s_0):=|D_\gamma\cap B_{s_0}|\longrightarrow 0.
\]

再取 $W_0\subset B_r\subset B_s\subset B_{s_0}$。对 $y\in B_{(r+s)/2}$、$\alpha<t<\gamma$，若 $R(t,y)>0$，在末层必含有如下已达小盘
\[
               B_{c\sqrt{(\gamma-t)R(t,y)}}(y)\subset D_\gamma .
\]
从已达点按直角标匀速到所需角标并令 $r'=-C_1(r+|y'|^2)$，终深仍正，取 $c$ 一致小即可。于是若 $m(s)<c'(s-r)^2$，取 $c'$ 足够小，上述小盘必在 $B_s$ 内，有
\[
            R(t,y)\le C m(s)/(\gamma-t).                         \tag{21}
\]
用 (20) 在 $[\alpha,\gamma-\lambda]$ 上估 $J$，余长 $\lambda$ 上再用 (20) 到 $\gamma$。取 $\lambda=\sqrt{m(s)}$，$m(s_0)$ 可预取小于 $(\gamma-\alpha)^2$。由 (21) 得
\[
                     J(y)\le C\, \mathbf1_{D_\gamma} m(s)^{1/4}.
\]
(20) 所需时刻可在半径列选定后同时使用，或用相邻二进时刻。$m(s)=0$ 无需估计。

故 (19) 以 $B_r$ 上为一、支于 $B_{(r+s)/2}$ 的截断测试，给
\[
                   m(r)\le \frac{C}{s-r}m(s)^{5/4} .              \tag{22}
\]
若 $m(s)\ge c'(s-r)^2$，增大常数后由 $m(r)\le m(s)$ 同样成立。沿半径二进缩距迭代，由 $m(s_0)\to0$ 得 $|D_\gamma\cap W_0|=0$ 对充分小的 $\epsilon$ 成立。因 $D_\gamma$ 开，这违反 P12.2 的正点在后层仍为正。证毕。

(18) 至 (22) 也适用于只有横截屏幕面积不增和单侧光速预算的情形。此处只论 P12.1 的 $\mu_0$ 非增。其后若引用的无剪切定理另有 $H$ 双边假设，不能仅据此一并删除。

## 8　非仿射图的一个互补条件

本节用 [R3-D §2](R3-D.md) 的非仿射符号，保留其物理侧光滑真空、连续 $W^{1,2}$、$a>0$、$H_+\le Cr$、平顶无源和 (9) 及该节接触条件。这里 $N=a^{-1}\partial_r$，$A=N\mu=\mu\ell$，与本稿前文的 $a=\mu_r$ 不同。设
\[
               V=L\log a\ge-C,\qquad \ell\le C.                 \tag{23}
\]
则不需要 R3-D (8) 的 $G$ 条件。即在 (23) 下，纵向膨胀有界可代替 lapse 的径向平均角导数控制，接触仍然只有全或空。事实上 $\ell$ 的下界自动成立，且由 $N\ell=-|U|^2$，
\[
     \|A\|_\infty+\sup_{v,y}\int_0^{r_*}|U|^2 dr\le C .
\]
本节仍未取消光学图与 $V$ 的单边界。

**第一步。** 在真角通量中使用
\[
          D=\int_0^R a(r,v,y)\,dr,\quad
          P=d\log(D+\delta),\quad X=\int\phi |P|^2,\qquad
          T=\max(R,\delta).
\]
仍用 §5 的 $\phi$ 和正盘。令 $E=1+\int_0^{r_*}|\partial g|^2dr$。有 $D\asymp R$ 且
\[
       dD=a_R dR+\int_0^R d a\,dr,\qquad
       D_v=a_R R_v+\int_0^R a_v\,dr .                            \tag{24}
\]
在正部可先从固定正层积分再趋零，由 Cauchy 及原图局部 Lipschitz 得弱导数。跨零用 §6 相同的角截断，因 $D\le C R$，时间上接触集不变。故固定 $\delta$ 时 $P\in L^2$。

由 (23)，$a_v=aV+b\cdot da+(H/2a)a_r$，后两项的绝对值从零到任意 $s$ 平均后至多 $CE$，用径向 Hardy 即可。由 (9) $R_v/R\ge-CE$，从而 $D_v/(D+\delta)\ge-CE$。因 $\log T-\log(D+\delta)$ 一致有界，§5 (13) 同理给
\[
   \int\phi\left\{\frac{|T_v|}T+\frac{|D_v|}{D+\delta}
             +\frac{|R_v|}{R+\delta}\right\}
                     \le C_{\phi,+}(1+\sqrt X).                  \tag{25}
\]
最后一项直接对 $\log(R+\delta)$ 作相同估计。

**第二步。** 写 $Y=\int\phi\langle e\rangle_T$，沿用 R3-D (7)。可变层 (6) 中有导数落在 $T$ 时只需在 $R>\delta$ 估计
\[
 C\int\phi |p_T|\int_0^T (r/T)(|U||\omega|+|\ell|\,|da|)\,dr
      \le C\int_{\{R>\delta\}}\phi(\sqrt T |P|+\sqrt E)
                                       (\sqrt{\langle e\rangle_T}+\sqrt E).
\]
这里用 $|p_T|\le C(|P|+\sqrt{E/T})$、$U$ 的径向一致平方积分及有界 $\ell$。所以上界为 $\tfrac14Y+C_\phi+C h X$，$R\le h$。无 $p_T$ 的体项直接由体能量支付。$-A V$ 项以 (23) 及 $A$ 有界控制，用 $\langle(\log a)_v\rangle_T$ 的时间分部和 (25) 如 R3-D (12)，另两项刚由 Hardy 控制。因此这部分至多 $C_{\phi,+}(1+\sqrt X)$。

移动端点的 R3-D (13) 在 $R\le\delta$ 用该稿 (10)。在 $R>\delta$ 用其 (13) 下方的配平式。由 $|A|\le C$、$|b(s)|\le C\sqrt{TE}$ 于 $s\le T$、$T |p_T|^2\le C(T|P|^2+E)$ 和 (25)，得
\[
              Y\le C_{\phi,+}(1+\sqrt X)+C h X.                 \tag{26}
\]

**第三步。** 从 R3-D (7) 第一式得到
\[
 b_R+a_Rq_R^{-1}dR=q_R^{-1} dD + B,\quad
 B=2\int_0^R a q^{-1}\omega\,dr
                 +\int_0^R(q^{-1}-q_R^{-1})\,da\,dr .
\]
后一项的模至多 $C R\sqrt E$，用 $|q^{-1}-q_R^{-1}|\le C\sqrt R$ 和 Cauchy，前项的模至多 $C T\sqrt{\langle e\rangle_T}$。故
\[
              \int\phi\frac{|B|^2}{(D+\delta)^2}\le C_\phi+C Y.
\]
用 $\phi/(D+\delta)$ 测 R3-D (9) 第二式。该测试对固定 $\delta$ 可先支在正部，那里连续、角时弱导数平方可积，可作非负平滑逼近。再作角截断极限，误差同 §6。代替本稿 (10)，左边为 $\int\phi M_R[P,P]$，右边所有角项中 $p_S$ 换为 $P$、$b_R/S$ 换为 $B/(D+\delta)$。时间项由 $|\mu_R-\mu_0|\le CR$ 与 (25) 控制。因此
\[
       cX\le C_{\phi,+}(1+\sqrt X)+\tfrac12c X+C Y .
\]
用 (26) 先取 $h$ 小，再吸收得到 $X$ 一致有界。由 Fatou 及 $D\asymp R$，§4 的射线矛盾不变。证毕。

此处不需要假设把 $r$ 直接换成仿射距离之后所有新度量系数仍为 $W^{1,2}$。只在角通量和标量测试内使用 $D$。

## 9　归到单一终端过去

### 9.1　单调底面足够

在 §§1–6 或 §8，把 $\partial_v\mu_0=0$ 放宽为 $\partial_v\mu_0\le0$ 仍有全接触结论。仅在 (10) 之前用到无源。若底面面积非增，在原正部将 $\mu_R$ 换为 $\mu_R-\mu_0$ 后不等式仍然成立。只需对正部作非负测试，连续单调底面的导数可按测度读。其余全部使用 $\mu_R-\mu_0$ 本身或径向恒等式。

### 9.2　正测竖返标签只有一个过去

在 [R11-P (5)–(6)](../OP56-025-GPT标准轮-20261227/R11-P.md) 的连续 $W^{1,2}$ 真空仿射图中，取全回返，连通小角盘，同一早层 $v=a$ 及固定略晚内带。由 §7 和 P12.1，底面面积非增。称一个竖返标号 $y$ 为好点，若它的真实过去 $P_y$ 在较晚的稍宽带内没有严格负未来膨胀上支撑，仅检查物理内部。则

* 对每个好点，$P_y$ 包含该晚带整个角盘的所有小正深度点，因而包含早层整个角盘的每个 $P_z$。
* 任意两好点的 $P_y$ 相同。特别若 [R11-P §6.1](../OP56-025-GPT标准轮-20261227/R11-P.md) 的 (F) 成立，早层竖返角标的真过去推前要么是零测度，要么是**单一原子**。不要求其他较大极限过去的 (N)，也不要求所有顶点都是竖返。

证明。对单个 $P_y$ 用 R11-P §§4、6 的构造，取该过去在晚带的触顶角标。因有同角标竖返，$y$ 本身在内。接触角标在略窄带与 $v$ 无关，边缘附近的正图有 (5a)、(7)。这里只需一条竖线的共尾内点来表示 $P_y$。从临界触点沿物理曲线往早层的共尾点列走，在离盒前的极限为同角标顶弧，故向后层仍触顶。反向沿 (6) 下的指数深度路径可由任何较早的同标号正深点达到后层任意近顶竖线。其余在正部由 R11-P 引理 P11.4 的短未来锥下支撑和好点条件即得。每个相对边界点局部可用 §9.1，故接触集在连通盘内全满。较早 $z$ 的竖线内点至少在充分近顶时可达到晚层同标号的正深点，所以 $P_z\subset P_y$。交换两个好点即得相等。最后一句用 R11-P §6.1 对坏点给出的零面积。证毕。

### 9.3　有界时距却可余行的例外

仍假设全回返及 (F)。在带内若 [R3-C §3](R3-C.md) 的 $S$ 有正顶图测度，则存在一个非空开小盒，盒内**几乎处处** $P_z$ 相同，且 $\mu_0$ 在盒内与 $v$ 无关。这里 $S$ 指有某个严格过去点 $p$ 和有限 $B$，趋顶后到 $Z_{p,B}=\{q:d(p,q)\le B\}$ 的余时仍严格正。用可数 $p,B$ 足够。

事实上在仿射坐标中 R3-C (3) 为
\[
     \partial_v(\mathbf1_S H(P_z)\mu_0)=0
\]
对每个有界可测过去标签函数 $H$ 成立。这里可先用类时时间 $t=v-r$，顶面取 $r=0$，切向密度恰为 $\mu_0\partial_v$。取 $H=1$ 及可数内点的过去成员指标，Fubini 给几乎每个所涉角标在整个带内保留 $S$、过去及面积，先在几乎每个 $v$ 读出。过去随 $v$ 包含递增，两侧夹逼使过去在每个内时刻相同。故这些角标在任一内早层均为竖返。确实，任意近顶的稍晚同角标内点可到该早层的晚竖线，且这条曲线须离盒。把稍晚时差送零即得竖返。

由 §9.2 取其中一个好角标，记其过去为 $P$，取一个上述见证 $p,B$。在后层某个小开盒中 $p$ 仍严格先于每根顶竖线的末段，且每个竖线过去 $P'$ 都包含在 $P$ 中，后者由 §9.2 的全接触。因 $D_Z(P')=\inf_{x\in P'} d(x,Z)\ge D_Z(P)>0$，该小盒全部在 $S$ 中。再用一次无散式和 §9.2 得过去几乎处处相同，$\mu_0$ 由连续性处处不变。证毕。

单凭一个开盒几乎处处同过去，未推到原初值的非泛型性。

**细节与范围。** 用 $t=v-r$ 时取纵向空间标号 $x=v+r$，于是 $\partial_t=(\partial_v-\partial_r)/2$ 一致类时，$dt$ 一致为时间协向，$x=v$ 在顶面。正竖线足点的过去与 R11-P 的同角标定义相同。对 [R3-C §6 定理 6.1](R3-C.md) 的 $A$ 也可用同样的 Fubini 和近顶竖返推论，故在上述全回返仿射图及 (F) 下，若该 $A$ 正测，其标签几乎处处属于一个真过去。§9.3 升到开盒用到 $S$ 在固定见证下对较小过去的遗传性，未对 $A$ 声称这一步。

## 10　一般横截上 §7 的替换估计

与 [主攻 R12-P §6](../OP56-025-GPT标准轮-20261227/R12-P.md) 新写的倾斜层构造合用。保留其记号 $x=v+\kappa r$、$G$、早晚输运层及真实前沿。以下只把该稿 **(14)** 的 $|g_{vv}|\le Cr$ 改为 $(g_{vv})_+\le Cr$。输入是其真实容量构造已使内带正前沿几乎处处未来膨胀非正，且每条射线在前沿上有严格过去段直至源。倾斜层的签名、(17) 面积比较、固定角标保深以及逃逸段近顶的局部极限只用连续性和这条单边界。若引用时该稿的非正膨胀传递另需补证，本节只作上述条件下的替换估计。

### 10.1　零延拓面积流

写 $u=(x,y)$，$D=\{R(u)>0\}$，$p=\partial_u R$，$n=dr-p_i\,du^i$，$X^i=G^{ir}-G^{ij}p_j$（系数在 $r=R$）。$x$ 不必沿生成线单调。令 $l=(g_{vv})_-$。由径向余子式和一致非退化性
\[
   G^{rr}\ge c l-Cr,\qquad |G^{Ar}|\le C(\sqrt r+l),\qquad
        G^{xr}\to\mu_0,\quad (G^{ij})\ge c I.
\]
由 $G[n,n]=0$，取浅层以 $Cl^2$ 吸收到 $c l$，得
\[
           R_x\ge c_1(|p|^2+l)-C_1 R .                         \tag{28}
\]
正图在时向径线上斜率一致有界。零延拓的流满足
\[
                   \partial_i(\mathbf1_D X^i)\le0 .             \tag{29}
\]
这里须用真实前沿，不能从正部的分布式直接略过边界。

证明 (29)。取 $t=v-\Lambda r$ 为严格时间，用 $t$ 截面作面积，写 $k=g^{-1}n/dt(g^{-1}n)$。对图内非负紧支测试 $\Phi$（允许在顶面非零，在支撑附近取稍大盒），任一末截面点沿前沿都能沿过去生成线追到 $t-h$，$h>0$ 充分小在测试支撑内可统一。因为 $t$ 给一致光速界，源层隔开，实际段无物理断头，不能从顶面起发。每一早层的截面积支配由末层逆追所得面积，按 §7.1 的面积公式，几乎每个早层即可。利用 $t$ 截面而非 $x$ 截面，这里的光向永远横截。给生成线作逆追的短段，末测试值减早测试值等于沿段 $k\Phi$ 的积分。亦可直接用
\[
 \int\Phi(t,Y_t)\,dA_t-\int\Phi(t-h,Y_{t-h})\,dA_{t-h}
 \le \int_{\text{末层}}\big[\Phi(t,Y_t)-\Phi(t-h,Y^{\rm back}_{t-h})\big]dA_t .
\]
右侧在支撑的固定稍大盒计，可包含所有末测试为零但短段可能遇支撑的点。其早测试积分不超过左侧所扣总早测试，故方向如上。对 $t$ 积分，除 $h$ 令 $h\downarrow0$，用一致光速、局部面积时间积分有限和几乎处处的唯一方向，得 $0\le\int k\Phi\,dA_t dt$。换元为图参数，$dA_t dt=\sqrt{|\det g|}\,dt(g^{-1}n)\,du$，可由零屏幕基补一个与 $g^{-1}n$ 配对为一的横向量直接算出。密度一致有界。取 $\Phi$ 在浅层只依赖 $u$，即为 (29)。

### 10.2　时刻也参与迭代

取固定早时间窗 $I$ 及隔开的晚时间窗 $[b_0,b_1]$，都用 $x$ 标记。其上晚、早 $\mu_0$ 有逐角标一致严格正差，记下界为 $4d>0$。写 $D_x=\{y:(x,y)\in D\}$，沿 $x$ 正深可以保持，故 $D_x$ 递增。正图 $R$ 连续，褪去零集后沿线应用 (28)，得对每个 $b\in[b_0,b_1]$ 及几乎处处角标
\[
      \int_{\inf I}^b \mathbf1_D(|p|^2+l+R)(x,y)\,dx
                                \le C R(b,y).
\]
实际可达性给 (21) 同样的小盘，因为以 $x$ 为参数采用 $r'=-C(r+|y'|^2)$，当 $|y'|$ 及 $r$ 足够小时，含 $g_{rr},g_{rA}$ 的误差是 $O((r+|y'|^2)(r+|y'|))$，可吸收。为保证速度小，可用半径
\[
               c\min\{\sqrt{(b-x)R(x,y)},b-x\} .
\]

令 $J_b(y)=\int_{\inf I}^b\mathbf1_D(|p|+\sqrt l+\sqrt R)\,dx$。其一致上界为 $C\sqrt{h(\epsilon)}$。取 $b_0\le t<b\le b_1$，$\xi$ 为 §7 的角截断。将 (29) 的时间切口分别在 $I$ 及 $[t,b]$ 上平均，$X^x=\mu_0+o(1)+O(|p|)$、$|X^A|\le C(|p|+\sqrt l+\sqrt R)$。早层已达者在晚层全已达，故逐角标减去早层主项后仍至少有 $2d\,\mathbf1_{D_t}$。于是
\[
       2d\int_{D_t}\xi\le
              C\int (|d\xi|+\xi/(b-t)) J_b\,dy .                 \tag{30}
\]
先固定留余量的时窗和角盘，得到 $m(s_0,t_0)=|D_{t_0}\cap B_{s_0}|\to0$，$t_0>b_0$。

记 $m=m(s,b)$，$t<b\le t_0$，$r<s\le s_0$。若 $m<c'(s-r)^2$，在内半盘 $B_{(r+s)/2}$ 选 $\lambda=K\sqrt m$，$K$ 固定充分大。$m=0$ 时无事。上面的小盘在 $x=b-\lambda$ 的半径至多 $\sqrt{m/\pi}$，故取 $K$ 排除最小值的第二项，得 $R(b-\lambda,y)\le C m/\lambda$。如 §7 用最后 $\lambda$ 长的余段和前段分开作 Cauchy，得 $J_b\le C m^{1/4}\mathbf1_{D_b}$。由 (30)
\[
        m(r,t)\le C\left(\frac1{s-r}+\frac1{b-t}\right)m(s,b)^{5/4}.
\]
若 $m\ge c'(s-r)^2$，如 §7 由单调性直接成立。沿时间与角盘同时二进缩距，得到 $m(r_0,b_0)=0$，违反内盘必须有正点。这个版本没有将 $x$ 当作时间函数，因而允许斜率造成 $X^x$ 在内区反号。

**与主攻 §7 的接口核对。** 现已见主攻 R12-P §§7.1–7.3。所用正图几乎处处膨胀非正正是该稿 (19) 的来由，倾斜层比较在固定倾角后缩盒，仅用顶值和内侧连续性。对 (29)，严格 $t$ 层参数可取在稍大内带，邻近层的逆行段可由主攻 §7.3 中每点至 $u=A$ 的实际严格前段截取。若需把三维几乎处处的光向膨胀换成按 $t$ 切片的结论，在二阶点 $dt(g^{-1}n)>0$，故图上 $t$ 是非临界 Lipschitz 函数至多差零测集，coarea 给几乎每层的屏面积零例外。逆追的连接片在层上可数分，有后段者按主攻 §7.1 的前后锥给出二次接触，足以传零集。末层若遇分支，仍只在其几乎处处法向唯一处积分。对每一足够小固定 $h$，所需 $t,t-h$ 都好只去掉时间零测集。因此上述 $h\to0$ 分部不假定 $x$ 方向的逐点光速。

## 11　对任意守恒标签族的推论

在 §9.2 的同一全回返仿射弱图、(F) 及小盒余量下，整个顶图的过去推前至多有一个原子。更强地，凡正测集合 $E$ 满足对任意有界可测标签权 $h$ 都有
\[
          \partial_v(\mathbf1_E h(P_z)\mu_0)=0 ,
\]
则其推前为单一原子，且任何两份此类集合给的是同一个原子。证明按 §9.3 的 Fubini 论证在同一内早层读出两组正面积竖返角标，再用 §9.2。若只有一个由真实终端过去 $P$ 确定的正测纤维，所需无散式由 [主攻 R3-G 定理 13](../OP56-025-GPT标准轮-20261227/R3-G.md) 给出，在该纤维上 $h$ 为常数。

因而可以同时删掉这一个可能的共同过去。余下的几乎每个**有限年龄**端点，若对 $M$ 的余时为正，则其过去能够接上 [R3-C §6](R3-C.md) 的真不完备原初面法线链，年龄趋于无穷。确实，若有严格过去点对 $M$ 时距有限，这正属 §9.3 的 $S$。否则整个开过去包含在 $Q=\operatorname{int}\{d(\cdot,M)=\infty\}$，在 R3-C 定理 6.1 按可数 $o,L$ 覆盖的余项也均有该守恒性质。分别去掉零测部分即可。若顶图所有相关过去均无原子，更无需删去任何正测纤维。这一步没有证明存在一个正测的有界年龄正余时分支。

**使用 §11 时的假设清单。** $r>0$ 物理真空光滑，在有余量的小盒内以
$2dr\,dv+Hdv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv)$
连续非退化且 $W^{1,2}$ 到顶，$H_0=b_0=0,\ H_++|b|^2\lesssim r$，时间取向如 R11-P。全回返指每个顶点都有趋于本点的物理始末点，其间有离开固定稍大图盒的未来因果曲线。(F) 指对固定紧零初相和有限仿射时间窗，入图零线在图时间下的频率平方对仿射参数和初相测度的积分有限，要求每个这样的紧块和窗口均成立。年龄取 $\sup_{w\in P_z}d(\Sigma,w)$，余时取 $\inf_{w\in P_z}\sup_{q\in M}d(w,q)$。正测指顶图内的三维参数测度。严格递增指终端过去集合的包含关系，每根法线都在原物理侧终止。所用较小图紧含于满足上述假设的大图，早晚层和角盘均可留余量。
