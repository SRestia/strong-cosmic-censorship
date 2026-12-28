# R8 C　实际过去的接触。零高度截断与真空切口

UTC 2026-12-27 18:44–19:14。按 [原题及量词](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)，保留完整加权光滑真空初值空间 X、全部允许拓扑、双时向 Baire 剩余与连续非退化且联络局部平方可积的开延拓。只在内侧使用真空。本稿没有使用主攻 R16-L 的同名配对。

## 1　分支结论

[R7-A §9](R7-A.md) 已有实际过去沿有界占用顶弧的单向包含。若 $P$ 是稍早图点的实际过去，想在稍晚的一小段内把 $P$ 同顶图的一个接触点扩到一片。此处解决 [R3-A §4、§7](R3-A.md) 的移动权问题的一种情形。允许实际接触集，不需要全盘正图逼近，不假设 $H_+\lesssim r$ 或 $|b|^2\lesssim r$。用到额外的径向条件，最简单的是径向膨胀有上界。该分支未覆盖一般弱出口。

使用 [R3-L §§1–2](R3-L.md) 的仿射图
\[
 g=2dr\,dv+Hdv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv),\qquad
 r>0,\quad H_0=b_0=0 .
\]
物理侧光滑真空，至顶连续非退化且 $W^{1,2}$。$\partial_v$ 在顶未来，$-\partial_r$ 在内区未来，$y$ 位于连通角盘 $B$，$v\in I$。记
\[
 \mu=\sqrt{\det q},\quad M=\mu q^{-1},\quad
 U=\tfrac12 q^{-1}q_r,\quad \ell=\operatorname{tr}U,\quad
 a=\mu\ell,\qquad\omega=q b_r/2.
\]
假定 $\partial_v\mu_0\le0$ 按分布。符号 $d$ 只指角导数，$\langle\cdot\rangle_R=R^{-1}\int_0^R(\cdot)\,dr$。在每个内紧时角柱选小正 $r_*$，置
\[
 u(v,y)^2=\int_0^{r_*}|U|^2dr,\qquad
 e(v,y)^2=1+\int_0^{r_*}|\partial g|^2dr .
\]
以下先用
\[
 u e\in L^2_{\rm loc}(dv\,dy),\qquad
 r|\ell(r,v,y)|\le k(r),\quad k(r)\to0,\quad
 \int_0^{r_*}k(r)\,\frac{dr}r<\infty .                           \tag{1}
\]
可取任意可测 $k\ge0$。特别，若 $\ell$ 有上界，则由 $\ell_r=-|U|_q^2$ 与固定正层的光滑性，$u,\ell$ 一致有界，(1) 全部成立。

**定理 1。** 令 $R\ge0$ 连续，正区局部 Lipschitz，零集 $I\times C$。在正区满足
\[
 2R_v=-H_R+2 b_R\cdot dR+|dR|^2_{q_R},\qquad
 \partial_v\mu_R-\partial_A(\mu_R b_R^A+M_R^{AB}R_B)\ge0 .         \tag{2}
\]
下标 $R$ 表代值，$R_B=\partial_B R$。则 $C$ 为空或全盘。

(2) 为实际脱开图用的零向及非负未来膨胀条件。与 [R3-L §6](R3-L.md) 比较，此处换掉了对 $H_+$ 的界，也不预给平方接触。正集可有任意多个连通分支。与 [R3-D §1](R3-D.md) 比较，不经过一列处处正且膨胀有号的图。

## 2　两个跨零准备

可局部化至某个接触点附近 $0\le R<h<r_*$ 的内柱，$h$ 任意充分小。由 (2) 及系数有界，
\[
                   R_v\ge c|dR|^2-C_1.
\]
因此在任一短直路 $v\mapsto y(v)$ 且 $|y'|\le1$ 上，$R$ 下降速率不超过常数。先在正集紧含处用固定方向的一阶分布不等式及连续代表，亦可先光滑化再积分。至首个零值用连续性。沿路到距当前角点最近的零点，以单位速度走，得在稍小内柱
\[
                          R(v,y)\le C_2\,\operatorname{dist}(y,C).
                                                                    \tag{3}
\]
这只在靠近 $C$ 时使用。

对 $D=\int_0^R\mu\,dr,\ L=\int_0^R\mu b\,dr$，由 [主攻 R13-P (4)–(5)](../OP56-025-GPT标准轮-20261227/R13-P.md) 的真空恒等式，正区有
\[
       2\partial_vD-\operatorname{div}_y L\ge c|dR|^2-C R e^2 .
\]
$D_v,dD,d_y L$ 由移动积分的链式法则取得。直接由 (2) 有 $|dR|^2\le C(R_v+1)$，先在全体角标的正部沿 v 积分，得到 $dR\in L^2_{\rm loc}$，$R_v\in L^1_{\rm loc}$。以 $(R-\epsilon)_+$ 逼近可得相同的跨零弱导数。$D,L$ 亦然，或先将径向积分下端升到 $\epsilon$，在 $R\le\epsilon$ 置零，再令 $\epsilon\downarrow0$。故上式跨零成立。由 $|L|\le CR^{3/2} e$ 和 $|dD|\le C(|dR|+\sqrt R\, e)$，有
\[
 2\partial_v\log(D+s)-\operatorname{div}_y\frac L{D+s}
                         \ge c\,\frac{|dR|^2}{R+s}-Ce^2 .
\]
配任一非负内支光滑截断，除以 $|\log s|$，用 $\log(D+s)/|\log s|\to-{\bf1}_C$ 与 $C$ 不随 v 变，得内紧柱上
\[
          \int_{\{R>s\}}\frac{|dR|^2}{R}=o(|\log s|).
                                                                    \tag{4}
\]
特别有一列 $\epsilon\downarrow0$ 满足在所需稍大内柱
\[
             \int_{\epsilon<R<2\epsilon}\frac{|dR|^2}R=o(1).
                                                                    \tag{5}
\]
这一步不要求对数本身可积。


## 3　把真空平方用在会变为零的权上

沿 [R3-A §4 (7)](R3-A.md)，设
\[
 P=1-rU,\quad p=d\log R,\quad Z=\omega^\sharp+P q^{-1}p,\qquad
 {\cal L}=\langle\mu P^2q^{-1}\rangle_R=M_R-Ra_Rq_R^{-1}/2,
\quad D_1=M_R-Ra_R q_R^{-1},\quad Y=\langle\mu P Z\rangle_R .
\]
$\sharp$ 用同层 $q$，$P$ 在向量上作用。两矩阵 $\mathcal L,D_1$ 在小高度一致正定。对正区内支非负 Lipschitz 测试 $\psi$，该稿 (7) 写成
\[
 \int\psi\langle\mu|Z|_q^2\rangle_R
 \ \le\ \int c_0\psi+\int d\psi\cdot (W+2Y-D_1p),                \tag{6}
\]
其中 $c_0={\cal C}(r_*),\ {\cal C}=\mu K+\partial_A(M^{AB}\omega_B)$，$K$ 屏高斯曲率，
\[
            W^A=-2\int_R^{r_*}\mu U^{AB}\omega_B\,dr,
            \qquad |W|\le C u e\in L^2 .
\]
确实 $\partial_r{\cal C}=-2\partial_A(\mu U^{AB}\omega_B)$，故固定底迹与从零积至 $R$ 的项合并为这里的 $W$。若 $\partial_v\mu_0\le0$，在 (2) 第二式中以 $\mu_R-\mu_0$ 替换 $\mu_R$ 后仍有同号不等式，其余平方恒等式未变。这里没有对移动权使用任何固定的弱迹上界。

在 $0<r\le h$ 取充分大固定 $A$，使 $D_1\ge (1-Ak(r)/2){\cal L}$ 在 $R=r$ 成立，缩小 $h$ 使 $Ak\le1/2$。对 $0<\delta<h$ 置
\[
 t(r)=\frac\delta{r+\delta}(1-Ak(r)),\qquad
 w(r)=\frac h{h+\delta}\exp\!\left(-\int_r^h t(s)\,\frac{ds}s\right).
\]
则 $r w'/w=t$，并有
\[
 \frac r{r+\delta}\le w(r)\le C\frac r{r+\delta},\qquad
 D_1-t{\cal L}\ge c\,w{\cal L}.                                \tag{7}
\]
第二式由 $1-t-Ak/2=(1-Ak)r/(r+\delta)+Ak/2$ 得。以下系数均在 $R$ 处读，令 $w(0)=0$。取 $\phi=\eta^2$，$\eta$ 固定光滑内支。把 $\psi=\phi w$ 代入 (6)，将 $dw=w t p$ 产生的二次项移到左侧，得
\[
 \begin{split}
 \int\phi w\big\{\langle\mu|Z-tPq^{-1}p|_q^2\rangle_R
                       +t(D_1-t{\cal L})[p,p]\big\}
 &\le \int c_0\phi w+\int w\,d\phi\cdot(W+2Y-D_1p)\\
 &\quad+\int\phi w t\,p\cdot W.                                \tag{8}
 \end{split}
\]
积分默认限于正区。对每个固定 $\delta$，先将 $\psi$ 乘上 $R/\epsilon$ 从 1 到 2 的平滑上升截断。多出导数项的绝对值至多常数倍
\[
 C_\delta\int_{\epsilon<R<2\epsilon}
 |dR|(|W|+|p|+e/\sqrt R).
\]
这里 $|Y|\le C(|p|+e/\sqrt R)$ 由 $\mathcal L$ 的界得。由 (5) 和 Cauchy 此量沿所取列趋零。其余右侧含 $w$ 或 $wt$，固定 $\delta$ 可积，左侧取 Fatou。这证明了 (8) 的跨零用法。$w$ 在每个正紧区 Lipschitz，链式法则在 $w$ 的不可微值对应处取 $dR=0$ 即可。

令
\[
       B_\delta=\int\phi\big\{w\langle |Z-tPq^{-1}p|^2\rangle_R+
                                     w^2t|p|^2\big\}.
\]
由 (7)，左侧控制 $B_\delta$。末项由 $W\in L^2$ 付 $O(\sqrt{B_\delta})$。尚须处理 $w\,d\phi\cdot(2Y-D_1p)$，这里 $t$ 可趋零，不能直接用 $w^2t|p|^2$ 支付。


## 4　消掉测试导数上的未控对数

下述估计局限固定内紧柱。由 (1)、$\ell_r=-|U|^2_q$，
\[
                   |\ell|\le C(1+u^2),\qquad u^2\in L^2.
\]
记 $Z'=Z-tPq^{-1}p$。$|Y|\le C(\langle|Z'|^2\rangle_R^{1/2}+t|p|)$，因而 $Y$ 项为 $O_\eta(\sqrt{B_\delta})$。还用到
\[
 \int |\eta|w\,|D_1-\langle M\rangle_R|\,|p|
                                     \le C_\eta(1+\sqrt{B_\delta}).
                                                                    \tag{9}
\]
确实矩阵差至多 $C(\sqrt R\,u+R(1+u^2))$，第二项乘 $p$ 已在 $L^1$。第一项在 $t\ge1/2$ 由第二个平方费用给出，在 $t<1/2$ 则用
\[
              |p|\le C(\langle|Z'|^2\rangle_R^{1/2}+e/\sqrt R)
\]
及 $u e\in L^1$。这里用 $\langle\mu|Pq^{-1}p|_q^2\rangle_R={\cal L}[p,p]$ 的下界。

下面写 $s=\lambda R,\ 0<\lambda<1$，$d s=\lambda dR$，沿 $\lambda$ 平均就是原径向平均。切口法联络为
\[
           \Omega_s=\omega(s)-U(s)^t ds,\qquad
                       M_s p=\mu_s Z(s)-M_s\Omega_s .
\]
上标 $t$ 指普通转置。第一项已经受控。由 [R3-D §1.3](R3-D.md) 取仿射情形，有
\[
 \begin{split}
 (\Omega_s)_A &={\cal W}_A(s)-\ell(s)\partial_A s
       -\tfrac12 q_s^{BC}\partial_B(q_s)_{CA}+\partial_A\log\mu_s,\\
 {\cal W}_A&=\omega_A+\tfrac12 q^{BC}\partial_B q_{CA}
                                             -\partial_A\log\mu .
 \end{split}                                                       \tag{10}
\]
这里可将该稿径向导数的粗界收紧为
$|\partial_r{\cal W}|\le C|U|(|\partial_y q|+|\omega|)$。事实上
$\partial_r\omega=-\operatorname{div}_q U+d\ell-\ell\omega$，微分另两项时 $d\ell$ 与散度的普通主导数正好消去，余下只含前述两种乘积。所以 $\sup_r|{\cal W}|\le C(1+u e)$。式 (10) 第一行头两项在 $L^1$ 一致有界。

其余各项乘 $M_s$ 后仍是有限和 $B(q_s)\partial_i G(q_s)$，$B,G$ 是光滑函数。由 [R1-L §4](R1-L.md) 的径向原函数恒等式
\[
 \begin{split}
 B_s\partial_i G_s
 &= (B\partial_iG)_{r_*}+\partial_i Q_s+F_s,\\
 Q_s&=\int_{r_*}^s B\partial_rG\,dr,\qquad
 F_s=\int_{r_*}^s(\partial_rB\,\partial_iG-\partial_iB\,\partial_rG)\,dr,\\
 &\hspace{13mm}|Q_s|\le C u,\qquad |F_s|\le C u e .
 \end{split}                                                        \tag{11}
\]
导数 $\partial_i Q_s$ 是移动切口的全导数。以 $w d\phi$ 配对，分部后只需 $|d^2\phi|w |Q_s|$ 和 $|d\phi|w t |p||Q_s|$，由 $u\in L^2$ 合计至多 $C_\eta(1+\sqrt{B_\delta})$。若在正区先截断如 §3，额外项至多 $C_{\eta,\delta}\int_{\epsilon<R<2\epsilon}u|dR|\to0$。以上可先对每个固定 $\lambda>0$ 作，再在截断内积分，(10)、(11) 中各界都与 $\lambda$ 无关。

因此 (8) 右端至多 $C_\eta(1+\sqrt{B_\delta})$。各量在固定 $\delta$ 下有限，可吸收得 $\sup_\delta B_\delta<\infty$。令 $\delta\downarrow0$，$w\to1,t\to0$ 在正区有点态极限，Fatou 给
\[
       \boxed{\quad \int_{\{R>0\}}\eta^2
                    \int_0^1|Z(\lambda R)|^2\,d\lambda\,dv\,dy
                                \le C_\eta .\quad}                \tag{12}
\]
这一步解决的是没有正高度逼近时的全正区估计，不声称单凭 (12) 就有 $\int|p|^2<\infty$。


## 5　用余子式代替对粗角导数的点态估计

关键的额外结构是 (10) 乘 $\mu_s^2 q_s^{-1}$ 后，最后两个导数项合成**单个矩阵的一半散度**。设
\[
     A_s=\mu_s^2 q_s^{-1}=\operatorname{cof}q_s,\qquad
                 A=\int_0^1 A_{\lambda R}\,d\lambda .
\]
这是二维对称余子式。各行散度按 $\partial_B A^{AB}$ 定。逐指标求导逆矩阵，得
\[
 A_s\Omega_s=A_s\big({\cal W}(s)-\ell(s)ds\big)
                                  +\tfrac12\operatorname{div}_y A_s .
\]
因此在正区，取 $\rho=R^2$，有
\[
 \boxed{\quad
       \operatorname{div}_y(\rho A)=\rho F,\qquad
 F=2\int_0^1\big\{\mu_s^2 Z(s)
                      -A_s({\cal W}(s)-\ell(s)ds)\big\}\,d\lambda,
 \quad F\in L^2_{\rm loc}(dv\,dy).\quad}                         \tag{13}
\]
式中 $ds=\lambda dR$。先在正区内紧支撑上取 $\lambda>0$ 计算，再作平均，左侧是 $\mu_s^2 q_s^{-1}p$ 与一半角散度的和乘 $2\rho$。这是无需微分 $q_0$ 的确切公式。

说明右端的二次可积性。首项用 (12)，第二项的 $\mathcal W$ 用 (10) 后的改进界。对于剩余项，
\[
 \begin{split}
 \int_0^1|\ell(s) d s|\,d\lambda
    &\le C\min(1,R(1+u^2))\,|p|,\\
 |p|&\le C\big(\langle|Z|^2\rangle_R^{1/2}+e/\sqrt R\big).
 \end{split}
\]
这里用了 $s|\ell(s)|$ 有界及 $\sup_s|\ell(s)|\lesssim 1+u^2$。因为 $\min(1,R(1+u^2))/\sqrt R\le C(1+u)$，故右端由 (1) 与 (12) 支付。$F$ 在零集置零。$A$ 在整柱连续一致正定，在零集用 $\operatorname{cof}q_0$。由 (3)，(13) 在整柱分布成立。在距 $C$ 小于 $2\epsilon$ 的角带截断，新增误差至多 $C\epsilon^{-1}\sup_{\operatorname{dist}(y,C)<2\epsilon}R^2=O(\epsilon)$。用 Fubini 及可数测试，对几乎每个固定的 $v$，(13) 在角盘成立且 $F(v,\cdot)\in L^2_{\rm loc}$。


### 5.1　平面引理

令 $\rho\ge0$ 局部有界，$A$ 连续对称正定，$\operatorname{div}(\rho A)=\rho F$ 在平面小盘中分布成立，$F\in L^2_{\rm loc}$。若 $x_0$ 属于 $\rho\,dy$ 的支撑，则对每个 $\alpha>0$，存在 $c_\alpha>0$ 使
\[
                  \int_{B_r(x_0)}\rho\,dy\ \ge c_\alpha r^{2+\alpha}
                  \qquad(0<r<r_\alpha).                         \tag{14}
\]
无需任何预给的倍增常数或 Dini 模。只须作固定线性角变换使 $x_0=0,A(0)=I$，即 $x=L y$ 下把矩阵和右端向量换成 $L A L^t,L F$，最后用等价球。

先在稍小内盘取得每个内球的估计
\[
                 \|\rho\|_{L^2(B_s)}\le \frac C s\int_{B_{2s}}\rho .
                                                                    \tag{15}
\]
取紧支截断 $\zeta$，在平面上延零后
\[
  \nabla(\zeta\rho)=\operatorname{div}(\zeta\rho(I-A))
                       +\zeta\rho F+\rho A\nabla\zeta .
\]
施 $\Delta^{-1}\operatorname{div}$，第一项用二阶 Riesz 变换的 $L^4$ 界，后两项用一阶 Riesz 势 $L^{4/3}\to L^4$。不存在额外调和项，因各项皆在平面 $L^4$。得
\[
   \|\zeta\rho\|_4\le C(\|I-A\|_\infty+\|F\|_2)\|\zeta\rho\|_4
                                     +C\|\rho\nabla\zeta\|_{4/3}.
\]
前两范数只取所在小盘，预先缩小即可吸收。于是 $s\le a<b\le2s$ 时
\[
  \|\rho\|_{4,B_a}
    \le\frac C{b-a}\|\rho\|_{1,B_{2s}}^{2/3}\|\rho\|_{4,B_b}^{1/3}
    \le \tfrac18\|\rho\|_{4,B_b}
              +C(b-a)^{-3/2}\|\rho\|_{1,B_{2s}} .
\]
在 $a_j=2s-2^{-j}s$ 上迭代得 $\|\rho\|_{4,B_s}\le C s^{-3/2}\int_{B_{2s}}\rho$，继之即 (15)。用 $B_r$ 的 Whitney 球覆盖，取球半径与至边界距离可比、二倍球在盘内且有界重叠，由 (15) 得
\[
 \int_{B_r}\rho |F|\operatorname{dist}(y,\partial B_r)
             \le C\|F\|_{2,B_r}\int_{B_r}\rho .                    \tag{16}
\]
这一步不可直接将右侧面积换成 $B_{2r}$ 再假定可比。

用向量测试 $V=y(1-|y|^2/r^2)_+$。它在盘内满足 $|V|\le2\operatorname{dist}(y,\partial B_r)$，梯度有统一界。由 (16)、$A(0)=I$ 及连续性，
\[
       \int_{B_r}\rho(2-4|y|^2/r^2)=o(1)\int_{B_r}\rho .
\]
记 $m(r)=\int_{B_r}\rho,\ J(r)=\int_{B_r}(r^2-|y|^2)\rho$，则
\[
             J(r)=(\tfrac12+o(1))r^2 m(r),\qquad
         rJ'(r)/J(r)=2r^2m(r)/J(r)=4+o(1).
\]
支撑条件保证所有小 $r$ 上 $J(r)>0$。从固定小半径向内积分，$J(r)\ge c_\alpha r^{4+\alpha}$，由 $J(r)\le r^2m(r)$ 得 (14)。引理证毕。

### 5.2　定理 1 的结束

若 $C$ 与正区都非空，取相对边界点 $y_0$，在该点附近按 §2 缩柱。对满足 (13) 的任一好时刻，$y_0$ 属于 $\rho\,dy$ 支撑，因正区是开集且零集不随时间改变。(3) 给 $\int_{B_r(y_0)}\rho\le Cr^4$，违反 (14) 取 $\alpha=1$。这完成定理 1。整个论证不计算接触集的拓扑或容量。


## 6　从较早的接触扩到实际过去。普通回返就够

这里不从某一条回返曲线的末点角误差估体积。要测 $P_x$ 本身时，先在 $x$ 的**稍早一侧**取得接触。顶图在仿射标号中写作 $(v,y)$，使用 $V=I_0\times B_0$，$I_0$ 在稍宽时间窗 $I$ 之内，$B_0$ 为有余量的连通角盘。实际过去用固定 $v+\eta r,y$ 的严格类时趋顶线定义，$\eta>0$ 固定，缩图使其严格类时。记 $P_x$ 为其严格过去。取 $t=v-\Lambda r$ 为严格时间函数，$\Lambda>0$ 固定，保留更大图的余量。以下全部局限于这张工作图。

**定理 2。** 设定理 1 的仿射图、底面积非增及 (1) 成立。则存在满角测度集 $Y$，对 $x=(a,y_x)\in V,\ y_x\in Y$ 的全部 $a$ 同时有如下结论。若 $\partial P_x$ 在 $B_0$ 上某一较早非空开时带 $J\Subset I,\ \sup J<a$ 的充分浅物理内区中没有严格负未来膨胀的光滑零上支撑，则 $P_x$ 包含 $J\times B_0$ 每个顶点的真实过去。可允许只在每个内紧块有各自的浅层余量。

若还有普通全回返，$P_x$ 就包含 $V$ 内**每个**顶点的真实过去，以及这些点的所有极限过去。于是满足该假设的 $x$ 共用同一个实际过去。反过来，除固定角零集外，只要 $P_x$ 在 $V$ 中并非最大，**每一个**上述更早时带、每个任意浅的柱体内均出现 $\partial P_x$ 的严格负上支撑。若把 $B_0$ 换为任何含 $y_x$ 的有余量小角盘，该反向结论针对相应小盘的非最大性同样成立。

**证明。** 顶面 $X$ 的空间流在此参数是 $\mu_0\partial_v$，散度为局部测度。严格时轴可将 $(r,v)$ 换成线性坐标 $t=v-\Lambda r,\ x^1=v+\eta r$ 以便应用 [R7-A (48)](R7-A.md)。以全部同标号短弧的均匀角面积测度给出有界占用。取可数有理区间穷尽，得满测 $Y$ 使
\[
          P_{(v,y)}\subset P_{(v',y)}\qquad(v<v',\ y\in Y) .       \tag{17}
\]
特别例外角集不随待比较的过去集改变。这里也可用 [主攻 R13-P §1.3](../OP56-025-GPT标准轮-20261227/R13-P.md) 的固定层结论配合可数早晚层处理一部分时刻。

固定 $x$，置 $P=P_x$。称 $z=(v,y)$ 接触，若 $(0,z)$ 在 $P$ 的图内闭包中。这等价于 $P_z\subset P$。确实任一严格过去点先于某个竖线正深内点，故先于所有充分靠近顶点的内点，由严格窄锥余量即得。反向因竖线每个末段点都还在自己的严格过去集中。接触集相对闭。(17) 使 $J$ 上的 $y_x$ 处处接触。

在 $J$ 及其稍宽的仍早于 $a$ 的时带内，接触沿同标号**向未来**保持，这一步对全体角标成立。从趋于接触点的实际 $P$ 内点接到定义 $P_x$ 的末段，这些曲线在离图或到目标前有固定图时长度。其局部极限不能进入物理内紧块，否则取初始点列以前共用的严格早内点，用整体双曲的紧菱形与起点逃逸相矛盾。故极限沿顶面，$g|_{r=0}=q_0(dy,dy)$ 迫使 $y$ 不变。极限段仍由 $P$ 内点逼近。局部延续到每个所需的较晚时刻，可在每个内紧时角块用统一短步。另一方面，(17) 使接触在 $Y$ 上也向过去保持。因此接触示性在各角标上向未来非减，在几乎所有角标上与时刻无关。

在接触点的同一 $v,y$ 上，**每个充分小的正径深点都在 $P$ 内**。给定该点先斜向稍晚的接触点，取末深趋零，保持角标并使 $dr/dv$ 为充分大的负常数，即可严格到达该晚接触点的邻近内点。可对每个给定正径深独立选取极小晚时差。反之有任意趋零的此类径深点即给接触。以
\[
                 R(v,y)=\inf\{r>0:(r,v,y)\in P\}
\]
表示，局部只在接触点附近取值，角时内盘可使高度任意小。确实先取该点处任意小的正内点再用 $P$ 开性。因 $-\partial_r$ 未来零、$P$ 为过去集，该竖径上在 $R$ 以上的各正深点都在 $P$ 内。零处连续性由开性和非负性给出。

正部依 [主攻 P11.4](../OP56-025-GPT标准轮-20261227/R11-P.md) 的局部内侧论证有 (2)。说明不需其锥差上界的部分。$\partial P$ 是内侧无时序图，每个物理边界点有一条未来生成线，可用趋于它的 $P$ 内点通向代表竖线的实段取极限。这样的生成线不能在脱开处径向，否则一直延续至顶，使该角时点接触。径向段若含于边界也由内区测地唯一性及无时序性得到同一矛盾。故每根径向线至多有一个物理边界点，附近正图由开闭夹逼连续。每个正内紧块上的生成方向一致横截，短未来锥给光滑径深上支撑，局部半凹，因而局部 Lipschitz 且几乎处处满足零向式。第二个散度式在二阶展开点的绝对连续部是屏幕膨胀乘正面积密度。若该处严格负，用角截面二次上支撑或横截时空中的未来侧二次支撑，向过去短推即得严格负膨胀的光滑零上支撑，可取二阶点中的几乎处处非生成端点，如 [主攻 R10-H §8](../OP56-025-GPT标准轮-20261227/R10-H.md)。角 Hessian 的奇异部由半凹性及负系数给非负贡献。这里都在物理正深内做，不用顶面 Hessian。

定理 1 所需的乘积接触条件可以精确地放宽为刚才所得的两条方向性质。确实 (3) 只用从某时刻的接触保持到稍晚，(4)–(5) 只用接触示性几乎处处与时刻无关。对角弱导数及 (13) 的跨零测试可逐个好时刻使用该时刻的闭接触集。在靠近相对边界点的每个小柱中，若同一时刻有零点和正点，向未来短时仍保持这个零点，而该正点由连续性仍正，故能在此短时内选 (13) 的好时刻，按 §5.2 矛盾。于是各时刻接触角集相对开且闭，因含 $y_x$ 而全满。这给第一项。

最后使用普通全回返。只须用较早时带内的回返。任取其中一个顶标号 $(v,y)$，实际回返终点未必在同一条竖线上。但可先将时刻选在 $J$ 内，再使始末点都在 $J\times B_0$ 上方的浅层。现在该处所有顶点的竖线末段均在 $P$ 内，故回返的**实际末点**在 $P$ 内。具体地，任一该末点在其自身严格类时竖线末段以前，故属于该竖线的真实过去。回返的出发腿离图前的极限沿同一角标向未来，故使同一角标上更晚顶点接触。这里可先把工作时窗取得小于固定外出余量。也可先沿第一小段得接触，向前扩张整个开时带，反复用该开时带内的实际回返，以固定小步走到所需较晚时刻。要达到 $J$ 以前的标号，可用 (17) 先取 $Y$ 中的角标，再用接触闭性。故 $V$ 内所有真实过去均含于 $P$。若内点趋于 $V$ 中任意顶点，其严格过去在充分晚时含于对应竖线过去，进而含于 $P$，极限开过去集亦同。证毕。


## 7　径深 Dini 项的替换

(1) 的第二组条件可整体删去，换成关于此张真实图的一条附加条件
\[
                      (1+u^2)|dR|\in L^2_{\rm loc} .              \tag{18}
\]
尤其若角斜率在接触区附近有界，只需 (1) 的第一项 $u e\in L^2$。不要求 $R_v$ 的额外正则性。仍在 §2 缩小高度，使 $R|\ell(R)|$ 一致充分小，这由 $\log\mu$ 的一致连续、径向凹性和在 $R/2,R,2R$ 的割线比较自动成立。

取 $t=\delta/(R+\delta),\ w=R/(R+\delta)$，不使用 $k$。仍有 (8) 左侧的精确恒等展开。若 $R\ge\delta$，则 $D_1-t{\cal L}\ge c w{\cal L}$ 由上面的统一小量成立。若 $R<\delta$，只在
\[
                 R|\ell(R)|>c_0 w
\]
上可能失效，$c_0$ 固定充分小。在此坏集 $|\ell(R)|\ge c_0/(2\delta)$。补足左侧所需的正量至多
\[
 C\int_{\rm 坏}\phi\,w R|\ell(R)|\,|p|^2
       \le C\int_{\rm 坏}\phi\,\delta^{-1}|\ell(R)|\,|dR|^2
       \le C\int_{\rm 坏}\phi(1+u^2)^2 |dR|^2 .
\]
按 (18) 一致有界。§§4–5 及定理 2 其余证明不变。这里没有把正区内紧片的局部 Lipschitz 性误作 (18)。

### 7.1　可在单个时间切口使用的结果

(13) 还可用于 [R3-D §1](R3-D.md) 的正图列。仅叙述当前仿射情形。给定任意一列内正高度图 $R_j$，位置有共同上界，正区局部 Lipschitz，切口未来膨胀非负，局部一致趋于连续 $R_\infty$。本段不需各图为零图，也不需 (1) 的 $k$ 条件。由 R3-D (4) 或 R1-L (8) 得 (12) 具有统一界。假设 $u e\in L^2$，则 (13) 右端 $F_j$ 的 $L^2$ 范数在小高度内柱上一致有界，所用 $R|\ell|$ 上界自动成立。矩阵 $A_j$ 和 $\rho_j$ 局部一致收敛，弱收敛子列给极限式 (13)。故几乎每个固定 $v$，$R_\infty$ 不能在其正角区的相对边界点具有任何正幂上界。特别若 $R_\infty$ 只在每个零点处有一个可依点的角 Hölder 上界，那么几乎每个固定 $v$ 的零角集是全盘或空集。旧的正图列 Frostman 检验单独只排除了正一维 Hausdorff 测度的幂次接触。


## 8　光学横截不必仿射。切口曲率的精确传递

本节单独采用 [R3-D §§1–1.3](R3-D.md) 的符号。横截 $v$ 光学，$r$ 不要求仿射。写
\[
 g=2a\,dr\,dv+Hdv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^Bdv),
 \quad a>c>0,\qquad r>f(v,y).
\]
$f$ 为 Lipschitz 零图，内侧光滑真空且至顶 $C^0\cap W^{1,2}$。上式 $a$ 表 lapse。保留 $\mu,M$，改用
\[
 U=q^{-1}q_r/(2a),\qquad \ell=\operatorname{tr}U,\qquad
 2a\omega=q b_r-da,\qquad N=a^{-1}\partial_r .
\]
设顶面未来面积散度非正，即 R3-D (1) 左侧 $\le0$。本节取较简的条件 $\ell\le C$，故 $u,\ell$ 一致有界，$u^2,e^2$ 按 §1 将下限改为 $f$。每个内紧柱可选一固定正内层 $r_*$，各式仅在小柱使用。假设 $R\ge f$ 连续，脱开集内局部 Lipschitz，切口膨胀 $\Theta_R\ge0$，其表达式为 R3-D (2)。令
\[
 D=\int_f^R a\,dr,\qquad \int_f^{h_\lambda}a\,dr=\lambda D,\quad
      0<\lambda<1.
\]
假设 $dD\in L^2_{\rm loc}$，且每个内紧柱有一列 $\epsilon\downarrow0$ 使
\[
                   \int_{\epsilon<D<2\epsilon}|dD|^2/D=o(1).
                                                                    \tag{19}
\]
本节只需这个跨零输入，不声称已把一般 $a$ 的零图方程接到 (19)。

**定理 3。** 上述条件给
\[
       \int_{\{D>0\}}\eta^2\!\int_0^1
                   |\Omega_{h_\lambda}+d\log D|^2\,d\lambda\,dv\,dy
                     \le C_\eta,\qquad \Omega_h=\omega(h)-a_h U(h)^t dh .
                                                                    \tag{20}
\]
在几乎每个固定 $v$，若 $D$ 在相对零边界点有正幂角上界，则该边界点不可能存在。特别乘积接触、$D\lesssim\operatorname{dist}(y,C)^\alpha,\ \alpha>0$ 时仍只有全或空。这个版本不需把 lapse 变为常数之后的度量仍有一阶平方可积。

### 8.1　移动切口的曲率

记 $K_h$ 为切口屏度量的 Gauss 曲率，令
\[
 {\cal C}_h=\mu_hK_h+\operatorname{div}_y(M_h\Omega_h).
\]
对任一在正物理内的切口有
\[
 {\cal C}_h={\cal C}_{r_*}
 -\operatorname{div}_y\left\{
   \int_{r_*}^h(2a\mu U q^{-1}\omega+\ell M\,da)\,dr
                   +(\ell M)_h a_h\,dh\right\}.                    \tag{21}
\]
末项的 $dh$ 是全角导数，积分内 $da$ 在固定 $r$ 求。先取光滑切口，采用局部仿射参数 $\xi=\int_{r_*}^r a\,dr$，$\omega^\flat$ 记固定 $\xi$ 切口法联络。对沿 $sN$ 的变分，
\[
        \delta_s {\cal C}=\operatorname{div}_y
                    (-2s\mu Uq^{-1}\Omega-\ell M\,ds) .
\]
确实在当前切口重置仿射零层，常 $s$ 用 R3-L (3) 的径向式并保留在散度内。一般 $s$ 的曲率变分为 $\operatorname{div}_y M(\operatorname{div}_q(sU)-d(s\ell))$，$\Omega$ 的新增变化 $-U^t ds$ 消掉 $U^t ds$ 项。记 $J=\int_{r_*}^h a\,dr$。沿切口 $\xi=\theta J,\ 0<\theta<1$ 积分，代 $\Omega_{\theta J}=\omega^\flat(\theta J)-\theta U^t dJ$ 及
$\partial_\xi(\ell M)=-2\mu U^2 q^{-1}$，后式见 R3-A §4。散度内变化为
\[
            -2\int_0^J \mu U q^{-1}\omega^\flat\,d\xi
                                          -(\ell M)_h\,dJ .
\]
回到 $r$，$\omega^\flat=\omega+U^t\int_{r_*}^r da\,dr$。新增积分以 $\partial_r(\ell M)$ 分部，端项消去 $dJ$ 中的角积分，即得 (21)。在内紧正带，此式对连续 $W^{1,2}$ 切口按光滑逼近成立，曲率密度用局部正交标架联络的外微分读，只有一阶量。

### 8.2　带权平方和余子式

令 $p=d\log D,\ Z=\Omega_h+p$，这里 $Z$ 用协变角分量，$h=h_\lambda$。按 R3-D (5) 对仿射比例积分，在正区任取非负内支测试 $\psi$，有
\[
 \int\psi\int_0^1 Z^t M_h Z\,d\lambda
 \le \int_0^1 \left({\cal C}_h[\psi]
             +\int d\psi\cdot M_h(2Z-p)\right)d\lambda .          \tag{22}
\]
为核实底限，可先用 $f+\sigma$ 代 $f$，在正内带变分，再取 $\sigma\downarrow0$ 使 $\sigma\int|\partial g(f+\sigma)|^2=o(1)$。R3-D (2) 的余项在底由顶图零向与径向 Cauchy 得 $L^1$ 趋零，散度项以 $\psi/\int_{f+\sigma}^R a\,dr$ 配对趋于非正，分母在测试支撑有统一下界，逆数强 $W^{1,2}$ 收敛。底面积散度与此非负连续测试的配对可先光滑化。代入 (21) 后用
\[
             a_h dh=a_f df+\lambda D p-\int_f^h da\,dr              \tag{23}
\]
即可过极限。具体地，$h$ 的相应近似对每个固定 $\lambda>0$ 在内紧正区连续且强 $W^{1,2}$ 收敛，(21) 内积分与固定项以 $C(1+e)$ 控制，因 $u,\ell$ 有界。$Z$ 一次项可用 $\int_0^1|Z|^2d\lambda\le C_{\rm loc}(1+e^2)$，在正区的固定内紧集成立。对近似底同样成立，由 (23)、$|dD|\lesssim_{\rm loc}1+e$ 及 $u$ 有界。故删去 $\lambda$ 近零段只付平方根长度，左边取 Fatou。测试可取连续 $W^{1,2}$ 内支，正区用逼近即可。

(22) 右端因此为
\[
  \int c_0\psi+\int d\psi\cdot
        \{W+2\int_0^1M_h Z\,d\lambda-(\bar M-T)p\},
  \qquad \bar M=\int_0^1 M_h\,d\lambda,\quad
  T=D\int_0^1\lambda(\ell M)_h\,d\lambda ,
\]
其中 $|W|\le C(1+e),\ |T|\le C D$。取 $w=D/(D+\delta),\ t=1-w$，于是 $\bar M-T-t\bar M\ge c w I$，只须 $D+\delta$ 足够小。用 $\psi=\eta^2 w$，按 §3 先截去 $D<\epsilon$，由 (19) 支付。截断误差中一次的 $Z$ 项可用
\[
       \int_0^1 |Z|\,d\lambda\le C(|p|+(1+e)/\sqrt D)
\]
估计，直接用 (23) 以及 $u$ 有界。配方后要控制的两项恰为
\[
             \int\eta^2\big(w\int_0^1|Z-tp|^2d\lambda+w^2t|p|^2\big).
\]
在 $w d(\eta^2)$ 项中，$T p$ 已在 $L^2$，$\bar M p=\int M_h(Z-\Omega_h)d\lambda$。对 $\Omega_h$ 用 (10) 将 $\ell(s)ds$ 改成 $a_h\ell(h)dh$。由 R3-D §1.3 在径向微分 $\mathcal W$ 时，仍只有 $O(|U|(|\partial_y q|+|\omega|+|da|))$，故 $\sup|\mathcal W|\lesssim1+e$。用 (23)、(11) 分部，余同 §4，得到 (20)。

最后 (13) 换成 $\rho=D^2,\ A=\int_0^1\operatorname{cof}q_h\,d\lambda$ 即可，首项用 $\mu_h^2 q_h^{-1}Z$。$F\in L^2$ 由 (20)、(23)、$dD\in L^2$ 和 $\ell$ 有界成立。跨零用 $D/\epsilon$ 的光滑截断，额外项总量至多 $C\epsilon\int|dD|$。平面引理排除所述零点。证毕。


### 8.3　非仿射图上自动取得 (19) 的一项情形

若 $f=0,\ H_0=b_0=0$，$R$ 为 (2) 的非仿射版本，即
\[
      R_v=b_R\cdot dR+\tfrac12 a_R |dR|^2_{q_R}-H_R/(2a_R),
      \qquad \Theta_R\ge0 ,
\]
且
\[
                 H_+(r,v,y)\le r\,G(v,y),\qquad
                 G\in L^1_{\rm loc}(dv\,dy),                     \tag{24}
\]
则每个接触示性几乎处处不随 $v$ 变化的内柱自动满足 (19)。这不要求 $L\log a$ 的下界，$b$ 也不用点态速率。由 $|b_R|^2\le R e^2$ 得
\[
       R_v\ge c|dR|^2-C R(G+e^2).
\]
先如 §2 得到跨零弱导数，除 $R+s$ 后按 §2 对 $\log(R+s)$ 直接分部。于是 $\int_{R>s}|dR|^2/R=o(|\log s|)$。因 $D\asymp R$ 且 $|dD|\le C(|dR|+\sqrt R e)$，得到同一个 $D$ 的估计，从而 (19)。在接触向未来逐点保持时，(3) 仍由有界系数直接得出，定理 3 遂给全接触或无接触。对实际过去，若另有 (17)，则 §6 结论在 (24) 的非仿射图同样成立，(17) 也可如原来用 R7-A 取得。切口 $a_h$ 有统一正下界，严格斜向余量、顶流和前后时序均无变化。

特别在 $H_+\le Cr,\ \ell\le C$ 的非仿射光学图，这比 [R3-L §8](R3-L.md) 少用 $L\log a\ge-C$，不需已知二阶接触率。一般非仿射时未由原假设推出 (19)，(24) 也仍是附加条件。


## 9　收卷范围与后续入口

**可合并的二择。** 在定理 2 的图及普通全回返下，记
\[
                         P_{\max}=\bigcup_{z\in V}P_z .
\]
不预设它本身就是某个 TIP。若某个顶片中有正三维测度的 $x$ 在任意一个较早带满足定理 2 的无负支撑条件，则其中除零集外全有 $P_x=P_{\max}$。此时它确为一个实际终端过去。也可对一个固定时层说正角面积及相应几乎处处。反之，若 $P_{\max}$ 的纤维为零测，则几乎每个 $x$ 的物理边界 $\partial P_x$ 在任意较早带、任意浅层都有实际严格负膨胀上支撑。无须给不同 $x$ 的支撑标号作联合可测选择。因角例外预先固定，后一结论对同一点的所有早带同时成立。几乎处处的陈述可按完备测度，$P_x=P_{\max}$ 也可用可数内点的过去成员值检验。

这与 [主攻 R12-P §11](../OP56-025-GPT标准轮-20261227/R12-P.md) 的连续点路线不同。这里不先假设 $x$ 是连续点或竖线回返点。若有正测最大纤维及一个有限点源时距，则可接 [主攻 R16-F 命题 1](../OP56-025-GPT标准轮-20261227/R16-F.md) 的无散结论。反向二择的负支撑属于较小的实际 $P_x$，没有理由改当作 [主攻 H120](../OP56-025-GPT标准轮-20261227/R10-H.md) 要求的较大 $Q$ 在 $\overline{P_x}$ 之外的支撑。这里只把较小过去的负支撑定位到任意指定的更早浅带。

**仍缺。** 一般原图没有自动给出无焦光学横截、可用的径向能量耦合、(1) 或相应替换，顶面积非增亦按假设使用。即使有这里的几何二择，从任一支到原 $X$ 内的实际扰动与双时向剩余集仍有断点。没有得到题设下的完整证明或非贫乏反例。正文为本轮分支研究稿，未作独立终审。
