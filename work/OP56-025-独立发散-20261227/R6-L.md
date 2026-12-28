# R6 负责人　只在可测零支上检验陡峭时间

2026-12-27 UTC。接 [交接](交接_HTTP_20261228.md)、[R14-J §§1、3–5](../OP56-025-GPT标准轮-20261227/R14-J.md) 和 [R14-G §§13、16](../OP56-025-GPT标准轮-20261227/R14-G.md)。下面用主攻两稿的真空符号计算和三维奇核估计。目标是将可见支的指标放入真空通量之前，不要求它有内点。这里给出一个有额外条件的结论，原题没有给这个条件。

## 1　可直接使用的结论

原光滑坐标中弱未来顶为 $t=f(x)$，$x\in\mathbb R^3$，$f$ 局部 Lipschitz，$w=f(x)-t>0$ 为光滑真空内侧，至顶度量连续非退化且 $W^{1,2}$，$dt,\partial_t$ 均一致类时。令
\[
 G=\sqrt{|\det g|}\,g^{-1},\quad p=Df,\quad \nu=p_i dx^i-dt,\quad
 X=(G_0\nu)^{\rm space},\quad C_0=G_0[\nu,\nu]\le0 .
\]
下标零表示取顶迹。考虑非负局部有界可测密度 $m$，允许在任意大的一部分消失。假定
\[
 m C_0=0,\quad Y=mX,\quad q=m p,\qquad
 \operatorname{div}Y\in{\cal M}_{\rm loc},\qquad
 dq\in{\cal M}_{\rm loc}+H^{-1/2}_{\rm loc}.                     \tag{1}
\]
这里 $q$ 视作一形式，$(dq)_{ij}=\partial_iq_j-\partial_jq_i$。在应用中只要取到与目标集有正测重合的一个这样的权。

**定理 1。** 设物理内 $T$ 局部 Lipschitz，向未来递增且 $-g^{-1}[dT,dT]\ge1$。设 $h$ 为局部 Lipschitz 函数，$Y\cdot Dh\le0$ 几乎处处，常数足够。则
\[
 \left|\left\{x:m(x)>0,\ T(f(x)-0,x)=h(x),\
                 \int_0^{w_0}|T_t(f(x)-w,x)|^2dw<\infty\right\}\right|=0 .
                                                                    \tag{2}
\]
对 $E$ 上的等值，若 $m\ge c>0$ 于 $E$，则任意 $\eta>0$，有 $K<\infty$，使每一充分小 $s>0$ 在 $E$ 内除去体积至多 $\eta$ 后，从 $T=h-s$ 到顶的竖向坐标高度都不超过 $K s^2(1+|\log s|)$。逐个内紧小盘使用。

**可见集的用法。** [R14-J 命题 1](../OP56-025-GPT标准轮-20261227/R14-J.md) 已给最大初影半径无界集或年龄无界集 $W$ 的 $m=\mathbf1_W$ 满足 (1) 前三项。最后一项在 $W$ 有局部有限周长时自动成立。甚至只要所测块和某个有限周长子集 $E\subset W$ 有正测重叠就够。确实取光滑等界逼近 $\chi_j\to\mathbf1_E$，$\int|D\chi_j|$ 一致有界。对 $\chi_j\mathbf1_W X$ 取散度、对 $\chi_j df$ 取外微分，分布极限都是局部有限测度。这里不须在奇异测度上指定指标值。于是 $m=\mathbf1_E$ 可用。一般还可用 $m=\mathbf1_W b$，但要另核 (1)。[R8-G §3](../OP56-025-GPT标准轮-20261227/R8-G.md) 在不同的前沿测试中也用过有限周长，此处不加该稿 (9) 的小深度尾。

## 2　三维散度及旋度的截断半阶估计

记 $\delta v=v(y)-v(x)$。在 (1) 下
\[
 \delta Y\cdot\delta q\ge c|\delta q|^2-C|\delta G_0|^2,\qquad
 |\delta m|+|\delta Y|+m(x)|\delta p|
                      \le C(|\delta q|+|\delta G_0|).            \tag{3}
\]
为看清这个事实，置 $A=G_0^{ij}$、$b=G_0^{it}$、$a=-G_0^{tt}>0$。因 $m C_0=0$，
\[
  m=\frac{-b\cdot q+\sqrt{(b\cdot q)^2+a A[q,q]}}a,\qquad
  Y=Aq-bm .
\]
此式在 $q=0$ 同样成立，$m$ 对 $q$ 一致 Lipschitz，对矩阵变化的代价为 $C|q||\delta G_0|$。固定矩阵时令 $D=A+bb^t/a$，则 $Y=Dq-b|D^{1/2}q|/\sqrt a$。由于 $b^tD^{-1}b/a<1$ 且离一有统一余量，得强单调性。再换矩阵用 Young 即得 (3)，末项直接作差。

**引理 2。** 若有界的 $Y,q$ 满足 (3) 前式及 $|\delta Y|\le C(|\delta q|+|\delta G_0|)$，$G_0\in H^{1/2}_{\rm loc}$，并有 (1) 的散度及外微分条件，则每个内紧盘上
\[
 \|\Delta_h q\|_2^2+\|\Delta_h Y\|_2^2\le C |h| .               \tag{4}
\]
而且对 $\epsilon=2^{-N}$ 可取光滑 $0\le \rho\le1$，任给小的固定漏失体积，在其外 $\rho=1$，且
\[
 \begin{split}
 &\int |D\rho|+\|\operatorname{div}(\rho Y)\|_{\mathcal M}
                                                   \le C(1+N),\\
 &[\sqrt\rho]_{H^{1/2}}^2+
    \iint_{|x-y|<r_0}\frac{\rho(x)(|\delta q|^2+|\delta Y|^2)}
                       {(|x-y|+\epsilon)^4}\,dx\,dy\le C .        \tag{5}
 \end{split}
\]
代价可依漏失体积和稍大盘。重点是不用 $\operatorname{curl}q=0$。

**粗界。** 先用光滑非负帽同时乘 $q,Y$，在稍大盘为一。扩大到全空间后 (3) 的误差资料可增加帽自身及在其支集附近等于 $G_0$ 的紧支半阶延拓。确实对两点把同一较小帽值提出，余项按帽差和原场的有界性估计。写 $\sigma=\operatorname{div}Y,\ dq=\lambda+R$，其中 $\sigma,\lambda$ 为有限测度，$R\in H^{-1/2}$。以下使用紧支化后的分解。

取光滑偶径向概率核 $\varphi$，紧支、在零附近有正下界，$\varphi_d(z)=d^{-3}\varphi(z/d)$。置
\[
 L_d=\iint\varphi_d(x-y)\,\delta Y\cdot\delta q,\qquad
 S_d=\iint\varphi_d(x-y)(|\delta q|^2+|\delta Y|^2).
\]
由 (3)，$S_d\le C(L_d+d)$。取径向紧支核 $K_d$ 使 $\Delta K_d=\varphi_{2d}-\varphi_d$，即缩放 Newton 势，紧支由零总量。令 $B_{ij}=(\Delta K_d)\delta_{ij}-\partial_i\partial_j K_d$。交换卷积有
\[
 -\tfrac12(L_{2d}-L_d)=\int q\cdot(DK_d*\sigma)
        +\sum_{ij}\int Y_i\,\partial_j K_d*(dq)_{ji}.             \tag{6}
\]
这是 $B*q$ 的逐分量公式。两种测度项均为 $O(d)$，因 $\|DK_d\|_1\le Cd$。对 $R$ 有
\[
 \|DK_d*Y\|_{H^{1/2}}^2\le C(d^2\|Y\|_2^2+d S_d).
\]
确实 $\widehat{DK_d}=d\,O_M(\min(d|\xi|,1)(1+d|\xi|)^{-M})$，且 $1-\widehat\varphi(d\xi)\gtrsim\min(d^2|\xi|^2,1)$。故 $|L_{2d}-L_d|\le C(d+\sqrt{d S_d})$。由 $L_{0+}=0$ 作二进求和，$S^*(d)=\sup_{r\le d}S_r$ 满足 $S^*(d)\le C(d+\sqrt{d S^*(d)})$，从而 $S_d\lesssim d$。对 $|h|\le d$，在两个中心周围半径为定倍 d 的交球内插一中间点，取均值并积分即得 (4)。这一步和 [A 席 §2](R6-A.md) 同样使用两相邻尺度的紧支 Newton 核，A 席另得无旋度前提的单侧估计。


**加权界。** 令 $\mu=|\sigma|+\sum_{ij}|\lambda_{ij}|$，以 $K_\epsilon(z)=(|z|^2+\epsilon^2)^{-1}$ 作势，$\rho=\beta(K_\epsilon*\mu)^2$，$\beta$ 光滑非增，$[0,M]$ 为一，$[2M,\infty)$ 为零。由 [R14-G (62)、(65)](../OP56-025-GPT标准轮-20261227/R14-G.md) 得 (5) 的漏失体积、导数及 $\sqrt\rho$ 估计。前者用局部 $L^1$ 及 $M$ 大，导数用核梯度的局部 $L^1$，半阶平方用 $|D| K_\epsilon$ 为常数倍 Poisson 核和 $1-\beta$ 的单调 Lipschitz 性。三维为这里的底维数。

取 $\psi$ 为光滑内支帽的平方，$W=\psi\rho$，$E$ 为 (5) 的双积分改权 $W$。将 $K_\epsilon$ 在固定小球内以光滑偶帽局部化，记成 $K$，$L=\Delta K$，$H=D^2K$，$B=LI-H$。与 [R14-G (78)–(80)](../OP56-025-GPT标准轮-20261227/R14-G.md) 相同，
\[
 \begin{split}
 c E-C
   &\le \iint W(x)L(x-y)\,\delta q\cdot\delta Y\,dx\,dy\\
   &=-2\int W q\cdot(DK*\sigma)
     -2\sum_{ij}\int W Y_i\,\partial_j K*(dq)_{ji}
       +O(1+\sqrt E).                                             \tag{7}
 \end{split}
\]
核的中心负部用 (4) 支付，因 $L=2(|z|^2-3\epsilon^2)/(|z|^2+\epsilon^2)^3$ 于小球。每一换位只出 $|\delta W|$ 乘 $|\delta q|+|\delta Y|$，用
$|\delta W|\le(\sqrt{W(x)}+\sqrt{W(y)})|\delta\sqrt W|$
和半阶平方支付。与该稿唯一实质区别是保留 $B*q$ 并用 (6) 的公式。

对 $|\omega|\le\mu$ 的签名测度和 $V=q,Y$，逐分量有
\[
       \left|\int W V\cdot(DK*\omega)\right|\lesssim_M 1+\sqrt E.
                                                                    \tag{8}
\]
即 [R14-G §13.2](../OP56-025-GPT标准轮-20261227/R14-G.md) 的奇核估计。具体地，固定输入点 $y$，二进壳 $d\gtrsim\epsilon$ 在 $B_{Cd}(y)$ 遇 $\rho>0$ 方为有效。选最小有效壳的一见证点，用该点的势界得
$\sum_{d\ {\rm 有效}}\mu(B_{C'd}(y))/d^2\le C_M$，也可从这个壳向所有大尺度求和。将 $V$ 换为 $B_{3d}(y)$ 均值后，奇核可减去远场势给出的常值权。近场平均费用 $\lesssim\mu(B_{4d}(y))/d^2$，远场差为同一量在更大尺度上乘几何衰减后的和，均可求和。换均值误差按 $x$ 先计，令 $m_d(x)=\mu(B_{2d}(x))/d^2$。Cauchy 第一因子平方为 $O(1+E)$，第二个为
$\sum_d\int Wm_d^2\,dx/d\lesssim\int\sum_{d\ {\rm 有效}}\mu(B_{4d}(y))/d^2\,d\mu(y)$。中心球用绝对核积分。故 (8) 同时处理两种测度。

剩下的 $R$ 项也为 $O(1+\sqrt E)$。由乘积差分，
\[
  \iint \frac{|\delta(WY)|^2}{(|x-y|+\epsilon)^4}\,dx\,dy
                    \lesssim 1+E,\qquad
  \|DK*(WY)\|_{H^{1/2}}\lesssim1+\sqrt E .
\]
第二式可先不截断原核，用 $\widehat{K_\epsilon}=c|\xi|^{-1}e^{-\epsilon|\xi|}$ 和
$\int (1-\cos(h\cdot\xi))(|h|+\epsilon)^{-4}dh\gtrsim\min\{|\xi|,\epsilon^{-1}\}$。截断差的梯度核及其一阶导在避开零点后一致 $L^2$，对紧支 $WY$ 用其 $L^1$ 界。代回 (7) 吸收，得 (5)。∎

## 3　密度可以退化为零

取 $\epsilon=2^{-N}$，在前节稍小盘置 $b=\rho m$，$Z=bX=\rho Y$。从 (3)–(5)，不需要 $p$ 在整个盘的半阶差商，已有
\[
 \begin{split}
 &\|\operatorname{div} Z\|_{\cal M}\lesssim 1+N,\qquad
 \iint\frac{|\delta b|^2+b(x)^2|\delta p|^2+|\delta Z|^2}
                       {(|x-y|+\epsilon)^4}\lesssim 1 .          \tag{9}
 \end{split}
\]
积分限在内盘，常数不依 $N$。并有 $b C_0=0$，$Z\cdot Dh\le0$。注意 (9) 是 $b^2$ 权，在 $m$ 很小时不能换成 $b$。

以下复核 [R14-J §4](../OP56-025-GPT标准轮-20261227/R14-J.md) 所需各步，特别是 (9) 的平方权、非零邻点及不连续测试。记 $P_w$ 为标准紧支空间平滑，$b_w=P_w b,\ p_w=P_w p$。对 $r\ge\epsilon$，
\[
 \begin{split}
 &\int_\epsilon^{w_0}\!\!\int
   \left(|D_{w,x}b_w|^2+b_w^2|D_{w,x}p_w|^2+
      \frac{|b_w-b|^2+b_w^2|p_w-p|^2}{w^2}\right)\,dx\,dw\lesssim1,\\
 &\fint_{|h|<r}\!\!\int
       (|\Delta_h b|^2+b(x)^2|\Delta_h p|^2+|\Delta_h Z|^2)\,dx\,dh
                                                               \lesssim r .
                                                                    \tag{10}
 \end{split}
\]
第一式中 $b_w^2$ 用 $2b^2+2|b_w-b|^2$，第二部分用 $|p_w-p|+w|D_{w,x}p_w|\lesssim1$。每个零均值导核都可减去中心值，按尺度积分即 (9)。第二式含半径小于 $\epsilon$ 时将右端换成 $C\epsilon$ 的平滑尺度版本，后文只需 $r\ge\epsilon$。特别有
$\|P_\epsilon Z-Z\|_2\lesssim\sqrt\epsilon,\ \|P_\epsilon Z\|_{H^{1/2}}\lesssim1$
及对 $b$ 相同的界。

**有限带。** 用 [R8-F (66)–(68)](../OP56-025-GPT标准轮-20261227/R8-F.md) 的原坐标通量，归一取一，在求散度前将 $\widetilde T,\widetilde U$ 和动量通量整体乘 $b_w$，记带帽。$C(w,x)=G(w,x)[\nu,\nu]$。由 (10) 和径向 Hardy，
\[
 \begin{split}
 &|\operatorname{div}\widehat T|+|\operatorname{div}\widehat U|
       +|\hbox{动量源}|
       \lesssim(1+|\partial g|+|D b_w|+b_w|D p_w|)|\partial g|,\\
 &|\widehat T^w+b\,\partial_w C|+|\widehat U^w|
       \lesssim (|G(w)-G_0|+|b_w-b|+b_w|p_w-p|)\,|\partial g|.
                                                                    \tag{11}
 \end{split}
\]
第一行在 $w\ge\epsilon$ 一致可积，第二行除 $w$ 后一致可积。尤其在 $b=0$ 的点，直接用 $b_w=|b_w-b|$，不需要邻点零顶。$D$ 在本式包括体内导数，动量约束本身只取切向散度。取 $\mathcal K_\epsilon=-\langle\widehat T^w\rangle_{[\epsilon,2\epsilon]}$。

将 [R14-J (23)](../OP56-025-GPT标准轮-20261227/R14-J.md) 的 $\rho,Y$ 分别换成 $b,Z$。存在 $l_N=\sum_{j\le N-2}l_j$，使
\[
 \begin{split}
 \left|\int\phi(\mathcal K_\epsilon-Z\cdot D l_N)\right|
      &\lesssim (1+N)\|\phi\|_\infty+\sqrt\epsilon\|D\phi\|_2,\\
 \|l_j\|_2+r_j\|Dl_j\|_2&\lesssim\sqrt{r_j}\,d_j,\qquad
 \sum_jd_j^2\lesssim1,\qquad
 \|l_j\|_\infty+r_j\|Dl_j\|_\infty=o_{j\to\infty}(1),             \tag{12}
 \end{split}
\]
其中 $r_j=2^{-j}$。这里需要说明三个涉及零权的细节。

1. 在输出点 $x$ 冻结 [R8-F (50)、(52)](../OP56-025-GPT标准轮-20261227/R8-F.md) 的全部符号，两边同乘 $b(x)$，在 $b(x)=0$ 两边都置零。符号除该因子外在零平面参数紧集上平滑，预先光滑延拓到其余有界参数并取截断。写回真通量时，任何零阶系数的差都以
\[
 |b_w(y)-b(x)|+b(x)(|G(w,y)-G_0(x)|+|p(y)-p(x)|+|p_w(y)-p(y)|)
\]
控制。对 $w\in[\epsilon,2r_j]$，在以 $x$ 为中心、尺度 $r_j$ 的快速衰减核和 $dx$ 下，它的平方积分为 $O(r_j)$。为看末项可先把两端同 $p(x)$ 比，$w\le2r_j$，卷积放大固定倍即可。其余由 (10) 与半阶迹。故作用于平均的零阶核或径向原函数的一阶核，冻结成本至多 $C r_j^{-1/2}\int_0^{2r_j}\|\partial g(w)\|_2dw$，为平方可和列。没有 $1/b(x)$，也未对 $m$ 外部求导。
2. 方向项留下 $Z(x)$ 整个在外，$l_j$ 中只平滑参数 $(p,G_0)$ 到尺度 $r_j$。打到它们的导数在 $L^\infty$ 为 $O(1/r_j)$，在乘 $b(x)$ 后的 $L^2$ 为 $O(1/\sqrt{r_j})$，所以新增项仍按上一条支付。$l_j$ 本身的两行大小估计使用有界参数及原度量的一致连续性，完全不需未加权的 $Dp_{r_j}$ 有 $L^2$ 改善。具体按 [R8-F (56)、(58)](../OP56-025-GPT标准轮-20261227/R8-F.md) 对原度量的切导移入核、径导积分成两端差；延拓符号可取为原一阶输入的线性组合，非零频带消常，参数导数照此估计。
3. 以 (11) 控制每带的体源、动量源及两个真实径端，逐带付 $O(1)$ 已足。最高频尾用 $\|\mathcal K_\epsilon\|_2\lesssim \epsilon^{-1/2}$ 与 $\epsilon\|D\phi\|_2$。因此 (12) 的全部测试预算仍成立。此处使用的是主攻 J 已给的原图符号传递，未假设任一侧的横向导数有可测迹。


## 4　单个深度窗与正测等值

在 (2) 的候选正测集内，取一内紧正测子集 $E$，使 $m\ge c_0>0$ 且竖向平方能量在其上可积。先缩到内底满足 $T<h-c$ 的小盘。定义 $u(s,x)$ 为 $T(f(x)-u,x)=h(x)-s$ 的内向解，未到取零，超出则作固定深截断。由一致类时性和陡峭性，$|Du|+|u_s|\lesssim1$，先对离顶正深度截断再取极限即可。于活动部有
\[
       c(u_s^2+|Du|^2)
       \le 2 X\cdot Du-C(u)+C' u K^2
             \quad\text{在 }m>0,\qquad
       K^2=1+\int_0^{w_0}|\partial g|^2dw .                     \tag{13}
\]
写 $dT=dh+(du-\nu)/u_s$，由正定空间块及 $X\cdot Dh\le0$，用
$|G(u)-G_0|\lesssim\sqrt u K$ 及 Young 即得。固定深截断上增大常数即可。在 $E$ 上 $u(0,x)=0$。

固定目标深度 $a$，$\epsilon\asymp a^{16}$。取
\[
 F(w,x)=\sum_{j\le N-2}\theta(w/r_j)l_j(x),\qquad
 L(u,x)=\frac2u\int_{u/2}^u F(w,x)\,dw ,
\]
$\theta$ 在零附近为一、支于 $[0,2)$。由 (12)，
\[
 \|\nabla F\|_2+\|\sup_w |F|\|_{L^2_x}+\|\sqrt u D L\|_2\lesssim1,
 \qquad \|F\|_\infty=o(N),\quad |D L|\lesssim 1/u
\]
在 $u>0$ 上使用，$D L$ 为复合全导数。第一项用二进几何卷积，后两项中对变上限用逐线 Cauchy 和 $|Du|\lesssim1$，只取 $[u/2,u]$ 避免小尺度导数的叠加。

由 [R14-J (26)、(28)](../OP56-025-GPT标准轮-20261227/R14-J.md)，对 $\phi$ 有界内支，$\phi,D\phi$ 支于 $a^2\le u\le\sqrt a$，$|D\phi|\lesssim1/u$，
\[
 \left|\int\phi\left[b\,C(u)/u-Z\cdot D L\right]\right|
 \lesssim 1+N+\|b\sqrt u D\phi\|_2+
                         \|b\phi Du/\sqrt u\|_2 .                 \tag{14}
\]
这里两步的配对可逐项复核。用 $\phi(1-w/u)_+$ 测 $\widehat T$ 的体散度，正下端在 $[\epsilon,2\epsilon]$ 平均。径导用 (11) 和 $bC_0=0$，底差为 $O(\sqrt\epsilon/a^2)$；切导中把 $b_w$ 换成 $b$，用 (10) 与 $|D_x[\phi(1-w/u)_+]|\lesssim1/w$，余下两项即右端两范数。再用 (12) 将底端换成 $Z\cdot D l_N$。为换成 $Z\cdot D L$，以 $P_{w\vee\epsilon}Z$ 作延拓，按 (9) 及 (10) 体梯度平方可积且有统一界，底截断误差 $O(\sqrt\epsilon)$ 乘 $\|D l_N\|_2=O(\epsilon^{-1/2})$ 即可。将 $\theta_0(w/u)(F-L)$ 的切导与该延拓及 $\phi$ 的配对沿 $w$ 分部，$\theta_0(0)=1$、支于 $[0,1)$。其体梯度用逐线 Poincaré 控制。在切导打到 $\phi$ 的项，
\[
    \int_{\rm supp\,\phi}\frac1{u^2}\int_0^u
                    |P_{w\vee\epsilon}Z-Z|^2dw\,dx\lesssim1
\]
由 (9) 求和及 $u\ge a^2$ 成立，故可换回 $Z$ 并以 $|Z|\lesssim b$ 收尾。该论证仅用 $b^2$ 权。$\sqrt\epsilon\|D\phi\|_2$ 可忽略。

令 $\gamma$ 平滑非负，在 $[-L_0,L_0]$ 为一，支于 $[-2L_0,2L_0]$，$|\gamma'|\lesssim\sqrt\gamma$。取固定内支光滑 $\chi$，在 $E$ 上为一，置
\[
 z=\log(u/a)-L(u,x)/2,\qquad \phi=\chi^2\gamma(z),\qquad
 I_s=\int b\phi\,(u_s^2+|Du|^2)/u .
\]
由 $\|F\|_\infty=o(N)$，该测试满足 (14)，其两范数至多 $C(1+\sqrt{I_s})$，只用 $b^2\lesssim b$。以 $b\phi/u$ 乘 (13)，代入 (14)，主项为 $2\int\chi^2 Z\cdot D\Phi(z)$，$\Phi'=\gamma,\ \Phi(-\infty)=0$。在零部定义为零。因 $\Phi$ 有界、(9) 第一式，分部只付 $O(1+N)$，得
\[
                       I_s\lesssim 1+N.                         \tag{15}
\]
在固定 $a$ 可用一致及强 $W^{1,2}$ 光滑逼近，未将可测密度单独与测度相乘。

现在按 (5) 的漏失体积和 $\|\sup_w|F|\|_2$ 选 $M,L_0$，使在 $E$ 中除任给小体积外 $\rho=1,\ \sup_w|F|\le L_0$。对每个固定 $s$ 以 $a=K_1s^2(1+|\log s|)$ 选这同一个测试族，在 $0<\tau<s$ 积分 (15)，不随 $\tau$ 改动 $N,\rho,F$。上述保留线上若 $u(s)>2a$，则穿过 $[a,2a]$，该段 $b\ge c_0,\ \phi=1$，$u_\tau^2/u$ 的积分至少 $4(\sqrt2-1)^2 a/s$。故这批线的体积不超过 $Cs^2(1+N)/a$。取足够大的 $K_1$，得到定理的分位数估计，此步尚未用能量上界。

若 (2) 不成立，选取漏失使每个 $s_j=2^{-j}$ 都有至少半个 $E$ 满足 $u(s_j)\le a_j=Cj4^{-j}$。于是
\[
 \sum_j a_j^{-1}\int_E |h(x)-T(f(x)-a_j,x)|^2\,dx
                                      \ \gtrsim\ \sum_j j^{-1}.
\]
但在 $E$ 上有等值，左端由沿竖线在 $[a_{k+1},a_k]$ 分带 Cauchy 及 $\sqrt{a_k/a_j}$ 的几何卷积，以所选竖向总能量控制。矛盾。∎

**边界。** 本定理不在 $m=0$ 的部分要求零顶、测度散度或半阶法向，也不从散度推出独立的外微分条件。平直 $f=x^1$ 下乘以只依赖 $(x^2,x^3)$ 的任意指标，实际散度恒为零。这个简单的代数例子提醒我们不能对指标的横向导数直接计费。这里没有证明原题上这样的权、正份额可见集或所需陡峭时间必然存在。


## 5　改路。任意可测权的二次退后图

UTC 17:21 读到主攻 [R14-G 续 §17](../OP56-025-GPT标准轮-20261227/R14-G-续.md) 已独立得到 §§1–4 的外微分版本，故不将那项作为独有建议。以下去掉 (1) 最后一项，直接接 [R14-L 续 §§9–9.3](../OP56-025-GPT标准轮-20261227/R14-L-续.md) 的 (41)、(42)。允许可测支连一个非零半阶子权都没有。

**定理 3。** 保留 §1 的原图及
\[
 0\le m\le1,\qquad m C_0=0,\qquad
                 \operatorname{div}(m X)\in{\cal M}_{\rm loc} .     \tag{16}
\]
对稍大内盘作以下附加假设。$p=Df\in H^{1/2}$。存在闭集 $E$ 支承 $m\,dx$，$C_0=0$ 几乎处处于 $E$，且
\[
      \int_{x\notin E}\frac{|C_0(x)|^2}{\operatorname{dist}(x,E)^2}\,dx
                                    <\infty .                    \tag{17}
\]
则定理 1 的 (2) 对任意常数 $h$ 成立。特别，整盘零顶加 $p\in H^{1/2}$ 时，**不要求底方向有全盘测度散度、$m$ 有任何平移模或非退化下界**。若 $C_0$ Lipschitz，(17) 对其零集成立。例如 [R14-J 续 §9](../OP56-025-GPT标准轮-20261227/R14-J-续.md) 的光滑 Cantor 反测图符合本定理，那里没有主攻 G 续 §17 所需的非零支内权。下文无须把度量延拓侧当真空。

### 5.1　使下端通量可积

在稍大盘取正则化距离的平方 $D$，在 $E$ 上置零，
\[
     D\asymp\operatorname{dist}(\cdot,E)^2,\quad
     |D_x D|\lesssim\sqrt D,\quad |D_x^2 D|\lesssim1 .
\]
可在 Whitney 立方体分割上用边长平方乘标准单位分解，导数估计给出跨 $E$ 的 $C^{1,1}$ 延拓。整盘零顶时直接用 $D=0$。缩盘或乘以小的固定正常数，令 $\tilde f=f-\alpha D$，$1\le\alpha\le2$，留出共同的内深度余量。以下 $w=\tilde f-t$，$\tilde p=D_x\tilde f$，$\widetilde C(w)=G(\tilde f-w)[\tilde\nu,\tilde\nu]$。对 $x\in E$ 仍有 $\tilde p=p$、$\tilde f=f$。**退后图本身不须类光或无时序**，只是计算真空的积分坐标。$\tilde p$ 及 $\widetilde G_0$ 的半阶界一致，后者用原度量在 Lipschitz 图的迹定理。

对 $r>0$ 小，有
\[
 \int_1^2\int\frac1r\int_0^r
         |\widetilde C(w,x)|\,|\partial g(\tilde f(x)-w,x)|\,dw\,dx\,d\alpha
                                                    \lesssim1 .    \tag{18}
\]
为证，写 $k(x)^2=\int|\partial g(f(x)-v,x)|^2dv$，积分取共同稍大深度。
$|\widetilde C(w)|\lesssim |C_0|+\sqrt D+\sqrt{D+r}\,k$。对 $\alpha,w$ 两次平均，深度 $v=\alpha D+w$ 的密度至多 $C/(D+r)$，故一阶量的平均至多 $Ck/\sqrt{D+r}$。用 (17) 和 Cauchy 即得，$E$ 上第一项按零计。

用 [R8-F §§13.1–2](../OP56-025-GPT标准轮-20261227/R8-F.md) 的 $\widetilde T,\widetilde U$ 及动量通量，归一因子一，$\tilde p$ 按体深度 $w$ 平滑。为避免和时间混淆，下称前两通量 $P,U$。不要求 $\tilde f$ 是零顶时，(67) 第二式改为
\[
 |U^w|\lesssim
   (|\tilde p_w-\tilde p|+|\widetilde C(w)|)\,|\partial g|.
\]
其散度及动量源仍以 $C(1+|\partial g|+|\partial_{w,x}\tilde p_w|)|\partial g|$ 控制，故在整个内柱有一致 $L^1$ 界。$\tilde p_w-\tilde p$ 项除 $w$ 后可积，由半阶差商。于是对任意 $r$，
\[
 \int_1^2\left\|\fint_0^r |U^w|\,dw\right\|_1d\alpha\lesssim1 .     \tag{19}
\]
关键在可先对退后参数平均。对每个 $n$，只用 (19) 的 $O(n)$ 个粗带和一个末带上限，取同一个 $\alpha=\alpha_n$ 使各粗带费用之和加上 $n$ 倍末带费用至多 $C n$。取 $\lambda=2^{-n}$，末带上限 $e^L\lambda$，覆盖固定 $|y|\le L$ 的 $r=\lambda e^y$，所以末端对所有这些 $r$ 共同有界，常数可依 $L$。主原函数的大小和截止常数只依统一半阶及体能量，不依 $L$ 或这次选择，见下。

### 5.2　只在输出点冻结零平面

以 $\kappa_\lambda$ 作 R14-L 续引理 7 的空间平均。可将其中一维权改为归一化的 $\exp(-1/(1-u^2))\mathbf1_{|u|<1}$，三维取乘积；该证明只用端侧质量 $\int_t^1\kappa\lesssim\kappa(t)$（$0\le t<1$）、$|\kappa'|^2\lesssim\kappa$ 和有界支，均成立。以下 $A_r V=r^{-1}\int_0^r V(w)\,dw$。记 $\bar F$ 仍按原图取 $(C(r)-C_0)/r$ 再空间平均。则
\[
    \int m(x)\sup_{|y|\le L}
      |\bar F(r,x)+(\kappa_\lambda*A_r P^w)(x)|\,dx\lesssim_L1 .  \tag{20}
\]
在 $|z-x|\lesssim\lambda,\ x\in E$，有 $D(z)\lesssim\lambda^2$、$|\tilde p(z)-p(z)|\lesssim\lambda$。将原来两端的 $C$ 都退后 $\alpha D$，度量变化至多 $C\lambda k(z)$，换协向量的代价 $O(\lambda)$。除以 $r$ 后可积。由 R8-F (66)，$\partial_w\widetilde C+P^w$ 余项由
$C(|\widetilde C|+|\tilde p_w-\tilde p|+|\widetilde G(w)-\widetilde G_0|)|\partial g|$ 控制，前项正用选好的末带 (18)，余者除 $w$ 后可积。这给出 (20)。此处选择 $\alpha_n$ 时把末带的 (18)、(19) 合并选取。

在选定内支帽为一处，分解
$\kappa_\lambda=\kappa_{d_0}+\sum_{\lambda\le d<d_0}(\kappa_d-\kappa_{2d})$，$d$ 取二进，$d_0$ 固定小。记 $\Delta_d$ 为括号核。归一的一阶输入 $H$ 为原度量分量在 $(w,z)$ 坐标的全部一阶导数，乘固定内支帽。记
\[
       J_a H=\int_0^a(1-w/a)H(w)\,dw .
\]
对任一带，有精确的法向传递
\[
        A_r P^w=A_d P^w+
              \partial_i(J_d-J_r)P^i-(J_d-J_r)\operatorname{div}P .
                                                                    \tag{21}
\]
这是正层积分恒等式，$J_d-J_r$ 在零点为零，无须法向迹。即使 $r>d$ 也同样。对 $U$ 用同一式。固定低带 $\kappa_{d_0}$ 在 (21) 直接以体 $L^1$ 支付。空间帽可事先乘进通量，新增源可积；在冻结的线性输入中若改用帽乘度量再求导，新增项有界且离输出点有定距，计入下列每带常数。

对 $m(x)>0$ 在输出点 $x$ 冻结 $(\widetilde G_0(x),\tilde p(x))$，此处是真零平面。把 [R8-F (50)、(52) 及 §13.2](../OP56-025-GPT标准轮-20261227/R8-F.md) 作用到 (21) 的 $\Delta_d$ 带。下文 $L_{-1},L_0$ 为该两式的方向原函数乘子，含统一符号选择，参数在取空间卷积之后才代入。精确留下的方向项为
\[
 X(x)\cdot D_{\rm frozen}
 \left[\Delta_d L_{-1} A_d H+\Delta_d L_0 J_d H
                         -\Delta_d L_0 J_r H\right](x).           \tag{22}
\]
这里暂在计算 $+\kappa_\lambda*A_rP^w$；最后转成 $\bar F$ 取负。其余项总计在 $m\,dx$ 下先取 $|y|\le L$ 上确界再积分，至多 $C_L n$。详细核对如下。

* 零阶、负一阶及其一次空间导数与 $\Delta_d$ 复合的核，在阶数为 $a=-1,0,1$ 时有
$C d^{-3-a}(1+|z|/d)^{-5-a}$ 界，有限次参数导数同样。将 $d=1$ 的 Fourier 核分到频率 $2^k$，$k<0$ 时差核在零点二阶消失，每带至多 $C_M2^{(5+a)k}(1+2^k|z|)^{-M}$，$k\ge0$ 用光滑紧支函数的 Fourier 快降。这证明该界，故不需要把紧支差核当成严格的环带投影。
* 冻结与换回的输入系数差，对 $w\le C_L d$，按上述核绝对值归一，在 $dx$ 和核位移中平方平均为 $O_L(d)$，用 $\tilde p,\widetilde G_0$ 半阶差商、$\tilde p_w$ 平滑和径向 Cauchy。用于一阶核及零阶核时尾部的一次矩有限，故无额外对数。负一阶的方向原函数在取导数后是零阶核。各实际费用至多 $C_L d^{-1/2}\int_0^{C_L d}\|\partial g(w)\|_2dw$，在最粗若干带将上限截到固定深度。上确界可取在积分之前，因为 $0\le(1-w/r)_+\le1$ 且 $r\le C_Ld$。所有 $H$ 的系数因子，包括原图基变换，都在此次估计中。
* 每个动量源及体源至多付常数，用负一阶核作用于 $A_d$ 或零阶核作用于 $J_d-J_r$。在 (52) 的 $\partial_i U^i$ 处用 (21) 反解成 $A_r U^w-A_d U^w$ 加体源；这正是 (19) 选取同时控制的两个端点。冻结变换的 $U$ 在换回之前仍是常系数主部，此后**只对实际 $\tilde p_w$ 构成的 $U$ 取体散度**。若改为在正下端以输出点法向直接乘原法导，就又会出现主攻 L 续 §9.3 的 $(d/\lambda)^{1/2}$ 损失。


### 5.3　分离两组原函数

将 (22) 前两项括号内之和取负，参数各自按 $d$ 光滑，称其和为 $G_n$。将末项括号内的负号反转，参数对所有带统一按 $\lambda$ 光滑，称作 $R_n(y,x)$。这里平滑的量始终是 $(\tilde p,\widetilde G_0)$，用固定稍大盘与统一紧参数延拓。可在有限个标架片以光滑分割拼合乘子。对原始系数而言，在各点冻结后主部恒等式线性，故此分割不产生导项；对平滑系数的导数则计入下列估计。扩展到非零平面参数时仍可取同阶、光滑角符号及其参数导数。

对 $G_n=\sum_d g_d$，有统一的
\[
 \sum_{a=0}^2 d^a\|D_x^a g_d\|_2\le C\sqrt d\,b_d,\qquad
              \sum_{d}b_d^2\le C .                              \tag{23}
\]
用 $b_d=d^{-1/2}\int_0^d\|H(w)\|_2dw$ 即可，求和用二进分带几何卷积，参数导数 $a$ 阶的 $L^\infty$ 界为 $O(d^{-a})$。将 $D_{\rm frozen}$ 改为完整的 $D_x$，平滑参数之差的 $L^2$ 范数至多 $C\sqrt d$，平滑参数导数的 $L^2$ 范数至多 $C/\sqrt d$；分别乘未改参数的方向导数及原函数的参数导数，$L^1$ 误差至多 $C b_d$。变参数核可按前述统一的绝对核包络取估计。

对 $R_n$，令 $A(x)$ 表示统一按 $\lambda$ 平滑后的参数。**先对共同符号求和**，所得核即
\[
      (\kappa_\lambda-\kappa_{d_0}) L_0(A(x),D)\, J_r H .        \tag{24}
\]
此记法是先作常参数乘子再代入 $A(x)$，不是对变系数作 Fourier 变换。在紧参数空间用有限次 Sobolev 嵌入和 Plancherel，参数上确界后的算子仍有一致的 $L^2$ 界，取一次参数导数也同样；取一次冻结空间导数则多 $C/\lambda$。由 $J_r$ 和 $\partial_y J_r$ 的积分核均有界、支于 $w\le e^L\lambda$，将上确界移到 $w$ 积分内再用 Minkowski，即
\[
 \Big\|\sup_{|y|\le L}(|R_n|+|\partial_y R_n|)\Big\|_2
                         \le C_L\sqrt\lambda .                    \tag{25}
\]
把 (22) 末项的冻结参数换为 $A(x)$ 的费用，按 (24) 的空间导数界乘参数差的 $L^2$ 界 $C\sqrt\lambda$，为 $O_L(1)$；将导数打到 $A(x)$ 的费用由 (25) 的参数导版本乘 $C/\sqrt\lambda$，同样有界，均先取 $y$ 上确界再计 $L^1$。逐带对 $J_r H$ 用原度量的有界性，径导分部取端差、切导移给核，给
$\|R_n\|_\infty\le C_L\sum_{d\ge\lambda}(1+r/d)\le C_L(1+n)$。
此处只用线性输入为原分量在图坐标中的导数，基变换在输出参数内。固定 $n$ 时空间平滑及径向积分足以使 $R_n,\partial_y R_n$ 连续且有空间导数。合并得到
\[
 \int m(x)\sup_{|y|\le L}
       |\bar F(r,x)-X(x)\cdot D_x(G_n(x)+R_n(y,x))|\,dx
                                                        \le C_L(1+n). \tag{26}
\]

由 (23) 可**原样**用 [R14-G 引理 5](../OP56-025-GPT标准轮-20261227/R14-G.md) 的有限树覆盖。具体以 $d=2^{-j}$，对 $k\le j<2k$ 的组，$k$ 取二幂，阈值 $k^{-1}+\sqrt{k/n}$。取最细现有尺度见证叶，然后以二进祖先覆盖。该稿 (51) 的局部重标 $H^2$ 嵌入只用 (23)，不要求每项严格带限。得去掉任给小体积的 $\chi_n$，满足
\[
  |G_n|\le K\ (\chi_n>0),\qquad
  \int |D\chi_n|+\lambda\int |D\chi_n|^2\lesssim 1+n,\qquad
  \lambda\int |DG_n|^2\lesssim1 .                               \tag{27}
\]
$K$ 可先由 (23) 的共同界选定，然后取 $L>K+4$，最后选 (19) 的 $\alpha_n$，没有循环。

### 5.4　接入钟

由 [R6-A (4)](R6-A.md) 或 [R14-J 续 (30)](../OP56-025-GPT标准轮-20261227/R14-J-续.md)，主攻 L 续 (35) 成立。也可直接用 $p\in H^{1/2}$、(17) 和 $x\in E$ 在 $|x-z|\lesssim\lambda$ 时 $\operatorname{dist}(z,E)\lesssim\lambda$ 证明。其引理 7 取
$\theta=\chi_n^2\eta(y-G_n/2)$，$\eta$ 为光滑平方且在目标带等于一，支在上述 $L$ 所允许的带内。以 (26) 换 $\bar F$，由 $\int|\partial_y\bar\Phi|dy\lesssim1$ 付 $O(n)$。$G_n$ 主项与 $2X\cdot D\bar\Phi$ 一同分部，因 $2X\cdot D_x\eta+(X\cdot DG_n)\partial_y\eta=0$，余项由 (16)、(27) 支付。

对 $X\cdot D_x R_n$，按该稿 §9.2 先在 $x$ 分部。作用到 $\operatorname{div}(mX)$ 的费用用 $\|R_n\|_\infty=O_L(n)$ 和 $\int|\bar\Phi_y|dy\lesssim1$ 即为 $O_L(n)$，故该稿 (42) 的常数上界在这里允许放至线性。导数落到 $\theta$ 时用 (25)、(27) 至多付 $C_L\sqrt n$。导数落到 $\bar\Phi_y$ 时再对 $y$ 分部，用 (25) 与该稿 (38) 后半至多付 $C_L\sqrt I$。故 $I\lesssim_L n$。以 $s=\delta\sqrt{\lambda/n}$，$\delta$ 固定足够小，若有正 $m\,dx$ 质量的等值有限能块，截成总能量有限的块。沿 $h-T(2\lambda)\le s$ 的线，$0\le y\le\log2$ 内钟截断导数恒为 $1/s$，径向 Cauchy 给 $c\lambda/s^2$ 的下界。卷积后对应质量只损失删去的体积和 $o(1)$，因为 $\kappa_\lambda*m\to m$ 于局部 $L^1$。遂每层有固定正质量满足 $h-T(2\lambda)>s$。径向离散 Hardy 与 $\sum 1/n=\infty$ 矛盾，证毕。∎

**新条件和原题的距离。** (17) 在整盘零顶无需验证。对只在可见支为零的一般图，尚无其自动成立的证明。$Df$ 在整盘的半阶条件也未由 [R6-A (4)](R6-A.md) 的单侧均方界推出。该席另一路用受测点周围较强的单尺度二次差界，可以不对角盘所有地方要半阶。三个方向中任一时钟障碍都还要说明陡峭有限能时钟的来源。


## 6　允许缓慢发散的资料和非恒定的比较函数

**推论 4。** 定理 3 中保持 (16) 和 $E$ 的支承、零性。用下式取代整盘半阶及 (17)，$\lambda=2^{-n}$，各积分取稍大内盘：
\[
 \begin{split}
 B_n^2&=1+\iint\frac{|p(x)-p(z)|^2}{(|x-z|+\lambda)^4}\,dx\,dz
              +\int\frac{|C_0(z)|^2}{\operatorname{dist}(z,E)^2+\lambda}\,dz,\\
 &\hspace{30mm}\sum_n (nB_n)^{-1}=\infty .                       \tag{28}
 \end{split}
\]
则 (2) 成立，允许 $h\in W^{1,2}_{\rm loc}$ 且 $m X\cdot Dh\le0$ 几乎处处。特别允许 $B_n=O(\log(2+n))$。判断时可只用满足发散条件的子列。与 [R14-G 续 (99)](../OP56-025-GPT标准轮-20261227/R14-G-续.md) 的区别是这里截断的差商只涉及原斜率，完全不含 $m$。

**核查退后与冻结。** 丢掉 $B_n>n^2$ 的项，不影响发散。在 §5 全程将体中平滑斜率改成 $\tilde p_{w\vee\lambda}$。$D$ 的一阶导是 Lipschitz，故 $\tilde p$ 在 (28) 第一积分上有相同界至常数倍加一。由 (9) 到 (10) 的核求和，此时无需权，
\[
 \int_0^{w_0}\!\!\int|\nabla_{w,x}\tilde p_{w\vee\lambda}|^2
  +\int_\lambda^{w_0}\!\!\int
             |\tilde p_w-\tilde p|^2/w^2\lesssim B_n^2,\qquad
   \|\tilde p_\lambda-\tilde p\|_2\lesssim\sqrt\lambda B_n .
\]
因此 (18)、(19) 在各所用 $r\ge e^{-L}\lambda$ 的费用为 $C_L B_n$，$w<\lambda$ 的平滑误差按最后一式和 $r^{-1}\sqrt{\min(r,\lambda)}$ 支付。选 $\alpha_n$ 时的总预算相应为 $C_L n B_n$。体源仍仅与一次平滑斜率导数相乘，付 $O(B_n)$。在 (20) 所用尺度上，$\widetilde C$ 的误差用带平均的 (18)，无需将其除 $w$ 后一直积到零。

冻结时半径 $d\ge\lambda$ 的球平均平方差至多 $C d B_n^2$，快速衰减尾用扩大球求和。参数导数的 $L^2$ 界变成 $C B_n/\sqrt d$，均只损失一次 $B_n$。而 (23) 的**未加权**二阶大小估计只用参数导数的 $L^\infty$ 界，故 (23)、(25)、(27) 完全不变。尤其 (24) 用不同参数的比较只付 $C_L B_n$，其自身的平方估计仍无此损失。于是 (26) 的右端改为 $C_L n B_n$。主攻 L 续 (35) 在这里只要 $C\lambda nB_n$，故仍取 [R6-A (4)](R6-A.md) 的无条件单侧估计，不能在此将 $B_n^2$ 误作 $B_n$。

**在输出点放比较函数。** 设 $M_n=nB_n,\ s=\delta\sqrt{\lambda/M_n}$，先取 $h$ 光滑。在主攻 L 续 (36) 的证明中将 $\Phi$ 在均值内换成
\[
    \Phi_x(y,z)=b((T(r,z)-h(x))/s),\qquad
    a_x=b'((T(r,z)-h(x))/s)/s,\quad r=\lambda e^y .
\]
先固定 $x$ 用 $z$ 变量求导，故 (37)–(40) 和相应的 Poincaré 估计不变。均值后只有
\[
   \overline{D_z\Phi_x}=D_x\bar\Phi+Dh(x)\overline{a_x}.
\]
故 (36) 右侧多出的上界至多 $C s^{-1}\int(m X\cdot Dh)_+$。对 (26) 及 (27) 的分部不变，只有 §9.2 的 $R_n$ 项在打到 $D_x\bar\Phi$ 时多出
$C\sqrt\lambda\,\|Dh\|_2/s$，因为 (25) 控制 $R_n$ 及其 $y$ 导数。固定 $n$ 作强 $W^{1,2}$ 光滑逼近，前一正部项趋零，代价估计直接由 Fatou 传给原 $h$。因而
\[
          I\le C\left(M_n+\delta^{-1}\sqrt{M_n}\|Dh\|_2\right). \tag{29}
\]
在目标 $z$ 上比较实际沿线的 $h(z)$，而非直接把 $h(x)$ 当成它。满足 $|h(x)-h(z)|>s/2$ 的核加权点对总量至多 $C\lambda^2\|Dh\|_2^2/s^2=o(1)$。在余下点对，若 $h(z)-T(2\lambda,z)\le s/2$ 且 $T_*(z)=h(z)$，则整个目标带都在 $b'=1$ 区内。由 (29) 及 §5.4 的下界，先固定足够小的 $\delta$ 再取大 $n$，得每个保留尺度至少固定正质量有 $h(z)-T(2\lambda,z)>s/2$，与 (28) 及 Hardy 矛盾。∎

同一证明允许 $h_n$ 光滑且 $\|Dh_n\|_2=O(\sqrt{M_n})$、$\int(mX\cdot Dh_n)_+=O(\sqrt{\lambda M_n})$，只要在目标集上 $h_n-h=o(\sqrt{\lambda/M_n})$ 依测度成立。两项新增费用都为 $O(M_n/\delta)$，仍比下界的 $M_n/\delta^2$ 少一个 $\delta^{-1}$。此处仅给充分条件，不把真顶值的正向单调改成非增。
