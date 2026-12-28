# OP56-025 第五轮 D 席 · 真空半波与局部延续

2026-12-27 05:49:02 UTC 接手，按负责人分工补 R4-D §9.7，预计至 06:49 UTC 主攻。本轮目标是实际非线性真空的局部延续准则，再看该准则对可能出口的作用。原题全部初值及泛型量词不变。


**阅读顺序。** 正面候选读 (9) 的统一符号、(19) 的准确先行条件、(31) 的局部结论和 (32)–(35) 的重新缩放。§11 另做固定阶数的加强，不是 (32) 的依赖。独立的反向结果读 (45)–(49)、(54)–(56)、§13.9 及 §§14.1–14.2。反例只针对净频移估计，可取完备单端渐近平坦极大初值、中心光线屏幕潮汐恒零，且指定有限倍率的违反有开性。两条结果都没有解决一般弱延拓的泛型问题。

## 1. 目标与约定

05:51 UTC 上下文压缩后续办。R4-D §§6、8 中的中频矩阵和三线性估计是待核的先行命题。本轮先明确依赖它们的**真空方程约化**。这和单独处理任意无约束 Bianchi 源有分别。曲率能量的两高回落会多一阶高频导数，故在真空约束可用时，改用恰好低一阶的横截无迹（TT）变量。它们的空间导数恢复电磁 Weyl 张量，每层的 Hamilton 和动量约束均要使用。未用任何未来小曲率假设。

沿用 R2-L (27)、R2-D §5.3、R3-D §3.1 的整片局部同步假设。在时间依赖的空间调和图上
\[
 G=h^{-1},\quad V=\partial_t+B^j\partial_j,\quad
 P=2K,\quad W_i=\partial_i h,\quad D^k{}_j=\partial_j B^k,\quad
 Y=(P,W),\quad \Theta=\tfrac12\operatorname{tr}_G P .
\]
$h,G$ 一致正定有界且空间半阶 Hölder 控制，$\Theta$ 有界，同步标签和调和图之间统一双 Lipschitz，沿每一同步线 $\int |K|^2dt\le C$。逐时有 $\int_{B_r}|Y|^2\le Cr^2$，$\|B\|_\infty\lesssim b(t)$，
\[
  \left(\fint_{B_{1/M}} |D|^2\right)^{1/2}
    \lesssim b+\ell_M,\qquad
 \|\Delta_M D\|_\infty\lesssim b,\quad
 \ell_M=1+\log(2+M),\quad b\ge1,\quad \|b\|_{L^2_t}\le C.
\]
$\Delta_M$ 为光滑空间 Littlewood–Paley 环，$M\ge1$ 二进，一切球界都可用于固定任意高幂的快降平均。以下 $H$ 记高频尺度，$N$ 记低频尺度，$M$ 通常为输出尺度。有限个底环只取累计常数，可择足够大的固定下界。第一遍讨论没有空间边界误差的算子（可按周期傅里叶级数理解），后论内区化。**不要求**有封闭紧致同步发展。

约束、演化的符号按 $K=\tfrac12\mathcal L_n h$。记 $S_h A=hA+A^Th$。基本式为
\[
 \begin{aligned}
 Vh&=P-S_h D,& V\Theta&=-\tfrac14 |P|_G^2,\\
 VP&=G^{ij}\partial_i W_j+Q(h,G;W,W)-\Theta P+PGP-D^TP-PD,\\
 VW_i&=\partial_i P-\partial_i S_h D-D^k{}_i W_k .
 \end{aligned}                                                   \tag{1}
\]
这里 $G^{ij}\partial_i W_j+Q=-2\mathrm{Ric}(h)$ 的调和展开，$Q$ 是一阶量二次式，系数为 $h,G$ 的多项式。$\partial_i S_h D$ 表示微分整个 $S_h D$。另有
\[
 \begin{aligned}
 G^{ij}W_{i,jk}&=\partial_k \log\sqrt{\det h},\\
 G^{ij}\partial_{ij}\log\sqrt{\det h}&=O(|Y|^2),\\
 \operatorname{div}_G P&=2d\Theta,\qquad
 G^{ij}\partial_{ij}B^k=G^{ka}\partial_a\Theta+O(|W||P|).
 \end{aligned}                                                  \tag{2}
\]
最后一式也可由沿 $P$ 的调和张量变分和 $Vh$ 直接取到。第二式用标量约束。所有末项 $O$ 均为光滑多项式缩并，$\operatorname{div}_G$ 为协变散度。

先设
\[
 E_M=\sum_{J\ge c_0 M}\|\Delta_J(Y,\partial G,\Theta)\|_2,\qquad
 F_M=\sum_{J\ge c_0 M}\|\Delta_J D\|_2 .
\]
允许有限次扩大常数 $c_0^{-1}$，或以相同或略宽的光滑环替代。实际为避免有限底环出现未知高导数，可将尾和换成
$\big(\sum_{J\ge c_0 M}\|\Delta_J\cdot\|_2^2\big)^{1/2}$，用一条高尾的 $L^2$ 范数估计时二者都够。任一紧正阶数组上的 $\ell^2(M^q)$ 与 $\ell^2(M^q\sqrt{\ell_M})$ 都允许尾和。本稿将 $F_M$ 始终单列。$b^2 E_M^2$ 可以进 Gronwall，$b^2 F_M^2$ 不可以，因为 $D$ 的低阶 $L^2$ 界只有 $O(b)$。


## 2. 全频极化与无导数损失的约束逆

### 2.1 任意实方向的一套复正交坐标

点上 $g=h(x)$，$C=g^{-1}$，$p=p_C(\xi)=\sqrt{\xi^TC\xi}$，$v=C\xi/p$。二维实空间
$\mathcal T(g,\xi)=\{a=a^T,\ a v=0,\ \operatorname{tr}_C a=0\}$
用 $C$ 给两个协变指标的内积，$\Pi$ 表示其正交投影。可在全部 $\xi\ne0$ 同时固定复光滑正交坐标，毋须选择有极点的实极化。取一个实虚部独立的固定复余向量 $a$。则 $e=\Pi(a\otimes a)$ 永不为零。确实 $a$ 在横平面的投影 $b$ 非零，$b\otimes b$ 不可能是二维非退化度量的倍数。将 $e$ 按 Hermitian 范数单位化，另一向量取 $J\bar e$，$J$ 是 $\mathcal T$ 中的实正向直角转动。$\mathcal T$ 的定向由空间定向和 $\xi$ 诱导，等价地对横平面上的非零无迹对称矩阵左乘该横平面的实正向直角转动即可定义 $J$。二向量因 $e^TJ^T e=0$ 互相正交。记结果的单位坐标映射为 $j(g,\xi)$，只在 $\mathcal T$ 上使用。共轭波分析时直接共轭坐标，无须 $j$ 在两极有特殊实结构。

定义左特征行和重标
\[
 L_\sigma(g,\xi)(P,W)=d(g,\xi)\,j\Pi\big(P-\sigma v^i W_i\big),\quad
 d=(\det g)^{1/4}p^{-1/2},\quad T_\sigma=|\xi|^{1/2}L_\sigma ,
 \qquad \sigma=\pm1 .
\]
设
\[
 A_g(\xi)(P,W,D)=(i C^{ij}\xi_i W_j,\ i\xi_i(P-S_gD)).
\]
当 $D=i b'\!\otimes\xi$，$b'$ 任意，恒有
\[
 L_\sigma(g,\xi)A_g(\xi)=-i\sigma p\, L_\sigma(g,\xi)(P,W).
 \tag{3}
\]
此式对 $P,W$ 没有横截、无迹乃至梯度要求。关键是 $S_g D$ 的一条协变指标平行于 $\xi$。因此对 (3) 的度量参数求导也可直接用，不会遗漏规的主部。

### 2.2 量化与壳截断

取实偶低通 $S_r^x$，等于一到 $r$，支在 $2r$ 内，$r=c|\xi|$，$c$ 事先充分小。对单个左量化符号 $L$ 取
\[
 \mathbb L_\sigma=\operatorname{Op}^l
  [S_{4r}^x L_\sigma(S_r^x h,\xi)],\qquad
 Z_\sigma=\mathbb L_\sigma Y,\qquad
 u_\sigma=|D_x|^{1/2} Z_\sigma .                                  \tag{4}
\]
$\mathbb L$ 的低端固定光滑截断，$|D_x|$ 为欧氏频率乘子，必要时在低端取正的平滑值。$D_x$ 与 shift 导数 $D$ 的记号分开。对角标量主相位取
\[
 \mathscr P_\sigma=\operatorname{Op}^w
 [ (S_r^x B)\cdot \xi+\sigma S_{4r}^x p_{S_r^x G}(\xi)] .
 \tag{5}
\]
这里及下文低端均可取一致固定平滑化。外截断使 (4)、(5) 的输入输出在固定倍内。和 R4-D 的相位相比，外截断只删去每壳 $L^2$ 算子范数 $O(1)$ 的尾。理由是对 $x$ 变化的 $S_r G$ 以输出点为中心作一阶 Taylor，$I-S_{4r}$ 杀掉常数和线性项，二次项由半阶模给 $O(1/r)$，乘 $|\xi|$ 即够；对 $|\xi|\partial_\xi$ 同理。更远尾在 $2^kr$ 上有 $O_m(2^{-km})$，因为 $m$ 阶空间微分后的二次余式在 $1/r$ 的中心权下为 $O_m(r^{m-1})$。若尾达到 $|\xi|$ 以上，Weyl 输入输出可能不再相当，此处以带外截断的 (5) 为实际算子，在 R4-D 的逐壳论证中同步保留。即使在某个固定倍频移处需比较，也只在两个相当环之间作比较。**不能**仅凭算子在相当环上的零阶界断言任意高到低尾的带权界。

### 2.3 重构

在单环 $H$ 的中心 $x$ 固定 $g=h(x)$。下面写 $\Delta_H R(g,D_x)u$ 表示**先定 $g$ 取常系数 Fourier 乘子，再在 $x$ 处求值**。以
\[
  T_\pm(P,W)=t\,j\Pi(P\mp v^i W_i),\quad t=|\xi|^{1/2}d ,
\]
定义 $R_\sigma$ 为来自 $u_\sigma$ 的冻结 TT 逆，即
\[
 P_\sigma=(2t)^{-1}j^*u_\sigma,\qquad
 W_{\sigma,i}=-\sigma(\xi_i/p)P_\sigma,\qquad D_\sigma=0 .
\]
规极化 $R_0\Theta$ 定为
\[
 P_0=2(\xi\otimes\xi/p^2)\Theta,\qquad W_{0,i}=0,\qquad
 D_0=(C\xi\otimes\xi/p^2)\Theta.
\]
于是 $S_gD_0=P_0$，$A_g R_0=0$。记 $u_0=\Theta$，有
\[
 \Delta_H(Y,D)=\sum_{\tau=0,\pm1}\Delta_H R_\tau(g,D_x)u_\tau+r_H,
\quad
 \begin{array}{ll}
 \|r_H^Y\|_\infty\lesssim1,&
 \|r_H^Y\|_2\lesssim H^{-1/2} E_H,\\
 \|r_H^D\|_\infty\lesssim b,&
 \|r_H^D\|_2\lesssim H^{-1/2}(b E_H+F_H).
 \end{array}                                                       \tag{6}
\]
此结论允许再乘重缩光滑的环乘子，估计对其有限阶半范数线性。

**证明。** 本节各环核都可被任意固定大幂的 $H^3(1+H|y|)^{-m}$ 支配，符号中的卷积和取 $|\xi|\partial_\xi$ 不改变这一规则。以下用 $L^\infty,L^2$ 两种成本。$\Delta_H(a\,U_1U_2)$，其中 $a$ 为 $h,G$ 的固定多项式、$U_i$ 为 $Y,\partial G,\Theta$ 的分量，在这两种范数至多 $(H,\sqrt H E_H)$。把一条 $U$ 换为 $D$，够用的界为
$(bH,\sqrt H (bE_H+F_H))$。证法为至少一条场频率大于 $c_0H$ 时，先用其自身的 $L^2$ 高尾和另一条场的 $1/H$ 球平方平均作 Cauchy，再对中心积分。无穷范数用两条平方平均。若二者都低，则有一条多项式系数为高，用其 $O(H^{-1}E_H)$ 的 $L^2$ 和两条低场的无穷范数；若全低则频率不合。$b+\ell_H\lesssim b\sqrt H$，所有含 shift 的式子至多有一条 $D$。

对二阶约束在冻结系数后出现的散度误差，先写成 $\partial[(a-a(x))U]$ 和前述二次项。按一阶逆算子计，任一环零阶核作用于 $(a-a(x))U$ 的代价是
$(1,H^{-1/2}E_H)$，涉及 $D$ 时改为 $(b,H^{-1/2}(bE_H+F_H))$。对高 $U$ 用核内 $|a(y)-a(x)|\lesssim |x-y|^{1/2}$；低 $U$ 与 $a(x)$ 的乘积无贡献，$a(y)$ 至少有一条系数高。若含 $\partial G$ 则已列入包络。由 (2) 先控制冻结的 $W$ 之迹和散度，再控制 $P$ 的迹、散度减所列规项，最后对 $D$ 用 shift 式。$W$ 沿导数指标的梯度型为精确恒等式。这给出 (6) 的非 TT 部分。TT 部分用 (4) 的左量化与 $R_\sigma$ 相乘。核内 $S_r h(y)$ 偏离 $h(x)$ 至多 $C H^{-1/2}$ 乘固定次快降权的逆，故复合误差满足同一界。常数部分正好由两支的和与差重构。

还有一项会在高低反置时使用。冻结 $g=h(x)$ 有
\[
 \Delta_H G(x)=-C\,\Delta_H h(x)\,C+\rho_H,\qquad
 \|\rho_H\|_\infty\lesssim H^{-1},\quad
 \|\rho_H\|_2\lesssim H^{-3/2} E_H .                              \tag{7}
\]
从 $G h=I$ 同时减去两个常值后，余式恰为环核作用于
$(G(y)-G(x))(h(y)-h(x))$ 再右乘固定矩阵。低低部分为零，其余用一条高尾 $L^2$ 和另一条半阶差。该证明也适用于任一稍宽的光滑环。


## 3. 精确到单对数余项的一次变分

本节是全频拼接的主要步骤。先把 (1) 排成散度式，记 $X=(Y,D)$，
\[
 \partial_tY=A_h(\partial)_{\rm div} X-\partial_a(B^a Y)
                         +\mathcal R_h(X,X).
 \tag{8}
\]
$A_h(\partial)_{\rm div}$ 指将 $A_h(\xi)$ 中 $i\xi$ 一律置于系数外。$\mathcal R$ 取下列二次式的任一有序双线性化
\[
 \begin{split}
 \mathcal R^P&=Q-(\partial_iG^{ij})W_j-\Theta P+PGP
                     -D^TP-PD+\operatorname{tr}(D)P,\\
 \mathcal R^{W_i}&=-D^k{}_i W_k+\operatorname{tr}(D)W_i .
 \end{split}
\]
$\partial_iG=-GW_iG$，$\Theta$ 在式中按迹展开。这样第二微分不会落在未控制的高频尾上。

### 3.1 单一公式

取非零频率 $\xi,\eta$ 的两个输入 $X_1,X_2$，记
\[
 \kappa=\eta+\xi,\quad \zeta=\eta+\xi/2,\quad
 \ell_1=-i\xi^j W_{1,j}/|\xi|^2,\quad b_1=-iD_1\xi/|\xi|^2 .
\]
后两项为普通欧氏 Fourier 逆导，$b_1$ 是 shift 的振幅，与 $b(t)$ 无关。以 $L=L_\sigma$，$p=p_{g^{-1}}$，$\delta$ 表示对**度量 $g$** 微分，$s_r$ 为 $S_r$ 的截断函数。定义有序两波符号（尚未乘外环）
\[
 \begin{aligned}
 \mathcal B_{\sigma,M}(X_1,X_2)
={}&L(g,\kappa)\left\{\delta A_g(\kappa)[\ell_1]X_2
                      +\mathcal R_g(X_1,X_2)
              -i(\kappa\cdot b_1)\,\upsilon(\eta/M)Y_2\right\}\\
 &+s_{c|\eta|}(\xi)
 \left\{\delta L(g,\eta)[P_1] Y_2+
    \delta L(g,\eta)[\ell_1] A_g(\eta) X_2
   +i\sigma p(\kappa)\delta L(g,\eta)[\ell_1]Y_2\right\}\\
 &+ i\sigma s_{c|\zeta|}(\xi)\,
          \delta p(\zeta)[\ell_1]\,L(g,\eta)Y_2 .
 \end{aligned}                                                    \tag{9}
\]
$\upsilon$ 是支在充分小固定球且在更小球等于一的低通。最后一项的截断只有 $\zeta\ne0$ 且 $|\xi|\ll|\zeta|$ 时使用。所有 $\psi_M(\kappa)=\Delta_M(\kappa)$ 支集以外的值均无意义。最底环只保留 $\ell_1$ 所需的差分即足够。更精确地，低 h 在第一、二、三行的 $M/N$ 型项**合并后**过零频，其余含底环分量的低高项并入余项。

在 $x$ 固定 $g=h(x)$，按普通双 Fourier 乘子取值。定义
\[
  \mathcal F_{\sigma,M}=
     |D_x|^{1/2}\Delta_M(\partial_t+i\mathscr P_\sigma)Z_\sigma .
\]
则
\[
 \mathcal F_{\sigma,M}(x)=
 \operatorname{Op}^{(2)}_{x}
 \left[\psi_M(\kappa)|\kappa|^{1/2}\mathcal B_{\sigma,M}\right](X,X)(x)
       +e_{\sigma,M}(x),\qquad
 \|e_{\sigma,M}\|_2\lesssim
       (b+\ell_M)E_M+b F_M .                                     \tag{10}
\]
与 $u$ 的定义相容，外乘 $|\kappa|^{1/2}$ 是在冻结式内的**输出**乘子，不应换成 $|\eta|^{1/2}$。低端截断常数可依图而定。

### 3.2 核内展开的证明

令 $x$ 为外层输出，$g=h(x)$，$B_*=B(x)$。先写 $\partial_t+B_*\cdot\partial$ 作用于 (4)，同时从相位扣去 $B_*\cdot\xi$。该运算在取值后冻结，**不对** $g,B_*$ **求导**。凡含 (4) 或 (5) 之处，其相邻频率都可截在 $M$ 的固定倍，各相邻核均为 $1/M$ 快降。复合核中任一内部点 $y$ 计入距 $x$ 的固定阶多项式矩。以下写 $O$ 只是省去这些矩。

1. $S_{c|\alpha|}h(y)-g$、$S_{c|\alpha|}G(y)-g^{-1}$ 的代价为 $O(M^{-1/2})$，$\alpha$ 表示所涉高频。$S_{c|\alpha|}(B-B_*)$ 为 $O((b+\ell_M)/M)$。对重缩后的任意固定阶频率微分亦然。对 (5) 中的 Weyl 内核，只将 $y$ 换成两点的中点；其相位仍须在频率**中点**计算。对 $p_{S_r G}$ 的一次变分，其中 $S_r(G-C)$ 可换为 $-C S_r(h-g) C$，误差 $O(M^{-1})$，由卷积前的点态二次 Taylor 余式。一次变分外侧的 $S_{4r}$ 保留常数及全部 $S_r$ 线性项。两次差对任何一阶高乘子都只付常数，乘高输入即满足 (10)。所用核结论也可直接对各环重缩的频率积分分部证明，毋须对原系数作高空间微分。
2. $(\partial_t+B_*\cdot\partial)S_r h$ 可换成 $S_r P$，费用为 $O(b+\ell_M)$。确实 $S_r(S_hD)$ 由球平均控制，$S_r((B-B_*)\partial h)$ 由 shift 模与球平均控制。此处 $S_rP$ 本身为 $O(\sqrt M)$，故 $\delta L$ 可在 $g$ 取值，仍只付 $O(1)$。这给出第二行首项。
3. $\mathcal R_h(X,X)$ 的贡献用 $L(g,\kappa)$ 即可，因为 §2.3 的乘积界容许再乘 $M^{-1/2}$。系数取 $g$ 也一样。若两个一阶因子均低于 $c_0M$，原式有一条高系数，取 $L^2$ 范数 $O(M^{-1}E_M)$，另两条低频至多 $C b M$；冻结式在此区全零。不是将任意乘积的 $L^2$ 误当有统一界。
4. 对 $A_h(\partial)_{\rm div}X$，先看 $X$ 不低于 $c_0M$ 的部分。导数移到环核，每次系数差费用 $M^{-1/2}$，故保留零阶与一次项即可。系数在 $y$ 处的一次项为 $\delta A_g[\ h(y)-g\ ]$。若 $X$ 低于 $c_0M$，则只有 $h$ 或 $G$ 在 $M$ 的固定倍有贡献。$G$ 在这里用 (7) 变换到 $h$，再移到 $x$ 冻结，费用至多 $C M\cdot M^{-3/2} E_M \cdot b\sqrt M$。$L$ 的剩余一次变化乘这种高系数与低 $X$ 也是合格的。这里每次为固定紧环，底层 $X$ 可合并估计。
5. 对 $-\partial((B-B_*)Y)$ 取 $Y$ 在 $\upsilon$ 的补集时用核内 shift 差，至多 $(b+\ell_M) E_M$。在 $\upsilon$ 内只有 $B$ 在 $M$ 的固定倍有贡献。保留 $B$ 线性项，$L$ 的变化多一个 $M^{-1/2}$，乘 $M\cdot F_M/M\cdot\sqrt M$ 可付。这样得到第一行最后一项。$D$ 进入 $A_h$ 的那一条**不可**用此省略。
6. 整个常系数项由 (3) 消失。线性项中，$h(y)-g$ 的减常值部分也消失，因为对任意常值增量 $k$ 求导有
\[
 L\,\delta A[k]X +\delta L[k] A X
  + i\sigma p\,\delta L[k]Y + i\sigma\delta p[k]\,L Y=0 .
 \tag{11}
\]
因此所有单增量项都可直接 Fourier 表示为 (9)，未留下输出系数 $h(x)$ 乘另一个大主项。$\delta L$ 在 (4) 的输入频率 $\eta$，$\delta p$ 在 $\zeta$，而左端常系数投影在 $\kappa$，三处各有独立来源。

为具体说明高尾支集的细节，可先在外环和 $\mathbb L$、$\mathscr P$ 之间插入等于一的稍宽光滑环，再作变分。在 $\delta L,\delta p$ 线性项中，输入输出之差 $\lesssim cM$，故所有插入量为一。$\mathcal R$ 与 $\delta A$ 的乘积输出直接被原来的 $\psi_M(\kappa)$ 限制，原始两输入则允许任意高。余项一律用插入核，不要求原始输入本身都在 $M$。该做法同时证明了 (10) 中各 $M^{-1/2}$ 差作用于内部点时的核矩界。

### 3.3 符号的尺度与粗半波式

当 $N=|\xi|\ll|\eta|\sim M$，(9) 表面上的 $M/N$ 是 (11) 在 $\kappa=\eta,\zeta=\eta$ 的左端。故合并以后 $\sqrt M\,\mathcal B$ 是作用于 $X_1,X_2$ 的一致光滑零阶符号，以 $\xi/N,\eta/M$ 重缩，并对 $s=N/M$ 光滑至零。反置时 $|\eta|\ll|\xi|\sim M$，第二、三行消失，第一行同样有界。两输入尺度 $H\gtrsim M$ 相当时，以 $\xi/H,\kappa/M$ 为独立变量有同样的界。后者若 $H\gg M$ 只有第一行，$\delta A$ 带 $M/H$。这些界在 $g$ 紧子集上对任意固定阶参数导数均成立。

有需要时无需 (10) 也能得到粗半波式。对 $\tau=\pm1,0$ 有
\[
 (\partial_t+B\cdot\partial+i\tau \operatorname{Op}^l(p_G))
       \Delta_H u_\tau=f_{\tau,H},
\quad
 \|\Delta_Hu_\tau\|_2\lesssim E_H,\quad
 \|\Delta_Hu_\tau\|_\infty\lesssim\sqrt H,\quad
 \|f_{\tau,H}\|_2\lesssim b\sqrt H (E_H+F_H),\quad
 \|f_{\tau,H}\|_\infty\lesssim b H.                              \tag{12}
\]
直接按本节第 1–5 步只减常系数而不减一次项，所有残差均合格。含高 $D$ 的一阶项先由 (3) 杀掉常数部分。$\Delta_H |D_x|^{1/2}$ 与相位交换，使用 $1/H$ 核的半阶差或 shift 差，分别付 $\sqrt H$ 或 $b+\ell_H$。左相位与 (5) 的同环误差相同。$\tau=0$ 用 $V\Theta$，将 shift 交换项在高尾写成散度和 $D\Theta$，再用 §2.3 的乘积界。这里 $E_H,F_H$ 仍可用平方高尾，重要的是对真正两高回到 $H$ 的粗界先在 $1/H$ 球上作 Cauchy，不能无穷求和 $\sqrt J$。


## 4. 主壳两个代数检验

将 (9) 的两输入按 (6) 的 $R_\tau$ 重构。先只看两个 TT。法向时间频率为 $-\tau p$，即在 $\eta$ 的第 $\tau$ 支有 $P_2=-i\tau p(\eta)\ell_2$，$A_g(\eta)X_2=-i\tau p(\eta)Y_2$。故 (9) 第二行精确为
\[
 s_{c|\eta|}(\xi)
  \delta L(g,\eta)
   [P_1+i(\sigma p(\kappa)-\tau p(\eta))\ell_1]Y_2 .               \tag{13}
\]
该式在截断过渡区仍成立。

### 4.1 有向共线与二阶消失

第一行把 $\delta A,\mathcal R$ 两序合并。两个输入为 TT，$D_1=D_2=0$，故第一行在原物理指标中只有 $P$ 分量。在真正的 $\kappa$ 横截面压缩后，它在共线处为零，且角向一阶导数为零。给出一个无需算 Ricci 各项的证明。在 $g$ 正交坐标中，所有符号在**取 $j$ 坐标以前**都是对物理旋转等变的，调和 Ricci 的代数式亦然。$W_i=i\xi_i\ell$，故欧氏逆导在这里恰好还原 $\ell$，不会引入外部方向。共轴时，绕轴转 $\pi/2$ 把每个横向 TT 输入和横向 TT 输出都变号。双线性输入的合成不变，输出必须为零。再转 $\pi$，输入输出都不变，横向方向增量变号。用与旋转相容的极化微分（比如将固定横向 TT 张量投到新平面）即得一阶导数为零。改变光滑极化坐标的导数只乘已消失的物理双线性映射。$\mathcal R$ 被任意分为有序项时应合并后使用这条证明。

第三行 $\delta p(\zeta)[\ell_1]$ 有两个横角，因 $\ell_1$ 对 $C\xi$ 横截。若三个**有向**方向相同，
$\tau_1\xi/|\xi|=\tau\eta/|\eta|=\sigma\kappa/|\kappa|$，则 (13) 括号为零且一阶角导数为零。故整个 TT 符号在该集合二阶消失。频率比趋零时必须在 §3.3 的合并符号上取重缩导数。其一致光滑性和对每个正频率比成立的这两个零点给出一致二阶零点。

若 $|\xi|\ll|\eta|$ 且 $\tau=\sigma$，可不把低输入分成两支。令
$d_C=p(\zeta+\xi/2)-p(\zeta-\xi/2)$。把低 TT 的 $P_1$ 系数直接抽成 $P_1+i\sigma d_C\ell_1$，剩余项取 $P_1=-i\sigma d_C\ell_1$。此时 (13) 恒零。第一行、第三行的角检验对 $\xi$ 与 $\zeta$ 的两个相反共轴方向都适用。这严格给出 R4-D (6.1) 的零点。这里相位负支同时改变 $d_C$ 前的符号。

### 4.2 $s=0$ 的 Hermitian 部直接计算

低高同支时应把 (9) 乘高输入对应的逆 $L$，即从 $Z_\sigma$ 回代 $Y_2$。此处**不**用 $u_\sigma$ 的逆，因后者对应另一阶能量。取 $g=I$，$\eta=H z$，$|z|=1$，高支 TT 为 $\pi=P_2$，$w=\ell_2=i\sigma\pi/H$，$Z=2d j\pi$。该计算在任意冻结正交坐标中进行，$H$ 仅在本小节表示 $p(\eta)$。考察 $|\xi|/H\to0$ 的零次项。低场取真实的 TT $a=\ell_1$ 和 $P_1=T$，对空间 Fourier 因子 $i\xi a$ 以实导数 $\partial a$ 解读。

下列三个压缩规则给出全部实部。

* $\delta(d)/d=(\operatorname{tr}T+T_{zz})/4$，$\delta v_z=-T_{zz}/2$。$\delta(j\Pi)$ 在自身平面上的 Hermitian 部为 $-\operatorname{tr}_\perp T/2$。最后一式由对两个协变指标内积求导以及
$\Pi(T\pi+\pi T)=\operatorname{tr}_\perp T\,\pi$
得到。$\Pi$ 的幂等性给 $\Pi(\delta\Pi)\Pi=0$。故 $\delta L[T]Y_2$ 相对 $Z$ 的 Hermitian 部为
\[
       \operatorname{tr}T/4-\operatorname{tr}_\perp T/2 .
\]
第一行 $T\pi+\pi T-\operatorname{tr}T\,\pi/2$ 则贡献恰好相反的量。若变动的是频率方向而非度量，$j\Pi$ 的相应压缩只有反 Hermitian 连接。
* 对空间项，(13) 给 $\sigma\partial_z$ 作用于上式中的低 $a$，所以 Hermitian 部为 $\sigma\partial_z a_{zz}/2$（$a$ 无迹）。计算第一行的静态 Ricci。在线性 TT 输入时，调和约化和未约化 Ricci 的二次变分只差一个对称梯度，因线性调和偏差皆零。此梯度在输出的**真实** $\kappa$ 上被杀掉。用联络变分
$\delta\Gamma^k_{ij}=\tfrac12 g^{km}(\nabla_i w_{jm}+\nabla_j w_{im}-\nabla_m w_{ij})$
代入 $\delta\mathrm{Ric}$，得 $-2\delta\mathrm{Ric}(w)$ 等于协变 Laplace 作用于 $w$、曲率乘 $w$ 和某个协变对称梯度之和。该梯度的平背景部分也为零，故一次低变分后仍为可杀的对称梯度。曲率乘 $w$ 有两次低微分。到所需的阶，余下的 $P$ 输出为
\[
 i\sigma H a_{zz}\pi
 +2\sigma(\Gamma_z(a)^T\pi+\pi\Gamma_z(a))
 +O(|\xi|^2 |a||\pi|/H),\qquad
 (\Gamma_z)^k{}_j=\tfrac12(\partial_z a_{kj}
                      +\partial_j a_{kz}-\partial_k a_{zj}).
\]
空间 Laplace 中的 $\delta^{ij}\Gamma^k_{ij}$ 因 TT 为零。$\Gamma_z$ 横向块的对称部是 $\partial_z a_\perp/2$，故连接项相对 $Z$ 的 Hermitian 部为 $-\sigma\partial_z a_{zz}/2$，抵消 (13)。
* 最后，$L(\kappa)$ 作用于 $i\sigma H a_{zz}\pi$ 的 $d$ 频移给 $-\sigma\partial_z a_{zz}/4$，其余频移是上面的反 Hermitian 连接。第三行
\[
 i\sigma\delta p(\eta+\xi/2)[a]
   =-i\sigma H a_{zz}/2
    -i\sigma(\xi\cdot a z-\xi_z a_{zz}/2)/2
    +O(|\xi|^2 |a|/H).
\]
主项与第一行的主项抵消，$\xi\cdot a z=0$，所余实部 $+\sigma\partial_z a_{zz}/4$ 正好抵消 $d$ 的频移。

由此同支主壳在 $s=0$ 为反 Hermitian。所算的是对实低场的压缩，故做 Weyl 伴随时应把 $\xi$ 与 $-\xi$ 成对共轭。把高输入坐标由 $\eta$ 改写为中点 $\zeta$ 不改变此零次结论，因为 (11) 已使合并符号光滑到 $s=0$。空间正交化若以不同于当前 $j$ 的坐标作检验，差别也是单位坐标的反 Hermitian 连接。由此 (9) 的同支低 TT 系数具备 R4-D §6 的两项代数条件。


## 5. 分离输入、非共振支与真正的两高回落

### 5.1 余项的口径

在 $q$ 的给定紧区间 $I\Subset(3/2,2)$ 上，记 $\|E\|_{q,L}^2=\sum M^{2q}L_M E_M^2$，$L=1$ 或 $\ell$。以下用 $L=1$ 时可省去。对 $Z$ 方程的余项 $e$ 记 $e_M^\#=\||D_x|^{1/2}\Delta_M e\|_2$。允许用
\[
 e_M^\#\lesssim b\ell_M E_M+b F_M+
         \sum_{H\gtrsim M}(b+\sqrt{H/M}) E_H
 \tag{14}
\]
以及在任一项上作快速衰减的可和拓宽。它在变阶能量中的作用至多
\[
 C b\|E\|_{q,\ell}^2+C b\|F\|_q\|E\|_q .
\]
即使没有 $q>3/2$，这里只需 $q>1/2$。$F$ 的前项也可放宽到 $b\sqrt{\ell_M} F_M$，但下面不需要。

取足够小的 $d_0\ll c$，使 $|\xi|<2d_0|\eta|$ 时 (9) 的两个相位截断在低高正序均为一，在高低反序均为零，$\upsilon$ 反序为一、正序为零。用光滑截断 $\alpha(\xi,\eta)$ 在 $|\xi|<d_0|\eta|$ 为一、支在 $|\xi|<2d_0|\eta|$，加上其反序及余下项作单位分解。分离区合并有序符号与其反序，仅在正序 $\alpha$ 上计算。这样在分离区除了最外层 $\psi_M|\kappa|^{1/2}$，符号已完全无关 $M$。

低腿用 $C_N=S_N G$ 的 TT 投影取 $P_N,h_N$，$N=|\xi|$ 的二进环，$W_N$ 由 $h_N$ 还原。$D_N,\Theta_N,r_N^Y$ 和改换冻结度量的总无穷成本每个 $N$ 至多 $C b$，由 (6)、$N^{-1/2}\cdot\sqrt N=1$。**低 $D$ 不乘高 $D$**。低 $Y$ 的规和残项乘高 $D$ 时若按每低壳 $O(1)$ 计，会多一个 $\ell_M F_M$，实际在这里改用下面的分解。由 (6) 高 $D$ 的主项为 $R_0\Theta_M$，$L^2$ 用 $E_M$；余项有 $M^{-1/2}$，与全部低 $Y$ 的 $\sqrt M$ 之积只付 $C(bE_M+F_M)$。因此仍是 (14)。对高 $Y$ 用 (6) 类似，全部剩余只含高 $\tau=\pm1,0$ 三支。低 $P_N,h_N$ 在半波拆分时按 (6) 也可还原成 $u_{+,N},u_{-,N}$，费用同前。

这里受高频壳频率乘子的输入，应先按 §3.3 消除表面 $M/N$，再用 (6)。例如有 $H$ 环上的重缩光滑矩阵 $a(\eta/H)$，可在核中写
$\operatorname{Op}_x^l(a\,\Delta_H)(Y-R(g(x),D_x)u)$。该项的 $L^2$ 界是 $C H^{-1/2}E_H$，不是对裸的 $Y-R(g(y),D_y)u$ 重新求任意高尾。双变量光滑乘子按各环 Fourier 展开成两个这种单环核，有限阶矩均可求和。这里 $g(x)$ 是同一输出点，故即使 $N\ll H$ 也无需把高腿误移到 $1/N$ 外。

### 5.2 同支矩阵势

高输入 $\tau=\sigma$，输出写成 $Z_\sigma$ 方程。记 $\nu_{\sigma,N}$ 为 (9) 两序之和取**负号**，乘 $\alpha$，按上述低 TT 与高 $Z_\sigma$ 的逆代入。高余变量取 $\zeta$，在系数内部 $\eta=\zeta-\xi/2$，$\kappa=\zeta+\xi/2$。定义矩阵势
\[
 V_\sigma=\sum_N\operatorname{Op}^w[
    \operatorname{Op}^l_{\rm low}
       (\nu_{\sigma,N}(C_N(x),D_x,\zeta))[P_N,h_N](x)] .
 \tag{15}
\]
这里 $\nu$ 的 $C_N$ 表示逆度量；$\nu$ 内已含 TT 投影。可在每个 $N$ 的外系数再加 $S_{K N}$，$K$ 为大而固定的数，$K d_0\ll c$，使输入输出严格可比。由 §4 这正是 R4-D §6 的矩阵。事实上 (15) 与 (10) 的同支项，在 $M$ 环的差满足 (14)。证明在 $M$ 环写 Weyl 核，$\operatorname{Op}^l_{\rm low}$ 作用于 $1/N$，Weyl 核自身作用于 $1/M$。将 $C_N$ 和高重构的 $G$ 统一到输出 $G(x)$，多付 $C N^{-1/2}$；乘低幅 $C\sqrt N$ 即常数。$S_{K N}$ 在常系数情形对低频线性偏移为恒等，变系数差仍只付 $N^{-1/2}$。常系数下在 Weyl 核的物理中点取低场，恰好给 $\zeta=\eta+\xi/2$，不需作频移近似。高输入转回 $Z_\sigma$ 的 $|\eta|^{1/2}$ 是准确的 Fourier 乘子，未把它换成输出频率。

### 5.3 高反支和高规

若高输入 $\tau=-\sigma$ 或 $0$，低输入取 $u_{\mu,N}$，$\mu=\pm1$，则有
\[
 \Phi=\sigma p(\kappa)-\tau p(\eta)-\mu p(\xi),\qquad |\Phi|\ge c_1 M
\]
且 $\Phi/M$ 在两环重缩光滑。记正号的 (9) 两序之和乘 $\alpha$ 且代入 $u_{\mu,N},u_{\tau,H}$ 后为 $A_{\sigma\mu\tau}$，这里 $H\sim M$。在各 $H,N$ 的输出处冻结 $G_H=S_HG$，用
\[
 \mathcal C_\sigma
  =\sum_{\mu,\tau,N\ll H}
   S_{\le c' H}^{\,\rm coeff}
    \operatorname{Op}^{(2)}_x
       \left[\frac{A_{\sigma\mu\tau}(G_H;\xi,\eta)}{i\Phi(G_H;\xi,\eta)}\right]
                      (u_{\mu,N},u_{\tau,H}) .
 \tag{16}
\]
$S_{\le c'H}^{\,\rm coeff}$ 只对双线性乘子中的空间系数低通，不作用于输入，$c'$ 取小固定数。上述记号中 $u_{\tau,H}=\Delta_H u_\tau$。有
\[
 \big\||D_x|^{1/2}\Delta_M\mathcal C_\sigma\big\|_2
      \lesssim M^{-1/2}E_M .
 \tag{17}
\]
若 $u_0=\Theta$ 亦用同式。$(\partial_t+i\mathscr P_\sigma)\mathcal C_\sigma$ 等于所需反支和规项，误差为 (14)。

详细核对如下。单项按外 $M^{1/2}$ 计，乘子大小 $O(1/H)$，因低幅 $\sqrt N$ 而有 (17)。在输出点以 $B_*$ 同时平移所有变量，冻结 $G(x)$。$G_H$ 的物质导数为 $O(\sqrt H+b+\ell_H)$，系数低通引起的 shift 平移差也至多同量级。高输入 $1/H$ 核内的相位变化为 $O(\sqrt H+b+\ell_H)$，低输入 $1/N$ 核内为 $O(\sqrt N+b+\ell_N)$，包括 $B(y)-B_* $。外相位经 (5) 和冻结所付至多是高输入的量级。将 $S_{\le c'H}^{\rm coeff}$ 换成恒等并将 $G_H$ 换成 $G(x)$，费用 $H^{-1/2}$ 乘合并前 $O(H)$ 的相位。以上都乘 $\sqrt N/H$ 后再求和，给 $O(b E_M)$。原输入的 $f$ 按 (12) 逐一付
\[
 Cb(N/H) E_M+ Cb\sqrt{N/H}(E_M+F_M),
\]
不需要 $F$ 的无穷范数。余下的冻结作用正是 $i\Phi$ 乘 (16)。若需校核外层 $\psi_M$ 位置，在 $1/M$ 点击的系数差为 $O(M^{-1/2})$，乘未修正的 $\sqrt N$ 可付。$V_\sigma\mathcal C_\sigma$ 由 (17) 与 $O(\sqrt M)$ 的整环势界直接付掉。至此用
\[
 Z^\star_\sigma=Z_\sigma-\mathcal C_\sigma
\]
作高阶能量，真正两高回落项中仍保留原始 $u_\sigma$。

### 5.4 两输入相当

余下有 $|\xi|\sim|\eta|\sim H\gtrsim M$。若有 $D$，将其置于 $L^\infty$，只付 $C b E_H$。纯 $Y,Y$ 也可把任一非 TT 部分置于 $L^\infty$，费用 $C E_H$。确实 (6) 在每一个输入点给出 $O(1)$ 的余项，$R_0\Theta_H$ 同样。将两个重构平面从各自输入点移到输出点，代价 $O(\sqrt{H/M}E_H)$。这里在 $\xi/H,\kappa/M$ 双变量上的快降核给出两个输入点间尺度 $1/H$，共同点到输出尺度 $1/M$，所以只对后者使用半阶模。若保留 $R$ 中的高乘子，与前述核复合仍遵守同样的规则。重缩 Fourier 展开或直接对三个频率积分分部即可。

得到全频方程的主要结论
\[
 \begin{split}
 (\partial_t+i\mathscr P_\sigma+V_\sigma)Z^\star_\sigma
     &=\mathcal H_\sigma +e_\sigma,\\
 |D_x|^{1/2}\Delta_M\mathcal H_\sigma
     &\ \doteq\sum_{H\gtrsim M,\ \mu,\tau=\pm1}
       \operatorname{Op}^{(2)}_x
       [a_{\sigma,M,H}^{\mu,\tau}(G(x),\xi/H,\kappa/M)]
                                         (u_{\mu,H},u_{\tau,\sim H}).
 \end{split}                                                     \tag{18}
\]
$\doteq$ 表示本式逐环使用，差计入 (14)，不假定右侧单环表达式已经严格支于输出环。$a$ 由 (9)、$\psi_M(\kappa)|\kappa|^{1/2}$、两高重构和余下截断决定，重缩光滑界统一，并在 $\mu \xi/|\xi|=\tau\eta/|\eta|=\sigma\kappa/|\kappa|$ 处二阶消失。特别是过渡区截断不破坏零点，见 (13)。

若配对任一低测试 $w_M$，将 $a(G(x))$ 的锚点移到第二条高输入的物理点，误差 $O(\sqrt{H/M} E_H\|w_M\|_2)$。常系数移动后，两个独立变量变成 $\xi/H$ 及**低测试频率的反号** $-\lambda/M$，即原来 $\kappa/M$ 的位置；第三条腿由零总频确定。故 (18) 确实给出 R4-D §8 的三线性标量，低测试无需在任何物理 TT 平面内。此处移动只在符号 $a$ 上，不展开 $w_M$ 内的能量算子。


## 6. 实际低测试的方程

本节暂调用 R3-D §8 与 R4-D §§2–6 的低高矩阵能量候选。说明所需的精确内容，以及如何避免要求整套变换保持球平均界。写 $r=q+1/2$，$\mathscr P,V$ 为两支直和。用 $J=|D_x|$（低端光滑正化）。$q(t)$ 在紧区间 $I$ 内。以 $H^s_{\ell^a}$ 表示**平方**权 $\ell_M^a M^{2s}$ 的空间，$a=0$ 时略去下标。

### 6.1 所需算子结论

取拉回的正能量算子 $\mathfrak M_r$。需要以下三条，对 $r$ 在固定紧区间有效。
\[
 \begin{split}
 \langle \mathfrak M_r z,z\rangle&\asymp \|z\|_{H^r}^2,\qquad
 \langle\partial_r\mathfrak M_r z,z\rangle
      \ge c\|z\|_{H^r_\ell}^2-C\|z\|_{H^r}^2,\\
 \|\mathfrak M_r z\|_{H^{-r+t}_{\ell^a}}&\le C\|z\|_{H^{r+t}_{\ell^a}},
 \qquad t=0,-1/2,\quad a=0,1,\\
 \left|\left\langle
 (\partial_t|_r\mathfrak M_r+i[\mathscr P,\mathfrak M_r]
      -V^*\mathfrak M_r-\mathfrak M_r V)z,z\right\rangle\right|
         &\le C b^2\|z\|_{H^r_\ell}^2 .
 \end{split}                                                    \tag{19}
\]
另需 $|\langle\partial_r\mathfrak M_r z,z\rangle|\le C\|z\|_{H^r_\ell}^2$。以上是 R3-D (8.3)、R4-D §6 的**证明层面**所用的固定阶数算子界，并非仅由 (8.3) 作为抽象演化不等式即可反推。第二行来自原低底 Weyl 符号的 $M^{2r}$ 壳界与外侧变换的任意固定有界阶数 Sobolev 有界性，$\ell$ 由同一壳局域性保留。第三行要取绝对值，因而固定 $r$ 分析中对所有误差均需双边控制。若改动低频，可在有限低区用固定正权并另付 $C b^2\|z\|_{H^r}^2$。

由自伴性和极化，设 $r'=-A b^2$，$A\ge1$，必有
\[
 \left\|(\dot{\mathfrak M}+i[\mathscr P,\mathfrak M]
            -V^*\mathfrak M-\mathfrak M V)z
                     \right\|_{H^{-r}_{\ell^{-1}}}
       \lesssim (1+A)b^2\|z\|_{H^r_\ell} .                       \tag{20}
\]
这是避免将所有中频共轭逐次时间求导的办法。无须假设 (20) 的算子误差在相距很远的频率间也有相同的快速衰减。

### 6.2 时间导数恒等式

取 $z=Z^\star$。以
$A_M=\widetilde\Delta_M J^{-1/2}$，$\widetilde\Delta_M$ 在 $\psi_M$ 上为一。真实测试与其方程为
\[
 w_M=M^{-2q} A_M \mathfrak M z,\quad
 g_z=(\partial_t+i\mathscr P)z ,
\]
\[
 (\partial_t+i\mathscr P) w_M
 =-2 q'\log M\,w_M+
 M^{-2q}\big[
     i[\mathscr P,A_M]\mathfrak M z
    +A_M(\dot{\mathfrak M}+i[\mathscr P,\mathfrak M])z
    +A_M\mathfrak M g_z\big].                                    \tag{21}
\]
于是 (18) 在能量导数中的贡献正好为
$2\operatorname{Re}\sum_M M^{2q}\langle w_M,J^{1/2}\Delta_M\mathcal H\rangle$。
取自伴实偶的 $\Delta_M$ 且 $\sum_M\Delta_M=I$，不要求各环互相正交。

令 $L=1,\ell$。由 (19) 第二行和 (17) 有
\[
 \sum_M L_M M^{2q}\|w_M\|_2^2\lesssim \|E\|_{q,L}^2 .
\]
对 (21) 把左端换成
$\partial_t+B\cdot\partial+i\sigma\operatorname{Op}^l(p_G)$，所余 $f^w_M$ 可分成 $f_M^0+f_M^1+f_M^A$，使
\[
 \begin{aligned}
 \left(\sum_M \ell_M M^{2q-1}\|f_M^0\|_2^2\right)^{1/2}
    &\lesssim b\,\|E\|_{q,\ell},\\
 \left(\sum_M \ell_M M^{2q-1}\|f_M^1\|_2^2\right)^{1/2}
    &\lesssim b\,\|F\|_{q,\ell},\\
 \left(\sum_{M\ge M_0}\ell_M M^{2q-1}\|f_M^A\|_2^2\right)^{1/2}
    &\lesssim (1+A)b^2
        \sup_{M\ge M_0}\frac{\ell_M}{\sqrt M}\,\|E\|_{q,\ell}.
 \end{aligned}                                                    \tag{22}
\]
最后一项仅来自 (20) 与 $q'$，可将 $M_0$ 取得任意大。证明如下。

* $(\partial_t+i\mathscr P)z$ 的 $H^{r-1/2}_\ell$ 范数由 (18) 直接估为 $C b(\|E\|_{q,\ell}+\|F\|_{q,\ell})$。未做三线性正规形时，右侧两高项最粗为 $\sum_{H\gtrsim M}\sqrt H E_H$，乘 $M^{q-1/2}$ 仍有可和比 $(M/H)^{q-1/2}$。$V$ 每环至多 $C\sqrt M$，且只在相当环。故对 $A_M\mathfrak M g_z$ 用 (19) 的 $t=-1/2$ 即得。$V^*\mathfrak M z$、$\mathfrak M V z$ 也一样，且无 $F$。
* $[\mathscr P,A_M]$ 的算子界为 $O(b)$，两端频率在 $M$ 的固定倍。以 $1/M$ 核在输出处冻结 (5)，常值项与 $A_M$ 可交换，其余由 $M\cdot M^{-1/2}\cdot M^{-1/2}$ 以及 shift 差支付。(5) 换成普通左相位的误差在 $w_M$ 上至多 $C b\sqrt M\|w_M\|_2$。
* 在 (20) 中 $A_M$ 与 $M^{-2q}$ 使对应能量指数从 $-r$ 正好配到 $q$，故再多的 $\ell_M/\sqrt M$ 正是由 $\ell^{-1}$ 换成 $\ell$ 并降半阶的代价。$q'$ 项同理。

(21)–(22) 尤其说明，低测试虽然局部频率化，其输入可以包含整个能量的非局部纠正。$A$ 大时第三行的小系数不可省略。直接把全部 $f_M^w$ 估成 $C_A b^2\sqrt M$ 乘两种包络再取 $A$ 大吸收，会同时造成两个循环。

### 6.3 与三线性估计的接口

对低测试取共轭，时间符号反转。R4-D §8 只需要两个高输入满足 (12)，低测试及其 $f^w$ 在 $L^2$。在其证明里，一次原函数的系数是 $c/\Phi$，二次者另乘 $\mathfrak d\beta_J$ 及频率，均不含 $b$，因为 $\beta_J$ 由 $P,\partial h$ 给出。因此时间导数落在三条输入的任一条上时，**仅有该条自己的 $f$ 系数**。落在高腿时可始终把该腿取 $L^\infty$，其余一高与测试取 $L^2$。落在低测试时用 (22)。若 $f^w_M$ 不局限在低环，R4-D §8.3 的 $\beta$ 横频分组仍然适用，因 $J<c'M$ 的频移被实际输出帽强制限制到固定扩大后的输入环，其余参数 Fourier 尾按重缩导数取和。若两个高腿的 $f$ 必须用到 $L^2$，也只给 $b\|F\|_{q,\ell}\|E\|_{q,\ell}$，不出现 $b^2\|F\|_{q,\ell}$。

取 $\delta=\min I-3/2>0$，按 (8.1) 的 $(M/H)^\delta$ 和 $\ell_M\le\sqrt{\ell_M\ell_H}$ 用 Young 求和。用 $M\ge M_0$ 的三线性原函数，$M<M_0$ 直接用两高的粗估（$q>1/2$）。由此能量
$\mathfrak E=\langle\mathfrak M z,z\rangle$、$\mathfrak D=\|z\|_{H^r_\ell}^2$
满足如下条件性结果
\[
 \begin{split}
 |\mathcal B|&\le \varepsilon\|E\|_q^2,\\
 (\mathfrak E-\mathcal B)' + c A b^2\mathfrak D
 &\le (C+\varepsilon A)b^2\|E\|_{q,\ell}^2
       + C b\,\|F\|_{q,\ell}\|E\|_{q,\ell}
       + C_{A,\varepsilon} b^2 \|E\|_q^2 .
 \end{split}                                                       \tag{23}
\]
其中 $\mathcal B$ 是 (18) 的三次及带 $\beta$ 的高次校正，$\varepsilon$ 由 $M_0$ 充分大取得。除了 (22) 第三行，$A$ 的额外来源是 $M^{2q}$ 的时间导数，乘校正的 $M^{-c_1}\ell_M$ 一样可任意小。固定小环不需任何未知大常数乘最高对数项。


## 7. 内区化的独立细节

本节说明 (19) 和变比三线性估计如按 R3-D、R4-D 所列核和符号实现，怎样在固定有余量的内球上使用。取一个较晚起点 $t_0$，记 $a=(a_0(x)-C_*\int_{t_0}^t b)_+$，$0\le a_0\le1$，光滑且支在调和图固定内球。$C_*$ 足够大，使 $a$ 在每条同步线不增。缩短终段后 $a$ 在更小固定球上有正下界。以大整数 $m$ 取权 $a^m$；下文所需有限个微分阶数先定，再取 $m$。$C_*$ 的最终选择只用 (19) 椭圆常数、坐标速度及 $a_0$ 的一阶界，其他含 $C_*$ 的误差只改变 Gronwall 低阶常数。

### 7.1 低系数的局部使用

把 $h,G,P,B$ 等在更大固定球以光滑截断延拓到全空间常背景，远处 $B,P$ 为零，保持 $h$ 正定，$G$ 取其逆。每条场的零阶球界、有限次低通后的导数界保持。**不在过渡带使用真空方程。** 由 (8)，延拓后的 $\partial_t h$ 为 $L^2$ 有界，$\partial_t P$ 为 $L^2$ 的散度加 $L^1$，诸界至多 $Cb$，均由延拓前的局部式乘固定截断得到。对 $G$ 用链式法则。$B$ 无需时间求导。$a$ 的支集、所有实际真空计算的稍大区域和过渡带之间留三层固定正距离。

在 (19) 中前两行的大小和正性只用同一时间层的界。第三行对支在第一层的输入使用；(20) 允许测试支在第二层。依据是 R3-D 的低底原函数由 $N,R$、$J,m'$ 的矩形核及冻结点值组成，$R\gtrsim N^{3/4}$，$m'\gtrsim J^{7/8}$，在内区对方程代换时远处任何导数落到这些核上，给任意幂衰减，有限低端计 $Cb^2$。固定小尺度系数乘更高原函数时，应对**发生方程代换的尺度**计衰减，不声称低底含固定 $N$ 的项在 $H$ 有任意幂衰减。中频矩阵变换用 $H^\alpha\lesssim N$、$R\gtrsim N^{3/4}$ 或底端 $N\gtrsim H^\beta$，故其中所需方程代换的远尾均有 $H$ 任意幂衰减。原始幅度、有限次归一化导数及一次时间导数在外部只需有某个固定多项式增长，延拓的分布界足够。若有固定方向隐式定义，值与归一化导数按原有压缩求解；所有带时间导数的低环公式先局部代换再用同一压缩。无需把解在过渡带重新解成真空发展。

相对高腿的空间局部性可用以下形式检验。令 $T_{H,H'}$ 是输入、输出分别在 $H'\sim H$、$H$ 的算子块，已除掉 $H^\nu$ 阶数。若
\[
 \|\operatorname{ad}_{x}^{\gamma} T_{H,H'}\|_{2\to2}
      \le C_\gamma H^{-\delta|\gamma|},\qquad
 \operatorname{ad}_{x_j} T=[x_j,T],                               \tag{24}
\]
则把两端分成边长 $H^{-\delta}$ 的立方块，块间 $L^2$ 范数按格距任意指定次幂衰减。确实对最远坐标用两块中心差乘算子，移出 $x_j$ 的对易和两端中心偏差，迭代即可。因而在固定间距的内外区之间给任意幂衰减。若一阶时间导数只满足多出固定多项式 $C b^2 H^K$，仍有同样的远尾结论。对 (20) 的全输出，先在第二层以内用极化，再对外部输出用远尾。

(24) 对低底权由 R3-D (8.2) 取 $\delta<1-\alpha/4$。对 R4-D 的矩形基本算子，$x$ 的对易等于对 Weyl 高变量微分，代价 $(H\theta)^{-1}\lesssim H^{-3/4}$，乘积用 Leibniz；为保守可取 $\delta=1/3$。这里即便不在嵌套对易里追踪所有小增益，也可如下处理。每个生成元是**有限**个矩形因子的有限深度对易多项式，单项粗界为 $H^K$ 乘固定对数幂，$K$ 与继续求的高频变量微分次数无关；继续微分每次得 $H^{-3/4}$。取足够多次即得任意高次的远块估计。结合无微分时的原始算子界，对格距大的块得到 (24) 的后果，尺度放宽到 $H^{-1/3}$。人工流用 R4-D §5.2 的小范数余项截成足够多但固定的乘积，余尾在给定有限 Sobolev 阶数上任意幂小；求一次时间导数时只需多留固定次。若只求这种**弱化的格距结论**，不要求多项式粗界也满足原始小增益。非相当输出用原有频率尾。以下对 $\mathfrak M$ 只需这一弱化后果。对 $\mathscr P,V_\sigma$ 使用未作角分解的 (5)、(15)，核尺度为 $1/H$。

### 7.2 加权包络和算子

记 $E_M^a,F_M^a$ 为各高环先取 $\|a^m\Delta_J\cdot\|_2$ 再按 §1 作尾和，加 $M^{-K_0}$、$bM^{-K_0}$ 以容纳任意指定高次小误差。$K_0$ 先固定大于所有要用的能量阶。未带权的有限量为 $\|(Y,\Theta,\partial G)\|_2\lesssim1$、$\|D\|_2\lesssim b$。只取固定有限个误差阶数。一个常用规则是，对 $d=m,m-1/2,m-1$，$L\gg1$，$0<\epsilon\ll\delta$，
\[
 |a^d(x)-a^d(y)|\le
 C_m(1+L^\delta|x-y|)^{m+1}
       [L^{-\delta+\epsilon}a^d(y)+L^{-d\epsilon}].
 \tag{25}
\]
按 $a(y)\ge L^{-\epsilon}$ 或相反，用一阶差与幂界即可。对取整块算子界的格距论证，可避免调用随 $m$ 增长的微分数。先把距离 $>L^{-\delta/2}$ 的块按固定目标阶 $K_0$ 取尾，近处统一用 (25) 中 $\delta/2$ 替代 $\delta$、括号常数化。这时 $m$ 可以在最后决定。对低高精度要求较大的全环核，保留任意小的损失而非除二。下文 $L^{-K_0}$ 类型误差总是与已知未带权量相乘。

由此 $\|a^m f\|_{H^q_L}$ 与 $(\sum_H H^{2q}L_H\|a^m\Delta_H f\|_2^2)^{1/2}$ 互相控制，另付 $C\|f\|_2$，$L=1,\ell$。一个证明是将 $f$ 本身分环，$a^m$ 的带外频率由固定次光滑性给任意所需幂，带内由 $[\Delta_H,a^m]$ 和 (25) 用小幂吸收；正向可直接用相邻环三角不等式。$d=m-1/2,m-1$ 同理。还可用
\[
 \|a^{m-1}\Delta_H f\|_2
       \le H^\epsilon\|a^m\Delta_H f\|_2
             +H^{-(m-1)\epsilon}\|\Delta_H f\|_2 .                \tag{26}
\]
所有结论对 $z$ 的 $H^r$ 与半阶移位一样有效。

在 (6)、(10)、(14)、(17) 中如在输出先乘 $a^m$，可改用 $E^a,F^a$。具体在 $1/M$ 核的加权球 Cauchy 内将 $a^m$ 移到用于 $L^2$ 的那条高尾。近处两权可用常数比较加 $M^{-K_0}$，远处用固定高幂核尾。对高尾的未加权部分务必用**整尾** $L^2$ 或局部平方和，不能求和裸的 $\sum_J\|\Delta_J Y\|_2$。单高环中的高系数乘低场时将权放在高系数上。低高符号及 (16) 的低腿一律无权，外 $\psi_M$ 和高腿之间仅有 $1/M$ 核，符号已经按 (11) 消去一级大项。尚需单列的是两高落到 $M\ll H$ 的主项。

### 7.3 远比与近比两高的区别

若 $H\gtrsim M^{3/2}$，在 (10) 的原始两高项**重构之前**直接按整尾估计。两高符号在 $\xi/H,\kappa/M$ 光滑，故每 $H$ 对应快降核
$k_M(y)k_H(z)$，分别移动两输入共同点与相对点。将 $a^m$ 移到一条 $L^2$ 腿，另一条用半径 $1/M$ 球平方平均，得到
\[
 \lesssim b\sqrt M (E^a_{c M^{3/2}}+F^a_{c M^{3/2}})
         +C b M^{-K_0}.
\]
若另一条为 $D$，第一条没有 $F$；若第一条含 $D$，另一条无需乘 $b$，所以尾误差只付 $b$。此处按 $H$ 求和在共同点、相对点和频率上一起 Cauchy，局部有
$\sum_{H\gtrsim M}\int_{B_{1/M}}|\Delta_HY|^2\lesssim M^{-2}$
和相应的 $D$ 版，直接对近区用 Plancherel、远区用核尾。对低输出的外权 $M^q$，有 $\sqrt M\,M^q/(M^{3/2})^q=M^{(1-q)/2}$，故该项适合 (23)。这一步既避免了 $M^{-K_0}\sqrt H$ 对未知外区高尾的错误求和，又不需在远比区对 TT 作替换。

若 $M\gtrsim H^{2/3}$，一次 $1/M$ 核的权转移误差至多
$C M^{-1+\epsilon}\sqrt H E_H^a$ 加任意固定幂小量，且 $M^{-1+\epsilon}\sqrt H\lesssim1$。因此可在 (18) 的两高标量型中将 $a^m$ 移到**一条** $L^2$ 高腿；另一条 $L^\infty$ 高腿只乘等于一于稍大球的固定截断 $\chi$。具体取
\[
 u_H^a=\widetilde\Delta_H(a^m \Delta_Hu),\qquad
 u_H^\chi=\widetilde\Delta_H(\chi\Delta_Hu).
\]
稍宽环外的误差用 $a^m,\chi$ 的高频尾，$\chi$ 外部的影响在原来 $1/M$ 核上任意幂小。二者满足 (12) 所需要的对应半边界，$u_H^a$ 用带权 $L^2$，$u_H^\chi$ 用不带权 $L^\infty$。对 $\partial_t a^m$、空间截断导数用 (26)，其多出的 $H^\epsilon$ 小于允许的 $\sqrt H$。对 (12) 中的左相位交换，用完整环上 $1/H$ 核；先在 $\widetilde\Delta_H$ 略宽处插入另一频率截断，超出的系数尾用前述差估计。故 $f^a$ 的界为 $C b\sqrt H(E_H^a+F_H^a)$ 加 $C b H^{-K_0}$，$f^\chi$ 为 $C b H$。后一条在 $\chi$ 外用投影尾和延拓区域分布界。

适用 R4-D §8 时，$u_H^\chi$ 总可指定为 $L^\infty$ 腿。$\beta$ 在带权高腿上时采用该节 §8.3 的组帽 $L^2$ 论证，如同低测试。三线性原函数中核长度至多 $C/(M\theta)$，$M\theta\gtrsim M^{3/4}$。故方程代换发生于第二层以外的部分，按核尾或 $u_H^\chi$ 的外部尾任意幂小，全部频率满足 $H\lesssim M^{3/2}$，外部粗多项式界足够。这一做法无须把空间权贯穿三线性原函数中每一个角截断。


## 8. 边界通量与闭合

### 8.1 加权能量施加的位置

现在用 $y=a^m z$，$z=Z^\star$，直接把 (19) 施给 $y$。令 $\mathcal L=\partial_t+i\mathscr P+V$，则
\[
 \mathcal L y=a^m\mathcal L z+\mathcal G,\qquad
 \mathcal G=(\partial_t a^m)z+[i\mathscr P+V,a^m]z .
\]
$J^{1/2}\Delta_M (a^m\mathcal L z)$ 与 $a^m J^{1/2}\Delta_M\mathcal L z$ 的差可以计入 (14) 的带权版。理由是对 $a^m\Delta_H\mathcal L z$ 先用 (12)、(17) 的证明给出粗 $H^{1/2}$ 余项（以 $J^{1/2}$ 归一后），相邻环的权交换用 (25) 在 $1/H$ 核上取得 $H^{-1+\epsilon}$。对相远环，$\mathcal L z$ 在外部每壳只有 $C b H^K$ 的粗界也够，用 $a^m$ 的带外 Fourier 尾即可求和。该粗界来自 (8) 的分布界，及 (16) 中只对 $Y,\Theta,h$ 求时间导数的公式。未在这一步事先假定 (23)。

直接对 (5) 的 Weyl 核用物理差的 Taylor 公式，得
\[
 \mathcal G=m a^{m-1}(-C_* b\,I+\mathscr T)z+\mathcal G_1,\qquad
 \mathscr T=\partial_j a_0\operatorname{Op}^w(\partial_{\xi_j}\mathscr p),
 \tag{27}
\]
$\mathscr p$ 为 (5) 的完整符号。$\mathscr T$ 在所用各阶空间的算子范数至多 $C b$。常数不含 $m,C_*$。$\mathcal G_1$ 满足
\[
 \|\mathcal G_1\|_{H^r}\lesssim C_{m} b(\|E^a\|_q+1),\qquad
 \|\mathcal G\|_{H^{r-1/2}_{\ell}}\lesssim
          C_{m,C_*} b(\|E^a\|_q+1).
\]
具体，$i[\mathscr P,a^m]$ 的线性差用分部得 (27)，二阶差只付 $C_m b H^{-1}$ 乘 $a^{m-2}$ 的输入，$[V,a^m]$ 只付 $C_m H^{-1/2}$ 乘 $a^{m-1}$ 的输入；将 (26) 作一次或两次即可。频率尾仍由权的高阶光滑性控制。$\mathscr T$ 的高变量导数中包括所有开度截止导数，这些导数保留 $O(b)$ 的零阶界。第二式多出的 $C_{m,C_*}$ 可避免乘最高对数项，因其对 $E^a$ 端无对数。具体在 (22) 中新增 $C_{m,C_*} b(\|E^a\|_q+1)$ 后与 $\|E^a\|_{q,\ell}$ 相乘，用 Young 付 $b^2\|E^a\|_{q,\ell}^2+C_{m,C_*}(\|E^a\|_q^2+1)$。

### 8.2 正权的移位

为说明负项有正确符号，取 $T=I$ 或 $\mathscr T/b$。有
\[
 \left|\left\langle\mathfrak M a^m z,a^{m-1}Tz\right\rangle-
  \left\langle\mathfrak M a^{m-1/2}z,T(a^{m-1/2}z)\right\rangle\right|
 \le C_m(\|E^a\|_q^2+1).                                        \tag{28}
\]
证明先将裸的 $z$ 分环。$a^d z_H$ 和 $a^d T z_H$，$d=m,m-1/2,m-1$ 的非相当环尾有任意指定幂衰减，因 $a^d$ 有足够次连续导数且 $T$ 的频移限在固定倍，$\partial_j a_0$ 有任意阶。故只需考察所有频率都在 $H$ 固定倍内，在 $\mathfrak M,T$ 两端插入宽环。用 §7.1 的格距结论，任意两块相距 $> H^{-1/6}$ 的部分，除掉 $H^{2r}$ 后按预定高次小量计。近块内 $a$ 的变化是 $O(H^{-1/6})$。将出现在三个相邻点上的 $a$ 先各换成相同块的常数，常数项因总次数 $2m-1$ 完全相同。若该常数大于 $H^{-\epsilon}$，两式的每个差由 $C_m H^{-1/6+2\epsilon}$ 乘两个 $a^m$ 的输入估计；若更小，则以 $C_m H^{-(2m-1)\epsilon}$ 乘两裸输入估计。取 $\epsilon<1/24$。格距求和用固定幂衰减，或直接用边长 $H^{-1/6}$ 作大块，在相邻大块间用原始算子范数。由 (17) 与 §7.2 求和得 (28)。这样处理没有把 $a^{1/2}$ 单独当作高阶 Sobolev 乘子。

以 (28)、(19) 和 $\mathscr T$ 的零阶界，(27) 的主贡献至多
\[
 2m b(-c C_*+C)\|a^{m-1/2}z\|_{H^r}^2
          +C_{m,C_*} b(\|E^a\|_q^2+1).
\]
先取 $C_*$ 大，首项非正。故能量测试取 $w_M=M^{-2q}A_M\mathfrak M y$，方程 (21) 中用 $y$ 替换 $z$。$y$ 支在内区；(20) 的全输出按 §7.1 处理。§7.3 的一条加权高腿使所有乘积含两条带权 $L^2$ 输入。得到 (23) 的带权版，另加 $C_{m,C_*,A,\varepsilon} b^2$，$\mathfrak E,\mathfrak D$ 相应地用 $y$。

### 8.3 椭圆端与时间历史

以下整理闭合不等式的系数次序。R4-D §§7、11 的分数阶规结论给，对 $L=1,\ell$，$\sigma=q-1$ 单调不增且留在 $(1/2,1)$ 的紧区间，
\[
 \|a^m d\Theta(t)\|_{H^{\sigma(t)}_L}^2
     \le C_{\rm ini}+
      C\int_{t_0}^t(1+\|a^m DK(\tau)\|_{H^{\sigma(\tau)}_L}^2+
                           R_a(DK))\,d\tau .
\]
$DK$ 此处是空间协变微分。$R_a$ 是该稿 (11.1) 前所列零阶权余项，由该稿 §§11.1、11.3 的普通导数插值和联络乘子估计，整个积分至多 $C\int(1+\|E^a\|_{q,L}^2)$。分数阶比较在早先每层都用较大的 $a$ 值，此处用到同步线上权不增；不要求各层调和图有统一二阶坐标变化。

直接用 (6) 的 $Y$ 行与 $\partial G$ 的 (7)，支在足够高处的 $H^{-1/2}$ 误差可吸收。$a^m\Theta$ 的 $H^q_L$ 用 $a^m d\Theta$ 的 $H^{q-1}_L$ 加常数控制，来自微分权的项以 (26) 和低频插值吸收。再用 (17) 的半阶增益，得到
\[
 \|E^a\|_{q,L}^2(t)
 \le C_{\rm ini}+C \|y(t)\|_{H^{r(t)}_L}^2
            + C\int_{t_0}^t\|E^a\|_{q,L}^2(\tau)\,d\tau .
 \tag{29}
\]
上述吸收在每一条带权包络上采用 (25) 的余量，常数不依赖高截断。对 $F$ 由 (6) 的末行高处吸收 $H^{-1/2}F_H^a$，低区由 $b$，得
\[
 \|F^a\|_{q,L}\le C b(1+\|E^a\|_{q,L}).
 \tag{30}
\]
这解释了为何从 (14) 到 (23) 保留 $b F$ 而不用 $b^2 F$。由 (29) 的积分 Gronwall，右端的历史可换成 $\int\|y\|_{H^r_L}^2$ 加初值常数。

最后取 $A$ 充分大，使 (23) 中不含 $A$ 的 $b^2\|E^a\|_{q,\ell}^2$ 项经 (29)–(30) 之后，瞬时部分小于 $c A b^2\mathfrak D/4$。再取 $M_0$ 大使 $\varepsilon A$ 和校正能量的系数充分小。取终段 $\int b^2$ 小以保持 $q\in I$ 并按 Fubini 吸收历史对数项。$C_{\rm ini}$ 与实际起点有关，可在选好终段以后任意大，不影响吸收系数。积分后用普通 Gronwall，得
\[
 \sup_{t_0\le t<t_*}\big(
   \|h(t)\|_{H^{1+q_-}(U')}+\|K(t)\|_{H^{q_-}(U')}\big)<\infty,
 \quad q_-=\min I>3/2 ,
 \tag{31}
\]
其中 $U'$ 为权有固定正下界的较小内球。所有能量计算可先在终点以前的任一紧时间区间作光滑计算，再用估计常数与所取终点无关。

**(31) 的地位。** 这是以 (19)、R4-D §8 的三线性命题以及同步规的分数阶历史估计为条件的局部延续结论。局部使用还依赖这些命题的所列核实现与内区方程代换，而不仅是某个全空间有界性断言。若这些先行命题均正确，则按 R4-D §12 的重置时空波坐标和有限传播给内球的统一时长光滑局部发展。尚不能把 (31) 视为已经排除了原题所有弱延拓。即使 PDE 论证逐步核实，原题还要取得整片同步几何，处理 MGHD 的粘合和全局因果障碍以及泛型量词。


## 9. 反查前稿时发现的一处错误及补算

### 9.1 R4-D §3.3 第 2 项

那里写的中间不等式
\[
 \frac{\psi^2+R^{-1/2}}{\sqrt I}
         \left(\frac I{J\phi}+\frac1\psi\right)
 \lesssim R^{-1/2}
\]
**一般不成立**。例如 $I=J=N$、$\psi=1$、$\phi=\theta^{7/12}$，第一项比右边大 $\theta^{-1/12}$。不应将全部量先并入 (3.4)。原目标是再与 $A^{(0)}$ 对易并除 $H/N$ 后有幂余量，此处可以直接修复。保留 $R\le I\le J\le N$、$\psi\gtrsim R/I$、$\phi\gtrsim\theta^{1/3}(R/J)^{1/4}\gtrsim\theta^{7/12}$。第一项只用
\[
 \frac{\psi^2+R^{-1/2}}{\sqrt I}\frac I{J\phi}
          \lesssim \frac1{\sqrt J\,\phi}.
\]
再乘 $\sqrt{J/N}/\theta$，得 $C/(\sqrt N\theta^{19/12})\lesssim N^{-5/48}$。第二项中 $\psi/\sqrt I\lesssim R^{-1/2}$，$1/(\sqrt{IR}\psi)\lesssim \sqrt N/R^{3/2}\lesssim R^{-1/2}$，原界够用。这个修改允许任意固定对数幂，连同 $[[B_J,Q_J],A]$ 使用。该修正只针对这个错误，不能作为其余尺度核算均已正确的证据。

### 9.2 R4-D §5.1 的参数平方和

该节使用 $f_j(C_N)$ 的 $J$ 环序列 $t_J$，$C_N=S_NG$，需要能对不同 $N$ 同时取上界。可先把 $f=f_j$ 固定。对 $J\le c'N$，$c'$ 充分小，
\[
 \|\Delta_J(f(S_NG)-f(G))\|_\infty\lesssim_f N^{-1}.
\]
将 $f$ 在 $G$ 展开一次，余项由 $C^{1/2}$ 模平方；导数 $f'(G)$ 的低于 $N/4$ 部分与 $S_NG-G$ 之积被 $\Delta_J$ 杀掉，高于该阈值部分又有 $N^{-1/2}$。因此 $\partial f(C_N)$ 的 $t_J$ 可以用固定场 $\partial f(G)$ 的 $t_J$ 加 $C_f J/(N\sqrt R)$ 代替。即使对固定 $R$ 的所有 $J\lesssim N\lesssim R^{4/3}$ 取后项最大值，平方和也只多 $O(\ell_R/R)$。参数 Fourier 级数中 $C_f$ 仅为固定多项式增长，系数快速衰减可付。


## 10. 新的尺度论证：可将同步膨胀下界改成时间可积

(31) 的前提是整片 $\inf\Theta>-\infty$。这里进一步考虑只有
\[
   \int_{t_i}^{t_*} \sup_{x\in B}(-\Theta(t,x))_+\,dt<\infty
   \tag{32}
\]
的高斯真空片 $-dt^2+h_t$，$B$ 是固定标签开球，起始片在闭内球上光滑。仍要求在 $t<t_*$ 有整片高斯图或浸入。若前述局部估计成立，则下列候选也成立。

**候选命题。** 在 (32) 下每个内点有一整片更小标签球的光滑同步延续。特别地，若终端只是一个真空局部方程首点或者同步束第一次退化，则 (32) 必失败。

不能把 $b(t)$ 或 $\sup_\tau|\Theta|$ 简单代成时变常数送进原有正规形。以下做法是把频率与长度在离散时刻同时重置，利用真空方程的缩放和 $\Theta$ 的单调性。在能量端还须检查初始高范数的**线性**增长，以及对数初值不能沿重置次数累加。

### 10.1 统一短柱的线性估计

在固定尺度，§§7–8 的图和低阶输入用同一组常数。设 $q_i\in I$，且 $q(t)=q_i-A\int_{t_i}^t b^2$ 保留在 $I$，$A$ 为 (23) 后一次选好的常数。则在足够短的柱上应有
\[
 \|Y(t)\|_{H^{q(t)}(B_{\rm in})}
   \le C\big(1+\|Y(t_i)\|_{H^{q_i}(B_{\rm out})}\big).           \tag{33}
\]
$C$ 与更高初值无关，$B_{\rm in}$ 是 $B_{\rm out}$ 的固定比例内球。球半径用统一归一尺度。现给出从 (23)–(30) 推到这一形式的核对。

R3-D §12.3 在平行差分中写了 $C_{\rm ini}+X$。实际端点量是 $|d\Theta_i(x)|+X(x)$ 和另一端同类项。无需 $d\Theta_i$ 的无穷范数。设 $X_i=|\partial\Theta_i|$。在稍大球内，
\[
 \int X_i^{2+2\sigma} L(1/(2+X_i))
    \le C\big(1+\|\partial\Theta_i\|_{H^\sigma_L}^2\big)
\]
对 $L=1$ 或 $L(r)=1+\log(2/r)$ 成立。确实对 $\partial\Theta_i$ 取尺度 $r$ 的局部平均，普通导数分部由 $|\Theta_i|\le C$ 给 $C/r$；中心差由分数核按 R3-D §12.1 和 R4-D §7.3 给 $Cr^\sigma L(r)^{-1/2}Y_{i,\sigma,L}(x)$，$Y_{i,\sigma,L}$ 为该点分数差的平方积分开根。$X_i$ 大时取 $r=C'/X_i$ 即得。空间权可在初始更大球取一。极大函数乘积于是用 Young
\[
 X_i^2 Z^\sigma \log(2+Z)
   \lesssim X_i^{2+2\sigma}\log(2+X_i)+Z^{1+\sigma}\log(2+Z)
\]
（按 $Z\lessgtr X_i^2$），$Z$ 为 R3-D §12 的 $\mathcal M(X^2)$。其余初值差本来只用 $H^\sigma_L$。因此 (29) 中的 $C_{\rm ini}$ 可用
$C(1+\|Y_i\|_{H^{q(t)}_L}^2)$，因为 $\Theta_i=\operatorname{tr}P_i/2$ 的微分用 §2.3 或 R4-D §7.2 的乘积。上式中迹按 $G$。球上先在稍大内球固定截断，所有涉及 $Y_i$ 的范数可用 $B_{\rm out}$ 上的统一范数。

$L=\ell$ 似乎会在每次重置多要一个对数初值。实际上 (23) 只需**积分** $b^2\|E^a\|_{q,\ell}^2$，而每一初始环有
\[
 \int_{t_i}^{t_f} b^2\,\ell_M M^{2(q(t)-q_i)}\,dt
     \le C\left(A^{-1}+\int_{t_i}^{t_f} b^2\right)
\]
由 $q'=-A b^2$ 直接积分。低频固定区取第二项。历史项中出现的初值对数也可在先用 (29) 后按相同方法付，因为 $b\ge1$。未带对数的 (29) 可直接用 $q_i$。初始 $\mathfrak E$ 与 (17)、(4) 添加的校正均由 $1+\|Y_i\|_{H^{q_i}}^2$ 控制。故 (33) 从同一闭合推出，初始范数再大也不改变允许的 $\int b^2$。

### 10.2 尺度钟和统一几何

固定一个内标签点。缩小原球到闭内球，设
\[
 A_0(t)=1+\sup_{x\in\bar B}(\Theta(t_i,x)-\Theta(t,x))
       =1+\sup_{x\in\bar B}\int_{t_i}^t |K|^2(\tau,x)d\tau.
\]
由 (32) 它单调连续可积。若有界，使用原整片版本。若无界，取 $L_0>1$ 为一个稍后选定的**固定大数**，令 $t_k$ 是 $A_0(t)=L_0^k$ 的首次时刻。在 $[t_k,t_{k+1}]$ 用长度单位
$\rho_k=L_0^{-k-1}$，即时间、空间按长度缩放，度量整体按 $\rho_k^{-2}$ 重标。归一化的时长
\[
 \delta_k=(t_{k+1}-t_k)/\rho_k,\qquad
 \sum_{k\ge k_0}\delta_k\le
        L_0\int_{t_{k_0}}^{t_*} A_0(t)dt \longrightarrow0 .
 \tag{34}
\]
在归一化末时刻及之前的固定长小段，逐标签 $\int |K_{\rm sc}|^2dt_{\rm sc}\le1$，$|\Theta_{\rm sc}|\le C$。任一长度 $d$ 的这样的时段，按时间一维 Cauchy 和 $\partial_t h=2K$，两端 $h$ 比在 $\exp(\pm C\sqrt d)$ 之间。这些界不含 $L_0$。

先说明如何取得第一个所需的尺度图。固定起始标签球中到边界有正余量。到 $t_k$ 为止，$h$ 和最初的标签度量比较至多损 $\exp(C+C\sum_{j<k}\sqrt{\delta_j})\le\exp(C+C'\sqrt k)$，由 (34)。所以相对 $\rho_k$ 尺度仍有任意大的内余量。由 R2-L L2.4 的单侧浸入调和半径及 (27) 取得以该点为心的固定归一球和 $C^{1/2}$、$\mathcal M$ 界。只需第一次选择浸入分支，以后全部在同一标签拉回片上缩球，无需证明高斯球在物理大流形上不自交。拉回片在中心有真正的局部逆分支。常数允许依赖固定归一球的大小，统一于所有 $k$ 和 $L_0$。

每次开始 $t_k$，已有中心值为 $I$ 的调和参数球，取半径 $4r_0$，$r_0$ 为足够小的固定数。下一次的这一球将由前一次的终图直接缩放而来。要取得这一块全部时刻的低端界，可将其标签固定，向前用 $\delta_k$，向后用固定小量 $d$。由上面时间比较，在这整个拉回片上始终有统一椭圆性和内余量。故每一内点每一层用 R2-L L2.4、(27) 有统一局部调和图及 $K$、$\partial h$ 球界。在拉回域中局部调和浸入可取固定内缩的单射分支：椭圆性给两方向微分有界，用像中的径向提升构造一支真逆，内缩后原域的径向线像一直留在该逆域，故提升唯一。有限覆盖给 $\int |K(t)|^2\le C$ 于下面要用的整块 Dirichlet 域。此前不需控制任何更高阶范数。

取半径 $2r_0$ 标签球，逐层作调和 Dirichlet 映射 $u(t,\cdot)$，边值就是开始时的恒等参数，$u(t_k)=\mathrm{id}$。$A_h=\sqrt{\det h}\,h^{-1}$ 在标签中的时变为 $O(|K|)$。在该短时块 $h(t)$ 与 $h(t_k)$ 统一接近，故 $u-\mathrm{id}=o(1)$ 于 $H^1$。必要的一阶不退化可沿 R2-L §2.2 的内区证明：在逐点已有的统一调和图中，$u$ 的分量有一致 $W^{2,6}$ 内估计，由近欧椭圆性或半阶系数得到。内域中的标签与这些图的双 Lipschitz 比可由两边的近欧程度取在 $1\pm\epsilon$。$L^2$ 接近性给极限的 $u$ 有同样局部距离界，导数从而非退化。内球上可沿径向取统一逆分支。$|\partial h|$ 球界换到 $u$ 图只多一个 $\partial^2 u$ 项，$L^6$ 在半径 $r$ 球上的平方积分为 $O(r^2)$。这里半阶模不要求随重置次数累加，统一低端来自每块的几何柱。若需度量在中心附近十分接近 $I$，初始和重置图可先利用上块半阶模取足够小区域，时间变动由 $\delta_k=o(1)$ 控制。


### 10.3 每块 shift 的累积预算

必须有 $\int_{\rm block} b^2\lesssim\delta_k$，不能每块只给常数。以下所有式均在块内的归一坐标。对 Dirichlet 式求一次时间导数，因边值固定，得
\[
 \begin{split}
 \iint|\partial_x\dot u|^2
 &\le C\iint|K|^2|\partial_x u|^2\\
 &\le C\delta_k+
  C\delta_k\int dx\left(\int |K|^2dt\right)
                       \left(\int|\partial_x\dot u|^2dt\right).
 \end{split}
\]
第一项用逐时 $K$ 的整域平方界，第二项用 $\partial_x u(t_k)=I$ 和时间 Cauchy。逐标签预算为一，故小块可吸收。Poincaré 又控 $\dot u$。在内层调和图 $B=\dot u\circ u^{-1}$，所以可取
$b=1+\|B\|_{H^1(\text{稍大内区})}$ 乘固定常数，满足上述积分界。

为核实这个 $b$ 足够，给出 (5.3) 的另一证明。写
$\operatorname{div}(G\nabla B)=\operatorname{div} F+f$，
$\|F\|_\infty\lesssim1$，$\int_{B_r}|f|\lesssim r^2$，此处将 (2) 的 $\Theta$ 移到散度中，另有 $\partial G\,\partial B$。在半径 $r$ 球按中心冻结原来的**非散度**主部，较准确的写法是
\[
 \operatorname{div}(C\nabla B)
  =\operatorname{div}[(C-G)\nabla B+F]+ f_0+(\partial G)\partial B,
 \qquad \int_{B_r}|f_0|\lesssim r^2.
\]
先前 $f$ 的球界只对 $f_0$ 断言，$\partial G\,\partial B$ 如下另估。对球中零边值 $\phi$，
\[
 \int |f_0\phi|\lesssim r^{3/2}\|\nabla\phi\|_2,\qquad
 \int |\partial G\,\partial B\,\phi|
      \lesssim \sqrt r\,\|\partial B\|_{L^2(B_r)}\|\nabla\phi\|_2 .
\]
第一式用 Newton 势的二次型 $\int |f_0|I_2|f_0|\lesssim r^3$，第二式用 R3-D §10.4 的 Schur 乘子界，因 $|\partial G|^2$ 的势至多 $Cr$。以常系数调和替代 $B=v+e$，有
\[
 (\fint_{B_r}|\partial e|^2)^{1/2}\lesssim1+\sqrt r D_r,\qquad
 D_r=(\fint_{B_r}|\partial B|^2)^{1/2}.
\]
设 $O_r$ 是 $\partial B$ 的均方振荡。取足够小固定 $\lambda$，调和梯度内估计给
\[
 O_{\lambda r}\le \tfrac12 O_r+C_\lambda(1+\sqrt r D_r),\qquad
 D_{\lambda r}\le D_r+C_\lambda O_r .
\]
固定内尺度起始值由 $Cb$ 控制，对 $r_j=r_0\lambda^j$，先和第一式，再用第二式得
$D_{r_n}\le C(b+n)+C\sum_{j<n}\sqrt{r_j}D_{r_j}$。
离散 Gronwall 给 $D_{r_n}\lesssim b+n$，代回得 $O_{r_n}\lesssim b$。中间半径同样。Poincaré、逐环平均和零均值核给 §1 所用全部 shift 界，特别是 $\|\Delta_M D\|_\infty\lesssim b$。这样没有对块与块重新建图的边界值求时间导数。

### 10.4 迭代、恢复高斯图

将 (33) 的归一化输出球半径记为 $r_1>0$，起点的外球可置于 $4r_0$ 内。坐标中心可沿同一标签平移，因 $B$ 的界和 (34) 只移动 $O(\delta_k)$。令 $X_k$ 表示第 $k$ 块起点 $4r_0$ 球上的 $Y$ 的 $H^{q_k}$ 范数，$q_{k+1}=q_k-A\int_{\rm block} b^2$。第一块取 $q_k=\max I$。先选 $L_0$，再选首块足够晚，由 (34) 和 §10.3 有 $q_j\ge\min I$ 于此后每块。

在 $t_{k+1}$ **直接使用刚才的终图**，中心平移、作条件数一致的常线性归一，将其空间坐标放大 $L_0$ 倍。这仍是调和图，只需此前 $r_1$ 球内的 $O(L_0^{-1})$ 半径。新单位下的 $Y$ 除固定的有界线性变换外正是 $L_0^{-1}Y(x/L_0)$。$\partial Y$ 的 $L^2$ 与 $\dot H^{q_{k+1}-1}$ 分数半范数分别有 $L_0^{-1/2}$ 与 $L_0^{1/2-q_{k+1}}$ 的缩放因子；$Y$ 本身的 $L^2$ 虽有形式上的 $L_0^{1/2}$，限制到旧半径 $O(L_0^{-1})$ 后由 (27) 的球界再得 $L_0^{-1}$。故
\[
 X_{k+1}\le C L_0^{-1/2}(1+X_k).                                 \tag{35}
\]
初始 $Y$ 的范数只需普通一阶导数和分数差分，这些在固定球上的等价常数对 $I$ 统一。无对数初值的 (33) 正是此处所需。新图的 $C^{1/2}$ 变化在固定 $4r_0$ 球内为 $O(L_0^{-1/2})$，保证 §10.2 所用的初始近欧假设。所有常数在选 $L_0$ 以前确定，可取 $C L_0^{-1/2}<1/2$ 且 $4r_0/L_0$ 留在旧内球。第一次图用 R2-L 的半径后再取所需固定小半径。每步保留同一中心标签。由 (35) 得 $X_k$ 最终一致有界。

最后 $(t_*-t_k)/\rho_k\to0$，因此从某个固定的晚 $t_k$ 用通常时空波坐标局部存在，就有覆盖 $t_*$ 的光滑局部真空解，统一的存在时长及空间余量用 $q_->3/2$。在新波坐标里从该初始片取法线测地线。统一 $C^1$ 度量界确保所有内线在所需短时内留在解域；对选定的这个 $k$ 解光滑，故法向指数映射一直光滑到 $t_*$，可能的焦点需另排除。只要法向指数映射是局部浸入，由局部 Cauchy 唯一性它与原高斯发展一致。在较小球上可用初始片向未来的依赖域作此比较：原高斯图的度量在 $[t_k,t_*]$ 各块分别可比，在每一块标签速度上界至多 $C\exp(C\sum_{k\le j\le l}\sqrt{\delta_j})$，第 $l$ 块的历时按第 $k$ 单位仅 $L_0^{k-l}\delta_l$，总位移趋零。因此小内域的过去均由初始内球确定。等价地将两发展嵌入同一局部 Cauchy 发展，沿相同初始速度的测地线用唯一性。对原同步束，体积因子
\[
 \frac{\sqrt{\det h_t}}{\sqrt{\det h_{t_k}}}
            =\exp\!\left(\int_{t_k}^{t}\Theta(\tau,\cdot)\,d\tau\right)
\]
由 (32) 一致有正下界。于是光滑法向指数映射到 $t_*$ 的微分也非退化。保留一个小球和短时余量即为同步延续。这里只作局部浸入，不要求所有标签的像域仍组成无自交的整个原空间。

这个方法对 $A_0(t)$ 的增长速率没有附加幂假设。例 $A_0(t)\sim (t_*-t)^{-1}(\log(1/(t_*-t)))^{-p}$ 时全部 $p>1$ 都在此范围；若仅为 $p=1$，则 (34) 失败，不能仍用这套逐块降低阶数的方法。


## 11. 适用范围和一个更弱的目标

若同步片在给定标签上已有终端正体积，且 $\log\sqrt{\det h}$ 在时间方向一致有 Dini 模 $\omega$，则 (32) 自动成立。因为沿每根线 $\Theta$ 不增，
\[
 (t_*-t)(-\Theta(t,x))_+
  \le \left(\log\frac{\sqrt{\det h(t,x)}}{\sqrt{\det h(t_*,x)}}\right)_+
  \le\omega(t_*-t).
\]
例如任意正的时间 Hölder 指数足够。只取连续模时此积分一般不足。甚至 $\sup_x\int_t^{t_*}(-\Theta)_+$ 趋于零也不蕴含 (32)：可以在互不相交的标签小球逐次放置单调阶跃，每个阶跃自距终端 $2^{-k}$ 处起，幅度 $2^k/k$，光滑化后保持单调。取阶跃之后满足附加的 $-\Theta'\ge\Theta^2/3$ 也可以（负向按常数倍 Riccati 演化，剩余时间不足以使之发散）。把球的体积取得足够小，时空平方积分同样可以有限。这个标量例子**未满足全部真空方程**，仅说明交换上确界和积分需要实质论证。

下面尝试对非 Dini 的情形再推进一步。想要固定 $q$ 的单块估计
\[
 X_{\rm out}\le C(1+X_{\rm in})^{1+C\delta} ,
 \quad \delta=\text{归一时间长度},\quad q\in(3/2,2)                 \tag{36}
\]
（$1+C\delta$ 可换成 $\exp(C\delta)$）。与 (35) 合用，$x_k=\log(2+X_k)$ 大时有
$x_{k+1}\le(1+C\delta_k)x_k-c$。若
\[
 \sum_{j\ge k_0}\exp\left(-C\sum_{k_0\le k\le j}\delta_k\right)
       =\infty,\qquad \delta_k\longrightarrow0 ,                 \tag{37}
\]
则 $x_k$ 不可能永久超过大常数。证明是除以逐步累乘因子后迭代。只需有一个足够晚的小 $x_k$，就能按 §10.4 用局部 Cauchy 占满剩余时间。此时在 (34) 的开头一半无需可和，只用 $\delta_k\to0$、$\sum_{j\le k}\sqrt{\delta_j}=o(k)$ 以及
$\sum_{l\ge k}\delta_l L_0^{k-l}\exp(C\sum_{k\le j\le l}\sqrt{\delta_j})\to0$。若在某处已有正体积连续极限，且 (37) 不从整体积分保证体积下界，则把该处的终端正体积另作假设，或只求光滑局部发展而非同步延续。特别 (37) 可容许
\[
 \sup_x(-\Theta)_+(t,x)
     =o\left(\frac1{(t_*-t)\log(1/(t_*-t))}\right),
 \tag{38}
\]
以及上式右端乘充分小的正常数的上界。由 $A_0(t_k)=L_0^k$ 先得 $t_*-t_k\lesssim L_0^{-k}$，再得 $\delta_k=o(1/k)$ 或 $\le c/k$ 即可。

### 11.1 高频截断的策略

直接令 $q$ 固定，会在 (23) 的最高能量上多一个不可计的对数。只在**低于某个事先选定的大阈值**用完整校正；更高频波使用冻结其底部开度的极低权。由高解范数给出的低场尾保证两个权在过渡区可以切换。先说明内区为一且所有低场估计在稍大球可用的情形，空间权的衔接见下。

固定一块上的高范数上界 $X\ge2$，相当于 $\|E\|_q\le X$。阈值不在这一块中求导。取大数 $H_0=X^D$，$D$ 足够大，$\Lambda_0=H_0^\alpha$，$\alpha=7/10$。由 Bernstein 与 (30)，$d=q-3/2>0$，
\[
 \|\Delta_J(Y,\partial G,\Theta)\|_\infty
     + b^{-1}\|\Delta_J D_{\rm shift}\|_\infty
       \lesssim X J^{-d}.
 \tag{39}
\]
这里 $D_{\rm shift}=\partial B$，指数 $D$ 只在本节表示选阈值的常数。若 $X$ 是稍大球上的范数，(39) 在内区成立，另加任意次幂小量。$\Lambda_0$ 以上因此可对低壳的每个 $O(1)$ 级余项改用可和尾，必要时先在 $J\le\Lambda_0$ 使用原估。具体如下。

* (10) 的 $b+\ell_M$ 来自 shift 的低梯度、差分。由 $\|\partial B_J\|_\infty\lesssim b$ 与 (39)，在所有频率可换成 $Cb\ell_{H_0}$。§5.1 的低 TT 替换每环余项在 $N>\Lambda_0$ 可以直接估原输入及重构的无穷范数，至多 $C b X N^{-d}$。低规乘高 $D$ 的余项仍按 §5.1 单独处理。若有实际的低壳在 (15) 的开度之内，也可直接按此尾估其算子范数。
* 两高回落中，若 $H>H_0$，在 $L^\infty$ 腿用 (39) 和 (4) 的全环核，最低级直接估计为 $C b X H^{-d}$ 乘另一个高包络，无对数。$H\le H_0$ 的三线性命题只需 $\ell_{H_0}$。$q$ 不变，(22) 不需要吸收含 $A$ 的任何项。
* 对标量实相位，**不能**用 $X N^{-d}$ 直接估高为 $H$ 的波上 $N>\Lambda_0$ 的所有系数，因为其大小为 $(H/N)X N^{-d}$。下面给出只对易一次的办法，不让大相位与所有中频修正直接交换。

### 11.2 高于阈值的能量与过渡

设 $\chi_0,\chi_1$ 为实频率截断，$\chi_0^2+\chi_1^2=1$，前者在 $H\le H_0$ 为一，在 $H\ge 2H_0$ 为零。记 $\mathfrak M=\mathfrak M_q$ 为 (19) 原能量（阶数实际为 $r=q+1/2$）。令 $W_0$ 为 R3-D §8 的**底部**正能量，在 $H\ge H_0/2$ 以固定 $\Lambda_0$ 构造。取
\[
 \mathfrak M^{H_0}=\chi_0\,\mathfrak M\,\chi_0+\chi_1 W_0\chi_1 .
 \tag{40}
\]
两部分均具有 (19) 前两行，后者计算 Weyl 余项用 $\Lambda_0\lesssim H^\alpha$。$W_0$ 相对于 $p_{\le\Lambda_0}$ 底部相位的导数界为 $C b^2\ell_{H_0}$，因为所有低壳求和均截在 $\Lambda_0$。对全相位之差，在每个高环除去 $H^{2r}$ 后用 R4-D (2.5) 的 $\theta=1$ 直接取交换子。$N\ge\Lambda_0$ 每壳的相位差为光滑角符号，其算子大小至多 $C b (H/N) X N^{-d}$，$x$-微分按 $N$ 重缩，允许快降尾。由逐壳 Taylor 或连续开度积分给出该式，$p_{S_NG}$ 的高系数用 $\Delta_NG$，未微分的平滑参数以 $S_N G$ 做卷积。交换成本 $C N/H$，因此可和。$N<\Lambda_0$ 的势 Hermitian 部按 §4.2 多一枚 $N/H$，反 Hermitian 部用 (2.5) 只付
\[
 C\left(N/H+\Lambda_0^{1/2+\epsilon}/H\right).
\]
乘 $X N^{-d}$ 后从 $1$ 到 $\Lambda_0$ 求和仍有幂余量，因 $\alpha<1$，$D$ 可取大。这里用的是 (15) 的精确势，$\nu$ 在 $s=0$ 的反 Hermitian 性是对实场的点态矩阵性质，额外的实空间截断不改变它。$N\gtrsim\Lambda_0$ 的势直接按 (39) 求和即可。

过渡区有一项需核对，$\|[\mathscr P,\chi_j]\|$ 即使按 (39) 也只给 $C b X$，并非单对数。在 $H\sim H_0$，有相对界
\[
 H_0^{-2r}\|\mathfrak M-W_0\|_{\rm shell}
       \lesssim H_0^{-c},\qquad c>0.
\]
由 R4-D §5.2 的整套中频流与恒等的差 $O(H_0^{1-3\alpha/2}\ell_{H_0}^C)$、R4-D §6.3 的底端变化及 R3-D (8.2) 中 $\partial_{\log\Lambda}$ 的界得。因 $X\le H_0^{1/D}$，可以在这些过渡交换项中把 $\mathfrak M$ 换为 $W_0$。把 $W_0$ 移过 $\chi_j$ 的费用至多 $C H_0^{-1}\Lambda_0^{1/2+\epsilon}$，仍足以支付 $X$。此后
\[
 \sum_{j=0,1}\chi_j[\mathscr P,\chi_j]
      =-\tfrac12\sum_{j=0,1}[[\mathscr P,\chi_j],\chi_j] .
\]
右端对 $N$ 壳多 $(N/H_0)^2$，乘 $C b(H_0/N)X N^{-d}$ 后至多 $C b X H_0^{-d}$。这是直接对 Weyl 频率偏移作两次差，亦由全环核的两次空间矩。$V$ 的同类一次交换按 $(N/H_0)X N^{-d}$ 可直接付掉。故在 (40) 上有
\[
 \big|\langle(\dot{\mathfrak M}^{H_0}
              +i[\mathscr P,\mathfrak M^{H_0}]
              -V^*\mathfrak M^{H_0}-\mathfrak M^{H_0} V)z,z\rangle\big|
       \le C b^2\ell_{H_0}\|z\|_{H^r}^2 .                        \tag{41}
\]
对 (22) 的低测试，若只用 (41) 极化给 $b^2\ell_{H_0}/\sqrt M$，在 $M$ 小时不可再丢一次完整 $\ell_{H_0}$。保留原来的 $\ell_M$ 三线性型估计，因 $\sup_M\ell_M/\sqrt M<\infty$，该项仍只付一个 $\ell_{H_0}$。或者在完整能量的低环区沿用 (20)。以上校核的目的在于将式 (23) 中的 $\|E\|_{q,\ell}^2$ 换成 $\ell_X\|E\|_q^2$。


### 11.3 固定阶数时的空间权

(39) 不能在整个延拓图上用未加权的未知 $X$。以下把它限制到同一块的内区范数，并处理以 $\rho$ 为尺度改变阈值时的代价。本节改用
\[
 a=(a_0-C_*\textstyle\int b^2)_+,\qquad
 X=2+\sup_{\rm block}\|E^{a,m}\|_q .
\]
$E^{a,m}$ 就是 §7 的 $E^a$，显记权次。先在平滑存在的紧子块上取这个有限数，不对 $X$ 求导。$a$ 在同步线上仍不增。$m$ 为大整数。以固定的光滑二进分割
$\sum_\rho \chi_\rho(a)^2=1$ 于 $a>0$，$\chi_\rho$ 支在 $a\sim\rho$，$0<\rho\lesssim1$，$\partial_a^j\chi_\rho=O_j(\rho^{-j})$。用
\[
 y_\rho=\chi_\rho(a)a^m z,\quad
 X_\rho=C_m \rho^{-C_m}X,\quad H_0(\rho)=X_\rho^D .
\]
$X_\rho$ 的指数取到足够控制 $a\sim\rho$ 的固定扩大层内的所有普通 $H^q$ 内范数，且确保 $H_0(\rho)^\alpha\gtrsim\rho^{-P_0}$，$P_0$ 为下面先固定的大数。确实对层内的光滑截断 $\psi_\rho$，$\psi_\rho a^{-m}$ 的有限次导数按 $\rho^{-1}$ 有多项式界。用 §7.2、(30) 得该层的 (39)，右侧为 $C X_\rho J^{-d}$，空间截断外只在 $J\gg\rho^{-P_0}$ 使用点态的快速尾。用 $\mathfrak M^{H_0(\rho)}$ 逐层取能量。

为写出含对数的求和，记 $e_\rho,f_\rho$ 分别为 $E^{a,m},F^{a,m}$ 的 $q$ 阶范数，但将每个输入的 $a^m\Delta_M$ 再乘一枚 $\psi_\rho(a)$，$\psi_\rho$ 支在固定扩大层，在所用层和其固定小余量内等于一。加入 $\rho^2,b\rho^2$ 的常数项。若各估计用不同的固定倍扩大，只须将最大一枚用在最后，重叠数一致有界。由二进 Young 和有限重叠，
\[
 \begin{aligned}
 \sum_\rho \rho^{-\nu} e_\rho^2
 &\lesssim 1+\|E^{a,m-\nu/2}\|_q^2,\\
 \sum_\rho \rho^{-\nu} f_\rho^2
 &\lesssim b^2(1+\|E^{a,m-\nu/2}\|_q^2),\qquad \nu=0,1 ,
 \end{aligned}                                                    \tag{42}
\]
第二式用了 (30)。不必声称仅在 $\rho$ 单层也能把 $F$ 完全用本层 $E$ 吸收。

给出逐层使用 (40) 的几个技术点，尤其是不能在每层重复付一次无权的外场代价。

1. 先选大数 $P_0$，使 §7.1 中作用在高腿的所有有效空间尺度以及 (18) 中移权的 $M^{-1}$ 在 $M>\rho^{-P_0}$ 时都比 $\rho$ 小一个固定正幂的 $M$。例如对 $H^{-1/6}$ 的尺度留余量可先取 $P_0>24$。在大于此阈值处，所有固定余量论证可在 $\rho$ 的内余量照用，尾部按 $C\rho^2 M^{-K_0}$ 收取。按 $1/M$ 核移动 $\chi_\rho$ 的损失为 $M^{-1}\rho^{-1}\lesssim M^{-1+1/P_0}$，对 $\sqrt H$ 的余项仍有幂余量。$H_0(\rho)$ 附近及以上才需要 (39)，在这些高环中 (41) 的有界性和极化遇到外层一律以 §7.1 的空间距估计处理。阈值以下的**完整能量**依靠原 (19)，所用真空方程范围仍是原始固定内球，低场本身无需截成 $\rho$ 尺度。
2. 对 $M\le \rho^{-P_0}$，若直接估 $y_\rho$ 或 $a^m\chi_\rho\mathcal L z$ 的低输出，可用
$C_m b\,\rho^{m-K}M^K$，$K$ 固定独立于 $m$，时间导数击中空间权时改用 $C_{m,C_*} b^2$。这是延拓区域的分布界乘固定阶光滑截断，$z$ 是 $L^2$ 有界，$\mathcal L z$ 有统一有限负阶界。选 $m$ 足够大使平方加权和有任意预定固定幂 $\rho$ 小量。两高落到这些低频不作原函数，直接用这一粗界。对其余区域 (18) 中 $H\gtrsim M^{3/2}$ 的整尾仍保留 §7.3 的论证。$M\gtrsim H^{2/3}$ 时把 $\chi_\rho a^m$ 移到一条高腿，另一条仍只需固定球截断；$H>H_0(\rho)$ 时方才在 $\rho$ 的扩大层使用 (39) 直接估两高乘积。低测试无需另外作角规定。各 $y_\rho$ 的 $w_M$ 按 (21) 计算，其 $g_z$ 换成 $g_{y_\rho}$。对 $\partial_t(\chi_\rho a^m)$ 的新项按 $C_{m,C_*} b^2/\rho$ 计，$M>\rho^{-P_0}$ 时在 (22) 降半阶后多出的 $1/\rho$ 可吸收；若用于带权高腿的 $f$ 也一样。它们全乘非 shift 的 $Y$，故最多付 $b^2$ 一次。
3. $\mathfrak M^{H_0(\rho)}$ 的椭圆系数常数独立于 $\rho,X$。因此
$\sum_\rho \langle\mathfrak M^{H_0(\rho)} y_\rho,y_\rho\rangle$
与 $\|a^m z\|_{H^r}^2$ 互相控制，另付常数。验证时将裸的 $z$ 分环，在 $H>\rho^{-P_0}$ 先把 $\chi_\rho$ 移过环乘子，代价 $C H^{-1}\rho^{-1}$；在其余部分用第 2 点。误差可吸收，余下即 $\sum\chi_\rho^2=1$。同理对 $a^{m-1/2}$ 和 $\nu=1$ 的权。若作三次能量纠正，对小于固定 $M_0$ 的各环不用纠正，对其余 $M$ 获得的总幅度至多 $\varepsilon\sum_\rho e_\rho^2$，可按 (42) 吸收。
4. 现在主负项为 $-c C_* m b^2\|a^{m-1/2}z\|_{H^r}^2$。$\chi_\rho'(a)$ 的时间导数带 $C_* b^2$，不能仅靠取 $C_*$ 大吸收，须利用 $m$。将 (28) 用于每层，把权分成两边 $a^{m-1/2}$，主项中多出的因子为 $\chi_\rho$ 和 $a\chi_\rho'$，后者的无穷界以及各层重叠数都不含 $m$。故该项总费用至多
\[
 C C_* b^2\|a^{m-1/2}z\|_{H^r}^2
       +C_{m,C_*} b^2(1+\|E^{a,m}\|_q^2).
\]
对主项的常数 $C$ 不含 $m$，因为在 (28) 的大环中可先把所有权统一到同一格内常数，低阶差只进入第二项，不使用 $\rho^m$ 和 $a^m$ 之间损失 $2^m$ 的粗比较。空间导数落在 $\chi_\rho$ 上同理，$C_* b^2$ 改成 $C b$。先选 $m$ 大再选 $C_*$ 大即可。$m$ 依赖的 $\log H_0(\rho)$ 系数如下另付。

令 $\mathfrak A$ 为上述能量之和，$\mathcal B$ 为相应三线性修正，$\mathfrak D_b=\|a^{m-1/2}z\|_{H^r}^2$。总误差中的
\[
 \sum_\rho (1+\log H_0(\rho))
             \big(b^2 e_\rho^2+b e_\rho f_\rho\big)
\]
按 $1+\log H_0(\rho)\lesssim_m 1+\log X+|\log\rho|$、$|\log\rho|\le \epsilon/\rho+C_\epsilon$ 及 (42)，至多
\[
 C_{\epsilon,m} b^2(1+\log X)(1+\|E^{a,m}\|_q^2)
             +C_m\epsilon b^2(1+\|E^{a,m-1/2}\|_q^2).
\]
在 (29) 同时用 $m,m-1/2$，初值为 $C(1+X_{\rm in}^2)$，不含 $X$。后一项就地及历史积分由边界负项吸收，$\epsilon$ 的选择允许依赖 $m,C_*$。其余由积分 Gronwall 得
\[
 X^2\le C(1+X_{\rm in}^2)
                 \exp(C\delta(1+\log X)).
\]
若 $C\delta<1$，解出 $X$ 即为 (36)。只要前述低高能量估计具备所列核实现，此论证给 (37) 型进一步弱化。与 §10 相比，这部分额外使用了 (39) 对 (19) 单对数已支付余项的局部替换以及 (40) 的过渡相位对易，属于新一层待核论证。单独 (32) 的候选不需要本节。


## 12. 真空中的二阶净频移例子

前几节留下的一个自然疑问是，能否把角算子里的单对数完全去掉。R2-D §5.6 的一阶例子只说明分角点值大，其沿线强迫在时间上快速振荡，无法检验净频移。本节给出一个不同的**真空二阶变分**。每一个有限频带的二阶变分都由一族真正光滑的局部真空解实现。不能将下面对二阶系数的计算误作非微扰能量反例；允许的扰动小参数依赖最大频率。

### 12.1 入射束与测量

在平直空间取
\[
 s=t,\qquad r=z-t,\qquad y=(x_1,x_2),\qquad
 \eta=2\,ds\,dr+dr^2+dy^2,\qquad L=\partial_s .
\]
$\Box=-\partial_s^2+2\partial_s\partial_r+\Delta_y$。取大整数 $m\ge 6$，$d=1+i\beta$，$\beta>0$，实非零二维对称无迹矩阵 $a_{AB}$。令 $w\in\mathbb R^2$，$w_+=w_1+iw_2$，
\[
 \begin{split}
 F(Y,R)&=\int e^{iY\cdot w+iR(|w|^2-1)/2}
                      w_+^m e^{-d|w|^2/2}\,dw,\\
 A_{AB}(w)&=a_{AB},\quad A_{rB}=w^A a_{AB},\quad
 A_{rr}=w^Aw^B a_{AB},\quad A_{s\mu}=0,\\
 h&=\operatorname{Re}\sum_{N=2,4,\ldots,2^n}N^{-1/2}e^{-iNs}
          \int e^{iNy\cdot w+iNr(|w|^2-1)/2}
                   w_+^m e^{-d|w|^2/2} A(w)\,dw .
 \end{split}                                                     \tag{43}
\]
$\operatorname{tr}_\eta h=0,\ \partial^\mu h_{\mu\nu}=0,\ \Box h=0$，直接由
$-A_{r\nu}+w^A A_{A\nu}=0$ 得到，故为线性真空波。$h_{s\mu}=0$，并在中心零线 $y=r=0$ 上 $h$ 和全部一阶导数为零。$s$ 的周期为 $2\pi$。

所有以下一阶波界与 $n$ 无关。对任意固定阶导数，(43) 的各积分均为高斯 Fourier 积分及多项式矩，故在 $|R|\le C$ 时对 $Y$ 快降，在 $|R|$ 大时至多
$C_k(1+|R|)^{-1}(1+|Y|/(1+|R|))^{-k}$，$k$ 可任取。其 $Y=0$ 的值以及 $\partial_R$ 导数恒为零，取一次横导仍有衰减。因此
\[
 \|h\|_{C^{1/2}}\le C,\quad
 |\partial h(t,x)|\le C |x-te_z|^{-1/2},\quad
 \sup_x \int_{\mathbb R}|\partial_t h(t,x)|^2dt\le C.
 \tag{44}
\]
第一式取每个 $N$ 之零、一阶无穷界分高低。第二式用 $\sum_N \sqrt N/(1+N|x-te_z|)$。末式对于单个 $N$ 在固定 $x$ 的时间 $L^2$ 范数至多 $C\min(N|y|,(N|y|)^{-1/2})$，证明是换成 $R=N(z-t)$ 积分，小横距用 $Y=0$ 消失和一阶导，高横距用上述衰减；各频带之和一致有界。实际上所有一阶空间导数也有这个竖线预算。特别地有 (27) 的同型空间球估计。这里 $N$ 严格表示 $s$ 谐波，物理空间 Fourier 模为 $N(1+|w|^2)/2$，有高斯快降的高尾，非严格紧环。

### 12.2 二阶零模式的强制响应

写形式度量 $g^{[2]}=\eta+\varepsilon h+\varepsilon^2 q$，以下 $q$ 表示二阶度量，与 Sobolev 指数无关。要求真空至二阶，$q$ 关于 $s$ 周期。横线表示一个周期的平均。由 $h_{s\mu}=0$，
$\Gamma^{(1)\alpha}_{ss}=0$，
$\Gamma^{(1)\alpha}_{s\gamma}=\tfrac12\partial_s h^\alpha{}_\gamma$，
$\Gamma^{(2)\alpha}_{ss}=\partial_s q_s{}^\alpha-\tfrac12\partial^\alpha q_{ss}$。
故 $\overline{\mathrm{Ric}^{(2)}_{ss}}=0$ 精确给
\[
 \Delta_y \bar q_{ss}
 =-\tfrac12\overline{|\partial_s h_{AB}|^2}
 =-\tfrac14 |a|^2\sum_N N\,|F(Ny,Nr)|^2.                        \tag{45}
\]
$\partial_s \Gamma^\alpha_{s\alpha}$ 的整项消失，二阶迹的全缩并只余两个横向指标。选二维 Newton 势，得
\[
 \bar q_{ss}(y,r)=-\frac{|a|^2}{8\pi}
        \sum_N \frac1N\int \log|y-Y/N|\,|F(Y,Nr)|^2dY .
 \tag{46}
\]
这是零模式的**特解选择**。本节不声称所有边界条件均强制同一纵梯度。

设 $\mathfrak m=\int|F(Y,0)|^2dY>0$。直接求高斯积分，
\[
 F(Y,R)=c_m e^{-iR/2} (Y_1+iY_2)^m
       (d-iR)^{-m-1}\exp[-|Y|^2/(2(d-iR))],\quad c_m\ne0 .
\]
所以 $|F(Y,R)|^2dY$ 的质量恒为 $\mathfrak m$，宽度正比于 $|d-iR|$，
\[
 \left.\partial_R\int\log|Y|\,|F(Y,R)|^2dY\right|_{R=0}
        =-\frac{\beta}{1+\beta^2}\mathfrak m .
\]
由 (46)，
\[
 \partial_r\bar q_{ss}(0,0)
     =\frac{|a|^2\mathfrak m}{8\pi}\frac{\beta}{1+\beta^2}\,n .
 \tag{47}
\]
若取无啁啾的实高斯即 $\beta=0$，这个净效应为零。改变其符号则红蓝互换。

### 12.3 全部二阶方程可同时满足

说明 (46) 并未忽略其余真空约束。令 $E$ 为 Einstein 张量，$E^{(2)}(h,h)$ 为平直背景的二次系数（含 $1/2$ Taylor 因子）。由收缩 Bianchi 和 $E^{(1)}(h)=0$，
$\partial^\mu F_{\mu\nu}^{\rm src}=0$，其中 $F_{\mu\nu}^{\rm src}=2E^{(2)}_{\mu\nu}(h,h)$。取迹逆转 $b=q-\tfrac12\eta\operatorname{tr}_\eta q$，解
\[
 \Box b_{\mu\nu}=F_{\mu\nu}^{\rm src},\qquad
 \partial^\mu b_{\mu\nu}=0 .                                    \tag{48}
\]
因 $E^{(1)}(q)=-\tfrac12\Box b$ 在此规中成立，即得真空至二阶。

对零模式逐分量用 $(2\pi)^{-1}\log|y|$ 卷积。各 $r$ 紧段横向源为 Schwartz，故可交换 $\partial_r,\partial_A$，散度由源的散度恒为零。$q_{ss}=b_{ss}$，零模正是 (46)。其余 $s$ 谐波有限，每一模 $e^{i k s}$、$k\ne0$ 上方程为
$(k^2+2ik\partial_r+\Delta_y)b=F^{\rm src}$，
可直接在横 Fourier 变量解常系数一阶方程，给任意 $r$ 紧段上的光滑 Schwartz 解。需在 $r=0$ 满足
\[
 (\partial_r-ik)b_{s\nu}+ik b_{r\nu}+\partial_A b_{A\nu}=0 .
\]
先给该处 $b_{ss},b_{sA},b_{AB}$ 全零，由演化式得到 $b_{ss},b_{sA}$ 的法导，散度的 $\nu=s,A$ 三式给 $b_{rs},b_{rA}$ 的值。此后由演化式得 $b_{sr}$ 法导，$\nu=r$ 的式子给 $b_{rr}$ 的值。对称性相容。散度满足齐次同类演化，故处处为零。共轭成对选择便得到实解。

### 12.4 真正光滑真空族及观测值

对每个固定 $n$，在包含 $0\le s\le2\pi$ 中心零线和固定邻域的紧时空盒上，存在光滑真空族 $g_\varepsilon$，在紧盒上
$g_\varepsilon=\eta+\varepsilon h+\varepsilon^2 q+O_n(\varepsilon^3)$
于任意事先指定的有限阶 $C^k$。可按下列局部 Cauchy 论证。取 $t=0$ 足够大的欧氏球，其平直解域含此盒并有余量。将 $g^{[2]}$ 的诱导数据代入约束，残差为 $O_n(\varepsilon^3)$。作普通对称张量修正 $f\delta_{ij}$ 和
$(\mathcal L W)_{ij}=\partial_i W_j+\partial_j W_i-\tfrac23\delta_{ij}\operatorname{div}W$，
$f,W$ 零边值。平直约束线性化对这些未知量是可逆 Dirichlet 块
$-2\Delta f,\ \Delta W+\tfrac13\nabla\operatorname{div}W$。
隐函数定理在固定高阶 Hölder 空间给 $O_n(\varepsilon^3)$ 修正，内域光滑。取初始 lapse、shift 与形式度量相同，余下时间分量由广义波坐标条件给出，源函数取形式度量 $g^{[2]}$ 的收缩联络作为给定光滑坐标函数。初值与约化方程的二阶系数由此全部匹配。在足够大球内部固定光滑截断延拓约化初值及规范源，平直稳定性在固定短或有限时间给所需光滑小解；约束传播只在原有余量的依赖域使用。固定高 Sobolev 阶能量差估计也直接给 $O_n(\varepsilon^3)$，无需一致于 $n$ 的解析参数理论。这一步只证明局部真空，未作全 AF 约束粘合。

令 $\gamma_\varepsilon$ 过原点，初方向为 $L+O_n(\varepsilon^2)$ 的真零向量，横向分量为零，未来仿射切向量为 $k$，令 $\omega=ds/d\lambda$。其 $s$ 参数化的速度 $V$ 在一个周期内为 $L+O_n(\varepsilon^2)$。由 $\Gamma^{(1)}_{ss}=0$，
\[
 \frac{d}{ds}\log\omega
   =-\Gamma^s(V,V)
   =\varepsilon^2\!\left(-\partial_s q_s{}^s+
        \tfrac12(\partial_r-\partial_s)q_{ss}\right)(s,0,0)
       +O_n(\varepsilon^3).
\]
实际取坐标静止观测者 $T_\varepsilon$，即用 $g_\varepsilon$ 单位化 $\partial_t=\partial_s-\partial_r$，测量频率 $\Omega=-g_\varepsilon(k,T_\varepsilon)$。$\Omega/\omega$ 在两端至二阶相同，因为 $h$ 及一阶导在轴上为零、$q$ 周期，且 $\eta(\partial_t,V-L)=0$ 对任意 $ds(V)=1$ 成立。故
\[
 \log\frac{\Omega(2\pi)}{\Omega(0)}
 =\varepsilon^2\frac{|a|^2\mathfrak m}{8}
                  \frac{\beta}{1+\beta^2} n+O_n(\varepsilon^3).   \tag{49}
\]
该量是端点两个指定类时观测者的几何比值。也可用 $t$ 切片的单位法向，轴上两端的修正因子仍到二阶相同。该观测者场一般不是沿同步测地线从初始层运输的单位法向。

**含义。** 在 (44) 一致且中心线的第一次响应完全为零时，二阶净频移系数仍可正比于有效壳数。其原因是由真空约束强制出现的零模横向势和横向波束的纵向宽度变化。这里只选了零模的一种边界条件；未证明一般同步时间中的频移有同样下界，也未证明 $O_n(\varepsilon^3)$ 可在 $n\to\infty$ 下忽略。故 (49) 是检验企图去掉所有对数的二阶候选反例，不是否定 (31)、(32) 或原强宇宙监督的反例。


## 13. 把二阶频移改成真正同步观测

§12 末尾的观测者问题可用一个额外平均解决。以下改进也使 $\Theta$ 的初值在二阶为零。仍然是固定有限 $n$ 的真空变分，**不**是对任意振幅的一致扰动级数。

### 13.1 先除一阶的非同步分量

对 (43)、(48) 的 $h,q$ 同时取相位平移 $s\mapsto s+\lambda$，$0\le\lambda\le2\pi$，$r,y$ 不动。相应的实际时空平移为 $(t,z)\mapsto(t+\lambda,z+\lambda)$。每个相位都可作 §12.4 的局部真空实现。(49) 的系数与 $\lambda$ 无关。以 $(t,z,y)$ 分量求向量场 $\Xi$，
\[
 2\partial_t\Xi_t=-h_{tt},\qquad
 \partial_t\Xi_i=-h_{ti}-\partial_i\Xi_t ,
 \quad i=z,1,2 .
\]
在每个 Fourier 波上直接取时间逆导，因时间频率为 $-N(1+|w|^2)/2$ 及其共轭，不取积分常数。拉回度量用坐标映射 $\mathrm{id}+\varepsilon\Xi$，得新一阶 $\widetilde h=h+\mathcal L_\Xi\eta$，$\widetilde h_{t\mu}=0$。由真空的 $tt$、$ti$ 两个线性方程和无零时间频率，$\operatorname{tr}\widetilde h=\operatorname{div}\widetilde h=0$。新振幅只多 $w$ 的多项式与 $(1+|w|^2)^{-1}$ 的乘积；$\Xi$ 比 $h$ 多一枚 $N^{-1}$。可在 (43) 一开始取 $m=12$，则 $\Xi,\partial\Xi,\partial^2\Xi$ 以及 $\widetilde h,\partial\widetilde h$ 在 $y=0$ 的**整个轴面**均为零。原因是新增的角多项式次数仍小于 $m$，径向分母不改变圆均值的消失。

(44) 对 $\widetilde h$ 及其各一阶导数仍成立。对有径向分母的积分，$|R|\ge1$ 用配方后的二维 Fresnel 积分和振幅 Fourier 变换的 $L^1$ 界给 $C/|R|$；$|Y|\gg1+|R|$ 时在 $|w|\ge |Y|/(2|R|)$ 的快降尾用同一估计，余下部分非稳相分部。$|R|\le1$ 用 Schwartz 界。这些界对有限次 $Y,R$ 导数同样成立。故仍可以用 (44) 的直接求和。

取当前 $t=0$ 作为第一选择的初始超曲面，生成同步法线。到一阶时间和坐标已是同步的，所以同步度量的一次项正是 $\widetilde h$。在轴面，拉回映射与一阶微分恒为恒等，故二阶度量和其一阶导数在轴面仍为 $q,\partial q$。特别沿所有平直轴面竖线，无一阶的法线速度改变量或加速度。

### 13.2 同步速度的纵分量

暂不改变当前初始面。轴面上，法向单位速度在 $\partial_z$ 方向的二阶系数记为 $v(t,z)$。初始正交性及测地线式给
\[
 v(0,z)=-q_{tz}(0,z),\qquad
 \partial_t v=-\partial_t q_{tz}+\tfrac12\partial_z q_{tt}.
\]
由此
\[
 v(t,z)=-q_{tz}(t,z)+\tfrac12\int_0^t\partial_z q_{tt}(u,z)\,du .
 \tag{50}
\]
此处的分量与导数均按 $(t,z,y)$，固定 $z$ 的竖线对应 $r=z-u$。$v$ 作为欧拉速度也有同式，因为一阶法向速度为零。同步观测与 §12.4 的静止观测的对数频率差至二阶为 $-v$。横向速度不影响此二阶值。固定终端同步时刻而非坐标时刻，交点改变 $O_n(\varepsilon^2)$，也不改变本阶频移。$q_{tz}$ 在 $(0,0)$ 与 $(2\pi,2\pi)$ 一样，故两端差仅余 (50) 的积分。对 $\lambda$ 平均，得
\[
 \frac1{2\pi}\int_0^{2\pi} [v(2\pi,2\pi)-v(0,0)]\,d\lambda
    = \tfrac12(\bar q_{tt}(0,2\pi)-\bar q_{tt}(0,0)) .
 \tag{51}
\]
右边的自变量依次是 $y,r$。它与 $n$ 无关地有界。下面还需其空间导数的弱估计。

### 13.3 相位均值的精确空间尺度

取固定有界空间域。对每个 $N$，零模式源的各分量为
$N\,S(Ny,Nr)$，因为 (43) 中的不同 $N$ 不会在平均后交叉，二次项都是两枚微分乘两振幅。写 $L_R=(1+|d-iR|^2)^{1/2}$，则
\[
 |S(Y,R)|\le C_j L_R^{-2}(1+|Y|/L_R)^{-j},\qquad
 |\partial_R S(Y,R)|\le C_j L_R^{-3}(1+|Y|/L_R)^{-j}.             \tag{52}
\]
第二式要求先把同波与其共轭相乘。确实 (43) 中所有导数和多项式矩的积分都是同一
$e^{-iR/2}e^{-|Y|^2/(2(d-iR))}(d-iR)^{-1}$
乘 $Y/(d-iR)$ 和 $(d-iR)^{-1}$ 的多项式。两因子相乘后指数的虚部严格抵消，$R$ 导数多出 $O(L_R^{-1})$ 乘归一多项式，实高斯余量可付。由二维对数势，固定紧域上有
\[
 |\bar q^{(N)}|\lesssim \frac{1+\log N}{N},\qquad
 |\partial\bar q^{(N)}|\lesssim\frac{1+\log N}{1+N|r|}.
 \tag{53}
\]
横导数的核为 $1/|y-Y/N|$ 可积，纵导数用 (52)，$\partial_t$ 的零模就是 $-\partial_r$。由 (53) 第一式求和立即得到 (51) 的界。

### 13.4 同步束的初始膨胀

为去掉二阶初始迹，记当前初始面的 $\Theta$ 二次系数为 $D_\lambda(x)$。一次项已为零。它对 $q$ 的依赖只含一阶导数，其余项为 $\widetilde h\,\partial\widetilde h$ 型或坐标拉回的二次项的一阶微分。后者由
$\partial(\Xi\partial h+h\partial\Xi+(\partial\Xi)^2)$
的分量线性组合给出。相位平均仍只有相同 $N$ 的共轭乘积，利用 §13.1 的 $1/(1+|R|)$ 界，每一 $N$ 的二次贡献至多 $C(1+N|z|)^{-2}$；无须对有分母的振幅使用 (52)。因此在固定初始大球上
\[
 |\bar D(x)|\lesssim
        \sum_N\frac{1+\log N}{1+N|z|}.
\]
取固定空间截断 $\chi$，在所需球为一，求欧氏 $\Delta f_\lambda=-\chi D_\lambda$ 的 Newton 势解。将初始超曲面改为 $t=\varepsilon^2 f_\lambda(x)$。平直处按本文 $K$ 的号，图函数使 $\Theta$ 多出 $\varepsilon^2\Delta f_\lambda$，故初始 $\Theta=O_n(\varepsilon^3)$。同步速度初值在轴面多出 $\partial_z f_\lambda$，到二阶沿竖线保持为相同常数。其相位平均在 $(z,y)=(0,0),(2\pi,0)$ 都有统一上界。确实对任一轴心 $z_0$，
\[
 \int_{|x|\le C}
  \frac{1}{|x-(0,z_0)|^2}\,
            \frac{1+\log N}{1+N|z|}\,dx
      \lesssim_C \frac{(1+\log N)^3}{N}.
\]
先横向积分得 $C(1+|\log|z-z_0||)$ 型界，纵积分在 $\{|z-z_0|\le1/N\}$ 内外分开即可。该和对二进 $N$ 一致有界。图的二阶初始时刻改变不影响 (49) 或 (50) 的二阶系数。

由 (49)–(53) 及这个修正，存在相位 $\lambda_n$，使同步测量的净频移满足
\[
 \left.\tfrac12\partial_\varepsilon^2
       \log\frac{\Omega_{\rm syn}(2\pi)}{\Omega_{\rm syn}(0)}
 \right|_{\varepsilon=0}\ge c n-C,\qquad c>0 .
 \tag{54}
\]
一次系数为零。所有轴面计算可先取一个比测试段两端略长的紧盒，以免初始、终端时刻变化造成边缘问题。每个固定 $n$ 取足够小的正 $\varepsilon_n\to0$，同步束在固定内盒无焦，且
\[
 \begin{split}
 \sup_{\rm labels}\int |K|^2 d\tau&\le C\varepsilon_n^2,\qquad
 \|\Theta\|_\infty\le C\varepsilon_n^2,\\
 \sup_{\tau,x,r\le1}r^{-2}\int_{B_r(x)}
       (|\partial h_{\rm syn}|^2+|K|^2)&\le C\varepsilon_n^2,\qquad
 \log\frac{\Omega_{\rm syn}(2\pi)}{\Omega_{\rm syn}(0)}
                                   \ge c'\varepsilon_n^2 n .
 \end{split}                                                     \tag{55}
\]
第一行由同步一阶场的 (44)、初始迹和精确 Raychaudhuri，第二行左侧用同一球界，余项用每个固定 $n$ 的光滑族取 $\varepsilon_n$ 足够小。这里 $h_{\rm syn}$ 是同步标签度量，$B_r$ 取标签欧氏球或一致可比的内球。$c'$ 可取 $c/2$ 的任一稍小正数。

这是一个真实光滑真空的局部序列。它排除仅用 (55) 左侧几个平方量之和线性控制同步净频移的普遍估计，即使一阶响应为零、初始迹为三阶、中心轴上一阶场和其全部一阶导都为零。它**不**排除加入低阶边界模、平方量的平方根或正常形端项的估计。特别没有为 $\varepsilon_n$ 给出最大频率的多项式下界，因而它不证明关于任意高 Sobolev 上界的单对数是最优的，也不提供一个奇异真空出口。


### 13.5 有限阶多项式控制和对数下界

还可以给刚才的扰动参数一个所需的多项式下界。令 $L=2^n$。以下只在固定几个相互留有余量的时空盒中计算，$L^{O(1)}$ 的幂依赖预先指定的**有限**正则阶，绝不使用关于所有阶的一致常数。

* 每个固定阶 $h,\Xi$ 的时空导数，在固定 $r$ 范围内有 $L^{O(1)}$ 的横向 Schwartz 半范数，直接由横 Fourier 的平移、缩放、多项式和高斯得出。$F^{\rm src}$ 及其非零 $s$ 模同样，模数至多 $4L+1$，$|k|\ge1$ 时 (48) 的初始序列只用有限次横微分、乘 $k$ 和除 $k$。$r$ 演化在横 Fourier 变量中乘模为一的指数，有限次频率导数至多增加固定多项式。故全部 $q$ 的固定阶内域界为 $L^{O(1)}$。对零模，卷积微分可落到源上，对数核局部可积，远端用 Schwartz 半范数。切换到 $f_\lambda$ 的固定域 Newton 势同理。估计均对 $\lambda$ 一致。
* 在一个固定高阶（例如先令余项控制同步度量 $C^3$，初值、源和近似解多留十余阶）取 $\varepsilon L^{C_0}\ll1$。此时一切约束、规范源、约化方程和图变换用到的高阶输入在统一的小邻域。隐函数定理中的逆算子常数可取统一值，因固定域 Dirichlet 线性化在算子范数内接近平背景。残差由 Taylor 的三阶余式给 $C|\varepsilon|^3 L^{C_1}$，固定初值与源截断范数也只损常数。约化方程在**内依赖域**与形式度量比较，误差能量的 Gronwall 系数在固定时间一致有界（两套输入在已指定高阶都小），初值差和源差为 $O(|\varepsilon|^3 L^{C_2})$。可在固定速度略大于平直光速的缩球上取能量；不要求截断外的形式度量仍解方程。测地线和同步坐标的 ODE、逆映射在内区同样，有限次微分的误差仍为多项式。具体可将二阶展开代入相应方程，余式三阶，每一系数的有限次范数均已有多项式界；真解与候选的差满足统一 Lipschitz 系数的受迫系统。以上也给只留一次项时 $C|\varepsilon|^2 L^{C_3}$ 的余式。
* 先固定上述基础低阶，再选一个足够大的**固定整数** $P$，使 $\varepsilon_n=L^{-P}$ 时所有低阶二次余项为 $o(\varepsilon_n L^{-1/2})$，三次余项为 $o(\varepsilon_n^2)$。这保证 (55)，并且不对下文才选择的高阶逐次重选 $P$。
* 对每个更高的固定 $j$，真实度量在内区 $C^j$ 范数仍至多 $C_j L^{C_j}$。约束提升时最高阶只与低阶小量相乘，在固定稍小球上按椭圆内估计或对 Dirichlet 系统逐阶提升，其余为较低阶多项式。约化波方程的高阶能量用 tame 乘积与交换子估计，最高阶能量系数只依赖已统一的低阶范数，给定坐标源的更高范数为多项式；若逐阶微分，则新出现的最高阶只线性出现，其他均为已控制的较低阶。取固定余量作数据延拓后可在整个约化板上估计，再限回内域。测地线流的高阶导数按相同的线性方程加低阶多项式逐阶提升。为保证同步高阶内球上的域一致，基础阶已取 $C^3$ 接近平直，故流映射在固定短盒上有统一 Jacobian 余量。由此没有 $e^{L^C}$ 的损失。

现在取同步坐标的 $s=t,\ r=z-t$ 记法（此处 $t$ 即同步固有时），令 $\mathcal N_j=2+\|h_{\rm syn}-I\|_{C^j}$，时空导数在测试段的一个固定内管上计算。当 $j>P+1$，
\[
 c_j L^{j-P-1/2}\le\mathcal N_j\le C_j L^{C_j}.                  \tag{56}
\]
只需证下界。$\widetilde h$ 的空间振幅在 $r=0$ 对某个 $Y_0$ 和某个分量非零。否则由二维 Fourier 反演新的平面波极化处处为零，不可能，因为原来 $R^{(1)}_{sAsB}=-\partial_s^2 h_{AB}/2$ 非零且规不变。沿固定 $y=Y_0/L,\ r=0$ 取该分量，以非负非零光滑窗 $\chi_0(s)$ 内支在 $(0,2\pi)$，配对 $e^{i Ls}\chi_0(s)$。一次项的 $N=L$ 主频贡献模为 $c\varepsilon_n/\sqrt L$，$\lambda_n$ 只改变相位。其余 $s$ 频率差至少 $L/2$，窗函数的任意幂快降足以支付。真实低阶余式是 $o(\varepsilon_n/\sqrt L)$。对真实度量直接分部 $j$ 次则上界为 $C_j L^{-j}\mathcal N_j$，得 (56)。

因此 §13.4 末尾所说的参数下界问题，在**局部光滑序列**层面已可补上。联合 (55)、(56)，同步二阶净频移的确能达到 $c'\varepsilon_n^2\log\mathcal N_j$，同时平方预算是 $O(\varepsilon_n^2)$。这里的高范数阶 $j$ 依赖固定的 $P$，不一定是某个事先规定的最低阶。该结论仍不排除附加一个 $O(\varepsilon_n)$ 或统一常数的频移估计；实际总频移趋于零。它尤其不与 R3-D (7.2) 矛盾。


### 13.6 从局部族补到原初值空间

§12.4 的局部约束修正还可换成**全空间修正**，使 (54)–(56) 的序列来自光滑完备单端 AF 真空约束数据。关键是只需精确保留内球数据到二阶，第三阶修正允许非局部。

取足够大初始欧氏球，记录 $g^{[2]}$ 在 $t=0$ 诱导的初值展开
$(\delta+\varepsilon H_1+\varepsilon^2 H_2,\ \varepsilon k_1+\varepsilon^2 k_2)$。
可在 §13.1–§13.4 的坐标调整之前做这一步，之后的同步束只在内域取。令 $\mathcal C$ 为 Hamilton 和动量约束。平直数据上线性化为
\[
 D\mathcal C(U,V)=
 (\partial_i\partial_j \check U_{ij},\ \partial_i\check V_{ij}),
 \qquad \check U=U-\delta\,\operatorname{tr}U,\qquad
 U=\check U-\tfrac12\delta\operatorname{tr}\check U.
\]
对 $\check V$ 同样。若动量式用相反号，同时反转对应源。

这里有一个简单的外域右逆。取 $f,F$ 在内球为零，支集可以不紧，只须在无穷远有全阶 $O(r^{-4})$ 衰减（每一阶导多一幂），此处 $r=|x|$。取正交球面标架，$n=\partial_r$，切向分量以单位球度量记，令
\[
 \check U=u\, n^\flat n^\flat,\qquad
 u(r,\omega)=r^{-2}\int_{0}^r (r-s)s^2 f(s,\omega)\,ds .
\]
因 $\partial_i\partial_j\check U_{ij}=r^{-2}(r^2u)''$，解出标量源。对动量源令
$\check V(n,n)=a,\ \check V(n,\cdot)_\perp=v,\ \check V_{\perp\perp}=0$，解
\[
 (r^3v)'=r^3F_\perp,\qquad
 (r^2 a)'=r^2 F_r-r\operatorname{div}_{S^2}v
\]
并从内球取零积分常数。直接在锥度量 $dr^2+r^2g_{S^2}$ 取散度即证。于是
$u=O(r^{-1})$，$v=O(r^{-3}(1+\log r))$，$a=O(r^{-2})$。所有角导数保留同界，径向导数逐次多一幂分母（$v$ 的对数保留），光滑穿过内球边缘。

先将 $H_1,k_1$ 以固定截断延拓，内球的线性约束为零，外部残差紧支，用上述右逆负向修正。再把 $H_2,k_2$ 截断，以第一步的全场计算二阶约束残差。它仍在内球为零，在远处至多为
$O(H_1\partial^2H_1+|\partial H_1|^2+|k_1|^2)$
及 $O(H_1\partial k_1+\partial H_1\,k_1)$ 的各项绝对值之和，故全阶 $O(r^{-4})$。再取上述右逆修正。至此全局初始约束在二阶成立，且内球的原始一、二阶数据完全保留。每一固定阶带权半范数只有 $L^{O(1)}$ 增长，外域公式所耗的额外角导数固定有限。

最后对两个参数 $f_*,W_*$ 加上 $f_*\delta,\mathcal L W_*$ 并用全局隐函数定理解精确约束。取项目固定 $\sigma_{\rm AF}\in(1/2,1)$，任选 $\sigma_{\rm AF}<\gamma<1$。以 $C^{j,\alpha}_{-\gamma}$ 表示各半径 $R\ge1$ 环上将自变量改成 $x/R$ 后，普通 $C^{j,\alpha}$ 范数乘 $R^\gamma$ 有界，另计单位内球。平直线性化
$(-2\Delta,\Delta+\tfrac13\nabla\operatorname{div})$
从 $C^{j+2,\alpha}_{-\gamma}$ 到 $C^{j,\alpha}_{-2-\gamma}$ 可逆。两者基本解均为 $|x|^{-1}$ 次齐次、球面光滑的核，后者可用横纵投影或 $\Delta^{-1}I-\tfrac14\nabla\operatorname{div}\Delta^{-2}$。对源作卷积的值界按半径小于、相当、大于 $|x|$ 三段求和，分别用 $0<\gamma<1$，得到 $O(\langle x\rangle^{-\gamma})$；重缩内 Schauder 估计给所需阶。核的唯一性由齐次常系数方程的 Fourier 支集在零点和衰减。约束映射在平直数据邻域光滑，因此得到 $O(|\varepsilon|^3 L^{C})$ 全局修正。更高阶由内椭圆提升及环上统一缩放估计。取 $P$ 时将这一固定基础阶数也包括在 §13.5 的有限清单里。

所得度量一致接近平直而完备，$h-\delta,K$ 的全阶衰减分别为 $O(r^{-\gamma}),O(r^{-1-\gamma})$，所以属于本题所取小 $o$ 型 $X$。在内球初值只改动三阶，局部真空实现和所有二阶响应计算不变。初始球可预先取得足够大以容纳同步束和两端稍长的依赖域。由局部 Cauchy 唯一性，上述真空盒可在相应的最大 Cauchy 发展中使用。此改进没有把序列变成非贫乏集合，更未给出弱延拓。


### 13.7 能否用端点量抵消

有一类端点校正也可排除。取一个固定小半径，在每个同步观测事件上读以该事件为中心的同步空间球的 $h,K$，另可读同步单位空间光向 $e$。设 $\mathcal A(h,K,e)$ 是相同规则给出的 $C^2$ 函数（在某个固定有限高阶光滑空间中），$\mathcal A(\delta,0,e)$ 与方向无关，并且在平直处的微分对
\[
 (\partial_i Z_j+\partial_j Z_i,\ \partial_i\partial_j f,\ 0)
\]
为零，$Z,f$ 是该球邻域中的任意光滑函数，**不**要求在球边消失。则上述序列在每个固定 $n$ 的二阶响应中，两端的 $\mathcal A$ 之差均为零。

确实，§13.1 的 $\mathrm{id}+\varepsilon\Xi$ 变换在 $s$ 的平移周期下保持，所得时空度量到二阶在两个平移后的盒中相同。$t$ 已同步到一阶，所以取 §13.4 的初始图再沿其法线改为同步坐标，只额外作一次 $\mathrm{id}+\varepsilon^2 Z^{(2)}+O_n(\varepsilon^3)$ 的时空变换。平直背景上，时空 Lie 导数在诱导空间度量上的改变量是空间对称梯度；法向二基形改变量是时间分量的空间 Hessian，由图公式或 $\tfrac12(\partial_t h_{ij}-\partial_i g_{tj}-\partial_j g_{ti})$ 直接得出。实际波束中心与平直中心偏离二阶，平移背景对数据无影响，方向变化也是二阶。故两端在该函数的 Taylor 展开中只有上述线性规变化，结论成立。

特别地，在平直数据的任一 $X$ 邻域中，不能对这类**固定规则**断言
\[
 |\Delta\log\Omega_{\rm syn}-\Delta\mathcal A|
  \le C\left(\sup_{\rm labels}\int |K|^2
     +\|\Theta\|_\infty
     +\sup_{\tau,x,r\le1} r^{-2}\int_{B_r(x)}(|K|^2+|\partial h_{\rm syn}|^2)\right)
\]
在所有统一小真空盒中成立。取 $n$ 大后令该 $n$ 的 $\varepsilon\to0$ 比较二阶即矛盾。每一固定 $n$ 的初值在 $\varepsilon\to0$ 时在 $X$ 中趋于平直，这由 §13.6 的加权高阶提升得。也可取对角列使 $n\to\infty$ 的数据在 $X$ 中趋于平直；若如此选振幅则不再同时声称 (56) 对某一固定高阶成立。本结论不覆盖先依赖于高频阈值再改变规则的端项，也不覆盖在空间边缘对规敏感的校正。这个限制尤其适用于全环 TT Fourier 投影以截断换成局部投影时，不能擅自认定其对窗口内任意规都无响应。


### 13.8 还可取整个初始片为极大

有一个加强版，不是 (55) 所必需。先对形式度量实施 §13.1 的一阶规变换，再把 §13.4 的图写成时间平移 $t=\tau+\varepsilon^2 f_\lambda(x)$，取 $\tau=0$ 所诱导的数据。内球中已有
$\operatorname{tr}k_1=0,\ \operatorname{tr}k_2=H_1:k_1$。
欲在全空间维持这些式子，§13.6 的动量右逆要改为**无迹**对称张量的外域右逆。

给定同样的源 $F$，在极坐标正交标架置
\[
 V_{rr}=a,\quad V_{r\perp}=v,\quad
 V_{\perp\perp}=-\tfrac12 a\,g_{S^2}+
  (\nabla^2_{S^2})^\circ (\Delta_{S^2}+2)^{-1} P_{\ge2}a .
\]
$P_{\ge2}$ 去球谐次数零、一。由
$\operatorname{div}(\nabla^2)^\circ f=\tfrac12 d(\Delta+2)f$
和锥散度公式，写 $\tau'=\log r$，剩下的方程为
\[
 (\partial_{\tau'}+3)a+\operatorname{div}_{S^2}v=rF_r,\qquad
 (\partial_{\tau'}+3)v-\tfrac12 dP_1 a=r F_\perp .
\]
从内球取零解。一次球谐的梯度部分写 $v_1=d b_1$，得
$a_1'+3a_1-2b_1=r(F_r)_1$，
$b_1'+3b_1-\tfrac12a_1=(r F_\perp)_1^{\rm pot}$，
后者右边表示对应球谐梯度的标量势。齐次演化的两个指数为 $-2,-4$，故该部分至多 $O(r^{-2})$。其余 $v$ 先直接解得 $O(r^{-3}(1+\log r))$，其余 $a$ 再解得 $O(r^{-3}(1+\log r)^2)$。角导数同理，椭圆球面逆算子对光滑数据连续，径向导数由方程直接控制。所得 $V$ 无迹、散度为 $F$、内球为零且全阶衰减足够。

现在第一步先把 $k_1$ 的延拓取平直无迹，第二步把初延拓的 $k_2$ 加
$\tfrac13\delta(H_1:k_1-\operatorname{tr} k_2)$。这两个操作都不改变内球。动量校正改用上段右逆，Hamilton 校正不变。最终非线性未知量取
\[
 h=\widehat h+ f_*\delta,\qquad
 K=(\widehat k+\mathcal L W_*)^\circ_h ,
\]
帽记已满足二阶约束和迹条件的数据。平直处的隐函数定理线性化不变，三阶余量同前。结果是真正极大、光滑完备且单端 AF 的真空数据。局部实现时相应地将 §12.4 的广义波坐标源和初始 lapse、shift 换成图变换后的形式度量数据，内球的一、二阶发展仍然相同。故 (55)、(56) 在这一版本成立，且高斯初始 $\Theta$ 真正为零。球面逆算子和额外径向积分对各固定阶多项式界无影响。该版本仅加强例子，不限定原题的初值范围。


### 13.9 补充：全端 ADM 能量也在平方预算内

以下接 §13.8。为使全空间第一变分的能量不因外域修正而变大，第一步换用一个紧支 TT 延拓，第二步和非线性步骤不变。记
\[
 P_{ia}=\delta_{ia}\Delta-\partial_i\partial_a,\qquad
 (\mathcal Q U)_{ij}=(P_{ia}P_{jb}-\tfrac12P_{ij}P_{ab})U_{ab}.
\]
$\partial_iP_{ia}=0$、$P^2=\Delta P$、$\operatorname{tr}P=2\Delta$，故 $\mathcal Q$ 作用在对称张量上总给 TT，作用在 TT 上为 $\Delta^2$。在 §13.8 的初始图上 $H_1=\widetilde h(0,\cdot)$、$k_1=\partial_t\widetilde h(0,\cdot)/2$，均为 TT。这两枚完整线性波在物理空间频率上离零点至少一；因此可对每一项直接作 $\Delta^{-2}$，再将初值延拓改成
\[
   H_1^{\rm ext}=\mathcal Q(\chi\Delta^{-2}H_1),\qquad
   k_1^{\rm ext}=\mathcal Q(\chi\Delta^{-2}k_1),
\]
$\chi$ 在固定大球为一。内球值精确保留。外部交换项至多在 $H_1$ 的 $\Delta^{-2}$ 势上作四次空间微分，在 $k_1$ 的该势上作三次。前者每环无穷界 $C N^{-1/2}$，后者同样，因频率因子 $|\xi|^{-4}=16 N^{-4}(1+|w|^2)^{-4}$。主项在固定球用 (44) 的平方积分。因此
\[
 \int_{\mathbb R^3}
      (|\partial H_1^{\rm ext}|^2+|k_1^{\rm ext}|^2)\,dx\le C
\]
与 $n,\lambda$ 无关。一阶延拓已满足全局约束并为紧支，二阶外域校正所用输入的每个固定高阶范数仍至多为 $L=2^n$ 的固定次幂。

该积分也有正的下界。取物理空间 Fourier 截断支在 $1<|\xi|<2$ 且 $\xi_z<0$ 的小球，遇到 $N=2$ 的正指数项之抛物面内点并避开共轭支。此时 $|w|\in(0,1)$，因一阶曲率非零，可选某个 TT 空间分量的 $\partial_z H_1$ 与一个 Schwartz 测试配对非零，模与 $\lambda$ 无关；别的谐波在此域为零。由 $|\partial H_1|\lesssim |x|^{-1/2}$，把该配对限制到固定大球，误差可小于主值一半，故由 Cauchy 得下界。先将内球取到足够大，再固定上面的 $\chi$。

对精确初始数据 $(h,K)$，设 $u=h-\delta$，则 ADM 能量的表面积分等于平直标量约束线性项的体积分除 $16\pi$。由真空极大约束，在线性项以外的 $(u\partial^2u,\partial u\,\partial u)$ 型项积分分部，边界余项由 $\gamma>1/2$ 消失。于是另一种写法是
\[
 16\pi E_{\rm ADM}
    =\int\big(|K|_h^2-(R(h)-D R_\delta[u])\big)\,dx .
\]
高阶余项中的 $u\,\partial^2u$ 每次应按分部后的绝对可积式使用。对紧支 TT 的 $H=H_1^{\rm ext}$，
$\int R^{(2)}(H,H)dx=-\tfrac14\int|\partial H|^2dx$。
这里 $R^{(2)}$ 表示二次系数。由 $\int R\,dV$ 一阶变分为 $-\int\langle\mathrm{Ein},H\rangle dV$，平直 TT 上 $\mathrm{Ein}'=-\Delta H/2$，且 $R'(H)=0$，立即得到。故
\[
 16\pi E_{\rm ADM}=
   \varepsilon_n^2 \int\left(|k_1^{\rm ext}|^2+
                          \tfrac14|\partial H_1^{\rm ext}|^2\right)dx
      + O(\varepsilon_n^3 L^{C_4}) .
\]
余项由 §13.6 的固定基础阶加权估计和 $\int_1^\infty r^{-2\gamma}dr<\infty$ 给出。将 $C_4$ 一并列入最先选择 $P$ 的有限清单即可。因此
\[
 E_{\rm ADM}\asymp\varepsilon_n^2,\qquad
 \Delta\log\Omega_{\rm syn}\ge c E_{\rm ADM}\log\mathcal N_j
\]
在一族极大、光滑、完备、单端 AF 真空数据上成立。这里取的是指定渐近平坦坐标系的能量，未断言其等于洛伦兹静质量。测试段固有时长度固定，尺度没有随 ADM 能量改换。对 §13.7 所述无对数估计，即使在右端再加 $C E_{\rm ADM}$ 仍为假。


## 14. 本轮层次与下一步

* 解决 R4-D §9.7 的目标采用一阶度量 TT 半波。§3 的 (9) 是统一全频公式，(11) 对任意梯度型 shift 精确抵消主项；§4 在有限频率比和极限上分别检验角消失与反 Hermitian 性；§5 的 (18) 将整波分成同支势、可原函数化的反支与规、带 TT 的两高回落项。§6 用算子二次型极化得到实际低测试 (21)。§§7–8 补加权局部化。它们使原来的方程缺口变成 (19) 及其核局部性和 R4-D §8 三线性命题的可靠性问题。§9 给前稿一处具体错误的修改。**尚无独立逐项核实的 (19)**；最先应继续复核 R4-D §4.4 的共同 Taylor 项、§6 的矩阵嵌套及 §8.3 的带误差低腿正交，随后是这里 §7 的高腿格距局部性。该稿不是全 Bianchi 任意曲率源的定理，已用全部真空约束。
* 在上述算子结论及 R2-L 单侧几何成立时，§10 允许 $\int\sup(-\Theta)_+$ 有限，§11 给固定阶数过渡法的更弱候选。前者不依赖后者。尚未从原题的一般连续弱端取得整片同步标签。密集焦点可破坏定量开球，必须处理局部发展和真正 MGHD 边缘的区别。
* §§12–13 独立于这些算子命题。二阶平均解的零模有明确正的每壳纵梯度；相位平均和图校正确保真正同步观测仍有该下界。§§13.5–13.9 补充多项式振幅、全空间 AF 实现、初始极大版本及 ADM 能量界。最有意义的反例是 (55) 及 §13.7 的限界。例子没有形成单个弱端，也没有非贫乏量词，故不否定原题。
* 本轮未另作查新或优先权判断。一般 Sobolev 乘积、线性椭圆内估计、隐函数定理、通常光滑 Einstein 局部 Cauchy 理论及约束传播只用于其常规适用范围。所有新结论均为研究稿，未经过独立终审。R2-L、R3-D、R4-D 的交叉引文指同一项目内部候选。




### 14.1 末段加强：可以使整条光轴的屏幕潮汐严格为零

§12.1 要求 $a$ 为实只是为了简写。改用复圆偏振
$a=\vartheta\otimes\vartheta$，$\vartheta=(1,i)$，仍在 (43) 对完整振幅取实部。无迹性和所有方程保留。式 (45) 的 $|a|^2$ 取 Hermitian 范数平方，平均时只保留共轭配对，故 (47)、(49)、(54) 的正常数均保留。

令 $R_\alpha$ 绕 $z$ 轴转角 $\alpha$。对复振幅用拉回，$R_\alpha^*\vartheta=e^{i\alpha}\vartheta$，换元 $w=R_\alpha w'$；$A_{AB}$、$A_{rB}$、$A_{rr}$ 三类中的两个横向因子合计都给 $e^{2i\alpha}$，$w_+^m$ 再给 $e^{im\alpha}$。所以 (43) 的实场在 $\alpha=2\pi/(m+2)$ 下不变，$m=12$ 即够。相位平移不影响该性。二阶解 (48) 的零模卷积和非零模初值指定对横向转动等变。所有固定域和空间截断取绕轴不变，§13.1 的时间逆导、§13.4 的 Newton 势、§13.9 的 TT 延拓以及 §13.8 的球面和径向右逆也保持此对称。隐函数定理的局部唯一性使准确约束解仍具该离散对称。于是实际真空发展有这一离散旋转等距作用；也可在等变坐标源的局部约化方程中直接用唯一性。

从轴上的点取指向 $+z$ 的轴内未来零向量，所得零测地线在固定点集内，满足先前使用的 $L+O_n(\varepsilon^2)$ 初方向。其屏幕 $k^\perp/\mathbb R k$ 上，旋转仍为角 $2\pi/(m+2)$ 的二维转动。对称双线性型
\[
              \mathcal R(A,B)=\mathrm{Rm}(A,k,B,k)
\]
在屏幕上定义良好，被该旋转固定，所以是屏幕度量的倍数；迹为 $\mathrm{Ric}(k,k)=0$。故 $\mathcal R$ 在这条线的**全部测试段严格为零**，不是只在变分的一阶、二阶或周期平均中为零。在仿射参数的平行屏幕架中横向 Jacobi 方程就是 $J''=0$，可取恒定可逆的屏幕 Jacobi 矩阵。取起始面上与该线正交、所需零二基形为零的小盘，局部可用二阶图数据指定；在每个固定例子的紧段上，足够细的邻束仍无局部焦点。不要求管宽一致或全局无割。

因此 (55)、(56) 及 §13.9 的 ADM 版本即使额外要求中心线的全部屏幕潮汐为零也成立。标量观察频率的二阶变化可以来自横向能量中心以外的零模纵向梯度。这个离散对称例子只是估计的反例，不是对完整原题的对称性缩限。


### 14.2 有限精度的开放性

固定任一充分大的 $n$，先把 (55)、(56)、§13.9 的上下界常数稍放宽，把 §14.1 的严格零替换成沿相应轴起始方向光线的屏幕潮汐上界 $<\eta_n$，$\eta_n>0$ 可任意指定。则这些放宽后的**有限时段**现象在原初值空间 $X$ 中含一个非空相对开集，不要求开集中各解仍为极大或具有任何旋转对称。理由如下。

初始数据已按 §13.8 取成真正的同步初层。用同一标记内球，同一坐标原点和指定 $+z$ 空间向量按各自度量归一后加单位法向取初始零向量。缩短原先多留的盒余量，光滑局部 Cauchy 理论和测地线 ODE 的有限阶连续依赖给该区中同步坐标图、光线和屏幕平行架在 $C^j$ 的连续依赖。若需要可多要求有限几阶初值半范，$X$ 允许。加权球上确界也连续：一阶量在该紧区一致有界，半径 $r$ 处的平方差积分除以 $r^2$ 至多是 $C r$ 乘一致差。球若用标签欧氏球则积分区域不动。$\Theta$ 初始严格等于零不保留，但 $C\varepsilon_n^2$ 的上界保留。ADM 能量对 $X$ 中的真空数据连续，由 §13.9 同一体积分公式把一般的 $|K|^2$ 换成 $|K|^2-\Theta^2$ 即可；统一衰减权 $\sigma_{\rm AF}>1/2$ 给绝对可积的余项，分部边界一致趋零。

因此对每个给定的有限倍率，估计违反可在整个约束空间中保留，且可以发生在平直数据的任意预先给定的 $X$ 邻域内（后一句若要求越来越高阶的邻域，需相应减小振幅或加大 $P$，不同时固定 (56) 的 $j$）。不同 $n$ 的开集没有被证明互相稠密、相交或能嵌成一条在同一物理出口上的无限级联。特别不能用这些开集的存在推论原题中不延拓性的余集命题为假。



### 14.3 轴上更多平方项也可同时很小

在 §§14.1–14.2 的构造中，预先固定任意非负整数 $k$。先取 $m>k+10$，再在 §13.5 中把低阶控制的清单扩大到 $k+4$ 阶，最后固定多项式振幅指数 $P$。$\widetilde h$ 的 $k+2$ 阶以内导数在轴面全部为零，因为每次微分的角多项式至多再多一阶，时间逆导分母为径向。实际光线受离散旋转固定，留在轴面。因此轴上所有 $j\le k$ 的空间或时空协变导数（按相应张量定义）有
\[
   \int_{\gamma}\sum_{j=0}^k
       (|\nabla^j\mathrm{Rm}|_{\rm syn}^2+
                    |\nabla_{\rm sp}^j K|_{\rm syn}^2 )\,d\tau
       =o(\varepsilon_n^2).
\]
正定模取同步单位法向所定正交标架，$\tau$ 为同步时间。事实上每一场的真空一次项在轴面为零，二次以上至多 $C\varepsilon_n^2 L^{C_k}$，选 $P>C_k$ 即得。加入这些线上的有限个平方量仍不能在 (55) 的右端类型下控制净频移。此处 $k$ 是事先指定的固定整数，改变 $k$ 可以改变例子和 (56) 的高阶 $j$。线性模或平方根模的估计不在这个反例之内；例如同步时间的直接测地线式本来就允许用 $\int_\gamma |K|d\tau$。


### 14.4 用横向流直接检验符号

对 §12.1 的单个谐波，横向矩阵波形写作 $F_{AB}(Y,R)$，把 $a$ 吸入 $F$。不要求高斯，只要求 Schwartz 横向振幅。方程为
$\partial_R F=-\tfrac i2(\Delta_Y+1)F$，因而
\[
 \partial_R |F|^2=\operatorname{div}_Y J,\qquad
 J=\operatorname{Im}\sum_{AB}\bar F_{AB}\nabla_Y F_{AB}.
\]
代入 (46)，对 $R$ 求导后分部，观测者修正之前的单谐波周期频移二阶系数就是
\[
       \frac18\int_{\mathbb R^2}\frac{Y}{|Y|^2}\cdot J(Y,0)\,dY .
\]
原点处的一阶对数核可积。这个式子复核 (49) 的符号，因为高斯例中 $J$ 的径向分量为 $\beta |Y||F|^2/(1+\beta^2)$。若 $F$ 各分量只有同一次非零角谐波 $m$，绝对值至多
$(16|m|)^{-1}\int |\nabla_Y F|^2$，逐点用 $2|m|r^{-1}|F|\,|\partial_r F|\le m^2 r^{-2}|F|^2+|\partial_r F|^2$。这也表明高角次数本身不保证大频移，幅度的横向流方向和大小是独立的输入。单谐波式用的是 (46) 的边界条件和指定初末观测者，未消除 §13 的同步修正。


### 14.5 记号、依赖和接手核查

1. 本稿 $h$ 在 §§1–11 为空间度量，§12 起临时表示时空一次变分，真正的同步空间度量另记 $h_{\rm syn}$。$s=t,r=z-t$ 的纵梯度在求 (47) 时是**固定 $s$** 的偏导，(50) 反而在固定 $z$ 线上积分。两者混同会把相位平均的端项误认为每壳的主效应。$d=1+i\beta$ 仅用于波束。所有 $s$ 周期性只施加在一、二阶形式系数上，不要求精确真空解存在周期平移等距。
2. 将 §§13.6、13.8、13.9 一起使用时，顺序是先在形式解中做 §13.1 的规和 §13.4 的初始图，再用 §13.9 紧支 TT 延拓第一变分；只对第二变分用 §13.6 的标量外域逆和 §13.8 的无迹散度外域逆；最终准确校正取 §13.8 的迹投影版。因而不需要同时采用两种全空间第一变分。§14.1 的离散转动对此顺序逐步保持。
3. (32) 与 (37) 的差别不在重置时的空间高导数，而在每个短柱是否有对**同一** Sobolev 阶数的传递。§10 只用变阶，§11 才增加 (41)。从 (31) 接实际弱端时，首个几何问题仍是取得整片同步束以及不失控的膨胀，不要把正测度的好标签直接代入 $(32)$ 的空间上确界。
4. 更危险的假设是把 (55) 的例子沿同一发展重复使用。这里每个 $n$ 都另取平直旁的一族且实际变化趋零。若要由此构造奇异出口，首先必须有不随最高频率幂退化的真空非线性反馈控制及一个能够被同一光滑初值激发的传播过程。本轮未得到这两项。


## 15. 交稿

2026-12-27 05:49:02 UTC 开始，2026-12-27 06:48:34 UTC 进入交稿，按自然时间约 59 分半。中间有一次上下文压缩，已续办；UTC 显示中出现过约五分钟及十分钟读数间隔，按本轮调度计入，未有可核实的断线阻塞。本轮只改本席 R5-D.md。文件的 56 个编号、陈列公式括号和环境已核对。数学上的未核条件分别见 (19)、§§8.3、9、11、14。下一轮等负责人派单。
