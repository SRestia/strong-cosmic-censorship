# F 第二轮　任意图、时序回归和弱视界

UTC 02:18:29 起读 R2 分工与调度，02:18:47 起主攻。按自然时间，预定 03:19 交稿。沿用 R1 全局审视的 X 和延拓门槛。首先直接研究 [R1-L 定理 L1](R1-L.md) 在一般图上给出的无散流及其时序标签，尝试绕过 [R1-F](R1-F.md) 必须使用的适配坐标或额外迹条件。

## 1　把 L1 的权变成集合指标

设 $t<f(x)$ 是任一小的未来延拓图，底域 $D\subset\mathbb R^3$，$\partial_t$ 未来类时、$dt$ 类时、$f$ Lipschitz，下图光滑，度量在延拓上 $C^0\cap W^{1,2}_{\rm loc}$。沿用 R1-L §1 的记号
$$
G^{ab}(x)=(\sqrt{|\det g|}\,g^{ab})(f(x),x),\qquad
p=Df,\quad \nu=(-1,p),\quad X^i=G^{ib}\nu_b.
$$
$G$ 在本文首先专指边界值。空间块 $G^{ij}$ 一致正定。局部非时序性给 $G[\nu,\nu]\le0$ 几乎处处。称点集 $E$ **满足回归恒等式**，若在 $E$ 上 $G[\nu,\nu]=0$ 几乎处处，且
$$
\operatorname{div}_x(1_E X F(\ell))=0
\quad\text{对每个有界 Borel 标签函数 }F .
\tag{1}
$$
$\ell$ 编码该点的竖线终端过去集 $P_x$，上下两点的同标签即同一 $M$ 内过去。所有集合都允许零测修正。

**命题 1。** 在 R1-L 定理 L1 的情形，沿同一子列再抽至 $\sum_j a_j<\infty$，则
$$
E=\limsup_j H_j
$$
满足 (1)，且 $E$ 包含 $\{w>0\}$ 至多差零测集。若另取任意可数个同样的 $E$，其并仍可作为这样的 $E$。

证明。对第 $m$ 个尾段取 $n(m)\ge m$ 使
$\bigcup_{j=m}^{n(m)}H_j$ 与 $\bigcup_{j\ge m}H_j$ 的对称差在内域测度小于 $2^{-m}$（无界域用紧耗尽）。把对应的 $S_j$ 当成单个有限族，逃逸条件保持，面积至多 $\sum_{j\ge m}a_j\to0$。命中集恰是有限并，指标局部 $L^1$ 收敛到 $1_E$。应用 L1 即得 (1)。在 $E^c$ 原指标逐点趋零，所以 $w=0$ 几乎处处。

$H_j$ 本身由标签决定，因为它等价于存在有理稠密列中的 $q_i$，满足 $q_i\in I^+(S_j)$ 且 $q_i\in P_x$。因此可数个极限集合的并先按最小序号不交分解，用标签函数取出，最后求和即有 (1)。若还要把集合实现为单列，上述近似中对第 $m$ 项先取前 $m$ 个集合的并，各自用一族有限的面近似，总面积和总误差分别小于 $2^{-m}$，且面全族避开第 $m$ 个紧耗尽块即可。证毕。

在固定底盘内可取实现最大测度的集合。的确依次取趋近测度上确界的列再取并，则所有同类集合都几乎处处含于其中。也可用严格正的可积权处理非紧底域。此结论只控制由面积趋零逃逸族实际产生的集合，未把全部时序回归都归入其中。

## 2　图梯度的临界差商，无适配管

只用 (1) 的 $F=1$ 结论。$G\in C^0\cap H^{1/2}_{\rm loc}(D)$，由 Lipschitz 图上的迹定理和 $C^0\cap W^{1,2}$ 即得。以下所有分数阶均以底域的三个变量计算。对紧内球 $U$ 有

**命题 2。**
$$
\int_{E\cap U}\int_U\frac{|Df(x)-Df(y)|^2}{|x-y|^{3+1/2}}\,dy\,dx<\infty .
\tag{2}
$$
若 $\eta\in C_c^\infty(D)$，$0\le\eta\le1$，则 $\eta 1_E X$ 用低通卷积作边界正则化时，方向偏差平方的积分有临界半阶衰减，详见下式 (3)。在开盘 $U_0$ 上若 $E$ 满测度，则
$$
Df\in H^{1/2}_{\rm loc}(U_0)\cap\mathrm{VMO}_{\rm loc}(U_0).
$$
此时 $X$ 也有同样的正则性。没有假定曲率或联络在边界上的迹。

证明。取小向量 $h$，记 $\Delta_h p=p(x+h)-p(x)$。用 $G(x)$ 的一致正定空间块，$G(x+h)[\nu(x+h),\nu(x+h)]\le0$，对 $x\in E$ 有
$$
c|\Delta_h p|^2\le
-2X(x)\cdot\Delta_h p
-(G(x+h)-G(x))[\nu(x),\nu(x)]
+C|\Delta_hG|^2 .
$$
这里已将 $O(|\Delta_hG|\,|\Delta_hp|)$ 吸收到左边。乘 $\eta 1_E$ 后第一项因 (1) 分部为 $O(|h|)$，测试可用 $\eta\Delta_h f$。其余只需处理线性项。

令 $A(x)=\eta 1_E\nu\otimes\nu$。$G$ 在稍大的内集外乘截断，以下按分量计算。由 Plancherel，
$$
\int_{|h|<h_0}\!\! \left|\int A\,\Delta_hG\,dx\right|
\frac{dh}{|h|^{3+1/2}}
\le C\int |\widehat A(\xi)\widehat G(\xi)||\xi|^{1/2}d\xi<\infty .
$$
因 $\int\min(2,|\xi||h|)|h|^{-3-1/2}dh=C|\xi|^{1/2}$，$A\in L^2$。二次误差项直接用 $H^{1/2}$ 控制。这证明 (2) 的端点，不丢 $\epsilon$。特别对光滑非负单位卷积核 $\varphi$ 紧支单位球，层尺度 $\epsilon>0$ 有
$$
\int \eta 1_E \int\varphi_\epsilon(h)|X(x+h)-X(x)|^2dh\,dx=o(\epsilon^{1/2}),
\tag{3}
$$
且将左边除以 $\epsilon^{1/2}$ 后按二进尺度可和。$X$ 改成 $\nu$ 或 $Df$ 也成立。

当 $E$ 为整盘时，(1) 是
$$
\partial_i(G^{ij}\partial_jf)=\partial_i G^{i0},
$$
一致椭圆。对差分方程测试 $\eta^2\Delta_h f$，得
$\|\eta\Delta_h p\|_2^2\le C(|h|^2+\|\Delta_h G\|_{2,\mathrm{loc}}^2)$。这给半阶结论。VMO 也可直接看出：把梯度平均振幅不趋零的一列内球伸缩为单位球，在每个固定较大球上同样伸缩；减中心值后取 Lipschitz 极限。系数在各固定球上一致趋常，极限是全空间 Lipschitz 调和函数（固定线性换元后），故仿射。用方程的能量估计，梯度在内球强 $L^2$ 收敛，矛盾。证毕。

## 3　整片回归时的可用图

以下到 §5 取 (1) 在开盘 $U$ 的 $F=1$，$1_E=1$ 情形。其实只用零性及无散，不需回归的具体来源。即使 $f$ 未必是 $C^1$，命题 2 已足够在内侧取得一张光滑图，保留弱真空计算需要的 Sobolev 阶数。直接用 $r=f(x)-t$ 会对 $Df$ 再求一次弱导数，不能保证同一正则性。

**命题 3。** 内侧存在光滑坐标 $(r,x)$，变换至边界及逆变换都是局部双 Lipschitz、$W^{2,2}$，$\{r=0\}$ 是原图。度量、逆度量均有 $L^\infty\cap W^{1,2}$ 控制，边界迹属于 $H^{1/2}\cap L^\infty$。写
$$
J=\sqrt{|\det g|},\quad q=g^{rr},\quad B^i=Jg^{ri},\quad A^{ij}=Jg^{ij}.
$$
则 $A$ 一致正定，
$$
q(0)=0,\qquad B(0)=X,\qquad\partial_i B^i(0)=0,\qquad
q(r,\cdot)=o_{L^\infty}(1).
\tag{4}
$$
$A,J$ 另有连续延拓。这里 $B$ 和其余分量只主张迹和体积分量的有界性，不能把 $Df$ 的 VMO 当作连续性。

证明。用单位积分的非负光滑偶核 $\varphi$，取 $t=f_r(x)-r$，$f_r=\varphi_r*f$，卷积仅在内区。因为 $\partial_r f_r=-\int \varphi(z)z\cdot Df(x-rz)dz$，VMO 给 $\partial_r f_r=o(1)$ 一致，故 $f_r-f=o(r)$。这给出双 Lipschitz 性、定向和整张内侧图。$Df\in H^{1/2}$ 给 $(r,x)\mapsto f_r(x)$ 的 $W^{2,2}$，例如每个二阶导数在角频率 $\xi$ 处的绝对值由 $C_N|\xi|^2(1+r|\xi|)^{-N}|\widehat f(\xi)|$ 控制，先作固定局部化。逆变换用一阶导数矩阵求逆及双 Lipschitz 复合即可。度量和逆度量于是均有上述界。

$dr=(Df_r\cdot dx-dt)/(1-\partial_r f_r)$，因此 $J,A$ 是原图相应系数乘 $1-\partial_r f_r$。$B$ 的迹和 $q(0)$ 直接得到。把 $Df_r$ 代入二次型 $G(x)$，与 $\int\varphi(z) G(x-rz)[\nu(x-rz),\nu(x-rz)]dz$ 比较，误差由 $G$ 的连续模和 $Df$ 的局部均方振荡控制，均一致趋零。再利用原度量到图的连续性，得最后一式。证毕。

这里的正则化沿三维底域进行，不要求在较大区域给出对生成元的横截面。缩小盘可用 $\inf X^i\partial_i f>0$ 的零面定向（按本质下界理解），但不由此断言某一个固定空间分量逐点保持同一符号。

## 4　真空给出的法向径向迹与临界尺度

本节在 §3 的图中工作。记 $\mathcal T=H^{1/2}\cap L^\infty$，总是局部化在较小底盘上；$\mathcal D_*=H^{-1/2}+L^1$。两空间有天然配对。特别地，有界 $\mathcal T$ 函数组成乘法代数，且任何 $L^\infty\cap W^{1,2}$ 体函数都有 $\mathcal T$ 迹。以下推导只用内部真空，延拓侧无需任何方程。

**引理 4.1。** 光滑内侧的向量密度 $Z^\alpha\in L^2$ 若 $\partial_\alpha Z^\alpha=F\in L^1$，则 $Z^r$ 的分布底迹 $z$ 存在，属于 $\mathcal D_*$。对任意 $a\in W^{1,2}\cap L^\infty$，$a Z$ 有同类性质，底迹与 $\phi\in\mathcal T$ 的配对为 $\langle z,a(0)\phi\rangle$。此外，逐层（一般情形几乎每层）
$$
Z^r(R)=z+\partial_i U_R^i+e_R,\qquad
\|U_R\|_2=o(\sqrt R),\quad\|e_R\|_1=o(1).
\tag{5}
$$

证明。先对光滑紧支底测试取普通分布极限，直接由散度积分，$U_R^i=-\int_0^R Z^i\,dr,\ e_R=\int_0^R F\,dr$。为说明迹的正则性，取从底域到上半柱的有界延拓 $P\phi=\chi(r)(\varphi_r*\phi)(x)$，取所需固定空间截断，$\chi(0)=1$。由分部
$$
\langle z,\phi\rangle=-\int Z\cdot\nabla P\phi-\int F P\phi .
$$
首项是 $H^{-1/2}$，第二项由 Fubini 是 $L^1$。

右式在任一有界 $W^{1,2}$ 延拓上相同：差函数零迹，切去 $r<\epsilon$ 的误差由 Hardy 及绝对连续性消失，内部用有界的平滑逼近分部。$a Z$ 的散度为 $aF+Z\cdot\nabla a\in L^1$，可先局部光滑化 $a$ 核对。取 $a P\phi$ 作延拓即得乘法配对。证毕。

**命题 4.2。** 存在 $h\in\mathcal D_*$，使
$$
(q_r+2q\,\partial_r\log J)(R)=h+\partial_i U_R^i+e_R,\qquad
q(R)/R=h+\partial_i\widetilde U_R^i+\widetilde e_R ,
\tag{6}
$$
第一式的修正项不可先按逐层极限删掉。两组余项均满足 (5) 的界。对每个紧区，余项还可取成随 $0<R<R_0$ 的上确界也满足同样以 $R_0$ 计的范数界（指绝对值按 $R$ 取上确界）。对第一式可先乘以任意 $a\in L^\infty\cap W^{1,2}$，迹按引理 4.1 解释，且对这样的 $a$
$$
\lim_{R\to0}\int a(R,x)\frac{q(R,x)}R\,dx=\langle h,a(0)\rangle
\tag{7}
$$
（$a$ 有紧底支集）。

证明。取
$$
Q^\alpha_{ab}=\Gamma^\alpha_{ab}-\delta^\alpha_b\Gamma^\lambda_{a\lambda},\qquad
Z^\alpha=-2g^{rb}Q^\alpha_{rb}.
$$
由 $\mathrm{Ric}_{ab}=0$，$\partial_\alpha Q^\alpha_{ab}$ 为二次联络项，故 $Z$ 适用引理 4.1。由逆度量微分，
$Z^r=q_r+2q\,\partial_r\log J$。取 $h$ 为其底迹。上确界版由引理中余项的绝对值积分立即得到。因 $q(0)=0$，
$$
\left\|\frac1R\int_0^R|q|(|\partial_r\log J|+|\partial_r a|)\,dr\right\|_1
\le C\|q/r\|_{2,\,0<r<R}(\|\partial_r\log J\|_2+\|\partial_r a\|_2)
=o(1).
$$
绝对值积分的上确界版本也一样。这给出第二式及 (7)，后者用 $aZ$ 先取迹再径向平均。证毕。

尤其，任意这样的图卡中法向平方的**强**平均迹未必存在（R1-F §16），但 (6)–(7) 给出了恰适配抛物放缩的分布迹。若 $z_R(x)$ 为一族紧支测试，$\|z_R\|_\infty+\sqrt R\|\partial_x z_R\|_2$ 一致有界，则
$$
\left\langle q(R)/R-h,z_R\right\rangle=o(1).
\tag{8}
$$
当 $q(R)\le0$ 沿某列 $R\to0$，$h$ 为非正 Radon 测度，且该列的 $\|q(R)\|_{1,\mathrm{loc}}\le C R$。一般不能由 (8) 断言有密度或对绝对值误差作结论。

## 5　任意内侧割面的对数估计

以下是 (6) 对回归的主要用处。法向平方本身可能根本不满足 $q\le0$ 或 $|q|\le Cr$。将 $JZ$ 的底迹记为 $K$，即 $\langle K,\phi\rangle=\langle h,J(0)\phi\rangle$。$K$ 是有密度权的法向平方一阶迹，符号与光滑 Gauss 图中 $\psi_r$ 一致。

设 $r=u(x)>0$ 是光滑侧的 Lipschitz 图，$\sup u\le R\to0$，斜率有统一界。记下标 $u$ 为在图上取值。定义
$$
\lambda_u=-J_u g^{-1}(dr-du,dr-du)
=2B_u\cdot Du - J_u q_u-A_u[Du,Du].
$$
因而 $\lambda_u\ge0$ 恰为图的法余向量因果。允许等号，$u$ / $R$ 可极端不均匀。

**命题 5.1。** 对每个固定光滑紧支实函数 $\chi$，有
$$
\begin{aligned}
-2\int X\cdot D(\chi^2)\log u
&=\langle K,\chi^2\rangle
 +\int \frac{\chi^2}{u}\big(\lambda_u + A_u[Du,Du]\big)
 +\mathcal E_u,\\
|\mathcal E_u|&\le o_R(1)\left(1+\left\|\chi\, Du/\sqrt u\right\|_2\right).
\end{aligned}
\tag{9}
$$
余项对全部这样的图一致。不需假定联络在图上的任何范数。这特别适用于任意光滑 Cauchy 时间向无穷的截面，高处截出一个下图。确实，在原图卡靠近顶面处，竖线为类时且在 $M$ 内向未来不可延拓，故时间函数趋于无穷。由紧内盘上的单调和开性，逆截面在靠近顶图一致收敛。其斜率由锥界统一控制，变换到本图后仍有统一界。

证明。以 $a=\chi^2(1-r/u)_+$ 测试引理 4.1 中 $JZ$ 的散度。对每张图，$u$ 在相关紧集有正下界，故可用此延拓。得到
$$
\langle K,\chi^2\rangle
=\int \frac{\chi^2}{u}\int_0^u JZ^r\,dr\,dx
-\int a\,\partial_\alpha(JZ^\alpha)
-\int JZ^i\partial_i a .
$$
首项与 $\int\chi^2 J_u q_u/u$ 之差绝对值至多 $C\int_{0<r<R}|q/r|\,|J_r|=o(1)$。第二项 $o(1)$ 由 $L^1$。末项由 Cauchy–Schwarz 至多
$$
C\|Z\|_{2,\,0<r<R}
\left(\sqrt R\|D\chi\|_2+\|\chi\,Du/\sqrt u\|_2\right)
$$
因为 $\int_0^u(r/u^2)^2dr=1/(3u)$。同时
$\|(B_u-X)/\sqrt u\|_2\le\|\partial_r B\|_{2,\,0<r<R}$。代入 $\lambda_u$ 并对 $X\cdot D\log u$ 分部即得 (9)。

**结论 5.2。** 若有紧支 $\chi$ 满足 $X\cdot D(\chi^2)=0$，则
$$
\langle K,\chi^2\rangle\le0,\qquad
\lim_{R\to0}\int \frac{\chi^2}{u}(\lambda_u+A_u[Du,Du])=-\langle K,\chi^2\rangle
\tag{10}
$$
对任意一列 $\lambda_u\ge0$ 的图。因 $A$ 一致正定，先由 (9) 吸收余项再取极限。测试可换成固定 $W^{1,2}\cap L^\infty$ 的紧支 $\chi$。在单张小盘内因 $X\cdot Df>0$，这种不变紧支一般只有零；(10) 主要用于展开后可沿回归拼接的管。

## 6　变换法则

两张按 §3 构造的图 $(r,x),(s,y)$ 覆盖同一块延拓边界。原延拓的过渡图光滑，故内侧变换为 $W^{2,2}$ 且双 Lipschitz。以 $y_0(x)$ 表边界变换，令 $a(x)$ 是 $\partial_rs$ 的底迹。则 $y_0$ 双 Lipschitz，$Ds|_{r=0}=a\,dr$，$a$ 及逆有正上下界且属 $\mathcal T$。事实上 $s=0$ 在底，切向导数的迹为零。$\partial_r$ 为一致过去类时，$ds$ 在原图的范数一致有界且离零，$g^{-1}(ds,ds)=o(1)$ 一致，定向由内侧为正确定。因而在重叠处 $\partial_r s\ge c>0$。

**命题 6.1。** 两图的 $X$ 由 $y_0$ 按向量密度互相推前。对任意光滑紧支 $\phi(y)$，写 $\phi_0(x)=\phi(y_0(x))$，有
$$
\langle K_s,\phi\rangle
=\langle K_r,\phi_0\rangle-2\int X_r\cdot D\phi_0\log a.
\tag{11}
$$
这里下标 $r,s$ 表采用哪一张图。因而对重叠处的共同光滑未来类时场 $T$，分布密度
$$
\mathscr K_T=K_r-2\,\operatorname{div}_x\bigl(X_r\log(-Tr)|_0\bigr)
\tag{12}
$$
与所选图无关。平滑情形它对应以 $g(V,T)=-1$ 归一的零生成向量 $V$ 的非仿射系数乘二倍相应体积密度。

证明。$X$ 的变换按边界一阶变换矩阵直接算即可，其角微分块为 $D y_0$，总行列式绝对值 $a|\det Dy_0|$。这也说明一张图上 (1) 对 $F=1$ 的无散结论等价于另一图上该结论。

在 $s=R$ 令 $r=u(x)$，则 $cR\le u\le CR$，$\|Du\|_\infty\le C$，且
$$
\|Du\|_2+\|\partial_r s(u,\cdot)-a\|_2+\|R/u-a\|_2=o(\sqrt R)
$$
由过渡图的二阶导数平方可积和竖线积分得到。调整支集后在 $s=R$ 换元，$J_s\,dy=J_r(u,x)\,dx/(\partial_r s)_u$，$ds=(\partial_r s)_u(dr-du)$。由 (7)，
$$
\langle K_s,\phi\rangle
=\lim_{R\downarrow0}\int \phi(y(u,x))\frac{u(\partial_r s)_u}{R}
\frac{J_r(u,x)}u\, g^{-1}(dr-du,dr-du)\,dx .
$$
末两因子 $J_r g^{-1}(dr-du,dr-du)/u$ 的 $L^2$ 范数为 $o(R^{-1/2})$，因为 $\|q_u\|_2+\|Du\|_2=o(\sqrt R)$。所以可去掉 $u(\partial_r s)_u/R$，并把 $\phi(y(u,x))$ 换成 $\phi_0$。对所得式用 (9) 的线性组合版，$\int |Du|^2/u=o(1)$，且 $\log u-\log R\to-\log a$ 强 $L^2$。$\log R$ 项无散消失，即得 (11)。又 $-Ts|_0=a(-Tr)|_0$，所以有 (12)。平滑时 $\nabla_{\nabla r}\nabla r=\tfrac12\nabla q$，据此核对最后的归一。证毕。

## 7　未来仍有固有时的回归片无非退化项

这里接 [R2-G §1.1](R2-G.md) 的双侧面积结论。设开片几乎处处
$$
\rho=d(\Sigma,\cdot)\to\infty,\qquad
D_Z(x)=\lim_{t\uparrow f(x)}d_Z(t,x)>b_0>0,
\qquad d_Z(p)=\sup_{z\in Z}d(p,z).
\tag{13}
$$
例如整个开片几乎处处同一过去 $Q=I^-(\gamma)$ 且 $\gamma$ 向未来有无穷固有时，则取 $Z=\gamma$。R2-G 定理 2 给 $X$ 无散。以下也可直接假设图几乎处处零、$X$ 无散与 $D_Z>b_0$，此时不用 $\rho\to\infty$。

**定理 7。** 在任一较小内盘上，存在 Lipschitz 函数 $l_j$，使
$$
2\,\operatorname{div}_x(X l_j)=K+\operatorname{div}_x e_j+f_j,\qquad
\|e_j\|_2+\|f_j\|_1\longrightarrow0.
\tag{14}
$$
特别，对任意紧支 $\chi\in W^{1,2}\cap L^\infty$，若 $X\cdot D\chi=0$，则 $\langle K,\chi\rangle=0$。该断言可以在有共同竖直场的多张图上拼接，见下。结合 (10)，对回归管上支于此类片内的不变 $\chi$ 及任意趋向界面的类空图，有
$$
\int \frac{\chi^2}u(\lambda_u+A_u[Du,Du])\longrightarrow0.
\tag{15}
$$
特殊点在于过去距离的割迹符号适于提供对数权。对从初始面出发的未来距离，直接照搬这个证明会在同一行得到反号。

### 7.1　过去距离给出的图族

取 $0<a<b<b_0$。用有限目标族 $Z_j\subset Z$ 递增穷竭稠密子集，$s=d_j=\max_{z\in Z_j} d(\cdot,z)$。在较小盘的 $s\in[a,b]$ 上，充分大 $j$ 时所有该等值图均可写成
$$
r=u_j(s,x)>0,\qquad u_{j,s}>0,\qquad R_j=\sup u_j\to0.
$$
确实，固定任意小 $r>0$ 处所有点都严格早于另一条竖线上更高的点，后者可选其 $D_Z>b_0$。故前者 $d_Z>b_0$，由紧性足够大的有限族已使 $d_j>b$。另一方面每个固定 $j$，$d_j$ 在充分高处为零，因为目标有限且内盘高处在固定紧块的未来，因果菱形紧。$d_j$ 在正值区域局部 Lipschitz，沿竖线向过去严格增长，差商下界由一致类时的 $-\partial_t$ 直接给出。故 $u_j$ Lipschitz，$u_{j,s}$ 一致有上界，且在每个固定 $j$ 的相关紧区有正下界。$D_xu_j$ 由锥界统一有界。

省略下标 $j$。$U=\nabla s$ 在可微处为未来单位类时，$U(s)=-1$。在 $\{s\in(a,b)\}$，过去时距比较含割点给
$\operatorname{div}_g U\ge-3/a$，参见 R2-G 式 (3) 所用比较。用 $(s,x)$ 换元，$ds=(dr-D_xu\,dx)/u_s$，体积因子 $J_u u_s$，得
$$
\lambda_u=J_u u_s^2,\qquad
\partial_s(J_u u_s)+
\operatorname{div}_x(A_u D_xu-(B_u-X))
\le (3/a)J_u u_s .
\tag{16}
$$
第二式为分布不等式，局部双 Lipschitz 换元和 $X$ 无散足够。

### 7.2　临界对数权

记 $D$ 为 $(s,x)$ 的全梯度，$\eta$ 为内窗紧支光滑函数。用 $\eta^2\log(R_j/u)$ 测试 (16)。此函数非负，对每个 $j$，在其支集上 $u$ 有正下界，故无须先对极限函数解释对数。主项给出 $\int\eta^2 |Du|^2/u$ 的正常数倍。含 $D\eta$ 的项和右端通过 Cauchy–Schwarz、吸收后至多给 $C\int u\log^2(R_j/u)$，其中含 $u_s$ 的右端也用同一估计。余下来自 $B_u-X$ 的项。于是
$$
\int\eta^2\frac{|Du|^2}{u}
\le C_\eta R_j+C_\eta\int_{\operatorname{supp}\eta}\frac{|B_u-X|^2}{u}
\le C_\eta R_j+C_\eta\int_{0<r<R_j}|\partial_r B|^2
=o(1).
\tag{17}
$$
这里用了 $\sup_{0<y\le1} y\log^2 y<\infty$。如果把 (16) 的非负余量测度记为 $m_j$，则还可在左端保留 $c\int\eta^2\log(R_j/u)\,dm_j$，取 $R_j$ 为上确界的两倍亦可。

现在对每个 $s$ 用 (9)，再乘固定非负光滑 $s$ 权 $\omega$ 积分，$\int\omega=1$。置 $l_j(x)=\int\omega(s)\log u_j(s,x)\,ds$。所有含 $\lambda_u,|D_xu|^2$ 的项因 (17) 在 $L^1$ 消失；(9) 证明中仅有 $D(\chi^2)$ 的一项需要写成 $L^2$ 向量的散度，其系数至多 $C\sqrt{R_j}\|Z\|_{2,0<r<R_j}$。其他项由 (17) 全为 $L^1$ 小量。这证明 (14)–(15)。

### 7.3　拼接

在有共同光滑竖直未来类时场 $T$ 的视界开片上，按 $T$ 的流盒作图，使 $\partial_t=T$。同一底点的物理时间差 $\delta=t_{\rm top}-t$ 在重叠处一致；底变量变换与 $t$ 无关。命题 3 给 $\delta=r+o(r)$ 一致，且 $-Tr|_0=1$。同一紧部的所有图用相同有限目标、相同距离水平。因而 $l_j$ 在各片均可换成共同标量
$$
\widetilde l_j=\int\omega(s)\log\delta_j(s,\cdot)\,ds
$$
只多出 $L^2$ 小量的散度。$K$ 依 (12) 在此归一下一致。用固定分解拼接，(14) 在任意共同紧部成立。若有固定 $W^{1,2}\cap L^\infty$ 紧支不变测试，配对可直接分部或用每片光滑逼近，$l_j$ 对各个固定 $j$ 都局部 Lipschitz。对任意全片类空图同样把 (9) 中 $\log u$ 换成 $\log\delta$，分片求和并吸收误差，故 (10)、(15) 均可这样应用。没有假定界面整体紧，紧支是相对所论开片而言。

## 8　只在可测回归集上选择不变权

本节回到任意原图，不假定 $E$ 含开片。令 $\sigma$ 为实函数，满足
$$
\sigma\in H^{1/2}_{\rm loc}\cap L^\infty,\qquad
\sigma G[\nu,\nu]=0,\qquad \operatorname{div}(\sigma^2 X)=0 .
\tag{18}
$$
例如在 (1) 上任何形如 $\sigma^2=1_E F(\ell)$ 的权，只须它的非负平方根有上述半阶正则性。此要求对任意可测的 $E$ 不自动成立，下文另给能获得何种弱正则性的分析。本节的关键是**只对带权的方向作半阶延拓**，不对整个 $Df$ 做半阶假设。

**命题 8.1。** (18) 下 $\sigma Df$、$\sigma X$ 以及 $\sigma^2\nu\otimes\nu$ 都在 $H^{1/2}_{\rm loc}\cap L^\infty$。

证明。仍用第 2 节差分记号。对小平移，椭圆性和 Young 不等式给
$$
\Delta_h(\sigma^2X)\cdot \Delta_h p
\ge c(\sigma^2(x)+\sigma^2(x+h))|\Delta_h p|^2
-C|\Delta_h\sigma|^2-C|\Delta_hG|^2 .
$$
取 $\eta^2\Delta_h f$ 测差分散度，含 $D\eta$ 的项由 $|\Delta_h f|\le C |h|$，按
$$
|\Delta_h(\sigma^2 X)|
\le C\big((|\sigma(x)|+|\sigma(x+h)|)|\Delta_h p|+|\Delta_hG|+|\Delta_h\sigma|\big)
$$
吸收，余项至多 $C|h|^2+C\int (|\Delta_hG|^2+|\Delta_h\sigma|^2)$。按 $|h|^{-4}dh$ 积分即得。证毕。

### 8.2　原图中的带权法向迹

直接写 $w=f(x)-t$，$0<w$ 为内侧。这里不用 $w$ 作二阶可微坐标，只用于积分换元。写 $J=\sqrt{|\det g|}$，$G(w)=Jg^{-1}(f(x)-w,x)$（$J$ 和 $g$ 均在同一点），$q_\nu(w)=g^{-1}[\nu,\nu]$，$B^i(w)=G^{ib}(w)\nu_b$，$A^{ij}(w)=G^{ij}(w)$。对原光滑坐标计算的 $Q^\alpha_{ab}$，其法向迹
$$
\mathcal Q_{ab}=\operatorname{Tr}_{w=0}(\nu_\alpha Q^\alpha_{ab})\in\mathcal D_*
$$
仍存在。因为对任意向量密度 $Z$ 换元，$(\nu_\alpha Z^\alpha,Z^i)$ 的 $(w,x)$ 散度恰是原散度的拉回，$w$ 所需只是一阶 Lipschitz。定义
$$
\mathcal K_\sigma=2G^{bc}(0)\sigma^2\nu_c\,\mathcal Q_{tb}
\tag{19}
$$
为分布，乘积用引理 4.1 的有界延拓配对。**此处仅带权乘积有定义。** $\sigma^2\nu_c$ 有界半阶由命题 8.1；(19) 也属 $\mathcal D_*$，用延拓后乘 $Q$ 的法向迹即可。

**定理 8.2。** 对任意原图之下的 Lipschitz 图 $t=f-u$，$u>0,\ \|Du\|_\infty\le C,\ \sup u\to0$，令 $\lambda_u=-G(u)[\nu-du,\nu-du]$，$du$ 不含 $dt$ 分量。则
$$
-2\int\sigma^2 X\cdot D(\chi^2)\log u
=\langle\mathcal K_\sigma,\chi^2\rangle+
\int\frac{\chi^2\sigma^2}{u}\big(\lambda_u+A(u)[Du,Du]\big)
+o(1)(1+\|\chi\sigma Du/\sqrt u\|_2).
\tag{20}
$$
只要求 (18)；$\chi$ 是紧支光滑函数。

证明。令 $L^b=2 G^{bc}(0)\sigma^2\nu_c$，$P^b(w,x)$ 是其任一有界 $W^{1,2}$ 延拓。置 $Z^\alpha=P^b Q^\alpha_{tb}$。如 (9)，以 $\chi^2(1-w/u)_+$ 作 $\operatorname{div}Z$ 的底测试延拓。所有无 $1/u$ 项直接趋零。两个主要项分别为
$$
\int\frac{\chi^2}{u}\int_0^u \nu_\alpha Z^\alpha\,dw\,dx,
\qquad
-\int\frac{\chi^2 D_i u}{u^2}\int_0^u w Z^i\,dw\,dx.
\tag{21}
$$
在两项中均可把 $P^b$ 换成 $2G^{bc}(w)\sigma^2\nu_c$，误差绝对值为 $o(1)$，因为二者之差除以 $w$ 后在薄层 $L^2$ 小，由竖直 Hardy 即得，而 $Du$ 一致有界。这里不在 $x$ 上微分换入的非正则量。

替换后 (21) 第一项用
$$
2\nu_\alpha G^{bc}(w)\sigma^2\nu_cQ^\alpha_{tb}
=J\sigma^2(\partial_w q_\nu+2q_\nu\partial_w\log J).
$$
因为 $\sigma q_\nu$ 底迹为零，径向积分和 Hardy 给出第一项等于 $\int(\chi^2\sigma^2/u)J_u q_\nu(u)+o(1)$。第二项按 (9) 估计为 $o(1)\|\chi\sigma Du/\sqrt u\|_2$。最后 $B(u)$ 仍可换成 $X$，再用 (18) 分部。证毕。

注意若单凭 (1) 得到的可测权没有任何正则性，(19) 的构造在把 $\sigma^2\nu_c$ 与 $\mathcal Q_{tb}$ 配对这一步就会失去依据。因此 (18) 能否在足够的点上实现值得单独区分。

### 8.3　由无界时距得到的使用方式

若另有 $\sigma\in W^{1,2}_{\rm loc}$，可以把第 7 节的对数能量论证局部化到权上。需要过去距离阈值图在包含该权的邻域上定义；下一节给出避免此邻域要求的变形。设这些图在开盘定义并一致趋近顶面，则 (16) 的 $X$ 无散现在只在乘 $\sigma^2$ 后有效。用 $\sigma^2\eta^2\log(R_j/u)$ 测原散度比较（即 (16) 不减去 $X$ 的版本）。所有 $X$ 项整体为零，因 $\operatorname{div}(\sigma^2 X)=0$ 且 $X\cdot D\sigma=0$ 的情形，后一个条件此处另行要求。若二者均成立，$D\sigma$ 打在其余项时由 $C\int u\log^2(R_j/u)|D\sigma|^2=o(1)$ 吸收。于是仍有 (17) 的 $\sigma^2$ 加权版，(20) 导出 (14) 的加权版。

## 9　只在权的支集上有未来剩余时

设 (18) 成立，$\sigma\in W^{1,2}_{\rm loc},\ X\cdot D\sigma=0$，且 $D_Z>b_0$ 只在 $\{\sigma\ne0\}$ 上几乎处处成立。则在任一内盘上，仍有
$$
2\operatorname{div}_x(\sigma^2 X l_n)
=\mathcal K_\sigma+\operatorname{div}_x e_n+f_n,\qquad
\|e_n\|_2+\|f_n\|_1\to0
\tag{22}
$$
对某列 Lipschitz 标量 $l_n$ 成立。无需内点或开片。测试拼接时如 §7.3，沿共同竖直场取时间差，权须视为同一标量。

证明。固定小 $\delta>0$。在 $s\in[a,b]$ 上，只在 $d_j(f(x)-\delta,x)>s$ 时取真实图 $w=u_j(s,x)$，其余点取 $u_j=\delta$。每个 $j,\delta$ 上此图局部 Lipschitz，正且离零。真实图部分和恒定部分的 Lipschitz 界相同量级，接触点连续，这是因 $d_j$ 在正值处连续且沿竖线有统一增长下界。后述测试只在真实图内部使用 (16)，不对假图断言时距方程。

用 $\sigma^2\eta^2\log(\delta/u_j)$ 在真实图区域作非负测试。先把对数换成 $(\log(\delta/u_j)-\epsilon)_+$，支集紧含真实图开区域，因而可以分部。最后令 $\epsilon\downarrow0$。固定 $j,\delta$，一切系数与对数均在支持上有界，测试含 $W^{1,2}$ 权可直接按非负光滑逼近。由第 8.3 节同一论证
$$
\int\sigma^2\eta^2\frac{|Du_j|^2}{u_j}
\le C\delta+C\int_{0<w<\delta}|\partial_w G|^2 ,
$$
右侧与 $j$ 无关。

在真实图区域 $\lambda_{u_j}=J_{u_j}u_{j,s}^2$；在其余区域 $\lambda_{u_j}$ 一致有界，且 $\sigma^2$ 乘其余区域指标在固定 $\delta$ 下随 $j\to\infty$ 几乎处处趋零。故先固定 $\delta$ 令 $j$ 充分大，$\int_{\mathrm{其余}}\sigma^2|\lambda_{u_j}|/\delta$ 可任意小。选对角序列 $\delta_n\downarrow0,\ j_n\to\infty$，用 (20) 并对 $s$ 加权平均，得 (22)。证毕。

## 10　去掉 §9 的整数阶要求

这是一个临界改进。既不令 $\sigma\in W^{1,2}$，也不写未定义的 $X\cdot D\sigma$。若 $\sigma$ 是 (1) 的有界标签，通常所有幂乘 $X$ 都无散。只需要其中两个。

**定理 10。** 在任意原图中，若 (18) 连同 $\operatorname{div}(\sigma X)=0$ 成立，且 $D_Z>b_0>0$ 在 $\{\sigma\ne0\}$ 上几乎处处成立，则仍有 (22)。不要求 $\sigma$ 连续、正下界、内部整体光滑图册或不变流的存在。

### 10.1　非负变尺度测试

仍记 (16) 中的真实图与 §9 的截短图为 $u\le\delta$。取在底域的非负光滑紧支卷积核 $\varphi_r$，记
$$
w_r=\varphi_r*(\sigma^2),\qquad
H_r=\varphi_r*(\sigma^2 X),\qquad
\Phi(x,s)=\int_{u(s,x)}^\delta w_r(x)\frac{dr}r.
$$
取 $\eta^2\Phi$ 测试不减 $X$ 的真实图散度不等式，$\eta=\eta(s,x)$ 紧支内窗。严格地先把上限取 $\delta'<\delta$，当 $u\ge\delta'$ 时取零，再令 $\delta'\uparrow\delta$ 即可。每个固定 $j,\delta$ 上因 $u$ 离零，全部一阶变换成立。以下 $D$ 表 $s,x$ 导数，$\nabla$ 仅为 $x$ 导数，$d=|x-y|$。在固定稍大内盘定义
$$
E_\delta(x)^2=
\int_{d<\delta}\frac{|\sigma(y)-\sigma(x)|^2+
|\sigma(y)X(y)-\sigma(x)X(x)|^2}{d^4}\,dy .
$$
由命题 8.1，$\int E_\delta^2\to0$，还可在分子中加上 $\sigma(y)^2|X(y)-X(x)|^2$。

对几乎每个 $x$ 同时有下列估计，省略 $E_\delta$ 下标：
$$
\begin{aligned}
|\sqrt{w_r}-|\sigma(x)||&\le C\sqrt r\,E(x),\\
|w_r X-H_r|&\le C\sqrt{w_r}\sqrt r\,E(x),\\
\Phi&\le C w_u\log(\delta/u)+C\delta E(x)^2,\\
D\Phi&=-\frac{w_u}{u}Du+(0,P),\qquad
|P|\le C\sqrt{w_u/u}\,E(x)+C E(x)^2,\\
|X\cdot P|&\le C E(x)^2.
\end{aligned}
\tag{23}
$$
首行是卷积的 $L^2$ 反三角不等式；第二行是 Cauchy–Schwarz。第三行由首行及 $u\log(\delta/u)\le C\delta$。对第四行，
$$
P=\int_u^\delta \nabla w_r\,dr/r,\qquad
\nabla w_r=2\sigma(x)\nabla(\varphi_r*\sigma)(x)+
\int \nabla\varphi_r(x-y)(\sigma(y)-\sigma(x))^2dy .
$$
线性项用 $|\nabla(\varphi_r*\sigma)|\le C r^{-1/2}E$，并以第一行控制 $|\sigma(x)|$。二次项按 $r$ 积分后核被 $Cd^{-4}$ 控制。

最后一行是双重无散的用途。写 $t=\sigma(y), p=\sigma(x)$，则
$$
X(x)(t^2-p^2)=2X(y)t(t-p)
+2(X(x)-X(y))t(t-p)-X(x)(t-p)^2.
$$
第一项配 $\nabla\varphi_r(x-y)$ 后恰为零，由 $\operatorname{div}(\sigma^2 X)=\operatorname{div}(\sigma X)=0$。其余仍用平方差分及 $Cd^{-4}$，得到 (23) 最后一行。直接平滑 $\sigma$ 再把它乘在对数外，会产生这里没有的发散对数因子。

### 10.2　吸收

记 $Y=(J_u u_s,A_u\nabla u-(B_u-X))$，它一致有界。先把 (16) 原式中 $X$ 对测试梯度的作用单独提出：
$$
\int X\cdot\nabla(\eta^2\Phi)
=\int\eta^2 \left(-\frac{w_u X-H_u}{u}\cdot\nabla u+X\cdot P\right)
+\int \nabla(\eta^2)\cdot\int_u^\delta (w_r X-H_r)\frac{dr}r .
$$
因为 $H_r$ 在每个固定 $r$ 无散，可以在整个窗减去 $\operatorname{div}(\eta^2\int_u^\delta H_r\,dr/r)$。故此项绝对值至多
$$
C\left(\int\eta^2\frac{w_u}u |Du|^2\right)^{1/2}\|E\|_2
+C\|E\|_2^2+C\sqrt\delta\,\|E\|_1 .
$$
等式只用了截短后的 $u$，真实图区域之外两边皆无贡献。

令 $M=\int\eta^2(w_u/u)|Du|^2$ 和 $N=\int_{\operatorname{supp}\eta}|B_u-X|^2/u$，$N=o(1)$ 随 $\delta$ 一致。剩余测试的主项 $\int\eta^2(w_u/u) Y\cdot Du\ge cM-C\sqrt{MN}$。含 $P$ 的项按 (23) 及 $Y$ 一致有界，至多 $C(\sqrt M+\sqrt N)\|E\|_2+C\|E\|_2^2$。含 $\Phi$ 的低阶项，包括 (16) 右端，至多 $C(\sqrt M+\sqrt N)\sqrt\delta+C\delta\|E\|_2^2$，用第三行和 $u\log^2(\delta/u)\le C\delta$。吸收即得 $M=o(1)$，独立于 $j$。再由 (23) 第一行和全梯度一致有界，
$$
\int\eta^2 \sigma^2 |Du|^2/u\le 2M+C\|E\|_2^2=o(1).
$$
§9 的截短区域处理与 (20) 给出 (22)。证毕。

关键的微分尺度恰为 $u$，不需要把时间或径向系数本身逐层微分取迹。以上结论对 $D_Z$ 也可用 R2-G §1.1 带非负延迟的目标函数，只要所取正值距离窗统一离零。

## 11　平方根尺度的必要条件

上一节的 $b_0$ 可降到与图的物理深度一起趋零。记 $Z$ 为任意目标集合，可取整个 $M$。沿竖线在 $t=f-\delta$ 取
$$
D(\delta,x)=d_Z(f(x)-\delta,x).
$$
先在紧支于回归片的一张或若干流盒上论证，重叠时竖时差 $\delta$ 按 §7.3 共同选取。设 $\sigma$ 紧支、满足 (18) 及 $\operatorname{div}(\sigma X)=0$。记
$$
\mathfrak k(\sigma)=-\langle\mathcal K_\sigma,1\rangle ,
$$
右边测试为在支集上恒一的截断；多图按分解求和。这是非负量，由 (20) 应用于共同的 Cauchy 时间截面即得。重叠处 (19) 是相同的密度：两竖直流盒过渡 $t'=t+c(x),\,x'=y(x)$ 光滑，$w=f-t=f'-t'$ 不变。可直接对 $\partial_w (G(w)[\nu,\nu])$ 先乘延拓后取迹核对（见下补充）。

补充说明。对固定光滑测试 $\phi$，可把 (20) 证明用于恒定图，直接得
$$
\langle\mathcal K_\sigma,\phi\rangle
=\lim_{\delta\to0}\int \phi\,\sigma^2 G(\delta)[\nu,\nu]\,dx/\delta .
\tag{24}
$$
这是因为 $Du=0$，且 $\operatorname{div}(\sigma^2 X)=0$。这也证明上面重叠处的同一性，并说明整片 $\sigma=1$ 的定义与 §6 取 $T=\partial_t$ 的定义一致：两图间实际竖距 $\delta=r+o(r)$，其一阶导数差有 §6 的 $o(\sqrt r)$ 二次平均界。

**定理 11。** 写 $d_\sigma(\delta)=\operatorname*{ess\,inf}_{\{\sigma\ne0\}}D(\delta,x)$，并令 $m_\sigma=\int\sigma^2 J(0)\,dx$。若 $\mathfrak k(\sigma)>0$，则
$$
\limsup_{\delta\downarrow0}\frac{d_\sigma(\delta)^2}{\delta}
\le\frac{8m_\sigma}{\mathfrak k(\sigma)} .
\tag{25}
$$
更精确地，给定任意 $L>0$，若沿一列 $\delta\downarrow0$ 有
$$
\int_{\{D(\delta,x)<L\sqrt\delta\}}\sigma^2 dx=o(\delta),
\tag{26}
$$
则 $\mathfrak k(\sigma)\le8 m_\sigma/L^2$。若 $\sigma^2 G(\delta)[\nu,\nu]/\delta$ 的绝对值关于 $dx$ 一致可积，则 (26) 可改成 $o(1)$。在多图时底测度的有限个选取彼此等价。

证明。固定 $\delta$，令 $b=L\sqrt\delta$，以 $s\in(0,b)$ 和同一 $\delta$ 作 §9 的截短图，取有限目标充分多，使 (26) 与 $\{d_j(f-\delta,x)\le (1-\epsilon)b\}$ 对应的估计成立。时间权为
$$
\omega(s)=b^{-1}\phi(s/b),\qquad
\phi\in C_c^\infty(0,1-\epsilon),\quad\phi\ge0,\quad\int\phi=1.
$$
可取 $\phi$ 是紧支光滑函数的平方。下文先固定 $\phi,\epsilon,L$。记
$$
\mathcal I=\int\omega(s)\sigma^2
\frac{J_u u_s^2 + A(u)[\nabla u,\nabla u]}{u}\,ds\,dx .
$$
按 (20) 在各片先乘分解后求和，再按 $s$ 积分，左边的对数项相消。非真实图处 $u=\delta$，$Du=0$，其 $\sigma^2\lambda_u/u$ 按 (26) 或一致可积性给 $o(1)$。故
$$
\mathcal I=\mathfrak k(\sigma)+o(1)(1+\sqrt{\mathcal I}),\quad
\mathcal I\to\mathfrak k(\sigma).
$$
仅此处需要对截短处质量的控制。

现在在 (16) 右边保留真实的 $3/s$，如第 10 节测试，但把 $\omega'(s)$ 项移至右边，不吸收到主项。得
$$
\mathcal I\le
\int \sigma^2 J(0)u_s\log(\delta/u)
\left(\omega'(s)+3\omega(s)/s\right)\,ds\,dx+o(1).
\tag{27}
$$
具体地，按 (23) $\sqrt{w_u}$ 与 $|\sigma|$ 相差至多 $C\sqrt u E_\delta$，故加权梯度二次项之差为 $o(1)$，因 $Du$ 有统一上界和 $\mathcal I$ 有界。含 $\nabla\eta$（空间截断的导数）、$P$、$B_u-X$ 的所有余项在时间权 $\omega$ 下仍按 §10 趋零。只剩 $\omega'$ 与 $3\omega/s$；用
$$
|\Phi-\sigma^2\log(\delta/u)|\le C\sqrt\delta E_\delta
$$
和 $|u_s|\le C,\ \int (|\omega'|+3\omega/s)\le C_\phi/b$，误差趋零。$J_u$ 换成 $J(0)$ 用一致连续性及
$\int_0^b u_s\log(\delta/u)ds\le\delta$，后一行因为 $u$ 单调且 $u(1+\log(\delta/u))$ 是原函数（对 $s$ 微分）。这些估计对所有固定片分别成立再拼接。

由此
$$
\mathfrak k(\sigma)
\le \frac{m_\sigma}{L^2}
\sup_{0<t<1}\bigl(\phi'(t)+3\phi(t)/t\bigr).
$$
取 $\phi$ 为略作端点切断的 $2t$ 再归一化。上端用单调递减截断，低端用对数尺度很长的递增截断使 $t|\chi'(t)|$ 任意小；两端可同时使丢失的积分任意小，且 $\epsilon\downarrow0$。得常数 8。这给 (26) 的结论，代入任意严格小于 $\limsup d_\sigma(\delta)/\sqrt\delta$ 的正数 $L$ 得 (25)。证毕。

**量级检验。** R1-F §16 中取平坦模型未扰动图 $g=2dt(dr+\kappa r\,dt)+|dx|^2$，$t$ 周期。在其内部 $r>0$，到未来任意目标的时距上确界为 $\sqrt{2r/\kappa}$。将径向配方为
$2\kappa r(dt+dr/(2\kappa r))^2-dr^2/(2\kappa r)$ 即可看出，取角位置与配方后的圆周位置恒定可趋近上界。检验 (25) 时取 $y=t+\lambda r$ 为底变量，$\tau=-r+c y$ 为局部时间，$\lambda>0,\ 0<c<1/\lambda$。此时竖直场 $-\partial_r+\lambda\partial_t$ 未来类时，$d\tau$ 也类时，竖时差正是 $r$。取任意角紧支权 $\sigma(x)$，有 $\mathfrak k=2\kappa m_\sigma$。故 $d_\sigma(\delta)^2\mathfrak k/\delta=4m_\sigma$，平方根次序不可改；这里并未证明常数 8 最优。

## 12　上反向的定量时距律

现取 $Z=M$，$D(r,x)=d_M(f(x)-r,x)$ 允许 $+\infty$，用测度 $d\mu_\sigma=\sigma^2 J(0)\,dx$。只要求 (18)，不必有 $\operatorname{div}(\sigma X)=0$。照旧用共同竖时差，$\sigma$ 紧支。

**定理 12。** 对每个 $L>0$，
$$
\limsup_{r\downarrow0}
\mu_\sigma\{D(r,x)\le L\sqrt r\}
\ \le\ \tfrac14 L^2\,\mathfrak k(\sigma).
\tag{28}
$$
因而 $\mathfrak k=0$ 时，$D/\sqrt r$ 在该测度下依测度趋于正无穷。一般在 $m_\sigma>0$ 时，
$$
\liminf_{r\to0}
\frac{\big(\operatorname*{ess\,sup}_{\sigma\ne0}D(r,\cdot)\big)^2}{r}
\ge 4m_\sigma/\mathfrak k(\sigma)
$$
（零分母取无穷）。§11 的平坦检验达到此常数。与 (25) 合用时，注意一侧是下确界，一侧是上确界。

证明。令 $s>0$ 小，取有限目标稠密化如 §7。对所有充分大 $j$，$d_j=b$ 的图 $u_j(b,x)$ 在所有 $0<b\le s$ 上真实存在，$\sup u_j\le C s$。这是因为在 $f(x)-Cs$ 处，可先沿竖线走一段长度大于 $s$ 的类时线并停在图内，再用有限覆盖和目标稠密性；$C$ 由紧支附近的统一锥界决定。对 $b\downarrow0$，$u_j(0+,x)$ 存在，随 $j\to\infty$ 一致趋零，理由相同。可在多个流盒上用同一组目标。

对每个这样的 $j$，将 (20) 在 $x$ 上拼接，$\lambda=J_u u_{j,b}^2$ 对几乎每个 $b$ 成立。取 $v_j=\sqrt{u_j}$，于是
$$
4\int \sigma^2\big(J_{u_j}|\partial_b v_j|^2+
 A(u_j)[\nabla v_j,\nabla v_j]\big)\,dx
=\mathfrak k+o_s(1),
\tag{29}
$$
对几乎处处 $0<b<s$ 和所有这些 $j$ 一致。先吸收再取极限，如 (10)。由 $J_{u_j}$ 一致趋于 $J(0)$，在 $L^2(\mu_\sigma)$ 中从 $0+$ 到 $s$ 积分得
$$
\|\sqrt{u_j(s)}\|_{L^2(\mu_\sigma)}
\le \|\sqrt{u_j(0+)}\|_{L^2(\mu_\sigma)}
+\frac{s}{2}\sqrt{\mathfrak k+o_s(1)} .
$$
若 $D(r,x)\le s$，则 $d_j(f(x)-r,x)\le s$，故 $u_j(s,x)\ge r$。先令 $j\to\infty$，再取 $s=L\sqrt r\to0$ 即得 (28)。此证明不必假设整个未来时距函数连续或取到最大值。

## 13　一张任意局部图上的时距下界

紧支不变权在小图内通常不存在。下面移除这一要求，仍然可以在单张任意图上工作。全节取 $Z=M$。$U\Subset D$ 是任意相对紧开集。

**定理 13。** 对原图，不要求存在零方向时空坐标或围绕生成元的全局管。

1. 若 (18) 在本图成立，局部权 $\sigma$ 不必有紧支，则对每个固定 $L>0$
$$
\int_{U\cap\{D(r,\cdot)\le Lr^{2/3}\}}\sigma^2 dx\longrightarrow0.
\tag{30}
$$
2. 若再有 $\mathcal K_\sigma$ 的负部受局部有限测度控制，则有更强的
$$
\limsup_{r\downarrow0}\int_{U\cap\{D(r,\cdot)\le L\sqrt r\}}\sigma^2 dx
\le C_U L^2 .
\tag{31}
$$
例如若有一列 $r\downarrow0$ 使 $\int_{U'}\sigma^2 (G(r)[\nu,\nu])_+/r$ 在任一内区 $U'$ 一致有界，则 (24) 实际给出 $\mathcal K_\sigma$ 为测度。这里 $\sigma$ 无须是全片定义的权。
3. 对任意满足 (1) 的可测回归集 $E$（实只需零性与 $F=1$ 无散），则
$$
\left|E\cap U\cap\{D(r,\cdot)\le Lr^{3/4}\}\right|\longrightarrow0.
\tag{32}
$$
特别不要求 $\mathbf1_E$ 的任何正则性。

### 13.1　平移对数的能量

记 $u=u_j(b,x)$ 为 §12 的真实过去时距图。$\chi\ge0$ 为内盘固定光滑截断，$U$ 附近恒一。$0<\delta\ll1$ 固定，写
$$
{\cal E}=\int \chi^2\sigma^2\frac{|\nabla u|^2+u_b^2}{u+\delta}\,dx,\qquad
Y=\|\chi\sigma\sqrt u\|_2 .
$$
本节 $\nabla$ 指空间梯度。以 $C$ 表与 $b,j,\delta$ 无关的常数。在 $0<b\le s$ 而 $j$ 充分大时，$u\le Cs$，对几乎处处 $b$ 有
$$
{\cal E}\le C(1+Y/\sqrt\delta)
-C_0\left\langle\mathcal K_\sigma,
               \chi^2\frac{u}{u+\delta}\right\rangle
\tag{33}
$$
其中 $C_0>0$。为证此式，在 (21) 用
$$
\chi^2\frac{(u-w)_+}{u+\delta}
$$
作延拓测试。关于 $u$ 的导数核由原来的 $w/u^2$ 改为 $(w+\delta)/(u+\delta)^2$，绝对值至多 $1/(u+\delta)$，对 $0<w<u$ 的平方积分至多 $1/(u+\delta)$。故 (21) 的所有余项按原证明至多 $o_s(1)(1+\sqrt{\cal E})$。同时
$$
2\int\chi^2\sigma^2 X\cdot\frac{\nabla u}{u+\delta}
=-2\int \sigma^2 X\cdot\nabla(\chi^2)\log(1+u/\delta)
\le C Y/\sqrt\delta
$$
由 (18) 及 $\log(1+y)\le C\sqrt y$。代入时距图的 $\lambda_u=J_u u_b^2$，吸收即为 (33)。

若 $\mathcal K_\sigma$ 的负部受局部有限测度控制，则 (33) 右端的迹项有常数上界。一般情形需注意这里的能量只有 $\sigma^2$ 权，不能把测试函数的无权导数交由该能量估计。为此在 (19) 先取
$$
z_*=2G^{bc}(0)\,\sigma\nu_c\,\mathcal Q_{tb}\in\mathcal D_*,
$$
其存在性仍由命题 8.1。令 $a=\chi^2u/(u+\delta)$，按引理 4.1 有 $\langle\mathcal K_\sigma,a\rangle=\langle z_*,\sigma a\rangle$。则
$$
\|\sigma a\|_{H^{1/2}}
\le C\delta^{-1/3}+C\delta^{-1/6}\sqrt{\mathcal E}.
\tag{34}
$$
事实上局部延拓、截断后，$\|\nabla a\|_\infty\le C/\delta$，$\|\sigma\nabla a\|_2\le C(1+\sqrt{\mathcal E/\delta})$。在 $|h|<H$ 上，
$$
\begin{split}
\|\Delta_h(\sigma a)\|_2^2\le C\|\Delta_h\sigma\|_2^2
+C|h|^2\|\sigma\nabla a\|_2^2
+C\delta^{-2}|h|^2\int_0^1\|\Delta_{th}\sigma\|_2^2dt .
\end{split}
$$
把 $a$ 差分写成线段积分，再加减积分点的 $\sigma$ 即得。乘 $|h|^{-4}dh$ 积分，上界为 $C(1+H\|\sigma\nabla a\|_2^2+\delta^{-2}H^2)$，最后一项用分数差商换元。大步长部分只需 $C/H$，取 $H=\delta^{2/3}$ 得 (34)。

因 $z_*$ 固定，$L^1$ 部分有常数上界，$H^{-1/2}$ 部分可由光滑函数逼近。对任意 $\epsilon>0$，迹项绝对值至多 $C_\epsilon+\epsilon(\delta^{-1/3}+\delta^{-1/6}\sqrt{{\cal E}})$。用 Young 吸收进 (33)，得
$$
{\cal E}\le C(1+Y/\sqrt\delta)+o(\delta^{-1/3}).
\tag{35}
$$

若只知 (1)，取 $\sigma=1_E$，直接由时距图归一式、同一个对数分部，
$$
{\cal E}\le C(1+Y/\sqrt\delta)
+C\int\frac{\chi^2 1_E}{u+\delta}|G(u)-G(0)|\,dx
\le C(1+Y/\sqrt\delta)+o_s(1)\delta^{-1/2},
$$
用了 $\sqrt u/(u+\delta)\le C/\sqrt\delta$ 和竖直平方可积性。这个版本不需要真空迹引理。

### 13.2　闭合时间尺度

以 $Y_*$ 记 $Y$ 在 $0<b\le s$ 的上确界。对 $\chi\sigma\sqrt{u+\delta}$ 从 $0+$ 到 $b$ 用时间导数的 $L^2_x$ 范数估计，平方得
$$
Y_*^2\le C\delta +o_j(1)+C s^2\left(1+Y_*/\sqrt\delta+\mathrm{err}\right),
$$
其中三种情况的 $\mathrm{err}$ 分别是 $o(\delta^{-1/3})$、$0$、$o_s(1)\delta^{-1/2}$。交叉项可改为 $Y_*^2/2+C s^4/\delta$。在 $D(r,x)\le s$ 时仍用 $u_j(s,x)\ge r$，令 $j\to\infty$。第二种情形取 $\delta=s^2$ 即得 (31)。第一、三种依次取 $\delta=\epsilon s^{3/2}$、$\delta=\epsilon s^{4/3}$，先 $s\to0$ 再 $\epsilon\to0$，分别得 (30)、(32)。证毕。

若单有 $G(r)[\nu,\nu]\le0$ 的子列及 (18)，则由 (24) 得非正迹测度，故也有 (31)。后者是测度估计，不宣称存在固定 $\epsilon>0$ 给出逐点 $D(r,x)\ge\epsilon\sqrt r$。

## 14　不可数同过去纤维的定量绕行

前节的 $d_M$ 允许一条长曲线逃往别处，不一定回到当前竖线。本节直接把目标放在当前竖线上，得到一般回归片的逐点绕行。关键是 (1) 对任意标签分解均成立，且无正则性的 §13 估计可以在各块求和而不付块数。

**定理 14。** 对任意满足 (1) 的 $E$，令
$$
y_r(x)=(f(x)-r,x),\qquad
D_{\rm ret}(r,x)=\lim_{\epsilon\downarrow0}d_M(y_r(x),y_\epsilon(x))
                =\sup_{z\in P_x}d_M(y_r(x),z).
$$
这里 $d_M(p,q)$ 表两点时距，区别于前节的单点未来时距。对任一内盘 $U$，有
$$
\lim_{r\downarrow0}
\big|\{x\in E\cap U:D_{\rm ret}(r,x)\le L r^{3/4}\}\big|=0
\quad(L<\infty).
\tag{36}
$$
而且对几乎每个 $x\in E$，每个 $\epsilon>0$，
$$
D_{\rm ret}(r,x)/r^{3/4+\epsilon}\longrightarrow\infty .
\tag{37}
$$
因而对这些 $x$ 的**所有充分小深度**，都可从该深度出发沿一条类时曲线离开给定图卡，再回到同一根竖线，且可取得 (37) 所示量级的固有长。只需原图的 $C^0\cap W^{1,2}$ 和 (1)，不另假设非退化、无穷固有时或任何封闭轨。这与只能交替逼近两点的纯时序结论有所不同。

### 14.1　有限分块估计

先任取有限 Borel 标签分块 $E=\coprod_\ell E_\ell$，令
$$
P_\ell^*=\bigcup_{x\in E_\ell}P_x,\qquad
d_\ell(y)=\sup_{z\in P_\ell^*}d_M(y,z).
$$
每块有 $\operatorname{div}(1_{E_\ell}X)=0$。固定 $s>0$ 小，取 $R=C s$，使 $d_\ell(y_R(x))>2s$ 对 $x\in E_\ell$ 成立，由竖直类时线及 $P_x\subset P_\ell^*$ 可统一保证。对 $P_\ell^*$ 的递增有限目标族作 §9 的截短图 $u_\ell(b,x)\le R$，$0<b<s$，截短只为使其在整个底盘可用。若有目标逼近的下标 $j$，以下暂略。每个真实图的斜率有统一界；截短区域 $\nabla u_\ell=u_{\ell,b}=0$。固定 $s$，于 $E_\ell$ 上截短区域随 $j$ 在足够大时逐点消失，一并有 $u_\ell(0+,x)\to0$，因 $P_x$ 含该竖线上的一切内点。

记 $x\in E_\ell$ 时 $U_b(x)=u_\ell(b,x)$，在此段下标 $b$ 表水平，空间导数均在各块使用整盘的 $u_\ell$ 导数。令
$$
Y_b=\|1_E\chi\sqrt{U_b}\|_2,\qquad
N_\delta=\sqrt\delta\int_{\operatorname{supp}\chi\cap E}
\sup_{0<w<w_0}\frac{|G(w,x)-G(0,x)|}{w+\delta}\,dx
$$
其中 $w_0$ 固定小，$G(w,x)$ 用 §8 原图记号。

逐块用 §13.1 最后一个估计，再在吸收**之前**求和，得
$$
\sum_\ell\int_{E_\ell}\chi^2
\frac{|\nabla u_\ell|^2+u_{\ell,b}^2}{u_\ell+\delta}dx
\le C\left(1+Y_b/\sqrt\delta+N_\delta/\sqrt\delta\right).
$$
在截短处只须用左边为零、$X\cdot\nabla u_\ell=0$，故归一仍给同一上界。分部中的低阶项按不交集相加，Cauchy–Schwarz 后为单个 $C Y_b/\sqrt\delta$。这一步不用 $P_\ell^*$ 正则或内盘被分成开块。第 13.2 节的时间闭合和 $j\to\infty$ 给
$$
\sum_\ell |E_\ell\cap U\cap\{d_\ell(y_r)\le s\}|
\le \frac C r\left(\delta+s^2+s^4/\delta+s^2N_\delta/\sqrt\delta\right)
\tag{38}
$$
对 $0<r<R$ 成立。这里 $C$ 与标签分块完全无关。

### 14.2　目标随点改变

把分块取成越来越精细的有限分块，使在同一块内对每个固定稠密点 $q_i$，数值
$$
d(q_i,P_x)=\sup_{z\in P_x}d_M(q_i,z)
$$
在截断紧化坐标 $v\mapsto v/(1+v)$ 中振幅趋零。例如对前 $n$ 个数值取二进分箱。它们由标签 Borel 决定，因为目标可限于稠密点中的 $P_x$ 成员。对每个 $x\in E$，若所取第 $n$ 级块为 $\ell_n(x)$，有
$$
\limsup_n d_{\ell_n(x)}(y_{r/2}(x))\le D_{\rm ret}(r,x).
$$
确实，选一个固定 $q_i$ 严格介于 $y_r(x),y_{r/2}(x)$ 之间。左侧不超过该 $q_i$ 对目标并的时距上极限。分箱保证此极限为 $d(q_i,P_x)$，又不超过右侧。这样没有用时距上确界的上半连续性。故若 $D_{\rm ret}(r,x)\le s$，在足够细层其所在块满足 $d_{\ell_n(x)}(y_{r/2}(x))\le2s$。用 Fatou 得 (38) 左边可换为
$$
|E\cap U\cap\{D_{\rm ret}(r,\cdot)\le s\}|
$$
只增大固定常数。首式的 $D_{\rm ret}$ 两种表示相同，是由竖线在 $P_x$ 中共尾及连续时距直接得到的。

### 14.3　几乎处处量化

$N_\delta\to0$，并且沿任意有界重叠的几何尺度 $\sum N_{\delta_n}^2<\infty$。写 $c_k(x)$ 为 $\partial_wG$ 在第 $k$ 个二进环 $2^{-k-1}<w<2^{-k}$ 上的 $L^2(dw)$ 范数。对 $\delta\asymp 2^{-n}$，
$$
\sqrt\delta\sup_w\frac{|G(w,x)-G(0,x)|}{w+\delta}
\le C\sum_k 2^{-|k-n|/2}\, c_k(x)
$$
由每个环上的绝对积分估计（贡献要求该环低端小于 $w$）。离散卷积和空间 Cauchy–Schwarz 即得结论。

取 $\delta=\epsilon r,\ s=Lr^{3/4}$，先令 $r\to0$ 再 $\epsilon\to0$，得到 (36)。实际还有
$$
\lim_{r\downarrow0}
D_{\rm ret}(r,x)\,|\log r|^p/r^{3/4}=+\infty
\quad(p>1/2)
\tag{39}
$$
对几乎所有 $x\in E$。因取 $r=2^{-n},\ \delta=r n^{-a},\ s=Lr^{3/4}n^{-p}$，其中 $1<a<4p-1$。在 (38) 右边，前三项可和，末项由 $\sum n^{a-4p}<\infty$ 和 $N_\delta$ 平方可和亦可和。由 Borel–Cantelli、可数个 $L$ 和 $p$、时距对 $r$ 的单调性得 (39)，进而 (37)。图卡内从同一竖线到该竖线更高点，若始终不出图，则固有长至多 $Cr$，因为 $t$ 是时间坐标。这排除所构造长曲线完全在图内，证明定理。

## 15　定量绕行的末端速度与整族极大线

固定定理 14 的一个好点 $x$，以下 $y_b=y_b(x)$，$P=P_x$，$D(y)=d(y,P)$，$D_b=D(y_b)=D_{\rm ret}(b,x)$。$\omega=-g(\dot\gamma,\partial_t)$ 是类时单位速线相对图卡竖直场的频率。

**引理 15.1。** 对 $p>1/2$ 和任意足够小 $r$，存在 $0<b<a\le r$ 和从 $y_a$ 到 $y_b$ 的极大类时测地段，使首尾两处均有
$$
\omega \ge r^{-1/4}|\log r|^{-p},\qquad
\operatorname{length}\ge r^{3/4}|\log r|^{-p}.
\tag{40}
$$
所得曲线离开图卡再返回。

证明。记右侧频率为 $M$。选 $0<\epsilon<r$ 使 $d(y_r,y_\epsilon)>2Mr$。在 $\epsilon\le b\le a\le r$ 的三角形上最大化 $d(y_a,y_b)-M(a-b)$。最大处在 $b<a$，且值大于 $Mr$。对任意达到极大的测地段，端点变分给时距一个光滑下支撑，其 $a,b$ 导数依次为 $\omega_{\rm start},-\omega_{\rm end}$，由可行的 $a$ 减小及 $b$ 增大方向即得所需速度。纵向时差至多 $r$，故由长度下界知线不能留在图卡。证毕。

**定理 15.2。** 设有 $r_*>0$ 使 $D_{r_*}<\infty$，令 $O=I^+(y_{r_*})\cap P$。对每个 $U\Subset O$ 及预给频率 $N_j\to\infty$，可取有限组终点 $\mathcal Y_j\subset\{y_b:0<b<1/j\}$，对每个 $y\in U$ 选一条从 $y$ 到 $\mathcal Y_j$ 中某点的极大类时测地段 $\gamma_j^y$，长 $l_j(y)$，使

* 所有成员的末端 $\omega\ge N_j$，$l_j(y)\to D(y)$；
* 对几乎每个初点，初速收敛到 $D$ 的近似微分所对应的未来单位向量，故相对任一固定光滑单位场的初速有界；
* 对任意固定 $0<\alpha<1$ 及可测 $A\subset O$，
$$
\left|\{y\in U:\gamma_j^y(\alpha l_j(y))\in A\}\right|_g
\le(1-\alpha)^{-4}|A|_g .
\tag{41}
$$
这里按固有时参数，测度是四维时空体积。几乎每个初点的极限线存在恰至 $D(y)$，其上每一段极大化，且
$$
D(\gamma^y(s))=D(y)-s,\qquad 0<s<D(y).
\tag{42}
$$

任意预定末端频率是对一系列有限线束。极限线的 TIP 只能直接断言包含在 $P$，没有把有限段末端的速度传给极限末端。下述紧性步骤沿用 R2-C §3 和 R2-G 关于时距与体积的比较。

**末端的共同奖励。** 取 $M_j=2N_j$，可令 $N_j\ge1$。先取 $h_j$ 足够小，使 $\bar U\ll y_{h_j}$（指每个起点皆可类时到达）、$h_j<1/j,\ M_jh_j\to0$，并有 $D_{h_j}>3M_jh_j$。这里用 (39)，也用竖线共尾性及紧性。再取 $0<e_j<h_j$ 使 $d(y_{h_j},y_{e_j})>2M_jh_j$。对 $[e_j,h_j]$ 取含端点的充分细有限网格，在每个 $y\in U$ 选取使下式最大的格点 $b$，
$$
d(y,y_b)+M_j b .
$$
由反三角不等式与 $e_j$ 的选择，$h_j$ 不可能入选。把入选点与下一个较大格点比较。对固定 $j$，所论紧端点族严格类时相关，所有极大段在共同紧因果块内，单位速端速度一致有界（此界依赖 $j$）。取统一极短无割末段并移动终点，给时距光滑下支撑，二阶导数有统一上界与下界。故 $0\ge(M_j-\omega_{\rm end})\Delta b-C_j(\Delta b)^2$。网格充分细即得 $\omega_{\rm end}\ge N_j$。所有 $l_j$ 被 $d(y,y_{h_j})$ 与 $D(y)$ 夹住，故逐点趋于 $D(y)$。可按序号处理网格并列，极大段按固定终点的反向指数图在割迹外唯一。割迹零测，选取在完成测度下可测。

**初速。** 在 $O$ 内 $D$ 局部有界且沿未来因果曲线单调不增，故局部 BV（取线性无关的类时方向即可）并几乎处处近似可微。取其近似可微点 $y$。若初速有无界子列，在固定凸正规邻域内沿极大段走到同一较近时间截面，得 $z_j$，可取子列趋于 $z$。用局部时间作参数的测地方程在闭因果方向集上光滑，故 $y$ 到 $z$ 是非零零测地段，$y$ 到 $z_j$ 的固有时趋零。对 $y'$ 在 $y$ 的固定窄过去锥内，由反三角不等式在 $z_j$ 接上末段，
$$
D(y')\ge D(y)+d_{\rm loc}(y',z)\ge D(y)+c|y-y'|^{1/2}.
$$
末式因局部时距平方的光滑延拓在 $y$ 处有非零零向微分，在闭窄类时锥内给线性正下界。此锥有正密度，与近似可微矛盾。于是初速有界。任何收敛子列的极限由同一较近截面给一条严格类时下支撑，准确地说
$$
D(y')\ge D(y)-d_{\rm loc}(y,z)+d_{\rm loc}(y',z)
$$
在 $y$ 附近成立。近似微分等于这个支撑的微分，即对应极限初速的度量对偶。因此全列初速收敛。

**体积和无失时。** 每个选定终点用过去指数极坐标。距终点固有时的径向雅可比有三次根凹性，故径向比例 $1-\alpha$ 的映射雅可比至少 $(1-\alpha)^4$。不同终点对应的像也不重叠。若两段相交，各自的带奖励末段在该交点对同一组目标亦最优，交换末段必仍最优，有折角则可改进。若两终点不同，则两个起点其实都可同价选择这两终点，违背共同的序号优先规则。故终点相同，在固定终点的同一条指数线上径向比例映射又是单射。由此得 (41)。

只须控制所用线段所在区域的体积。令 $y'$ 严格晚于 $y_{r_*}$ 且 $U\subset I^+(y')$，在 $P\cap I^+(y')$ 应用 [R2-G 定理 3](R2-G.md)，时距相对 $y_{r_*}$ 有上界 $D_{r_*}$。这里实际只需 $P\cap I^+(y')$ 体积有限，以下在此子集进行。对固定 $\alpha$，(41) 给几乎每一 $y$ 的插值点有子列留在紧集内，取可数 $\alpha\uparrow1$。因果紧性把初段留在紧块内，测地流连续依赖及初速度收敛保证极限线至少存在至 $\alpha D(y)$。若能存在至 $D(y)$，则末端序列将趋于内点，矛盾。各段的最大性和 (42) 由固定内时刻取极限及反三角不等式得到。证毕。

## 16　把端点快度改成整段积分

对 §15.1 的线，若 $D_{r_*}<\infty$，则 $D_r\to0$，这是因为按反三角不等式 $D_r\ge d(y_r,y_b)+D_b$，固定 $r$ 后让 $b\downarrow0$ 即得。每次绕行的首末图卡段分别有固定正的坐标时宽度，固有时之和却至多 $D_r$。由 Cauchy–Schwarz 及 $\omega\asymp dt/ds$（$s$ 为固有时），每一端都满足
$$
\int_{\rm 该段}\omega^2\,ds\ \ge\ c/D_r\longrightarrow\infty .
$$
此处初端本身也在逃逸，不能直接用作紧初值蓝移。

下述版本使起点和初速留在紧块。固定光滑内点 $o$，对类时单位速测地段定义图内代价
$$
\mathscr B(\gamma)=\int_{\gamma\cap V_0}(dt/ds)^2\,ds
$$
其中 $V_0$ 是所论内角域及一小段竖直高度，多张图取和。该量只计算光滑侧部分。

**定理 16。** 在 §11 的紧支不变权情形，设 $\operatorname{div}(\sigma X)=0$，$m_\sigma>0$，且 $P_x=P$ 对 $\mu_\sigma$ 几乎每个 $x$ 相同。若存在 $o_*\in P$ 满足 $d(o_*,P)<\infty$，则对几乎每个 $o\in P\cap I^+(o_*)$，从 $o$ 出发、初速在某固定紧集内、到所论视界片附近的类时极大测地段上，$\mathscr B$ 无界。终点可取在 $P$ 内的竖线上。这里的紧支是跨图回归后的要求，且同过去要求将在下一节进一步讨论。

证明。首先 (28) 也适用于 $Z=P$，并且 $D(r,x)=D_{\rm ret}(r,x)$ 对 $\mu_\sigma$ 几乎处处成立。为核对，§12 中固定 $s$，先按 §14.1 将有限目标图截短于 $R=C s$。对 $0<b<s$ 全部非真实图区域都包含在 $\{d_j(y_R)\le s\}$，其 $\sigma^2$ 积分在固定 $s$ 下趋零。故 (29) 只多出 $o_j(1)/R$，$u_j(0+)$ 仍在 $\mu_\sigma$ 几乎处处趋零。先对 $j$ 取极限即可。

写 $l=d(o,P)$。选 $o$ 为 §15.2 近似可微的好点。对于所论几乎所有 $x$，
$$
v(r,x)=d(o,y_r(x))\uparrow l,\qquad l-v(r,x)\ge D_{\rm ret}(r,x)
$$
在足够小 $r$ 成立。§15.2 的初速证明只用末点在 $P$ 且时距趋于 $l$，故所有时距充分接近 $l$ 的端点，其全部极大段初速留在一个固定紧集。否则取反例列，照该处窄锥论证矛盾。固定此阈值，取有正 $\mu_\sigma$ 测度的底点集 $F$ 和统一正小 $r_0$，使 $x\in F,\ 0<r<r_0$ 均可使用阈值。

若这些极大段上 $\mathscr B$ 一致有界，则
$$
\int_F\int_0^{r_0} |v_r|^2\,dr\,d\mu_\sigma<\infty.
$$
确实，在 $o$ 的单位类时极坐标中积分，割迹外 $-v_r=\omega\asymp dt/ds$，雅可比至多 $s^3$，其中 $s\le l$，初始方向双曲体积有限。对每个方向取入选端点时刻的上确界，用单调极限即可，不必端点集含满初段。但由竖线绝对连续性随之
$$
\int_F |l-v(r,x)|^2\,d\mu_\sigma=o(r).
$$
取 $L>0$ 充分小，使 $L^2\mathfrak k/4<\mu_\sigma(F)$，上式和反三角不等式同 (28) 矛盾。证毕。

该结论用的是单位类时极大段，尚未把它当作沿固定频率初波的实际放大。即使方向在 $o$ 预紧，沿无穷多趋向界面段的曲率和可允许束宽仍未控制。

## 17　用单个时距迹替换同一过去

还可在定理 16 中允许不可数个不同的 $P_x$。以下给出对终端时距的一个足够条件，它不需要这些过去集的内部结构相同。

**定理 17。** 取紧支权 $\sigma$ 如 §12。设固定 $o$ 严格早于整个支集上一张共同的内竖切片（或此条件在支集的某个相对邻域成立），且
$$
T(x)=d(o,P_x)
$$
在 $\mu_\sigma$ 的闭支集上逐点与一个局部 Lipschitz 函数相等。假设 $X\cdot DT=0$ 在 $\{\sigma\ne0\}$ 上几乎处处；若 $\sigma^2$ 是 (1) 的标签权，则这由 (1) 对截断的 $T$ 和常数应用、再用乘法法则即得。此时
$$
\limsup_{r\downarrow0}
\mu_\sigma\{T(x)-d(o,y_r(x))\le L\sqrt r\}
\le L^2\mathfrak k(\sigma)/4 .
\tag{43}
$$
因而在任意正 $\mu_\sigma$ 测度的子片，$d(o,\cdot)$ 在其上竖线的并上竖导数不平方可积。若子片上时距充分靠近终值的极大段初速可限于紧集，定理 16 的蓝移积分结论也成立。对个别 $o$ 不把最后的初速条件当作自动成立。

证明。令 $v(w,x)=d(o,y_w(x))$。反解
$$
v(u(s,x),x)=T(x)-s .
$$
在权非零处，$-v_w$ 有一致正下界且 $v\to T$，故 $u\le Cs$。在整个内邻域将反解截在 $[\epsilon,C's]$，无解的部分按单调性取相应端值，$C'$ 大于上述常数。每张截短图是 Lipschitz，因 $-v_w\ge c$、$|\nabla_xv|\le C|v_w|$ 和 $T$ 的 Lipschitz 性，斜率统一有界。先固定 $s$ 再令 $\epsilon\downarrow0$ 时，权非零处几乎处处最终不用截短。

在真实图区域，对几乎每个 $s$，
$$
u_s=1/(-v_w),\qquad
\nabla_xv=DT+(-v_w)Du .
$$
因此
$$
\lambda_u+A(u)[Du,Du]
=J_u u_s^2+A(u)[Du+u_s DT,Du+u_s DT]
-2u_s B_u\cdot DT .
$$
$B_u$ 在末项可换成 $B_u-X$。由竖线差分和 $DT$ 有界，配 $\sigma^2/u$ 后误差至多 $o_s(1)\|\sigma u_s/\sqrt u\|_2$。因为 $DT$ 有界，两个正项控制 $u_s^2+|Du|^2$。

这里必须避开下截断贡献。对固定 $s$，由 $v(\epsilon,\cdot)\uparrow T$ 在权的紧支上逐点成立和 $T$ 的连续性，Dini 给一致收敛。因此选小 $\epsilon$ 后下截断在支集上完全不活动。只要求 $T$ 几乎处处有 Lipschitz 代表元，不能直接用这一步。

将上式代入 (20) 并拼接得
$$
4\int\sigma^2 J(0)|\partial_s\sqrt u|^2dx
\le\mathfrak k+o_s(1).
$$
可逐个避开零的紧 $s$ 区间作双 Lipschitz 换元，故时间导数应用合法。和 §12 同样积分至 $s$，$\int \sigma^2 J(0)u(s)\le s^2(\mathfrak k+o(1))/4$。在 $T-v(r,\cdot)\le s$ 处有 $u(s)\ge r$，于是 (43) 成立。其余结论的体积分证法同定理 16。

## 18　完全可测情形的统一初速线束

不用紧支不变权时，定理 14 给出较高矩的必要发散，仍可使初速处于固定紧集。这里不假定各点过去集相同。记 $d\omega_o$ 为 $o$ 处未来单位双曲面的体积，$\gamma_{o,V}$ 为从 $o$ 以 $V$ 出发的单位速测地线。

**定理 18。** 设满足 (1) 的 $E$ 中有正测集满足某个竖线深度后 $D_{\rm ret}<\infty$。则存在光滑侧非空开集 $O$，使对几乎每个 $o\in O$，存在有界的单位速初向集合 $B_o$、有限 $C_o$，下列量在测度 $d\omega_o(V)\,ds$ 下甚至不属于弱 $L^4$：
$$
\mathbf1_{\{V\in B_o,\ 0<s<C_o,\ \gamma_{o,V}|_{[0,s]}\ {\rm 极大}\}}
\,\mathbf1_{\{\gamma_{o,V}(s)\in V_0\}}
\left|\frac{dt}{ds}\right| .
\tag{44}
$$
只计测地线实际存在的参数。$V_0$ 可取同一小图卡内任意固定薄的上部，甚至再要求末点属于所取回归集上方的竖线并。特别地此线束上的 $\int |dt/ds|^4ds$ 对角初向的积分无穷。

证明。先取同一 $r_*>0$、$C<\infty$ 和正测底集 $F$，在其上 $D_{\rm ret}(r_*,x)\le C$。再取小开集 $O$ 与较小 $F$，使 $y_{r_*}(x)\ll O\ll y_{r_*/2}(x)$，方法是在该片密度点取竖线上中间小块再用开性。于是 $v(o,r,x)=d_M(o,y_r(x))$ 对 $r<r_*/2$ 统一有正下界，且增向有限的 $T(o,x)=d(o,P_x)\le C$。

对每个 $x\in F$，$o\mapsto T(o,x)$ 在 $O$ 局部 BV，故几乎处处近似可微。可用 Fubini，因为 $T$ 为可测的端点时距极限，近似微分可用坐标球上 $L^1$ 一阶展开或可数测试刻画。由 §15.2 的近似微分论证，对几乎每个 $o$，几乎每个 $x$ 的所有充分小 $r$，到 $y_r(x)$ 的类时极大段初速留在一个紧集。固定这样的 $o$。取更小正测集 $F'$，使初速和阈值 $r_0$ 在其上统一。具体可只要求 $0<r<r_0$ 的几乎每个 $r$ 满足该界，割迹外初速可测，阈值分组于是可测。

若 (44) 属于弱 $L^4$，由时样极坐标的径向雅可比上界 $s^3$，割迹以外 $|v_r|$ 在 $(0,r_0)\times F'$ 亦属弱 $L^4$。这给出
$$
\int_{F'}\int_0^r|v_w|dw\,dx\le C_o' r^{3/4}.
$$

左边按竖线积分等于 $\int_{F'}(T-v(o,r,x))dx$，由反三角不等式至少是 $\int_{F'}D_{\rm ret}(r,x)dx$。这与 (36) 矛盾，证毕。

若定理 17 的时距迹和初速假设成立，则同一推前论证加 (43) 给线束上二次矩本身发散。一般不能把 (44) 的四次矩发散直接换成二次矩，也不能把尖峰上的单位类时速度等同于紧初值能量归一的光线频率。

## 19　闭一形式计绕行的端点约束

这里回到 [R1-L §2.2](R1-L.md) 的局部回归。只要有该节的局部可分离条件，就能直接在**从紧块正规化出的整条测地线**上得到随绕行次数增长的积分。并可强制真正的零测地线，不预设某个覆盖空间中存在另一张初值。

### 19.1　记号

设 $P$ 是同图卡内两根竖线的共同 TIP，有一个严格靠下的顶点，沿其竖线记 $y_b$。取光滑形式 $\alpha$，使

* 在 $P$ 内全局时间 $\tau>\tau_0$ 的部分，$d\alpha=0$。$\alpha$ 对未来因果向量非负，且在 $y_b$ 的尾部邻域为零。
* $\alpha$ 支于固定图卡 $V_0$ 内，$0\le\alpha(V)\le C dt(V)$ 对其内未来因果向量成立。
* 沿某条在 $P$ 内向未来且与 $y_b$ 共尾的类时曲线，$\int\alpha=\infty$。

R1-L 的条件 (5) 及交替曲线正给这种形式，取支集时间窗严格高于所选竖线的顶点。这里 $\tau$ 是任一光滑 Cauchy 时间。以下不要求在早期 $\alpha$ 闭，也无须它在所选初始位置消失。

**观测。** 从任一晚期固定点 $z\in P$ 到某个 $y_b$ 的未来因果线都留在闭性区域。若足点可在一个紧类空小盘 $S$ 内变动，在 $S$ 上取 $\alpha$ 的局部原函数 $A$，则
$$
W(\eta)=A(\eta(0))+\int_\eta\alpha
\tag{45}
$$
在终点固定、起点留在 $S$ 的端点变分下局部不变。终点在尾竖线上移动时仍成立。若起点固定，则可直接省略 $A$。

在 §§19–22 的零线上，统一写 $\omega=dt/ds$，$s$ 为仿射参数。它与 $-g(k,\partial_t)$ 一致可比，末端需要精确的一阶变分时均用后者。

在一个固定紧因果块中，上述不变性对足够靠近的统一收敛的因果线同样成立。可按 Cauchy 时间参数化，有限个小球覆盖一条线的图像，各球内用原函数，交叠处常数相消。特别 $W$ 在这样的路径空间上连续。对任意给定早于尾部的晚期起点及 $n$，有以该点出发、到足够晚的 $y_b$、满足 $W\ge n$ 的类时线；任何一条在 $P$ 中的既有类时段均可在后面接上这种绕行。

### 19.2　单位法线版

**定理 19。** 若某晚期 $z_*\in P$ 的 $d(z_*,P)$ 有限，则光滑区有固定紧类空小盘 $S$，使得对每个大 $n$ 有从其内部以未来单位法线出发的类时测地线，至某个 $y_{b_n}$，$b_n\to0$，满足
$$
\int_{\gamma_n\cap V_0}\left(\frac{dt}{ds}\right)^2ds\ge c n^2 .
\tag{46}
$$
各段固有长在一致正上下界内，终点前无相对 $S$ 的焦点。这里允许整个测地段在 $M$ 中不全局极大，而在闭形式选出的路径类中极大。初始法线族在一个紧块内，端点频率的单次尖峰并非 (46) 的依据。

证明。写 $D(y)=d(y,P)$，在 $O=I^+(z_*)\cap P$ 的近似可微点有未来单位类时梯度，这是 §15.2 近似微分的论证对任意趋近 $D(y)$ 的共尾目标列的应用，不依赖 §14。实际上 $D$ 在这些点有通常的全微分。因固定窄类时锥上的单调性可将任一小增量点 $q$ 的值夹在其两侧各一个正常点的值之间。具体取距离 $q$ 至多 $\epsilon|q-y|$ 的小球内严格早于与晚于 $q$ 的两个子球，每个体积至少 $c_\epsilon|q-y|^4$。两子球都可选满足近似展开至误差 $\epsilon|q-y|$ 的点。故线性展开在 $q$ 处的误差至多 $C\epsilon |q-y|$，再令 $\epsilon\to0$ 即得。

取一个这样的 $y$，正规坐标使微分为 $-dt'$。以充分小 $\rho$ 取类空盘
$$
S=\{t'=|x'|^2/(4\rho),\ |x'|\le\rho\}\Subset O.
$$
则 $\sup_{\partial S}D<D(y)$。对 $n$，先取从 $y$ 到 $P$ 的长度充分接近 $D(y)$ 的类时段，再接附加绕行，使 $W\ge n$ 且终点 $y_{b_n}$ 充分晚。最大化从 $S$ 至此固定终点、$W\ge n$ 的因果线长度。由因果紧性、(45) 的连续性及长度上半连续性可取到。达到最大者的初点在盘内部，因边界起点达不到上述长度。

每个局部变分保持约束，故得到正长度的类时测地段。初端自由变分给单位法线初速，相对焦点之后的指标变分会改进长度，故终点以前无焦点。其长不超过 $d(z_*,P)$。由 $\int_{\gamma_n\cap V_0}dt\ge (n-\sup_S|A|)/C$，Cauchy–Schwarz 立得 (46)。证毕。

### 19.3　真正的零线与初端平移

**定理 20。** 在 §19.1 的条件下，即使没有有限时距，对任意晚期点 $z\in P$ 和任意大 $n$，存在从 $z$ 到尾竖线的未来零测地线，满足 $\int\alpha\ge n$，且终点前无共轭点。若 $z=z(\tau')$ 在 $P$ 内一个固定紧的未来单位速类时小段上移动，将每根线的仿射初速 $k$ 按 $-g(k,\dot z)=1$ 归一，则可使末端 $-g(k,\partial_t)$ 随 $n$ 趋于无穷（初点可依 $n$ 选取）。

证明。固定 $z$，取路径类 $\{\int\alpha\ge n\}$ 中到尾竖线的最早到达点，记图时 $t=T_n(z)$。存在性由前述接线与紧性。对初点小段上的所有 $z$，$T_n$ 一致趋于竖线顶时，因为至任一固定内点的紧因果块上 $\int\alpha$ 有界。每个早到段在足够小局部变分内都是边界段，否则可改成同类严格类时线，终点即可提前。因此它是无内共轭点的零测地段。

$T_n(z(\tau'))$ 单调非减，因为可以从较早点沿初始类时段接上后面的线，增加非负积分。在任意可微点及任意选取的早到段，若初点提前 $h>0$，可沿该段作分段短零线的光滑变分，使到达时提前
$$
h/\omega_{\rm end}+o(h),\qquad\omega_{\rm end}=-g(k,\partial_t)|_{\rm end}.
$$
具体取沿线有限个小凸邻域及过分点的短类时横线，逐段以终点时刻解零分离方程；沿每段一阶变分给初末频率比，连续仿射速度使中间因子相消。新段与原段之积分差正是从提前点到原初点的 $\alpha$ 积分，故新段仍可用。于是 $dT_n/d\tau'\ge1/\omega_{\rm end}$。单调函数导数积分至多是总变差，后者趋零。取导数最小量级的可微点即得结论。证毕。

零线上的 $\int dt$ 仍至少 $cn$，所以若仿射长度为 $s_n$，有 $\int_{\gamma_n\cap V_0}\omega^2 ds\ge c n^2/s_n$。这里尚未控制 $s_n$。单端点频率的发散不足以推出积分发散。

### 19.4　晚期陷俘面

若在 L1 型来源中另有以下可检验条件，仿射长度问题可处理。令 $S$ 为一个紧无边的光滑类空二面，$\tau>\tau_0$，$S\cap P\ne\varnothing$。假定 $\alpha|_{S\cap P}$ 有光滑原函数 $A$，有一致上界。它在交集上恒零，或整个 $S\subset P$ 且 $S$ 为球面时都满足相应原函数条件。$S$ 可取自逃逸面列中的一个，但须另核原函数条件。两支未来零膨胀均非正，以固定光滑单位类时场 $T$ 归一化 $-g(k,T)=1$。

**定理 21。** 至少有以下一种结果。

1. 存在从 $S$ 垂直发出的真零测地段，初端在紧集、归一固定，且 $\int_{\gamma\cap V_0}\omega^2 ds$ 可以任意大。
2. 存在从 $S\cap P$ 垂直发出的未来不可延的零测地线（仿射长度未必无穷），整条在 $\overline P\cap M$，无相对 $S$ 焦点，沿它的两维光学形算子恒为零，屏幕潮汐矩阵也恒为零。

为了使第二项的起点确属 $P$，此处先假设 $S\subset P$。若只知 $S\cap P\ne\varnothing$，第二项的起点也只能保证在 $\overline P\cap M$。若初膨胀在 $S$ 两支均严格负，则只有第一项，且对任意大 $n$ 可使积分至少 $c n^2$。

证明。对每个充分大 $n$，以 (45) 和 $W\ge n$ 选从 $S$ 至尾竖线的最早到达段。任何因果相关的初点都在 $S\cap P$ 且对固定终点留在其中的紧子集，故变分和紧性均可用。与 §19.3 同理，所得段必为零，初端必正交于 $S$，并在终点以前无相对焦点，否则任一可行的小变形使同类连接严格类时。由 $\sup A<\infty$，每段 $\int_{\gamma_n\cap V_0}dt\ge c n$。记其仿射长度为 $L_n$。若有统一有界子列，即由 Cauchy–Schwarz 得第一项。初膨胀严格负时 $L_n\le2/\min|\theta_0|$。

若 $L_n\to\infty$，初始单位归一的法向量可取收敛子列。沿极限初值的零线，在每个实际存在的有限紧段上，测地流及相对 $S$ 的 Jacobi 矩阵收敛。初始膨胀非正，Raychaudhuri 给
$$
-\frac{2}{L_n-s}\le \theta_n(s)\le0
\qquad(0\le s<L_n).
$$
因而有限紧段上的面积比趋于一，极限无焦，且膨胀处处为零。真空 Raychaudhuri 给剪切恒零，再由光学矩阵 Riccati 方程得潮汐矩阵恒零。由于原段都在 $P$ 内，取极限得位置断言。不能仅因 $L_n\to\infty$ 就宣称极限在全部仿射参数上存在。证毕。

所以只要每个候选法向有严格负初膨胀、非零初剪切或在其光滑存在段某处有非零屏幕潮汐矩阵，就得第一项。极限情形的判定只需在 $M$ 内，不在弱延拓侧读取曲率。

## 20　现有结果的边界与依赖

* 原图上无适配管的结果，§1 去掉 L1 的权，§2 在可测片给图梯度加权四分之一阶差商，在整片给半阶与 VMO。§§3–6 用内部 Ricci 平方型散度恢复带密度的表面引力迹及任意割面的对数能量。§§7–10 以过去距离的正对数测试处理仍有未来剩余固有时的片，含临界半阶权的版本。§§11–13 给出时距的量级律。正则权的存在仍是那些命题各自的条件。
* 只用 L1 类型完全可测回归，§14、§15、§18 得定量绕行、末端速度、无失时和归一线束四次矩的结果。后一线束结果限于有限时距的回归集。§§16–17 在另有支撑与时距条件时可得二次矩发散。§19 的闭一形式机制处理另一类回归，用端点约束强制任意多次绕行，特别定理 21 得有条件的**真正零线**二次量与潮汐平坦二择。
* 直接用到 R1-L §§1–2 的标签、回归及局部形式构造，R2-G §§1–2 的双侧面积比较和体积上界，R2-C §3 的体积紧性思路。各处已分明列出。本文不对外推优先权作判断，也未独立验完全部组稿。本文的法向迹、对数能量、标签重排和末端类选择是在本轮推导的候选。

**相关文献边界。** 另核到 D’Ambrosio [Timelike convergence excludes degenerate compact Cauchy horizons](https://hexagonmath.org/pdf/2612.06009v1#page=1) 的定理 1.1 与 §2。其假设为光滑时空的紧生成 Cauchy 视界，采用面积与体积比较及邻近无穷时长曲线。这里没有把任意正测度的局部回归视界当成该定理的紧生成视界。只核其陈述及该处采用的基本条件，未审阅全文证明。

**首个实质缺口。** 一般图上的同过去回归未必给出正则不变标签，L1 的面积消失族也不自动覆盖所有回归点。即便已有 L1 型无散及零性，表面引力的分布迹和 (9) 仍没有给出无剪切；缺乏把轨道上的强蓝移与低正则局部测地带的能量、尤其与可控频率真实真空扰动相连的估计。定理 19–21 另需晚段闭性和相应初始面条件。本稿既未得到标准 X 下泛型不可延拓，也没有非贫乏反例。

## 21　零线积分对真实标量波的后果

**推论 22。** 若定理 21 的第一项成立，或者直接有同样的零线族、初始射线相空间在一个紧块内、在固定 $V_0$ 内 $\int \omega^2 ds$ 无界，则在一个固定光滑类空 Cauchy 面上存在某个相对紧开球 $B$，在
$$
H^1_0(B)\times L^2(B)
$$
零延数据中，剩余集的真实标量波在 $V_0$ 内没有平方可积的一阶导数。$B$ 可围绕某一固定初足任取充分小。这个推论只是定理 21 的一种确定应用，进入波方程所用的是已知高斯束论证，与旧组 J.md、D.md 的积分机制相同。

证明。取在紧初始集以前的 Cauchy 面，将各零线向过去延至该面。中间紧因果块内传播给固定归一的初足及初向量预紧，初频率一致有正上下界，因为归一初端在紧集。取子列使初足收敛。对每个有限测地段，可取其在 $V_0$ 中的有限个紧子段，使 $\int\omega^2 ds$ 仍至少为目标量的一半。用 [Sbierski，定理 2.36、2.44 及其证明](https://arxiv.org/pdf/1311.2477#page=19) 的高斯束和真实波替代；光滑整体双曲性、仿射零线和初始 Cauchy 面正是其条件。每一次只在有限 Cauchy 时间内用能量估计，紧初始支集的有限时间传播落在紧集，常数允许依赖段，不要求整列统一。

这里补出由切片到四维积分的换算。令 $N$ 为光滑未来单位类时场，$m$ 为 $\tau$ 切片的未来单位法线，$a$ 为相应 lapse。取零束的归一使初始 $N$ 能量趋于初足的 $-g(N,k)$，$k=\dot\gamma$。对任一光滑紧支测试张量 $F$，高频极限为
$$
\int F^{ij} T_{ij}[u_\lambda]\,dV_g
\longrightarrow
\int_\gamma F^{ij} k_i k_j\,ds .
\tag{47}
$$
具体地，对复束用 Hermite 应力。束的横向虚 Hessian 正定，主次项以横向变量放大 $\sqrt\lambda$ 后由高斯控制。相位梯度在中心是实的 $k^\flat$ 且为零向，故应力在每片集中为纯 $k_i k_j$ 型。配 $N\otimes m$ 的切片积分趋于 $-g(N,k)$，所以切片系数恰为 $1/(-g(m,k))$。利用 $dV_g=a\,d\tau\,dA$ 及 $d\tau/ds=-g(m,k)/a$ 得 (47)。上述极限只取在单条固定的有限测地段上。真实波与束在其间逐片能量范数的差一致趋于零，故 (47) 也对相同初值的真实波成立。

取 $F=\xi\partial_t\otimes\partial_t$，其中 $0\le\xi\le1$ 在上述紧子段上为一、紧支于 $V_0\cap M$ 及有限 Cauchy 时间带。因 $\partial_t$ 一致深入类时锥，$-g(\partial_t,k)\asymp dt(k)$，且 $T_{tt}$ 受图内欧氏一阶导平方控制。束在初始面上的支集可按需要缩到 $B$ 内，故实部或虚部给初能量有界而图内导数平方积分任意大的例。对 $V_0\cap M$ 取紧穷竭，在每个紧块上初值到局部 $L^2$ 一阶导的算子均有界，算子范数列无界。由一致有界原理的 Baire 形式得论断。证毕。

这一步只给固定背景上、固定图中的标量波能量拓扑结论。高斯束的频率可依赖整条有限段，不能推出光滑拓扑或爱因斯坦约束流形上的同类结论。

## 22　正测度回归时用末段换序排除无穷仿射长度的干扰

单端的频率结论对一根线不够。但若 §19.1 的设置在一族顶点成立，**只需正三维测度**，便可以在末段用四维体积排除所有射线的积分都一致有界。这里不要求这些顶点有同一过去。

**定理 23。** 设有正三维测度的 Borel 底点集 $E$。对 $x\in E$ 的 $P_x$ 能使用 §19.1 的同一 $\alpha,\tau_0,V_0$，各自有共尾的无穷积分曲线。各尾竖线的顶点落在同一个小图区，连同其图内邻域在 $\alpha=0$ 的区域，且距 $V_0$ 图边有统一正余地（图顶的未来边界除外）。则有一个固定紧的初始相空间块和从其发出的未来仿射零测地段，满足
$$
\sup_\gamma\int_{\gamma\cap V_0} \omega^2\,ds=\infty,\qquad \omega=dt/ds .
\tag{48}
$$
因此推论 22 适用。即使没有有限时距、没有陷俘面，结论也成立。

证明。先取小的固定未来单位速类时段 $z(u)$，$0\le u\le1$（可把区间换成任意固定正长度），在 $\tau>\tau_0$ 且属于全部 $P_x$。这里及下文容许缩小 $E$ 而保留正测度。取可数个起始段，按各段末点属于 $P_x$ 选取即可。$z$ 在 $M$ 内紧，终段图区可再收小使其与 $z$ 保持正距离。各竖线上取一张固定小深度的初截面，从此截面向未来考察最早到达。忽略有限个 $n$，不会达到该初截面，因为至该紧截面的因果块上 $\int\alpha$ 一致有界。

令 $T_n(u,x)$ 为满足 $\int\alpha\ge n$ 的最早到达图时，初始单位天球上仍按 $-g(k,\dot z)=1$ 归一化。由定理 20 的证明，任取达到者的末频率 $M=-g(k,\partial_t)$，都有
$$
1/M\le\partial_u T_n(u,x)
$$
在 $u$ 可微处成立。$T_n$ 对 $u$ 单调、逐点趋于 $f(x)$。故对固定 $A$，除体积趋零的 $(u,x)$ 集外，所有达到者的 $M>A$。并且其末端都趋于图顶，至少依测度如此。

上述可测性可如下理解。先把终点限制到距图顶至少 $1/j$ 的紧层，再用 Cauchy 时间参数化闭因果曲线族（指端点约束闭的段族），所得参数空间紧，沿线积分在其上连续，这还可由曲线一致收敛及导数弱星收敛直接看出。故 $T_n$ 的次水平集相对 $E$ 是可数个紧投影的并，$T_n$ 为 Borel。上面的例外集可直接用单调函数差商定义。以下对所有早到射线积分，无须选取一条可测分支。

以 $a$ 记初始单位天球方向，取局部光滑标架，写
$$
\Phi(u,a,s)=\exp_{z(u)}s k(u,a).
$$
沿早到射线记 $J(s)$ 为角 Jacobi 场的屏幕面积密度，相对标准天球面积。若 $L$ 为到达参数，$0<s<L$ 内无共轭点，真空 Raychaudhuri 方程给 $\sqrt J$ 凹，故
$$
J(s)\ge (s/L)^2J(L).
\tag{49}
$$
在无焦处，四维体积拉回密度正是 $J(s)$，因 $g(k,\partial_u\Phi)=-1$ 处处成立。对每个固定 $u$，在图内的空间投影 $x=x(\Phi(u,a,L))$ 则满足
$$
\left|\frac{\partial x}{\partial(a,L)}\right|
=\frac{M J(L)}{\sqrt{|\det g|}}
\asymp \omega(L)J(L).
\tag{50}
$$
左边同样按天球面积计。把 $\partial_t$ 插入四维体积形式，配两个角 Jacobi 场及 $k$ 即得。公式也覆盖临界末端，临界值在 $dx$ 下可直接略去。

反设这些段在 (48) 中的积分都不超过 $B<\infty$。考虑末端在上述小图区且 $M>A$ 的早到段，$A$ 足够大。在向过去固定图时厚度 $\delta>0$ 内仍在 $\{\alpha=0\}\cap V_0$ 中，这由因果锥界及选段余地得出。取最后一段 $[b,L]$，从 $-g(k,\partial_t)=\sqrt M$ 到末端，其后频率严格大于 $\sqrt M$。它必存在，因为若没有下降，$\int\omega\,dt\ge c\delta\sqrt M$。同理
$$
t(L)-t(b)\le CB/\sqrt M,\qquad L-b\le CB/M.
$$
初始归一紧、末区远离初段，故 $L$ 一致有正下界，$A$ 足够大时 $s\ge L/2$ 遍及所取末段。令 $G=|\partial g|^2$ 用图内欧氏范数计，则
$$
\frac12\log M\le C\int_b^L\sqrt{G(\Phi)}\,\omega\,ds
\le C B^{1/2}\left(\int_b^L G(\Phi)\,ds\right)^{1/2}
\tag{51}
$$
由测地线方程得出。尤其这里所需的 $\partial g$ 只在光滑内部读取。

**关键的无交叉。** 固定 $n$，所有上述末段的开区间合起来，$\Phi$ 在这个参数域上一一。若两个内点相遇，则到相遇点为止各自已有 $\int\alpha\ge n$，因为余下末段均在 $\alpha=0$ 内。若 $u_1<u_2$，从 $z(u_1)$ 等到 $z(u_2)$，接第二段前史，再接第一段后半到第一终点。约束保持，有严格类时的起段，因此可使第一终点提前，矛盾。这里所有连接均在第一终点的 $P_{x_1}$ 内，只用该过去集上的闭性和终点附近的零性。若两 $u$ 相等，交换非平行的折点同样可严格提前。平行时反推测地线唯一，$z(u)$ 在过去只能出现一次，归一也相同，故相遇参数完全相同。论证容许同一根线以不同参数充当不同的终点。

记这些早到末端的参数集为 $\mathcal A_n\subset\{(u,a,L)\}$，相应的末段开区间并为 $\mathcal B_n\subset\{(u,a,s)\}$。前一集 Borel，因测地流光滑、约束及 $T_n$ 可测，最后一次穿越阈值的参数亦 Borel（连续函数在各闭子区间的极小值可测）。后一集为投影，按完备化体积可测，或直接在下式被积内层正积分的支撑集上用无交叉。令 $D_n\subset\{(u,x)\}$ 为前述可测的充分晚、所有末频率都大于 $A$ 的好集。由 (49)–(51) 及面积公式，
$$
\begin{aligned}
|D_n|\,\log^2 A
&\le C B\int_{\mathcal A_n} \omega(L) J(L)
             \int_b^L G(\Phi(u,a,s))\,ds\,du\,da\,dL\\
&\le C B \int_{\mathcal B_n}G(\Phi)J(s)
       \left[\int_{\{L:(u,a,L)\in\mathcal A_n,\ b<s<L\}}
                    \omega(L)\,dL\right]du\,da\,ds\\
&\le C B\delta \int_{M\cap V_0}G\,dV_g .
\end{aligned}
\tag{52}
$$
括号中每个 $[s,L]$ 都在同一固定图内且图时增量小于 $\delta$，所以括号至多 $\delta$。最后一步正用无交叉。先令 $n$ 趋于无穷，$|D_n|$ 趋于所选正体积，再令 $A$ 趋于无穷，与 $W^{1,2}$ 矛盾。证毕。

定理 23 的局限在于须有共同的晚期闭性或可代替的路径约束。上述证明并未将 L1 的全可测标签误作这样的条件。

### 22.1　临界幂可从二降到3/2

上面还有余量。事实上定理 23 结论中的射线满足
$$
\sup_{\gamma}\sup_{\lambda\ge1}
\sqrt{\lambda}
\int_{\gamma\cap V_0\cap\{\omega\ge\lambda\}}dt=\infty .
\tag{53}
$$
特别地 $\sup_\gamma\int_{\gamma\cap V_0}\omega^{3/2}\,ds=\infty$。这里仅在固定图内量取 $dt$，方向归一及假设不变。

证明。反设 (53) 左端有界，记 $e=-g(k,\partial_t)$，则在 $\{e\ge m\}$ 上总图时至多 $B/\sqrt m$。设末频率 $M\in[m,2m)$，$m=2^j$ 足够大。取末端向过去最后一个 $e=m/2$ 的参数 $b$，再从 $b$ 向未来取首次 $e=m$ 的参数 $c$。与 (51) 前相同，$[b,L]$ 整体位于末段图区，$t(L)-t(b)\le CB/\sqrt m$，$L-b\le CB/m^{3/2}$，$J(s)\ge J(L)/4$ 在其上成立。**只在 $[b,c]$ 上**用测地线方程，由 $m/2\le e\le m$ 得
$$
1\le C B\sqrt m\int_b^c G(\Phi)\,ds .
$$
将 (52) 逐壳应用，括号中只量取 $b<s<c$ 的终点参数 $L$，因 $t(L)-t(s)\le CB/\sqrt m$，整个括号至多 $CB/\sqrt m$。故这一壳的终点参数测度（按 $du\,dx$ 的投影计）至多为
$$
C B^2\int_{\Phi(\mathcal B_{n,j})}G\,dV_g,
$$
其中 $\mathcal B_{n,j}$ 仅取 $b<s<c$。不同壳的这些像几乎不交，因为交换论证仍同时适用，且图内相遇必有相同的仿射归一、相同的 $e$，而内段的 $m/2<e<m$ 互斥。

取 $j\ge j_0$，并只计终点图深至多 $2^{-j_0/2}$ 的射线。由因果斜率及 $f$ 的 Lipschitz 界，像的并在深度至多 $C(1+B)2^{-j_0/2}$ 的薄层。于是对固定 $j_0$ 先令 $n\to\infty$，再令 $j_0\to\infty$，左边覆盖原正体积，右边求和趋于零。矛盾。证毕。

更精确地，若在末频率 $M\in[m,2m)$ 的最后一段 $e\ge m/2$ 上记图时长度为 $\ell$，则 $\sqrt m\,\ell$ 在 $du\,dx$ 测度意义下趋于无穷。这里当频率在整条固定厚度的末段均未跌过阈值时取 $\ell=\delta$，断言对所有早到段同时成立。证明只须在上面的估计中局限到 $\sqrt m\,\ell\le B$ 的终点，再取任意固定 $B$。从而
$$
\int_{\text{该末段}}\omega^2\,ds\ \ge c m\ell,\qquad
\frac1{\sqrt M}\int_{\text{该末段}}\omega^2\,ds\longrightarrow\infty
\quad\text{依测度}.
$$
这一结论给出了蓝移停留时间，消除了仅靠末端数值不能控制射线积分的问题，仍未给出高阶几何光学误差的相对估计。

### 22.2　允许逐点选支集和闭性时刻

由 [R1-L §2.2](R1-L.md) 可得一个直接适用的充分条件。若正外测度的底点 $x$ 各自有同过去的另一竖线 $y$，使得上引 (5) 的局部绕行构造可用严格余量的支集实现，则有 (53) 及推论 22。这里每个 $x$ 可选不同 $y$，亦不要求所有 $x$ 有同一过去。

具体地，固定可数的图卡和该构造的可数个支集、时间窗、截断及有理晚期时刻。时间窗与 $x$ 顶点有间距，固定 $\alpha$ 在其一小邻域为零。由同一过去作交替曲线给出共尾和无穷积分，闭性由 (5) 及晚期截取得到。取可数个候选类时起段 $z([0,1])$，只需其末点属于 $P_x$，整体过了晚期时刻。对这些固定选择，用以下三个条件取较大的集合。
 
1. 顶点在规定的末段小图区内，$z(1)\in P_x$。
2. $P_x$ 在规定晚期与 $\{d\alpha\ne0\}$ 无交。
3. 从 $z(1)$ 到尾竖线上某一点的因果线可得任意大 $\alpha$ 积分。

它们都是 Borel 条件。第二条只须在开集 $\{\tau>\tau_0,\ d\alpha\ne0\}$ 的可数稠密点上查是否属于 $P_x$。第一条同用竖线上可数小深度的严格过去，第三条用 §22 开头的紧投影。三条足够原证明，因为对较早初点可沿 $z$ 接上，之后只需最早到达。故可从中选出一个固定装置使三条共同成立的 Borel 集有正测度。这样就无须对同过去的搭配点作可测选择，也无须假设这些点填满开集。

### 22.3　非交换的绕行也适用

还可去掉闭一形式，改为以下拓扑条件。固定 §22 的 $z$ 和正测度 $E$，取光滑开域 $\Omega\subset M$ 包含所有 $P_x\cap\{\tau>\tau_0\}$，并包含一个连通的末段图内邻域 $U$，其内可取前述统一厚度的末段。取 $\Omega$ 的一个可数层覆盖，在 $U$ 上平凡，固定 $z$ 的一条提升。若对每个 $x\in E$，从 $z(1)$ 到 $x$ 尾竖线上各点的因果线，自该提升起可达 $U$ 的无穷多个不同层，则仍有 (53)、末段停留时间结论和推论 22。特别可用普适覆盖，不要求有关回路在一阶同调非平凡。

依次编号这些层，要求到达层号大于 $n$。给定 $x$，通至尾竖线上任何固定紧子段的全族，在基底的紧因果块内且都留在 $\Omega$，故可达层有限。事实上统一收敛时分段用有限个平凡化邻域即可知层号局部常值。相同理由给最早到达的存在及趋顶，给所有小变分保持约束。需要可测性时将路径限制在 $\Omega$ 的可数紧穷竭和末端 $U$ 的可数紧穷竭中，按上文取紧投影。等候起段的提升一致，故 $T_n$ 仍单调，导数估计相同。交换两条线的前史时，换来的前史已达一个允许层，后缀留在 $U$，因而继续允许。若某个 $x$ 的初截面仍能由层号大于 $n$ 的曲线到达，则先略去这一 $x$。可从 $z(0)$ 考察这个条件，所略集随 $n$ 趋于空。故 (49) 至 (53) 逐项成立。

该条件仍有实质内容。若 $\Omega$ 单连通便无这样的覆盖。在 $M$ 的 Cauchy 面单连通时，要利用本条必须真正考察较小晚期区域及其与末段图的接合。

### 22.4　频率下界的时间量纲

令 $d_n=\int_E(f(x)-T_n(0,x))\,dx$。则对任意 $K>0$，
$$
\left|\left\{(u,x):\ 
\inf_{\gamma\text{ 早到}}
\int_{\gamma\cap V_0}\omega^2\,ds
\le K d_n^{-1/2}\right\}\right|\longrightarrow0 .
$$
对 §22.3 中逐步略去初截面的情形，只在未略的 $E_n$ 上定义 $d_n$ 及此集合。的确 $d_n\to0$，并有 $\int\partial_u T_n\le d_n$。任意 $\epsilon>0$ 下，除体积至多 $\epsilon$ 的集合外，末端频率至少为 $\epsilon/d_n$。由 §22.1 的末段结论，上述劣集的上极限体积至多 $\epsilon$，再令其趋于零即可。这是对实际图内到达时差的定量下界，未假设层号与到达时差之间有某一速率。

## 23　交稿补记

§20 以后的新增部分以定理 23 和 §22.1 为主。它们在有正测度的可分离绕行时，替代了定理 21 的陷俘面和消除光学平坦例外的要求。使用真空仅为无焦点以前的零会聚比较，使用 $W^{1,2}$ 仅为末段四维积分及其绝对连续性。**仍未跨过的两步**是一般可测回归能否给出可交换的早到曲线约束，以及初始紧相空间的零线积分发散能否带来 X 拓扑的真空不稳定。后者不能从推论 22 直接推出。

**计时。** UTC 02:18:47 至 03:18:53，自然经过 60 分 6 秒。期间上下文压缩正常接续，无另补时。按第二轮派单交稿，未开下轮。
