# R1 E　首点的紧过去锥与真空零管端点公式

主攻自 2026-12-27 00:34:19 UTC。S 指定 6.3 high fast，实际型号未核实。限四维光滑完备渐近平坦真空初值的 MGHD，连续非退化、局部 W¹˒² 真开延拓。初值空间和泛型按本轮《全局审视》之 𝒳、Baire 剩余。以下局部结论逐解成立，时间反演亦然。此稿为研究记录。

## 1　无需类空间隙的首点高频下界

Claude 组 G 定理 2 用严格类空性在切片取得大于因果底盘的圆盘，H2 §L2 提出首点与过去光锥之间的间隙可小于任何幂次。改成先延拓四维锥板上的坐标数据，再在整个空间取切片。真正比较时只看向过去投影的紧包含，空间裕量不必支配约化解和延拓图卡之间的光速误差。

取未来边界图卡 \(V=\{x^0<f(x)\}\)，下图为 M 内局部过去集，\(p=0,\ \tilde g(p)=\eta\)。用竖直类时曲线 \(\gamma\) 从下方趋 p。称 p 为首点，若终于 \(\gamma(\tau_i)\to p\) 的 M 内过去因果曲线的图卡极限在每个充分小正深度都在 V 内。只取图卡内能用 \(-x^0\) 参数化的部分。写 \(P=I^-_{\rm loc}(\gamma)\)，\(K_a=\overline P\cap\{x^0=-a\}\)。每个小 a 有 \(K_a\Subset V\)，每个闭深度区间同样，由极限曲线紧性。P 是一致 Lipschitz 的下图，且缩放 \(y=x/r\) 后
\[
  \{|y|<(1-o(1))s\}\ \subset (r^{-1}P)\cap\{y^0=-s\}
     \ \subset\ \{|y|<(1+o(1))s\}
\]
（这里及以下 \(|y|\) 表空间长度），在固定小于 10 的正深度内一致。均由近 Minkowski 上下夹锥和过去集性质。可只在宽度足够的图卡内定义上边界，随后将图函数以同一 Lipschitz 常数延至整个空间。定义紧锥板
\[
 A_r=\overline P\cap\{r\le -x^0\le 2r\}.
\]
其上度量光滑，未把其他边界点上的正则性当假设。

**定理 E1。** 首点若有 \(\int_{B_\rho^4(p)}|\partial\tilde g|^2=o(\rho^3)\)，则对每个 \(1<\beta<3/2\) 有整数 \(m=m(\beta)\)，不存在 \(r_i\downarrow0\) 及常数 \(C_j\) 使
\[
  \sup_{A_{r_i}}|\partial^j g|\le C_j r_i^{-j\beta}\quad(1\le j\le m).
\]
特别包括三维 Hausdorff 几乎处处的类光首点，图卡上的能量密度假设来自有限测度相对于 Lipschitz 图面积的微分定理。对固定 \(m>2\) 和任意 \(\delta\in(0,\min(1/2,m-2))\) 还有
\[
 r^{2m-4+(m-2-\delta)/(1+\delta)}
   \int_{A_r}|\partial^m g|^2\longrightarrow+\infty . \tag{1}
\]
这里 (1) 的最高阶表示所有时空偏导的平方和。

### 1.1　两个因果细节

对所有充分小 a，\(K_a\) 在 M 中无因果相关，能含于同水平、相对紧且光滑边界的无因果相关类空片 B 的内部。事实上 K 上两点间若有因果曲线，只能跑出图卡。从终点向过去追到固定深度 \(b\gg a\) 必仍在图卡，速度有界且 V 为过去集。到达的点在紧集 \(K_b\) 中，因为终点可由 P 内逼近，沿 M 内光滑度量的因果曲线可用时序关系逼近。若沿 \(a\to0\) 有这种曲线，则起点在某个固定 \(q\ll p\) 的因果未来且在 \(K_b\) 的因果过去，矛盾于整体双曲的紧性和起点趋 p。在固定小 a 的紧集上再向外扩一点仍无因果相关，由 M 中因果关系闭和局部因果凸邻域。可对 \(K_a\) 取小的光滑开邻域 B，以下 B 指其内部。闭包由 Bernal–Sánchez 的类空紧子流形延拓定理纳入一张光滑 Cauchy 面 S。

\(D_M(B)\) 为 B 数据本身的 MGHD。回忆证明以避免在约化方程的任意数据外延处假设真空。将 \(D=D_M(B)\) 嵌入 B 的 MGHD N，若有多余部分，沿 D 粘 M 与 N。若粘合非 Hausdorff，有 \(z_i\in D\) 同时趋 \(z\in M\setminus D,\,z'\in N\setminus D\)。设 \(z'\) 在 B 未来，取 \(w'\gg z'\)，则 \(J_M^-(z_i)\cap S\subset J_N^-(w')\cap B\Subset B\)，因从 \(z_i\) 向过去到 S 的曲线全在 D。由开时序关系并取闭得 \(J_M^-(z)\cap S\subset B\)（\(z\in S\) 时取 \(z_i\) 的一列脚点的极限），矛盾。过去情形相同。粘后 S 是 Cauchy 面，因 S 未来的曲线向过去走到 D 后在两侧都只能留在 D 直至遇 B，过去亦然。整解极大性排除多余部分。推论是任意 B 上的真空发展皆嵌入 \(D_M(B)\) 并固定 B。

### 1.2　无空间裕量损失的比较

固定小 r，在缩放单位下取 \(a/r=s\in[5/4,7/4]\)，B 如上。若在整张 \(\mathbb R^3\) 上有光滑的度量初值及一阶时间导，与原图卡数据在 B 上一致，距 \((\eta,0)\) 的 \(H^{2+\delta}\times H^{1+\delta}\) 范数足够小，则矛盾。这里小常数独立 B 的形状及 \(K_a\) 到片边的距离。

取数据诱导的 h 和第二基本形式，令初始 lapse 1、shift 0，再按波规范补足时间导，仍为同阶小数据（Sobolev 乘法）。[Smith–Tataru, Thm 1.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v162-n1-p05.pdf) 的共同主部拟线性波方程估计用于调和约化方程，给光滑解 \(\hat g\) 至少在整空间切片后的时间 5 内一致接近 \(\eta\)，也在初片前存在短时。这里将主部除以 \(-g^{00}\)，系数在小邻域外截断，有限分量共享同一主部，线性估计按分量求和。固定时长来自零解附近有限次连续依赖。仅在 \(\widehat D=D_{\hat g}(B)\) 内用约束传播得真空。由 1.1 得到固定 B 的等距嵌入 \(\widehat D\to D_M(B)\)。

将竖线从 B 中心开始反拉，能拉回的最大初段上，每个像点 \(\hat z\) 对整张初片的因果过去都投在 \(r^{-1}K_a\) 上，因为每条到初片的过去因果曲线留在 \(\widehat D\)，映回 M 后到 S 前在图卡内。此投影非空且含半径 \(0.9\hat t\) 的球，\(\hat t\) 为从初片起算的约化时间，而 \(r^{-1}K_a\subset B_{\mathbb R^3}(0,2)\)，故 \(\hat t<3\)，空间位置也有界。任一极限点投影仍在 \(r^{-1}K_a\Subset r^{-1}B\)（时序关系开，光锥底为时序过去的闭包），故仍在 \(\widehat D\) 之内。反拉不能中途停止，也不能趋 p，因为相应点在 M 中有聚点。此即矛盾。这里没有把 \(\widehat D\) 与 \(D_M(B)\) 当成同一大小，也没有比较两侧近光速的微小差值。

### 1.3　先延拓四维下图

设 \(g_r(y)=\tilde g(ry)\)，\(c_r\) 是在固定四维大球上的平均值。\(c_r\to\eta\)，Poincaré 和能量假设给
\[
 \|g_r-c_r\|_{H^1(B^4_{10})}=o(r^{1/2}).
\]
将缩放后的 P 上图向上平移一个任意小的正数 \(\varepsilon_r\)，得到 Lipschitz 下图 \(\Omega_r\)。取光滑截断 \(\chi\) 支于 \(9/8<-y^0<15/8,\ |y|<4\)，在 \(5/4\le-y^0\le 7/4,\ |y|\le3\) 的邻域等于 1。平移取足够小，令支集内新加的闭锥领仍在 V，且其中至 m 阶导 L² 范数至多 1。这只用原锥板紧含 V 和光滑性，不要求一致宽度。令
\[
 u_r=\chi(g_r-c_r)|_{\Omega_r},\qquad
 M_r=1+\|D^m g_r\|_{L^2(r^{-1}A_r)}.
\]
则 \(\|u_r\|_{H^m(\Omega_r)}\lesssim_m M_r\)，且各阶有限。低阶导数的界只需在原锥板内证明。从截断支集内每点向固定若干个过去严格类时方向走一个固定短段，始终留在原锥板。沿各段 Taylor 展开至 m 阶，以若干固定节点函数值和余项控制起点 j 阶方向导数，再用平移不变性积分。开锥中的有限多方向的 j 次对称幂能张成全空间，故得所需界。

对 \(\Omega_r\) 用 Stein 通用延拓（[Stein, Singular Integrals, Ch. VI, Thm 5，亦见推广与估计](https://doi.org/10.1002/mana.202300047)），同一算子在所有整数 Sobolev 阶有界，只依赖阶数和统一 Lipschitz 常数。故 \(U_r=E_{\Omega_r}u_r\) 光滑，且
\[
 \|U_r\|_{H^{2+\delta}(\mathbb R^4)}
 \lesssim [o(r^{1/2})]^{1-\theta}M_r^\theta,\quad
 \theta=(1+\delta)/(m-1).
\]
若左端趋零，则 Fubini 取 \(s\in[5/4,7/4]\)，使 \(U_r(-s),\partial_0 U_r(-s)\) 的 \(H^{2+\delta}\times H^{1+\delta}\) 范数趋零。加回空间截断的常数 \(c_r-\eta\)，在 \(K_{rs}\) 的某个开邻域恢复真实初值，与 1.2 矛盾。故左端有一致正下界，移项并平方就是 (1)。若有逐点上界，则 \(M_r\lesssim r^{-m(\beta-1)}\)，取 \(\delta\) 小、m 大使 \(m(\beta-1)<(m-2-\delta)/(2+2\delta)\)，得所称矛盾。证毕。

这是锥板内的下界，不保证出现频率的点与整个未来边界相距 \(\asymp r\)。例如当切面类光时，恶劣部分仍可只在极靠近过去锥的薄层内。没有从中推出这些点不存在。与严格类空情形的旧方法相比，比较 1.2 和下图延拓 1.3 解决了间隙可任意小这一项。

## 2　真空零管的仿射端点公式

目标是理解沿零线发生强蓝移的代价。只在 M 内计算。此节未核查文献是否有等价恒等式。

### 2.1　局部输运和势

令光滑零超曲面由无割点生成线段组成，两端为空间二维面 \(S_0,S_1\)，用沿线李输运的相同标号 x。暂容许一般参数 s，\(L=\partial_s,\ \nabla_LL=\kappa L\)，\(e_A=\partial_{x^A}\)，截面度量 \(\gamma\)，另一零法 N 由 \(g(L,N)=-1\) 归一。约定
\[
 \nabla_A L=\chi_A{}^B e_B+\zeta_A L,\qquad
 \nabla_A N=\xi_A{}^B e_B-\zeta_A N,\qquad
 \theta=\operatorname{tr}\chi,\quad \tau=\operatorname{tr}\xi .
\]
点表示 s 导数，截面微分算子取 \(\gamma(s)\)，K 为 Gauss 曲率。真空结构方程给
\[
 \dot\gamma=2\chi,\quad \dot\theta=\kappa\theta-|\chi|^2,\quad
 \dot\zeta=d\kappa+d\theta-\operatorname{div}\chi-\theta\zeta,\quad
 \dot\tau+(\kappa+\theta)\tau=\operatorname{div}\zeta+|\zeta|^2-K. \tag{2}
\]
第三式来自 \(\mathrm{Ric}(L,e_A)=0\) 的迹，第四式用 \(\nabla_L N=\zeta^\sharp-\kappa N\) 代入 \(\dot\xi\)，再用 Gauss 方程和真空。具体地曲率缩并 \(\sum_A g(R(L,e_A)N,e_A)=-K-\theta\tau+\chi:\xi\)（此处取正交基），乘积项的迹为 \(-\chi:\xi+|\zeta|^2\)。由
\[
 (K\,dA)^\cdot=(\operatorname{div}\operatorname{div}\chi-\Delta\theta)dA,\quad
 ((\operatorname{div}\zeta)dA)^\cdot
 =\operatorname{div}(\dot\zeta+(\theta I-2\chi)\zeta)dA
\]
得到
\[
 [(K+\operatorname{div}\zeta)dA]^\cdot
   =\operatorname{div}(d\kappa-2\chi\zeta)dA . \tag{3}
\]
局部解 \(\Delta u=K+\operatorname{div}\zeta\)，则
\[
 \Delta(\kappa-\dot u)=
    \operatorname{div}(2\chi\zeta-2\hat\chi\,du)
   =\operatorname{div}(2\chi q+\theta du),\qquad q=\zeta-du . \tag{4}
\]
无边界项时还得到 \(\frac{d}{ds}\int e^u\tau\,dA=\int e^u[|q|^2-(\kappa-\dot u)\tau]\,dA\)。局部版本须保留 \(e^u(2\zeta-du)\) 的散度通量，(4) 不能无条件丢去调和部分。闭球面上 K 的积分非零，(4) 用局部势，下面的仿射公式不受此限。

**一项无对数的积分估计。** 李标号截面在 \([0,T]\) 上一致椭圆，逐线 \(\int_0^T|\chi|^2ds\le C/T\)。假定 (4) 的 \(R=\kappa-\dot u\) 满足齐次 Dirichlet 边界或取环面。则
\[
 \sup_{s\le T}\|d\int_0^s R\,dt\|_2^2
 \lesssim_C T^{-1}\!\int_0^T\!\!\int (|\zeta|^2+|du|^2)\,dA\,dt .
\]
设 \(h(s)=\int_0^sR\,dt\)，\(A=\sqrt{\det\gamma}\gamma^{-1}\)，则
\(\partial(A(s) dh(s))=\partial\int_0^s[A(2\chi\zeta-2\hat\chi du)+\dot A dh]dt\)，\(\partial\) 表坐标散度。右侧括号的绝对值 \(\lesssim|\chi|(|\zeta|+|du|+|dh|)\)。先做逐线 Cauchy，再做椭圆能量估计和 Grönwall 即得。

### 2.2　两端同型的正定式

令 s 为逐线仿射参数，起点 s=0，终点 s=1，故 \(\kappa=0\)。不同生成元的仿射归一化可不同。对 \(i=0,1\) 定义
\[
 A_i(s)= I+(1-i-s)\chi^\sharp,\qquad
 c_i=1+(1/2-i)\theta_i.
\]
矩阵作用于协向量。对生成线标号的光滑紧支函数 w，有
\[
 \int_{S_i}c_i |dw|^2dA_i=\int_0^1\!\!\int |A_i(s)dw|^2\,dA_s ds . \tag{5}
\]
这亦为点态二次型恒等式，尤其 \(c_i\ge0\)。事实上
\(\partial_s(\theta\gamma^{AB}\sqrt\gamma)=-2(\chi^2)^{AB}\sqrt\gamma\)
（Raychaudhuri 和两维 Cayley–Hamilton），于是
\[
 \partial_s[(a+a^2\theta/2)|dw|^2dA]=-|(I+a\chi^\sharp)dw|^2dA,\quad a=1-i-s.
\]

**定理 E2。** 对每个 \(i=0,1\)，在同一仿射零管上有
\[
 \int w(\tau_1dA_1-\tau_0dA_0)+
 \int_{S_i}w(K_i+\operatorname{div}\zeta_i)dA_i
 =
 \int_0^1\!\!\int\big(w|\zeta|^2-2\zeta\cdot A_i dw\big)dA_s ds . \tag{6}
\]
取 \(w=\phi^2\)，(5) 给
\[
 \int \phi^2(\tau_1dA_1-\tau_0dA_0)+
 \int_{S_i}\big[(K_i+\operatorname{div}\zeta_i)\phi^2
                      +4c_i|d\phi|^2\big]dA_i
 =
 \int_0^1\!\!\int|\phi\zeta-2A_i d\phi|^2dA_s ds . \tag{7}
\]
若管截面闭且拓扑为球面，代 \(\phi=1\) 得右侧等于 \(\int(\tau_1dA_1-\tau_0dA_0)+4\pi\)。

**证。** 设 \(M_s=(K+\operatorname{div}\zeta)dA\)。(2) 给
\((\tau dA)^\cdot=|\zeta|^2dA+2(\operatorname{div}\zeta)dA-M_s\)。
由 (3)，\(\langle\dot M_s,w\rangle=2\int\zeta\cdot\chi dw\,dA\)。利用 \(\int_0^1 M_s ds=M_i+\int_0^1(1-i-s)\dot M_s ds\)，即为 (6)。这一证明对任意标号区内紧支函数成立，无需均匀椭圆、截面面积下界、导数小或管长的先验控制。

### 2.3　中央蓝移的单侧抵消

给端点 \(S_i\) 选参考零法 \(\ell_i\)，令 \(L_i=e^{b_i}\ell_i\)，相应参考挠率为 \(\zeta_i^\circ\)。则 \(\zeta_i=db_i+\zeta_i^\circ\)。定义
\[
 D_i=\frac{\tau_1dA_1-\tau_0dA_0}{dA_i},\qquad
 \mu_i=\int_0^1|\zeta|^2\,\frac{dA_s}{dA_i}ds.
\]
由 (6) 与 (5)，有切向场 \(Y_i\) 满足
\[
 \Delta_i b_i=\mu_i+\operatorname{div}Y_i-D_i-K_i-\operatorname{div}\zeta_i^\circ,
 \qquad |Y_i|^2\le 4 c_i\mu_i. \tag{8}
\]
这里 \(Y_i\) 与 dw 的配对就是 \(2\int_0^1\zeta\cdot A_i dw\ dA_s/dA_i\, ds\)。式 (8) 对两个端点同号。重点在于正源 \(\mu_i\) 可直接吸收奇异积分，完全不要求先有管上联络的 \(L^2\) 迹估计。

**推论 E2a。** 在一端有单位等温盘 \(\gamma_i=e^{2\sigma}|dy|^2\)。设 \(c_i\le C\)，取非负径向截断 \(G\)，在 \(2/\lambda\le |y|\le1/2\) 为 \(\log(1/|y|)\)，\(|y|\le1/\lambda\) 常数，外部用平方截断使 G 在 \(3/4\) 前消失。可令 \(-\Delta_0G\) 在内环非负且质量 \(2\pi\)，外环光滑有界。则
\[
 2\pi\inf_{|y|\le2/\lambda} (b_i+\sigma)
 \le C'\|b_i+\sigma\|_{L^1(1/2<|y|<3/4,dy)}
      +O_C(1+\log\log\lambda)
      +\int G D_i\,dA_i
      -\int dG\cdot\zeta_i^\circ\,dy . \tag{9}
\]
最后一项的点积用欧氏度量。直接以 G 测 (8)，利用 \(K_i dA_i=-\Delta_0\sigma\,dy\) 及
\[
 -G\mu_i+dG(Y_i)\le c_i|dG|^2/G,\qquad
 \int |dG|^2/G\,dA_i\lesssim 1+\log\log\lambda
\]
即得。若盘上 \(\sigma\) 一致有界，\(\|D_i^+\|_p\lesssim1\) 某 \(p>1\)，\(\|\zeta_i^\circ\|_2\lesssim1\)，外环项有界，且内盘振荡 \(O(1)\)，则 \(b_i(0)\le O(\sqrt{\log\lambda})\)，所以正向放大至多 \(\lambda^{o(1)}\)。若挠率有 \(L^{2+}\) 界则只剩 \(O(\log\log\lambda)\)。

**适用限制。** (6)–(9) 不能直接用于已经起折痕、已产生焦散的射线族。即使仅沿一条无割生成线，周围管半径也可极小，(9) 的外环项会随之改变。\(c_1\) 在前方接近焦点时可大，\(D_1\) 的项也需要控制，参考标架的挠率是端点迹。逆向端点若仿射速度很小，单凭 (9) 不能控制两个端点之比。

## 3　角投影交换子路线

针对 Claude O §8½ 的 (CE) 及 (TC)。本节另用字母，A 为 Coulomb 联络，W 为曲率分量。先给局部命题及公式。将它用回任意延拓图卡的条件单列。背景估计出处为 [Klainerman–Rodnianski–Szeftel, The bounded \(L^2\) curvature conjecture](https://web.math.princeton.edu/~seri/homepage/papers/boundedl2v2arxiv.pdf)（KRS）。以下按该版公式号。

### 3.1　空间标架对易的横向结构

在正交标架 \(e_0=T,e_i\) 中，\(A_\mu{}^\alpha{}_\beta\) 定义为 \(\nabla_{e_\mu}e_\beta=A_\mu{}^\alpha{}_\beta e_\alpha\)。设 \(A_i{}^a{}_j=\epsilon_{ajb} S_{ib}\)，拉丁指标取空间三个值。则
\[
 \frac12\epsilon^{ijk}[e_i,e_j]^a
   =S_{ak}-\delta^{ak}\operatorname{tr}S \tag{10}
\]
（若对偶取反则整体取反），时间分量为零，由切片可积性。设 \(e_i S_{ib}=O(A^2)\) 为空间 Coulomb 条件。对 (10) 用标架 Jacobi 恒等式，再取散度和交换导数，得
\[
 e_a \operatorname{tr}S=e_k S_{ak}+O(A^2),\qquad
 \Delta\operatorname{tr}S=O(A\cdot \partial A + A^3).
\]
这里 \(O(A^2)\) 表固定双线性缩并。故 tr S 在内区有 \(W_x^{2,14/9}\) 的 \(L^2_t\) 界，使用 KRS (5.16) 的 \(A\in L_t^2L_x^7\)、(5.5) 的 \(\partial A\in L^\infty_tL_x^2\) 和常规局部椭圆正则性。该处坐标取有一致局部 H² 度量控制的类空调和坐标。特别 tr S 在 \(L^2_tL_x^\infty\)。因此对 \(C_{\mu i}^a=[e_\mu,e_i]^a\) 有
\[
             C_{\mu i}^a e_a A\in L^2_{t,x}. \tag{11}
\]
空间情形由 (10) 和 KRS (5.9)，时间情形由 \(C_{0i}^a=A_0{}^a{}_i-A_i{}^a{}_0\)，第一项用 (5.6)，第二项为对称的第二基本形式，仍用 (5.9)。若 \(e_0=n^{-1}(\partial_t+V^a\partial_a)\)，\(C_{0i}^0=e_i\log n\) 另用 lapse 梯度界处理。这里 (5.9) 按各联络分量固定、只缩并空间导数方向使用，KRS §11 的零面通量证明给出此形式。

类似可控 S 的反对称部。置 \(D_j=\epsilon_{jab}S_{ab}\)。其 curl 由两种散度之差 \(\partial\operatorname{tr}S+O(A^2)\) 给出，div D 是三维标量曲率常数倍加 \(O(A^2)\)，在极大切片上仍属 \(O(A^2)\)。故 D 同样有 \(L_t^2 W_x^{2,14/9}\) 界。这里使用局部 Hodge 公式，导数打在标架的结构系数上只添 \(O(A\partial A+A^3)\)。

### 3.2　投影移到乘积之外

记 \(P_\lambda\) 为空间局部 Fourier 二进分解，含 \(\lambda=1\) 低块。设在固定有界坐标块中
\[
 A,\partial e\in X,\qquad
 \|f\|_X^2=\sum_{\lambda\ge1}\lambda\|P_\lambda f\|_{L^4_{t,x}}^2,\qquad
 \|W\|_{X_-}^2=\sum_{\lambda\ge1}\lambda^{-1}\|P_\lambda W\|_4^2<\infty .
\]
可先截断再取这些范数。下面是这一步的假设而非从原延拓门槛推出的性质。假定 e 及其逆有界，A 与 \(\partial e\) 在 \(L_t^\infty L_x^6\)，\(W\in L^\infty_tL_x^2\)，\(W=\sum_j B_j e_j A + W_{\rm lo}\) 其中 \(B_j\) 为常矩阵，\(\|W_{\rm lo}\|_{L^\infty_tL^3_x}\lesssim1\)。自对偶真空曲率可由纯空间联络曲率取此形式。假定 (11)，且 \(\partial\log n\) 的空间分量在 \(L^2_tL^\infty_x\)。所有估计局部化，不在边界作 Fourier 变换。

**命题 E3（固定角乘子）。** 令 \(m\) 为光滑零次符号，使用左量子化 \(P=m(e(x)D)\)，即频率自变量 \(p_j=e_j^a(x)\xi_a\)，低频作光滑截断。则
\[
                  \|[e_\mu,P]W\|_{L^2_{t,x}}\lesssim_m 1. \tag{12}
\]
几何符号必用标架频率，若任取坐标频率乘子则主部 (11) 未必成立。

**证明。** 先将算子核写成 \(K_x(z)\)，对固定 x 参数冻结标架。分解为核尺度 \(\lambda^{-1}\)，各阶 Schwartz 半范数一致。\(e_0\) 先乘 n，考虑 \(X_0=\partial_t+V^a\partial_a\)，另项是 \([n,P]e_0 W\)。对该项可用 Bianchi 表达 \(e_0 W=B^j e_j W+G\)，其中 G 在 L²（此处作为时间交换子的附加假设），再按下述同一算法处理，主系数 \(dn\) 直接乘 W。取 X 为空间标架或 \(X_0\)，精确主部为
\[
 [X,P]W
   =\operatorname{Op}\big(\partial_{p_j}m(p)\,[X,e_j]^a\xi_a\big)W+\mathrm{Err}. \tag{13}
\]
这里 [X,e_j] 只有空间分量。理由是 \(X\) 作用于左符号给 \(X(e_j^a)\xi_a\partial_{p_j}m\)，作用于 W 时外向量与内向量的系数差 \(X^a(x)-X^a(x-z)\) 取 Taylor 一次项，给 \(-e_j(X^a)\xi_a\partial_{p_j}m\)。

余项的估计对固定符号如下。输入 W 频率 \(\lambda\)，X 系数频率 \(\nu\ll\lambda\)，核的二阶差余项经 Hölder 的代价是
\[
 \lambda^{-2}\|\partial^2 X_\nu\|_4\,\|\partial W_\lambda\|_4
 \lesssim(\nu/\lambda)^{1/2}a_\nu b_\lambda,
\]
其中 \(a_\nu=\nu^{1/2}\|\partial X_\nu\|_4,\ b_\lambda=\lambda^{-1/2}\|W_\lambda\|_4\)，均为 \(\ell^2\)。这里低高乘积频率与输入可比，故只用同尺度的核。若 \(\nu\gtrsim\lambda\)，原交换与主部直接估，原项用 \(\|X_\nu\|_4\|\partial W_\lambda\|_4\lesssim(\lambda/\nu)^{3/2}a_\nu b_\lambda\)，主部用 \(\|\partial X_\nu\|_4\|W_\lambda\|_4\lesssim(\lambda/\nu)^{1/2}a_\nu b_\lambda\)。乘积外的零阶变标架算子在 L² 一致有界，按角变量光滑展开成绝对可和的定常乘子即可。以上含可比频率抵消成低频的情况。用二进卷积求和即得 \(\|\mathrm{Err}\|_2\lesssim1\)。

将 (13) 主部写为若干 \(C^a m_j(eD)\partial_a |D|^{-1}W\) 的形式（零阶光滑方向因子可依赖于 e），代 \(W=e_l A+W_{\rm lo}\)。后项直接用 L³ 和 L⁶。前项将乘子内 \(e_l^b\) 换成取于 x 的外系数，其误差经零阶交换子 \([m,e_l^b]\partial_b A\) 的 L³ 估计再乘 C。此 L³ 估计只需 \(\partial e_l,A\in L^6\) 的 Calderón 第一交换子不等式，变标架同样按角函数展开。随后在定系数符号中交换 \(\xi_a\xi_b\) 的两个角色，得到
\[
           C^a m_{jl}(x,D)\partial_a A .
\]
把 C 收进乘子，误差 \([C^a,m_{jl}]\partial_a A\) 在 L²。事实上低高的核差估计付
\(\lambda^{-1}\|\partial C_\nu\|_4\|\partial A_\lambda\|_4\lesssim(\nu/\lambda)^{1/2}a'_\nu a''_\lambda\)，可比和高低直接估为 \((\lambda/\nu)^{1/2}a'_\nu a''_\lambda\)，其中 \(a',a''\) 为 C 和 A 的 X 序列。标架分量转到坐标分量仅用 \(e\) 有界及 \(L_t^\infty W^{1,6}_x\) 和 \(A\in L_t^\infty L_x^6\)，若需要可直接把 \(C^a\) 的 X 范数列入假设。至此只剩 \(m_{jl}(x,D)(C^a\partial_a A)\)，由 (11) 即得。时间方向 \(X_0\) 的对易另含 \(dn\) 项，因 \(e_i\) 是切片切向，\([X_0,e_i]\) 的空间分量恰是 \(n C_{0i}^a e_a\)（此处 \(C_{0i}^a\) 用标架分量），故也成立。证毕。

**说明。** 命题的 X 指标有具体来源。若一项由 KRS §10 表示为 FIO 的一阶导数分量 \(\partial B_p\) 之和，单块的 (12.2)、(12.3) 给
\(\|\partial B_p\|_4\lesssim p^{-1/2}a_p\)、\(\|\partial^2 B_p\|_4\lesssim p^{1/2}a_p\)，p 在此改记为二进频率。投影到空间频率 \(\lambda\) 后乘 \(\lambda^{1/2}\)，取两界较小者即得核 \(\min(p/\lambda,\lambda/p)^{1/2}\)，所以 X 界成立。空间标架导数的同阶界与坐标选取有关，不能光由 \(H^2\) 的空间度量界直接宣布。


### 3.3　自对偶联络的同向抵消

取 \(k_{ia}=A_i{}^a{}_0\)，\(q_{ib}=S_{ib}+i k_{ib}\)（此处虚数 i 与指标按位置区分）。对曲率也将转动部分加 i 倍 boost 部分，得 \({\cal F}_{\alpha\beta}\in\mathbb C^3\)，置 \(W_j=\frac12\epsilon_{jmn}{\cal F}_{mn}\)。真空 Hodge 关系给 \({\cal F}_{0j}=iW_j\)。可直接由 \(R_{\alpha\beta\mu\nu}=R_{\mu\nu\alpha\beta}\)、Ric=0 验证。\(W_{ja}\) 对称无迹。固定背景为 KRS 小曲率盒，下面的记号 \(\equiv\) 指两边之差在统一有界的 \(L^2_{t,x}\) 中，不允许再乘无界函数。

由曲率公式
\[
 W=\operatorname{curl}q+O(A^2),\quad
 e_0 q=i W+\nabla q_0+O(A^2+A_0 A),
\]
这里 \((\operatorname{curl}q)_{ba}=\epsilon_{bmn}e_m q_{na}\)，\(q_0\) 同样取时间联络的自对偶部分。令 \(B=(-\Delta)^{-1}\operatorname{curl} q\)。除 KRS 的 \(E=q-\operatorname{curl}B\in L^2_tL^\infty_x,\ \partial E\in L^\infty_tL^3_x\)，还需要
\[
                        e_0 B-i q\in L^2_tL^\infty_x . \tag{14}
\]
其局部推导为对 \(-\Delta\) 求式。交换 \(\Delta\) 与 \(e_0\) 对 B 只添 \(A\partial^2B+\partial A\,\partial B+A^2\partial B\) 型项，交换 curl 与 \(e_0\) 同理。这里 A 可含 \(A_0\)，空间导打在 \(A_0\) 上用 (5.6)，且 \([e_i,e_0]\) 的时间分量为 lapse 空间导，故无需二次时间导。主项来自 \(i\operatorname{curl}\operatorname{curl}q=-i\Delta q\) 模去同型余项，使用 \(\mathrm{div}\,q=O(A^2)\)。\(\operatorname{curl}\nabla q_0\) 为对易低阶项。上述余项均在 \(L^2_tL^{14/9}_x\)，由 KRS (5.5–6),(5.16–17), Prop. 6.4。已有 \(e_0B,q\) 的 \(H^1_x\) 控制时局部椭圆估计给 (14)。

在这些界下，对任意分量
\[
 (e_\alpha B)(e_\beta q)-(e_\beta B)(e_\alpha q)\equiv 0. \tag{15}
\]
证明为先以 \(\operatorname{curl} B\) 换 q，误差用 \(\partial E\in L^\infty L^3,\ \partial B\in L^\infty L^6\)。对第一个 B 用 KRS §10–11 表示。每项为 \(\int_{S^2}G_\omega(u_\omega)\,e_\alpha u_\omega\,d\omega\)，\(G\) 的 \(L^2_{\omega,u}\) 范数可和（Duhamel 起始时刻作外积分）。反对称后第二因子只剩沿该零叶的导数，故由余面积公式和 \(\omega\) 上 Cauchy，所求 \(L^2\) 范数受控于
\[
 C\|G\|_{L^2_{\omega,u}}\sup_H
       (\|\not\nabla\partial B\|_{L^2(H)}+\|L\partial B\|_{L^2(H)}).
\]
这里用 KRS 对 \(\partial B\) 的零通量界（§8，§11），和 lapse 上下界。时间、空间的反对称混合项同样适用，不能只用同一切片的 curl。

**推论 E3a。** 在上述条件下，重复指标求和，有
\[
  q_{bi}W_{ba}\equiv 0,\qquad q_{ib}e_j q_{ia}\equiv 0. \tag{16}
\]
事实上 (14)、(15) 给
\[
 i q_{bi}W_{ba}
 \equiv \epsilon_{bmn}(e_0B_{bi})(e_m q_{na})
 \equiv \epsilon_{bmn}(e_mB_{bi})(e_0 q_{na})
 \equiv -q_{ni} e_0 q_{na}\equiv-i q_{ni}W_{na}.
\]
同样
\[
 i q_{ib}e_j q_{ia}
 \equiv(e_j B_{ib})e_0 q_{ia}
 \equiv i\epsilon_{imn}(e_j B_{ib})e_m q_{na}
 \equiv i\epsilon_{imn}(e_m B_{ib})e_j q_{na}
 \equiv -i q_{nb}e_j q_{na}.
\]
每步替代只乘 \(L^\infty L^2\) 的一阶联络导数与 \(L^2 L^\infty\) 的余项，或乘 \(L^\infty L^6\) 的联络与 \(L^\infty L^3\) 的余项。

由外 Bianchi 有 \(e_0 W_i-i\epsilon_{ijk}e_j W_k=G_i\)，其中 \(G\equiv0\)。核对如下。含 \(A_0\) 或 \(\nabla\log n\) 的项无碍。标架对易源
\[
 \epsilon_{ijk}C_{0j}^a\epsilon_{akb} W_b
       -\tfrac i2\epsilon_{ijk}C_{jk}^a W_a
 \equiv(k_{bi}-iS_{bi})W_b=-i q_{bi}W_b\equiv0
\]
用了 (10)、极大条件与 tr S 的界。内部 Lie 括号源正比于 \(\epsilon_{ijk}\epsilon_{abc}q_{jb}W_{kc}\)。代 \(W_{kc}=\epsilon_{kmn}e_m q_{nc}+O(A^2)\)，得 \(q_{jb}e_i q_{jc}-q_{jb}e_j q_{ic}\) 的缩并，前项用 (16)，后项用 (5.9)。这一步必须把 k 和 S 合在一起，分开估计不见该消失。

**通量后果。** 若 §3.2 的坐标界成立，任意固定标量光滑角投影 \(P=m(eD)\) 后 \(Z=PW\) 满足 \(e_0 Z-i\operatorname{curl}Z\in L^2\)，由 (12)。Maxwell 一阶能量恒等式给 Z 的零面通量一致有界。此处 \(\operatorname{div}_g e_0=0,\ \operatorname{div}_g e_j\) 由 S 的反对称部与 \(A_0\) 控到 \(L^2L^\infty\)，故体积元项也有界。通量是法主符号的非负二次型，只忽略与零法同向的一个复螺旋度，未假定 Z 本身无散。若投影矩阵与 \(i\operatorname{curl}\) 的冻结符号对易，须另核对主符号换序产生的项。

## 4　曲背景三线性衰减的候选证明

这里尝试把 §3 接到 O 稿的 (TC)。先把假设留在命题中。关键是使用曲率的第二个空间指标作螺旋度投影，这不妨碍第一个指标的 Maxwell 演化。以下为本轮候选，尚未独立核查。

### 4.1　局部形式和量化假设

在固定紧坐标块上取一列光滑解，时间区间有界，允许有固定光滑测试函数。记 \(e_0=n^{-1}(\partial_t+V^a\partial_a)\)，\(e_i=E_i^a\partial_a\)，\(E,E^{-1},V,n,n^{-1}\) 有界。设 \(U\) 是 q 或其共轭。以下 \(O(1)\) 皆对序列一致，使用 §3 的 X、\(X_-\)。假设

1. A 和所有标架系数的一阶时空导数属于 \(X\cap L^\infty_t L^6_x\)，\(W\in X_-\cap L_t^\infty L_x^2\)。三维标架系数及 V 在 \(L^\infty C_x^{1/2}\)，且 \(\operatorname{div}_g e_\mu\in L_t^2L_x^\infty\)。U 在 \(L^2_{t,x}\) 趋零。具备 §3.2 的假设，包含 \(W=B_j e_j A+W_{\rm lo}\) 和 (11)。
2. \(e_0 U - i\sigma\operatorname{curl}U=F,\ e_0 W-i\operatorname{curl}W=G\)，\(\sigma=\pm1\)。对某 \(3<p<4\)，\(F\) 及 \(\operatorname{div}U\) 有 \(L^2_t L_x^p\) 界，U 的反对称和迹部分有 \(L^2_t W^{1,p}_x\) 界。W 对称无迹，\(G\in L^2_{t,x},\ \operatorname{div}W\in L^\infty_tL^{3/2}_x\)。div 这里仅收缩第一指标与空间标架导数。
3. §3 的交换子界可用于各分量；对矩阵投影只在曲率的第二个空间指标作左乘。局部截断采用稍大块上的同样界，截断导数项只用固定光滑范数。

**目标 E4。** 上述量化假设下
\[
             \int U_{ab} W_{ia}\overline W_{ib}\ dV_g\longrightarrow0. \tag{17}
\]
允许乘固定测试或取任意固定时间子区间。此处未声称原题的延拓图卡本身满足这些假设。KRS 小曲率盒的内区可从 §3 得到联络和源项方面的输入，尤其 (16) 给 G。坐标与最终装配另议。

### 4.2　投影账本

用 \(\nu,\lambda\) 表二进频率。固定 \(0<c\ll1\)，各隐常数允许依赖 c。只在 \(\nu\gg_c1\) 推导，先取极限再令 c 下降。设
\[
 h=\nu^{-17/100},\qquad h\le d\le 1.
\]
低波（指 U）频率 \(\sim\nu\) 的标架变量取 \(p=E_\nu(x)\xi\)，\(E_\nu\) 是 E 在频率 \(\ll\nu\) 的光滑部分，故 \(\|E-E_\nu\|_\infty\lesssim\nu^{-1/2}\)。高波 W 的变量为 \(q=E(x)\eta\)，取 \(|q|\gtrsim c\nu\)。此处 p、q 是频率向量，不再表示联络或 Lebesgue 指数。各符号按其变量作左量子化。角帽半径 d，有限重叠地铺球，必要时取对跖帽，标号 m。标准帽符号指角向缩放 d 后光滑、径向在固定比区间光滑；高投影在径向无上限时，可取为 \(\nu/|q|\) 的光滑函数直至 0。以下常数仅用有限多个缩放后符号半范数。

**核估计。** 频率 \(\lambda\) 的帽算子有统一的 \(L^\infty\to L^\infty\) 界，核在 \(z=x-y\) 的长轴频率方向分量宽 \(\lambda^{-1}\)，其余两分量宽 \((\lambda d)^{-1}\)，归一振幅 \(O(\lambda^3d^2)\)，尾部任意次幂衰减。绝对核及其经 \((1+\lambda d |z|)^k\) 加权者，作平均 \(f(x-bz)\)，\(0\le b\le1\)，皆满足一致 Schur 界。确因 \(|z|\lesssim 2^j/(\lambda d)\) 时，x 和 \(x-bz\) 的标架方向差至多 \(C2^{j/2}(\lambda d)^{-1/2}\lesssim C_c2^{j/2}d\)，可用后者方向固定的略宽矩形覆盖，次数损失由快速尾吸收。这使用 \(\lambda d^3\gtrsim1\)。所以在核绝对值下可对 \(f(x-bz)g(x-z)\) 用 Hölder 与 Schur 得通常乘积界。

令低帽投影为 \(P_m\)，高帽为 \(Q_m\)。高帽即使覆盖整个 \([c\nu,\infty)\)，也有
\[
                 \sum_m\|Q_m f\|_2^2\lesssim\|f\|_2^2. \tag{18}
\]
证明为按固定坐标方向的 d 帽 k 先切。每 x 处 k 与 m 相交的配对两向有界。在每个 k 的缩放角坐标与有界变量 \(\nu/|\eta|\) 上 Fourier 展开，得到快速可和的系数乘固定 Fourier 乘子，系数只支在相交的 \(x,k,m\) 上。逐 x 平方和后用 Plancherel 得证。对单一径向块 \(Q_{m,\lambda}\)，由 \(L^\infty\to \ell^\infty L^\infty\) 与 (18) 插值得 \(\sum_m\|Q_{m,\lambda}f\|_4^4\lesssim\|f_{\sim\lambda}\|_4^4\)。

**低波界。** 估计中 \(\ell_m^2\) 在空间 \(L^\infty\) 内取。由冻结每一点标架后作 Bernstein，再用同一固定坐标帽分解，得
\[
 \|P_m U\|_{L^4_t L^\infty_x}\lesssim \nu^{1/4}d^{1/2},\quad
 \|P_m U\|_{L^\infty_{t,x}\ell^2_m}\lesssim\sqrt\nu,\quad
 \|P_m U\|_{L^4_tL^\infty_x\ell^2_m}\lesssim\nu^{1/4}. \tag{19}
\]
最后一式用
\((\nu^3 d^2)^{1/4}(\sum_k\|U_{\nu,k}\|_4^2)^{1/2}
 \lesssim \nu^{3/4}\|U_{\sim\nu}\|_4\)（\(U_{\nu,k}\) 是固定坐标帽）。同理 F 满足
\[
 \|P_m F\|_{L^2_t L^\infty_x\ell^2_m}\lesssim \nu^{3/p}\|F\|_{L^2 L^p},
\]
因为 d 的幂次 \(4/p-1\ge0\)。

在对 \(P_m U\) 施加 \(e_\mu\) 时，用实际演化式替换 \(e_0 U\)，空间主部换成冻结的 \(i p_j\)。把全部误差除以 \(\nu\) 后，有
\[
 \|\mathrm{err}_{m}\|_{L^1_t L^\infty_x\ell^2_m}
    \lesssim \nu^{3/p-1}+\nu^{-1/4}d^{-7/6}
                    +\nu^{-1/2}d^{-1}. \tag{20}
\]
具体如下。用 \(X_0=\partial_t+V^a\partial_a\) 处理时间导，从而不对 U 的时间导作空间分块的交换。源项用 F 的界（乘 n 不影响）。标架符号求导给 \(O(d^{-1})\) 和 \(\|\partial E_\nu\|_{L^4 L^\infty}\lesssim\nu^{1/4}\)，与 (19) 第三界相乘再除 \(\nu\)，为末项。空间方向冻结矩阵的差值 \(O(\nu^{-1/2})\) 与带 \(\xi_a/\nu\) 的 (19) 相乘，也够用。其余项为 \(P_m(a\,\partial U)-a(x)P_m\partial U\)，a 为 n、E 或 V 的分量与乘积。U 在 \(\sim\nu\) 时，核一阶差分长度 \((\nu d)^{-1}\)，\(\partial a\in L^\infty L^6,\ \partial U_{\sim\nu}\in L^4\) 给单帽上界
\[
 \nu^{-1}(\nu d)^{-1}(\nu^3d^2)^{5/12}\nu^{1/2}
     \lesssim\nu^{-1/4}d^{-1/6}.
\]
差分线段参数 b 的损失 \(b^{-1/2}\) 可积。U 频率 \(\lambda\ll\nu\) 时仅 a 在 \(\sim\nu\) 能进，\(\|a_\nu\|_6\lesssim\nu^{-1},\ \|\partial U_\lambda\|_4\lesssim\lambda^{1/2}\)。\(\lambda\gg\nu\) 时只 a 在 \(\sim\lambda\) 能进，乘积付 \(\lambda^{-1/2}\)。两者求和均不更坏。再按帽数付 \(d^{-1}\) 得 (20)。同理 \(P_m U\) 的非横向部分用 \(p\) 缩并并除 \(|p|\)，以 \(\operatorname{div}U\) 替代 F，仍有 (20) 的误差。低波的反对称部和迹部直接用 \(W^{1,p}\)。

**高投影交换。** 对高帽算子（或只作用于 W 第二指标的矩阵帽算子），有
\[
 \|[e_\mu,Q_m]W\|_{\ell^2_m L^2_{t,x}}\lesssim d^{-5/2}. \tag{21}
\]
以下给出 §3.2 的定量化。每个标架频率导数付 \(d^{-1}\)。低高 Taylor 余项的核二阶矩估计可改用
\[
 \min((\lambda d)^{-2}\nu'^{1/2}\lambda^{1/2},
            (\lambda d)^{-1}\nu'^{-1/2}\lambda^{1/2})\lambda
 =\min(d^{-2}(\nu'/\lambda)^{1/2},d^{-1}(\lambda/\nu')^{1/2}),
\]
这里 \(\nu'\) 是系数频率，第二项只用核一阶差。几何核在 \(\nu'/\lambda=d\) 达峰，卷积代价 \(O(d^{-3/2})\)。高低及可比余项至多 \(O(d^{-1})\)，因为乘积外 Q 在 L² 有界。主项移 C 到算子内时，低高误差同样取核一阶差和零阶两者较小（算子本来已带 \(d^{-1}\)），仍为同一个几何核。

§3.2 中先将乘子内 \(e_l^b\) 冻结的误差，在此不直接套用无角度记录的 Calderón 定理。把 \(C^a\partial_a |D|^{-1}\) 后的角乘子记为 \(M\)，其符号至多 \(O(d^{-1})\)。比较 \(C M(e_l^b\partial_b A)\) 与 \(C e_l^b M\partial_b A\)。在 A 频率 \(\lambda\) 与较低的 e 频率 \(\nu'\ll\lambda\) 上，可用
\[
 \|C\|_{L^\infty L^6}\,
 \|[M,e_l^b]\partial_b A_\lambda\|_{L^2 L^3}
 \lesssim d^{-1}\min((\lambda d)^{-1},1)
      \|\partial e_{<\lambda}\|_{L^\infty L^6}
      \|\partial A_\lambda\|_{L^2 L^6}.
\]
仅此界不能直接求和。可改用 \(\partial e\in L^\infty L^6\)、\(C\in L^\infty L^6\)、\(A_\lambda\in L^4\) 后，按 Bernstein 付 \(\lambda^{1/4}\) 把 \(A_\lambda\) 提至 \(L^4_t L^6_x\)，得 \(O(d^{-2}\lambda^{-1/4})\)。取此界 \(O(d^{-2}\lambda^{-1/4})\) 即足够，因 \(\lambda\gtrsim c\nu\gg d^{-2}\)，求和后小于 \(O_c(d^{-3/2})\)。若 e 在比较高的频率 \(\nu'\gtrsim\lambda\)，考察 \(M(e_{\nu'}\partial A_\lambda)\) 和 \(e_{\nu'} M\partial A_\lambda\)。前者需要 M 从 L³ 到 L³ 的界，逐输出块 \(\rho\gtrsim c\nu\) 用单块核给 \(O(d^{-1})\)，再乘 \((\nu')^{-1}\lambda^{3/4}\) 求和，\(\rho\le C\nu'\) 的对数由负幂吸收。后者直接用输入块的核。由此每帽代价至多 \(O_c(d^{-3/2})\)，乘 \(d^{-1}\) 即 (21)。时间方向 n 与 \(X_0\) 同样先写成左端 \(X_0\)，涉及 \(n^{-1}\) 的项按 \(e_0 W=i\operatorname{curl}W+G\) 换去，G 用 (18)。



### 4.3　第二指标正规形

令 \(J(v)=i v\times\)，Hermitian，非零特征值为 \(\pm|v|\)，谱投影为 \(\Pi_s(v)\)。按 \(\partial_a\) 的符号为 \(i\xi_a\)，\(i\operatorname{curl}\) 的符号是 \(iJ(v)\)。若 W 对称、无迹且 \(v^j W_{ja}=0\)，则它是 \(m_s(v)\otimes m_s(v)\) 的线性组合，\(m_s\) 为 J 的单位特征向量。因此在第二指标投影后，第一指标的 J 乘法恰为相同的特征值。低波取螺旋度 l 的 TT 投影 \(U_l\)。在 \(|p|\sim\nu,\ |q|,|z=p+q|\gtrsim c\nu\) 取修正符号
\[
 {\cal M}(p,q)[U]=
  \frac{\Pi_{s'}(z) U_l \Pi_s(q)}
       {i(\sigma l |p|+s|q|-s'|z|)}. \tag{22}
\]
矩阵作用在 W 的第二指标，保留第一个指标。按 l、s、s' 求和。分母仅在三角等号的方向附近能小。把 p 与 q 的方向距同向或反向的较小角按二进 d 分块，\(d\gtrsim h\)。此时 \(\nu{\cal M}\) 在 d 帽缩放后有一致光滑界。三角缺损有理化给最小分母 \(\gtrsim_c\nu d^2\)，当分母趋零，带符号的三个方向 \(\sigma l\hat p,s\hat q,s'\hat z\) 趋于同一方向，分子包含 \(m_{s'}(z)^*m_l(p)\) 与 \(m_l(p)^\mathsf{T}m_s(q)\)。两者中至少一项为 \(O_c(d^2)\)，因自旋一极化内积模为 \((1\pm\cos\angle)/2\)。缩放角变量微分不损失阶数，亦可用光滑投影矩阵在共线处的一阶 Taylor 消失。径向在 \(\nu/|q|=0\) 处先有理化 \(|q|-|q+p|\)。在最内角 \(d\lesssim h\) 只将可能小分母的分支留作余项，其分子 \(O_c(h^2)\)，其余分支仍用光滑修正。

按配对帽的缩放变量 Fourier 展开即为快速可和的 \(P_m U\) 乘 \(Q_{m'}W\)，系数为常数，配对次数有界。空间算子严格取左量子化，p、q 在同一 x 处求值。修正项为 \(\int {\cal M}[U,W]\cdot\overline W\,dA_t\)，配合固定截断，\(dA_t\) 是类空片体积。由 (18),(19)，其绝对值 \(O_c(\nu^{-1/2})\) 每个 d。散度定理用于双线性输出和第三因子的 Maxwell 流。因为矩阵只作用在第二指标，第一指标的 J 与它精确交换。对低波导数用 (20)，高波导数用 (21) 和 G，故主部是
\[
 i\sigma l |p|\,{\cal M}[U]W
          -i\,{\cal M}[U](J(p)W). \tag{23}
\]
第二项中的 \(-iJ(p)\) 可写作 \(iJ(q)-iJ(z)\)。若输入 W 横于 q、第三因子横于 z，由上述两指标关系，(23) 的配对恰给 \(\Pi_{s'}(z)U_l\Pi_s(q)\) 的配对。估计误差时用 \(J(p)\) 本身有界于 \(O(\nu)\)。把有界的双线性型 (23) 减去分子型，它在两个横向子空间的直积上严格为零，故差可分为含输入或输出纵向投影的两项，系数仍为一致光滑的帽符号。这样不损失 \(|q|/\nu\)。

低波求导项由 (20) 与 (18)、第三因子 L² 控制。高波求导误差由 \(\nu^{-1/2}d^{-5/2}\) 控制，使用 (19),(21)。体积散度及测试项仅 \(O_c(\nu^{-1/2})\)。最内角帽未修正的部分以 (19) 第一界和 (18) 估计，按 m 的和用 Cauchy 付 \(h^{-1}\)，总量
\[
               O_c(h^2\nu^{1/4} h^{1/2} h^{-1})
                  = O_c(\nu^{-1/200}).
\]
这里不必先把第三个 W 切成对应角帽。

### 4.4　横向误差与极低输出

对称无迹张量的非横向部分是其与单位频率缩并的光滑线性函数。低波适用 (20)。对高输入先按 \(\lambda\gtrsim c\nu\) 切成径向块。每帽的 \(Q_{m,\lambda}\) 乘 \(\hat q_i W_{ia}\) 的左量子化在 L² 受控于
\(O_c(\lambda^{-1/2}+(\lambda d)^{-3/4})\)。事实上冻结的 \(E_i^b(x)\eta_b/\lambda\) 换成作用在输入的 \(e_i/\lambda\)，用 \(\operatorname{div}W\in L^\infty L^{3/2}\) 经单块 Bernstein 到 L²，付 \(\lambda^{-1/2}\)。交换误差积分分部一次，系数差用 \(\|\partial E\|_X\) 给的 \(\|E\|_{L^4_t C_x^{3/4}}\lesssim1\) 和绝对核矩，付 \((\lambda d)^{-3/4}\)。Hölder 界由二进 Bernstein 后在给定距离两侧求和，或取稍小指数。导数落在 E 上则 \(\partial E\cdot W\) 同属 \(L^\infty L^{3/2}\)。因此整个输入误差按帽求和并配低波与第三因子为
\[
 \lesssim_c\nu^{1/4}\sum_{\lambda\gtrsim c\nu}d^{-1}
      [\lambda^{-1/2}+(\lambda d)^{-3/4}].
\]

输出不需要在应用 (22) 前切角。含纵向项的符号有 \(z_i/|z|\) 与 \(\overline W_{ia}\) 缩并。换 \(z_i\) 为 \(E_i^b(\xi+\eta)_b\) 的误差付 \(O_c(\nu^{-1/2}\nu/\lambda)\)，其余帽函数缩放后有界，乘 (19) 第一界、(18) 再付 \(d^{-1}\) 足够。对 \(\xi+\eta\) 积分分部，得 \(\operatorname{div}\overline W\) 及系数导数项，整体有 \(\lambda^{-1}\)。系数求导至多付 \(d^{-1}\partial e\)，含体积元和 \(E_\nu\) 的导数。用
\[
 \|P_m U\|_{\ell^2_m L^4_tL^{12}_x}\lesssim d^{-2/3},\qquad
 \|Q_{m,\lambda} W\|_{\ell^2_m L^4_{t,x}}\lesssim d^{-1/2}\lambda^{1/2} b_\lambda .
\]
第一式用单帽 \(L^4\to L^{12}\) 的核界，每帽至多 \(d^{1/3}\)，再付帽数平方根。故系数项与 \(\partial e\in L^\infty L^6,\ W\in L^\infty L^2\) 配对至多 \(O_c(\lambda^{-1/2}d^{-13/6})\)。\(\operatorname{div}\overline W\) 用 \(L^\infty L^{3/2}\) 与同一 \(L^{12}\)、\(L^4\) 配对，更易。所有显示次数在 \(d\ge\nu^{-17/100}\) 都给严格二进可和性。

极低输入 \(|q|\lesssim c\nu\) 直接用 \(L^4,L^4,L^2\)，二进卷积给 \(O(\sqrt c)\)。极低输出 \(|z|\lesssim c\nu\) 时 \(|q|\sim\nu\)，该截断在角分解之前单独处理。将截断自变量换成 \(E(x)(\xi+\eta)\)，误差对固定 c 是 \(O_c(\nu^{-1/2})\)，在固定坐标双频 \(\sim\nu\) 上作平滑 Fourier 展开，再用 \(L^4,L^4,L^2\) 即得可和。剩余符号是低波径向截断乘一个输出变量的低通，两者 x 依赖皆由 E 给出。按坐标频率插入输出第三因子 \(\lesssim Cc\nu\) 的截断，C 与 c 无关。更高频的配对仅来自符号（并计体积元、测试函数）的 x 高频 \(\gtrsim Cc\nu\)，因为 \(|\xi+\eta|\lesssim c\nu\)，故其 Fourier 展开系数同样有 \(O_c(\nu^{-1/2})\) 的可和增益，使用 E 的空间半阶 Hölder 界。留下的主项核为两个归一化 Schwartz 主控核的迭代，宽度 \(\nu^{-1},(c\nu)^{-1}\)，取绝对值亦有与 c 无关的 \(L^4\times L^2\to L^{4/3}\) 界。第三因子低频取 L⁴，二进求和仅 \(O(\sqrt c)\)。

最后取低波 U 的二进分解。若每频率用 \(E_\nu\) 划分，和不精确。可先用共同 E 的径向分解，再将每项改成 \(E_\nu\)，误差 \(O(\nu^{-1/2}\|U_{\sim\nu}\|_{L^4L^\infty})=O(\nu^{-1/4})\)，用固定方向 Fourier 展开或核 Bernstein。取大 \(\nu\) 的尾部，所有带严格负幂的项之和随下截断升高而消失。固定有限个低块由 \(U\to0\) 在 \(L^2_{t,x}\) 中成立。最后 \(c\to0\)，即得到 (17) 的候选证明。

**目前强度。** 这是在 §4.1 条件下的论证，并没有断言直接把整个真空解放入这个类。它依赖 §3.2–4.2 的角交换估计、各投影的局部化和第二指标处理。尤其局部等式的 Fourier 展开需要在有余量的大块取外截断，算子与截断的尾部须保留。

### 4.5　补足指标与空间调和坐标的检验

**一项需加强的假设。** (12) 只涉及固定角投影，故其中 \(W_{\rm lo}\in L^\infty L^3\) 已足。定量式 (21) 用随角宽变化的全径向乘子，若仅知该 L³ 条件，直接套用固定角乘子定理没有记录所需的角度代价。在 E4 的条件中加上 \(W_{\rm lo}\in L^2_t W^{1,14/9}_x\) 即可。此时 \(\sum_{\lambda}\|P_\lambda W_{\rm lo}\|_{L^2 L^3}\lesssim1\)（高块幂次 \(-1/14\)），故 \(m_j\) 的各径向块只付 \(d^{-1}\) 再求和。实际曲率 \(W_{\rm lo}=O(A^2)\)，因 \(A\in L^2 L^7,\ \partial A\in L^\infty L^2\) 满足加强条件。§4.1 的第 1 项中时间导数只用 \(\partial_t E\)，n 和 V 只用空间导数。

**调和坐标。** 下面说明如何在额外全局坐标条件下补足 X 输入。设小曲率 KRS 盒整体为 \(\mathbb R^3\) 的极大叶状，且有光滑随 t 变化的渐近线性调和函数 \(y^a\)，渐近导数为恒等，\(V^a=nT y^a\) 趋零。设 \(dy^a\) 的协变一、二阶导在各片上有限 L²，允许先验大。外部光滑 AF 条件用于分部，不是对弱延拓图卡的假设。此段只在这些条件下讨论，不另断言任意局部盘具备它们。

令 \(E_i^a=e_i y^a\)。对固定 a 有
\[
 e_i E_j^a-e_j E_i^a=C_{ij}^k E_k^a,\qquad
 e_i E_i^a=A_i{}^k{}_i E_k^a .
\]
两方程给
\[
 \|\partial E\|_2\lesssim\|A\|_2\|E\|_\infty,\qquad
 \|\partial^2 E\|_2\lesssim
    \|\partial A\|_2\|E\|_\infty+\|A\|_3\|\partial E\|_6.
\]
第一式直接展开 curl、div 的 L² 平方，交叉项分部交换求导，出现 \(\int |A||E||\partial E|\)，用 Cauchy。第二式对 \(e_b E\) 重复，交换系数为 A。用片上 Sobolev 和小性吸收，得两界均为 \(O(\epsilon)\|E\|_\infty\)，于是 E 与空间常矩阵的 \(L^\infty\) 距离为同阶小量（由 \(L^6\) 齐次 Sobolev 和局部 Morrey，常数模去）。这里齐次 Sobolev 若只在紧支函数上给出，可在 AF 端用 \(\partial E\in L^2\) 得 E 减常数后在 \(L^6\)，再截断极限。因渐近正交，常矩阵为正交，故 E 和逆一致有界。y 为到 \(\mathbb R^3\) 的真局部微分同胚，故为坐标。可在坐标中使用常规 LP 分解。二阶空间导的界在坐标中由 \(\partial E\in L^4\) 同样成立。

由 \(\Delta y^a=0\) 对时间求导、极大条件和动量约束，
\(\Delta V^a=O(n k\nabla^2 y^a + k\,dn\,dy^a)\)，故在局部有 \(W^{2,3}\) 界。一致的 V 零阶界须固定调和常数，若有上述 AF 归一化且 \(dk,\nabla^2y,dn\) 的 L² 及 L⁶ 输入适用，则源项在 \(L^{6/5}\cap L^3\)，能量和局部椭圆估计即可。空间 \(\partial V\) 在局部 X，因 \(W^{1,3}\) 到 X 的高频付 \(\lambda^{-1/4}\)。n 满足 \(\Delta n=n|k|^2\)，同理。另有 \(dn\in L^1_t L^\infty\) 由 KRS 的 \(L^2_t L^7_x\) 插得；若 (11) 所需 \(L^2_t L^\infty\) 用到，则 \(k\in L^4_t L^{84/13}\)（在 \(L^\infty L^6\) 与 \(L^2 L^7\) 间插值），故 \(n|k|^2\in L^2 L^{42/13}\)，亦足。

**提升到 X。** 在内区 \(A=\operatorname{curl}B+E_{\rm rem}\)，\(\partial B\) 的 X 界用 §3.2 末段，余项为 KRS 的空间椭圆余项。若 \(\partial E_{\rm rem}\in L^\infty L^3\)，空间余项直接足够。由上面的 div–curl 方程对 E 作空间 \(P_\lambda\)，应用同一一阶能量估计于 \(P_\lambda E\)。余项仅有普通乘积和 \([e_i,P_\lambda]E\)。后者由核差及 \(\partial E\in L^\infty L^6\) 在 \(L^\infty L^3\) 是 \(O(\lambda^{-1})\)，但它不严格落在该频带，故在对 \(P_\lambda E\) 作 L⁴ 估计时可改用如下局部冻系数法。

在固定小球上把 div–curl 系数换成常矩阵 \(E(x_*)\)。差 \(o(1)\|\partial P_\lambda E\|_4\) 用标准常系数 L⁴ Hodge 估计吸收。低频系数部分的交换子在第一因子频率 \(<\lambda/8\) 时支于 \(O(\lambda)\)，上面的 L³ 估计升 L⁴ 仅付 \(\lambda^{1/4}\)。高频系数部分，\(P_\lambda(E_{\gtrsim\lambda}\partial E)\) 同样 \(O(\lambda^{-3/4})\) 于 L⁴；\(E_{\gtrsim\lambda}\partial P_\lambda E\) 直接用 \(L^{12}\times L^6\)，前者由单块 Bernstein 与 \(\partial E\in L^6\) 求和为 \(O(\lambda^{-3/4})\)。右边 \(P_\lambda(A E)\) 由 \(A\in X\) 与同一高低分解控制。固定截断引入的只是零阶项。故 \(\partial_x E\in X\)。再由 \(e_0 E_i^a=e_i(V^a/n)+[e_0,e_i]y^a\) 得 \(\partial_t E\in X\)，此处 \(A_0\in L^\infty W^{1,3}\)。这段阐明空间二阶度量界以外还用到了什么。

### 4.6　高频尾部与曲率缺陷流的条件后果

上面的推导对固定测试函数实际只在处理有限低频时用了 \(U\to0\)。若不设趋零，也给
\[
 \lim_{N\to\infty}\sup_n
   \left|\int \psi (U_n)_{\ge N,ab}\, W_{n,ia}\overline{W_{n,ib}}\,dV_n\right|=0
\]
的候选论证，这里高通为相同标架二进尾部。极低截断的 \(O(\sqrt c)\) 界对前缀或尾部均成立。若 \(U_n\) 低频强收敛到光滑 \(U_\infty\)，标架一致收敛，则上式给相应乘积配对中以光滑 \(U_\infty\) 替换 \(U_n\) 的结论。强收敛足以在有限块上用空间平滑后的 \(L_t^1L_x^\infty\)。

特别地在 §4.1 全部输入且 \(W_{\rm lo}\) 满足 §4.5 的盒中，若 \(A_n\to0\) 于局部时空 L²，\(dn_n\to0\) 于局部 \(L_t^1 L_x^\infty\)，标架一致收敛到常标架，则 (17) 使 Bel–Robinson 能流
\[
      J_n^\mu=-Q_n{}^\mu{}_{\alpha\beta\gamma}
          T_n^\alpha T_n^\beta T_n^\gamma
\]
的极限满足 \(\partial_\mu J^\mu=0\)（以坐标密度作弱极限）。确因真空散度恒等式给出的误差只有 \(k^{ij}Q_{ij00}\) 和 lapse 梯度配对，前者用极大条件及 \(k=(q-\bar q)/(2i)\) 归入 (17)。即使此后果成立，也允许非零的自由传输能量。它不蕴含首点消失，不给多尺度蓝移的累积上界。

### 4.7　当前实质风险

- §3–4 属高频路线的候选，需核查每项 KRS 输入、角变标架交换子和双线性正规形在带边界盒中的转接。不能将 (17) 当作原延拓门槛下的无条件结论。
- 普通导数的临界小性并不直接给出大块上适用 KRS 的曲率数据。若从坏点选取小曲率盒再放大，仍需证明回到相邻尺度时不能以任意多的盒串联来补偿单盒小增益。单盒内高频三线性配对趋零不等于多尺度迭代能闭合。
- §1 的每尺度下界与 §2 的端点恒等式都不依赖 §3–4，故即使正规形候选被否，也应分开保留。

## 5　检验与边界

**(9) 的对数对数损失在纯标量层面是尖锐的。** 在单位欧氏盘，取 \(0<\delta<1/4\)，\(a>0\)，
\[
 L_\delta=\log(e/\sqrt{|y|^2+\delta^2}),\qquad
 b=a\log L_\delta,\quad Y=2\,db,\quad\mu=-\Delta b.
\]
因 \(\Delta L_\delta=-2\delta^2/(|y|^2+\delta^2)^2\le0\)，有
\(\mu\ge |db|^2/a,\ \Delta b=\mu+\operatorname{div}Y,\ |Y|^2\le4a\mu\)。
外环有界，\(\int\mu\) 由径向通量一致有界，而中心值为 \(a\log\log(e/\delta)\)。故仅靠 (8) 的单端不等式，即使其余几何项全零，也不能把正向尖峰界换成常数。此例未实现为真空零管。真正的进一步限制可能来自两个端点使用同一 \(\zeta\) 和 \(\mu_i dA_i\)，不能独立指定。

**(5) 的双端版。** 对固定标号协向量 \(\alpha,\beta\) 作极化，有
\[
 \int_0^1\langle A_0\alpha,A_1\beta\rangle_s\,dA_s\,ds
 =\tfrac12(\langle\alpha,\beta\rangle_0 dA_0+
              \langle\alpha,\beta\rangle_1 dA_1).
\]
理由是 \(A_0-A_1=\chi\)，而 \(\int\chi^2 dA ds\) 根据 (5) 前面的矩阵微分式等于 \((\theta_0\gamma_0^{-1}dA_0-\theta_1\gamma_1^{-1}dA_1)/2\)。两矩阵都是同一个自伴算子的多项式，故极化无反对称项。

于是取 \(M_i=\sqrt{\det\gamma_i}\gamma_i^{-1}\)，若 \(\lambda,\lambda^{-1}\) 是 \(M_0^{-1}M_1\) 的两个特征值，Cauchy 给出
\[
   4c_0c_1\ge \lambda+\lambda^{-1}+2 .
\]
更细地，把两端 \(Y_i\) 当成密度 \(Z_i=Y_i\sqrt{\det\gamma_i}\)，设 \(\mu=\mu_i\sqrt{\det\gamma_i}\)。则对任意 \(\alpha,\beta\)
\[
  |\alpha(Z_0)+\beta(Z_1)|^2
  \le4\mu\left(c_0 M_0[\alpha,\alpha]+(M_0+M_1)[\alpha,\beta]
                          +c_1 M_1[\beta,\beta]\right). \tag{24}
\]
若双端同一标号均等温，令 \(w_1=G,\ w_0=tG,\ t>-1\) 为两端 Green 测试，\(-\mu(w_0+w_1)+dw_0(Z_0)+dw_1(Z_1)\) 的上界系数从 \(c_1\) 变为
\[
       (c_1+2t+c_0t^2)/(1+t).
\]
对常数 \(c_i\) 优化为 \(2(1-c_0)+2\sqrt{c_0(c_0+c_1-2)}\)。当 \(c_1\to\infty\) 而 \(c_0c_1\) 有界时，单看此项仍有界。但 t 可很大，乘在初端及 D 项上的代价不能省去。若 \(c_i\) 依标号变化，亦不能把最佳常数逐点代入，因测试函数要另付导数。

**随半径变化的消去。** 在上段的共同等温盘上，令 \(l=\log(1/r)\)，内环截止 \(l=L\)。若 \(H(l)\ge1\) 满足各圆上 \(c_1\le H,\ c_0 H\le C\)，取 \(w_1=l\)，在 \(l\ge1\) 取
\[
       w_0+w_1=2+\int_1^l (1+H(s))ds=:W(l).
\]
于是 \(w_0'=H,\ w_1'=1\)，(24) 将这两端的 \(\mu,Z_i\) 代价控制到
\[
  2\pi\int_1^L \frac{c_0 H^2+2H+c_1}{W}\,dl
  \lesssim_C \log \frac{W(L)}{2}.
\]
第一项中 \(c_i\) 可取圆周上界。内盘两权保持常数，外圈在 \(1/2<l<1\) 以平方截断连接至零，若该圈 \(c_i\) 有界则仅多有界代价。可先用 Lipschitz 测试，再用逼近。特别若 \((K_0+\operatorname{div}\zeta_0+D_0)dA_0\) 非正，则该初端加权积分不增加终端 \(b_1\) 的上界。若 H 至多按 l 的幂增长，这一方法仍付对数对数而不要求 \(c_1\) 本身有界。这是有条件的补强，未给出一般真空中的 H。


这里甚至只须终端等温坐标。两条 H 条件给 \(c_0c_1\le C\)，由 (24) 前的畸变界，\(M_0\) 相对于 \(M_1=I\) 一致可比，故上述积分代价只多一个取决于 C 的常数。初端符号条件按密度不变，亦无需初端的等温坐标。

若 \(H(l)\le C(1+l)^N\)，则 \(w_0\) 在终端坐标的每个有限 \(L^q(dy)\) 中一致有界。因而初端非正条件可换为其正部密度属于某个 \(L^p(dy)\)，\(p>1\)。具体地，设 \(F_0=(K_0+\operatorname{div}\zeta_0+D_0)dA_0/dy\)，在终端单位等温盘有
\[
 \fint_{|y|=e^{-L}}(b_1+\sigma_1)
 \lesssim 1+\log(2+L)+\|F_0^+\|_p+
 \|(D_1dA_1/dy)^+\|_p+
 \sqrt{L}\|\zeta_1^\circ\|_2+
 \|b_1+\sigma_1\|_{L^1(1/2<l<1)} .
\]
这是直接取 \(w_1=\min(l,L)\) 的圆周版本，左边由内截断的分布 Laplace 算子取得。挠率用欧氏分量的 L²。全式对任意光滑真空零管满足上列定量条件时成立，所得为终端的正向尖峰界。

**§1 的逐点 C⁰ 补强。** 若只假设连续非退化延拓，任一首点仍满足
\[
        r^{2m-4}\int_{A_r}|\partial^m g|^2\longrightarrow\infty
               \qquad(m\ge3).
\]
在 §1.3 取 \(c_r=\eta\)，用 \(L^2=o(1)\) 代替 \(H^1=o(r^{1/2})\) 即可，插值指数换成 \((2+\delta)/m\)。特别切面不可微或类光、任何幂间隙都不存在的首点也不能有有界的相似尺度锥板序列。更一般地，若
\(e_r=r^{-2}\int_{B^4_{10r}}|\partial\tilde g|^2\to0\)，则
\[
 (1+r^{2m-4}\!\int_{A_r}|\partial^m g|^2)
        e_r^{(m-2-\delta)/(1+\delta)}\gtrsim_{m,\delta}1.
\]
这条最适合代入有独立维数下界的首点集。

**异常集的维数。** 固定延拓图卡，在 W¹˒² 门槛下令
\[
 E_{m,a}=\{p\text{ 首点}:\ 
   \liminf_{r\to0}\log(1+r^{2m-4}\!\int_{A_r(p)}|\partial^m g|^2)/
                            \log(1/r)\le a\}.
\]
则
\(\dim_{\rm H} E_{m,a}\le\min(3,2+a/(m-2))\)。
事实上给定 \(b>2+a/(m-2)\)，选 \(\delta>0\) 小使
\(a<(b-2)(m-2-\delta)/(1+\delta)\)。若 \(\int_{B^4_\rho(p)}|\partial\tilde g|^2=o(\rho^b)\)，上条估计排除 p 属 \(E_{m,a}\)。余点集的 \(H^b\) 测度为零，由有限能量在 Lipschitz 图为零和 Vitali 覆盖即得。在不同 p 使用规范化图时，仅需逐点有限的线性坐标比较常数。特别对给定 \(\beta>1\)，若沿同一序列逐阶满足 \(\sup_{A_r}|\partial^j g|\lesssim_j r^{-j\beta}\)，这类首点的 Hausdorff 维数至多 \(2\beta\)，由 \(a=2m(\beta-1)\) 后令 m 趋无穷得到。

### 5.1　抵消两端的共同源，直接估频率比

在同一生成线标号 y 下两端均为等温盘时，令 \(B=(b_1+\sigma_1)-(b_0+\sigma_0)\)。由 (8) 相减，
\[
 \Delta_{\rm eucl} B=\operatorname{div}_{\rm eucl}
              (Z_1-Z_0-\zeta_1^\circ+\zeta_0^\circ),
 \qquad |Z_1-Z_0|^2\le
 4\mu(c_0+c_1-2)=2\mu\int_0^1|\chi|^2ds .
\]
右边的共同 \(\mu,D\) 源完全消失，末式由 (24) 取相反协向量及仿射 Raychaudhuri。故在单位盘若
\(\int\mu\int_0^1|\chi|^2ds\,dy\le C\)，且两端参考挠率的 L² 范数有界，取 (9) 的圆周测试得到
\[
 \left|\fint_{|y|=e^{-L}} B\right|
 \lesssim\|B\|_{L^1(1/2<l<1)}+O_C(\sqrt L).
\]
这里 C 亦包括挠率的界。这直接估计双向频率比，经端点等温因子修正，不要求单独估任一端的仿射归一化。共同等温并非一般成立，它等价于端点标号变换保角。

若仅终端等温，令 \(B=b_1-b_0+\sigma_1\)，则
\[
 \Delta B=K_0\sqrt{\det\gamma_0}
  +\operatorname{div}\big[Z_1-Z_0+(M_0-I)db_0
               +M_0\zeta_0^\circ-\zeta_1^\circ\big].
\]
又 \(|Z_1-Z_0|^2\le4\mu\,\|(c_0-1)M_0+(c_1-1)I\|\)。
因此统一的初端 \(H^{-1}\) 曲率密度、L² 的 \((M_0-I)db_0\) 和参考挠率项界，加上这个 \(\mu\) 加权畸变的 L¹ 界，也给相同双向估计。若 \(c_0,c_1\) 一致有界，(24) 前的畸变界使 \(M_0\) 一致有界，上述加权项仅需内盘的 \(\mu\) 总量。取初端仿射尺度为参考时 \(b_0=0\)，再由 (6) 代平方截断 w，吸收 \(2\zeta\cdot A_0dw\) 的一半，得到
\[
 \int w\mu\le2\int w(D_0+K_0+\operatorname{div}\zeta_0)dA_0+
      4\int c_0 |dw|^2/w\,dA_0 .
\]
所以只需 D 的单侧总量界及初端几何即可控制 \(\mu\)。这些测量均取在相应大一圈的单位盘。

**平直检验。** 在 Minkowski 出射圆锥上取 \(r=r_0+s v(y)\)，\(r_0>0,\ v>0\)，最后 \(r_1=r_0+v\)。则 \(L=v(\partial_t+\partial_r)\)，\(\chi^\sharp=(v/r)I,\ \zeta=(r_0/r)d\log v\)。在单位天球的等温标号中
\[
 c_0=r_1/r_0,\quad c_1=r_0/r_1,\quad
 \mu=(r_0/r_1)|d\log v|^2,\quad
 Z_0=2d\log v,\quad Z_1=2(r_0/r_1)d\log v .
\]
右侧范数及矢量与协向量的对应使用平直标号。故 (24) 的常数在真空中已可取等（两测试协向量选平行于 \(d\log v\)）。该例的终端截面不是固定时刻，提醒不能把坐标切割导致的挠率当作引力波本身。

### 5.2　由首点频率到紧壳总量

设首点集含正三维测度紧子集 F，且对共同图卡中固定时间竖线和同一过去锥定义，闭深度区间的锥板并集紧含内部。可在正测度可测首点集上选择这样的 F，方法为将中心到每个有理闭深度区间上的紧锥板视为取值紧集的可测映射，再用 Lusin 和对角交取得连续限制。可测性来自局部开时序关系，亦可先取稍大的开深度区间的时序过去闭包。固定图卡无需逐点归一，因为 §1 的近 Minkowski 常数只需统一小（平均值 \(c_r\) 改为在 \(\tilde g(p)\) 附近，约化方程按相应常系数背景）。记 \(A_r(F)=\bigcup_{p\in F} A_r(p)\)。则 (1) 和 Fatou 给
\[
 r^{2m-1+(m-2-\delta)/(1+\delta)}
         \int_{A_r(F)}|\partial^m g|^2\longrightarrow+\infty .
\]
这是因为每个时空点被覆盖的中心三维测度至多 \(C r^3\)。尤其下界集中在每个固定 r 的紧集上，并非直接取到边界的无穷范数。尚无把壳的紧性余量与 r 的幂统一相比的理由。

定量地置 \(b=(m-2-\delta)/(1+\delta)\)，\(P=H^3(F)>0\)，\(J(r)=\int_{\operatorname{dist}(z,F)<Cr}|\partial\tilde g|^2 dz\)。覆盖重数也给
\(\int_F e_{p,r}\,dH^3(p)\le C rJ(r)\)。
由 §1.3 及上面的逐点改写，在足够小 r 上
\[
  P+C r^{2m-1}\int_{A_r(F)}|\partial^m g|^2
       \gtrsim P^{1+b}(rJ(r))^{-b}.
\]
确因 (1) 之前的延拓与存在小性常数仅依赖统一图卡数据；左边为积分上界，逐点下界由 \(e_{p,r}^{-b}\) 给出，积分用凸性。这个加强把三维零密度量化为整个薄邻域的联络预算，不涉及最近边界点距离。

## 6　本轮结论与后续判断

1. **最直接适用于原题的结论为 E1。** 只要是真首点，不论有无类空间隙，过去锥壳上的高阶坐标能量不能有界于相似尺度。加 \(W^{1,2}\) 后每个三维典型首点有 \(3/2\) 的逐尺度频率下界。§5 给出例外集的维数和薄邻域预算。依赖局部约化 Einstein 的 \(H^{2+}\) 存在性、Sobolev 延拓与光滑 Cauchy 发展极大性。首个断点是无法排除高频集中，尤其可以紧贴过去锥的类光方向。
2. **E2 是在真空区成立的精确零管公式。** 不要求弱边界本身被光滑生成元覆盖。它给出单侧和双侧蓝移界的充分条件，并展示两个端点的共同能量源如何在频率比中消去。任意首点不存在预先给定的固定尺度无割管，实际动态射线也可以越过割点。因此目前不能把所有来自 §1 的必要高频送入这个估计。
3. **E3–E4 是独立的条件候选。** 正交标架角乘子利用对易的横向结构；自对偶连接有反对称零型抵消；第二指标修正避开与第一指标主符号换序。即使所有局部输入均补成，这只是在受控曲率盒中消去高频能量变化的主项，尚不足以排除任意跨尺度发展。
4. **本轮没有正面证明或否定。** 上述结论对泛型性没有作出假设，也没有把特别假设下的非延拓计作全题解答。未另做优先权结论。

**局部反检。** 取平直时空的非极大下半部，以光滑内域时间坐标变换写
\[
 g=-a(t)^2dt^2+dx^2,\qquad
 a(t)=1+|t|^3\sin(|t|^{-2}),\quad t<0
\]
（只在 0 附近，向下作正常光滑截断）。过 \(t=0\) 令 \(a=1\)。这是连续非退化且联络本质有界的延拓，图卡内所有边界点都是首点。对 \(m\ge3\)，主项
\(|\partial_t^m g_{00}|\) 是 \(|t|^{3-3m}\) 乘非零正弦或余弦与常数，余项至少多两次幂。积分的平方振荡均值有正下界，故
\(r^{2m-4}\int_{A_r}|\partial^m g|^2\asymp r^{6-4m}\)。
这完全满足 E1 的下界而曲率为零。该时空经 \(dT=a\,dt\) 即可光滑发展，更不能当作原题反例。它说明即使得到了锥板高频下界，仍须用极大性或从规范无关的曲率量上排除奇性；仅看某个延拓图卡的高频无法作逆向判定。

同一反检可使切面几乎处处类光且没有任何边界生成元。取 Claude H2 引理 L1 的 1-Lipschitz 图 \(f(x)=\int_0^{x^1}(2\,{\bf1}_A-1)\,ds\)，A 及补集在每个区间有正测度。令 d 由 \(t=(\phi_d*f)(x)-2d\) 定义，\(\phi\) 为单位球内非负光滑概率核。\(|\partial_d(\phi_d*f)|\le1\)，故下图中 d 正、光滑且可比于 \(f-t\)，\(-d_t\in[1/3,1]\)，\(|D^j d|\lesssim_j d^{1-j}\)。改用 \(T=t+d^6\sin(d^{-2})\)，只在小 d 处使用，图上及其上方令 \(T=t\)。变换为 \(C^{1,1}\) 且内部光滑，故拉回平直度量仍满足门槛，保持无生成元性质。锥板中心固定小比例半径的子柱上 \(d\asymp r\)，同样用 d 代 t 作一维积分，主导项来自时间变换的 \(m+1\) 阶导数，给同一 \(r^{6-4m}\) 下界。故关于图卡高频逆推的限制也确实见于本席所关心的类光首点形状。

**额外正则性的指数校验。** 若图卡中联络另属 \(L^p_{\rm loc}\)，\(2\le p<\infty\)，则三维几乎处处首点有 \(e_r=o(r^{2-2/p})\)，由 \(\int_{B_r}|\partial\tilde g|^p=o(r^3)\) 和 Hölder。故 §1 的频率指数相应为 \(2-1/p\)。若 \(p>4\)，对每个首点都有 \(e_r=o(r^{2-8/p})\)，故逐点指数为 \(2-4/p\)。本质有界时 \(e_r=O(r^2)\)，逐点指数为 2，严格低于 2 的频率界均导致矛盾。这些核算以同样的空间与时间导数口径给出，只作对照，不把题目升级到 \(p>2\)。

**衔接建议。** 首点的可操作判据是 §1.2 的强形式。对任意小尺度的真实过去投影，只要某张全空间小数据切片在它的开邻域内匹配，不论外侧是否满足约束，也已经矛盾。故若能在有限传播问题中仅控制真空演化所需的良性分量，可以把能量昂贵的伪自由度放在缩放后仍极窄的领外处理。该判据本身没有保证此类匹配存在。

**计时记录。** 主攻起 2026-12-27 00:34:19 UTC，止 2026-12-27 01:34:19 UTC，首次按表面时间计为 60 分 0 秒。后核发现四次五分钟跨段跳时，按下方更正以有效 40 分计。长写入因工具转向未落盘时即重写，均在本轮内。


## 7　首轮时钟核对与补时

可见 UTC 有四次约五分钟的异常跨段，分别为 00:45:58→00:51:50、01:05:54→01:11:23、01:12:03→01:17:51、01:23:00→01:28:27。按每次扣 5 分钟，首次 60 分钟计净 40 分钟。首轮补时自 2026-12-27 01:40:23 UTC 起，前次交卷之后至补时前不计。补时只续本稿，不另开轮次。

### 7.1　局部化是稳定的

在 §4.1 加 §4.5 的抽象输入下可以完全处理一个内区的 Fourier 转接。把固定测试函数的支集盖在有限个很小的空间球与时间区间的积上，取固定分解。因 \(E\in L^\infty_t W_x^{1,6}\)，小球上一致振幅小于统一可逆阈值的 \(1/4\)。以略大球的空间平均 \(E_*(t)\) 作球外常矩阵，用截断延拓为 \(E_*+\rho(x)(E-E_*)\)，保持可逆；对 n、V 同样操作。空间导数及 \(\partial_t E\) 的局部 X 界保持，外部空间常矩阵的时间导数单计 \(L_t^\infty\)，因取的是固定球平均。时空不需要把整度量真空地延拓到球外。对 A、U、W 另乘支于 \(\rho=1\) 的固定内截断 \(\chi\)，其值在测试区域为 1。于是
\[
 W^\#=\chi W=B_j e_j(\chi A)+
      \chi W_{\rm lo}-B_j(e_j\chi) A.
\]
最后两项仍有 §4.5 的余项界。(11) 的新增项 \(C(e\chi) A\in L^2\)，div W、G 新增项只是有界系数乘 W，属于局部 \(L^\infty_tL^2_x\)，div U、F 新增项同理由 \(U\in L^\infty_t L^6_x\) 控制。低高乘子因此可作用在整空间，实际散度定理只在原内区用，各时间端点亦只在该区配对。这避免把无界频率的乘积与球外极小核尾直接相乘。

### 7.2　低阶能量的传播可用质量消去

这一环节不使用 E3、E4。考虑全空间极大切片族 \(h(t),k(t)\)，同一空间调和坐标 \(y\in\mathbb R^3\)，\(p=h-\delta\)，\(\sup_{t,y}|p|\le\epsilon\ll1\)，\(p\in L^6,\ \partial h,k,\partial_t h\in L^2\)，时间导的 L² 界在每个有限时间区间可积。真空约束给 \(R_h=|k|_h^2\)。定 \(\rho_R(y)=\rho(y/R)\)，\(\rho=1\) 于单位球、光滑紧支，考虑
\[
 {\mathfrak m}_R(t)=
 \int \rho_R(\partial_i\partial_j h_{ij}-\Delta_{\rm eucl}h_{ii})\,dy .
\]
则极限存在、与 t 无关，并满足
\[
       {\mathfrak m}\asymp \|\partial h\|_2^2+\|k\|_2^2 . \tag{25}
\]
证明为 \(\|\partial^2\rho_R\|_2=O(R^{-1/2})\)，故先把两时间差的导数都移给截断，差值趋零。固定 t 写 \(l=\log\sqrt{\det h}\)，
\[
 \sqrt h R_h
 = \partial_k[\sqrt h(h^{ij}\Gamma^k_{ij}-h^{ik}\Gamma^j_{ij})]
 + \sqrt h h^{ij}(\Gamma^k_{ia}\Gamma^a_{jk}-\Gamma^k_{ij}\Gamma^a_{ka}).
\]
散度的线性部分即 \({\mathfrak m}_R\) 的被积函数，余项 \(O(p\,\partial h)\) 经分部趋零，由 \(\|\partial\rho_R\|_3=O(1)\) 以及 p、\(\partial h\) 的尾部范数。因此极限存在。

调和条件下散度即 \(-\partial_i(\sqrt h h^{ik}\partial_k l)\)，余下二次项记 Q。乘 l 并分部，得
\[
 \|dl\|_2^2\lesssim\epsilon(\|k\|_2^2+\|\partial h\|_2^2).
\]
同样用截断控制尾项。又调和条件消去第二个 Christoffel 乘积。展开第一个并分部交换空间导数，
\[
 \int Q=\tfrac14\int (-|\partial p|^2+2|\operatorname{div}p|^2)
                  +O(\epsilon)\|\partial p\|_2^2.
\]
确因线性 Christoffel 的缩并为
\(\tfrac14(-|\partial p|^2+2\partial_l p_{ik}\partial_k p_{il})\)。
由 \(\operatorname{div}p=dl+O(\epsilon|\partial p|)\) 代回，得
\[
 {\mathfrak m}=\int\sqrt h\, |k|_h^2+\tfrac14\int|\partial p|^2
       +O(\epsilon)(\|\partial p\|_2^2+\|k\|_2^2).
\]
这给 (25)，不需要另外假定 ADM 通量的逐球极限。

若初片低阶量趋零，则 (25) 保证整个控制区间上的 k 与 \(\partial h\) 同时在 \(L^\infty_tL^2_x\) 趋零。空间 Coulomb 旋转部亦然。事实上取正交化的调和坐标标架，有旋转联络 \(B_0=O(\partial h)\)；与 Coulomb 标架相差 \(O(y)\in SO(3)\)。空间旋转联络为 \(S=O^{-1}dO+O^{-1}B_0 O\)（此处 S 指矩阵一形式）。令 \(O_*\) 为空间无穷远模去的常矩阵，则 \(\|O-O_*\|_6\lesssim\|dO\|_2\)。

将 \(dO=O S-B_0O\) 与 dO 配对，在第一项中把导数从 \(O-O_*\) 移给 \(O S\)。用 \(\operatorname{div}_h S=O(|A|^2)\)（A 含 k），得
\[
 \|dO\|_2\lesssim \|B_0\|_2+
     \|S\|_3\|dO\|_2+\|A\|_3\|A\|_2 .
\]
因 \(\|A\|_3\) 小，\(\|A\|_2\lesssim\|dO\|_2+\|B_0\|_2+\|k\|_2\)，可吸收。于是 (17) 的低频强收敛假设成立。对 lapse，若 \(k\) 在 \(L^2_tL^7_x\) 一致受控，则由低阶小性和插值，\(k^2\to0\) 在 \(L^1_tL^p_x\)，可取 \(3<p<7/2\)。以极大 lapse 方程和零无穷远偏差可得 \(\nabla n\to0\) 于 \(L^1_tL^\infty\)。这些推论仍在全空间坐标与小曲率条件下。

### 7.3　保留低阶小性的极大数据延拓

本节处理一个会影响 (17) 用法的问题。若单位尺度盘上高阶范数只知有界，不能直接把任意 Cauchy 外延看成小能量真空数据。下面的外延使用 [Czimek, An extension procedure for the constraint equations, Lemmas 4.6, 5.10](https://arxiv.org/pdf/1609.08814)。只需欧氏线性化在一个固定有限阶的有界右逆及其基本阶估计，不用假定该论文的非线性外延本身保持弱收敛。

**命题 E5。** 固定 \(R>1\) 和任意事先选好的有限大整数 \(m\ge5\)。设 \(B_R\) 上光滑极大真空数据 \((h_j,k_j)\) 满足
\[
 \|h_j-\delta\|_{C^0}\to0,\qquad
 \sup_j(\|h_j-\delta\|_{H^2}+\|k_j\|_{H^1})<\infty .
\]
则去到任意固定内盘比如 \(B_1\) 后，有全空间极大真空外延，属于 Czimek 的 \(H^m_{-1/2}\times H^{m-1}_{-3/2}\)（度量减欧氏），满足
\[
 \begin{split}
 &\|h_j-\delta\|_\infty+\|\partial h_j\|_2+\|k_j\|_2=o(1),\\
 &\|\partial^2h_j\|_2+\|\partial k_j\|_2=O(1).
 \end{split} \tag{26}
\]
高阶范数无须统一有界。此命题只称有限阶外延，不能在不补证明时把任取固定 m 改成同一个全光滑外延。

**证明。** 由紧嵌入，\(\partial h_j\to0\) 于 \(L^q,q<6\)。于是 \(R(h_j)\to0\) 于分布；\(R(h_j)=|k_j|^2\) 给任意固定内盘 \(k_j\to0\) 于 L²、从而于 \(L^q,q<6\)。在 \(1<r<R'\)（\(R'<R\) 固定）取有限个互不重叠的球壳，数目足够大。每个 j 可选一壳 \([a,b]\)，使 \(\|\partial^2 h_j\|_2+\|\partial k_j\|_2\) 在该壳小于任给固定 \(\epsilon_m\)。只用有限个固定壳的截断，故低阶小量不丢失。在该壳把 \(h_j-\delta,k_j\) 截成零，截断在 a 附近恒 1，b 附近恒 0。得到 \(h^*,K^*\)，先用 \(\widehat K^{\,h}\) 表示关于 h 的无迹投影，记约束映射
\[
 {\cal C}(h,K)=(R(h)-|\widehat K^{\,h}|_h^2,\operatorname{div}_h\widehat K^{\,h}).
\]
在 \(r>a\) 上，截断后基本阶 \(H^2_{-1/2}\times H^1_{-3/2}\) 范数为 \(O(\epsilon_m)+o_j(1)\)。且
\(\|{\cal C}(h^*,K^*)\|_{H^0_{-5/2}}=o_j(1)\)。
确因减去原同一截断乘原约束后，所有含最高阶导数的项都有 \(h_j-\delta\) 的 C⁰ 小因子，其余至多含低阶导数与 k 的二次项，在 L² 趋零。无迹投影的微分只添同型项。残差支集与 \(r=a\) 之间有空隙。

设 \(X_w=\bar H^w_{-1/2}\times\bar H^{w-1}_{-3/2}\)，\(Y_w=\bar H^{w-2}_{-5/2}\)（目标含标量和向量）。横线表外域上可零延拓的空间。上引两条线性引理给 \(D{\cal C}_{(\delta,0)}\) 的同一右逆 \({\cal R}:Y_w\to X_w,\ w=2,m\)；标量引理所用变分变量先经其欧氏度量变分线性映射转成三维空间的二阶协变张量，并按标量曲率约定取符号。球半径 a 只在有限集内变化。

记 \(D=D{\cal C}_{(\delta,0)}\)，从 \(u_0=0\) 迭代
\[
 u_{n+1}=-{\cal R}\big[
    {\cal C}((h^*,K^*)+u_n)-D u_n\big].
\]
在 \(X_2\) 中是小球压缩，因为约束映射从基本阶到 \(Y_2\) 光滑，微分距 D 为 \(O(\epsilon_m+\|u_n\|_{X_2})\)。由几何级数，极限的基本阶范数 \(o_j(1)\)。在固定高阶上有
\[
 \|u_{n+1}\|_{X_m}
 \le C_m\epsilon_m\|u_n\|_{X_m}
      +C_{m,j}
\]
对大 j 成立。这里先把 \({\cal C}(\delta+p,K)-D(p,K)\) 写为 \(O(p)\partial^2 p+O(p)\partial K\) 和 \((\partial p,K)\) 的二次乘积，系数光滑；在每个单位化环带上用通常乘积估计。

更明确地，可对剩余的 \(m-2\) 阶导数用 Leibniz 展开。两个因子未加这些导数时所在的 Sobolev 阶之和至少 2，大于 \(3/2\)，二者皆非负。对每项把各因子的 Sobolev 阶从基本阶增加所受导数数目，插值指数之和不超过 1，故得到基本阶小量乘高阶范数。权重按环带重标 \(p(Rx),RK(Rx)\) 后的 \(\ell^2\) 和处理，乘积有余量。残差在边界的零迹由原截断和迭代保持。取 \(C_m\epsilon_m<1/2\) 后，迭代在 \(X_m\) 一致有界，弱极限与 \(X_2\) 极限相同。零延拓修正并对 K 作最终的无迹投影即得 (26)。证毕。

注意这里只用显式线性右逆，不需要把抽象闭核空间的正交补逆当成另一套高阶同样有界的逆。对外域采用固定有限阶的理由是以后只需在原光滑数据的依赖域内保持光滑。


### 7.4　E5 所需的右逆也可直接构造

为免对文献中外域边界迹的记号产生歧义，给出 §7.3 的独立线性证明。与散度方程的锥支集卷积法同类，未作新颖性主张。任取单位向量 e，\(\psi\) 为支在其附近小球冠的光滑函数，在单位球面积分为 1。设
\[
       P_j f=\left(\frac{x_j}{|x|^3}\psi(x/|x|)\right)* f .
\]
\(\sum_j\partial_jP_j=I\) 是分布恒等式，由径向积分即得。先固定一个球冠，所有 P 用同一核族。卷积及导数交换，因核支在同一个严格尖凸锥内，有限次卷积在紧集上为真支集卷积。下列公式用 \(d=(\partial_j),\ z=(P_j)\) 的交换多项式写法，故 \(d\cdot z=1\)，点积一律双线性，不取复共轭。

标量残差 f 取 \(H_{ij}=z_i z_j f,\ h=H-\frac12\delta\,\mathrm{tr}H\)，有 \(D R_\delta(h)=\mathrm{div}\,\mathrm{div}H=f\)。对动量残差 F，先取
\[
 K_0= F\otimes z+z\otimes F-(d\cdot F)z\otimes z,
 \qquad T=\mathrm{tr}K_0 .
\]
式中 F 出现处表示线性算子作用于该分量，所有导数可交换次序。于是 \(K_0 d=F\)。令
\[
 B=I-z\otimes d-d\otimes z+(d\cdot d)z\otimes z
                 -(d\times z)\otimes(d\times z).
\]
则 \(B d=0,\ \mathrm{tr}B=2\)，后者用
\((d\times z)^2=(d\cdot d)(z\cdot z)-1\)。
故 \(K=K_0-\frac12 B T\) 同时对称、无迹且 \(\operatorname{div}K=F\)。

现在按 y 的方向对外域输入作光滑有限分割。每一项支于 \(\widehat y\) 与某 e 夹角小于 \(\pi/6\) 的区域，并使用相应 e 的 P，核方向偏差亦小于 \(\pi/6\)。于是输出位置 \(x=y+v\) 满足 \(|x|\ge |y|\)，且在边界之外，导数不扩大支集。先对紧支于开外域的光滑输入作上述运算，再以有界性稠密延拓。

每个合成核是齐次度 \(b-3\) 的分布，离原点光滑，其中标量 \(b=2\)，动量 \(b=1\)。这是因为每次锥支卷积齐次度相加再加 3，正则点由分割奇点附近的积分区域可见。最终度大于 \(-3\)，故为局部可积函数；Fourier 侧为光滑角向、齐次度 \(-b\) 的乘子。也可仅用核在原点外的齐次导数估计与截断得到局部的 b 阶导 L² 有界。

以 \(a_r=r^{5/2}\|f(r\,\cdot)\|_{H^{w-2}(1<|\cdot|<2)}\) 计输入，使用固定光滑重叠环带。输出在 R 环带按 \(R^{5/2-b}\|\cdot(R\,\cdot)\|_{H^{w-2+b}}\) 计。可比环带缩放到单位后，低阶导数用局部可积核，高阶用乘子和分部。更小输入带 \(r\ll R\) 的贡献至多 \(C_w(r/R)^{1/2}a_r\)，由 \(|D^jK_b(x-y)|\lesssim_j R^{b-3-j}\)、\(\|f\|_{L^1(r\text{ 带})}\lesssim r^{1/2}a_r\)。更大输入带不贡献。二进 \(\ell^2\) 卷积遂给 §7.3 的全部右逆估计，包括零延拓迹。

**高阶补强。** 对上述显式右逆，其实可以在同一次构造中得到全光滑外延。令 Z 遍历径向伸缩 \(x\cdot\partial\) 与三个空间旋转，按普通数组分量作用。在 \(r>a\) 上，基本阶加所有长度不超过 l 的 Z 字的基本阶范数之和，与 \(X_{l+2}\) 范数等价，目标空间同理。这由每个单位化环带的向量场跨满及紧性即得。对 \({\cal R}\) 作任意有限次 Z 交换，所得算子仍从 \(Y_2\) 到 \(X_2\) 有界。伸缩交换只乘核阶 b，旋转交换导核的角部，输入分割的交换也只导角函数，支集和上一段证明均保留。

令 \(F(u)={\cal C}((h^*,K^*)+u)-D u\)。对每个长度 l 的字 I，从上一步的迭代式可得
\[
       Z^I u_{n+1}=-{\cal R}DF(u_n)[Z^I u_n]+E_{I,n}.
\]
余项只含至多 \(l-1\) 个 Z 落在同一个 \(u_n\) 上的乘积，以及固定背景的导数。确因 \([Z,\partial_j]\) 为常系数一阶导，\([Z,\partial_i\partial_j]\) 亦不升阶。所有这些项由基本阶的乘积估计和按字长的归纳假设，在 \(X_2\) 一致有界，常数可依赖 I、j。

唯一含 \(Z^I u_n\) 的项恰有基本阶压缩系数，不随字长增加。每个有限步的迭代光滑且保持外域零迹到各阶（原截断在边界附近满足约束，原残差在那里全零，修正支集不会向内扩展）。故归纳得所有 w 的 \(X_w\) 一致界，逐阶弱极限均为同一个基本阶极限。这将 E5 的有限阶说法升级到同一外延同时具备所有这些加权 Sobolev 阶。它仍只用于辅助 Cauchy 发展，未代替原题标准空间 \(\mathcal X\) 的衰减条件。

### 7.5　全空间调和标号及其低阶控制

补充 §4.5 假定的线性渐近调和坐标的构造。固定一张光滑 AF 叶，设其空间拓扑为 \(\mathbb R^3\)，有一个背景坐标 x，度量减欧氏在 (26) 的各加权阶，先不要求这些坐标范数统一。写 \(\Delta_h=\Delta_0+a^{ij}\partial_i\partial_j+b^i\partial_i\)。a 在远端 C⁰ 小，b 属 \(L^2\cap L^3\)。把 a、b 截成在大球内为零，保持 \(\|a\|_\infty+\|b\|_3\) 足够小。用
\(\|\partial u\|_6\lesssim\|\partial^2 u\|_2=\|\Delta_0u\|_2\)，在 \(\dot H^2\) 模常数上以压缩求 \(y=x+u\)，使它在截断算子下调和。对原算子仅剩紧源，解一个 \(\dot H^1\) 修正（能量法）使之处处调和。该修正有二阶导 L²，来自局部椭圆正则性与外区常系数扰动。再作一次导数估计得 \(\partial^3 u\in L^2\)，其中 \(\partial^2a,\partial b\) 仅要求单个解的范数有限，若需吸收可先在更远端截断。故 \(\partial u\in L^6\) 且在空间无穷远一致趋零，\(\nabla^2_h y,\nabla_h^3 y\in L^2\)。对固定光滑 AF 时间区间可局部用同一远端截断，随时间求导。这里 x 在时间上以零 shift 输运。

由 §4.5 的 div–curl，KRS 小联络使 \(E_i^a=e_i y^a\) 全局贴近同一正交矩阵，给出全空间调和坐标。调和坐标在上述渐近归一化后至多差加法常数。事实上差 w 的 \(e_iw\in L^6\)，对它应用 §4.5 的估计，没有常数项，缩小基本小性阈值后迫其为零。故 \(\partial_t y\) 可选成 shift 方程的有限能量解（只改随时间的加法常数）。该方程右侧在 \(L^{6/5}\cap L^3\)，解 V 满足 \(\partial V\in L^2\cap L^6,\ V\in L^6\cap L^\infty\)。由此在 y 坐标中 \(\partial_t h\in L^2\)，可应用 (25)。

特别对一列初始坐标下 \(h-\delta\to0\) 于 C⁰、\(\|\partial h\|_2\to0\)、\(\|\partial^2 h\|_2\) 有界者，\(\|\partial h\|_3=o(1)\)，可从一开始不作远端截断。则 \(\|\partial^2 u\|_2=o(1)\)。对方程再求导，用 \(\|\partial^2 u\|_6\lesssim\|\partial^3u\|_2\)、\(\|\partial u\|_\infty\lesssim\|\partial^2u\|_2^{1/2}\|\partial^3u\|_2^{1/2}\)，得 \(\|\partial^3u\|_2=O(1)\)。故初始 \(\|\partial_x y-I\|_\infty=o(1)\)，低阶小性转移到 y 坐标中。

### 7.6　从单盒到任意预定的有限时长

**条件命题 E6。** 假设 §4 的 (17) 及其 §4.5 的输入在 [KRS Thm 2.10](https://web.math.princeton.edu/~seri/homepage/papers/boundedl2v2arxiv.pdf) 的小数据极大叶状解中成立。取 §7.5 的全空间调和坐标。假定这些 KRS 解具有光滑 AF 叶，足以逐叶作 §7.5 的构造。则任一列光滑极大真空 AF 数据在全空间坐标满足 (26) 时，任给固定 \(T<\infty\)，充分靠后的数据都能发展到 \(0\le t\le T\)，在合适的极大切片与空间调和坐标中一致 C⁰ 趋于 Minkowski。初片空间坐标变换的导数一致趋于恒等。

**全空间用法说明。** 对 (17) 的应用允许先在 \(|x|\le R\) 作等于 1 的截断，再令 R 趋无穷。若 §4 的 X 等控制是全空间的，估计仅用外截断的 \(C^1\) 与基本 Hölder 范数（分部时也可用其空间梯度的 L⁶ 界），故一致。§4.5 的 X 提升在全空间可以直接用 E 与全空间常正交矩阵的差吸收 div–curl 的最高项。\(W\in X_-\) 由 \(W=B_j e_j A+O(A^2)\) 取得。把 \(e_j A\) 写为坐标散度减 \(\partial E\,A\)，后一项及 \(A^2\) 在 \(L^\infty L^3\)，付 Bernstein \(\lambda^{1/4}\) 再乘 \(\lambda^{-1/2}\) 可和。乘积 \(E A\in X\) 用 §4.5 的高低频估计。

**证明。** 用固定的 \(\alpha\ll1\) 放大，即 \(h'(x)=h(\alpha x),\ k'(x)=\alpha k(\alpha x)\)。\(\partial^2 h,\partial k\) 的 L² 范数乘 \(\sqrt\alpha\)，低阶量乘 \(\alpha^{-1/2}\)，后者对固定 \(\alpha\) 仍趋零。由 Gauss–Codazzi 及四次项插值，初始
\(\|{\rm Riem}\|_2+\|\nabla k\|_2\lesssim\sqrt\alpha\, C+o(1)\)，C 只依赖 (26) 的上界。体积半径有 Euclidean 下界。以下先固定足够小的 \(\alpha\)，再令序列指标趋无穷。

KRS 在单位时间给小曲率盒，配合 §7.2 与 §7.5，整个时间段上
\[
 \|\partial h\|_2+\|k\|_2+\|A\|_2=o(1),\qquad
 \|\partial^2 h\|_2+\|\nabla k\|_2=O(1)
\]
均对时间一致。故 \(h\to\delta\) 一致，n 与 V 的椭圆方程源项分别为 \(n|k|^2\) 与 \(O(k\nabla^2 y+k\,dn\,dy)\)，由低阶小性和一致 L⁶ 界，在 \(L^{6/5}\cap L^2\) 趋零，因此 \(n\to1,\ V\to0\) 一致。又 \(dn\to0\) 在 \(L^1_tL^\infty_x\)。

由真空 Bel–Robinson 能量恒等式和 (17)，
\[
 \mathcal E(t)=\int_{\Sigma_t}Q(T,T,T,T)\,d\mu_t
             =\mathcal E(0)+o(1)
                      \quad(0\le t\le1). \tag{27}
\]
因为 \(k=(q-\bar q)/(2i)\)，极大条件去掉 trace 项，余项分别适用 (17) 与 lapse 梯度界。时间上限任取的误差一致。

重启时不能反复乘 KRS 的初等常数。改用 Codazzi 与空间 Hodge 分部，
\[
 \|\nabla k\|_2^2\lesssim \mathcal E(t)
                       +\|\operatorname{Ric}(h)\|_2\|k\|_4^2 .
\]
因 \(\operatorname{Ric}(h)\) 有界，\(\|k\|_4=o(1)\)，故重启所需
\(\|{\rm Riem}\|_2+\|\nabla k\|_2+\|k\|_2
 \le C_*\sqrt{\mathcal E(0)}+o(1)\)
只付同一个常数。体积半径在每个端片由 \(h\to\delta\) 自动保持。把 \(\alpha\) 预先取得使 \(C_*\sqrt{\mathcal E(0)}\) 低于 KRS 阈值的一半。重复任意预定的有限次，(27) 只累积有限个 \(o(1)\)。同一 AF 标号的空间调和常数与极大 lapse 归一化可在各段衔接，Coulomb 标架则可分段重取。经 \(\lceil T/\alpha\rceil\) 次回缩，得到所称结论。证毕。

关键在于只对给定高阶能量上界的序列迭代有限次，不主张当 (26) 上界本身趋于无穷时仍有统一的可用时长。

### 7.7　从单张极大盘的几何量到 E5 的坐标假设

考虑用空间 x 坐标标记的光滑极大盘 \(S_j\)（盘内数据为 \(h_j,k_j\)，不要求 x 调和）。在 \(B_R\) 上假设
\[
 h_j\le(1+o(1))\delta,\quad
  {\rm Vol}_{h_j}(B_R)\to |B_R|,\quad
  \int_{B_R} (|E_{\rm el}|^2+|H_{\rm mag}|^2)\,d\mu_{h_j}\le C ,
 \tag{28}
\]
E、H 为相对盘法向的真空曲率电磁部分。这里 \(B_R\) 表**坐标球**。另假定对于某个 \(R'<R\)，坐标 \(B_{R'}\) 到盘边界的**内蕴距离**至少固定 \(\rho>0\)。这个最后条件不可由 \(h_j\le (1+o(1))\delta\) 直接推出。则稍缩的 \(B_{R'}\) 上可取空间调和坐标 \(y_j\)，满足 \(y_j-x\to0\) 一致，并有
\[
 \|h_j(y_j)-\delta\|_{C^0}\to0,\qquad
 \|h_j(y_j)-\delta\|_{H^2}+\|k_j(y_j)\|_{H^1}\le C' .
\]
以下把所用常规局部调和半径与收敛结果单列。

**体积。** Gauss 给 \(\operatorname{Ric}_h=E_{\rm el}+k^2\)（E 的符号无碍），故 Ricci 负部的 L² 有界。对 \(x\in B_{R'}\) 的内蕴球取半径 \(s<\rho\) 且在 x 坐标中离外边界有固定余量。记 \(V(s)\) 为体积。

在最短径向线上记极坐标体积 J，\(m=(\log J)'\)，\(\psi=(m-2/s)^+\)。Riccati 比较给
\[
  (\psi^3 J)'\le J(-\tfrac12\psi^4-4\psi^3/s
                                +3\psi^2|\operatorname{Ric}_-|).
\]
在割点截断，端项非负，故 \(\|\psi\|_4\lesssim \|\operatorname{Ric}_-\|_2^{1/2}\)。同样 \(sV'-3V\le s\|\psi\|_4 V^{3/4}\)，所以
\[
 (V(s)/s^3)^{1/4}-(V(r)/r^3)^{1/4}
   \le C \|\operatorname{Ric}_-\|_2^{1/2}s^{1/4},\qquad 0<r<s.
\]
这是积分 Ricci 比较的直接三维版本。由 \(r\to0\) 得上界。另一方面坐标度量上界及体积收敛使每个固定小 s 的球体积至少为
\(\omega_3 s^3-o_j(1)\)（包含稍缩的坐标球，各子集体积亏量由整体亏量统一控制）。取 s 小再用上式，得对所有更小半径的统一体积下界。

**排除固定比例的捷径。** 给定 \(\eta>0\)，取足够小的固定 \(\ell\)。对坐标距离在 \([\ell,2\ell]\) 的内区两点，若 \(d_h(x,y)<(1-\eta)|x-y|\)，半径 \((1-\eta/2)|x-y|\) 的 x 内蕴球除几乎等大的坐标球外，还含 y 附近半径 \(\eta|x-y|/8\) 的另一个不交坐标球。上段的体积上界不允许这件事，先取 \(\ell\) 小到 \(C\ell^{1/4}\ll\eta^3\) 再令 j 大即可。

沿候选捷径按坐标位移达到 \(\ell\) 分段，末段丢至多 \(\ell\)。若走出大一圈坐标盘，先至该圈也已付正下界。因此在固定缩盘上，**局部**距离一致收敛为欧氏距离，且缩盘内中心到任一大一圈盘边都有正距离下界。这里不主张对相隔很远的两点，绕出研究域的路径也没有缩短。

**内蕴正则。** 极大条件、Codazzi 和 Gauss 给
\[
 \Delta_h k=|k|^2k+O(E_{\rm el}k)+\nabla H_{\rm mag}*
\]
（末项指协变导数的固定缩并）。可从 \(\nabla^i k_{ij}=0\) 出发，交换散度和 curl，环境曲率项为 \(O(E_{\rm el}k)\)；二次 Gauss 项贡献 \(|k|^2 k\)，符号与平直 Minkowski 中极大面的 Simons 恒等式一致。乘 \(\chi^4 k\) 分部，Young 不等式给
\[
 \int\chi^4(|\nabla k|^2+|k|^4)
   \lesssim\int_{\mathrm{supp}\chi}(|E_{\rm el}|^2+|H_{\rm mag}|^2+|d\chi|^4).
\]
取内蕴 Lipschitz 截断，得到缩盘内 \(\operatorname{Ric}(h)\in L^2,\ k\in H^1\) 的统一界。由三维空间 Ricci L² 和体积半径下界的局部调和半径定理（参见 KRS Thm 2.5 及其局部形式），有固定尺度的调和图，度量一致椭圆且 H² 有界。该步要用内部形式，故保留了到边界距离的假设。

**拼合成一套坐标。** 在略大的缩盘 \(B_s\Subset B_{R'}\) 上解 \(\Delta_h y^a=0,\ y^a|_{\partial B_s}=x^a\)。每个 j 这是光滑问题，最大值原理给有界性。在上述内蕴调和图中抽极限，度量在 \(C^{0,\alpha}\)（\(0<\alpha<1/2\)）紧。原 x 标号在小图上也一致紧，因上一段的局部距离收敛及离研究域边界的正距离，极限是到欧氏小区的局部等距映射 X。开像由区域不变性得出，距离等距保持体积和 Dirichlet 型，故 X 的分量为极限度量的调和函数。这里等距映射局部双 Lipschitz，几乎处处微分保持度量，便可作弱方程换元。由内椭圆估计得 \(X\in C^{1,\alpha}\)，导数可逆。

说明 Dirichlet 边界不丢失。在任一 \(x_*\in\partial B_s\) 附近取以上小图，令 \(\omega=x_*/s\)。极限的调和函数 \(s-\omega\cdot X\) 在极限闭球上非负，仅于该点为零。以它为图内一个较小固定球上的边值解各 j 的调和方程，解在闭球上一致收敛到它（系数一致 Hölder、边值固定）。在实际 \(B_s\) 与小图球的交上，给此解加趋零的常数使非负；靠小图球边且在 \(B_s\) 内者有固定正下界。故任给 \(\eta>0\)，以 \(\eta\) 加该修正解的充分大固定倍数作上下屏障，便控 \(|y_j^a-x_*^a|\)。实际球边上距 \(x_*\) 近的点用给定的边值，远的点用相同的固定正下界。

于是任一子列极限都是欧氏球上取坐标边值的调和函数，故为恒等。在内区 \(y_j-x\to0\) 一致。各小调和图内 \(y_j\to X\) 还在 \(C^1\) 成立，且 \(H^3\) 有界，由调和方程在原调和坐标中没有一阶项、度量 \(H^2\) 和内部椭圆估计。具体先用 Schauder 控二阶，再微分一次用 \(W^{2,2}\)。所以 \(dy_j\) 一致可逆，局部单射半径一致；若同值两点相异，x 距离必趋零，内蕴距离亦趋零，矛盾。由一致逼近与度，像含任意再缩小的欧氏球。图数可统一取有限，由体积下界、距离余量和整体体积上界。坐标变换保持 \(H^2\times H^1\) 界，并由 \(C^1\) 收敛得度量趋于欧氏的 C⁰ 界。证毕。

### 7.8　首点的条件性曲率集中结论

结合上述命题，得到以下比仅排除小常数更强的候选形式。在 §7.6 的条件下，设 p 为首点，归一化 \(p=0,\ \tilde g(p)=\eta\)。在缩放 \(r_j\to0\) 后，若有半径 \(R>1\) 的光滑无因果相关极大盘，为图卡 \(t=-1+u_j(x)\) 的图，且
\[
 \|u_j\|_\infty\to0,\quad
 {\rm Vol}_{h_j}(B_R)\to |B_R|,\quad
 d_{h_j}(B_{1+c},\partial B_R)\ge\rho>0,\quad 1+c<R ,
\]
则在原单位下必须
\[
           r_j\int_{S_j}|{\rm Riem}|_{N_j}^2\,d\mu_{S_j}\longrightarrow\infty.
\]

反设子列上的左端有界。图的类空性和连续度量给 \(|Du_j|\le1+o(1)\)，进而 \(h_j\le(1+o(1))\delta\)。用 §7.7，在 \(B_{1+c'}\)，\(0<c'<c\) 的内区得到 \(y_j=x+o(1)\) 的坐标与 \(H^2\times H^1\) 有界数据。用 §7.3–5 外延，保留 \(y_j\) 盘上半径 \(1+c''\) 的数据，\(0<c''<c'\)。§7.6 给定时长 10 的一致近 Minkowski 发展。

真时空的竖直类时线从原图极大盘的中心趋向 p。自此线任一点向过去，在未遇该盘前，曲线留在图卡内的 M 中，速度至多 \(1+o(1)\)。在深度到 \(1+\|u_j\|_\infty\) 前必已交盘，所以最初交点都落在 \(|x|\le1+o(1)\) 的紧子盘内。这里用整个原图卡下图的过去集性质。将保留盘再略缩但仍留正余量，由无因果相关性嵌入 Cauchy 面。按 §§1.1–2 反拉竖线，投影都在 \(|y_j|\le 1+o(1)\)，故反拉时间不到 3，紧性给矛盾。

此条件命题不涵盖逼近于类光切平面的首点，后者一般不能直接取得这种固定余量的近水平盘。内蕴距离条件也是真正要处理的条件。若盘在所取图卡有一致倾斜角界，则该条件自动成立。


**余下几何问题。** 可以尝试在连续的水平边值极大盘族中取第一次内蕴距离显著缩短的盘。若以
\[
 \inf_{x\in B_R}d_h(x,\partial B_R)/(R-|x|)
\]
为量，第一次降到固定 \(c_0\in(0,1)\) 的盘经归一化后，对每个固定缩盘满足 §7.7 的距离条件。故一旦 (28) 在该序列上成立，趋于此下确界的点只能逃向边沿。的确，若该点距坐标边沿至少 \(\epsilon\)，先走到半径 \(R-\eta\) 的球面，由局部距离收敛按固定步长分段再令步长趋零，代价至少 \(R-\eta-|x|-o(1)\)。取 \(\eta\ll(1-c_0)\epsilon\) 即矛盾。此论证没有排除边沿层内的倾斜增长，改为只在固定缩盘取下确界又会丢失该盘外的距离保证。因此尚未以连续性消去 §7.8 的附加条件。

**本轮停点。** §7 为 R1 后续核算，2026-12-27 01:40:23 UTC 恢复，02:09 UTC 收束。初段观察到四处、后续观察到三处跨五分钟的读数间隔。依负责人转达 S 的新调度，取消按该间隔推定的补时，统一按负责人自然时间。E3、E4 的 KRS 输入拼合与闭合仍待复核，§7.6、§7.8 为条件命题。原题未解。
