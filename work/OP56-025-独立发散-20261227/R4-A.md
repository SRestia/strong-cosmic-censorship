# R4 A　加速视界、真空半端与逐线的远端潮汐

2026-12-27 16:01:28 UTC 接题。按 [Dafermos–Luk 猜想 3](https://arxiv.org/pdf/1710.01722#page=21) 和 [项目量词](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。本轮从反面问，能否让碰到内视界的扰动先经过一个加速视界，在没有正宇宙常数时也实现足够快的衰减。动机来自 [加速带电黑洞的线性数值工作](https://arxiv.org/abs/2006.01152)。旋转 C 度量的轴锥缺陷和外引力场校正后失去渐近平坦性（[Astorino](https://arxiv.org/abs/2207.14305)）均妨碍直接使用。以下先从半端无穷远的近似对称出发，再去掉它。

**先读 §7 (21)–(22) 与 §4 (15)–(19)。** 本轮反例未成。最有用的结果是原 \(X\) 中真实零测地线的远端潮汐积分主项。取空间初向 \(v\)，把初点坐标写成 \(R e+z_0v\)，\(e,v\) 欧氏正交归一。若 \(R\) 很大、\(z_0=O(R^{2/3})\)，则仿射长为 \(O(R^{4/3})\) 的前后两臂合起来，在平行屏中给出 \(\operatorname{diag}(-4m_v,4m_v)/R^2\)，\(m_v=E_{\rm ADM}+P_{\rm ADM}\cdot v\)。误差为原初值邻域中一致的 \(O(R^{-2-(2\sigma-1)/3})\)。由此排除非平直初值上的这类双向 \(C R^{8/3}\) 长的无共轭段。这里两臂位于同一真实射线上。正质量只用标准整端定理，无需 §§1–2 的半端条件。证明路径为 §3.1–3.5 的线性化曲率通量与实线替换、§4.1–4.2 的长射程与二维 Bianchi、§6 的初始位置加宽。

**另一项可单侧使用的结果见 §5 (20)。** 若切面外端渐近平面，半端一侧的全部边界向该侧未来膨胀非正，该侧又有曲率或其他紧边界，则向内未来零法线不可能全部长期无焦。可用来先排除一种企图借加速视界抵消蓝移的反例。两项都没有假设延拓侧满足任何场方程。

## 1　加速所需的一阶条件

记 \(K=\frac12\mathcal L_n h\)，\(n\) 为未来单位法向，\(\pi=K-(\operatorname{tr}_h K)h\)。考虑从原初面切出的完备连通区域 \(D\)，具有一个坐标半端 \(\{z=x^3\ge0,\ r=|x|\gg1\}\)，边界在此为坐标平面，\(h=\delta+k\)，\(k=O_2(r^{-\sigma}),\ K=O_1(r^{-1-\sigma})\)，\(1/2<\sigma<1\)。允许先把渐近平面图拉直。用欧氏单位径向量 \(u\)、半球 \(S_R\) 和赤道 \(C_R\)。不带归一化常数的半端零质量组合记为
\[
 Q_R=\int_{S_R}(V_j+2\pi_{3j})u^j\,dS
       +\int_{C_R} k_{3a}u^a\,ds,\qquad
 V_j=\partial_i k_{ij}-\partial_j k_{ii} .
\]
小写 \(a,b=1,2\)。边界外法向 \(\nu\) 在该端趋于 \(-e_3\)。未来朝内零向量 \(\ell=n-\nu\) 的膨胀为
\(\theta=\operatorname{tr}_{\partial D} K-H_\nu\)，\(H_\nu=\operatorname{div}_{\partial D}\nu\)。

取半端上测试用的 lapse 和 shift
\[
 N=\kappa z+f,\qquad Y=\Omega(-x^2,x^1,0)+w=Z+w,\qquad
 f,w=O_2(r^{1-\sigma}),\quad \kappa\ne0 .
\]
在真空初值上令
\[
 B=2NK+\mathcal L_Y h,\qquad
 C=\nabla_h^2 N-N\operatorname{Ric}(h)+
     N(2K^2-\operatorname{tr}_h K\,K)+\mathcal L_Y K.
\]
对精确 Killing 场 \(Nn+Y\)，二者均为零。对于一般测试场，得到
\[
\boxed{\quad
 \kappa Q_R=
 \int_{S_R}\!\left[2(C_{3j}-\delta_{3j}C_{ii})+
       \partial_i B_{ij}-\partial_j B_{ii}\right]u^j\,dS
 +\int_{C_R}\!\left[B_{3a}u^a+
         2\partial_r(f-w^3)\right]ds+O(R^{1-2\sigma}).
 \quad} \tag{1}
\]
这里迹及区域上的面积元均为欧氏的。若场沿平面与该零超曲面相切，即 \(h(Y,\nu)=-N\)，则 \(w^3=N\sqrt{h^{33}}\) 在平面成立，末项中 \(f-w^3=O_1(r^{1-2\sigma})\)。特别地，只要在某列半球上有
\[
 B=o_1(r^{-1}),\qquad C=o(r^{-2}),\qquad
 \partial_r(f-w^3)=o(r^{-1})\quad\text{于赤道},\tag{2}
\]
即得 \(Q_R\to0\) 沿该列成立。仅要求 (1) 的总残量趋零也足够。不要求过渡区、内区或另一半端有任何对称性。

### 证明

定义反对称张量
\[
 T_{jk}=\delta_{3k}V_j-\delta_{3j}V_k+\partial_j k_{3k}-\partial_k k_{3j}.
\]
线性化 Einstein 张量的第 3 行恰为 \(\frac12\partial_kT_{jk}\)。约束给出 \(R_h=O(r^{-2-2\sigma})\)，\(\partial_i\pi_{ij}=O(r^{-2-2\sigma})\)。因此写出 \(C\) 的 Hessian 中 \(\kappa z\) 所带的 Christoffel 项后，
\[
\begin{split}
2(C_{3j}-\delta_{3j}C_{ii})={}&
 \kappa V_j+2(\mathcal L_Z\pi)_{3j}\\
 &+\partial_k\{\kappa(\delta_{3j} k_{3k}-\delta_{3k} k_{3j}-z T_{jk})
    +2(\delta_{3k}\partial_j f-\delta_{3j}\partial_k f)\}
   +O(r^{-1-2\sigma}).
\end{split}
\]
对反对称 \(P\) 有
\(\int_{S_R}u^j\partial_kP_{jk}=\int_{C_R}u^aP_{3a}\)，可先将 \(P\) 截去内圈再用散度定理。旋转 \(Z\) 保持半球、径向和第 3 轴，故其 Lie 导数通量为零。上式积分得到
\[
 2\int_{S_R}(C_{3j}-\delta_{3j}C_{ii})u^j
 =\kappa\left(\int_{S_R}V_j u^j+\int_{C_R}k_{3a}u^a\right)
   -2\int_{C_R}\partial_r f+O(R^{1-2\sigma}).
\]
对 \(B\) 用同样的半端能量算子。旋转对 \(k\) 的作用在积分后为零。\(2\kappa z K\) 由动量约束贡献 \(2\kappa\int_{S_R}\pi_{3j}u^j\)，赤道项为零。\(\mathcal L_w\delta\) 的球面被积向量为 \(\partial_i(\partial_i w^j-\partial_j w^i)\)，与赤道项合并给 \(2\int_{C_R}\partial_r w^3\)。其余总误差为 \(O(R^{1-2\sigma})\)。相加即得 (1)。

## 2　单一零荷的刚性

**结论。** 若 \(D\) 为上节的光滑真空区，除所选半端外可另有有限个同阶渐近平坦整端或半端，余部紧，光滑边界全部满足 \(\theta\le0\)，则
\[
 \lim_{R\to\infty} Q_R\in[0,+\infty].
\]
若其值为零，整个 \(D\) 的时空曲率为零，只有一个半端，边界连通且无紧分支。因而有非零曲率或另有紧视界切口的这种加速外区连 (2) 都不可能。

正性方法见 [Chai 的倾角正质量定理](https://xxchai.github.io/tilt-spacetime-positive-mass-theorem.pdf) 和 [任意端版本](https://arxiv.org/abs/2311.15252)。这里只取法向零荷，不分别要求 \(H_\nu,\operatorname{tr}_{\partial D}K\) 或法联络绝对可积，单列零倾角、方向、等号及端点误差的证明以便核对。若 \(D\) 不可定向则取定向二重覆盖。所有可定向三流形为 spin，覆盖中半端分裂，故等号只需处理可定向情形。

### 2.1　边界与无穷远

设 \(c_i^*=-c_i,\ c_i^2=-1,\ c_0^*=c_0,\ c_0^2=1\) 为正交时空 Clifford 矩阵，不同指标反对易。用 \(D_i\) 表示内禀旋量联络，
\[
 \bar\nabla_i=D_i-\tfrac12 K_{ij}c_0 c_j,\quad
 \mathcal D=c_i\bar\nabla_i,\qquad
 c_0c_\nu\psi=\psi\quad\text{于边界}.
\]
真空 Witten 恒等式为
\[
 \operatorname{div}U=|\bar\nabla\psi|^2-|\mathcal D\psi|^2,\qquad
 U_i=\operatorname{Re}\langle\psi,(D_i+c_i c_jD_j-\tfrac12\pi_{ij}c_0 c_j)\psi\rangle.
\]
因边界内禀 Dirac 项交换两个手征子空间，\(U_\nu=-(H_\nu-\operatorname{tr}_{\partial D}K)|\psi|^2/2=\theta|\psi|^2/2\)。

选单位常旋量 \(-c_0c_3\psi_\infty=\psi_\infty\)，以对称正交标架 \(e_i=\partial_i-\frac12k_{ij}\partial_j+O(k^2)\) 表示。在所选端取参考旋量 \(\psi_0\)，由 \(\psi_\infty\) 投影到 \(c_0c_{\nu_z}\) 的正特征空间，其中 \(\nu_z\) 为 \(z\) 等值面的负向单位法线。截去内圈并令其在别端为零。于是
\[
 \psi_0=\psi_\infty+\tfrac14 k_{3a} c_0c_a\psi_\infty+O_1(r^{-2\sigma}),\quad
 \int_{S_R}U(\psi_0)\cdot \nu_{S_R}\,dA_h
   =\tfrac14 Q_R+O(R^{1-2\sigma}).\tag{3}
\]
第一式由 \(\nu_z=-e_3+\frac12k_{3a}e_a+O(k^2)\) 得出。第二式中常旋量的标架导数给 \(V_i/4\)，动量项给 \(\pi_{i3}/2\)。一阶修正 \(\eta=\frac14 k_{3a}c_0c_a\psi_\infty\) 的平直导数只给反对称张量 \(\operatorname{Re}\langle\psi_\infty,(\delta_{ij}+c_i c_j)\eta\rangle\) 的散度，其 \(3a\) 分量恰为 \(k_{3a}/4\)。这也固定了 (1) 的赤道号。

### 2.2　等号产生平行零向量

在紧支且满足边界条件的旋量上有
\[
 \|\mathcal D\phi\|_2^2=\|\bar\nabla\phi\|_2^2+
      \tfrac12\int_{\partial D}(-\theta)|\phi|^2.
\]
右边控制 \(\|D\phi\|_2^2+\|\phi/(1+r)\|_2^2\)。确实，各端上径向 Hardy 及 \(K=O(r^{-1-\sigma})\) 先给出附加一个紧集 \(L^2\) 项的估计。若该项不能去掉，归一化取极限，由局部 Rellich 得到非零 \(\bar\nabla\) 平行旋量属于上述加权空间。但沿每根远端射线，联络系数可积，非零平行旋量的长度在远端有一致正下界，矛盾。

此完备化到 \(L^2\) 的 \(\mathcal D\) 像闭且稠密。稠密性来自标准局部手征椭圆边界正则性及截断，法向 Clifford 乘法反交换手征算子，故正交补中的 \(L^2\) 解满足相同边界条件；在半径 \(R,2R\) 间截断后由上式得其平行，进而为零。于是存在紧支修正的序列 \(\phi_m\)，使得 \(\mathcal D(\psi_0+\phi_m)\to0\) 于 \(L^2\)，且 \(\psi_0+\phi_m\) 在局部 \(H^1\) 收敛。

先对 \(\psi_0\) 在真空恒等式中令半径趋无穷，两项内部积分均有限，边界项单调，故 (3) 给出 \(Q_R\) 的极限。对每个 \(\psi_0+\phi_m\) 其无穷远项相同，随后令 \(m\to\infty\)，即得非负性。若极限为零，局部极限 \(\psi\) 必平行。它非零，因为 \(\psi-\psi_0\) 在加权空间内。因此 \(\theta=0\)，且
\[
 L=F n-y,\qquad F=|\psi|^2,\quad
 y_i=\langle\psi,c_0c_i\psi\rangle
\]
满足 \(\nabla^g_i L=0\)，这由 \(dF=K(y,\cdot)\)，\(\nabla^h_i y_j=F K_{ij}\) 立即可见。在边界 \(L=F(n-\nu)\)，于是它处处为零型。另有半端或整端时，\(\psi\) 在其上属于加权空间，也已矛盾。所选端上沿射线积分并用角向 \(O(r^{-\sigma})\) 振荡及加权条件，得 \(\psi=\psi_\infty+O(r^{-\sigma})\)。特别 \(F\) 有正下界。

### 2.3　真空三维初面上的平直性

写 \(\alpha=g(L,\cdot)|_D=-y^\flat\)。它闭且不消失，边界为 \(\ker\alpha\) 的叶。令 \(W=\alpha^\sharp/|\alpha|^2\)，有 \(\mathcal L_W\alpha=0\)，\(W\) 有界，在所有边界处严格向内，端上 \(W=e_3+O(r^{-\sigma})\)。从非紧边界分支 \(S\) 出发的流 \(F_s:S\to D,\ s\ge0\) 因而存在且联合单射，固定 \(s\) 的像是连通的完备叶。这里固定有限时流的像为闭，因 \(W\) 有界且 \(S\) 真嵌入。

这些叶覆盖 \(D\)。给出防止流被困在紧区的细节。\(s\gg1\) 时选择 \(S\) 上水平半径为 \(2s\) 的点，流到时刻 \(s\) 后水平半径为 \(2s+O(s^{1-\sigma})\)，高度为 \(s+O(s^{1-\sigma})\)。因 \(\ker\alpha\) 在端上相对水平斜率为 \(O(r^{-\sigma})\)，可在该叶上将此点水平提升到轴，再从轴按各水平半径向外提升到 \(4s\)，始终保持高度 \(>s/2\)。从 \(4s\) 往外水平半径已大，提升亦可无限继续，有限长度停止将违反叶的完备性或叶不碰边界。由提升的局部唯一性和连续依赖得到整水平面上的一张图，开且闭于该叶，故为全叶。于是 \(s\to\infty\) 时叶一致离开每个紧集。整个流像在 \(D\) 内既开又闭，故等于 \(D\)，特别没有紧边界分支。

记时空旋联络曲率为 \(\mathcal R_{\mu\nu}\)。初面平行性给 \(\mathcal R_{ij}\psi=0\) 对所有切向指标成立。真空的 Clifford 缩并 \(\sum_\mu c^\mu\mathcal R_{\mu i}=0\) 于是给 \(c^0\mathcal R_{0i}\psi=0\)。这只用初面上的时空曲率。由旋量双线性向量的等变性得 \(R^g(U,V)L=0\) 对所有时空方向成立。选屏标架 \(e_A\) 切叶，\(N_*\) 为与屏正交、\(g(N_*,L)=-1\) 的另一零向量。真空只余
\[
 A_{AB}=R^g(e_A,N_*,e_B,N_*),\qquad \operatorname{tr} A=0 .
\]
叶的第二基本形式在 \(L\) 方向为零，Gauss 得叶内平直。沿初面微分曲率仍消去 \(L\) 槽。把微分 Bianchi 的循环三向量取为 \(e_A,e_B,\alpha^\sharp\)，后一对取为 \(e_C,N_*\)。由于 \(R^g(e_A,e_B,\cdot,\cdot)=0\)，其沿 \(\alpha^\sharp\) 的协变导数亦为零（屏框的导数无 \(N_*\) 分量）。余项除以公共非零因子 \(g(L,\alpha^\sharp)\) 得叶上 Codazzi 方程
\[
 \nabla_A^{\rm leaf} A_{BC}=\nabla_B^{\rm leaf} A_{AC}.
\]
在每个完备平直叶的万有覆盖平面上，\(A\) 有界且各平直分量调和，故恒定。该叶通向渐近平坦端，那里 \(A\to0\)，故 \(A=0\)。这在整个 \(D\) 成立。

## 3　从真实远端的潮汐直接恢复零荷，去掉近似 Killing 条件

16:17 UTC。以下是本轮主要结果。初值取原 \(X\)，全端坐标中所选切口为 \(z=0\)（渐近平面图也可在 \(|z|\lesssim |x_\perp|\) 内拉直）。不假设端具有光滑共形无穷远、Schwarzschild 展开或静止远场。

**命题。** 在初面半端，若 \(z=0\) 外部每点沿未来朝内零法线 \(n-\nu\) 发出的射线，至少在下述有限射程内有
\[
 R^g(U,\ell,V,\ell)=0\quad (U,V\perp\ell),
 \tag{4}
\]
并且初始该侧零第二基本形式 \(\chi=K|_{TS}-\Pi_\nu=0\)，则 \(Q_R\to0\)。实际只要沿某列赤道 \(C_R\) 及相应射线成立，便有该列 \(Q_R\to0\)。射程取初频为 1 的仿射长 \(2R^{6/5}\) 即足够。故在 §2 的边界号条件下，只要所选半端的外沿构成光滑无膨胀视界的这样一段，便迫使整个 \(D\) 平直。若有一张沿未来朝内延伸的光滑无膨胀零面，真空光学方程自动给出 \(\chi=0\) 和 (4)。若初切满足 \(\theta\le0\)，射线未来仿射完备且始终在无时序零面上，Raychaudhuri 同样给出所需条件。

更一般地，记 \(p_\varphi=(R\cos\varphi,R\sin\varphi,0)\)，沿朝内射线 \(\gamma_\varphi(t)\) 用下述波坐标时间 \(t\)，\(\ell=d\gamma_\varphi/dt\)，初切水平径向 \(e\)、圆周单位切向 \(\tau\)。取与 \(\ell\) 正交的屏标架第一向量 \(E\)，其坐标分量与原 \(e\) 的差满足下文 (11)。有单次实测公式
\[
 Q_R=-2R\int_{C_R}\chi(\tau,\tau)\,ds
      -2R\int_{C_R}\int_0^{R^{6/5}}
      R^g(E,\ell,E,\ell)(\gamma_\varphi(t))\,dt\,ds+o(1).
 \tag{5}
\]
赤道 \(ds=R\,d\varphi\)。在首项若用坐标切向或实际单位切向，误差是 \(O(R^{1-2\sigma})\)。不要求射线之间无交。以下约定 \(R_{ijkl}=g(e_i,R(e_k,e_l)e_j)\)，\(R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}\)。

### 3.1　初面曲率表达及线性真空代理

用 \(E^g_{ij}=R^g_{0i0j}\) 和 \(\mathcal B_{ij}=\epsilon_{ikl}\nabla^h_k K_{lj}\)，在主项中 0 为初面法向，空间指标使用欧氏架与收缩。真空给 \(E^g=\operatorname{Ric}(h)+O(r^{-2-2\sigma})\)。有
\[
 Q_R=-2R\int_{S_R}\{E^g(u,u)-\mathcal B(e_3\times u,u)\}\,dS
       -2R\int_{C_R}\chi(\tau,\tau)\,ds+O(R^{1-2\sigma}).\tag{6}
\]
为核对，§1 证明中的 \(T_{jk}\) 把 3 换成 \(i\) 后记为 \(T_{ijk}\)。则 \(\sum_i T_{iji}=V_j\)，\(2\operatorname{Ric}_{ij}=\partial_k T_{ijk}+O(r^{-2-2\sigma})\)。用 \(x^i\) 收缩并在半球分部。赤道为
\[
 \int_{C_R}x^i T_{i3a}u^a
 =R\int_{C_R}(\partial_\tau k_{\tau3}-\partial_3 k_{\tau\tau})
 =2R\int_{C_R}\Pi_\nu(\tau,\tau)-\int_{C_R}k_{3a}u^a .
\]
偏导先作用于张量后收缩。动量项取 \(J=e_3\times x\)，
\(\partial_k(\epsilon_{jkl}K_{lm}J_m)=\mathcal B_{jm}J_m-\pi_{3j}+O(r^{-1-2\sigma})\)。赤道为 \(R\int_{C_R}K_{\tau\tau}\)，即得 (6)。

在整个欧氏外端给 \((k,K)\) 加 \(O_\infty(r^{-2\sigma})\)、\(O_\infty(r^{-1-2\sigma})\) 的修正，令其精确满足平直线性化约束。确实两残差均为 \(O_\infty(r^{-2-2\sigma})\)。标量用 \(a\delta\)，使线性标曲率改变 \(-2\Delta a\)。动量用线性 \(\pi\) 修正 \(\partial_i b_j+\partial_j b_i-\operatorname{div} b\,\delta_{ij}\)，使散度改变 \(\Delta b\)。各分量把源延拓至内圈，取 Newton 势减去总质量的 \(1/r\) 项即可。由 \(1<2\sigma<2\) 在 \(|y|\lessgtr r/2\) 分区估计，势为 \(O(r^{-2\sigma})\)，各阶导数用内估计。只需在外端满足方程。

令 \(v\) 为修正数据的 Minkowski 线性波规范演化，初始 \(v_{0\mu}=0,\ \partial_t v_{ij}=2K^{\rm corr}_{ij}\)，余初导由线性波规范给出。线性约束使规范在该端的平直依赖域中传播，故 \(W=R^{\rm lin}(v)\) 为精确平直真空 Weyl 场。其初面曲率与 (6) 所用的实际曲率相差 \(O(r^{-2-2\sigma})\)。

### 3.2　从半球变到零圆柱

在平直背景记 \(T=\partial_t+e_3,\ X=t\partial_t+x^i\partial_i\)。反对称张量
\[
 \mathcal F_{\mu\nu}=W_{\mu\nu\rho\lambda}T^\rho X^\lambda
\]
由真空 Bianchi 和无迹性满足 \(\partial^\mu\mathcal F_{\mu\nu}=0\)。取截球冠
\[
 S(t)=\{|x|^2=R^2+t^2,\ z\ge t\},\qquad
 \Phi(t)=\int_{S(t)}\mathcal F_{0u}\,dS,\qquad u=x/|x|.
\]
球冠的外缘是 \(p_\varphi+tT\)。在所用时间内最小的 \(|x|-t\) 至少为 \(c R^{4/5}\)，故完全在上述线性外端的依赖域中。Codazzi 的号为 \(R_{i0jk}=\nabla_jK_{ki}-\nabla_kK_{ji}\)。所以 (6) 的球面积分连同 \(-2R\) 等于 \(-2\Phi(0)+O(R^{1-2\sigma})\)。又
\[
 \Phi(0)=\Phi(t_*)+
 R\int_{C_R}\int_0^{t_*}W(e,T,e,T)(p_\varphi+tT)\,dt\,ds,\qquad t_*=R^{6/5}.
 \tag{7}
\]
确实对 \(*\mathcal F\) 用 Stokes，侧面 \(\mathcal F(T,e)=R\,W(e,T,e,T)\)。也可对平移速度 \(\partial_t+e_3\) 计算电通量导数，边缘项为 \(-\mathcal F(T,e)\)。球冠内部的变形由无散性不贡献。

### 3.3　足以达到 \(6/5\) 的局部估计

给定球冠或零圆柱上的时刻 \(t\in[0,t_*]\)，取
\[
 q=c\,R^2/(R+t),\qquad d=(R+t)/q,\qquad
 \epsilon=q^{-\sigma}
\]
其中 \(c>0\) 充分小且固定。缩放时空坐标以 \(q\) 为单位，度量分量仍写为 \(\eta+h_1\)，其初值在未截外端为原始真空数据，初始 lapse 为 1，shift 为零，初始时间导数用精确波规范和 \(K\) 确定。在线性问题同样缩放。注意
\[
 d\lesssim R^{2/5},\quad
 \epsilon d\,\log^m(2+d)=o(1)\quad\text{对每个固定 }m.
 \tag{8}
\]
此处严格用到 \(\sigma>1/2\)。在缩放空间的半径 1 至 2 之间平滑截掉内圈，两组初值在外端是一阶相符的。以 \(Z\) 表示 Minkowski 经典交换向量场，包括平移、Lorentz 生成元和伸缩。写 \(\partial\) 为缩放后导数。任取预先固定的有限阶 \(m\)，在 \(0\le s\lesssim d\) 有
\[
 \|\partial Z^{\le m}(h_1,v)\|_2\lesssim\epsilon,\qquad
 \|\partial Z^{\le m}(h_1-v)\|_2\lesssim\epsilon^2(1+s)^{1/2}.
 \tag{9}
\]
给出短证明，免用长期稳定性或外端辐射衰减。截断后解约化波方程，源为光滑系数乘 \((\partial h_1)^2\)，主部 \(g^{\mu\nu}\partial_\mu\partial_\nu\)。初始各阶交换能量分别为 \(O(\epsilon)\)，差为 \(O(\epsilon^2)\)，由全阶衰减、\(\sigma>1/2\) 和递归求时间导数成立。用足够更高阶能量作自举。在 \(s\lesssim d\) 上，普通空间 Sobolev、齐次 Sobolev 及高阶平移能量给出低阶 \(Z^I h_1,\partial Z^I h_1=O(\epsilon)\)。在含高阶未微分 \(Z^I h_1\) 的乘积上，可用 \(\|Z^I h_1\|_6\lesssim\|\partial Z^I h_1\|_2\) 配低阶 \(\|\partial^2 Z^J h_1\|_3\lesssim\epsilon\)。交换能量的不等式故只需 \(C\epsilon\) 的增长率，(8) 即闭合。初始非紧支可先在远端再截断，各界一致。

进一步在全空间有低阶 \(|Z^I h_1|\lesssim\epsilon(1+s)^{-1/2}\)。在 \(|x|\gtrsim s\) 由径向积分及角 Sobolev 得出，在内部用 Klainerman–Sobolev 给 \(|\partial Z^I h_1|\lesssim\epsilon(1+s)^{-3/2}\) 于 \(|x|\le s/2\)，再径向积分。一般 \(|\partial Z^I h_1|\lesssim \epsilon/(1+s)\)。因而把完整非线性源连同 \((\eta^{-1}-g^{-1})\partial^2h_1\) 移到平直波方程右边，对较低的指定 \(m\) 阶用多留的高阶能量，可一律将未微分因子放在 \(L^\infty\)，得源的 \(L^2\) 界 \(C\epsilon^2(1+s)^{-1/2}\)。积分给出 (9) 第二式。

在球冠、零圆柱及缩放坐标中有固定小厚度的外邻域，\(|x|\asymp d\)。由角 Sobolev、径向积分，及对导数的径向一维 Sobolev，(9) 给出
\[
\begin{array}{ll}
 |Z^I(h_1,v)|\lesssim\epsilon d^{-1/2},&
 |\partial Z^I(h_1,v)|\lesssim\epsilon d^{-1},\\
 |Z^I(h_1-v)|\lesssim\epsilon^2,&
 |\partial Z^I(h_1-v)|\lesssim\epsilon^2d^{-1/2}.
\end{array}\tag{10}
\]
所用阶数固定，(9) 可预留任意有限余量。所有截断的影响只到 \(|x|\le 2+s+O(\epsilon d)\)，与所用区域分离，初始规范约束在未截部分传播。由真空 Cauchy 唯一性这些外部区域是物理发展的一部分，改变截断尺度时重叠区的波坐标相同。沿实际射线的相同估计可在首次离开前使用。

沿每根初频为 1 的真实射线，把初切的实际径向单位屏向量平行移动作 \(E\)。固定末时 \(t\) 用其相应 \(q\) 缩放整个前段。初始位置到平直参考线无误差，方向和屏的误差为 \(O(\epsilon)\)。由于 \(|\partial h_1|\lesssim\epsilon/(1+s)\)，测地线和平移常微分方程给出
\[
 |\ell-T|+|E-e|+|dt/d\lambda-1|\lesssim\epsilon\log(2+d),
 \qquad q^{-1}|\gamma_\varphi(t)-(p_\varphi+tT)|
       \lesssim\epsilon d\log(2+d).
 \tag{11}
\]
\(\lambda\) 是原始仿射参数。由 (8)，轨迹全程留在未受截断影响的外部，且在同一个 \(q\) 缩放下离参考轨迹小于任意固定小常数。这个结论也适用于将 \(t_*\) 放大固定倍。

### 3.4　不能用全曲率估计替代的两处零向增益

以下到 (14) 均以 \(q\) 缩放后的单位计算。在各测点选局部平直径向零架 \(L=\partial_t+u,\ \underline L=\partial_t-u,\ e_A\perp u\)。对协变 Weyl 分量称 \(L\) 个数减 \(\underline L\) 个数为权 \(b\)，故 \(-2\le b\le 2\)。基向量均先冻住再作笛卡尔导数。由 (10) 得
\[
\begin{array}{c|ccc}
 & b=2,1 & b=0,-1 & b=-2\\ \hline
 |W| & C\epsilon d^{-5/2}& C\epsilon d^{-2}& C\epsilon d^{-1}\\
 |\partial W| & C\epsilon d^{-3}& C\epsilon d^{-2}& C\epsilon d^{-1}.
\end{array}
\tag{12}
\]
这里第二行表示把 \(\partial W\) 投到给定四个槽，导数方向任意。验证如下。

1. 记 \(G\) 为 \(L\) 或 \(e_A\)。在测点 \(G\) 可用 \(d^{-1} Z\) 表出，故 \(\partial_G\partial v=O(\epsilon d^{-2})\)。在波规范下
\[
 \partial_{\underline L} v_{LL}
   =2\partial_A v_{AL}-\partial_L(v_{AA}),\qquad
 \partial_{\underline L} v_{LA}
   =-\partial_L v_{\underline L A}+2\partial_B v_{BA}
                         -\partial_A(\operatorname{tr}_\eta v).
\]
所以 \(U=L,e_A\) 时 \(\partial v_{LU}=O(\epsilon d^{-3/2})\)，\(\partial^2 v_{LU}=O(\epsilon d^{-2})\)。两个坏导数在曲率中若没落到这类系数，只能是 \(b=-2\)。由此先得除最坏项外各项 \(O(\epsilon d^{-2})\)。再多求一次任意导数仍成立，因平移可作交换场。最坏项直接用 (10)。

2. 二个好导数的 \(LL, LA\) 型 Hessian 为 \(O(\epsilon d^{-5/2})\)，沿径向 \(L\) 求导时平直角架可取常，系数导数也只出现 \(d^{-2}Z\)。\(AB\) 型 Hessian 另有 \(O(d^{-1})\partial_r\)，在作用于 \(v_{LU}\) 时仍有同界。故 \(W_{ALBL}\) 已得所需界。\(W_{\underline L L A L}\) 中的 \(\partial_{\underline L}\partial_A v_{LL}\) 用第一条规范恒等式，\(\partial_{\underline L}\partial_L v_{LA}\) 用平直波方程改成 \(\sum_B\partial_B^2 v_{LA}\)，其余直接满足。权 1 的其余分量由无迹性给出。

3. 对权 2、1 的分量，好方向导数有 \(O(\epsilon d^{-3})\) 界。确实曲率的旋转、径向 boost、伸缩 Lie 导数满足同样的第一行估计，它们来自交换后的线性真空解。改为普通导数时角旋转单次改变槽至多降低一权，径向 boost 与伸缩保持权。坏方向用微分 Bianchi，
\[
 \partial_{\underline L} W_{ALBL}
   =-\partial_A W_{L\underline L BL}-\partial_L W_{\underline L A BL},\qquad
 \partial_{\underline L}W_{\underline L L A L}
   =-\partial_A W_{\underline L L L\underline L}
       -\partial_L W_{\underline L L\underline L A}.
\]
角导数涉及的权至少为 0，旋转一次仍至少为 \(-1\)。最后的 \(\partial_L\) 由伸缩和径向 boost 的和表示，无降权。由此验证 (12)。

对 \(D=R^g-W\) （此处 \(D\) 暂指曲率差）有
\[
\begin{array}{c|ccc}
 & b=2 & b=1,0,-1 & b=-2\\ \hline
 |D| & C\epsilon^2 d^{-2}& C\epsilon^2 d^{-3/2}& C\epsilon^2 d^{-1/2}.
\end{array}
\tag{13}
\]
确实全下标曲率的非 Hessian 项为 \(O(|\partial h_1|^2)\)。令 \(w=h_1-v\)，由精确波规范，其平直规范右端为 \(O(h_1\partial h_1)\)，一阶导为 \(O((\partial h_1)^2+h_1\partial^2 h_1)\)，两者均为 \(O(\epsilon^2 d^{-3/2})\)。由 (10) 及上述第 1 点代数，
\[
 |\partial w_{LU}|\lesssim\epsilon^2 d^{-1},\qquad
 |\partial^2w_{LU}|+|\partial_G\partial w|\lesssim\epsilon^2 d^{-3/2}.
\]
第 2 点对 \(ALBL\) 的计算只用一阶规范和好方向，无需对 \(w\) 使用齐次波方程，故此分量为 \(O(\epsilon^2d^{-2})\)。这便是 (13)。此处 \(D\) 无需在平直背景无迹。

### 3.5　合并

在零圆柱及 (11) 的小位移上，平直 \(T\) 与径向 \(L\) 的夹角为 \(O(d^{-1/2})\)。记 \(\delta=d^{-1/2}\)。对 \(e\wedge T\) 或 \(E\wedge\ell\)，二向量权 \(1,0,-1\) 的分量依次为 \(O(1),O(\delta),O(\delta^2)\)，因 \(T\) 在 \(\underline L\) 上的系数为 \(O(\delta^2)\)，而 (11) 和 (8) 给出更小误差。故用 (13) 可将真实曲率换成同点 \(W\)，损失 \(O(\epsilon^2d^{-2})\)。再用 (12) 第一行把真实二向量换成平直二向量，最坏权 \(-2\) 的改变量尚含另一因子 \(O(\delta^2)\)，故损失至多 \(C\epsilon^2 d^{-2}\log(2+d)\)。最后两二向量均固定为 \(e\wedge T\)，(12) 第二行给出该收缩的任意一阶导数为 \(O(\epsilon d^{-3})\)，可用 (11) 换到参考点。这就是为何在发生器位置误差上不能仅用全曲率导数。

换回原单位得到
\[
 |R^g(E,\ell,E,\ell)(\gamma_\varphi(t))-W(e,T,e,T)(p_\varphi+tT)|
 \lesssim \frac{q^{-2\sigma}\log(2+d)}{(R+t)^2} .
 \tag{14}
\]
积分 (7) 的误差至多
\[
 C R^2 \int_0^{t_*}\frac{q^{-2\sigma}\log(2+d)}{(R+t)^2}\,dt
 \lesssim R^{(4/5)(1-2\sigma)}\log(2+R)=o(1).
\]
在终端球冠上 \(X=|x|L-(|x|-t)\partial_t\)，\(T\wedge X\) 的权 1 分量为 \(O(R)\)，权 0 分量为 \(O(R^2/(R+t_*))\)，权 \(-1\) 分量有相同的后一界。因 \(0\wedge u\) 平衡且球冠面积 \(O(R^2)\)，由 (12)
\[
 |\Phi(t_*)|
 \lesssim R^3 q^{-2}\epsilon d^{-5/2}
 \lesssim R^{(2-4\sigma)/5}=o(1).
\]
将 (6)、(7)、(14) 合并即为 (5)。条件 (4) 下的命题得证。

## 4　双向合并，原拓扑中的逐条定量聚焦

16:21 UTC。进一步可把 (5) 从圆周平均变成每条经过远端的双向近掠射线的结论。**本节不再要求存在半端、视界、边界切口、延拓或非膨胀条件。**

**命题。** 取 \(X\) 中任一非 Minkowski 初值，在任一渐近平坦端上用允许的坐标。设 \(x\) 是初面点、\(|x|=R\)，\(v\) 为与 \(x\) 欧氏正交的单位向量。取初频 1，初始空间单位切向与 \(v\) 相差 \(O(R^{-\sigma})\) 的任一未来向零测地线，仿射参数 \(\lambda\) 从初面起算。屏标架作平行移动，初始以径向和圆周向正交归一，必要时先投到实际屏上。则
\[
\boxed{
 \int_{-R^{4/3}}^{R^{4/3}}
 R^g(E_{\rm rad},\dot\gamma,E_{\rm rad},\dot\gamma)\,d\lambda
  =-\frac{4(E_{\rm ADM}+P_{\rm ADM}\cdot v)}{R^2}+o(R^{-2}).}
 \tag{15}
\]
对给定初值、固定的初向误差常数，余项一致于位置和方向。这里 \(P\) 用 \(K=\frac12\mathcal L_n h\) 及 \(8\pi P_i=\lim\int\pi_{ij}u^j\) 的号。尤其这些射线不可能在
\[
      [-C R^{8/3}, C R^{8/3}]
      \tag{16}
\]
上都存在且该段无共轭点，\(C\) 仅依赖所取初值和初向误差常数。可将 \(8/3\) 略降，只需把 \(4/3\) 换成 \(1+b\)，其中 \(1/3<b<\sigma/(1+\sigma)\)，则 (16) 中为 \(3-b\)。以下写 \(4/3\) 版本。

### 4.1　扩大射程时所需的两处改善

仍令 \(v=e_3\)，§3 中作线性波的张量 \(v\) 在本节改写为 \(v_{\rm lin}\)。在 \(|t|\le 3R^{4/3}\) 上取原 \(q,d,\epsilon\)（用 \(|t|\) 代替 \(t\)）。此时 (8) 改为
\[
 d\lesssim R^{2/3},\qquad
 \epsilon\sqrt d\log^m(2+d)=o(1).
 \tag{17}
\]
首先，(9) 仍成立。说明高阶交换能量 \(M\) 的闭合。记 \(\mathcal E_M=\|\partial Z^{\le M}h_1\|_2\)，自举为 \(O(\epsilon)\)。主能量的系数导数项用 \(C\epsilon/(1+s)\)。交换后最高因子若有微分，低阶未微分因子的 \(L^\infty\) 界为 \(C\epsilon/\sqrt{1+s}\)，带微分的更小。若最高阶为无微分因子 \(f=Z^I h_1\)，则与它相乘的低阶一阶或二阶导数用
\[
 C\epsilon(1+s+r)^{-1}(1+|s-r|)^{-1/2}.
\]
此处 \(r\) 为缩放半径。由沿径向积分有 \(\int_{S_r}|f|^2dS\le r\mathcal E_M^2\)。乘积的 \(L^2\) 范数于是至多
\[
 C\epsilon\mathcal E_M
  \left(\int_0^\infty\frac{r\,dr}{(1+s+r)^2(1+|s-r|)}\right)^{1/2}
 \lesssim\epsilon\mathcal E_M
   \sqrt{\frac{\log(2+s)}{1+s}} .
\]
其它低阶因子有界。因此 Grönwall 指数 \(O(\epsilon\sqrt d\sqrt{\log(2+d)})=o(1)\)。低阶差能量 (9) 第二式照旧。截断影响域的速度修正由 \(|h_1|\lesssim\epsilon(1+s)^{-1/2}\) 控制，总偏差为 \(O(\epsilon\sqrt d)\)，故外端解仍是实际解。

其次，(11) 的位置误差现在只保证其横向为 \(O(\epsilon d\log(2+d))\)，可以超过一个 \(q\)。但零条件和初始速度给出
\[
 |\ell^3-1|\lesssim |h_1|+|\ell^\perp|^2,\qquad
 q^{-1}|\gamma_\varphi^3(t)-t|
 \lesssim\epsilon\sqrt d+\epsilon^2d\log^2(2+d)=o(1).
\]
在 \(0\le s\le t/q\) 内，横向误差为 \(O(\epsilon s\log(2+d))\)，原横径 \(R/q\asymp\sqrt d\)。因此其影响到当前半径的误差至多 \(C\epsilon\sqrt d\log(2+d)+C\epsilon^2d\log^2(2+d)=o(1)\)，由平直半径 \(\sqrt{(R/q)^2+s^2}\) 的一阶、二阶导数即可得。真实轨迹及同刻连接到参考轨迹的直段遂留在外端估计区。于所测末时 \(|h_1|\lesssim\epsilon d^{-1/2}\)，故 \(T\) 换成 \(\ell\) 后沿径向 \(\underline L\) 的分量仍是 \(O(d^{-1})\)。屏的偏差 \(O(\epsilon\log(2+d))=o(d^{-1/2})\)。§3.5 的二向量三个权估计不变。(12) 和 (13) 已在位置直段上成立，(14) 的推导全部有效。负时间反演使用 \(-T\) 和反向零架。

故逐线实际积分与参考线性积分的差至多
\[
 O\!\left(R^{-2+(2/3)(1-2\sigma)}\log R\right)=o(R^{-2}).
\]
换成仿射参数仍然成立，因参考投影界 \(Cq^{-2}\epsilon d^{-5/2}\) 乘 (11) 中速度误差后由 (14) 的右端控制。末时为 \(a R^{4/3}\)，\(1/2\le a\le 3\) 时，(12) 给参考投影 \(O(R^{-3-2\sigma/3})\)，乘末段长度 \(O(R^{4/3})\) 已为 \(o(R^{-2})\)。可独立改变两端截止或改用仿射长度。所有计算对整个二乘二屏矩阵有效。

### 4.2　用两维 Bianchi 从圆周平均恢复逐点径向分量

在水平面 \(\zeta=x^1+i x^2,\ R=|\zeta|\) 外部定义
\[
 I_{ab}(\zeta)=\int_{-R^{4/3}}^{R^{4/3}}
   W(e_a,T,e_b,T)(t,x^1,x^2,t)\,dt,\qquad
 f(\zeta)=I_{11}-iI_{12}.
\]
这是同一组外端线性数据的场。矩阵对称无迹。由 (12) 及 \(q=cR^2/(R+|t|)\)，有 \(|I|\lesssim R^{-1-\sigma}\)。在水平 Bianchi 式
\[
 \partial_a W_{bT cT}-\partial_b W_{aT cT}
   =-\partial_T W_{ab cT}
\]
中右边是沿线的全导数。末端 \(W_{ab cT}\) 的界也为 \(O(q^{-2}\epsilon d^{-5/2})\)。因为 \(e_a\wedge e_b\) 的权 \(0,\pm1\) 系数依次是 \(O(1),O(d^{-1/2})\)，另一个二向量系数如 §3.5，代入 (12) 即得。移动的积分上限还需乘 \(O(R^{1/3})\) 的导数。因此
\[
 |\partial_{\bar\zeta}f|\lesssim R^{-3-\eta},\qquad
 \eta=(2\sigma-1)/3>0 .
\]
这里将两个 Codazzi 残量和无迹性合并即为两条 Cauchy–Riemann 残量。把 \(f\) 在内圈截掉，记 \(G=\partial_{\bar\zeta}f\)。Cauchy 核表示
\[
 f(\zeta)=\frac1\pi\int_{\mathbb C}\frac{G(w)}{\zeta-w}\,dA(w)
       =\frac{A_1}{\zeta}+\frac{A_2}{\zeta^2}+o(R^{-2}) .
\]
确实 \(G\) 一阶矩绝对可积，外圈 \(|w|>R/2\) 的核积分为 \(O(R^{-2-\eta})\)，内圈展到一阶，可能的整函数由无穷远衰减为零。衰减还给 \(A_1=0\)。此展开中余项对所有旋转标架一致，由初始修正及 (9)–(13) 只用共同衰减常数。

最后取两个初面半端，正半端用未来向，负半端把第 3 轴与时间同时反向，故两零法线方向相反，初切 \(\chi\) 项相消。曲率比较只用同一线性化初值，两个赤道项也抵消。由 (6)、(7) 得
\[
 16\pi(E_{\rm ADM}+P_{\rm ADM}\cdot v)
 =-2 R^2\int_0^{2\pi}\operatorname{Re}
           (e^{2i\varphi} f(Re^{i\varphi}))\,d\varphi+o(1)
 =-4\pi\operatorname{Re} A_2+o(1).
\]
这里球冠末项的估计在新射程只会改善。径向投影即为 \(\operatorname{Re}(e^{2i\varphi}f)\)。这就证明了 (15)，无需确定其余分量中 \(\operatorname{Im}A_2\) 的值。

### 4.3　把真实积分变成共轭点上界

真空及原空间的光滑完备衰减假设符合三维 [时空正质量刚性](https://arxiv.org/abs/2203.01984)，所以非 Minkowski 时 \(E_{\rm ADM}-|P_{\rm ADM}|>0\)。若零段在 \([-D,D]\) 存在且无共轭点，由稍靠左于 \(-D/2\) 的初点的 Jacobi 张量构成对称光学矩阵 \(B\)，在中部满足
\[
 B'=-B^2-\alpha,\qquad (\operatorname{tr}B)'=-|B|^2,\qquad
 \alpha_{ij}=R^g(E_i,\dot\gamma,E_j,\dot\gamma).
\]
正反向的标量比较在 \(|\lambda|\le D/4\) 给 \(|\operatorname{tr}B|\lesssim D^{-1}\)，\(\int_{-D/4}^{D/4}|B|^2\lesssim D^{-1}\)。令 \(T_*=R^{4/3}\ll D\)，分别在 \([-2T_*,-T_*]\)、\([T_*,2T_*]\) 选点使 \(|B|\lesssim(DT_*)^{-1/2}\)。在两点之间积分矩阵式并用 (15) 及可变截止，得到
\[
 cR^{-2}\le C_0(DT_*)^{-1/2}+C_0D^{-1}.
\]
取 \(D=C R^{8/3}\) 且 \(C\) 足够大，矛盾。证明只排除跨过该远端初点的双向长无共轭段，未假定延拓面光滑或某一时间方向已经完备。

### 4.4　非对角项与 Jacobi 矩阵的传递

事实上 \(\operatorname{Im}A_2=0\)。在 §3.2 的平直真空运算中把 \(W\) 换为第一对的 Hodge 对偶，电磁部分互换至符号，屏上把无迹矩阵第一指标旋转直角。两张半球合起的球面通量为零。为核查，磁部的径向积分是 \(\operatorname{curl}(K^{\rm corr}x)\) 的全球通量，因 \(K^{\rm corr}\) 对称。电部项为线性三维 Einstein 张量与旋转 \(J=\Omega x\) 的通量，因标曲率为零。用 (6) 的 \(T_{ijk}\) 分部，唯一余项是 \(\Omega_{ik}T_{ijk}\)，其相反数为
\[
 \partial_l\left(\Omega_{jk}k_{kl}-\Omega_{lk}k_{kj}
                       -\Omega_{jl}\operatorname{tr} k\right)
\]
（此处 \(k\) 为修正后数据），仍是反对称散度的全球通量。计算只用球壳即可。对偶的 (12) 仍成立，所以对偶的径向常数为零。这给出整矩阵
\[
 \int_{-T_*}^{T_*}\alpha\,d\lambda
   =R^{-2}
       \begin{pmatrix}-4m_v&0\\0&4m_v\end{pmatrix}+o(R^{-2}),
 \qquad m_v=E_{\rm ADM}+P_{\rm ADM}\cdot v .
 \tag{18}
\]

若从左端带入任意对称光学矩阵 \(B_-\)，\(|B_-|\le C R^{-2}\)，则直到右端一直无焦，并有
\[
 B_+=B_-+R^{-2}
       \begin{pmatrix}4m_v&0\\0&-4m_v\end{pmatrix}+o(R^{-2}).
 \tag{19}
\]
需核对 Riccati 二次项。由 (12) 和 §4.1，参考潮汐大小为
\(O(R^{-2-\sigma}(1+|\lambda|/R)^{\sigma-3})\)，与真实潮汐的比较在积分中有绝对 \(o(R^{-2})\) 的误差（可先以坐标时间积分再换回）。先在左半用左尾、右半用 (18) 和右尾，得
\[
 \left|\int_{-T_*}^\lambda\alpha\right|
 \lesssim R^{-2}+R^{-1-\sigma}(1+|\lambda|/R)^{\sigma-2}.
\]
右端平方在整个区间的积分为 \(O(R^{-4}T_*+R^{-1-2\sigma})=o(R^{-2})\)。自举 \(\int|B|^2\le R^{-2}\)，用积分方程立得改善并排除焦点。只取 \(\sup_\lambda |B|\) 乘区间长度不足以得到这个精度。

## 5　单方向可用的版本

在 §3 的半端上，令 \(\bar\theta_R\) 表示初面圆周上 \(\theta_+\) 的平均，\(T_*=R^{4/3}\)。若从 \(C_R\) 出发的每一条朝内未来法线都能走到仿射长 \(D_R\ge8T_*\)，且始终无相对该初始面的焦点，则
\[
 Q_R\ \le\ C_1 R^2
       \sqrt{\frac{\bar\theta_R+1/D_R}{T_*}}+o(1).\tag{20}
\]
确实每条线上 \(B(0)=\chi\)，\(\operatorname{tr}B(2T_*)\ge-2/(D_R-2T_*)\)，故在 \([T_*,2T_*]\) 可选点 \(s\) 使 \(|B(s)|\lesssim ((\theta_+(0)+1/D_R)/T_*)^{1/2}\)。逐线用平行屏和 \(\operatorname{tr}\alpha=0\) 得
\[
 \chi_{\tau\tau}+\int_0^s \alpha_{\rm rad,rad}
 =B_{\tau\tau}(s)+\int_0^s (B^2)_{\tau\tau}\ \ge -|B(s)|.
\]
首项用实际单位圆周向，屏另一向与径向相差 \(O(R^{-\sigma})\)。按 §4.1 可独立改变末时且余项一致，对 (5) 作圆周平均即得 (20)，选点无需可测性。

**推论。** 若 §2 的全部边界号条件成立，而 \(D\) 含有非零时空曲率、紧边界分支或另一端三者任一，则每一个充分大的初始圆周 \(C_R\) 上都有一根朝内未来法线，至多走 \(C_2 R^{8/3}\) 就不完备或已出现相对初面的焦点。因 §2 给 \(Q_R\ge c>0\)，取 \(C_2\) 足够大即与 (20) 矛盾。由此排除的是一个定量的单侧机制，已去掉产生加速所用的近似 Killing、光滑无膨胀条带和无限长生成元假设。若 \(\theta\) 符号未知而有别的理由给出 \(Q_R\ge c>0\)，则无限无焦要求 \(\bar\theta_R\gtrsim R^{-8/3}\)。这里不能把正膨胀的过去集边界自动送入 §2。

## 6　把近掠角宽扩到 \(R^{-(1-\sigma)/(2-\sigma)}\)

给出独立于切口选择的加宽。令 \(v\) 为初始空间切向作欧氏归一化后的实际方向，取 \(v=e_3\)，初点为 \((\zeta,z_0)\)，\(R=|\zeta|\)。对固定 \(C_*>0\)，设
\[
 b_0=\frac{1-\sigma}{2-\sigma},\qquad
 b_0\le b\le 1/3,\quad |z_0|\le C_* R^{1-b}.
\]
则 (15)、(18)、(19) 仍成立，积分端点换为 \(\pm c_* R^{1+b}\)，常数 \(c_*>0\) 足够小以容许指定的 \(C_*\)；(16) 对应指数为 \(3-b\)。这里 (19) 的初末屏基仍取水平径向和圆周方向再作实际正交归一。对 \(b=1/3\) 得宽 \(O(R^{-1/3})\)，对应的无共轭长度上界仍为 \(O(R^{8/3})\)。

证明中的平直参考线改为 \((t,\zeta,z_0+t)\)。设 \(q\) 的小常数先固定，再取 \(c_*\)，保证 \(|z_0|\le q/10\) 直到 \(3c_* R^{1+b}\)。§4.1 的外部因果余量、指向误差和二向量权皆保持。只需核查改变平直参考线对 \(W\) 的线积分的影响。

先在 \(z_0=0,\ t_*=R^{4/3}\) 把 §4.2 的 \(W\) 换为其固定方向导数 \(\partial_3 W\)。它仍满足平直真空 Bianchi。由 (12) 第二行及二向量权，在未缩放单位
\[
 |\partial_3 W_{aTbT}|\lesssim q^{-3}\epsilon d^{-3},\qquad
 |\partial_3 W_{ab cT}|\lesssim q^{-3}\epsilon d^{-5/2}.
\]
因此 \(\int_{-t_*}^{t_*}\partial_3 W_{aTbT}\,dt=O(R^{-2-\sigma})\)，而其 Codazzi 残量为 \(O(R^{-4-(2\sigma-1)/3})\)，包括移动上限项。对复表示再用一次 Cauchy 核，此时源有二阶绝对矩。因衰减严格快于 \(R^{-2}\)，前两系数为零，故此积分为 \(O(R^{-3})\)。把端点缩到 \(c_*R^{1+b}\) 所损失的尾部至多
\[
 C R^{-2-\sigma} (R^b)^{\sigma-2}=O(R^{-3}).
\]
另一方面未求导的原积分在缩短射程时损失至多 \(O(R^{-1-\sigma}(R^b)^{\sigma-2})\)，若 \(b>b_0\) 即为 \(o(R^{-2})\)，若 \(b=b_0\) 则使用原 \(X\) 的小 \(o\) 条件。具体地，在线性问题的 (9) 选 \(\epsilon=q^{-\sigma}\delta(q)\)，其中 \(\delta(q)\to0\)，由外端初值各阶小 \(o\) 及线性化修正的二次衰减可取。此尾段中 \(q\gtrsim R^{2/3}\)，故临界也为 \(o(R^{-2})\)。

最后，在 \(0\) 至 \(z_0\) 之间任意平移量上，(12) 第二行再交换一次平移给
\[
 |\partial_3^2 W_{aTbT}|\lesssim q^{-4}\epsilon d^{-3},\qquad
 \int_{-c_*R^{1+b}}^{c_*R^{1+b}}\!\!|\partial_3^2 W_{aTbT}|\,dt
       \lesssim R^{-3-\sigma};
\]
积分所用幂为 \((1+|t|/R)^{\sigma-2}\)，可积。对平移量 Taylor 展开，总改变为
\[
 O\big(|z_0|R^{-3}+z_0^2R^{-3-\sigma}\big)=o(R^{-2})
\]
因为 \(2/(2-\sigma)<1+\sigma\)。这给出加宽后的整矩阵。基于平方积分的 (19) 和共轭点结论照旧，(16) 只需相应调整 \(D\) 的幂。

## 7　对原 \(X\) 稳定的有限尺度判据

固定一份非 Minkowski 初值、固定端和固定 \(C_*\)。在 §6 取 \(b=1/3\)，定义
\(\eta=(2\sigma-1)/3\)。则可以在原 \(X\) 的一个邻域中一致采用以下界
\[
\begin{split}
 |z_0|&\le C_*R^{2/3},\qquad
 T_*=c_*R^{4/3},\\
 \left|\int_{-aT_*}^{b'T_*}\alpha\,d\lambda
          -R^{-2}\operatorname{diag}(-4m_v,4m_v)\right|
   &\le C R^{-2-\eta}, \qquad 1/2\le a,b'\le 2,\tag{21}\\
 m_v&\ge c>0 .
\end{split}
\]
也可在 \(\lambda=0\) 选与实际投影后两屏轴相差 \(O(R^{-\sigma})\) 的正交标架，沿线平移。若 \(z_0=0\)，可直接用 §4.1 容许的初向变化。

理由是 (9) 仅需固定有限阶的加权上界，线性修正、球面估计均一致。§4.2 的 Cauchy 核余项为 \(O(R^{-2-\eta})\)，由内圈估计 \(R^{-3}\int_{|w|\le R/2}|w|^2|G(w)|\,dA\) 即见。其余误差中，变动截止的尾积分也为这个量级，§4.1 的替换误差为 \(O(R^{-2-2\eta}\log R)\)，§6 的平移余项更小。ADM 荷对该拓扑连续。由约束，全球面积分从半径 \(R\) 至无穷的差一致为 \(O(R^{1-2\sigma})\)，固定球面上则只用初值和一阶导数。缩小邻域即可保持正质量的严格余量，得到 (21)。

**对单侧首达的含义。** 从 \(-2T_*\) 或更早处开始，若某平行屏中有对称光学矩阵 \(B\) 一直无焦到 \(D\ge 8T_*\)，则统一有
\[
 (\operatorname{tr}B(-2T_*))_+ + \frac{C}{D}
       \ \ge\ c\,\frac{T_*}{R^4} .\tag{22}
\]
事实上左侧控制 \([-2T_*,2T_*]\) 上的 \(\int |B|^2\)，在两个边带分别选小矩阵点，再用 (21) 和矩阵 Riccati 即得。因而早侧若为零膨胀、负膨胀或远点锥早支的膨胀已足够小，则无需向过去追溯到 \(-C R^{8/3}\) 也有单向的无焦长度上界。对真实先到达光线，适用前提是相应光学矩阵沿这段确由无焦的先到达支产生，不能由端点有一条可达光线替代。

## 8　无膨胀候选切口的端与适用限制

若在原始初面上有光滑、真嵌入、连通、无边界的非紧切口 \(S\)，在所考察端足够远处 \(\chi=0\)，则每张外部叶自动是渐近平面图。事实上 \(\Pi_\nu=K|_{TS}\) 给 \(|\Pi_\nu|=o(r^{-1-\sigma})\)。在 \(S\) 上 \(f=r^2\) 满足
\[
 \nabla_S^2 f=2h|_S+o(r^{-\sigma}).
\]
故外部临界点只能是严格极小；因真嵌入与连通，一旦内圈已交 \(S\)，外圈不能再产生新分支而始终不合并。故足够远时每支按半径为圆柱。沿梯度轨道对 \(f\) 微分 \(|\nabla_S f|^2\) 得 \(4+o(r^{-\sigma})\)，从而 \(|\nabla_S r|^2=1+o(r^{-\sigma})\)。圆周弧长元的对数导数为 \(1/r+o(r^{-1-\sigma})\)，故整圈长度 \(O(r)\)。欧氏单位法向沿切向每单位路程变化 \(o(r^{-1-\sigma})\)，故每支法向沿径向收敛，沿整圈振荡 \(o(r^{-\sigma})\)，统一趋于常方向。沿径向积分，高度 \(o(r^{1-\sigma})\)。对极限平面的正交投影在去掉大圆盘后是有限覆盖。不同层可按高度全序，单值延拓不能置换该序，故每个连通外支均为一层。用 \(\Pi_\nu=K|_{TS}\) 的图方程递推得各阶小 \(o\)，可作 §3 开头的拉直。若同一原端有多层，所取一侧可能有夹于两层之间的端，此时没有自动满足 §2 的端形状。

**实质缺口。** 以上排除的反例机制限于出现相应非膨胀或近似静止加速外区的情形。原题的可延拓出口未给出这样的切口。更一般的真实过去边界即使光滑，也可能未来膨胀为正，不能据此推出半端零荷正下界。逐线公式 (21) 是对物理真空曲率的结果，时间区间横跨原始初面。若某接收者只与后半程有因果关联，不能将前半程当作其真实输入；(22) 需要另行取得早侧无焦光学矩阵和膨胀上界。未证明每个弱延拓都要求一根上述长线，亦未从此构造原 \(X\) 中非贫乏的可延拓初值。

相关背景见 [Penrose、Sorkin 与 Woolgar 的零测地线时间延迟方法](https://arxiv.org/abs/gr-qc/9301015) 及 [Galloway 的零分裂结果](https://arxiv.org/abs/math/9909158)。这里 (21) 的推导在初面的有限双向外部完成，没有调用渐近简单性或完整零无穷远。未对这些局部结果作独立优先权调查。

### 8.1　长度指数端点

在 §4 的原始近掠条件下，对单份 \(X\) 初值，还可取 \(b=\sigma/(1+\sigma)\)，对应双向长度 \(O(R^{3-\sigma/(1+\sigma)})\)。只需删除 (17) 中的对数损失。令 \(\epsilon=\delta(q)q^{-\sigma}\)，其中 \(\delta(q)\to0\) 控制所用有限阶初值。在 §4.1 高阶未微分项配低阶二阶导数时，由平直向量场的代数不等式
\[
 (1+|s-r|)|\partial f|\lesssim\sum_{|I|\le 1}|Z^I f|
\]
用于 \(f=\partial Z^J h_1\)，低阶二阶导数的 \( (1+|s-r|)^{-1/2}\) 可换成 \( (1+|s-r|)^{-3/2}\)。若最高阶无微分项来自半线性系数，则至少同时有两个低阶一阶导数，平方积分也无对数。故只需 \(\epsilon\sqrt d=o(1)\)。沿参考线的前段有 \(1+r-s\gtrsim d/(\sqrt d+s)\)，真线在径向误差小于固定常数时仍然成立。Klainerman–Sobolev 遂给
\[
 \int_0^{t/q}|\partial h_1|\,ds
   \lesssim\epsilon\int_0^{Cd}
     \frac{1}{\sqrt d+s}\sqrt{\frac{\sqrt d+s}{d}}\,ds
   \lesssim\epsilon .
\]
故 (11) 及径向位置自举也无对数。这里 \(\epsilon\sqrt d=o(1)\) 恰由初值小 \(o\) 保证。§4.2 的主项仍在原 \(R^{4/3}\) 处求得，增加的线性积分尾段由 (12) 给 \(O(R^{-2-(2\sigma-1)/3})\)。由此端点亦可用。对邻域一致的判据，直接使用 §7 的版本即可。

### 8.2　量纲与方向复核

取平直背景的静态线性质量项 \(k_{ij}=2m\delta_{ij}/r,\ K=0\)。球面电曲率 \(E_{rr}=-2m/r^3\)，半球 \(\Phi(0)=-4\pi m\)。沿 \(p_\varphi+tT\)，径向潮汐为 \(-3mR^2(R^2+t^2)^{-5/2}\)，其正半线积分为 \(-2m/R^2\)，全线为 \(-4m/R^2\)。这也核对了 (6)、(7) 和 (15) 的系数及号。若改用 \(K=-\tfrac12\mathcal L_n h\) 定义动量，则对应的 \(P\) 号反转。

2026-12-27 16:28 UTC 收卷。按本批要求，未向主攻方或任何外部窗口发送。
