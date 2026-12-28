# H 席第 1 轮

UTC 2026-12-27，准备读交接至 00:34:32。净主攻始 00:34:32，按负责人指定计时。实际模型和速度未核实。

异常计时暂记。00:44:17–00:49:44、01:06:38–01:11:45、01:20:27–01:26:09、01:27:24–01:33:09 四次时钟大跳，保守各扣全区间，合计 22 分 01 秒。故净 60 分钟预计不早于 01:56:33。

后续又遇 01:34:07–01:39:44、01:42:54–01:48:27，累计保守扣 33 分 11 秒，暂定 02:07:43 满。

## 一、任意紧初值的第一种思路

若一整族解在某局部管上有一致弱延拓且视界上的剪切消失，Einstein 协变辛流的边界通量可能退化。不能仅以 Baire 一致界在参数上求导。沿二进深度任意小振幅地接入频率任意高的参数振荡而保持时间导数平方可积，就是泛函分析上的障碍。无限维非挤压也有障碍，全阶光滑邻域一般不含正半径的能量球。转用不含参数导数的单解通量。

## 二、周期仿射零管的刚性

**命题 H1。** 设一片光滑真空区有坐标

\[
g=2\,dv(dr-\phi\,dv)+\gamma_{AB}\,dx^A dx^B,\quad
0<r<r_*,\quad v\in\mathbb R/P\mathbb Z,\quad x\in U\subset\mathbb R^2.
\]

假设 \(\gamma\) 连续正定到 \(r=0\)，局部到边界属 \(W^{1,2}\)，\(\phi(0)=0\)，且 \( -C\le b:=\partial_r\phi\le-c<0\)。则在局部角片上重标 \(v,r\) 后，

\[
g=2\,dV\left(dR+\frac{R}{1+aR}\,dV\right)+(1+aR)^2\gamma_0(x),
\qquad a\text{ 为常数},\quad K(\gamma_0)=-2a .
\]

特别有局部 Killing 场。角片无需闭合，不假设 \(\partial_v\gamma(0)=0\)，不设任何高频界。此处无混合项 \(g_{vA}\) 是实质条件，普通仿射零坐标一般有此项。

### 2.1 方程

置 \(Q=\sqrt{\det\gamma}\)，\(l=\partial_r,\ n=\partial_v+\phi l\)，

\[
B_i=\tfrac12\gamma^{-1}\partial_i\gamma,\quad
\theta_i=\operatorname{tr} B_i=\partial_i\log Q,\quad
T_i=B_i-\tfrac12\theta_i I,\quad D_i Z=\partial_i Z+[B_i,Z]
\]

对 \(i=l,v\) 定义并线性组合至 \(n\)。内积取角度量给的内积。记 \(X=\theta_l,\ Y=\theta_n,\ S=T_l,\ W=T_n\)。真空给出

\[
\begin{aligned}
lX&=-\operatorname{tr}B_l^2,\\
l(b+\theta_v)&=-bX-\operatorname{tr}(B_l B_v),\\
nY-bY+\tfrac12Y^2+|W|^2&=\Delta_\gamma\phi,\\
D_n(\sqrt Q\,S)+b\sqrt Q\,S&=-\tfrac12 X\sqrt Q\,W,\\
D_l(\sqrt Q\,W)&=-\tfrac12 Y\sqrt Q\,S,\\
lY+XY&=K(\gamma).
\end{aligned} \tag{1}
\]

前三行直接算 \(R_{rr},R_{rv},R_{nn}\)，第三行保留非测地项。后三行来自 \(R^A{}_B=0\)。若 \(h=2\,dv(dr-\phi\,dv)\)，角向 Ricci 矩阵为
\(K I-Q^{-1}\partial_i(Qh^{ij}B_j)\)，这里 \(i,j=r,v\)。对 \(h\) 的角导数的迹和两两乘积迹均为零。散度中可改用 \(D_i\)，且 \(D_v B_l=D_l B_v\)，即得各式。

### 2.2 低阶控制

以下固定相对紧角片，所有统一界在此片上说。\(X\) 随 \(r\) 不增且下有界。由 \(\log Q\) 连续到零，

\[
\int_0^{r_0}|X|\,dr+\int_0^{r_0}r|B_l|^2\,dr\le C,\qquad
\sup_{v,x} r|X(r)|=o(1).
\]

第二项用第一式分部。写 \(C_*=b+\theta_v\)。沿 \(l\)，(1) 第二、五式构成 \(C_*,W\) 的线性系统，因 \(Y=C_*-b+\phi X,\ T_v=W-\phi S\)，其系数由 \(C(|X|+|S|)\) 控制，非齐次项再加 \(Cr|S|^2\)。故

\[
|C_*|+|W|+|Y|\le C\exp(C\sqrt{\log(r_0/r)})\le C_\epsilon r^{-\epsilon}.
\]

为把它改成可控制边界迹的界，对几乎每个 \(x\) 记
\(E=E(x)=1+\iint|B_l|^2\,dr\,dv\)，\(E\in L^1_x\)。对 \(f=Q(r)-Q(r/2)\)，有 \(\|f\|_{L^2_v}\le C\sqrt{rE}\) 和 \(\|\partial_v f\|_\infty\le C r^{-1/4}\)。一维插值、\(Q\) 有界及二进求和给

\[
\|Q(r)-Q(0)\|_{L^\infty_v}\le C E^{1/3}r^{1/4},\quad
|X|\le C E^{1/3}r^{-3/4},\quad
\int_s^{2s}|S|\,dr\le C E^{1/6}s^{1/8}.
\]

末两式用 \(X\) 单调及 (1) 首式。在 \(r<r_0 E^{-2}\) 累加末式有统一界。更大的 \(r\) 用上面的 \(r^{-\epsilon}\)，再沿 \(l\) 积到零，得到对任意小 \(\epsilon>0\)

\[
\sup_{r,v} (|C_*|+|Y|+|W|+|\theta_v|)\le C_\epsilon E^\epsilon.
\]

系统系数和右端沿 \(l\) 可积，所以 \(C_*,W\) 有极限 \(C_0,W_0\)，任意有限 \(L^p_{v,x}\) 强收敛。\(Y=\theta_v+o(1)\) 弱收到 \(Y_0=\partial_v\log Q_0\)，\(b\) 弱收到 \(b_0=C_0-Y_0\in[-C,-c]\)。

### 2.3 弱视界的 Raychaudhuri 不等式

取 \(s=-\log r,\ \alpha=\phi/r\)，则 \(\partial_s\alpha=\alpha-b\)。以非负光滑 \(\psi(v,x)\) 乘 (1) 第三式并用 \(Q\,dv\,dx\,ds\) 积分，对 \(s\in[s_0,L]\) 作 Cesàro 平均。角 Laplace 项移两次导数后，每层积分受 \(Cr(1+\|\partial_x\gamma\|_{L^1_{v,x}})\) 控制，在 \(ds\) 下可积。\(n=\partial_v-\alpha\partial_s\) 分部后端项平均趋零，被积式为

\[
Q\left[-Y\partial_v\psi+
\psi\big((\alpha-b)Y-bY-\tfrac12Y^2+|W|^2\big)\right].
\]

用 \(Y=C_0-b+o_{L^p}(1)\)。第一项积 \((\alpha-b)Y=(\alpha-b)^2+(\partial_s\alpha)(C_0-\alpha)+o_{L^1}(1)\)，替 \(Q\) 为 \(Q_0\) 后中项平均趋零。另 \(-bY-\tfrac12Y^2=\tfrac12Y^2-C_0Y+o_{L^1}(1)\)。下半连续性给

\[
\partial_v(Q_0Y_0)+Q_0(\tfrac12Y_0^2-C_0Y_0+|W_0|^2)\le0.
\]

几乎每个 \(x\) 上 \(Q_0\) 关于 \(v\) 为 Lipschitz，\(Q_0Y_0\) 为 BV。除 \(Q_0\) 得
\(\partial_vY_0-b_0Y_0+\tfrac12Y_0^2+|W_0|^2\le0\)。
乘积分因子在周期上用 \(b_0\le-c\)，得 \(Y_0\le0\)。又 \(Y_0=\partial_v\log Q_0\) 均值为零，故 \(Y_0=W_0=0\)。

### 2.4 消去全部剪切

固定上述好 \(x\)。由 (1) 第五式和零迹，

\[
|W(r,v)|\le C(x)\int_0^r|S(s,v)|\,ds.
\]

第四式给
\[
\partial_v(Q|S|^2)+\partial_r(\phi Q|S|^2)
=-bQ|S|^2-XQ\langle S,W\rangle .
\]

在 \(0<r<d\) 及整周期上积分，下端沿一列 \(r\downarrow0\) 通量趋零，上端通量非正。故

\[
c'\|S\|_2^2\le C\|S\|_2\|XW\|_2
\le C(x)\sup_{r<d,v}|rX|\,\|S\|_2^2,
\]

末步用 Hardy 不等式。小 \(d=d(x)\) 时 \(S=W=0\)。在 \(r>0\) 固定 \(x\) 后这是有光滑系数的齐次一阶系统，\(\phi<0\)，可用零初值唯一性推至整个管。再由内部连续性对全部 \(x\) 成立。

### 2.5 剩余方程

无剪切及 (1) 首式给 \(\gamma=(1+ra(v,x))^2\gamma_0(x)\)。此处迹和 \(a\) 都可由两个正深度反求为光滑函数，且 \(Y_0=0\) 消去 \(\gamma_0\) 对 \(v\) 的依赖。\(R_{rA}=0\) 给 \(\partial_A X=0\)，故 \(a=a(v)\)。\(R_{vA}=0\) 变为 \(\partial_A b=0\)，故 \(\phi\) 与 \(x\) 无关。第二式是关于 \(b\) 的正规 ODE，故它光滑到零。

取正周期函数 \(h\) 解 \(h'+b_0 h=-1\)，作 \(dv/dV=h,\ r=R/h\)。新 \(\phi\) 为 \(h^2\phi(v,R/h)+Rh'\)，因此新 \(b_0=-1\)。新坐标中 (1) 末式在零上给 \(K(\gamma_0)=2(a'-a)\)，周期性迫使 \(a\) 常数；(1) 第二式解出 \(\phi=-R/(1+aR)\)。证毕。

### 范围

仅本坐标类内的单解刚性，暂未对一般囚禁、首点、尖点、隐藏无穷远或可见边界证明排除。与 Claude 侧 J2 的差异是完全不用切向高频界，代价是零混合项及 \(b\) 的两侧界。若另用局部 Killing 场在泛型初值中不出现的结论，要确保它的范围确实包含整个发展里的局部场。

## 三、一般混合项的正能量与角有限传播

**命题 H2。** 仍要求周期仿射零管，但容许

\[
g=2dv(dr-\phi\,dv)+\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv),
\quad \beta(0)=0.
\]

度量连续且 \(W^{1,2}\) 到零，内部真空，\(-C\le b=\phi_r\le-c<0,\ \phi(0)=0\)。记
\[
B=\tfrac12\gamma^{-1}\partial_r\gamma,\ X=\operatorname{tr}B,\ 
\zeta=\tfrac12\gamma(\partial_r\beta,\cdot),\ 
\mu=|B|^2-X^2,\quad n=\partial_v+\beta+\phi\partial_r.
\]
假设 \(X_0=\lim_{r\to0}X\le0\) 几乎处处，且分布
\[
H_0=\lim_{r\to0}\int_{S^1} Q(K(\gamma)-\operatorname{div}_\gamma\zeta)\,dv\le0
\]
（两个极限存在，见下）。则每个内角片的小深度管平坦。特别地，若 \(X_0=0\) 且 \(\zeta\) 有强零迹，或 \(X_0\le0\)、\(\gamma_0\) 角向光滑平坦且 \(\zeta\) 有弱零迹，也有此结论。

此结论与 H1 的假设互不包含。H2 的新内容是正能量及严格有限传播，不用 \(\beta/r\) 逐点有界，不假设任意切向导数上界。

### 3.1 两个几何恒等式

置 \(l=\partial_r,\ B_n=\gamma^{-1}(\partial_v\gamma+\mathcal L_\beta\gamma+\phi\partial_r\gamma)/2,\ Y=\operatorname{tr} B_n\)。用 \(g(l,n)=1,\ [l,n]=b l+2\zeta^\sharp\) 得
\(\nabla_l n=\zeta^\sharp,\ \nabla_A l=B_A{}^C e_C-\zeta_A l,\ \nabla_A n=(B_n)_A{}^C e_C+\zeta_A n\)。分别用 \(R_{ll},R_{lA},\gamma^{AB}R_{AB}\) 给

\[
\partial_r X=-|B|^2,\qquad
\partial_r\zeta+X\zeta=\operatorname{div}B-dX,\qquad
nX+bX+XY=K-|\zeta|^2-\operatorname{div}\zeta. \tag{2}
\]

故 \(X_0\) 存在且局部 \(L^1\)，同 2.2 有 \(r|X|=o(1)\) 一致。二维曲率密度变分和 (2) 给
\[
\partial_r\big[Q(K-\operatorname{div}\zeta)\big]=
2\partial_A(QB^A{}_C\zeta^C). \tag{3}
\]
事实上 \(\partial_r(QK)=\partial_A[Q(\partial_r\zeta+X\zeta)^{\sharp A}]\)，与 \(\partial_r(Q\operatorname{div}\zeta)\) 相减只余升指标变化。此式也见 F 席转述的 E 席计算，符号约定相反。\(B,\zeta\in L^2\) 保证 \(H_0\) 在分布中存在。

注意 \(\partial_r(QX)=-Q\mu\)。(2) 末式即
\[
\partial_v(QX)+\partial_A(Q\beta^A X)+QE=Q(K-\operatorname{div}\zeta),\qquad
E=-\phi\mu+bX+|\zeta|^2. \tag{4}
\]
求 \(r\) 导数并用 (3)，也可写成流守恒
\[
\operatorname{div}_g\big[n\mu-l(|\zeta|^2+bX)+2(B-XI)\zeta^\sharp\big]=0.
\]

H2 第一个特例用 (4) 整周期积分及一列 \(r\|\mu(r)\|_1\to0\)。第二个特例用二维曲率密度在局部正交标架中为联络旋量的外微分。正交余标架取 \(\gamma\) 的光滑代数函数，联络形式为 \(A(\gamma)\partial_x\gamma\)。沿一列 \(r\|\partial_x\gamma(r)\|_2^2\to0\)，因 \(\|\gamma(r)-\gamma_0\|_2=o(\sqrt r)\)，可换 \(A(\gamma)\) 为 \(A(\gamma_0)\) 再分部，故得所称极限。

### 3.2 加权有限传播

取 \(D=-X\)，则 \(D\ge0,\ D'=|B|^2\)。因 \(rD=o(1)\)，缩小管后
\[
E\ge c'(r|B|^2+D+|\zeta|^2).
\]
由 (3)(4)，以分布意义在角片上有
\[
\int Q E\,dv\le\partial_A\int F^A\,dv,\qquad
F=2\int_0^r QB\zeta^\sharp\,ds-QX\beta .
\]
记 \(Z(r)=\int_0^r|\zeta|^2 ds\)，则 \(|F|\le C\sqrt{DZ}\)。这里第一项用 \(\int_0^r|B|^2\le D\)，第二项用 \(|\beta|\le C\sqrt{rZ}\) 及 \(rD\) 一致有界。

取 \(w=e^{-\lambda\sqrt r},\,\lambda\ge1\)，在 \(0<r<r_0\) 分部
\[
\int w\lambda\sqrt r\,D\,dr\le2\int w(D+rD')\,dr,\qquad
\int\frac{w}{\lambda\sqrt r}\,Z\,dr\le\frac2{\lambda^2}\int w Z'\,dr .
\]
故 \(\int w|F|\,dr\le C\lambda^{-1}\int w QE\,dr\)，逐条 \(l\) 线成立。令 \(f(\rho)\) 为 \(wQE\) 在全深度、整周期和角坐标盘 \(|x-x_*|<\rho\) 上的积分。用光滑截断逼近盘及上式，得到几乎处处 \(f(\rho)\le C f'(\rho)/\lambda\)。于是
\[
f(\rho_1)\le e^{-\lambda(\rho_2-\rho_1)/C} f(\rho_2),\qquad \rho_1<\rho_2.
\]
当 \(\sqrt r<(\rho_2-\rho_1)/C\)，令 \(\lambda\to\infty\)，得内盘 \(E=0\)。因此 \(B=\zeta=0,\ \beta=0\)。由 (1) 第二式得 \(\phi=rb_0(v,x)\)，\(R_{vA}=0\) 给 \(b_0=b_0(v)\)，末式给 \(K=0\)，第三式按周期得 \(Y=W=0\)，故度量平坦。证毕。

**未解决。** 两项符号条件相当强。光滑的一般非退化 Killing 视界未必具备。例如 H1 中 \(a\ne0\) 时 \(X_0=2a,\ H_0=-2a\int Q_0\,dv\)，两者不同时非正。不能把这些符号归给真空或弱延拓本身。

## 四、两条相对能量流

**命题 H3。** 仍在 H2 的周期仿射管中，不作 \(X_0,H_0\) 符号假设。另设

1. \(\phi=-\kappa r/(1+ar)\)，常数 \(\kappa>0,\ a\in\mathbb R\)。\(\gamma_0\) 是不随 \(v\) 变的光滑角度量，曲率为 \(-2\kappa a\)。
2. \(|\beta|\le C\sqrt r\)，沿 \(n=\partial_v+\beta+\phi\partial_r\) 向零的每段内管轨道有统一界 \(\int |B_n|\,dv\le C\)，\(v\) 在覆叠上计。后一条件例如由 \(|B_n|\le C r^\delta,\ \delta>0\) 给出。

则每个内片的小深度管必有
\[
\beta=0,\qquad \gamma=(1+ar)^2\gamma_0 .
\]
对 \(a\) 的任一符号均不要求 \(B,\zeta\) 逐点有界，不要求任何高阶导数界。假设 1 限制一个完整度量分量和横截几何，并非选坐标自动实现。

### 4.1 真空式

下用 \(t\) 表示 \(n\) 参数，故 \(dr/dt=\phi,\ dv/dt=1\)。置
\[
P=B_n,\ S=B^{\rm tf},\ W=P^{\rm tf},\quad
u=\frac{a}{1+ar},\ j=\phi u,\ h=(1+ar)^2,\quad
M=B-uI,\ N=P-jI,\quad m=X-2u,\ p=Y-2j .
\]
角向 endomorphism 的 \(D_n\) 是 \(\partial_v+\mathcal L_\beta+\phi\partial_r+[P,\cdot]\)，\(D_l\) 同 2.1。记 \(\mathcal D\zeta\) 为升一指标的无迹对称梯度。除 (2) 外，

\[
\begin{aligned}
nY&=bY-|P|^2,\qquad
\partial_r b=-K+3|\zeta|^2+XY-\operatorname{tr}(BP),\\
nX&=-lb-bX-\operatorname{tr}(BP)+2|\zeta|^2-\operatorname{div}\zeta,\qquad
lY=-lb-\operatorname{tr}(BP)+2|\zeta|^2+\operatorname{div}\zeta,\\
(\partial_v+\mathcal L_\beta+\phi l)\zeta+Y\zeta
&=-\operatorname{div}P+dY,\\
D_n S+(b+\tfrac12Y) S+\tfrac12XW
&=-\mathcal D\zeta-(\zeta\otimes\zeta)^{\rm tf},\\
D_l W+\tfrac12XW+\tfrac12YS
&=\mathcal D\zeta-(\zeta\otimes\zeta)^{\rm tf}.
\end{aligned} \tag{5}
\]

核算方法为 \(\nabla_n n=bn,\ \nabla_n l=-bl-\zeta^\sharp\)，及 3.1 的混合联络。特别
\(R_{ln}=-lb-nX-bX+2|\zeta|^2-\operatorname{div}\zeta-\operatorname{tr}(BP)\)，
\(D_lP-D_nB=b B+2\operatorname{sym}\nabla\zeta\)，
\(D_lP+D_nB+bB+XP+YB=K I-2\zeta\otimes\zeta\)；
结合 (2) 即得相应行。因 \(\phi\) 无角依赖，\(n\) 为非仿射零测地场，第三行也无加速度项。

### 4.2 边界量由低阶方程确定

在任意固定内角片上缩小深度，下列估计都可在稍大角片作。由 (4) 和 (3) 的分布极限，配非负角截断，\(\int|\zeta(r)|^2\,dv\,dx\le C\) 一致。这里
\(E\ge |\zeta|^2-C|X|\)，用 \(r|X|=o(1)\)，而 \(X\) 逐层 \(L^1\) 有界。故 \(\|\beta(r)\|_2\le Cr\)。

因沿 \(n\) 自深度 \(R\) 至零的角漂移 \(\le C\sqrt R\)，可在较大管从固定正深度使用 \(n(Y/(-\phi))=-|P|^2/(-\phi)\)，得 \(Y_+\le Cr\)。又
\[
QY=\partial_v Q+\partial_A(Q\beta^A)+\phi Q X ,
\]
配角截断得 \(\|Y(r)\|_1\le Cr\)。\(Y\) 有一致点态下界，由 (5) 首式 \(nY\le bY-Y^2/2\)，过负则在有限正 \(t\) 爆破。该式在 \(R/2\le r\le R\) 作平滑截断、乘 \(Q\) 并对 \(t,v,x\) 积分，使用 \(\partial_t Q+\partial_v Q+\partial_A(Q\beta^A)=QY\)（这里 \(\partial_t=\phi\partial_r\)），得到
\[
\int_0^R\int |P|^2\,dv\,dx\,dr/r\le CR.
\]
故 \(R^{-1}\int_0^R\int |B||P|=o(1)\)。

角曲率密度 \(QK\) 在 \(dr/R\) 平均的分布极限为 \(Q_0 K_0\)。用 3.1 的角联络形式写法，误差由
\(\|\gamma-\gamma_0\|_{L^2(0,R;L^2)}\le R\|\gamma_r\|_2\)
及 Cauchy–Schwarz 控制。因 \(b'(0)=2\kappa a=-K_0\)，(5) 第一行第二式给
\[
R^{-1}\int_0^R\|\zeta(r)\|_2^2 dr=o(1).
\]
以同样平均过 (4) 得 \(\partial_v(Q_0 X_0)-\kappa Q_0 X_0=Q_0 K_0\)，周期性迫使 \(X_0=2a\)。由 (5) 中 \(lY\) 式积分，得 \(Y/r\to-2\kappa a\) 于分布，即 \(p/r\to0\)。这里 \(Y\to0\) 在 \(L^1\)，配 \(Q\) 后求导多出的 \(QXY\) 已有平均小量，散度项直接分部。严格说先得到 \(QY/r\to-2\kappa a Q_0\)，再用 \(\|Y/r\|_1\le C\) 及 \(Q\) 一致收敛。

### 4.3 两个负迹项

沿 \(l\) 有 \((hm)'=-h|M|^2,\ m_0=0\)。沿 \(n\) 有
\[
q=hp/\phi,\qquad n q=-h|N|^2/\phi\ge0.
\]
后一式要从未来端点倒推。对每个正深度，\(n\) 流将角切向量按度量 \(\gamma\) 的长度变化率控制在 \(|P|\) 内，因为 \((\partial_v+\mathcal L_\beta+\phi\partial_r)\gamma=2\gamma P\)。假设 2 故给出双向统一的局部 Lipschitz 界，且有极限角映射，漂移 \(\le C\sqrt R\)。取深度足够小，内盘的像及反拉都留在较大盘；两点的像用直线段反拉，即得极限映射仍局部双 Lipschitz。流的 \(v\) 分量只是共同平移。

令 \(t\) 沿整数个周期趋无穷。在固定起始层的紧内盘上，角映射关于初始 \(v,x\) 一致趋向极限，因余漂移一致趋零，逆映射亦然。将初始层测试函数用逆映射拉到末层，利用 \(q\) 的弱零迹和每层一致的 \(L^1\) 界，得
\[
\int \psi\, q(t,F_t z)\, J_t(z)\,dz\longrightarrow0 ,
\]
其中 \(F_t\) 是 \(n\) 流从初层到末层的映射，\(J_t\) 为普通坐标 Jacobian。逆像测试函数在像外补零，支集离外边界有统一距离。又 \(J_t\) 一致上下有界，且逐点收敛，因为带 \(Q\) 的 Jacobian 为 \(\exp(\int_0^t Y\,ds)\)，\(\int |Y|dt\le C\)。\(q(t,F_t z)\) 单调不减，有共同下界和一致 \(L^1\) 界，故极限必为零。于是 \(q\le0\)，且
\[
|q(r,v,x)|\le C,\qquad
-q(r,v,x)=\int_0^r \frac{h(s)|N(s,F_{r,s}(v,x))|^2}{\phi(s)^2}\,ds \tag{6}
\]
几乎处处成立，\(F_{r,s}\) 指向零的流。统一界由固定稍大正深度的下界给出。这特别给出 \(|N|^2/r^2\) 局部可积。

### 4.4 配对能量与消失

记 \(\mu_M=|M|^2-m^2,\ \mu_N=|N|^2-p^2,\ L_*=\operatorname{tr}(MN)-mp\)。定义
\[
J_1=n\mu_M-l|\zeta|^2+2(M-mI)\zeta^\sharp,\qquad
J_2=l\mu_N-n|\zeta|^2-2(N-pI)\zeta^\sharp .
\]
则
\[
\operatorname{div}_g J_1=-b\mu_M-2u L_*+4u|\zeta|^2,\qquad
\operatorname{div}_g J_2=-2j L_*+(4j-b)|\zeta|^2 .\tag{7}
\]
核算第一式时用
\(nm=-(b+j)m-up-\operatorname{tr}(MN)+2|\zeta|^2-\operatorname{div}\zeta\)。
将 \(n\mu_M\) 写作 \(2S:D_nS-m\,nm\)，加 \((Y+b)\mu_M\)。交叉项中所有三次剪切积抵消，含角导数部分为
\(-2\operatorname{div}((M-mI)\zeta^\sharp)+2\zeta\cdot(l\zeta+X\zeta)\)。
合并剩下的 \(\zeta^2\) 项即得。第二式用
\(lp=-jm-up-\operatorname{tr}(MN)+2|\zeta|^2+\operatorname{div}\zeta\)
及 (5) 的第三、五行，同法得。利用 \(J_2^r=\mu_N-\phi|\zeta|^2\)，置 \(J=J_1+J_2/\phi\)，则
\[
\begin{aligned}
\operatorname{div}_g J&=-b(\mu_M+\mu_N/\phi^2)-4u L_*+8u|\zeta|^2,\\
J^r&=\phi\mu_M+\mu_N/\phi-2|\zeta|^2,\qquad
J^v=\mu_M-|\zeta|^2/\phi .
\end{aligned}
\]
令 \(A=|M|^2+|N|^2/r^2,\ T=m^2+p^2/r^2\)。由假设 2，\(|J^x|\le C(r A+|\zeta|^2)/\sqrt r\)。

取 \(w=\exp[-\lambda(\sqrt r+\epsilon |x-x_*|)]\)，\(\epsilon>0\) 固定充分小，\(\lambda\ge1\)。缩小 \(r_0\) 后
\[
\operatorname{div}_g(wJ)\ge
w\left[c(1+\lambda\sqrt r)A+c\,\lambda|\zeta|^2/\sqrt r
-C(1+\lambda\sqrt r)T\right].\tag{8}
\]
此处 \(|L_*|\le CrA\)，角梯度项由小 \(\epsilon\) 吸收。用光滑角截断等于一于内盘，支于较大盘。顶端 \(r=r_0\) 及角截断导数项在积分后为 \(O(e^{-c_0\lambda})\)，下端沿一列深度通量趋零，因为 \(r|M|^2+|N|^2/r+|\zeta|^2\) 在 \(dr/R\) 平均趋零。可先从该列积分并取极限，不预设 \(|\zeta|^2/\sqrt r\) 可积。

负项的吸收写清如下。逐条 \(l\) 线，\(|m(r)|\le C\int_0^r|M|^2\)，且 \(\int_0^{r_0}|m|\,dr+\sup_{r<r_0}r|m|=o(1)\) 一致，前者由 \(\log Q\) 连续和 \(m\le0\) 得。故
\[
\int w(1+\lambda\sqrt r)m^2 dr
\le o(1)\int w|M|^2 dr .
\]
无 \(\lambda\) 项换序并用 \(w\) 单调，有 \(\lambda\) 项用 \(\int_s^{r_0}w\lambda/\sqrt r\,dr\le2w(s)\)。逐条 \(n\) 线，由 (6) 有
\[
p(r)^2/r^2\le C\int_0^r |N(s)|^2/s^2\,ds.
\]
沿该线以 \(r\) 为参数，\(d(\sqrt r+\epsilon|x-x_*|)/dr\ge 1/(4\sqrt r)\)。所以换序并用流 Jacobian 界，
\[
\int w(1+\lambda\sqrt r)p^2/r^2\,dr\,dv\,dx
\le C r_0\int w|N|^2/r^2\,dr\,dv\,dx .
\]
右端可取稍大角盘，因角漂移 \(O(\sqrt{r_0})\)；超出截断等于一之处的右端为 \(O(e^{-c_1\lambda})\)。因此负项可吸收。由 (8) 正量积分至多 \(O(e^{-c_2\lambda})\)，故在 \(\sqrt r+\epsilon|x-x_*|<c_2\) 有 \(M=N=\zeta=0\)。积分 \(B=uI\) 和 \(\partial_r\beta=0\) 即得命题。

**主要瓶颈。** (7) 的无损失相消部分依赖参照解两个第二基本形式均为纯迹，以及 \(\phi\) 预先固定。轨道积分条件的用途是排除 \(q\) 在角流中集中，(6) 需要把分布极限转为轨道极限。

## 五、用二维角流排除集中

**命题 H4。** H3 的轨道积分条件可以删去。事实上直至 (6) 连 \(\beta=O(\sqrt r)\) 也不用。该点态界到目前只在 (8) 的横向流量估计用到。

### 5.1 整圈漂移

4.2 的 \(\|\zeta(r)\|_2\le C\) 不用假设 2。先用 \(\beta=o(1)\) 保证每个充分深内片轨道前后各走一圈仍在大管。\(nY=bY-|P|^2\) 给 \(|Y|\le C\)（负大值向前、正大值向后都会在一圈内爆破）。积分得每条一圈内 \(\int |P|^2dt\le C\)，故角流及逆流统一局部 Lipschitz。又任意斜圈 \(r=r(v)\le R\) 上
\[
\iint |\beta(r(v),v,x)|^2\,dv\,dx
\le C R\iiint_{0<r<R}|\zeta|^2\,dr\,dv\,dx\le CR^2.
\]
因此任意固定起始 \(v\) 的一圈内各时刻，角坐标位移的 \(L^2_x\) 范数 \(\le CR\)。二维 Lipschitz 插值给位移一致 \(\le C\sqrt R\)。逐圈求和后，整条未来轨道角漂移仍 \(\le C\sqrt R\)。这就足够在 4.2 中从固定正深度沿 \(n\) 取得 \(Y_+\le Cr\)，其余估计及 \(q\) 的弱零迹全部成立。

### 5.2 角 Jacobian 控制角导数

固定小正深度 \(R\) 作初层，流 \(F_t(v,x)=(v+t,f_{t,v}(x))\)，以初末角度量计的角 Jacobian 记为 \(\mathcal J\)，有 \(\mathcal J'=Y\mathcal J\)。取标量 \(\theta\) 沿流解
\[
\theta'=b\theta-\theta^2/2,\qquad \theta(0)>\sup Y(0)+1,\quad \theta(0)>0 .
\]
则 \(\theta=O_R(r)\)。记 \(D=\theta-Y>0,\ Z=D\mathcal J\exp(-\int_0^t b)\)，\(\lambda\) 为 \(P-\theta I/2\) 最大特征值。两特征值是 \(\lambda,-D-\lambda\)，故
\[
D'=(b-\theta)D+|P-\theta I/2|^2,\qquad
(\log Z)'=2\lambda+2\lambda^2/D.
\]
最大长度增长率至多 \(\lambda+\theta/2\)，又 \(\int_0^\infty\theta\,dt<\infty,\ e^{\int b}=\phi(r)/\phi(R)\)。所以
\[
|D_x f_{t,v}|^2\le C_R\,D(t)\mathcal J(t)/r(t). \tag{9}
\]
换元后以 \(\|Y(r)\|_{L^1_{v,x}}\le Cr\)，得到 \(D_x f_{t,v}\) 在 \(L^2_{v,x}\) 中一致有界。由 \(Y_+\le Cr\)，\(\mathcal J\) 上有界，且沿每条流有极限，允许零。

### 5.3 正 \(q\) 标签会压成点

令 \(t_k\) 是周期整数倍，\(F_k=F_{t_k}\)。5.1 给出 \(F_k\to F_\infty=(v,f_{\infty,v}(x))\) 一致收敛；极限连续，有角弱导数。普通 Jacobian \(J_k\) 有界且收敛至 \(J_\infty\)，因为 \(\mathcal J\) 与它只差初末 \(Q\) 之比。

初标签分成开集 \(U=\{z:\exists t,\ q(t,F_t z)>0\}\) 与补集 \(G\)。由单调性，在 \(U\) 内任一点周围可取小圆柱 \(A=I\times B\)，使闭包上对充分晚 \(k\) 都有 \(q(t_k,F_k z)\ge\delta>0\)。取圆盘半径使 \(f_{\infty,v}\) 在边圆上的限制对几乎每个 \(v\) 属 \(W^{1,2}\)，这是按半径切片和 Fubini。于是 \(F_\infty(\partial A)\) 是紧零测集，因边圆像可求长，另两个端面在固定 \(v\) 上。

每个该零测集的开邻域最终包含 \(F_k(A)\)。否则取聚点在零测集外，邻近一小球沿子列与 \(F_k(A)\) 相交且不碰 \(F_k(\partial A)\)，故整球在 \(F_k(A)\) 内。这与末层 \(q\) 的弱零迹矛盾。\(q\) 在相关紧片上有统一下界 \(-C\)，由 \(Y_+\le Cr\)。测度 \((C+q(t_k,\cdot))\,dv\,dx\) 弱收到 \(C\,dv\,dx\)，故其在 \(F_k(A)\) 上的质量趋零。由 (9) 和 \(D/r\le C_R(1+|q|)\)，
\[
\int_A|D_x f_{t_k,v}|^2\,dv\,dx\longrightarrow0.
\]
于是极限角导数在 \(U\) 上为零。

### 5.4 对数容量排除压盘

在 \(G\) 上初始值 \(\le q\le0\)，所以 \(Y=O_R(r)\)，\(\mathcal J\) 一致下有界，(9) 给 \(D_x f_{t_k,v}\) 一致有界。弱极限保留此界，结合上一节得
\[
|D_x f_{\infty,v}|^2\le C_R J_\infty\quad\text{几乎处处}.
\]
对几乎每个 \(v\) 及非负连续 \(\eta\)，
\(\int \eta(f_{\infty,v})J_\infty dx\le \int \eta(y)dy\)，由有限时单射换元和支配收敛。这里只用极限密度，无需证明极限映射的换元公式。

若 \(U\ne\varnothing\)，对正测度的 \(v\)，连续角映射 \(f_{\infty,v}\) 会把一开盘压成点 \(y_*\)。它在整个初始大盘不恒定，因为 \(R\) 取小且总漂移 \(O(\sqrt R)\)。在目标角面上用光滑对数截断，内半径 \(\delta\) 取一，固定小外半径以外取零，Dirichlet 能量 \(O(1/|\log\delta|)\)。由上两式，其反拉能量亦趋零。然而反拉在两个固定开盘上分别取一和零，违背 Poincaré 不等式。故 \(U=\varnothing\)。

现在 \(q\) 沿全流在两个常数间，\(Y=O_R(r)\)，并且 \(\int_0^\infty h|N|^2/(-\phi)\,dt\le C_R\)。由 Cauchy–Schwarz 得 \(\int |P|\,dt\le C_R\)，恢复 4.3 的流畸变界。按 4.3 将弱迹反拉，得 (6)。同一结论覆盖稍小管内全部末标签，因为初层盘向内缩小固定距离后都被有限时流像覆盖（总漂移界与度数，或逐圈逆流）。证毕。

## 六、一般双零管的无条件弱迹

**命题 H5。** 采用 F 席的双零管 D 的周期积管情形，
\[
g=2a\,dv(dr+\kappa r\,dv)+\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv),\qquad
\kappa>0 .
\]
这里 \(a>0\) 是函数，与 H3 的常数 \(a\) 无关。各系数在内部光滑，连续并 \(W^{1,2}\) 到界面，\(\gamma_0>0,\ a_0>0,\ \beta_0=0\)。仍取真空。记
\[
L=a^{-1}\partial_r,\quad n=\partial_v+\beta-\kappa r\partial_r,\quad
B=\tfrac12\gamma^{-1}L\gamma,\quad
P=\tfrac12\gamma^{-1}(\partial_v+\mathcal L_\beta-\kappa r\partial_r)\gamma,\quad
X=\operatorname{tr} B,\ Y=\operatorname{tr} P .
\]
则在任意内角片上

* \(G_0=\lim_{r\to0}Q\partial_r\beta\) 有分布极限，\(X_0=\lim X\) 有 \(L^1\) 极限，\(\partial_v\gamma_0=0\)。
* \(q=-Y/(ar)\) 逐点有统一下界，且 \(aQq\) 弱收到有限符号测度
\[
\mathcal F=\kappa a_0Q_0 X_0-\partial_v(a_0Q_0 X_0)-\operatorname{div}_x G_0 .
\]
因而 \(\int |Y(r)|\,dv\,dx\le Cr\) 逐层成立，\(\int_0^R\int |P|^2\,dv\,dx\,dr/r\le CR\)。此处不要求角面闭，不对 \(\beta\) 设速率。
* 若 \(\mathcal F\) 在稍大管以有界函数为上界，则 \(q\) 在内管逐点一致有界，\(n\) 轨道有 \(\int_0^R|P|^2\,dr/r^2\le C\) 的一致界，角流双向局部 Lipschitz 一直到末端。

**证明。** 记 \(\sigma=d_x\log a,\ \zeta=(\gamma\partial_r\beta/a+\sigma)/2\)。方程有
\[
LX=-|B|^2,\quad
L\zeta+X\zeta=\operatorname{div}B-dX+B\sigma,\quad
nY=(n\log a-\kappa)Y-|P|^2.
\]
前两式可由 \(\nabla_A L=B_A-\zeta_A L,\ [L,e_A]=\sigma_A L,\ \nabla_L n=(\zeta-\sigma)^\sharp\) 核算。第一式给 \(X_0\)。第二式说明 \(\partial_r(aQ\gamma^{-1}\zeta)\) 为局部到界面的 \(L^1\) 项及 \(L^1\) 项的角散度之和，因为对系数的一阶导数仅与 \(L^2\) 的 \(B,\zeta\) 相乘。同样 \(\partial_r(Q\gamma^{-1}d_x a)\) 也如此，交换偏导并分部即可。两式合用给 \(G_0\)。而 \(\partial_r(Q\beta)-Q\partial_r\beta=(\partial_r Q)\beta\) 在 \(dr/R\) 平均中趋零，由 \(\|\beta\|_{L^2(0,R)}\le R\|\beta_r\|_2\)；因此 \(Q\beta/r\) 分布趋向 \(G_0\)。

由 \(n(Y/a)=-\kappa Y/a-|P|^2/a\)，同 5.1 先得 \(Y\) 有界、单圈角流及逆流一致局部 Lipschitz。此时斜圈上改用
\(\int |\beta(r(v),v,x)|^2\,dv\,dx\le R\int_{0<r<R}|\beta_r|^2=o(R)\)，故单圈内位移一致 \(o(R^{1/4})\)，整条轨道仍可求和。于是 \(nq=|P|^2/(ar)\ge0\) 给 \(q\) 一致下界。

由 \(QY=\partial_v Q+\operatorname{div}_x(Q\beta)-\kappa r Q_r\)，先取 \(r\to0\)，用 \(Y\le Cr,\ \|Q_r\|_1\le C\)，得 \(\partial_v Q_0\le0\)，由周期性为零。故上式除以 \(-r\)，再用 \((Q-Q_0)/r\to a_0 Q_0 X_0\) 于 \(L^1\)，即得所称分布极限。一致下界给出测度收敛和逐层 \(L^1\) 界。最后的 \(P\) 积分界按 4.2 对 \(Y/a\) 作 dyadic 截断即可。由 \(P\) 的定义取 \(dr/r\) 逐圈平均，\(\mathcal L_\beta\gamma\) 对光滑测试函数分部，误差由 \(\beta/r,\partial_x\gamma\) 在 \(dr\) 下的 \(L^2\) 控制而趋零（同 F 席命题 1），得 \(\partial_v\gamma_0=0\)。

若所称上界成立，\(q\) 的极限测度在内片上由某常数 \(C_0\) 控制。照 5.2 取 \(b=n\log a-\kappa\)，此时 \(e^{\int b}\) 是 \(ar\) 的末初比，(9) 不变。将 5.3 的 \(U\) 换成存在时刻 \(q>C_0\) 的标签，\(G\) 上 \(Y=O(r)\)，其余完全相同。因此 \(q\le C_0\)（在稍小管），沿轨道积分 \(nq\) 即得结论。

此命题给出从分布界到逐条轨道界的提升。一般延拓中双零管的取得，以及 \(\mathcal F\) 的上界，均未由此证明。

## 七、类时法向给出的截断

**命题 H6。** H3 无需假设 2。即允许一般混合项、任意高频率，除 \(C^0\cap W^{1,2}\) 基本设定外只要求 H3 的假设 1 和周期仿射管。

**证明。** H4 已给 (6)。所以 \(Y=O(r)\)。又 \(X_0=2a\) 几乎处处，\(X\) 单调，故 \(X\) 在小深度管一致有界，内点用连续性即可。置
\[
T=n+\phi l=\partial_v+\beta+2\phi\partial_r,\qquad Z=Y+\phi X.
\]
这是未归一化的类时法向，\(Z=O(r)\)。由 (5) 和 \(lX=-|B|^2\)，
\[
T Z=bZ-2\phi\,lb+4\phi|\zeta|^2-|P+\phi B|^2.
\]
由 \(\phi<0\) 且 \(lb\) 有界，沿任意长一单位的 \(T\) 段（参数使 \(dv/dt=1\)）有
\[
\int_0^1\left(|\zeta|^2+\frac{|P+\phi B|^2}{r}\right)\,dt\le C.
\]
这些段在小深度时留在稍大管，由 \(\beta=o(1)\) 足够。写流的角分量为 \(f_t(v,r,x)\)。角微分和逆微分的范数因 \(\int |P+\phi B|\,dt\le C\sqrt r\) 一致有界。再微分角流方程到初始 \(r\)，齐次部分正是角微分方程，右端为 \((\partial_r\beta)(r(t),v+t,f_t(x))\,\partial_r r(t)\)。因 \(\partial_r r(t)\) 有界、\(|\partial_r\beta|\le C|\zeta|\)，得
\[
|\partial_r f_t|\le C\quad(0\le t\le1).
\]
\(\beta=o(1)\) 使 \(f_t\to x\)，故实际有 \(|f_t-x|\le Cr\)。

令 \(d_0(x)=|x-x_*|\)，
\(d(v,r,x)=\int_0^1 d_0(f_t(v,r,x))\,dt\)。
则 \(|d-d_0|\le Cr,\ |d_x d|+|l d|\le C\)，且 \(T d=d_0(f_1)-d_0(x)=O(r)\)，所以 \(nd=O(r)\)。可先用一致 Lipschitz 的光滑近似处理 \(d_0\)。

在 (8) 中用 \(w=e^{-\lambda(\sqrt r+\epsilon d)}\)，角截断也改为 \(\chi(d)\)。直接对 (7) 下面的 \(J\) 按 \(n,l\) 和角向三部分计算，
\[
|J(d)|\le C(\sqrt r\,A+|\zeta|^2/\sqrt r).
\]
故 (8) 的主估计依然成立。截断误差可积，因为 4.2 有 \(\int|\zeta(r)|^2\le C\) 逐层。沿 \(l,n\) 的权函数换序所需导数下界也成立。于是 4.4 的吸收及指数权论证不变。证毕。

H6 的精确标量系数限制还可再弱化。

## 八、变系数的相对能量

**命题 H7。** 在 H2 的基本坐标和弱正则设定中，不设两个符号条件。要求 \(\phi=\phi(v,r)\) 无角依赖，
\[
b=\phi_r,\qquad b(0)=-\kappa<0,\qquad |lb|\le C,\qquad
\frac{b(r,\cdot)+\kappa}{r}\ \rightharpoonup\ 2\kappa a
\]
（在 \(v\) 上的分布收敛，\(a\) 常数）。若 \(\gamma_0\) 光滑、不随 \(v\) 变且曲率 \(-2\kappa a\)，则
\[
\phi=-\frac{\kappa r}{1+ar},\quad
\beta=0,\quad \gamma=(1+ar)^2\gamma_0
\]
在每个内片的小深度管上成立。这里不设 \(\partial_v\phi\) 的点态界。

**相对 H3–H6 的改动。**

1. (5) 不变。统一有 \(\phi=-\kappa r+O(r^2),\ b=-\kappa+O(r)\)。5.1 每圈漂移估计仍然成立，因为每个起始 \(v,r\) 给一条与角标号无关的斜圈。取
\[
\rho(v,r)=r\exp\left[-\int_0^\infty(b-\phi/r)(v+t,r(t))\,dt\right],\quad
\dot r(t)=\phi(v+t,r(t)),\ r(0)=r .
\]
则 \(n\rho=b\rho,\ \rho=r(1+O(r)),\ l\rho=1+O(r)\)。求最后一式时用 \(|l(b-\phi/r)|\le C\) 及 \(\partial_r r(t)=\exp(\int_0^t b)\le C e^{-\kappa t}\)。第一式由沿流平移积分得到。特别 \(n(Y/\rho)=-|P|^2/\rho\)，所以 4.2 的 \(Y_+\le Cr\) 及逐层积分控制成立。积分 \(nY\) 用 \(\operatorname{div}_g n=Y+b\)，在倍尺度环带取 \(r\) 截断即可。4.2 对 \(lb\) 的平均极限即本命题的最后一个标量条件。于是仍得 \(\|\zeta(r)\|_2\le C\)、其平方的 \(dr/R\) 平均趋零、\(X_0=2a,\ p/r\rightharpoonup0\)。

2. (6) 改用 \(q=-hp/\rho,\ nq=h|N|^2/\rho\)。因为 \(\rho/r\to1\) 一致，\(q\) 弱迹为零且逐层 \(L^1\) 有界。5.2 的 (9) 直接成立。将初层 \(R\) 的流按终层固定 \(r\) 停止，末相位 \(V_r(v)\) 满足
\[
V'_r(v)=\frac{\phi(v,R)}{\phi(V_r(v),r)}\exp\left(\int_0^{V_r(v)-v}b\,dt\right).
\]
由起始时刻和末时刻变分即得。因此 \(V_r\) 双向 Lipschitz 且常数统一，\(V_r(v)-\kappa^{-1}\log(R/r)\) 随 \(r\to0\) 一致收敛（沿流积 \(1+\phi/(\kappa r)=O(r)\)）。取 \(r_k=R e^{-\kappa kP_{\rm per}}\)，其中 \(P_{\rm per}\) 为周期。5.3 的极限映射首分量变为双 Lipschitz 的 \(V_\infty(v)\)。切片证明侧边界像为零测时用首分量保持零测，终层换元时多出有一致上下界的 \(V_r'\)。5.4 的角 Jacobian 和容量论证不变。由此 \(q\) 统一有界且无正值。在反拉终层弱迹时 \(V'_r\) 亦沿该列收敛，因为指数为 \(\rho(V_r(v),r)/\rho(v,R)\)，故同 4.3 得
\[
-q(r,v,x)=\int_0^r \frac{h(s)|N|^2}{\rho(-\phi)}(F_{r,s}(v,x),s)\,ds .
\]
换序、可积性及 \(Y=O(r)\) 如前。

3. 令 \(f=lb+2u b\)，有界。4.4 的 \(nm,lp\) 两式右端各增 \(-f\)；故 (7) 两式各增 \(mf,\ pf\)。改用 \(J=J_1-J_2/\rho\)，则
\[
\begin{aligned}
\operatorname{div}_g J
&=-b\mu_M+\frac{l\rho}{\rho^2}\mu_N
-2(u-j/\rho)L_*+4(u-j/\rho)|\zeta|^2+f(m-p/\rho),\\
J^r&=\phi\mu_M-\frac{\mu_N}{\rho}-(1-\phi/\rho)|\zeta|^2 .
\end{aligned}
\]
这里用 \(n\rho=b\rho\) 消去表面上奇异的 \(\zeta^2\) 项。无需对 \(\phi\) 求 \(v\) 导数。多出的最后一项在 \(w\) 积分下可按 4.4 沿线换序，用
\[
\iint w\big(|m|+|p|/\rho\big)\le C r_0\iint w A
\]
吸收，右侧可放大角盘，仍只有指数小的余项。

4. §七的类时场改取 \(T=n+\psi l,\ \psi=-\kappa r,\ Z=Y+\psi X\)。这次
\[
TZ=bZ+(n\psi+\psi l\psi-2b\psi)X-2\psi lb+4\psi|\zeta|^2-|P+\psi B|^2 .
\]
额外项 \(O(r)\)，仍给出同一截断和 (8)。于是 \(M=N=\zeta=0\)，且由 \(lp\) 方程知 \(f=0\)，所以 \(b=-\kappa/(1+ar)^2\)。证毕。

**局限。** 无角依赖即 \(n\) 也是测地，且 \(l\) 仍保持仿射。这是双方向中同时固定 lapse 和光学函数的限制，不可在普通双零管中无代价施加。界面曲率及 \(b\) 的首阶相容性也尚不能省去。

## 九、消除挠率平方的边界缺陷

**命题 H8。** 取 H7 的条件，但取消 \(b\) 的首阶相容性与界面常曲率，保留 \(\gamma_0\) 光滑。混合项的一阶量 \(\zeta=\gamma\beta_r/2\) 逐层有弱 \(L^2\) 迹 \(\zeta_0\)。若 \(\operatorname{div}_{\gamma_0}\zeta_0\) 局部有界，则
\[
\lim_{R\downarrow0} R^{-1}\int_0^R\|\zeta(r)-\zeta_0\|_{L^2_{\rm loc}(v,x)}^2\,dr=0,\qquad
\frac{b(r)+\kappa}r\rightharpoonup 3|\zeta_0|^2-K_0.
\tag{10}
\]
特别是 \(\zeta_0=0\) 时，曲率自动为常数，H7 的刚性成立，\(a=-K_0/(2\kappa)\)。此处 \(\zeta_0=0\) 只是分布条件，等价于 \(\beta/r\rightharpoonup0\)。

### 9.1 取得一致径向控制

H7 第一步直至 \(\int_0^R\int |P|^2\,dr/r\le CR,\ \sup_r\|\zeta(r)\|_2\le C\) 都没用那两个条件。由 (2) 第二式，\(\partial_r\zeta\) 是角散度加可积项，给出分布迹。逐层 \(L^2\) 界把它提升为弱 \(L^2\) 迹，也证明与 \(\beta/r\) 的关系。界面度量对 \(v\) 的独立性即使不设也由 \(P\) 积分界推出，见 §六。

任取 \(R\to0\) 的一列，令 \((b(R)+\kappa)/R\) 沿子列弱星收到 \(c(v)\in L^\infty\)。按 4.2 对 (5) 的 \(lb\) 式取 \(dr/R\) 平均，有
\[
R^{-1}\int_0^R Q|\zeta|^2\,dr\rightharpoonup Q_0\Lambda,\qquad
3\Lambda=K_0+c(v).
\]
再平均 (4) 得
\(\partial_v X_0-\kappa X_0=K_0-\Lambda-\operatorname{div}_{\gamma_0}\zeta_0\)。
周期常系数线性方程给 \(X_0\) 局部有界。因此 \(X\) 单调给出逐条 \(l\) 线的统一界
\[
\int_0^{r_0}|B|^2\,dr\le C,\qquad |\gamma-\gamma_0|\le C\sqrt r .
\tag{11}
\]
先得几乎每条，正深度积分的连续性再给全部线。

### 9.2 角标架与旋转项

固定光滑定向 \(\gamma_0\) 正交余标架 \(e_0\)，令 \(e=H e_0\) 为 \(\gamma\) 的正交余标架，其中 \(H\) 对称正定。用 \(J\) 表示标架内逆时针直角旋转，\(*\) 是一形式上同向的 Hodge 星。令
\[
\nabla_A e=\omega_A J e,\qquad
l e=e B+\lambda_r J e .
\]
直接微分第一式，用
\((l\Gamma)^i{}_{AB}=\nabla_A B^i{}_B+\nabla_B B^i{}_A-\nabla^i B_{AB}\)，
得
\[
l\omega-d_x\lambda_r=*(\operatorname{div} B-dX),\qquad
l(\omega-*\zeta)=d_x\lambda_r+2*B\zeta .
\]
第二个等号用 (2) 和 \(l*=*(XI-2B)\)。例如在定向正交正规标架中第一式左边第 \(A\) 分量是 \(\nabla_2 B_{A1}-\nabla_1 B_{A2}\)。

令 \(\mathcal W(H)\dot H\) 是 \(\operatorname{skew}(\dot H H^{-1})\) 的旋转系数。则 \(\lambda_r=\mathcal W(H)\partial_r H\)，对称矩阵空间上 \(\mathcal W(I)=0\)。对原函数的角导数有精确式
\[
d_x\int_0^r\lambda_s ds
=\mathcal W(H)d_xH+\int_0^r (d\mathcal W)_H(d_xH,\partial_sH)\,ds .
\tag{12}
\]
在任意两正深度间由分部得到，底端可沿一列 \(s\|\partial_x H(s)\|_2^2\to0\) 趋零。式 (11) 给 \(|H-I|\le C\sqrt r\)，故首项在 \(0<r<R\) 的 \(L^2\) 范数为 \(o(\sqrt R)\)。积分项也如此，因为逐 \((v,x)\) 用了 \(\int|\partial_r H|^2 dr\le C\) 后，平方范数至多 \(CR\int_{0<r<R}|d_x H|^2\)。同理 \(\|\int_0^r *B\zeta\,ds\|_{L^2(0,R;L^2)}=O(R)\)。沿上述底端列 \(\omega(s)\) 分布趋 \(\omega_0\)，即 \(e_0\) 的角联络，验证同 3.1。遂有
\[
\omega-\omega_0=*\zeta-*_0\zeta_0+o_{L^2(0,R;L^2)}(\sqrt R).
\tag{13}
\]

### 9.3 以对称伴随矩阵测试

令 \(U=e^{-1}e_0,\ Z=U-(\operatorname{tr}U)I+I\)。\(U\) 在 \(e_0\) 中为 \(H^{-1}\)，故相对 \(\gamma\) 自伴。\(Z=O(\sqrt r),\ |D_l Z|\le C|B|,\ \|Z\|_{L^2(0,R;L^2)}=o(R)\)，最后一界由 \(Z(0)=0\) 及径向 Poincaré。由 \(eU=e_0\) 的外微分，
\[
\operatorname{div}Z=U^**(\omega-\omega_0)
=-(\zeta-\zeta_0)+o_{L^2(0,R;L^2)}(\sqrt R).
\tag{14}
\]
这里 \(U^*\) 表示对一形式的拉回，后跟 Hodge 星。第一等号也可将
\(\nabla_A U^B{}_C-\nabla_C U^B{}_A=-(\omega-\omega_0)_A J^B{}_D U^D{}_C+(\omega-\omega_0)_C J^B{}_D U^D{}_A\)
缩并 \(A,B\) 得到，因 \(\operatorname{tr}(JU)=0\)。

以 \(Z\) 测试 (5) 中的完整矩阵式
\[
D_l P+\tfrac12 XP+\tfrac12 YB=\tfrac12K I-\zeta\otimes\zeta+\operatorname{sym}\nabla\zeta.
\]
配 \(Q\)、固定光滑内片测试函数及 \(r/R\) 的固定光滑截断。\(D_l P\) 分部的绝对值由
\[
C\left(\|P\|_2\|B\|_2+R^{-1}\|P\|_2\|Z\|_2\right)=o(R)
\]
控制，这里范数取 \(0<r<2R\)，\(\|P\|_2\le CR\)。可先在底端挖去小层再令其趋零，同样估计。由 \(lb\) 式，\(|K|\) 在上述管的 \(L^1\) 范数为 \(O(R)\)；故含 \(K,|\zeta|^2\) 的项也是 \(o(R)\)。余下对称梯度作角分部并代 (14)，得到 \(\langle\zeta,\zeta-\zeta_0\rangle\) 的相应积分为 \(o(R)\)。弱收敛处理 \(\zeta_0\) 交叉项，用等于一于 \(0<r<R\) 的截断即得 (10) 第一式。于是 \(\Lambda=|\zeta_0|^2\)，所有子列给出相同 \(c\)，第二式也成立。若 \(\zeta_0=0\)，则 \(K_0(x)=-c(v)\)，两者都为常数，故可用 H7。证毕。

## 十、双零管的双向角曲率流

**命题 H9。** 在 §六一般双零管 D 中，若
\[
a_0=1,\quad\gamma_0\text{ 光滑平坦},\quad X_0=0,\quad
\beta/r\rightharpoonup0,\quad |\beta|\le C r^\delta,\quad 0<\delta\le1/2,
\]
则每个内片的小深度管平坦。这里两条迹条件按 \(L^1\) 或分布理解，内部不对 \(a\) 加任何逐点导数上界。此命题与 H2 的区别在于 lapse 完全可变，不假设任何挠率强迹。

### 10.1 相向的两个曲率密度

沿用 §六的记号，置 \(\eta=\zeta-\sigma,\ \sigma=d_x\log a,\ D=-X,\ Z=Y/r,\ U=|\zeta|^2+|\eta|^2\)。由 H5，\(\mathcal F=0\)。反拉其弱迹如 4.3，\(q=-Y/(ar)\) 单调且末值为零，故
\[
0\le D,Z\le C,\qquad
\int_0^r|B|^2 ds\le C D(r),\quad
\int_0^r |P(s,F_{r,s})|^2\,ds/s^2\le C Z(r).
\tag{15}
\]
这里 \(F_{r,s}\) 为 \(n\) 流从 \(r\) 层向 \(s\) 层的映射；它及逆映射的角 Lipschitz 界一致。\(D\) 的界直接由 \(X_0=0,\ LX=-|B|^2\) 和一个正层取得。以下只在略缩内角片计算，所有搬运路径在稍大管内。

考虑角密度
\[
H=Q(K-\operatorname{div}\zeta),\qquad
\bar H=Q(K+\operatorname{div}\eta),\qquad
\mathcal T h=\partial_v h+\partial_A(\beta^A h)-\kappa r\partial_r h.
\]
直接的真空式为
\[
\begin{aligned}
\partial_v(aQ X)+\partial_A(aQ\beta^A X)-\kappa\partial_r(r aQ X)
&=aH-aQ|\zeta|^2,\\
\partial_r(QY)&=a\bar H-aQ|\eta|^2,\\
\partial_r H&=\partial_A[aQ(2B\zeta-X\sigma)^{\sharp A}],\\
\mathcal T\bar H&=-\partial_A[Q(2P\eta+Y\sigma)^{\sharp A}].
\end{aligned}\tag{16}
\]
第一式即交叉聚焦 \(nX+(n\log a-\kappa)X+XY=K-|\zeta|^2-\operatorname{div}\zeta\)，由 \(\gamma^{AB}R_{AB}=0\)。第二式由第一式加 \(\partial_A(Q\partial_r\beta^A)\)，用 \(\gamma\partial_r\beta=a(\zeta+\eta)\)。第三式用 \(\partial_r(QK)=\partial_A[Q(\operatorname{div}(aB)-d(aX))^{\sharp A}]\) 和 §六的 \(L\zeta\) 式。第四式用
\((\partial_v+\mathcal L_\beta-\kappa r\partial_r)\eta+Y\zeta=-\operatorname{div}P+dY\)
（\(R_{nA}=0\)），在 \(n\) 方向作同样的曲率变分。右端 \(B\zeta,P\eta\) 按自伴矩阵作用于一形式理解。

### 10.2 控制深端的分布常数

在平坦角坐标中，两密度在分布中均趋零。事实上 §六径向求导的论证给出 \(\zeta,\eta\) 的分布迹。沿一列 \(r\int|\partial g|^2\,dv\,dx\to0\)，由 \(a,\gamma\) 在每层到极限的 \(L^2\) 距离为 \(o(\sqrt r)\)，可将一阶量前的连续系数换为极限。因 \(a_0=1,\ G_0=0\)，即得挠率迹为零，角联络也同样。第三式、\(\bar H-H=\partial_A[Q\partial_r\beta^A/a]\) 及 §六的径向求导论证保证极限存在。

由 (16) 可写
\[
H=\partial_A G^A,\quad
G=\int_0^r aQ(2B\zeta-X\sigma)^\sharp ds,\qquad
|G|\le C\sqrt{D(r)}\left(\int_0^r U(s)\,ds\right)^{1/2}.\tag{17}
\]
声称同样有
\[
\bar H=\partial_A\bar G^A,\qquad
|\bar G(r,z)|\le C\sqrt{Z(r,z)}
\left(\int_0^r U(s,F_{r,s}z)\,ds\right)^{1/2},\quad z=(v,x).
\tag{18}
\]
只须说明从未来极限反向积分 (16) 末式没有遗漏边界量。注意 \(v+\kappa^{-1}\log r\) 沿 \(n\) 不变，用它作末标签的圆周分量，角分量取流的极限。记从 \(s\) 层到此标签的映射为 \(\Phi_s\)。其角分量 \(f_s\) 有
\[
\|f_s-x\|_2+\|D_x f_s-I\|_2\le C\sqrt s.\tag{19}
\]
第一项由 \(\int_0^s\|\beta(t)\|_2\,dt/t\le C\sqrt s\) 和角流双 Lipschitz。第二项先对有限流计算，角长度畸变至多 \(\exp(C\sqrt s)\)，用 (15) 及 Cauchy–Schwarz。又 \(\gamma-I=O(\sqrt s)\) 逐点，故角微分距 \(SO(2)\) 为 \(O(\sqrt s)\)，从而 \(\bar\partial_x(f_s-x)=O(\sqrt s)\)。乘稍大角盘截断后平面 \(\bar\partial\) 的 \(L^2\) 估计给 (19)，并可过极限。

取上述好列。因 \(\bar H(s)=\partial_A[G^A(s)+Q\partial_r\beta^A(s)/a]\)，方括号的 \(L^2\) 范数是 \(o(1/\sqrt s)\)。对光滑末标签测试，拉回到 \(s\) 层的角梯度由 (19) 可替为只平移 \(v\) 而固定角坐标的测试梯度，误差 \(o(1)\)。纯平移测试的极限为零，因分布收敛对紧的光滑测试族一致。因此 \((\Phi_s)_*\bar H(s)\) 沿该列弱趋零。

另一方面 (16) 末式在末标签中积分，其源是角散度，搬运矩阵有界。由 (15) 按 \(dt=-ds/(\kappa s)\) 沿线作 Cauchy–Schwarz，源在任一尾段的积分是角散度、对应向量场的 \(L^2\) 范数趋零，逐点模由 (18) 右端控制。所以被搬运的密度在 \(L^2_v H^{-1}_x\) 局部强收敛，只能收到零。这里用角双 Lipschitz 复合时，可把标签测试先取 Lipschitz 函数；固定正深度间由普通流变换及 Sobolev 链式法则即可，逼近到 \(L^2_v H^1_x\) 时只有角导数参与。搬回即得 (18)。

### 10.3 两个正号闭合

将 (16) 前两式从零积到 \(r\)，相加得
\[
\begin{aligned}
\kappa r a Q D+QY+\int_0^r aQ U\,ds
&=\partial_v\int_0^r aQ D\,ds\\
&\quad+\operatorname{div}_x\int_0^r(aG+a\bar G+aQ\beta D)\,ds
-\int_0^r a\sigma\cdot(G+\bar G)\,ds .
\end{aligned}
\tag{20}
\]
取 \(w=\exp[-\lambda(r^\delta+\epsilon|x-x_*|)]\)，\(0<\epsilon\ll1\)。沿 \(l\) 线和 \(n\) 线以 \(r\) 为参数，负指数中的括号导数均 \(\ge\delta r^{\delta-1}/2\)，后者用 \(|\beta|\le Cr^\delta\)。用 \(-\partial_r w\) 和固定角截断乘 (20) 并积分，截断在内盘恒为一。上端和角截断导数项为指数小量。正项给
\[
c\int w\big[\lambda r^\delta(D+Z)+U\big].
\]
这里以及下文积分默认 \(dr\,dv\,dx\)，换序后可略放大内盘，新增部分为指数小量。右端 \(\partial_v\) 项消失。写 \(I=\int_0^r U(s)\,ds,\ \bar I=\int_0^r U(s,F_{r,s})\,ds\)，沿相应方向换序得
\[
\int w\lambda r^{-\delta}(I+\bar I)\le C\int w U,\qquad
\int w(I+\bar I)\le C r_0\int w U .
\]
第一式因 \(-\delta\ge\delta-1\)，第二式只用单调性。于是角散度部分配 \(\nabla_x w\) 的贡献由 (17)(18) 和 Cauchy–Schwarz，在正项前只损 \(C\epsilon\)；其中 \(\beta D\) 直接用点态界。最后的 \(\sigma\) 项用 \(|\sigma|\le C\sqrt U\)、(15)、(17)(18) 及第二个换序界，损 \(C\sqrt{r_0}\)。全部吸收即得正项积分指数小，故内管 \(D=Z=U=0\)。由 (15) 得 \(B=P=0\)，并有 \(\beta=0,\ d_x a=0\)。度量分裂为两个二维因子，真空迫使均平坦。证毕。

**局限。** H9 所用的角界面为平坦，且两方向参照第二基本形式都为零。推广到一般曲面需扣去非零参考流产生的一次项。第六节之外，本节不需要假设角流的导数极限。

## 十一、双零管的一般常曲率界面

**命题 H10。** 仍取 §六双零管 D。只在稍大内角片上作以下假设：
\[
a_0=1,\quad K(\gamma_0)=-2\kappa A,\quad X_0=2A,\quad
\beta/r\rightharpoonup0,\quad |\beta|\le C r^\delta,\quad
|Lb|\le C,\qquad b=n\log a-\kappa .
\tag{21}
\]
其中 \(A\) 为任意常数，\(0<\delta\le1/2\)，\(\gamma_0\) 光滑。\(X_0\) 是 H5 的 \(L^1\) 迹，混合项一阶迹是分布条件。则小深度处有局部 Killing 场。事实上可取仿射参数 \(\rho=\int_0^r a\,ds\)，度量为
\[
2\,dv\left(d\rho+\frac{\kappa\rho}{1+A\rho}dv\right)+(1+A\rho)^2\gamma_0.
\]
这次不要求 \(a\) 在内部角向不变；\(|Lb|\) 是附加的标量二阶条件。\(A=0\) 时已有不需该条件的 H9。

### 11.1 同时对两个方向建立参照量

H5 给 \(q=-Y/(ar)\) 弱迹 \(2\kappa A\)，故逐点有界，并有角流双向 Lipschitz 及沿线 \(\int|P|^2 dr/r^2\le C\)。由 \(X_0=2A\) 有 \(X\) 一致有界和 \(\int|B|^2\,dr\le C\)。\(b\) 有连续迹；沿任意趋界的一单位 \(n\) 轨道积分 \(n\log a=b+\kappa\)，用 \(a_0=1\) 及角漂移，对任意短段同样处理，得 \(b_0=-\kappa\)。故 \(b+\kappa=O(r)\)。

先在 (16) 作逐层积分控制。两条曲率密度现在是
\[
H=Q_0 K_0+\operatorname{div}G,\qquad \bar H=Q_0 K_0+\operatorname{div}\bar G.
\]
第一式仍是 (17) 的原函数。第二式从 (18) 的证明得到，因 \(\mathcal T(Q_0K_0)=\operatorname{div}(\beta Q_0K_0)\)，在搬运源中多加 \(\beta Q_0K_0\)。对后者有 \(|\beta(r)|\le C\sqrt{r\int_0^r U}\) 以及 \(\|\beta(r)\|_2\le C\sqrt{r\int_0^r\int U}\)。初层到末标签的估计 (19) 在曲面坐标中仍对，选光滑等温坐标，角微分相对初末光滑度量距等距 \(O(\sqrt r)\)，故反全纯微分 \(O(\sqrt r)\)。可等价地用光滑局部复坐标中 \(Q_0\) 的有界上下界作比较。此处不要求控制 \(\partial_r a\) 的上确界。
由 (17)(18) 及上述附加源的 \(L^2\) 积分，记 \(\mathcal U(R)=\int_{r<R} U\,dr\,dv\,dx\)，得
\[
\|G\|_{L^2(0,R;L^2)}+\|\bar G\|_{L^2(0,R;L^2)}
\le C\sqrt{R\mathcal U(R)}
\]
（右端片稍大）。事实上新增项逐层的 \(L^2\) 范数至多 \(C\int_0^r\|\beta(s)\|_2\,ds/s\le C\sqrt{r\mathcal U(r)}\)。

将 (16) 前两式从零积至 \(R\)，配固定角截断、整周期，左边分别为
\(-\kappa R\int Q_0 X_0+o(R)\)、\(R\int Q_0(-2\kappa A)+o(R)\)，与 \(Q_0 K_0\) 项抵消。第二式用了 \(q\) 的弱迹。角分部打到 \(a\) 的导数用 \(|\sigma|\le C\sqrt U\)。故
\[
\mathcal U_{\rm in}(R)\le o(R)+C\sqrt R\,\mathcal U_{\rm out}(R).
\]
套两次得 \(\mathcal U_{\rm in}(R)=o(R)\)。

定义
\[
I=\int_0^r a(s)\,ds,\quad
\bar I=\int_0^r a(s,F_{r,s}z)\,ds,\quad
u=\frac{A}{1+AI},\quad j=-\frac{\kappa A a r}{1+A\bar I}.
\]
此处与 §十的 \(I,\bar I\) 不同。\(Lu=-u^2,\ nj=bj-j^2\)。用 §四的 \(M=B-uI_{\rm id},\ N=P-jI_{\rm id},\ m=X-2u,\ p=Y-2j\)，则
\[
Lm=-2u m-|M|^2,\quad np=(b-2j)p-|N|^2 .
\]
第二式乘积分因子给 \(n[-(1+A\bar I)^2p/(ar)]=(1+A\bar I)^2|N|^2/(ar)\)。边界弱迹为零，按 4.3 反拉得迹为零几乎处处。因此
\[
|m|\le C\int_0^r|M|^2 ds,\qquad
|p|/r\le C\int_0^r |N(s,F_{r,s}z)|^2\,ds/s^2 .
\tag{22}
\]
右侧均沿线有统一上界。

### 11.2 两个仿射流

令 \(S,W\) 为 \(B,P\) 的无迹部分。使用 (16) 所用的角标架，有
\[
\begin{aligned}
D_n S+(b+Y/2)S+XW/2&=-\mathcal D\zeta-(\zeta\otimes\zeta)^{\rm tf},\\
nX&=-Lb-bX-\operatorname{tr}(BP)+2\zeta\cdot\eta-\operatorname{div}\zeta .
\end{aligned}
\]
这里第一式来自 \(R_{AB}=0\) 和交换式，第二式是 \(R_{Ln}=0\)。例如角交换式的差 \(D_L P-D_n B\) 为 \(bB+\operatorname{sym}\nabla(\zeta+\eta)+\operatorname{sym}(\sigma\otimes(\zeta+\eta))\)，和式为 \(K I-\zeta\otimes\zeta-\eta\otimes\eta-\nabla\sigma-bB-XP-YB\)，相减即得。

用 \(\mu_M=|M|^2-m^2,\ \mu_N=|N|^2-p^2,\ L_*=\operatorname{tr}(MN)-mp\)，记
\[
\begin{aligned}
J_1&=n\mu_M-L|\zeta|^2+2(M-mI_{\rm id})\zeta^\sharp,\\
J_2&=L\mu_N-n|\eta|^2-2(N-pI_{\rm id})\eta^\sharp,\quad
J=J_1-\frac{1}{ar}J_2 .
\end{aligned}
\]
按 4.4 乘算，使用 \(\operatorname{div}_g n=b+Y,\ \operatorname{div}_g L=X\)，纯角向量的时空散度比角散度多 \(\sigma\) 收缩。得到
\[
\operatorname{div}_g J_1=
-b\mu_M-2u L_*+2u\zeta\cdot(\zeta+\eta)+2\zeta\cdot d_xu+m f_1,\qquad
f_1=Lb+2nu+2bu+2uj.
\tag{23}
\]
其中 \(nm=-(b+j)m-up-\operatorname{tr}(MN)+2\zeta\cdot\eta-\operatorname{div}\zeta-f_1\)，
\(\operatorname{div}M-dm=L\zeta+X\zeta-B\sigma+d u\)，解释新增项的符号。

在覆叠上 \(s=e^{\kappa v}/a\)，交换方向为
\[
L'=s n,\quad n'=L/s,\quad b'=e^{-\kappa v}\partial_r\log a,\quad
\zeta'=-\eta,\quad\eta'=-\zeta .
\]
这里 \(L'\) 仿射，\(\nabla_{n'}n'=b'n'\)。换 \(u'=sj,\ j'=u/s\)，则 \(J'_1=sJ_2\)。式 (23) 是截面几何恒等式，局部将角坐标沿 \(L'\) 传输后仍适用。注意
\[
f_2:=f'_1=Lb-(\zeta+\eta)\cdot\sigma+2L j+2u j .
\]
确实 \(L'b'=n(\partial_r\log a)/a-\kappa\partial_r\log a/a\)，用 \(n\partial_r\log a=\partial_r b+\kappa\partial_r\log a-\partial_r\beta\cdot\sigma\) 即得。乘 \(-e^{-\kappa v}/r\) 使 \(J'_1\) 成为 \(-J_2/(ar)\)，因乘子沿 \(n\) 不变，最后公式为
\[
\begin{aligned}
\operatorname{div}_g J
={}&\operatorname{div}_g J_1+
\frac{1+r\partial_r\log a}{a^2r^2}\mu_N\\
&+\frac{1}{ar}
\left[2jL_*-2j\eta\cdot(\zeta+\eta)
2\eta\cdot(d_x j-j\sigma)-p f_2\right],\\
J^r={}&-\kappa r\mu_M-\frac{\mu_N}{a^2 r}-\frac{|\zeta|^2+\kappa|\eta|^2}{a}.
\end{aligned}\tag{24}
\]

### 11.3 控制变 lapse

记 \(V=\int_0^r U(s)\,ds,\ \bar V=\int_0^r U(s,F_{r,s}z)\,ds\)。有
\[
|d_xu|\le C\sqrt{rV},\qquad |nu|\le C(r+rV),\qquad
|d_x j-j\sigma|\le C r\sqrt{r\bar V}.
\]
第二式由
\(nI=\int_0^r [a b+(\beta(r)-\beta(s))\cdot d_xa(s)]ds\)；
第三式用流角导数一致界。
再由
\[
n(r\partial_r\log a)=r(\partial_r b-\partial_r\beta\cdot\sigma)
\]
沿流至零，得
\[
|r\partial_r\log a|\le C(r+\bar V).
\tag{25}
\]
边界项沿一列深度在 \(L^2\) 消失，由 \(W^{1,2}\) 和换元界。为求 \(\partial_r\bar I\)，在定义式取 \(s=r e^{-\kappa t}\)，固定 \(t\) 微分 \(f_t\) 的初始 \(r\)。与 §七同法，
\[
|\partial_r f_t|\le C\int_0^t|\partial_r\beta(s)|e^{-\kappa \tau}d\tau
\le C\sqrt{\bar V/r},\qquad s=r e^{-\kappa\tau}
\]
（积分内都在轨道上取值）。故 (25) 与链式法则给 \(|\partial_r\bar I|\le C(1+\bar V)\)，进而 \(|Lj|\le C(1+\bar V)\)。这些原函数若只具 Sobolev 正则性，先在 \(t\) 截断再取极限；上面的沿线非负积分给局部可积控制。亦可直接用 \(a_r\) 的 \(L^2\) 和有限时流导数界证明原函数的弱导数式。于是
\[
|f_1|\le C(1+rV),\qquad |f_2|\le C(1+\bar V+U).
\]

### 11.4 吸收

照 4.4，取 \(A_*=|M|^2+|N|^2/r^2,\ T_*=m^2+p^2/r^2,\ w=e^{-\lambda(r^\delta+\epsilon|x-x_*|)}\)。由 (24) 及 (21)，
\[
|J^x|\le C\big(r^\delta A_*+r^{\delta-1}U\big).
\]
把 \(\operatorname{div}_g(wJ)\) 乘固定角截断积分，先使 \(\epsilon\) 小。由 \(-b\ge c>0\) 及 \(J^r\)，正项控制
\[
\int w[(1+\lambda r^\delta)A_*+\lambda r^{\delta-1} U].
\]
下端通量沿一列消失，因为 \(\mathcal U(R)=o(R)\) 且 \(A_*\) 可积。上端和角截断导数项为指数小量，后者用 \(\mathcal U(R)=o(R)\) 作二进分层即可。以下所有估计允许与 4.4 相同的角盘放大和指数小误差。

* (22) 给 \(\int w(1+\lambda r^\delta)(T_*+|m|+|p|/r)\le Cr_0\int w A_*\)，由沿线换序、\(|m|+|p|/r\le C\) 及两方向权函数的导数下界。且 \(|L_*|\le Cr A_*\)。
* 11.3 的 \(d_xu,d_xj-j\sigma,\ f_i\) 所余项按 \(C(U+V+\bar V)\) 估计，积分至多 \(C\int w U\)。
* (25) 所增的唯一大项为 \(\bar V|N|^2/r^2\)。沿 \(n\) 换序，由 (15) 的同类统一界
\[
\int w\,\bar V\,|N|^2/r^2\le C\int w U.
\]
确实每个 \(U(s)\) 只与该线上较大深度的 \(|N|^2/r^2\) 配对，而那段的权不超过 \(w(s)\)。

故取 \(r_0\) 小、\(\lambda\) 大以后全部负项可吸收。内管 \(M=N=0,\ U=0\)。于是 \(\beta=0,\ a\) 角向不变。换 \(\rho=I\) 作仿射坐标后度量为 H1 形式，\(b_0=-\kappa\)（换后 \(\phi=-\kappa r a+\partial_v I\)，其 \(\rho\) 导数等于 \(b\)），角度量为 \((1+A\rho)^2\gamma_0\)。由 H1 的最后一步得命题。证毕。

**未解决。** (21) 包含零挠率迹、第一横向膨胀迹和常曲率等限制；(24) 依靠参照二期均为纯迹。一般弱边界能否取得双零管以及这些限制是否能移除，尚未证明。

## 十二、由 lapse 方程恢复膨胀迹

**命题 H11。** H10 可删去 \(X_0=2A\)。更一般地，在 D 中仅设 \(a_0=1,\ \gamma_0\) 光滑、\(\beta/r\rightharpoonup0,\ |Lb|\le C\)，不设 \(\beta\) 的点态速率，也不设 \(\gamma_0\) 常曲率，则
\[
\int_{0<r<R}U=o(R),\qquad X_0=-K_0/\kappa,\qquad
\mathcal F=-Q_0 K_0 .
\tag{26}
\]
所以角流双向 Lipschitz，\(\int|B|^2 dr\) 和 \(\int |P|^2 dr/r^2\) 各沿其相应方向逐线一致有界。

**证明。** 11.1 最初用于 \(b+\kappa=O(r)\) 的论证只需 \(a_0=1,\ |Lb|\le C\)，不依赖 \(X_0\)。H5 已给逐层 \(\|X\|_1\le C,\ \|Y\|_1\le Cr,\ \|Y\|_\infty\le C\)，\(\|P\|_{L^2(0,R;L^2)}=O(R)\)。先不假设 \(X_0\) 有界或轨道畸变有界。

**第一步。** 由 \(R_{Ln}=0\) 和 (16)，
\[
Lb=-K+|\zeta|^2+2\zeta\cdot\eta+XY-\operatorname{tr}(BP).
\tag{27}
\]
取固定光滑紧支角截断 \(\chi\)、径向截断 \(\psi(r/R)\) 等于一于 \(r<R\)、零于 \(r>2R\)。下记 \(U_\chi=\int\chi^2\psi\,U\)，\(S_\chi=\int\chi^2\psi|\sigma|^2\)，用 \(Q\) 或 \(aQ\) 为密度作估计只差固定常数。按 4.2，\(\int\chi^2\psi QK=O(R)\)，这里是有符号量。又 \(\int|B||P|=o(R)\)。故 (27) 和
\[
|\zeta|^2+2\zeta\cdot\eta=3|\zeta|^2-2\zeta\cdot\sigma\ge2|\zeta|^2-|\sigma|^2
\]
给 \(U_\chi\le C(R+S_\chi)\)。同时 (27) 给 \(\int\chi^2\psi |K|\le C(R+U_\chi)\)。

**第二步。** 两个交叉聚焦式相加得
\[
\operatorname{div}\sigma
=2K-U-(nX+bX+XY)-(LY+XY).
\]
乘 \(\log a\cdot\chi^2\psi\) 以 \(aQ\) 积分。左侧角分部得负的 \(\int aQ(1+\log a)\chi^2\psi|\sigma|^2\)，截断误差可用小常数倍 \(S_\chi\) 加 \(o(R)\) 控制。右边 \(K,U\) 项由 \(\log a=o(1)\) 至多为 \(o(1)(R+U_\chi)\)。两括号正是时空散度 \(\operatorname{div}_g(nX)\) 和 \(\operatorname{div}_g(LY)\)。前者分部后用 \(n\log a=O(r)\) 及 \(\int|X|\le CR\)，后者用
\(\int|Y L\log a|\le \|Y\|_2\|L\log a\|_2=o(R)\)。
打到 \(\psi\) 的 \(L\) 导数，用 \(R^{-1}\int|Y|=O(R)\) 再乘 \(\log a=o(1)\)。底端分部无余项，因 \(r\|X\|_1+\|Y\|_1=O(r)\)。故
\(S_\chi\le o(R)+o(1)U_\chi\)，结合第一步得到 \(S_\chi=o(R),\ U_\chi=O(R)\)。

**第三步。** \(\zeta\) 有分布迹，见 §十；由 \(\beta/r\rightharpoonup0,\ a_0=1\) 及逐层到极限的 \(L^2\) 差 \(o(\sqrt r)\)，其迹为零。因 \(Lb\) 有界，(27) 给出 \(dr/R\) 平均的 \(|\zeta|^2\) 任何弱极限 \(\Lambda\) 为局部有界函数，确有
\(3\Lambda=K_0+\operatorname*{w-lim} R^{-1}\int_0^R Lb\,dr\)。
平均 (16) 首式，\(aQ\operatorname{div}\zeta\) 分部的多余项 \(aQ\sigma\cdot\zeta\) 由第二步消失，得
\(\partial_v X_0-\kappa X_0=K_0-\Lambda\)。所以 \(X_0\) 有界，回到 (11) 的逐线界。

**第四步。** 使用 9.2、9.3 的标架，但现在余标架的 \(r\) 方向第二基本形式为 \(aB\)。角自旋联络相消式变为
\[
\partial_r(\omega-*\zeta)=d_x\lambda_r+*a(2B\zeta-X\sigma).
\]
由 (11) 的逐线界、\(U_\chi=O(R)\)，误差仍为 (13) 的阶。现在用完整式
\[
D_L P+\tfrac12XP+\tfrac12YB=\tfrac12K I-\eta\otimes\eta+\operatorname{sym}\nabla\eta .
\]
以 9.3 的 \(Z\) 乘，体积取 \(aQ\)，分部后只多出 \(Z\eta\sigma\) 项。因 \(S_\chi=o(R)\)，(14) 与该式给 \(\int\eta\cdot\zeta=o(R)\)（内片、平滑截断），故 \(\int|\zeta|^2=o(R)\)。这就给出 \(\Lambda=0\)，周期性迫使 \(X_0=-K_0/\kappa\)。由 H5 得余下结论，并可在其他假设成立时应用 H10。证毕。

## 十三、任意光滑参照解的局部弱强唯一性

**命题 H12（研究候选）。** 在 §六双零管 D 中设 \(a_0=1\)，且整个函数 \(a(v,r,x)\) 光滑到零，\(|\beta|\le C r^\delta\)，固定 \(0<\delta\le1/2\)。设有光滑到界面的真空参照解 \(\bar g\)，同属此坐标形式，具有**相同的整个 lapse 函数 \(a\)**、同一 \(\kappa\)、相同的 \(\gamma_0\) 和相同的一阶混合迹 \(\beta/r\rightharpoonup\partial_r\bar\beta(0)\)。则 \(g=\bar g\) 于任意内角片的足够小正深度。这里 \(\gamma_0\) 不必为常曲率，参照挠率也不必为零。并未证明通常弱延拓可如此选规或取得同 lapse 的光滑参照解。

**思路。** 参照剪切非零时，直接用坐标作差会遇到 \(\partial_x(\beta-\bar\beta)\) 和 \(\partial_x(\gamma-\bar\gamma)\)；它们一般不由相对能量直接控制。改为两套角正交标架，在每个需要求导的方向分别作平行传输。两套标架的相对转角由二维几何估计控制。

### 13.1 迹与沿线量

仍用 §十记号。先证
\[
R^{-1}\int_0^R\int|\zeta-\bar\zeta|^2\to0,\quad
X_0=\bar X_0,\qquad -Y/(ar)\rightharpoonup-\lim_{r\to0}\bar Y/(ar).
\tag{28}
\]
因 \(a\) 已固定且光滑，\(\sigma=O(r)\)，\(b=-\kappa+O(r)\)，并且
\[
|Lb-\bar L\bar b|\le C(|\beta-\bar\beta|+r|\partial_r(\beta-\bar\beta)|).
\]
右端在 \(dr/R\) 平均中趋零。由 §十二第一步、(27) 和 §六的 \(\int|B||P|=o(R)\)，对 \(Q|\zeta|^2\) 配角面测试作 \(dr/R\) 平均，得极限 \(Q_0|\bar\zeta_0|^2\)，这里两个解的角曲率密度平均极限及 \(Lb\) 平均极限相同。对混合迹用题设和 \(\|\gamma-\gamma_0\|_{L^2(0,R)}=o(R)\)，可将 \(\gamma\beta_r/a\) 的系数在平均时换到界面；因此弱极限相同，得到强平均。对 (16) 首式作差给 \((\partial_v-\kappa)[Q_0(X_0-\bar X_0)]=0\)，即第二式。第三式由 §六。因而
\[
|X|+|Y|/r\le C,\quad
\int_0^{r_0}|B|^2ds\le C,\quad
\int_0^r |P(s,F_{r,s})|^2ds/s^2\le C,
\tag{29}
\]
角流双向 Lipschitz。参照侧 \(\bar P=O(r)\)。

### 13.2 交叉使用的角标架

固定共同的光滑 \(\gamma_0\) 正交余标架 \(e_0(x)\)。构造正交余标架 \(e,f\)，分别满足
\[
\partial_r e=a e B,\qquad
(\partial_v+\mathcal L_\beta-\kappa r\partial_r)f=f P .
\]
分别从 \(r=0\) 沿 \(L\) 和沿 \(n\) 反向作平行传输。后者的角终点即 10.2 的极限映射，余标架须按角微分拉回。写 \(\omega_e,\omega_f\) 为角自旋联络（9.2 的约定）。则
\[
\begin{aligned}
\partial_r(\omega_e-*\zeta)&=*a(2B\zeta-X\sigma),\\
(\partial_v+\mathcal L_\beta-\kappa r\partial_r)(\omega_f+*\eta)
&=-*(2P\eta+Y\sigma).
\end{aligned}
\tag{30}
\]
与 §九同法，第二式用 \(n\) 方向的角曲率变分及 \(\mathcal L_n\eta+Y\zeta=-\operatorname{div}P+dY\)，此处角 Lie 算子均按第二式左端理解。

为说明低正则性处的定义，对一列末层 \(s_i\downarrow0\) 分别把两个标架都取为 §九的代数标架 \(H e_0\)，之后向正深度输运。可取该列使 \(\zeta(s_i)\) 强 \(L^2\) 收到 \(\bar\zeta_0\) 且 \(s_i\|\partial_x H(s_i)\|_2^2\to0\)。代数标架的自旋联络也沿该列强 \(L^2\) 收到 \(\omega_0\)，由 (12)(13) 的变 lapse 版（§十二第四步），其中底端取 \(*_0\bar\zeta_0\)。有限时流的角微分在 \(L^2\) 中向末端极限收敛，因为从任意 \(s\) 到 \(t<s\) 的尾段都满足 (19)，用链式法则和换元即可作 Cauchy 估计。故角拉回的光滑末数据有强 \(L^2\) 极限。沿流积分 (30)，尾部的 \(L^2\) 范数趋零由 (29) 与 (17)(18) 同样的 Cauchy–Schwarz 给出。两标架本身用相应平行传输方程，余项由 \(\int_0^s |B|\le C\sqrt s,\ \int_0^s|P|dt/t\le C\sqrt s\) 控制。因此 \(e,f,\omega_e,\omega_f\) 在内层有上述定义和传输式；角弱导数由 \(\nabla e=\omega_e J e,\ \nabla f=\omega_f J f\) 确定。后面的乘算仅用这些角导数、\(L e,n f\) 各自的方向导数，可在任意两正深度之间先按弱导数链式法则计算。

相应参照标架为 \(\bar e,\bar f\)。它们光滑到界面。对 \(\bar f\)，把参照 \(\bar\beta,\bar P=O(r)\) 沿 \(s=r e^{-\kappa t}\) 积分，任意角、\(v\) 导数仍有该阶，\(r\) 导数各附 \(e^{-\kappa t}\)，故可逐次微分至界面。

规定参照张量的移植方法：

* 将 \(\bar B,\bar\eta\) 在 \(\bar f\) 中的分量转到 \(f\)，所得 \(B_*,\eta_*\)；
* 将 \(\bar P,\bar\zeta\) 在 \(\bar e\) 中的分量转到 \(e\)，所得 \(P_*,\zeta_*\)。

用
\[
M=B-B_*,\quad N=P-P_*,\quad z=\zeta-\zeta_*,\quad w=\eta-\eta_*,\quad
m=\operatorname{tr}M,\quad p=\operatorname{tr}N ,
\]
\[
E=|e-\bar e|,\quad F=|f-\bar f|,\quad d=\beta-\bar\beta,\quad
\Omega_e=|\omega_e-\omega_{\bar e}|,\quad\Omega_f=|\omega_f-\omega_{\bar f}|.
\]
后两行的 \(z,w\) 表示角一形式，此后流初始标签记为 \(y\)。注意 \(|\gamma-\bar\gamma|\le CE\) 及
\[
|d_r|\le C(|z|+E),\qquad
E^2(r)\le C r\int_0^r (|M|^2+F^2)\,ds.
\tag{31}
\]
第一式直接用已知 \(a,\sigma\)，第二式由 \(e\) 的方程和 Gronwall，系数 \(1+|B|\) 逐线可积。

### 13.3 估计两套转角

令 \(\chi\) 为角盘内截断，\(\mathfrak w=\exp[-\lambda(\sqrt r+\epsilon|x-x_*|)]\) 在 \(\delta=1/2\) 使用；一般 \(0<\delta\le1/2\) 统一改用 \(r^\delta\) 替换 \(\sqrt r\)。\(\epsilon\) 固定小。写
\[
\|u\|_{\mathfrak w}^2=\iiint\chi^2\mathfrak w |u|^2\,dr\,dv\,dx,\quad
\mathcal A=|M|^2+|N|^2/r^2,\qquad \mathcal D=|z|^2+|w|^2 .
\]
下列估计允许 \(O(e^{-c\lambda})\) 误差。具体地，嵌套角盘先在稍大的盘内把截断取一，流只走出 \(O(r_0^\delta)\)；所有落在内盘外的加权积分有指数小因子，所乘的非加权积分均有限。涉及椭圆估计时用 \(\chi\sqrt{\mathfrak w}\) 作截断，其角导数所带的 \(1+\lambda\) 成本下文保留。目标是
\[
\|E,F,\Omega_e,\Omega_f,d/r\|_{\mathfrak w}^2
\le C r_0\iiint\chi^2\mathfrak w\,\mathcal A
+C\iiint\chi^2\mathfrak w\,\mathcal D+O(e^{-c\lambda}).
\tag{32}
\]
逗号表示各项平方范数之和。利用 (31) 和一维 Hardy 直接有
\[
\|E\|_{\mathfrak w}^2\le C r_0^2\|M,F\|_{\mathfrak w}^2,\qquad
\|d/r\|_{\mathfrak w}^2\le C\|z,E\|_{\mathfrak w}^2.
\]
(30) 第一式在坐标中相减并沿 \(L\) 积分，得
\[
\Omega_e\le C(E+|z|)+C\int_0^r
\big[ |M|+F+(1+|B|)(E+|z|)\big]ds .
\tag{33}
\]
其中角星算子的差由 \(E\) 控制，平行传输的初始项正好相同。用 (29) 及换序可得所需估计。

以下记 \(F_{r,s},\bar F_{r,s}\) 为两流，\(V_s=|D_x F_{r,s}-D_x\bar F_{r,s}|\)，
\(\Delta_r=\sup_{0<s\le r}|F_{r,s}-\bar F_{r,s}|\)。它们的 \(v\) 平移相同，只比较角分量。由参照 \(|\partial_x\bar\beta|\le Cr\)，
\[
\Delta_r\le C\int_0^r |d(s,F_{r,s})|\,ds/s,\qquad
\|\lambda\Delta_r\|_{\mathfrak w}^2\le C\|z,E\|_{\mathfrak w}^2.
\tag{34}
\]
为看第二式，将第一式平方估计为 \(C\sqrt r\int_0^r |d(s,F_{r,s})|^2\,ds/s^{3/2}\)。沿流换序后用
\[
\lambda^2\int_s^{r_0}\sqrt r\,e^{-c\lambda(\sqrt r-\sqrt s)}\,dr
\le C(\lambda s+\sqrt s+\lambda^{-1}).
\]
右边含 \(\lambda s\) 的部分需再用一次 (31) 的 \(d\) 估计和权函数单调性，具体为
\[
\int\mathfrak w\,\lambda |d|^2/\sqrt r\le
C r_0\,\|z,E\|_{\mathfrak w}^2+O(e^{-c\lambda}).
\]
其余两项按 \(d/r\) 的 Hardy 估计即可。所有权比均由沿线 \(d(r^\delta+\epsilon|x-x_*|)/dr\ge c/\sqrt r\) 给出。

**角微分的代价。** 令 \(\|\cdot\|_r\) 表示固定初层 \(r\) 的 \(\chi^2\mathfrak w\) 加权 \(L^2_{v,x}\)。有
\[
\|V_s\|_r\le C\left[\|(1+\lambda)\Delta_r\|_r+
\|F_{r,s}^*\gamma(s)-\bar F_{r,s}^*\bar\gamma(s)\|_r
+\|E(s,F_{r,s})\|_r\right]+O(e^{-c\lambda}).
\tag{35}
\]
证明是在每个 \(v\) 使用平面 \(\bar\partial\) 估计。取 \(\gamma_0\) 光滑等温坐标，写 \(A=D F_{r,s},\ B=D\bar F_{r,s}\)。由于两个角微分和逆均一致有界，由 \(A^T G A-B^T G B\) 控制 \(AB^{-1}\) 到 \(G\) 旋转群的距离，这里 \(G=\bar\gamma(s,\bar F_{r,s})\)。把实际两个终点度量换成 \(G\) 的成本由 \(E(s,F_{r,s})+\Delta_r\) 控制。\(G\) 与标量阵相差 \(O(s)\)，故 \(AB^{-1}\) 的反全纯部分还至多多出 \(Cs|AB^{-1}-I|\)，由 \(G^{1/2}\) 共轭到欧氏旋转群即可见。\(B=I+O(r)\)，因而 \(\bar\partial_x(F_{r,s}-\bar F_{r,s})\) 的同类误差至多 \(Cr V_s\)。截断后把此误差吸收，得到 (35)。

沿流积分 \(n\gamma=2\gamma P\)（此处用带 Lie 导数的角张量式），(35) 的中间项受
\[
C\|E(r)\|_r+C\int_s^r\!
\left[\left\||N(t,F_{r,t})|/t+E(t,F_{r,t})\right\|_r+
\|V_t\|_r+\|\Delta_r\|_r\right]dt
\]
控制。因为参照的协变 \(P\) 连同角导数是 \(O(t)\)，角微分差和角位置差不损 \(1/t\)。令
\[
J(r)=\int_0^r\|\sqrt{\mathcal A},E,F,z,w\|_t^2 dt .
\]
按 (31) 及沿流换元，\(\sup_{s\le r}\|E(s,F_{r,s})\|_r\le C\sqrt{r J(r)}\)。故 Gronwall 给
\[
\sup_{s\le r}\|V_s\|_r\le C\|(1+\lambda)\Delta_r\|_r+C\sqrt{r J(r)}+O(e^{-c\lambda}).
\tag{36}
\]
包括末角映射的导数极限。

把 \(f\) 的传输式沿流拉回，从角末端反向积分。末端差由 \(C(V_0+\Delta_r)\) 界定。被积式为拉回的 \(fP\)；与上述度量式同样估计，只多 \(C\int_0^r\|F(t,F_{r,t})\|_r\,dt\)。因此 \(\|F(r)\|_r\) 也满足 (36) 的右侧。最后用 (30) 第二式比较 \(\omega_f\)。末端为同一光滑角一形式，故只损 \(C(V_0+\Delta_r)\)；积分式仅多出
\[
C\left\|\int_0^r |P(t,F_{r,t})|
      (|w|+E+F)(t,F_{r,t})\,dt/t\right\|_r\le C\sqrt{J(r)}
\]
以及代数端项 \(C\|w,E,F\|_r\)。由 (29) 得上式。对 \(r\) 积分，配合 (33)(34)，含 \(J\) 的项至多 \(Cr_0 J(r_0)\)。这就给出 (32)。

### 13.4 相对流的误差表

置 \(\Pi=|z|+|w|+E+F+\Omega_e+\Omega_f+|d|\)，\({}^\circ\) 为无迹部，\(B_1=\Pi+|N|+r|M|\)，\(\mathcal S\) 表示无迹对称角梯度。按 13.2 在相应标架中作差：
\[
\begin{aligned}
D_n M^\circ+(b+Y/2)M^\circ+\tfrac12 mN^\circ
&=-\mathcal S z-(z\otimes z)^\circ+O(B_1),\\
nm&=-bm-\operatorname{tr}(MN)-\operatorname{div} z+O(B_1+\mathcal D),\\
Lz&=\operatorname{div}M-d_xm-Xz+O(|M|+\Pi),\\
D_L N^\circ+\tfrac12 XN^\circ+\tfrac12pM^\circ
&=\mathcal S w-(w\otimes w)^\circ+O(B_1),\\
Lp&=-\operatorname{tr}(MN)+\operatorname{div}w+O(B_1+\mathcal D),\\
(\partial_v+\mathcal L_\beta-\kappa r\partial_r)w
&=-\operatorname{div}N+d_xp-Yz+O(|N|+r\Pi+|d|).
\end{aligned}
\tag{37}
\]
第三行 \(Lz\) 为坐标分量导数。核算如下：

* 任意光滑参照角张量移到 \(e\) 后的角协变导数与原导数相差 \(O(E+\Omega_e)\)，因联络在标架中只含角自旋联络；对 \(f\) 同理。改换移植只在不求导的张量上做，损失 \(O(E+F)\)。若原量连同角导数 \(O(r)\) 则同乘 \(r\)。
* \(M^\circ\) 用 \(f\) 使 \(D_n B_*\) 不含角旋转率，\(N^\circ\) 用 \(e\) 使 \(D_L P_*\) 同样如此。仅因沿流方向不同，对光滑分量多 \(d\cdot\partial_x\)；第三行移植一形式沿 \(L\) 求导多 \(B\) 作用，去掉参照值后为 \(O(|M|+E+F)\)。第六行用 \(f\) 使额外作用为 \(P\)，去参照后为 \(O(|N|+r(E+F))\)。其角散度来自 \(O(r)\) 的 \(P_*\)，所以只损 \(r\Omega_e\)。
* 对两条迹式用 11.2 的 \(nX\) 和 \(LY=-Lb-\operatorname{tr}(BP)+2\zeta\cdot\eta+|\zeta|^2-|\eta|^2+\operatorname{div}\eta\)。由共同光滑 \(a\)，\(\delta(Lb)=O(|d|+r(|z|+E))\)。

构造
\[
J_1=n\mu_M-L|z|^2+2(M-mI)z^\sharp,\quad
J_2=L\mu_N-n|w|^2-2(N-pI)w^\sharp,\quad J=J_1-J_2/(ar).
\]
如 (7) 有
\[
\begin{aligned}
|\operatorname{div}_g J_1+b\mu_M|&\le C[|M|B_1+\Pi^2],\\
|\operatorname{div}_g J_2+b|w|^2|&\le C[|N|B_1+r\Pi^2+|d||w|].
\end{aligned}
\]
即 \(m\operatorname{tr}(MN)\) 的无迹部分与 \(m M^\circ:N^\circ\) 抵消，含 \(p\) 的同样处理。升指标求导产生的 \(B(z,z),P(w,w)\) 分别消去 \(M^\circ:(z\otimes z),N^\circ:(w\otimes w)\)；余下只含有界参照及迹。乘 \(\mathcal D\) 的 \(m,p\) 分别为 \(O(1),O(r)\)。因此
\[
\operatorname{div}_g J\ge
-b\mu_M+\frac{1+r\partial_r\log a}{a^2r^2}\mu_N
-C[\sqrt{\mathcal A}\,\Pi+r\mathcal A+\Pi^2+|d|^2/r^2].
\tag{38}
\]
仍是 \(n\log(ar)=b\) 消去 \(|w|^2/r\) 主项。

### 13.5 负迹吸收与结论

沿 \(L\) 有 \(|m|\le C\int_0^r (|M|+|M|^2)\,ds\)。沿 \(n\) 有
\[
n(p/(ar))=[-2\operatorname{tr}(P_*N)-|N|^2+
(b-\bar b)\bar Y-d\cdot\partial_x\bar Y]/(ar).
\]
与 4.3 同样反拉零弱迹，得
\[
|p|/r\le C\int_0^r (|N|^2/s^2+|N|/s+|d|/s)(s,F_{r,s})\,ds .
\]
由 (29) 两条线上相应平方积分统一有界。故非线性积分项的平方仍可按该积分控制，其余用 Cauchy–Schwarz。由两方向权导数界和换序，
\[
\iiint\chi^2\mathfrak w(1+\lambda r^\delta)(m^2+p^2/r^2)
\le Cr_0\|\sqrt{\mathcal A},d/r\|_{\mathfrak w}^2+O(e^{-c\lambda}).
\]
按 11.4 用 \(\chi^2\mathfrak w\) 对 (38) 分部，下端零通量由 (28)、(29) 和 \(e,f\) 的强末迹给出。这里 \(F\) 的逐层 \(L^2\) 范数趋零，由 (19)、终端平行传输定义和 (29) 即得。正项控制
\[
\iiint\chi^2\mathfrak w\left[(1+\lambda r^\delta)\mathcal A+
\lambda r^{\delta-1}\mathcal D\right].
\]
用 (32) 及上面的负迹界吸收，先把角片固定，再取 \(\epsilon,r_0\) 小，最后令 \(\lambda\to\infty\)。正量积分至多 \(O(e^{-c'\lambda})\)。由 (32) 给 \(E,F,d\) 同样指数小的加权积分，所以稍小内管内 \(\gamma=\bar\gamma,\ \beta=\bar\beta\)。证毕。

**依赖与局限。** H12 只用局部方程及前面的角流、面积和变分计算。光滑参照的存在未在此假设之外推出。可比较 [Rácz 的双支约化数据](https://arxiv.org/abs/1307.1683) 和 [Mars–Sánchez-Pérez 的横向展开](https://arxiv.org/abs/2501.03983)。只给界面数据的光滑解存在，不能代替同一整个 lapse 的条件。交叉标架及误差表为本席推导；在落稿 13.4 时负责人告知也独立得到交叉标架共同 lapse 版，我未比对全文。

## 14　变 lapse 的两个精确相消

**命题 H13（与 L9 相接的候选）。** 本节采用负责人 R1-L §9 的全部符号和 (53)–(60) 的权，公式编号在 §14 内未加前缀者指该稿。L9 的 (52) 可去掉 \(|Lb|\) 部分，进一步将 \(|\partial_r\log a|\le C\) 弱化为对某个 \(\varepsilon>0\)
\[
 \mathop{\rm ess\,sup}_{v,x}\int_0^{r_0}r^{2-\varepsilon}
                 |\partial_r\log a|^2\,dr<\infty .\tag{H39}
\]
只在一个含角权、位移及 \(u\) 的余项中用到 (H39)。无角截断的闭面情形可一起去掉，此情形沿用相同初末角标架，或在小片上用一致的参照联络作比较。局部结论以下面带角权的版本为准。这里的思路是把两条主流的法向项与混合导数合并后，才让下端趋零。不得把未经合并的 \(t|M|^2,u|N|^2/r\) 当作绝对可积。取 \(0<\alpha<\min(\varepsilon/2,\delta,1/4)\)，并用光滑平方距离作角权。写
\[
 \mathscr T=\partial_v+\operatorname{div}_x(\beta\,\cdot)-\kappa r\partial_r,\quad
 \mathscr H=Q(K-\operatorname{div}_\gamma\zeta),\quad D_r^Q=\partial_rQ=aQX .
\]
角度量密度与参照密度之差由径向标架差控制。除特别注明外，原有误差界均保留。

### 14.1 预备估计及 (56) 的替代证明

(45)(46) 处用到的 \(\int (\partial_r\log a)QY\) 除深度 \(R\) 后为 \(o(1)\)，因 \(Y=O(r)\) 且 \(\partial_r\log a\in L^2\)。故 (53)–(55) 及 (60) 都保留，但 (54) **不**改写为带光滑积分因子的版本，(60) 右边暂用 \(O_*(\mathcal I+\mathcal C)\)。\(\mathcal C\) 有限，因 \(\chi(0)=0,\ \chi_r\in L^2\)。令 \(S=Q\partial_r t\) 为 (54) 的右边。有
\[
 (\mathscr T-\kappa)D_r^Q=a(\mathscr H-Q|\zeta|^2),\qquad
 \partial_r(Qt)= S+(\mathscr T-\kappa)(D_r^Q\chi)
                       -a\chi(\mathscr H-Q|\zeta|^2).
\]
第一式正是交叉聚焦。第二式允许从 \(r=0\) 积分，无额外边值。确实 \(\partial_r(Qt)=S+D_r^Q t\) 在径向可积取值于角及周期变量上的分布，因 \(D_r^Q\) 有界。其原函数 \(Qt\) 的零端分布迹由
\(Qt=\mathscr T(Q\chi)-QY\chi\)
给出零，取 \(s\|\partial_r(Q\chi)(s)\|_2^2\to0\) 的列即可。于是
\[
 \mathscr T\left(Q\chi-\int_0^r D_y^Q\chi\,dy\right)
 =QY\chi+\int_0^r[S-a\chi(\mathscr H-Q|\zeta|^2)]\,dy
 +\operatorname{div}_x\int_0^r
           (\beta(y)-\beta(r))D_y^Q\chi(y)\,dy. \tag{H40}
\]
这里 \(-\kappa\) 正好抵消积分下换深度变量产生的项。左边括号的第二项在 \(\mathcal C\) 范数至多损 \(Cr_0\) 倍，沿径向 Hardy 即得。右边新增角散度的向量密度受 \(C\int_0^r|\chi|\,dy\) 控制。把 \(\mathscr H\) 写为光滑参照加 \(\operatorname{div}_xG_1\)，则角分部后新增散度内由 \(C|G_1|\) 控制，新增标量余项由
\[
 C\{|\chi|+U+(\mathcal D+|\chi|)|G_1|\}
\]
控制。因 (55) 给 \(\int wW |G_1|^2=o_*(\mathcal I+\mathcal C)\)，新增线性项均按 (57)。对 (54) 与上述二次项，改用 \(\|\chi\|_\infty=o(1)\) 及
\[
 \int_y^{r_0}e^{-c\lambda(r^\alpha-y^\alpha)}
 W(r)^3\log(r/y)\frac{dr}{r}
 \le C\{W(y)+\log^2(r_0/y)\}.
\]
在 \(r\le 2y\) 用 \(\log(r/y)\le(r-y)/y\)，其余区间由指数吸收 \(W^3\)。乘 \(yA,U,\sqrt U\,(\mathcal R+|G_1|)\) 时对数平方分别用 \(y\) 或 \(K_\lambda^{1/2}\) 支付，乘 \((D+|\chi|)|G_1|\) 时由 (55) 支付。因而 (56) 成立。输运 (H40) 只作用于密度，角分部在反流拉回测试函数上，无须对 \(Q\) 或流的雅可比作角微分。下端括号连续趋零，先从正深度反拉再取极限即可。

**(46) 中 \(b\) 的修正。** 这里不能再用 L8 所写 \(b\to-\kappa\)。先证 \(\eta\) 强平均迹，如上所述。对 \(\zeta\) 用径向 (47) 第一式，只需 \(\omega_l-*\zeta\) 的分布平均迹，对称平方根标架与 \(e_l\) 的旋角是 \(O(r)\)，挠率平均分布迹由 \(\beta(R)/R\) 得到。因为右侧径向可积至端，该迹就是分布迹。于是
\[
 \mathscr H=\mathscr H_0+\operatorname{div}G,\qquad
 \int_{r<R}|G|^2\le C R\int_{r<R}(|\zeta|^2+|\eta|^2)=o(R)
\]
由 (45)。以 \((\mathscr T-\kappa)D_r^Q=a(\mathscr H-Q|\zeta|^2)\) 测非负角截断 \(\psi^2\) 并取周期与径向平均。左端只给角截断位移余项和 \(-\kappa D_R^Q\) 的层积分。右端分部的 \(d_x a=a(\zeta-\eta)\) 与 \(G\) 相乘贡献至多
\(o(1)[1+(R^{-1}\int_{r<R}\psi^2|\zeta|^2)^{1/2}]\)。
故先有界再收敛，极化得 \(\zeta\) 强平均迹。

### 14.2 主流中不可拆开的项

以下是对 L9 §9.4 的替换，暂取下端正深度并乘径向平滑截断。令 \(\mu_M=|M|^2-m^2,\ \mu_N=|N|^2-p^2\)，\(B_*=[\bar B]_n,\ P_*=[\bar P]_l\)。在 \(wQ\,dr\,dv\,dx\) 密度下，第一流含 \(t,\partial_rt\) 的全部项是
\[
 m\partial_rt-at\mu_M-2at B_*:M+2at\bar X m
 =Q^{-1}\partial_r(Qmt)+at\bar X m+(a-\bar a)t|\bar B|^2 . \tag{H41}
\]
直接用 \(\partial_r m=-a|M|^2-2aB_*:M-(a-\bar a)|\bar B|^2\)。末项取关于 \(\chi\) 二阶消失的原函数沿 \(n\) 分部。其余只剩 \(\int wQ c mt\)，其中 \(c\) 为常数倍 \(K_\lambda\) 或 \(a\bar X\)。写
\[
 t=e^\chi n(1-e^{-\chi}),\quad
 Qn(e^\chi m)=e^\chi\{\operatorname{div}G_1-Q\bar X t+
 O(|m|+r\sqrt A+\mathcal D+U)\}.
\]
若 \(c=a\bar X\) 改用 \(e^\chi t=e^\chi n\chi\)。故 \(tm\) 不再出现，\((e^\chi-1)t\) 又取二阶原函数。其余均按 (53)(55)(56)(60)，特别 \(K_\lambda|\chi|U\) 用 \(\chi=o(1)\) 吸收。角分部必须用 (60)。

第二流乘上 \(\kappa\) 后的对应项是
\[
 u\mu_N/(ar)-p\partial_rt/(ar).
\]
置 \(q_*=\bar Y/(\bar a r),\ h=(e^{-\chi}-1)q_*\)，则 \(p/(ar)=\pi-h\)。\(h\partial_rt\) 用 (54) 角分部。以 \(\partial_rt=(n-\kappa)u+\beta_r\cdot d_x\chi\) 分部，\(\operatorname{div}_Q n=Y-\kappa\) 后剩
\[
 u\{\mu_N/(ar)+n\pi+Y\pi\}+u\pi\, n\log w-\pi\,\beta_r\cdot d_x\chi .
\]
大括号精确为
\[
 -2 P_*:N/(ar)+|\bar P|^2(1-e^{-\chi})/(\bar a r)
 +\bar Y p/(ar)+Yh-\Delta\beta\cdot d_x q_* . \tag{H42}
\]
这消去了全部 \(u|N|^2/r\) 及 \(up^2/r\)。分解 \(Y=\bar Y+p\)，凡光滑系数依赖 \(\chi\) 的乘 \(u\) 项均取关于 \(\chi\) 的原函数再沿 \(r\) 分部，故按 (59) 及其后 \(\Delta\beta\) 项同法，完全不需微分 \(a\) 的界。

写 \(n\log w=A_1-\lambda\Delta\beta\cdot d_x(c_0|x-x_*|^2)\)，\(A_1\) 如 L9。对 \(A_1u\pi\) 先用
\[
 u\pi=\partial_r(1-e^{-\chi})\,p/(\bar a r)
       +\partial_r(1-e^{-\chi}-\chi)\,q_* .
\]
这样沿 \(r\) 分部只需 \(\partial_r(Qp)\) 而无 \(u\pi\) 余项。前者由两条交叉聚焦式给 \(a\operatorname{div}G_2+O(\mathcal D+U+r\sqrt A)\)，按 (55)(60) 处理。余项 \(\lambda\Delta\beta\,u\pi\) 用 (H39) 一次。确实
\[
 \int w\,\lambda^2 K_\lambda^{-1}|\Delta\beta|^2u^2
 \le C \int wW\mathcal D^2=o_*(\mathcal I),
\]
因 \(|\Delta\beta|^2\le Cr\int_0^r\mathcal D^2 ds\)，换序后 \(\Lambda(r)e^{-c(\Lambda(r)-\Lambda(s))}\le CW(s)\)，再用 \(r^{2-2\alpha}u^2\) 的沿线积分。配 (53) 即得。

下端取在 \([R,2R]\) 过渡的截断，\(j\) 阶导数 \(O(R^{-j})\)。最危险的 (H41) 通量是 \(R^{-1}\int_{R<r<2R}Qmt\) 带截断系数。仍按 (H41) 后的 \(n\) 分部，\(n\) 打在截断系数不损额外幂。用 \(\int_{r<2R}\chi^2=o(R^2)\)、\(\int_{r<2R}U=o(R)\)、\(\int_{r<2R}|G_1|^2=o(R)\) 及 \(m,\pi\) 有界，全部趋零。第二流沿 \(n\) 分部的截断导数为 \(O(1)\)，与 \(u\pi\) 可直接用 \(L^2\)。原流通量沿 (46) 及 \(A\) 可积取极限。其余按 L9 原稿。此为接续候选，尚待对表复核。

**R1 停点。** 00:34:32 UTC 起，02:09:46 UTC 收到负责人按 S 新调度取消读数间隔补时的通知，完成已在写的相消式后收卷。已知额外长读数间隔还包括 01:50:39–01:56:06、01:56:06–02:01:20。以上只达特定双零管的条件结果，未推出一般初值的几何归约或原题泛型结论。
