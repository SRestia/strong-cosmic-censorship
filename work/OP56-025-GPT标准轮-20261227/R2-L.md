# 第二轮 L　无界时距、光锥与真空未来几何

第二轮审视见 [全局审视](R2-全局审视.md)。本文取 $K(X,Y)=g(\nabla_X n,Y)$，$n$ 未来单位法向，号差 $-+++$。$\Sigma$ 光滑完整 AF 真空初值面，$\rho=d(\Sigma,\cdot)$，仅在它的未来研究。优先处理不依赖黑洞末态的结论。

主攻起点 02:19:11 UTC。结合 R1-L §2、R1-G §4–5、§8–13、R1-J §11。对光滑初值，可见点必 $\rho\to\infty$。紧过去的无界 $\rho$ 按 G10 给完整类时射线，可用的 $\rho$ 截面体积为 $O(\rho^3)$，更有视界面积 $\int A(\rho)\,d\rho/\rho^3<\infty$。实际困难在于如何用真空方程同时约束一个长时间方向和横向视界。背景问题与 [Burnett 的黑洞寿命问题](https://arxiv.org/abs/gr-qc/9504031) 有关。先处理一个能对已知 R1-G §13 的真空条带估计带来变化的想法。

## 1. 真空的正定辅助度量与稳定超曲面

设无焦坐标条带中 $g=-dt^2+h_t$，$n=\partial_t$，$K=\dot h/2,\Theta=\operatorname{tr}K$。令
\[
 G=dt^2+h_t.
\]
$\operatorname{Ric}_g=0$ 给出
\[
 \partial_t\Theta=-|K|^2,\quad R_h=|K|^2-\Theta^2,\quad
 \operatorname{Ric}_G(n,\cdot)=0,\quad\operatorname{Ric}_G|_{n^\perp}=2\operatorname{Ric}_h .
\tag{1}
\]
最后两式用混合的 Codazzi，空间 Ricci 中的全部涉及 $K$ 和时间导数的项在换号后变号。若 $|t|\le T$ 光滑正定，则 $|t|\le 3T/4$ 内 $|\Theta|\le 12/T$ 由第一式。

先观察在一个固定 $t$ 的紧极小二球，沿空间的常数法变分和沿 $n$ 测地的时间变分，两面积二阶导之和含 $\beta=K(\nu,\cdot)|_{TS}$ 的项抵消。取 $k=K|_{TS}$，$z=K(\nu,\nu)$，$\tau=\operatorname{tr}k$，$\ell$ 空间二基形，$\mathcal K$ 内蕴高斯曲率。两式分别为
\[
 \int(\mathcal K+\det\ell-R_h/2),\quad
 \int(-\mathcal K+\det\ell+\det k+|\beta|^2).
\]
第一式由空间二阶变分和 Gauss，第二式见 R1-G (31) 及下文。因 $R_h=|k|^2+\tau^2-2\Theta\tau+2|\beta|^2$，和为 $\int(-|\ell|^2-|k|^2+\Theta\tau)$。故在稳定极小球上时间二阶导至多 $C\int\Theta^2$。这里稳定性尚容许 $\int|\beta|^2\simeq 4\pi$，所以下面把整个时间段一起变分。

**定理 L2.1。** 在上述真空区中，$W$ 为 $G$ 内双侧光滑稳定极小超曲面。令 $D$ 为其二基形。对 $W$ 内任意紧支光滑 $f$，有绝对常数 $C$ 使
\[
 \int_W f^2(|D|^2+|K|^2)\,dV_W
 \le C\int_W (|\nabla_W f|^2+f^2\Theta^2)\,dV_W .                 \tag{2}
\]
进而对每个 $B\subset W$ 紧且有余量，$D,K$ 在 $B$ 上的平方积分受同一邻域的体积除以余量平方加 $\Theta$ 的平方积分控制。特别 $K$ 在此是三维全张量。未设时空曲率界，也不要求 $W$ 是竖直图。


**证明。** $\xi=a n+c\nu$ 取单位法向，$c=\sqrt{1-a^2}$，$E=c n-a\nu$。取 $e_1,e_2$ 为垂直 $\nu$ 的空间二标架，$E,e_1,e_2$ 在 $W$ 上正交。$c=0$ 处可任取 $\nu$。用 $e_A$ 定义刚才的 $k,\tau,\beta,z$；本证明不对二分布求导，写 $s_h=\sec_h(e_1,e_2)$。

写 $Q(f)=\int(|\nabla f|^2-(|D|^2+\operatorname{Ric}_G(\xi,\xi))f^2)$ 为稳定型。则
\[
 Q(f)=\int\{|\nabla f|^2+[c^2(2s_h-R_h)-|D|^2]f^2\}.
\tag{3}
\]
另一方面 $Q(af)$ 可用实际坐标变分 $(t,x)\mapsto(t+\epsilon f,x)$ 求。极小性使二阶变分只取决于初始法向分量。对单点先置 $df=0$，记 $j_2,j_3$ 为保持空间标签的 $e_A$ 平面与整个空间的体积倍率。变分的体积比为
$\sqrt{c^2 j_2^2+a^2 j_3^2}$。有 $j_2'=\tau,j_3'=\Theta,j_3''=-R_h$（撇指标称时间）。为算 $j_2''$，令 $B=h^{-1}K$。由真空演化 $\partial_t B=-\operatorname{Ric}_h^\sharp-\Theta B$，故
\[
 (\log j_2)''=-s_h-R_h/2-\Theta\tau+2|\beta|^2,\qquad
 j_2''=-s_h+\det k+|\beta|^2.
\]
由此，记 $p=\nabla_W f$，则
\[
 Q(af)=\int\{a^2|p|^2+2fc[(\tau-a^2 z)p_E+2a\langle\beta,p_\perp\rangle]
 +f^2[c^2(-s_h+\det k+|\beta|^2)-a^2R_h+a^2c^2 z^2]\}.            \tag{4}
\]
可直接核对梯度系数，诱导矩阵的一阶项为 $2fK|_{TW}+v\otimes p+p\otimes v$，$v=cE$，二次系数另加 $p\otimes p$，用 $\sqrt{\det}$ 二次式即可。

这里有第二个严格增益。用 $F=\sqrt{1+2a^2}$，按 (3) 和极小稳定性
\[
 Q(f)+2Q(af)=Q(Ff)+\int\frac{2}{1+2a^2}f^2|\nabla a|^2
 \ge \frac23\int f^2|\nabla a|^2.                                  \tag{5}
\]
而按 (3)(4)，左侧的零阶系数为
\[
 -|D|^2-2|k|^2-4a^2|\beta|^2-2a^4z^2
       +2c^2\Theta\tau+2a^2\Theta^2 .
\]
吸收混合一阶项及 $\Theta\tau$，并用 $z=\Theta-\tau$，已控 $|D|^2,|k|^2,z^2,a^2|\beta|^2,|\nabla a|^2$。最后
$e_A a=cD(e_A,E)+c\beta_A$，其中 $D(X,Y)=\langle\nabla^G_X\xi,Y\rangle$。这正好补齐 $c^2|\beta|^2$。证毕。


(2) 本身不保证 $W\cap\{t=\mathrm{const}\}$ 是球。下面改用每个时刻的调和函数，直接处理三维几何。

## 2. 真空高斯时间给出的空间调和半径

**定理 L2.2（主结果候选）。** 给定光滑真空度量 $g=-dt^2+h_t$ 于 $(-T,T)\times B$。$B$ 可有边界，不要求基本群条件。设 $\overline B_{h_0}(p,R)\Subset B^\circ$，$R\le T$。存在普适 $c>0,\,\alpha>0$，使在 $p$ 有以 $p$ 为中心的局部微分同胚
\[
 \Phi:B^{\rm eucl}_{cR}\longrightarrow B,\qquad
 (1-\epsilon)I\le\Phi^*h_0\le (1+\epsilon)I,\qquad
 (cR)^\alpha[\Phi^*h_0]_{C^\alpha}\le C_\epsilon .                \tag{6}
\]
参数坐标对 $\Phi^*h_0$ 调和。给定充分小 $\epsilon>0$，$c$ 可以依赖 $\epsilon$。**不要求映射全局单射**。可以把 $\alpha$ 取为某个小于 $1/2$ 的绝对数。没有给时空点态曲率上界。

**推论 L2.3。** 在半径 $R/2$ 内，或在具有一致 $R$ 余量的一片区域，$h_0$ 有双 Lipschitz 可比的光滑黎曼度量，曲率绝对值至多 $C/R^2$。此外若 $B\simeq S^2\times[0,1]$ 有光滑球面叶参数 $r\in [0,1]$ 满足 $|dr|_{h_0}\le1/W$，则
\[
 \operatorname{Vol}_{h_0}(B)\ \ge\ c W\min(T,W)^2.                 \tag{7}
\]
这将 R1-G 定理 15 的球形高斯条带障碍从大曲率二择提升为无条件估计。没有从任意无界时距过去集构造出这样的条带。

### 2.1 选择尺度与时间方向的界

记 $r_{\rm w}(q,h)$ 为满足 (6) 的头两项（局部微分同胚，调和坐标，椭圆常数 $1\pm\epsilon$，**不规定 Hölder 界**）的半径上确界。所有讨论可将其截至一个较大的固定尺度。这是弱调和半径，允许局部覆盖。光滑紧块上一致为正，可直接在小正规坐标球解调和 Dirichlet 问题。若无 $r_{\rm w}\ge cR$，取使比值趋零的序列。先把 $R$ 化为 1。由 $\dot\Theta=-|K|^2$，
\[
 \sup_{|t|\le1/2}|\Theta|\le6,\qquad
 \int_{-1/2}^{1/2}|K(t,x)|^2dt\le12\quad(\text{每一 }x).
\tag{8}
\]
故在此时间带 $h_t$ 一致双 Lipschitz 可比。用
$m(t,x)=\min(1/2-|t|,\,1/2-d_{h_0}(p,x))$
作余量，选 $r_{\rm w}/m$ 不超过其下确界两倍的点。把其 $r_{\rm w}$ 变成 1，同时缩放时间和长度，并将所选时间移至 0。于是任意固定空间半径、固定时间的邻域内
\[
 r_{\rm w}\ge1/4,\quad r_{\rm w}(p_i,h_0)=1,\qquad
 \sup|\Theta|\to0,\qquad
 \kappa_i^2:=\sup_x\int_{-2}^2 |K(t,x)|^2dt\longrightarrow0 .       \tag{9}
\]
这里 $p_i$ 为重选的中心，所有空间球均有充分余量。最后一式由 (8) 的尺度变换，沿标签是逐点界。特别地，固定时间窗内 $h_t$ 对 $h_0$ 的相对变化一致趋零。下文为行文清楚，省去指标 $i$。

### 2.2 同一空间域上的时间依赖调和函数

在任一时刻 0 的 (9) 小调和浸入球上工作。再作一次固定尺度归一化，取参数域 $B_1\subset\mathbb R^3$，且 $h_0$ 为 $1\pm\epsilon$ 近欧，坐标 $x$ 调和；同一空间映射拉回所有 $h_t$，$|t|\le2$（固定缩放只改变 (9) 的常数）。写
\[
 A_t=\sqrt{\det h_t}\,h_t^{-1},\qquad
 \partial_i(A_t^{ij}\partial_j u^a)=0,\qquad u^a(t,x)=x^a\quad (x\in\partial B_1).
\tag{10}
\]
下述估计只用内球。$u(0,x)=x$，Dirichlet 能量比较给
$\sup_t\|\partial_x (u-x)\|_2=o(1)$。还需要
\[
 M^{ab}=\langle du^a,du^b\rangle_{h_t},\qquad |M-I|\le C\epsilon+o(1)
\tag{11}
\]
在缩球成立，常数与 $\epsilon$ 无关。

给出细节，以免把异时刻的坐标当成一致正则。任取缩球中点，取时刻 $t$ 的固定小调和浸入球 $B_b$，将其坐标图局部提升到原空间球，得到 $x=X(y)$。提升可以在半径足够小的整球作出，因为从中心起短径向线的提升有码长余量，提升随参数光滑，故为局部微分同胚。$\partial X$ 的奇异值均在 $1\pm C\epsilon+o(1)$，由两套椭圆界和时间可比性。这在固定小缩球还给出单射和同样常数的双向距离界。确实，先把像内的小球用中心的径向线提升，得到真逆分支；原域的更小球内每条径向线的像都留在该逆分支的定义域内，由提升唯一性得单射。在此 $u\circ X$ 一致有界，且满足近欧的非散度型方程 $h^{ij}(y)\partial_i\partial_j(u\circ X)=0$。用普通内区 $W^{2,6}$ 估计（将小系数误差吸收到常系数 Calderón–Zygmund 估计，截断后一阶项用插值），得一致 $C^{1,1/2}$。又 $u\circ X-X\to0$ 于 $L^2$，由紧性，其极限的距离畸变在 $1\pm C\epsilon$ 内，故导数也如此。与 $y$ 图卡内的度量比较即得 (11)，且缩球中 $|\partial_x u|$ 一致有界。


### 2.3 时间导数的局部估计

时间微分 (10)，有
\[
 \partial_i(A_t^{ij}\partial_j\dot u)=-\partial_i(\dot A_t^{ij}\partial_j u),
 \qquad \dot u|_{\partial B_1}=0,\qquad |\dot A_t|\le C|K|.
\]
在全球作能量估计，先不使用边界附近的点态梯度界。由 $du(0)=I$ 与时间一维基本定理，
\[
 \iint |\partial_x\dot u|^2
 \le C\iint |K|^2 |du|^2
 \le C\kappa_i^2\left(1+\iint|\partial_x\dot u|^2\right).
\]
故左边为 $O(\kappa_i^2)$。在内球，用 $\Delta\dot u=\operatorname{div}[(I-A_t)d\dot u-\dot A_t du]$ 与同边值的欧氏调和函数比较。记 $D(r)=\int_{-2}^2\int_{B_r(x_0)}|d\dot u|^2$。由调和梯度平方次调和与 (11)，
\[
 D(\theta r)\le C(\theta^3+\epsilon^2)D(r)+C\kappa_i^2 r^3 .
\]
给定任意小固定 $\delta>0$，先取缩比，再取 $\epsilon$ 充分小。迭代得（内区、中心任取）
\[
 \int_{-2}^2\int_{B_r} (|\partial_t M|^2+|\partial_x\dot u|^2)\,dx\,dt
 \le C_\delta\kappa_i^2 r^{3-\delta}.                              \tag{12}
\]
特别在时长 $O(r)$ 内 $M(t,\cdot)$ 在 $B_r$ 上的均方根变化为 $O(\kappa_i r^{(1-\delta)/2})$。

### 2.4 空间估计及联合振荡

令 $V^a=\nabla_h u^a$，$H^a=\nabla_h du^a$。由 (11) 它们中的 $V^a$ 构成条件数一致有界的标架。调和方程的 Bochner 恒等式和真空演化给
\[
 \partial_i(A_t^{ij}\partial_j M^{ab})
 =2\sqrt h\{\langle H^a,H^b\rangle+\operatorname{Ric}_h(V^a,V^b)\},
\quad C^{-1}|H|\le|d_x M|\le C|H| .                               \tag{13}
\]
后一比较在 $u$ 坐标中立即可见，因为那里逆度量为 $M$，$H$ 是负的 Christoffel 符号。用 $\partial_t K=-\operatorname{Ric}_h-\Theta K+2Kh^{-1}K$ 改写
\[
 \sqrt h\,\operatorname{Ric}_h(V^a,V^b)
  =-\partial_t F^{ab}+L^{ab},\qquad
 |F|\le C|K|,\quad |L|\le C(|K|^2+|K||d\dot u|) ,                  \tag{14}
\]
其中 $F^{ab}=\sqrt h\, K(V^a,V^b)$。

在任意内点 $(s,y)$ 用柱 $Q_r=(s-r,s+r)\times B_r(y)$。记 $E(r)=\int_{Q_r}|d_x M|^2$。在固定内柱有 $E(r_0)\le C$，用紧支截断平方乘 $M-I$ 测试 (13)，把 $C\epsilon E$ 吸收，时间分部按 (12)(14)，其余截断项有界。下面证明
\[
 E(\lambda r)\le C(\lambda^3+\epsilon)E(r)+C_\lambda\kappa_i^2 r^{3-\delta}
 \quad(0<\lambda<1/4).
\tag{15}
\]



由 (12) 可选 $b\in[r/2,r]$ 使 $\int_{s-r}^{s+r}\int_{\partial B_b}|\dot M|^2\le C\kappa_i^2 r^{2-\delta}$。令 $v(t)$ 为 $B_b$ 上以 $M(t)$ 为边值的欧氏调和替代，$w=M-v$。有
\[
 \|w\|_\infty\le C\epsilon,\quad
 \iint |w|^2\le C r^2 E(r),\qquad
 \iint |\dot v|^2\le C\kappa_i^2 r^{3-\delta}.
\]
用到 Dirichlet 极小性和 $\dot v$ 平方的次调和性。取只依赖时间的截断 $\eta$，支于时间区间，在中半为 1，$|\eta'|\le C/r$。用 $\eta^2 w$ 测试 (13)，矩阵 $A_t-I$ 项和二次源项均至多 $C\epsilon E(r)$。时间分部剩余项至多
\[
 C\kappa_i^2 r^{3-\delta}
 +Cr^{-1}\|K\|_{L^2(Q_r)}\|w\|_2
 \le C_\epsilon\kappa_i^2 r^{3-\delta}+\epsilon E(r).
\]
故 $\int\eta^2 |dw|^2$ 有同样上界（空间导数）。在 $B_{\lambda r}$ 用 $dv$ 的调和衰减，得 (15)，其中末项常数亦可依赖最终固定的 $\epsilon$。

取例如 $\delta=1/8$。再一次先取 $\lambda$，再取 $\epsilon$，得 $E(r)\le C r^{3-2\delta}$。由逐层 Poincaré 及 (12)
\[
 \fint_{Q_r}|M-(M)_{Q_r}|^2
 \le C r^{-2}\left(E(r)+\int_{Q_r}|\dot M|^2\right)
 \le C r^{1-2\delta}.
\tag{16}
\]
故内区有一致 $C^\alpha$，$\alpha=(1-2\delta)/2$。尺度在这里是空间和时间同时按长度缩放。特别在 $t=0$ 得 $h_0(x)$ 一致 $C^\alpha$。这是 (6) 的 Hölder 界所需的局部估计，若弱调和半径有统一下界，重复以上估计即得（可先缩短时间使 $\kappa_i$ 充分小）。

### 2.5 极限没有二次项缺陷

在每个更小内球，子列上 $M$ 一致趋于只依赖 $x$ 的 $M_*$，因 (12) 和 (16)。于是 $h_0$ 乃至各时刻 $h_t$ 在同一原始坐标中都一致趋于 $h_*=M_*^{-1}$。$d_x M\rightharpoonup dM_*$ 于局部 $L^2$。这个收敛实际为强收敛。用 $\chi^2(M-M_*)$ 作 (13) 的测试，$\chi$ 时空紧支，并先以光滑空间卷积逼近 $M_*$。二次项由一致收敛及 $E(r_0)$ 控制趋零，时间分部由 (9)(12)(14) 趋零，截断项也趋零。椭圆性及弱收敛得断言。

在 (13) 右侧，$H^a$ 在 $V^a$ 标架中的分量只由 $M$ 和 $V^a M^{bc}$ 代数地确定。具体地，
$2 H^a(V^b,V^c)=V^bM^{ac}+V^cM^{ab}-V^aM^{bc}$。
由 (10)(11) 得 $V^a$ 有界且强 $L^2$ 收敛到 $h_*^{-1} dx^a$，故二次源强 $L^1$ 收敛到相应极限。由 (14) 曲率源趋零于分布。于是 $x$ 为 $h_*$ 的弱调和坐标，$M_*$ 满足 (13) 去掉 Ricci 后的椭圆系统。

下面给出光滑性细节。写成
\[
 \operatorname{div}(A(M_*)dM_*)=\mathcal Q(M_*)(dM_*,dM_*)
\]
右侧系数光滑。$M_*\in C^\alpha\cap H^1$。在每个小球用边值相同、冻结主系数的调和替代比较。把解差本身作测试，解差一致界 $O(r^\alpha)$，故
\[
 e(\lambda r)\le C(\lambda^3+C_0 r^\alpha)e(r),\qquad
 e(r)=\int_{B_r}|dM_*|^2 .
\]
任意小 $\zeta>0$ 可得 $e(r)\le C_\zeta r^{3-\zeta}$，故 $M_*\in C^{1-\zeta}$（调小初选损失）。由此右侧绝对值在各球总量至多 $Cr^{3-\zeta}$。局部截断后的牛顿势一阶导数是 $C^{1-\zeta}$，由近场求和和远场微分直接得出。将右侧改为散度，Schauder 估计和迭代给光滑。现在经典 Bochner 方程推出 $\operatorname{Ric}_{h_*}=0$，三维故局部欧氏。

特别在 (9) 的任意固定较大内区，每点都有固定半径的浸入调和图，使拉回度量在 $C^{\alpha'}$ 一致趋于欧氏（任取 $\alpha'<\alpha$）。若不然在坏点应用刚证的紧性；极限平坦调和图可以取以中心为原点的固定小欧氏球。这里半径可取一致，因为调和图中椭圆、Hölder 和上述内区光滑估计均一致；也可用平坦发展映射及短路径提升。由欧氏球内解 Dirichlet、原调和坐标中的非散度 Schauder 和逆函数定理，把极限调和坐标扰动回序列即可。


### 2.6 排除小尺度塌缩对浸入半径的影响

这一步与 [Petersen–Wei–Ye 的弱调和图光滑化](https://arxiv.org/abs/dg-ga/9508012) 有关。这里给所需局部版本，特别要让极限平坦时曲率上界也趋零。

在很大的固定内区，对以上每个近欧调和图 $\phi:B_{100b}\to B$，$b>0$ 固定小量，考虑由它的逆分支推到物理空间的欧氏度量。任两张图的内区过渡分支在尺度 $b$ 上有一致 $C^{2,\alpha'}$ 控制，并且二阶导数趋零，导数趋于正交矩阵集合。过渡分支先由短路径提升定义，其各分量在源参数中调和，故由椭圆估计和极限欧氏局部等距性即得。这也适用于同一图的不同分支。

取 $b$ 分离的极大中心网，记其中心 $x_j$ 和图 $\phi_j$。半径 $5b$ 的物理球重数有统一上界，因为其中心可在任一交点的较大浸入图上沿短路提升，提升后的点仍相隔至少 $b/2$，可用欧氏堆积。取支于 $B_{4b}$，在 $B_{3b}$ 为 1 的非负截断 $\chi$。每一逆分支 $y$ 赋权
\[
 b^{-3}\operatorname{Vol}_{h_0}(B_b(x_j))\,\chi(y).
\]
将所有分支的权相加，此和有双侧正定界且前两阶导数一致有界。验证如下。若 $q$ 在 $B_b(x_j)$，$B_b^{\rm eucl}$ 的每个点可沿像空间到 $q$ 的一条选定短路提升，终点在 $B_{4b}^{\rm eucl}$；为确保在截断为 1 处，改从 $B_{b/2}^{\rm eucl}$ 出发，路径长可取 $1.6b$。同一像点的所有原像用同一物理路，提升终点各异。用面积公式，$\phi_j^{-1}(q)\cap B_{3b}^{\rm eucl}$ 的个数乘以 $\operatorname{Vol}B_b(x_j)$ 至少 $c b^3$。反向，$B_{4b}^{\rm eucl}$ 中 $q$ 的每个原像均可沿至 $B_b(x_j)$ 任一点的选定短路径提升，终点在 $B_{12b}^{\rm eucl}$。面积公式给该个数乘以同一体积至多 $Cb^3$。由此和过渡导数界得所称估计。若在球边水平处，取略大路径长度即可，所有提升均留在内区。

将权归一，得分支权 $w_\ell$。置 $\widetilde h=\sum w_\ell h_\ell$，其中 $h_\ell$ 为分支欧氏度量。在任一近欧调和图中 $h_\ell-I=o(1)$ 于 $C^1$，导数至二阶的权绝对值之和有界，故 $\widetilde h-I=o(1)$ 于 $C^1$，且
\[
 |\operatorname{Rm}(\widetilde h)|=o(1).
\]
确实，写下全下标曲率的主部，二阶导数的相应常系数组合等于各个 $h_\ell$ 的相应组合的加权和加 $o(1)$；各分支平坦，故组合等于一阶导数的二次项。没有用到过渡图的三阶一致界。

现在在重选中心用 $\widetilde h$ 指数映射拉回到固定欧氏 $B_5$。有足够的长度余量，Jacobi 比较给浸入和 $1+o(1)$ 近欧的拉回度量；$h_0$ 的同一拉回也有此界。在该球解 $h_0$ 调和坐标 Dirichlet 问题，边值为恒等。内球 $B_3$ 上其微分的奇异值一致趋于 1（相对 $h_0$）。证明与 (11) 相同，比较时用刚取得的局部近欧调和图且偏差趋零。故从中心沿像空间径向线提升即可取半径 $3/2$ 的逆分支，所给调和浸入半径大于 1，矛盾。证明了 $r_{\rm w}$ 下界，结合 (16) 即得 L2.2。$\square$

### 2.7 应用到球带

在有一致余量的区域，按 L2.2 取固定尺度的调和图再使用上面的分支平均，给出与 $h_0$ 一致可比、$|\operatorname{Rm}|\le C/R^2$ 的光滑度量（此处过渡二阶导数只需有界）。这证明 L2.3 第一部分。


在 $1/8<r<7/8$ 用这个度量，取 $R=c_0\min(T,W)$。在中间带 $1/4<r<3/4$ 令 $\chi=(r-1/4)(3/4-r)$，在 $\chi^{-2}\widetilde h$ 中取非零 $\pi_2$ 的最小面积二球。它的面积最多为 $C\,\operatorname{Vol}_{h_0}(B)/W$，由 $1/3\le r\le 2/3$ 内 coarea 选一叶。这一步的球带方法沿用 R1-G §13。存在性用[Bray–Brendle–Neves 引 Meeks–Yau 的非零二球极小浸入](https://arxiv.org/pdf/1002.2814#page=2)。具体地，在两端用正交于水平截面的坐标，自内向外切向度量在靠端处严格增加，因为 $\chi^{-2}$ 的对数导数无界而 $\widetilde h$ 光滑至这两端。靠端截断、保持向外切向度量不减而延至积柱，再作双倍化得到 $S^2\times S^1$。压回原半边再投影到严格增加的内截面不增加面积，且在 $\pi_2$ 上是同构，故极小浸入可取在原带内（进入严格增加区则面积严格减少）。所用 Lipschitz 投影可按通常的光滑逼近取面积上界。

该球在 $\widetilde h$ 下的平均曲率至多 $2|d\chi|_{\widetilde h}/\chi\le C/(W\chi)$。Gauss 方程和 Gauss–Bonnet 给
\[
 4\pi\le\int_S(C/R^2+C/(W\chi)^2)dA_{\widetilde h}
 \le C\operatorname{Vol}_{h_0}(B)/(R^2 W).
\]
得 (7)。$\square$

**目前的边界。** 以上未利用终端延拓图卡。证明的局部估计真正要求一段无焦且有正横向余量的测地坐标，单条极大测地线给不出这个假设。球形拓扑也确有用处，商平直环面带不能满足同样下界。


## 3. 高斯时间的单侧末端和精确的半阶空间正则性

**定理 L2.4（单侧版本）。** 若光滑真空 $-dt^2+h_t$ 定义于 $(-T,0]\times B$，$\Theta\ge-C_0/T$，则 L2.2 在末时刻仍成立，常数还依赖 $C_0$。而且空间 Hölder 指数可取 **$1/2$**。用缩放 $R=1$ 写，在这样的局部调和图中，$K$ 在末时刻有统一的负半阶界，即对支于内球内任一 $r$ 球的光滑 $\psi$，$0<r\le r_0$，$|\psi|+r|d\psi|\le1$，
\[
 \left|\int K^{ab}(0)\psi\,dV_{h_0}\right|\le C r^{5/2}.          \tag{17}
\]
更确切定量估计见下文。适用到开时间端时，截尾于任意内点，所有常数一致。**这里的单侧膨胀下界是实质条件**，并未声称原题的连续弱延拓提供高斯图或该下界。

### 3.1 单侧椭圆比较

尺度选择 (8)(9) 中时间余量改为 $t+T/2$，计及下界后，同样有 (9) 于 $[-2,0]$。仍以末时刻为 0。推导 (10)–(14) 不变。不可把 (15) 的时间分部直接用到末时刻，故改做末时空间振荡估计。下文 $s$ 为任一内时或末时，$B_r$ 以任一内点为心。用
\[
 L^{ab}(t,x;r)=M^{ab}(t,x)-\fint_{B_r}M^{ab}(t)
\]
表示去均值（此处 $L$ 与 (14) 余项无关），$I_r=[s-r,s]$。设
\[
 \int_{I_r}\int_{B_r}|\dot L|^2\le C\kappa_i^2 r^{3-\eta}.       \tag{18}
\]
先取 $\eta=\delta$，这就是 (12) 的推论。记 $A(r)=\fint_{B_r}|L(s,x;r)|^2$，一维积分给
\[
 \sup_{t\in I_r}\fint_{B_r}|L(t,x;r)-L(s,x;r)|^2
 \le C\kappa_i^2 r^{1-\eta}.                                      \tag{19}
\]
故时空均方振荡对同一时刻均值的费用是 $A(r)+C\kappa_i^2 r^{1-\eta}$，记为 $A_+(r)$。必要时以 $A(r)+C\kappa_i^2 r^{1-\eta}$ 吸收常数。

在 $I_r$ 的中间固定子区间，例如 $[s-7r/8,s-r/8]$，空间 $B_{3r/4}$，有
\[
 \int |dM|^2\le C r^2 A_+(r).                                      \tag{20}
\]
证明以时空截断平方乘 $L(t,x;r)$ 测试 (13)。空间导数为 $dM$，一致小振幅吸收二次项，截断项用 (19)。时间积分用 (18)，另有 $\int |K|^2\le C\kappa_i^2r^3$。注意 (14) 中 $|K||d\dot u|$ 用 (12) 时仅给 $C\kappa_i^2 r^{3-\delta/2}$，在第二遍 $\eta=0$ 时要另作处理。第一遍先取 $\eta=\delta$。

在 $[s-7r/8,s-r/8]$ 内，选 $b\in[r/2,3r/4]$ 使 $\dot L$ 满足相应的边界平方积分上界 $C\kappa_i^2 r^{2-\eta}$。用 $v(t)$ 表示 $B_b$ 上 $L(t,\cdot;r)$ 的调和替代。以时间截断平方乘 $L-v$ 测试 (13)，同 (15)，注意 $L$ 减去的常数对空间梯度无影响。得
\[
 \int_{s-3r/4}^{s-r/4}\!\!\int_{B_b}|d(M-v)|^2
 \le C\epsilon r^2 A_+(r)+C_\epsilon\kappa_i^2 r^{3-\eta}.         \tag{21}
\]
在 $B_{\lambda r}$ 的振荡，一部分来自 $v$，用调和梯度内估计得到 $C\lambda^2 A_+(r)$，另一部分用 (21) 与 Poincaré。再用 (19) 转到 $s$，得
\[
 A(\lambda r)\le C(\lambda^2+\epsilon\lambda^{-1}) A(r)
       +C_{\lambda,\epsilon}\kappa_i^2 r^{1-\eta}.                \tag{22}
\]
取值顺序仍为先 $\lambda$ 后 $\epsilon$。得 $A(r)\le C r^{1-\delta}$，故每个时刻 $M$ 有一致空间 $C^{(1-\delta)/2}$。由 (12) 和空间平均再得联合连续模。爆破极限上，§2.5 的强收敛只须在严格早于 0 的时间段做，因为极限与时间无关。其余步骤不变。这已把单侧半径下界证完。


### 3.2 消掉半阶损失

写 $P^{ab}=\langle d\dot u^a,du^b\rangle$。有
\[
 \int_{-1}^0\inf_{B(t)}\int_{B_r}|P(t,x)-B(t)|^2\,dx\,dt
 \le C r^3 .                                                      \tag{23}
\]
这里 $B(t)$ 遍历常矩阵。证明在每个时间的 $y=u(t,x)$ 坐标中进行。缩球上 $y$ 是一致双 Lipschitz 图。确实 (11) 已给双侧微分界，由短路提升即可得到足够小的统一子球上的结论。度量 $M^{-1}$ 在 $y$ 中一致 $C^\alpha$，可取 $\alpha=(1-\delta)/2$。$\dot u$ 是先在原标签中微分的函数，再写到 $y$ 中。其方程在 $y$ 中为散度型，右侧通量点态至多 $C|K|$。对以 $u(t,x_0)$ 为中心的 $y$ 球，通量的空间平方积分再积于时间至多 $C r^3$，因为拉回后落在固定 $x$ 球 $B_{Cr}(x_0)$ 中。梯度的对应界为 $C r^{3-\delta}$，由 (12)。

在 $y$ 球中将左侧系数冻结在中心，同边值调和替代的梯度误差平方积分连同时间积分至多
$C(r^3+r^{2\alpha}r^{3-\delta})$。调和梯度减去最佳常数后的平方积分在 $\lambda r$ 上衰减因子为 $C\lambda^5$，因为常梯度可精确减掉。迭代得梯度的相应振荡上界 $Cr^3$。乘系数 $M$ 产生的均值误差由 $r^{2\alpha}r^{3-\delta}$ 支付。拉回到 $x$ 球即得 (23)。故 (18) 可取 $\eta=0$，因为另有 $\dot M^{ab}=P^{ab}+P^{ba}-2K(V^a,V^b)$。

重复 (20)–(22)，此时 (14) 的交叉项在测试时带 $\|L\|_\infty$ 或 $\|L-v\|_\infty$，均为 $O(r^\alpha)$。代价 $O(r^{3-\delta/2+\alpha})$，已可取 $\eta=0$。得 $A(r)\le Cr$，即所断言的空间半阶。这一遍还给各过去中段上的
\[
 \int_{s-3r/4}^{s-r/4}\int_{B_{r/2}}|dM|^2\le Cr^3.              \tag{24}
\]

### 3.3 标量约束和端点

需要一个空间切片上的能量估计。在 $y$ 调和坐标，任一内球中
\[
 \int_{B_r}(|D_y h|^2+|K|^2)\,dy\le C r^{3/2}.                    \tag{25}
\]
这里 $D_y$ 为普通偏导。具体给出积分分部证明。以中心常线性变换使 $h(0)=I$，$\ell=\log\sqrt h$。记 $\mu=C r^{1/2}$ 为稍大球内的一致振幅上界。标量曲率恒等式为
\[
 R_h\sqrt h=-\partial_i(A^{ij}\partial_j\ell)
              +\sqrt h\,h^{ij}\Gamma^a_{ib}\Gamma^b_{ja},
 \qquad R_h=|K|^2-\Theta^2.
\]
用截断 $\chi^2$，$\chi$ 在内球为 1，支于稍大球，导数至二阶按尺度控制。散度项对 $\chi^2$ 的积分至多 $C\mu r$，因调和性 $\partial_i A^{ij}=0$ 可再分部。用 $\chi^2\ell$ 作测试则得
\[
 \int\chi^2|d\ell|^2
 \le C\mu\int\chi^2(|K|^2+|Dh|^2)+C(\mu^2 r+r^3).
\]
末项包含 $\Theta$ 的贡献。另一方面，除 $O(\mu |Dh|^2)$，
\[
 \sqrt h\,h^{ij}\Gamma^a_{ib}\Gamma^b_{ja}
 =-\tfrac14|Dh|^2+\tfrac12\partial_b h_{ia}\partial_a h_{ib}.
\]
交叉项对 $\chi^2$ 的积分与 $\int\chi^2|\partial_b h_{ib}|^2$ 的差至多 $C\mu\int \chi |D\chi||Dh|$，因两次交换分部中可用 $h-I$。又 $\partial_b h_{ib}=\partial_i\ell+O(\mu |Dh|)$。吸收得 (25)。这里左端 $K$ 取几何范数。估计在所有内时及末时成立。


在 $Q^-_r=(s-r,s)\times B_r$，按 $s-t\sim\tau\le r$ 作二进分层。对每一层，在空间以 $C(r/\tau)^3$ 个小球用 (24)，常数倍半径的变动可调时间区间。每层 $\iint |dM|^2\le C r^3$。从 $\tau=r$ 到 $\tau=r^{3/2}$ 求和，更小时间段直接用 (25)（在 $x$ 坐标只应用于 $dM$，由双 Lipschitz 比较即可），得
\[
 \int_{Q^-_r}|dM|^2\le Cr^3(1+|\log r|),\qquad
 \int_{Q^-_r}|dM|\le Cr^{7/2}.                                    \tag{26}
\]
第二式直接逐层先取 $L^1$ 的 $\tau^{1/2}$ 增益。最后用 (13)(14) 对原标签中固定的 $\psi$ 积分，从 $s-r$ 至 $s-r/2$ 选取一层，$F$ 对 $\psi$ 的积分不超过 $Cr^{5/2}$，由 $\int_{Q^-_r}|F|^2\le Cr^3$。到时间 $s$ 该积分的总变化至多
\[
 C\{r^{-1}r^{7/2}+r^3(1+|\log r|)+r^{3-\delta/2}\}\le Cr^{5/2}.
\]
取 $s=0$ 即得 (17)。$\square$

**推论。** 同一时刻任一 $r$ 球上，$\partial_y h$ 和 $K$ 对光滑尺度 $r$ 的平均大小均至多 $Cr^{-1/2}$（常数依赖核的一阶界）。对 $K$，(17) 可直接局部化到上面的 $y=u(s,\cdot)$ 图，因为 $F^{ab}$ 就对应 $K^{ab}$ 的体积密度。由 (25) 和 $h$ 半阶 Hölder，可在带光滑核时改变指标位置或去掉密度，误差至多 $C r^{-1/4}$。这是负半阶控制。若 (9) 中 $\kappa_i\to0$ 且 $M$ 在整个图趋于常数，(22) 取 $\lambda$ 充分小，第一遍和第二遍分别迭代，即在内球有趋零的半阶振幅常数（(23) 的右侧此时带 $\kappa_i^2$）。此结论未断言二阶曲率控制。

**与既有延拓判据的区别。** [Klainerman–Rodnianski](https://arxiv.org/abs/0801.1709) 对 CMC 或极大叶状化用的是全二基形和 lapse 对数梯度等的控制。这里是高斯坐标和迹界，(17) 没有提供全二基形的一致界。


## 4. 约束量的局部输运去掉能量损失

**定理 L2.5。** 在 L2.4 相同条件下，每个内时刻（含末层）在上述 $y=u(t,x)$ 调和图中有
\[
 \int_{B_r}(|\partial_y h|^2+|K|^2)\,dy\le C r^2.                 \tag{27}
\]
此处 $r$ 为小半径，常数一致。不需要控制二阶导数，(27) 比第 3 节临时用的 (25) 强。第一遍证明甚至无需 (25)–(26)，只用到 (24)。

令 $\varphi(x)$ 为在原标签中固定、支于 $B_r$ 的测试，$|d\varphi|\le C/r$。在 $y$ 坐标中它随图移动。写 $B^a(t,u(t,x))=\dot u^a(t,x)$，$\ell=\log\sqrt{\det h_{ab}}$ 用 $y$ 分量。定义
\[
 I(t)=\int A^{ab}\partial_a\varphi\partial_b\ell\,dy,\qquad
 A^{ab}=\sqrt h h^{ab}.
\]
由标量曲率的积分恒等式，
\[
 |I(t)|\le C\int_{\operatorname{supp}\varphi}(|K|^2+|\partial_y h|^2+1)
 \quad (|\varphi|\le1).                                             \tag{28}
\]
反过来，取 $\varphi=\chi^2$，$\chi=1$ 于 $B_{r/2}$，用 §3.3 的证法，留下散度项不估，内区有
\[
 \int\chi^2 (|K|^2+|\partial_y h|^2)\le C|I(t)|+Cr^2.              \tag{29}
\]
确实，交叉余项 $C\mu\int\chi|D\chi||Dh|$ 用 Cauchy 后代价 $C\mu^2 r=O(r^2)$，试 $\chi^2\ell$ 时也只付这一级和 $O(r^3)$。可用标签的截断，因各图微分统一有界；中心的常线性变换不改变 $I$。

关键是 $I'$ 中的线性项相消。沿标签有
\[
 (\partial_t+B^c\partial_c)\ell=\Theta-\partial_c B^c .
\]
在原标签中微分内积与体积，再回到 $y$ 图，
\[
 I'=\int (\Theta h^{ab}-2K^{ab})\partial_a\varphi\,\partial_b\ell\,dV_h+
 \int A^{ab}\partial_a\varphi\,\partial_b(\Theta-\partial_c B^c)\,dy .
\]
由动量约束 $\operatorname{div} K=d\Theta$ 与调和方程的时间导数
\[
 A^{bc}\partial_{bc} B^a
   = A^{ab}\partial_b\Theta+2\sqrt h\, K^{ij}\operatorname{Hess}_h(y^a)_{ij}.
\]
于是最后一项除了 $O(|d\varphi||K||\partial_y h|)$ 的积分外恰为
\[
 \int\partial_a\varphi\,(A^{bc}\partial_{bc}B^a-A^{ab}\partial_{bc}B^c)\,dy
 = \int\partial_a\varphi\,\partial_c A^{ab}\partial_b B^c\,dy .
\tag{30}
\]
第一项在 $b$ 分部，第二项在 $c$ 分部，Hessian 相消，用了 $\partial_b A^{bc}=0$。因 $\partial_a A^{ab}=0$，右端对 $\partial_b B^c$ 减去任意常矩阵不变。由 (23) 及 $M$ 是半阶 Hölder，$D_y B$ 也有同样的振荡界（它在 (23) 的证明中直接取得）。这是需要动量与标量两条约束的地方。


记 $e(t,r)$ 为 (27) 左侧，域用固定 $x$ 标签球；因 (11) 两种定义等价。由 (24)(9) 在 $[s-2r,s-r]$ 可取一层 $e(t,r)\le Cr^2$（相应扩大 (24) 的球及柱）。用 (28) 得 $|I(t)|\le Cr^2$。用 (30) 在至 $s$ 之间积分，再用 (29)，得
\[
 e(s,r/2)\le Cr^2+C r
  \big(\sup_{s-2r\le u\le s}e(u,r)\big)^{1/2}
 \le C_\epsilon r^2+\epsilon\!\!\sup_{s-2r\le u\le s}e(u,r).
\]
在内柱中将半径逐次加倍到固定小量，所需时间余量由几何级数控制。最末尺度可用 (25)，或直接用 (29) 中 $|I|\le C r^{1/2}\sqrt{e}$ 的带截断版本吸收。取 $4\epsilon<1$，得 (27)。$\square$

**备注。** 因 (27)，对任意闭球 $B_r$ 的中心，正测度 $d\mu=(|K|^2+|Dh|^2)dy$ 在该球的 $\int_{d>r_0} d^{-2}d\mu$ 至多 $C(1+\log(r/r_0))$。这是后续考察对数延拓估计的动机。尚不能把 (27) 当成 $\sup_t\|K\|_\infty$ 界。


## 5. 真空同步区的类光通量

以下使用上述局部尺度。先处理各空间截面可用一致 Lipschitz 图参数化的前沿。目标是控制前沿上的切向联络。仅有 (27) 不能在固定前沿取迹。本节改用局部 Witten 标架、它的法向 Dirac 方程和闭三形式。与 R1-D §§2–3，R1-J §§3–5 有联系。这里每个真空区就地选择一对可逆标架，并用奇异积分的面积迹处理法向导数。

### 5.1 局部记号与核估计

写 $P$ 属于 $\mathcal M$ 若小球上 $\int_{B_r}|P|^2\le C^2 r^2$，范数取最小 $C$，在固定内域同时包括总 $L^2$ 界。写 $f$ 属于 $\mathcal N$ 若 $\int_{B_r}|f|\le C r^2$，同样定义范数。小球缩到单位球，一阶量按 $r P$ 变换，$\mathcal M$ 范数得 $\sqrt r$，二阶量 $r^2 f$ 得 $r$。以下三个事实供使用。

1. 平直三维 Dirac 算子 $\mathscr D_0$ 的逆核为 $C\,\sigma\cdot y/|y|^3$，其中 $\sigma_i$ 为 Pauli 矩阵。$\partial\mathscr D_0^{-1}$ 保持 $\mathcal M$。近场用 $L^2$ 有界，远场在 $B_r$ 上点态至多 $C\sum_{R\gtrsim r} R^{-1/2}\le C r^{-1/2}$，各和均为二进。对支于固定球的函数，$\mathscr D_0^{-1}$ 还将 $\mathcal M$ 送入 $C^{1/2}$，直接分核估计即可。
2. 若 $f\in\mathcal N$ 支于固定球，则 $I_1|f|=\int |y-x|^{-2}|f(y)|dy$ 在小球 $B_r$ 上的 $L^2$ 范数至多 $C r^{3/2}(1+|\log r|)\|f\|_{\mathcal N}$。远场逐环即得；近场对 $f$ 截至 $2B_r$，每尺度 $\rho\le Cr$ 的项至多 $C\min(\|f\|_{\mathcal N},\rho\,M_{\rm HL}f(x))$。求和后用极大函数的弱 $(1,1)$。


3. 若 $\Sigma'\subset\mathbb R^3$ 是 Lipschitz 二图、$k(y)$ 是光滑奇的 $-2$ 次齐次核，则
\[
 \|k*f\|_{L^2(\Sigma'\cap B_r)}
 \le C_\Sigma C_k\,r(1+|\log r|)\|f\|_{\mathcal N}.              \tag{31}
\]
外场同上，内场用对偶。设 $\mu=1_{2B_r}|f|\,dy$，则对 $g\in L^2(dA_{\Sigma'})$，
\[
 \|k*(g\,dA_{\Sigma'})\|_{L^2(\mu)}
 \le C_\Sigma C_k\,\|f\|_{\mathcal N}^{1/2}\|g\|_2 .
\]
确实，Lipschitz 图上极大截断 $L^2$ 有界见 [Mas–Tolsa 1.1 及其后的推论](https://arxiv.org/pdf/1101.1734#page=3)。图外距 $d$ 的点的值由图上最近点 $O(d)$ 邻域中任一点的极大截断和极大函数控制，由远区核差和近区直接估计。故超水平集落在图上相应超水平集形成的帐篷内，后者的 $\mu$ 测度不超过 $C\|f\|_{\mathcal N}$ 乘底集面积（Whitney 覆盖和二阶增长）。积分即证。与常函数在 $\mu$ 下用 Cauchy，$\mu$ 质量平方根至多 $Cr\|f\|_{\mathcal N}^{1/2}$，得 (31)。局部图可先 Lipschitz 外延。本节只用光滑的 $f$，无需主值取迹。核若在输出点还依赖紧参数集中的正定矩阵且在角度、参数上统一光滑，逐点取该参数的上确界仍可用 (31)。只需对参数作 Sobolev 嵌入，所需有限个参数导数仍是同类奇核，核常数由有限个球面光滑范数取定。


### 5.2 Witten 标架及法向导数

用左手或右手之一，选择满足下式的约定。空间正交标架取 $e_i$ 为 $y$ 图中方根架，时空旋量联络在空间为 $D_i=\nabla_i+\tfrac12 K_{ij}\sigma_j$，时间 $D_n$ 等于沿流导数加空间架旋转的反 Hermitian 部分。Pauli 矩阵 $\sigma_i\sigma_j=\delta_{ij}+i\epsilon_{ijk}\sigma_k$。令
$\mathscr D=\sigma_iD_i=\sigma_i\nabla_i+\tfrac12\Theta$。约定与 R1-D 的 $\alpha$ 可能差负号，不影响下述估计。

**引理 L2.6。** 在内区可取统一小空间图及统一短时间上的两列旋量 $\Psi$，满足 $\mathscr D\Psi=0$，在所选架中与单位矩阵一致接近，$\partial_y\Psi$ 有统一 $\mathcal M$ 界。更有
\[
 \|D_n\Psi(t)\|_{L^2(\Sigma'\cap B_r)}
     \le C r(1+|\log r|+b(t)),\qquad \|b\|_{L^2_t}\le C         \tag{32}
\]
对每时任意上一节中的一致 Lipschitz 图成立，常数可依赖该 Lipschitz 界。在空间球体上 $D_n\Psi(t)$ 的 $L^2$ 界为 $C r^{3/2}(1+|\log r|+b(t))$。

**证明。** 先说明坐标及一个较弱的时间估计。仍以 $y=u(t,x)$，$n=\partial_t+B^a\partial_{y^a}$。设 $b(t)=1+\|\dot u(t)\|_{H^1(B_1)}$，由 §2.3 有所需时间界。内球上
\[
 \|B\|_\infty+\|\partial_y B\|_{\mathcal M}\le C b(t).
\]
由 (27) 和 (10) 时间微分，在 $y$ 中 $B$ 满足主系数 $C^{1/2}$ 的散度方程，右边通量 $\mathcal M$ 一致有界。同 §2.3 用静态调和替代，迭代 $D(\theta r)\le C(\theta^3+r)D(r)+Cr^2$，得所需界，Morrey 给值界。故可以在缩短的统一时间段上用同一 $y$ 域（也可先由 (10)(11) 和足够短时间的 $C^0$ 接近性得到）。固定平移、线性归一化、缩小尺度后，可令 $h-I$ 一致小，$\partial_y h$ 与 $K$ 的 $\mathcal M$ 范数小。为使这一常线性变换对整段可用，注意 $M$ 在旧标签中的联合连续模和 $y$ 的一致运动界。

延拓到平直三维空间，仅在这个固定小球使用几何方程。可将 $h-I,\Theta$ 乘固定截断为零，在稍外用 $B$ 的另一截断。下文 $\mathscr D= A^i\partial_i+P$ 用这些系数，$A^i$ 与 $\sigma_i$ 一致接近，$\partial A,P$ 的 $\mathcal M$ 范数均小。用平直逆解
\[
 \Psi=I-\mathscr D_0^{-1}[(\mathscr D-\mathscr D_0)\Psi].
\]
在 $\|\Psi\|_\infty+\|\partial_y\Psi\|_{\mathcal M}$ 范数下由 §5.1 压缩，得所需解。各光滑层上解光滑，时间亦然，由同一可逆线性问题求导即可。


令 $w=n\Psi$ 为暂时在平凡化内对分量的微分。延拓系数下仍有 $\|nh\|_{\mathcal M}+\|n\Theta\|_{\mathcal N}\le C b(t)$，因为内区 $nh=2K-(\partial B)^T h-h(\partial B)$、$n\Theta=-|K|^2$。对 $\mathscr D\Psi=0$ 微分，
\[
 \mathscr Dw=\partial_i F^i+f,\quad
 \|F\|_{\mathcal M}+\|f\|_{\mathcal N}\le C b(t).
\]
具体地，$nP$ 内对 $nh$ 的一阶导数放入散度，余下都是 $n\Theta$ 或两项一阶量的乘积，至多一项含 $b(t)$。交换向量场也只引入 $\partial B$ 乘 $\partial\Psi$。把 $(A^i-\sigma_i)\partial_i w$ 写为散度加低阶项，用平直逆，§5.1 前两条及小系数吸收给 $\|w\|_{\mathcal M}\le C b(t)$。这里一切非常系数的支集均在固定球内，$w$ 在无穷远衰减。方根架在 $n$ 上的联络只含 $K,\partial B,nh$ 的有界系数组合。故 $W=D_n\Psi$ 有同样的初步界。

在真正的几何内区，真空给显著加强
\[
 \mathscr D W=S,\qquad |S|\le C|K||D_{\rm sp}\Psi|.             \tag{33}
\]
沿某一片选平行时间架，$[n,e_i]=-K_i{}^j e_j$，旋量曲率按 $\sigma_i$ 缩并给零（Clifford 缩并是 Ricci，亦见 R1-D (2.2)）。故 (33) 成立且 $S$ 的 $\mathcal N$ 界与 $b(t)$ 无关。

在输出点 $x$ 冻结主系数，乘一个大些的截断后用冻结 Dirac 逆核 $k_x(x-y)$。此核是线性变换后的光滑奇核。主项 $k_x*S$ 按前两节所述理解，其余项绝对值至多
\[
 C b(t)+ C\!\int (d^{-2}(|\partial A|+|P|)+d^{-5/2})|W(y)|dy,
 \qquad d=|x-y|.
\]
这是把 $(A(x)-A(y))\partial W$ 分部所得。由初步 $\mathcal M$ 界，余项在每个空间球 $B_r$ 内的 $L^2$ 范数至多 $C b(t)r^{3/2}(1+|\log r|)$。乘积项用 §5.1 第 2 条，$d^{-5/2}$ 在远环每环 $O(b(t))$，近场用 Young。和 $S$ 的相应估计合并，再代入同一余项，现远近环绝对和至多 $C b(t)\sum_{R\le C}\sqrt R(1+|\log R|)\le C' b(t)$。于是空间球体的加强界成立，且只须对 $k_x*S$ 取图上迹，(31) 即得 (32)。$\square$


### 5.3 闭三形式

**定理 L2.7。** 在上述区域的无时序图上，取光滑类光部分 $\mathcal H$，或取 Lipschitz 图几乎处处类光。假定逐时截面在 $y$ 空间有一致 Lipschitz 图表示（有限固定张亦可），令 $e_3$ 是与生成方向配合的截面单位法，$L=n+e_3$，$(e_1,e_2,e_3)$ 正向。记 $D_j$ 为空间方向时空旋量协变导数。则一个尺度 $r$ 的时空柱内
\[
 \int_{\mathcal H}
   (|D_L\Psi|^2+|D_3\Psi|^2+|(D_1+iD_2)\Psi|^2)\,dt\,dA_t
 \le C r^2.                                                       \tag{34}
\]
柱缩入统一内区，在末时处可截断。对 $D_A\Psi$，若 $\Pi_-=(1-\sigma_3)/2$，还有 $\int|\Pi_-D_A\Psi|^2\le Cr^2$。不主张两个角分量全部有界。

**证明。** 对一列旋量 $\psi$，令 $\vartheta(n)=I,\vartheta(e_j)=-\sigma_j$。取实三形式
\[
 J=-i(D\psi)^\dagger\wedge\vartheta\wedge D\psi .
\]
矩阵一形式 $\vartheta$ 对配对平行。真空下 $dJ=0$，因为 $\vartheta\wedge D^2\psi=0$ 是 Einstein 张量的旋量恒等式。也可四维 Clifford 代数核实，对 $e_a,e_b,e_c$ 的反对称乘积缩并曲率，三级 Clifford 项由第一 Bianchi 与 Ricci 缩并消去，一级项同样由第一 Bianchi 消去。这一用法是 Nester–Witten 恒等式的双线性形式。

写 $P_\mu=D_\mu\psi$，$P_0=D_n\psi$。Pauli 代数给
\[
 \begin{split}
 J(e_1,e_2,e_3)&=\sum|P_j|^2-|\sigma_j P_j|^2,\\
 J(e_1,e_2,L)&=|P_1+iP_2|^2+|P_3+P_0|^2-|P_0|^2
       \quad\text{当 }\sigma_jP_j=0 .
 \end{split}                                                     \tag{35}
\]
这里 $|\sigma_j P_j|$ 内求和。第二行的混合项为 $2\Re\langle P_0,P_3\rangle$，用 $\sigma_1P_2-\sigma_2P_1=-iP_3$。又由 Witten 方程的上分量有 $|(P_1-iP_2)_{-}|\le |P_3|$，故有最后的投影结论。

在原标签柱中取内柱为 1 的非负截断，空间与时间导数 $O(1/r)$。在无时序图过去一侧用 Stokes，时间截面由 (27) 和 L2.6 控制在 $Cr^2$。内部截断项至多 $C r^{-1}\int (|D_{\rm sp}\psi|^2+|D_n\psi|^2)\le Cr^2$，因为逐时空间球体界，且 $b\in L_t^2$。图上 (35) 的负项由 (32) 支付
$Cr^2(r(1+|\log r|)^2+\int b^2)$。截面在 $y$ 图中的直径按双 Lipschitz 界控制，不需控制图心的速度。图上三形式按 $dt\,dA_t$ 积分恰是第二行，因 $Lt=1$。边界截于末时可从内侧取极限，证毕。


## 6. 穿过一个正则光束的对数频移估计

(34) 只有一个手征角分量；完整频移并不直接由一次一维积分控制。下面把真空自对偶曲率方程和二维 Cauchy 解算子配合，得到单条射线的估计。使用的是每个时刻的空间截面，沿射线识别。光束正则性在这里单独列出。

仍在 L2.4 的统一局部片。取一光滑无时序类光面，令 $L$ 为上节的零向量，$Lt=1$，用 $(t,x^1,x^2)$ 给光面参数化，光线为 $x$ 常数。在本节 $x$ 是**二维**标签。假设参数域有固定的空间余量，截面有上节的一致图表示，且
\[
 c I\le \gamma_{AB}(t,x)\le C I,\qquad
 \sup_t[\gamma(t,\cdot)]_{C^\alpha}\le C                             \tag{36}
\]
对某个 $\alpha>0$ 成立。这里只在一个固定圆柱中，$\gamma$ 为横截度量。以下考虑其中一根中心射线。$I$ 是时间子区间，长度 $d\le d_0$，可以到达光面给定时间端。常数可依赖上述统一界，不依赖曲率或更高阶范数。

**定理 L2.8（候选）。** 若 $\omega=-g(k,n)>0$，$k=\omega L$ 为仿射切向，则
\[
 \left|\log\frac{\omega(t_2)}{\omega(t_1)}\right|
   \le C\left(1+d\log(2+\Lambda)\right),\qquad I=[t_1,t_2],           \tag{37}
\]
其中 $\Lambda$ 只作最后一个小尺度的截断，可取为光面上所构造的复一形式 $C$ 的 $C^1$ 范数加 1（系数按 $(t,x)$ 取）。若用该形式调整后的频率，右端的 1 可换为 $d^{1/2}$。特别不含 $\log^2\Lambda$ 项。这里先不将光束假设推广到折痕、焦散或非一致坐标。高阶截断仍需和实际传播的最高范数对齐，不能把 (37) 看成完整延拓判据。

### 6.1 只用受控的旋量分量

用手征二旋量表示未来零向量，即 $\lambda\lambda^\dagger$（固定通常 Pauli 识别，整体常数无关）。对 $L$ 的方向选非零旋量 $\lambda$，其线是 $\sigma_3=1$ 特征线。以平行反对称配对 $[\ ,\ ]$ 定义行向量
\[
 w=([\lambda,\psi_1],[\lambda,\psi_2]),\qquad |w|=1 .
\]
这固定了 $\lambda$ 的模（余有相位）。选 $\mu$ 使 $[\lambda,\mu]=1$ 且 $v=[\mu,\Psi]\perp w$。由 L2.6 这两列基的条件数和长度一致有界。写
\[
 D\lambda=\alpha_0\lambda+\beta\mu,\quad
 D\mu=\delta_0\lambda-\alpha_0\mu,\qquad
 C=\alpha_0-(dw) w^\dagger=-[\lambda,D\Psi]w^\dagger.                \tag{38}
\]
$C$ 在 $\lambda$ 变相位下不变。$L$ 是零测地线的方向，故 $\beta_L=0$。令
\[
 U=|D_L\Psi|+\sum_A|\Pi_-D_{e_A}\Psi|.
\]
则
\[
 |C|\le C_1 U,\quad |\delta_0(L)|+|(d_L w)^\perp|\le C_1 U,\quad
 |(d_{e_A} w)^\perp|\le C_1(U+|\chi|),
 \qquad \chi=\tfrac12 \partial_t\gamma .                            \tag{39}
\]
确实 $[\lambda,D\Psi]$ 只用下分量。对 $w$ 取正交投影后的式子由 $dw=\alpha_0 w+\beta v+[\lambda,D\Psi]$，且 $|\beta(e_A)|\le C_1|\chi|$，因它是 $\lambda\lambda^\dagger$ 方向的屏幕变化。对 $v w^\dagger=0$ 沿 $L$ 求导即得 $\delta_0(L)$ 界。$d_{e_A}$ 与坐标导数因 (36) 可比。


沿 $\lambda\lambda^\dagger=bL$ 有 $b$ 上下有界，$L\log b+\kappa=2\Re C_L$，$\nabla_L L=\kappa L$。故
\[
 L\log(\omega/b)=-2\Re C_L.                                      \tag{40}
\]
真空使手征旋量曲率在时空自变量也是纯一侧自对偶。具体地，旋量曲率为 Riemann 作用到对应手征的二形式块，左右 Hodge 星在 Ricci 平坦时与 Riemann 相容（混合块为无迹 Ricci）。因此可在屏幕取两个复方向之一 $m$ 使曲率在 $(L,m)$ 上恒为零；直接在 $n,e_3,e_1,e_2$ 标架取 $m=e_1\pm i e_2$ 即核对。用 (38) 的联络矩阵左上角，有 $d\alpha_0(L,m)=-(\delta_0\wedge\beta)(L,m)$。$d((dw)w^\dagger)$ 只涉及 $dw$ 垂直 $w$ 的分量的外积，因为沿 $w$ 的系数是纯虚的一形式。故
\[
 |(dC)(L,m)|\le C_1 U(U+|\chi|).                                   \tag{41}
\]
这一步避免了 (34) 不能控制的角分量。$m$ 的单位复方向在屏幕坐标中由 $\gamma$ 决定，改变屏幕提升添加 $L$ 不影响式子。

### 6.2 管内积分及二维算子

取长度量级 $s$ 的小时间窗 $J$，有同量级的两侧余量，空间标签圆盘 $B_R$ 同心，$R\le c s$。保留一定的余量。\((34)\) 给
\[
 \int_{J\times B_R} U^2\le C s R,\qquad
 \int_{J\times B_R}|\chi|^2\le C(s R+R^2/s).                       \tag{42}
\]
第一条沿中心线以 $O(1+s/R)$ 个半径 $CR$ 柱覆盖，原标签中光速有界，(36) 控制同一时刻的直径。第二条逐线用 Raychaudhuri。令 $L'=bL$，$b$ 同 (40)，$L'$ 的非仿射率为 $2b\Re C_L$，光学张量是 $b\chi$。故沿线
\[
 \partial_t(b\theta)=2\Re C_L\, b\theta-b|\chi|^2,\qquad
 \theta=\operatorname{tr}\chi.
\]
乘时间截断的平方，分部吸收，得逐线积分 $\int_J|\chi|^2\lesssim s^{-1}+\int_{2J} U^2$。使用 (36) 即得第二条。

缩放直径 $s$ 的空间盘，取中心的固定线性变换或直接在标签上用 Beltrami 系数 $\lambda_0$。可选取 $m$ 与 $\partial_{\bar z}+\lambda_0(t,z)\partial_z$ 成比例（必要时反向选择复坐标）。有 $|\lambda_0|\le k_0<1$，$\lambda_0$ 的空间 $C^\alpha$ 一致，$|\dot\lambda_0|\le C|\chi|$。在 $B_{2s}$ 乘空间截断外延为零，内层不变。取 $\xi=1$ 于 $B_{s/4}$、支于 $B_{s/2}$ 的通常空间截断。用复平面的衰减解
\[
 (\partial_{\bar z}+\lambda_0\partial_z) W
     =\xi(C_{\bar z}+\lambda_0 C_z).                               \tag{43}
\]
常数倍半径在 (42) 中以固定数调整。记解算子为 $T_t$。需要三个估计
\[
 \|D W\|_{L^2(\mathbb C)}\le C\|\xi C_{\rm ang}\|_2,\qquad
 |T_t f(0)|\le C\int |f(y)|/|y|\,dy,\qquad
 |K_{D T_t}(x,y)|\le C|x-y|^{-2}\quad(x\ne y).                   \tag{44}
\]
第一条由 Beurling 等距及 $k_0<1$。后两条可在等温坐标中直接用 Cauchy 核。归一化的全平面主解在重标的固定圆盘是统一双 Lipschitz，因一致椭圆、$C^\alpha$ 及固定支集，经典 Beltrami 正则性、逆映射正则性和紧性即可。另一做法是缩小空间尺度前作固定的中心线性变换（每个时刻估计核单独用），在内盘系数的振荡任意小，以小扰动 Schauder 处理内区，外环由一致紧性。这些只要求空间正则。


### 6.3 控制频移

用点表示沿光束标签不动的 $\partial_t$。微分 (43) 得
\[
 \dot W-\xi C_L
 =T_t\{\xi[(dC)_{t\bar z}+\lambda_0(dC)_{tz}]
         +\dot\lambda_0(\xi C_z-\partial_z W)
         -[(\partial_{\bar z}+\lambda_0\partial_z)\xi] C_L\}.      \tag{45}
\]
不用对系数的空间方向求导。由 (42)(44)，
\[
 \|DW\|_{L^2(J\times B_R)}\le C\sqrt{sR},\qquad
 \|W(\cdot,0)\|_{L^2(J)}\le C s .
\]
第一条对 $2R$ 内数据直接用全平面估计；其余每个外环 $\rho$ 给 $C(R/\rho)\sqrt{s\rho}$。第二条每个环给 $C\sqrt{s\rho}$。另由通常的 Schauder 估计重标到 $s$ 球，$\|DW\|_\infty\le C\Lambda$，其中 $\Lambda=1+\|C\|_{C^1}$ 即足够。

对 $\eta$ 支于 $J$，$|\eta|\le 1,\,|\eta'|\le C/s$，在中心取 (45) 的时间积分。$\int \eta\dot W$ 和最后的截断项均为 $O(\sqrt s)$。在 $R$ 环上，前两项的积分由 (41)(42) 及 Cauchy 至多为
\[
 C R^{-1}\sqrt{s R}\big(\sqrt{s R}+R/\sqrt s\big)
 \le C(s+\sqrt R).
\]
只向下加到 $R_*=\Lambda^{-2}$。对更小的环，用 $|dC|\le C\Lambda$ 及 $|DW|\le C\Lambda$ 的粗界，改得
$C\Lambda(sR+s\sqrt R+R)$。求和得到
\[
 \left|\int\eta C_L(t,0)dt\right|\le C(\sqrt s+s\log(2+\Lambda)).
\]
最后对 $I$ 用离两端距离可比于窗长的光滑分割，每二进长度有界多个窗。平方根项求和为 $O(\sqrt d)$，其余至多 $O(d\log(2+\Lambda))$。代回 (40) 即得 (37)。$\square$

**限制。** 上式用到了沿生成元识别的度量在整光束上统一椭圆、Hölder，既不假定其时间导数点态有界，也没有在本节证明所有光束具有此性质。光束中的单根频率估计和整个高频解的能量传播仍有距离。


## 7. 去掉 (36)，将截断改成与光束无关的量

**定理 L2.9（正则光面的内区频移，候选）。** 在 L2.4 的真空同步区，采用固定小图和 L2.6 的标架。设 $\mathcal H$ 是一张光滑无时序类光超曲面，在所用开集内是相对闭的无边部分（小图内的整张无时序图已够）。不用 (36)，也不用事先给出截面图。记 $p(t)$ 是其中任意生成元，$d(p)\le 1$ 为到所用正则区域边界的余量，用原同步标签图及时间的欧氏距离，取在固定内区。可换为任何同量级的 1-Lipschitz 余量，足够小的相对柱内须有整个光滑面。记
\[
 M_0=2+\sup_{\rm patch}|D\Psi| .
\]
则
\[
 \left|\log\frac{\omega(t_2)}{\omega(t_1)}\right|
 \le C\left(1+(t_2-t_1)\log M_0+
           \int_{t_1}^{t_2}\frac{dt}{d(p(t))}\right).             \tag{46}
\]
常数与所选光面几何无关。这里 $M_0$ 可随真空解的精细范数增长，只断言单个对数损失。结论有几何余量代价，正则区域如果在横向极窄，不能忽略最后的积分。证明分为下列四步。

### 7.1 内区光面的截面正则性

在 $y$ 中 $\|B(t)\|_{C^{3/4}}\le C b(t)$ 于缩球。由 (30) 前的椭圆式，散度形式的右侧为 $d\Theta$ 乘系数加 $\mathcal N$ 项。把首项写成有界通量的散度，余项用局部牛顿势的一阶导数写成 $L^p$ 通量的散度，任意固定有限 $p$ 都可用（§5.1 第 2 条同证）。系数为 $C^{1/2}$，散度方程内区 $W^{1,p}$ 给断言，也可冻结系数后在小球吸收，以 $p=12$ 为例。$b(t)$ 仍只要时间平方可积。

对局部时空点，沿它的同步标签 $x_0$ 作平移 $Y=y-u(t,x_0)$，再作常线性归一使中心度量为 $I$。在时间和空间尺度 $\ell\le1$ 内，有
\[
 |h(t,Y)-I|\le C\ell^{1/4},\qquad
 \int_{J_\ell}\sup_{|Y|\le C_1\ell}|B'(t,Y)|\,dt\le C\ell^{5/4},
\tag{47}
\]
其中 $B'$ 为新平移架的流速。第一条由 §3.1 的时空振荡、(12)（时间变化用 $r$ 球平均再用空间 Hölder 还原）及双 Lipschitz 性；第二条由刚证的流速界。相对有界的所有中心用同一常数。定时间隔 $\ell$ 的端点，若空间弦长小于 $\ell-C\ell^{5/4}$ 即可类时相连。用 $dY/dt=B'+v$，$v$ 为常向量，终点关于 $v$ 的映射与平直的终点差至多 $C\ell^{5/4}$。由球上的度或不动点得到精确终点。沿途留在稍大柱中通过 (47) 的首次离开论证保证。

在光面内，任一长度 $\ell$ 的生成元时间段，$\widetilde v=dY/dt-B'$ 的均方偏离其均值至多 $C\ell^{1/4}$。因 $h(\widetilde v,\widetilde v)=1$，空间弦长下界由无时序性给出。对任意更小时间段重新定中心，坐标 $y$ 下的相对速度只经常线性改变即可用同一论证。故沿生成元，相对速度是统一 $C^{1/8}$ 的。与 (47) 结合，中心两端点满足
\[
 Y_\pm=\pm\ell\,v_0+O(\ell^{1+1/8}),\qquad |Y_\pm|\le \ell+C\ell^{5/4}.
\]


同层另一点的相对位移 $Y$，$|Y|=r\le c d$，与两端点也不能类时相连。取 $\ell=c_1 d(r/d)^{8/9}$，$c$ 足够小。由
$|Y-Y_\pm|\ge\ell-C\ell^{5/4}$ 得
\[
 |Y\cdot v_0|\le C(r^2/\ell+r\ell^{1/8}+\ell^{5/4})
           \le C r(r/d)^{1/9}.                                   \tag{48}
\]
$v_0$ 是中心处空间法向，归一化前用相应余向量。此双侧估计给半径 $c d$ 上统一重标 $C^{1,1/9}$ 截面图。详言之，从中心小斜率图延伸至首次斜率超过例如 $1/4$ 处。图函数在每点有 (48) 的 Taylor 余项。将中心与该点的展开同时对半径同阶的内盘作差，两个仿射函数梯度差至多 $C(r/d)^{1/9}$，不可能先超过。相对闭性及局部图定理排除先在更小投影半径结束。另有在同一投影正上方的别支也被图上各点的 (48) 排除。在整个小柱上可逐时应用，因为生成元双向直到离开，原同步标签中光速有界。选柱稍大些，具有确定余量。这就给 (34) 所需的截面性质。还得到在任一时刻的物理截面上有统一双 Lipschitz 等温坐标，靠近中心只要重标 $C^{1,1/9}$ 图及空间 $C^{1/2}$ 度量即可。

### 7.2 有界短时频率下的光束

以下在一段长度 $\ell$ 上，假定以它为中心的固定大倍数柱都正则，且对邻近的每条生成元上任意长度 $\le\ell$ 的时间段有
\[
 |\Delta\log(\omega/b)|\le 1.                                      \tag{49}
\]
只使用固定倍数的时间及空间余量。因 $b$ 上下有界，有
\[
 |\theta|\lesssim \ell^{-1},\qquad
 \int_{J_\ell}|\chi|^2dt\le C/\ell\qquad\text{沿每条生成元}.          \tag{50}
\]
确实，中心归一的仿射速度在稍大窗内上下有界，前后均有仿射长度 $\gtrsim\ell$ 无焦。仿射 Raychaudhuri 给迹的两侧界和沿线平方积分，再换回 $t$ 即得。注意强于 (42)，它是逐线条件。

将该段分为有界多个长度 $s\simeq c_2\ell$ 的窗，允许一定重叠，取 $c_2$ 十分小。按中心时刻的截面等温小图选标签，初始度量可作成任意小的近欧，半径至少为窗长的固定倍。沿线保持标签，由 $\dot\gamma=2\chi$、(50) 和 Cauchy，
\[
 \gamma(t,x)=I+O(\epsilon_1+C\sqrt{c_2})
\]
在这些图上成立。此处可以任意小地选误差，**没有**推出沿光线搬运后仍有统一 Hölder 模。标签域存在是因为短段整个在正则区中，且流为局部微分同胚，沿线投影到截面单射。每一时刻，内标签盘到物理截面等温小图的映射有双侧微分界，由小缩盘路径提升可得统一双 Lipschitz 界。


### 7.3 只有近欧和内等温图时的 (45)

对各窗及其中的更小窗，记长度仍为 $s$，按 §6.3 放置截断，令 $\xi$ 支于 $B_{s/4}$，$\lambda_0$ 在 $B_{4s}$ 不改，向外截到 $8s$，$\|\lambda_0\|_\infty$ 足够小。记 $\Phi$ 是这个截断 Beltrami 方程的全平面主解。在 $B_{2s}$，$\Phi$ 统一双 Lipschitz。因为上节的物理等温图给出了同样复结构的局部双 Lipschitz 坐标，二者过渡保角，主解的内部距离尺度由重标后一致拟共形畸变定理固定，内区导数双侧界由单叶函数定理或对正逆过渡共同作 Cauchy 估计即得。重标后主解的归一也可由下述 $L^4$ 论证直接控制。在外环只用
\[
 \|\partial \Phi\|_{L^4(B_{10s})}\lesssim s^{1/2}.
\]
由 $\partial_{\bar z}(\Phi-z)=-\lambda_0\partial_z\Phi$ 及 Beurling 在 $L^4$ 上的有界性、小系数吸收即证。

在 $2s$ 内 (44) 的核估计照用。外环只有 $\dot\lambda_0\,\partial_z W$ 需重新检查。由 Cauchy 变换换元，映到中心的核在该环至多 $C |D\Phi(y)|/s$（用等温变量中标准核和变换的面积元）。而 $W$ 在外环为等温变量的全纯函数，由距数据的分离，
\[
 |DW(y)|\le C |D\Phi(y)|s^{-2}\|\xi C_{\rm ang}(t)\|_{L^1_x}.
\]
故外环的总时间积分至多
\[
 C s^{-3}\cdot s\cdot
 \|\dot\lambda_0\|_{L^2_{t,x}}\cdot s\,\|\xi C_{\rm ang}\|_{L^2_{t,x}}
 \le C\sqrt s ,
\]
其中用 (50) 得 $\|\dot\lambda_0\|_2\le Cs/\sqrt\ell$，(34) 给 $\|\xi C_{\rm ang}\|_2\le Cs$。内区 $B_R$ 的 $\|\chi\|_2\le C R/\sqrt\ell$，故 (45) 中所有 $\chi$ 交叉项每环至多 $C\sqrt{sR}/\sqrt\ell\le C\sqrt R$，可一直求和至零。唯一留下的 $U^2$ 项在每环至多 $Cs$，同时由粗界至多 $C s R M_0^2$。总和至多 $Cs\log M_0$。**不再需要 $C$ 的导数截断**。

因此在 (49) 所述中心段，由 §6.3 的同样时间分割及 (40)
\[
 |\Delta\log(\omega/b)|\le C_*(\sqrt\ell+\ell\log M_0),            \tag{51}
\]
其中 $C_*$ 与 $\ell$、光面、$M_0$ 无关。若分割到更小的窗，只需使用原来 $\ell$ 长时间两侧的 (50)，或用它在更短时间上的较弱版本。


### 7.4 短区间选择

在正则区域中设 $D$ 为所有调整后对数频率变化绝对值为 1 的段之
\[
 \frac{\min_{p\ \rm on\ segment} d(p)}{\text{段长}}
\]
的上确界。若空则置零。$D$ 有限，由 (38)(40) 和 $M_0$，无需光束的导数界。若 $D$ 大，取几乎达到上确界的一段，长度为 $\ell$。在其固定倍数柱内 $d$ 相对变化 $O(1/D)$。故邻近生成元任一长度 $\le\ell/2$ 的段都满足 (49)，否则取变化为 1 的更短段即矛盾。应用 (51) 于这段的两半，得
$1\le C(\sqrt\ell+\ell\log M_0)$，所以 $D\le C(1+\log M_0)$。

给定中心段，从一端起每次累计调整后对数频率改变 1 即分段，最后余段变化小于 1。对每一完整子段 $J$，有
\[
 1\le C |J|(1+\log M_0)/\min_J d .
\]
直接相乘会多出对数损失，故在这里使用前一步的**局部**版本。给定某段最小余量 $d_*$，在其一端取直径 $c d_*$ 的局部柱，将临时余量改成到该柱边界的距离。若原段长已超过 $c' d_*$ 则不用估。否则全段在临时柱的内半，此时局部 $D$ 的分子至多 $C d_*$，前述论证给
$D_{\rm loc}\le C(1+d_*\log M_0)$，于是每段都有
\[
 1\le C|J|(1/d_*+\log M_0).
\]
若 $|J|\le c'd_*$，用 $d$ 随时间一致 Lipschitz 可将所付的 $|J|/d_*$ 改为 $C\int_J dt/d$。若更长，则后一个积分本身已有正下界。求和得 (46)，因 $\log b$ 有界，只需在原段的两端换回。$\square$

**自检。** 这是在整个光滑无时序面的正则区里的结论。沿同一条零线，若在许多小尺度上存在横向割脊，余量项可能没有所需上界。任意非极大零测地线完全不必位于这样的光面中。目前也没有把这里的仿射频率直接换成高阶能量。


### 7.5 进一步把余量损失降到平方根

(46) 只在最后用了每一小步最多变化常数。重新使用 (51)，可改成
\[
 |\Delta\log(\omega/b)|
 \le C\left(\sqrt{|I|} + |I|\log M_0+
            \int_I d(p(t))^{-1/2}\,dt\right).                      \tag{52}
\]
确实，令 $H=1+\log M_0$。按 7.4 的局部估计，长度不超过 $c\min(d,1/H)$ 的段在所需邻域内满足 (49)。在这样的短窗上直接用 (51)，相对常数缩短的费用吸入 $C$。从一端依次走长 $c'\min(d,1/H)$ 的小步，最后一步可更短。每一完整步的平方根费用由该步上 $\int(\sqrt H+d^{-1/2})dt$ 支付，余步至多 $\sqrt{|I|}$。即可。

公式也可按局部上确界使用。设趋向有限时间端的射线，在剩余时间 $u$ 处有半径 $c u^\beta$ 的正则余量，其中 $1\le\beta<2$，各相应小柱 $\log M_0\le C u^{-\gamma}$，$\gamma<1$。则沿它的仿射频率有**有限正极限**。按 $u$ 的二进窗求和，(52) 的费用分别是 $O(\sqrt u+u^{1-\gamma}+u^{1-\beta/2})$。这里固定一套到端的局部 Witten 选择，调整因子 $b$ 也有极限。证明后一点只需 $D_n\Psi$ 的空间 $L^2$ 时间积分控制、逐层 $\Psi$ 的空间半阶模及 §3 的度量连续性。更详细地，$n$ 上架旋转已由 §5.2 的初步估计控在 $L^2_{\rm loc}$，故在原标签中分量时间导数为局部 $L^2_{t,x}$。于是各时刻间的空间 $L^2$ 差至多 $C|t-s|^{1/2}$。用小球平均及统一半阶模得分量一致连续。$L$ 的相对方向有极限，用 7.1 单段弦长比较即可，不需固定的横向余量。因而 $b$ 有极限。特别只要射线有余量且所用联络及标架的一阶量至多按任意有限次幂增长，频率不会发散。


## 8. 无需高范数的光束结论

回到 (36) 的光束，此节所有常数对该条件一致。保留两侧余量时可以不要求沿射线固定标签上的时间微分有统一高界。定义沿线增量
\[
 F(t,x)=\log\frac{\omega(t,x)/b(t,x)}{\omega(t_1,x)/b(t_1,x)} .
\]
对任一内标签圆盘 $D$，时间区间 $I=[t_1,t_2]$，$d=|I|$ 足够小，
\[
 \Big(\fint_D\sup_{t\in I}|F(t,x)|^p dx\Big)^{1/p}
     \le C(\sqrt d+p d),\qquad 4\le p<\infty.                      \tag{53}
\]
可取半径 $\gtrsim d$ 的盘，留出固定倍 $d$ 的横向余量。因此在长度 $d$ 的光束上，归一化仿射频率及其倒数的时间最大值可控至 $c/d$ 次幂；任意给定有限幂所需的时间窗可相应缩短。对较长区间，如果只有统一假设，不能把幂次阈值提高到任意，除非还有从一端到足够接近另一端的既知逐线界。

证明。先只对 (45) 中支于 $s$ 窗的一枚测试 $\eta$，在任一 $s$ 盘的固定小缩盘内同时估计。由 (42)–(45) 及移动中心相同的估计
\[
 \left|\int\eta C_L(t,x)dt\right|
 \le C\sqrt s+C\int\frac{d\nu(y)}{|x-y|},\qquad
 \nu(B_r)\le C(sr+r^{3/2})\quad(0<r\le s).
\]
可取 $\nu$ 密度为在窗上积分 $U^2+|\chi|(U+|DW|)$。$W$ 和截断用同一盘构造，故右侧是固定测度；内盘任意小球上的 $DW$ 估计同样由内外环分解。边缘可把 $\nu$ 截至稍大的内盘，外环统一 $O(\sqrt s)$。

核在 $|x-y|\ge s^2$ 的贡献至多 $C(\sqrt s+s|\log s|)$。内核取此半径的光滑截断，所得势的 BMO 半范数至多 $C s$。确实在半径 $\rho<s^2$ 球上，$2\rho$ 内贡献均值至多 $C \nu(B_{2\rho})/\rho$，外环振荡至多 $C\sum_{R\ge 2\rho}^{2s^2}\rho R^{-2}\nu(B_{2R})$；大球直接 Fubini，内核总积分尺度为 $O(s^2)$。由 John–Nirenberg，测试积分对该小缩盘归一化 $L^p$ 范数至多 $C(\sqrt s+p s)$。覆盖 $D$ 得同一估计。

为取时间上确界，记 $G(t)=\int_{t_1}^t C_L$. 在 $I$ 上作二进分段，在每段中间一半取光滑归一平均。每个子段与父段的 $G$ 平均之差等于一次上述测试作用于 $C_L$（两枚平均密度之差的原函数，测试支集仍有时间余量）。由连续性下推到任一时间，端点也一样。每层至多 $C d/s$ 个测试，故上确界的 $L^p$ 代价至多
$\sum_s C(d/s)^{1/p}(\sqrt s+p s)$，得 (53)。

若光滑光束向一个有限时间端逼近，(36) 等条件一直统一且有固定内盘，则可从任一固定光滑内时出发，$\sup\omega$ 及 $\sup\omega^{-1}$ 在该内盘上属于所有有限 $L^p$，常数可依赖于每个 $p$ 所选的较晚内时刻以前的光滑界。且几乎每根光线有有限正的终频。末句可直接由 (34) Fubini 与 §7.5 的 $b$ 收敛看出；$L^p$ 控制才是这里的额外内容。



## 9. 对普通时空图卡的版本

**定理 L2.10。** 在固定柱中取光滑真空度量
\[
 g=-N^2dt^2+h_{ij}(dy^i-B^i dt)(dy^j-B^j dt),\qquad
 n=N^{-1}(\partial_t+B^i\partial_i).
\]
设各系数、$N^{-1}$、$h^{-1}$ 一致有界，并有
\[
 \sup_t\int_{B_r}(|K|^2+|\partial_y h|^2+|\partial_y N|^2+|\partial_y B|^2)\,dy\le C r^2 \tag{54}
\]
对所有内球成立。则局部有 §5 的真空旋量通量、§6–8 的频移估计。参数 $t$ 不必为高斯时间。没有 $\sup|\Theta|$、调和坐标、$\partial_t N$ 或 $\partial_t B$ 的假设。在通常有界的均匀类空图中，逐时 $|\Gamma|^2$ 对应的二阶球增长界足够。这仍比原题的时空积分条件强。

**证明。** $h,N,B$ 逐时有一致空间 $C^{1/2}$ 模，且 $\partial_t h=2NK-\mathcal L_B h$ 逐时有 $\mathcal M$ 界。用 $r$ 球的平均得
$|h(t,x)-h(t',x)|\le C(\sqrt r+|t-t'|/\sqrt r)$，故时间也有半阶。可在统一小柱使用固定的平凡化和截断。$P$ 中的 $\Theta$ 只有 $\mathcal M$ 界，缩放时仍得小常数。

置 $V=\partial_t+B^i\partial_i$，有 $V\Theta=\Delta_h N-N |K|^2$。在 §5.2 用 $w=V\Psi$。截断后 $V\Theta$ 是 $\mathcal M$ 通量的散度加 $\mathcal N$ 量，因 $\Delta_h N$ 只有 $\partial h\,\partial N$ 型额外项。把散度项中的 $\Psi$ 也送入散度只多 $\partial N\,\partial\Psi$，故 $w$ 的初步界仍成立，且可取 $b(t)=1$。$D_V$ 还涉及 $dN$，仍在 $\mathcal M$。内区方程用
\[
 \mathscr D D_V\Psi=S,\qquad |S|\lesssim (|dN|+N|K|)|D_{\rm sp}\Psi|.
\]
同 (33)，沿法向带权移动空间标架，$[V,e_i]=-NK_i{}^j e_j$，Clifford 矩阵的法向变化再出 $dN$ 项。亦见 R1-D (2.2)。由 $\mathcal N$ 界得 (32)。三形式在 $t$ 参数下的通量密度乘有双侧界的 $N$。


仍以 $L=n+e_3$ 定义 $\chi,\theta,\kappa,\omega,b$，光束参数向量为 $T=NL$。在 (40) 右端以 $C(T)$ 代 $C(L)$，其余外微分也以 $(T,m)$ 计算，不用对 $N$ 求导。屏幕变化为 $\dot\gamma=2N\chi$；沿 $bL$ 的非仿射率依然为 $2b\Re C_L$。即
$\partial_t(b\theta)=2N\Re C_L\,b\theta-N b|\chi|^2$。
仿射时间和 $dt$ 的换算只多一个有双侧界的 $N$，故 (42)、(50) 等不变。

最后，作 (47) 时取中心线 $y_0'=B(t,y_0)$，平移后换用 $\tau=\int N(t,y_0(t))dt$。流速和归一 lapse 相对中心差均为 $O(\sqrt r)$，$h$ 也有此界。因果弦长与截面 Taylor 支撑的论证成立，且无需求出 $N$ 的时间模。在 (52) 后由 $D_n\Psi$ 作一致连续性时，$B$ 有界，空间 $d\Psi$ 有平方积分，故也可用固定 $y$ 的分量作时间平均。$\square$


## 10. 半阶放大下的真空剖面

还有一个对正则首点有用的推论。设空间同步标签球上一致有高斯时间片 $-T<t<0$，$\Theta$ 有统一下界，无畸变到物理弱图的假设。固定一套较晚内时段的调和图 $y=u(t,x)$，$x$ 仍是原来的三维同步标签。该图可在一个固定原标签球上同时定义到任意接近 0。这里需说明构造的一致性。由 (8) 的单侧版，原标签的 $h_t$ 一致连续延至 0，且正定。用 L2.4 给每层以相同常数的局部调和图，选一个靠近 0 的内层作为 (10) 的基准。若需单射，先取原标签的固定小球，度量与固定欧氏度量双 Lipschitz 可比。浸入图在小缩球上沿原标签短路提升有真逆分支，故可按原标签常数取统一半径。§2.2 后续所用的其它时刻图均已由单侧结论提供。§2.3–3 的局部估计在固定稍大球使用，时间可取基准前后一个固定小窗截至任意离 0 近的内层，常数不依赖该内层。必要时在初始归一时取得小的时间积分和坐标偏差。以下常数允许依赖所选固定片。

**定理 L2.11。** 设 $x_*$ 为标签内点，平移到随它运动的坐标 $Y=y-u(t,x_*)$，再作常线性归一。令 $H$ 为这些坐标的空间度量分量，$K$ 用同一坐标。则 $H$ 在 $Y=0,t\uparrow0$ 有极限，可令之为 $I$。对 $r\downarrow0$ 取
\[
 H_r(\tau,z)=r^{-1/2}(H(r\tau,rz)-I),\qquad
 P_r(\tau,z)=r^{1/2}K(r\tau,rz).
\]
在 $\tau<0$ 的每个内紧集上可取子列，$H_r\to H_\infty$ 局部一致（可到 $\tau=0$），其时空一阶导数弱 $L^2_{\rm loc}$ 收敛，$P_r$ 弱 $L^2_{\rm loc}$ 收敛。极限满足
\[
 \partial_\tau H_\infty=2P_\infty,\qquad
 \partial_\tau^2 H_\infty=\Delta_z H_\infty,\quad
 \operatorname{tr} H_\infty=0,\qquad
 \partial_i(H_\infty)_{ij}=0.                                     \tag{55}
\]
对几乎所有固定中心 $x_*$，**一切**这样的极限均为零，且对每个固定 $C_1<\infty$，
\[
 \lim_{r\downarrow0}\sup_{-C_1r<t<0}
   \frac1{r^2}\int_{|Y|\le C_1r}(|\partial_Y H|^2+|K|^2)\,dY=0 .
\tag{56}
\]
这句话局限在向同一时间端存在的同步标签球内，不能用于经过任意突变缩放的极小子胞。

### 10.1 时空模与移位项

由 (30) 前的 Poisson 方程，
\[
 \|\partial B\|_{L^2(B_r)}\le C r^{3/2}(1+|\log r|+b(t)).
\tag{57}
\]
为核实，冻结 $A$ 分解右侧为有界通量的散度（含 $\Theta$）、$\mathcal N$ 量（含 $K\,\partial h$）及 $\operatorname{div}((A_0-A)\partial B)$。由 §5.2 已有 $\|\partial B\|_\mathcal M\lesssim b(t)$。对一球的冻结调和替代，其梯度误差平方积分至多 $Cr^3 b(t)^2$，在系数误差上用 $r^{1/2}$，$\mathcal N$ 项可先用零阶增长的势。更精确地，需要将其与 $b(t)$ 项分开，见下段。


具体地，源项只取在比较球内的部分，其牛顿势梯度在该球的 $L^2$ 界为 $C r^{3/2}$，这是 §5.1 第 2 条的近场部分。令 $E(r)=\|\partial B\|_{L^2(B_r)}^2$，$D(r)$ 为减去均值后的对应量。冻结替代分别给
\[
 E(\lambda r)\le C\lambda^3 E(r)+C r E(r)+Cr^3,\quad
 D(\lambda r)\le C\lambda^5 D(r)+C r E(r)+Cr^3 .
\]
第一条先得 $E(r)\le C r^{3-\delta} b(t)^2$。第二条再得
$D(r)\le C r^3+C r^{3+1/2} b(t)^2$。望远镜求和恢复均值得 (57)。空间 Poincaré 再望远镜求和得
\[
 \sup_{|Y|\le r}|B'|\le C r(1+|\log r|+b(t)),\qquad
 B'=B(t,y)-B(t,u(t,x_*)).
\tag{58}
\]
$B'$ 的界只要求时间平方可积。

在随中心的坐标中，$\partial_t H=2K-\mathcal L_{B'}H$。由 (27)(57)(58)，对 $r$ 球先取平均再在时间 $|t-s|\le r$ 积分，$K$ 的代价为 $C\sqrt r$，$\partial B$ 的代价为 $C(r(1+|\log r|)+\sqrt r\|b\|_{L^2([s,t])})$，$B'\partial H$ 更小。由空间半阶模得
$|H(t,0)-H(s,0)|\le C\sqrt r$。所以 $|H_r|\le C(\sqrt{|\tau|}+\sqrt{|z|})$。在固定重标紧柱上 $\partial_z H_r,P_r$ 逐时空间 $L^2$ 有界；由 (57)(58)
\[
 \|\partial_\tau H_r-2 P_r\|_{L^2_{\tau,z}}\to0
\]
（平方误差有界于 $C(r\log^2 r+\int_{-Cr}^0 b(t)^2dt)$）。这同时由逐时空间半阶和均方的时间变化给出联合紧性，取小空间球平均即可。上述处理只对空间度量和二基形取极限，没有对时空度量的移位分量要求逐点时间模。

### 10.2 极限与无残余能量

真空演化
\[
 (\partial_t+\mathcal L_{B'})K=-\operatorname{Ric}_H-\Theta K+2 K H^{-1}K
\]
乘 $r^{3/2}$ 后，二次项按 (27) 为 $o(1)$ 于局部 $L^1$；移位的导数项同样成立，作用在 $K$ 上的普通导数先分部用 (58)。调和坐标中 Ricci 主项是 $-\frac12 H^{ab}\partial_{ab}H$，其余至多二次，故 $\partial_\tau P_\infty=\frac12\Delta H_\infty$。调和条件给线性 de Donder 空间关系，$\Theta$ 有界使 $\operatorname{tr}P_\infty=0$。故 $\operatorname{tr}H_\infty$ 独立时间且在全空间调和。由半阶增长及中心值为零得 (55)。


在固定标签中令 $f_a(x)=\int_{-a}^0|K(t,x)|^2dt$。这些函数一致有界并几乎处处单调降至零。取可数列 $a\downarrow0$ 的共同 Lebesgue 点。对任意固定 $C$，先固定 $a$，再令 $r\downarrow0$，最后令 $a\downarrow0$，得
\[
 \frac{1}{r^3}\int_{-Cr}^0\int_{|x-x_*|<Cr}|K|^2\,dx\,dt\to0 .
\]
故 $P_r$ 局部强收敛到零，极限位形独立时间，由 (55) 在全空间调和，只能恒零。由子列原理，$|H-I|=o(\sqrt r)$ 在各固定倍数柱一致成立。

还须排除 $dM$ 的平方缺陷。在 §3.1 的中段 Caccioppoli 中，现在测试矩阵的振幅为 $o(\sqrt r)$，空间截断给 $o(r^3)$。时间交叉项用
$\|K\|_{L^2(Q_{Cr})}=o(r^{3/2})$
和 (18) 的无损界，(14) 中 $|K||d\dot u|$ 仍带振幅增益。故在每个离顶时间约 $r$ 的固定倍数内柱
$\int(|dM|^2+|K|^2)=o(r^3)$。
对 $[-Cr,0]$ 整段，先去掉长度 $\varepsilon r$ 的顶层，用有限个内柱，顶层代价则由 (27) 至多 $C\varepsilon r^3$。因此整段还是 $o(r^3)$。在稍早的一段上按平均取 $e(t,r)=o(r^2)$，再按 (28)–(30) 输运，代价是
\[
 C r^{-1}\|dM\|_{L^2(Q_{Cr})}
 (\|K\|_{L^2(Q_{Cr})}+\|D_y B-\text{逐时常矩阵}\|_{L^2(Q_{Cr})})
 =o(r^2).
\]
(29) 的余项通过 $o(\sqrt r)$ 也成了 $o(r^2)$。得 (56)。$\square$

**限制。** 即便在全体贴端球上得到 (56)，级联仍可能集中在半径远小于该球、中心随时间移动的子球中。若没有同步标签中的时间积分控制，不能把沿任意图卡的 Fubini 结论直接搬到这些球上。


## 11. 到原题的一步无坐标归约

E 席在 [R2-E §7–10](R2-E.md) 给出本轮重要的必要条件。若存在原题弱延拓，则一固定内 Cauchy 片的未来类时单位初相上有正六维测度的有限寿命轨道，平行法向潮汐矩阵为 $H^{-1}$，等价于全部法向 Jacobi 场在末段有 $H^1$ 迹。以下假定该结果。取反时间也适用。

**命题 L2.12。** 从可数预选的坐标域上的局部光滑类空图族及其法向流（允许连续的图系数）中，必可找到一张图，并在其上找到正三维测度的标签集 $E$。每条标签的未来法线在有界时长 $T(x)$ 处于 $M$ 中不可延续。存在固定 $t_0$ 和 $C<\infty$，在每条这样的法线 $t_0\le t<T(x)$ 上法指数浸入，且
\[
  C^{-1}\le T(x)-t_0\le C,\qquad
  C^{-1} I\le h_t(x)\le C I,\quad
  |\Theta(t,x)|\le C,\quad
  \int_{t_0}^{T(x)}|K(t,x)|^2dt\le C .                            \tag{59}
\]
这里的 $h_t,K$ 由法指数拉回定义，不主张整张图无割，更不主张 $E$ 有内点。局部内片可以放在原初始面任意小的固定时空邻域。

证明。先在固定初始面的坐标图中写局部类空小图族。可用经过参数点 $y$ 的形式
\[
 t=c+p\cdot(z-y)+\tfrac12 a|z-y|^2
\]
取小片，参数为 $c,p,a$。从 $(y,c,p)$ 到单位类时初相的映射是局部微分同胚（固定 $a$）。切片流通量乘短时间有正体积，故按普通七维体积这类相点在邻域中有正测度。对任一此类相点，考虑 $a$ 改变时法 Jacobi 矩阵 $X$。初值用正交基归一为 $X(0)=I$，$X'(0)=B+aP$，$B$ 对称，$P$ 正定（若号差相反则改 $a$ 的符号）。$H^{-1}$ 条件给末端传递的保辛可逆矩阵，见 R2-E §10.1。末端 $X(T)$ 是一阶矩阵多项式，其行列式非恒零。确实在 $a=i$ 时初值图对 Hermitian 型 $({X}^*Z-Z^*X)/(2i)$ 正定，而垂直子空间该型为零，真实保辛传递后不可能相交。故只至多三种实 $a$ 坏。由 Fubini，改写为固定图的截距、线性、二次系数及图上标签（光滑可逆换元），便有一张图在正测度标签上 $X(T)$ 可逆。用可数坐标球可安排整张小图类空。法指数在该标签的末段必为浸入，$h_t=X^* X$ 有双侧界，$K^\sharp$ 由 $X'X^{-1}$ 变架得出，故它平方可积。$\dot\Theta=-|K|^2$ 又给迹有界。按有理 $t_0$、整数常数及有界紧子盘取并，即得 (59)。$\square$

这给 L2.4 的一部分输入，且不区分可见、局部和回归三类。但 (59) 是沿一组标签逐条成立的，L2.4 需要开放球上的一致控制。任意小的坏标签孔洞都可能使调和半径的证明失效。另即便能填孔，也还需要从几何控制到泛型矛盾的动力学论证。


**推论 L2.13（同一局部图上的开集试验）。** 若可弱延拓数据在 $X$ 中非贫乏，则取同一时间方向后，对每个固定 $0<\varepsilon<1$，有非空开集 $\mathcal O\subset X$、在统一短时发展中按固定多项式描述的一族局部类空图、同一标签立方体和同一 $t_0,C$，使对每个数据，在参数和标签的乘积盒中，至少 $1-\varepsilon$ 比例满足 (59) 及所说的有限最大寿命。类空图本身和标签均可在该物理小块中用同一短时坐标理解。**不声称**该开集、常数或参数盒能对所有 $\varepsilon$ 一致选取。

证明承接 E 席 §14。用固定可数的空间初图及短时局部波坐标，在数据近邻中短时发展光滑连续依赖。由第二可数性可在全空间用可数邻域覆盖。L2.12 实际在图系数和标签的乘积中得到正测度。用 Lebesgue 密度取有理乘积小方盒。下寿命条件先把标签盒限制在存在到 $t_0+1/C$ 的开域中，必要时将 $C$ 增大。紧盒给数据的开条件。在这个域内，最大寿命的上界对数据及参数闭。对 $t_0\le t<T(x)$，任一固定紧子段在近邻数据和初相中稳定，$X$ 矩阵、导数及空间度量均收敛。故 $h_t$ 的双侧界、$\Theta$ 的绝对值界和到 $t$ 的能量界在极限上保持。再穷尽到 $T(x)$。因此参数标签饱和度下界是相对闭条件（反向 Fatou），可数个可能覆盖非贫乏集必有一项有内点。注意闭条件中只写最大寿命和内在的 (59)，不写延拓坐标、目标端点或所选支是否真有弱延拓。$\square$


**进一步的标量化。** 关于可数性， L2.12 先在某真实图系数上给正测度。把时段起点稍提前或保留 $t_0$，把上限取为固定 $t_1<T(x)$ 不能保证越过端点，故不能仅靠有限时稳定性将该图改成有理系数。可行的办法是保留同一相点并改变二次型的参数，以 Fubini 得到一个固定二次系数，但其余参数仍应留在乘积盒中。本文实际使用的可数选择是坐标域和参数盒，未采用全系数有理的加强。

在一个从 $t_0$ 开始统一正则的域中，(59) 可以只保留最大寿命 $T\le C$ 以及一个标量试验。令
\[
 j(t)=\det X(t)/\det X(t_0),\qquad
 j(t)>0,\quad j'(t)+C j(t)\ge0\qquad (t_0\le t<T).
\tag{60}
\]
等价地只需在首次零点前检验第二条，因为其蕴涵 $j(t)\ge e^{-C(t-t_0)}$ 并排除内段首次零点。真空 Riccati 于是给 $\int|K|^2\le\Theta(t_0)+C$。将比较的平行基固定在 $t_0$，由 $d\log|Xv|/dt$ 的绝对值不超过 $|K|$ 得矩阵和逆的一致界。故在 $t_0$ 处选好紧块后，代价仅为改变统一常数。L2.13 的闭集证明可直接对 (60) 作，每一轨上只需一个实函数。



## 本轮停点与读法

1. 几何估计的最短路线为 §§2–4。§1 是独立的稳定不等式，可跳过。§2 得出高斯时间和球形带宽度结果；§3 把终端条件降至迹下界；§4 得到临界的二阶球增长。§10 描写半阶极限。
2. 光线估计可由 (54) 直接进入 §§5–9。先看 (34)、(38)–(41)、(45)、(52)。§6 的光束条件在 §7 的带余量结论中已去掉，§8 的积分论断仍用 (36)。
3. 接原题的无坐标部分是 §11，依赖 E 席的新稿。不能将 (59) 的正测度标签当作高斯开球，不能从 (52) 推出无蓝移，更不能从单线估计直接推出波能估计。
4. 稿中结果按研究候选记录。投稿前最需独立核对弱半径放大、(30)、旋量手征号差及截面图导出 (45) 的内外环估计。未作终审，无完整证明或否定。
