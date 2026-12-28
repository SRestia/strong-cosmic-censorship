# 第五轮 C 席　稳定弱端与原泛型量词

2026-12-27 UTC 05:48:51 收单，05:48:59 读完分工，按负责人统一轮界约 05:49:11–06:49:11 UTC 主攻，计自然时间。原题与 X 见 [R1 全局审视](R1-全局审视.md)，本轮优先完整否定，若构造不成，精确排除有可能在全维初值中稳定的机制。前一轮 [R4-C §§11–12](R4-C.md) 的任意微小物理尺度混合坐标及 [R4-G](R4-G.md) 的观测者必要条件是检验手段。

## 1　重试否定的候选

外块快速红移加内视界的候选已在 [R2-B §§1–4](R2-B.md) 作过真空检验。正宇宙常数及电磁场的 [Hexagon 预印本](https://hexagonmath.org/pdf/2612.08568v1#page=1) 的场方程与初值拓扑均不同，不能据此获得本题反例。无非紧外源的静态或有轴稳态加速块又受 lapse 或轨道面积的最大值原理限制。以冻结一个轴向位置来吸收一个真实不稳定模的候选见 [R1-A §2](R1-A.md)，那里已有多重失稳及锥外陷俘问题。

本轮考虑的另一种更局部的稳定性来自 **Kasner 指数的可动临界集**。设有在降至零的时钟 $t$ 上成立的渐近 Kasner 描述。若最大指数 $p_3$ 逼近 1，则光在它的方向上的坐标传播不再时间可积；临界处两个横向指数同时为零，形式上与可延拓的平直 Misner 解一致。一个带符号的横向特征值过零在一族解中可以是开的，变动的过零点或临界曲面并不由范畴论本身排除。四维临界情形的最大风险是，真实轨道被快速的轴向运动拖进临界集，横向位置越来越不可分辨。这种现象未必在有两条守恒动量的 Gowdy 检验里出现。

下面排除有一类**无对称**渐近描述时仅由可动临界集产生开弱端的机制。结论强制出现整块开临界区，允许临界零集是正测度无内点的任意闭集。关键是先由真空约束出快方向的横向等距性，再在其流上提升横向标签。此处所谓“约束出”用到了真空空间演化方程，不是从单张类空片的两条约束即得。

## 2　真空强迫临界邻带上的横向等距流

### 2.1 假设及结论

在原时空一端设有正交同步坐标
\[
 g=-dt^2+h(t), \qquad 0<t<t_0,\quad y\in S ,
\]
未来 $t$ 递减。首先可设 $S$ 为紧三维流形。在固定光滑余标架 $\omega^i$ 和对偶标架 $X_i$ 下取
\[
 \begin{split}
 h_0(t)&=\sum_i t^{2p_i(y)}(\omega^i)^2,\\
 h(t)&=\sum_{i,j}t^{p_i+p_j}(\delta_{ij}+r_{ij}(t,y))\,\omega^i\otimes\omega^j,\qquad
 \sum_i p_i=\sum_i p_i^2=1,\\
 |\partial_y^a(t\partial_t)^b r_{ij}|&\le C t^\alpha,\qquad |a|+b\le2,\quad \alpha>0 .
 \end{split}                                                       \tag{1}
\]
所有空间数据光滑。幂余量是本定理的实际假设，非一般真空演化已知结论。不要求 $X_i$ 可交换，不要求有任何局部 Killing，也不要求 $p_1,p_2$ 在过零处不相交。若有多个最大指数为 1 的分支，分别在其互不交邻带上重新编号。

为陈述方便先考虑 $p=p_3$ 在所论临界带是最大者。置
\[
 K=\{p=1\},\quad E=X_3,\quad \omega=\omega^3,\quad
 \mu=\omega^1\wedge\omega^2\wedge\omega^3,\qquad
 q_t=t^{2p_1}(\omega^1)^2+t^{2p_2}(\omega^2)^2 .
\]
$x$ 以下用于延拓图空间，$y$ 保留给物理标签。
    
**命题 2.1。** 若原时空在此处真空，则在 $K$ 的一个完整邻带 $\{p>1-\delta_0\}$ 上
\[
         Ep=0,\qquad {\rm div}_\mu E=0,\qquad
                        {\cal L}_E q_t=0\quad(t>0).                 \tag{2}
\]
最后一式只涉及参考族。特别 $E$ 的流在横向二维商丛 $TS/\langle E\rangle$ 上保持光滑正定度量 $q_1$，并且保持 $p_1,p_2$。不用其轨道闭合。局部版本只需在所用邻带中 $E$ 双向流完整且留在有统一估计的固定紧区，如 $\{p>1-\delta_0\}$ 整块有内紧闭包的情形。光滑标架也只需在相应区域存在。若需取双覆盖选取 $E$ 的方向，下面的论证在可提升的参数球上不变。


### 2.2 取出空间 Ricci 的主项

**证明命题 2.1。** 只在 $p$ 充分接近 1 的带内作估计。由 Kasner 关系可令
\[
 |p_A|\le d\ (A=1,2),\quad 1-d\le p\le1,\qquad
                 0<d<\min(1,\alpha)/100
\]
且可任意缩带。记 $e_i=t^{-p_i}X_i$。$P=\frac t2h^{-1}\partial_t h$ 在 $e_i$ 架下为 $\operatorname{diag}(p_i)+O(t^\alpha)$，$t\partial_tP=O(t^\alpha)$，后者在固定标架求导再转到 $e_i$ 架也成立，因附加交换子中对角项可交换。空间演化式
\[
 t^2{\rm Ric}_{h}^{\sharp}=-t\partial_tP+(1-\operatorname{tr}P)P
\]
给 $t^2{\rm Ric}_{h}(e_i,e_j)=O(t^\alpha)$。

在这一步可用 $h_0$ 代替 $h$，误差仍有正幂余量。具体地，$[e_i,e_j]$ 在本架中系数至多 $C(1+|\log t|)t^{-1-2d}$，因为 $i\ne j$，$p_k-p_i-p_j\ge-1-2d$。再作一次空间 $e_l$ 导数至多增加 $C(1+|\log t|)t^{-1}$ 因子。$r$ 的空间 $e$ 导数满足相同的增加界，起始为 $O(t^\alpha)$。用 Koszul 公式比较联络系数及其一次导数，再取曲率，得到
\[
 t^{2p}\left|{\rm Ric}_{h}-{\rm Ric}_{h_0}\right|_{h_0}
             \lesssim t^{\alpha-6d}(1+|\log t|)^2 .
\]
故可取 $\beta=\min(1,\alpha)/2$ 使
\[
              t^{2p}{\rm Ric}_{h_0}(n,n)=O(t^\beta),
                         \qquad n=t^{-p}E.                            \tag{3}
\]

现在固定 $t$，以下导数均为 $h_0(t)$ 空间导数。记 $a=\nabla_n n$、$\chi$ 和 $\Omega$ 分别为 $(U,V)\mapsto h_0(\nabla_U n,V)$ 在 $n^\perp$ 上的对称和反对称部分。记 $c={\rm div}_\mu E$，$\ell=\log t$。由体积 $t\mu$ 及 $n^\flat=t^p\omega$，
\[
\begin{split}
 {\rm div}_{h_0}n&=t^{-p}(c-\ell Ep),\\
 a^\flat|_{\ker\omega}&=(\iota_E d\omega-\ell\,dp)|_{\ker\omega},\\
 2\Omega&=t^p d\omega|_{\ker\omega},\qquad
 2\chi=t^{-p}{\cal L}_E q_t|_{\ker\omega}.
\end{split}                                                         \tag{4}
\]
最后一式来自 Lie 导数在两个水平槽上消去 $\omega^2$ 项。由 (4)，$|{\rm div}_{h_0}a|\lesssim t^{-2d}(1+|\ell|)^2$，$|\Omega|_{h_0}\lesssim t^{2p-1}$。用 Riemannian 散度恒等式
\[
 {\rm Ric}_{h_0}(n,n)=-n({\rm div}_{h_0}n)-|\chi|^2+
                        |\Omega|^2+{\rm div}_{h_0}a
\]
代入 (3)，得到
\[
 Ec-\ell(E^2p+cEp)+\ell^2(Ep)^2+
        \tfrac14|{\cal L}_E q_t|_{q_t}^2=O(t^\beta).                  \tag{5}
\]
范数在二维商丛上取。不能先略掉沿 $E$ 的指数空间导数，正是其平方非负排除了快速轴向运动引起的指数漂移。

### 2.3 由全带到完整轨道

对固定点取 $\ell\to-\infty$，(5) 中二次项与末项均非负，故 $Ep=0$。现在沿 $E$ 的整条轨道都留在此邻带；若只在内紧邻带有论证，由 $p$ 守恒也不可能有限时间达到带边。$E^2p$ 也消失。由 (4) 的迹，(5) 蕴含 $Ec\le-c^2/2$。双向完整迫使 $c=0$，否则在一侧有限参数内无界。因此每点的 $|{\cal L}_E q_t|_{q_t}=O(t^{\beta/2})$。

最后看此张量在 $e_A$ 架的分量，都是 $t^{p_A-p_B}$、$t^{p_B-p_A}$ 乘固定系数之和，另在对角上有 $2\ell\,Ep_A$。因 $|p_A-p_B|\le 2d<\beta/2$，如此有限个幂及对数的线性组合若为上述小量，只能恒为零；等幂时先合并。也得 $Ep_A=0$。这给出 (2)。证毕。

可以看出 (2) 没有强迫 $\mathcal L_E\omega=0$。这一点很重要，快方向流在全三维空间仍可能有长时间剪切，不可把它当作有界微分的紧群作用。


## 3　顶图的速度与面积标签

**定理 3.1。** 在 (1) 的真空端，若存在连续非退化、度量局部 $W^{1,1}$ 的真延拓上缘图，图下末段均在所论区域内且其竖线 $t\to0$，则某一临界集 $\{p_i=1\}$ 必有内点。更精确地，每个非空上缘开子片都在相应的横向流标号上覆盖一个含内点的集合，且该内点开集沿快方向轨道饱和后得到开临界区。局部端只要求所用图下标签留在内紧部分，且命题 2.1 及其双向流条件在其所遇临界邻带成立。若没有任何开临界区，则这种端不能承担原题的局部弱延拓。

度量及图假设只用通常的局部形式。写延拓图坐标为 $(a,x)$，$a=f(x)$ 为未来上缘，$f$ Lipschitz，$\partial_a$ 一致未来类时，有统一宽窄锥。下方一层在原时空，物理与图在内侧是光滑坐标。只在内紧小底盘作论证。由单调性和紧性，竖线上 $t\downarrow0$ 一致。故各小 $t$ 片在图上是 $a=a_t(x)$，$a_t\to f$ 一致且斜率一致有界，因它们类空。其在 $S$ 的物理标签记为 $Y(t,x)$，每个固定 $t$ 给单射光滑局部微分同胚。

### 3.2　任何底盘最终一致进入临界带

置 $N=-\partial_t$，竖直单位类时速度 $U=\dot a\partial_a=H(N+v)$，$H=-g(U,N)$，$h(v,v)=1-H^{-2}$。点表示未来固有时 $s$ 的导数，$\dot a$ 有固定正上下界。沿几乎所有竖线，加速度 $A=\nabla_U U$ 按本征长度有 $\int |A|\,ds<\infty$，因图内系数及逆系数有界且一阶导数可积。置
\[
               \tau=-\log t,\qquad Z=tH,\qquad p_*=\max_i p_i .
\]
和 [R3-L §§7、11](R3-L.md) 的无漂移量相同，直接微分得
\[
  \frac{d\log Z}{d\tau}
    =-1+h(Pv,v)-\frac{t\,g(N,A)}{H^2},
     \qquad
 \int \frac{t|g(N,A)|}{H^2}d\tau\le\int |A|ds .                     \tag{6}
\]
末估计由 $A\perp U$ 及 $d\tau/ds=H/t$。因为 $h(Pv,v)\le p_*+Ct^\alpha\le1+Ct^\alpha$，故 $Z$ 有有限极限，允许零。由图时空体积密度 $J=\sqrt{|\det g_{\rm ext}|}$，在片上有
\[
       Y(t,\cdot)^*\frac{dV_{h(t)}}t
                    =\frac{J(a_t(x),x)\dot a}{Z}\,dx .               \tag{7}
\]
右式按正密度取值。左侧总量一致有界，因 $Y$ 单射且标签域内紧，$dV_h/t=(1+O(t^\alpha))|\mu|$。Fatou 立即排除正测度竖线上的零极限。因而几乎处处
\[
         0<Z(0,x)<\infty,\qquad
                  \int^\infty(1-p_*(Y(t,x)))\,d\tau<\infty.          \tag{8}
\]

对任意 $\nu>0$，充分小 $t$ 后底盘上不可能有 $p_*(Y(t,x))\le1-\nu$ 的点。否则由紧性及连续性，有一固定标签距离之内均 $p_*\le1-\nu/2$，在此因果线的背景坐标速度 $\le C t^{-1+\nu/2}$。若当前 $t$ 足够小，整个未来剩余位移小于上述距离一半，附近非空开片上的竖线都留在非临界区，矛盾于 (8)。故 $p_*\to1$ 一致。各临界邻带不交，缩在连通小底盘后可固定某一带 $p=p_3$。

沿竖线有 $|\partial_tY|_{q_1}\le C t^{-d}$。由 (2) 及 $p_A\to0$，
\[
 |p_A(Y(t,x))|\le Ct^{1-d},\qquad 1-p(Y(t,x))\le Ct^{2-2d}          \tag{9}
\]
一致成立，第二式用 $\sum p_i^2=1$。因此 $q_t$ 在所用标签上与 $q_1$ 一致趋近，$t^{1-p}\to1$ 一致。由 $a_t$ 斜率有界及度量连续，有
\[
                  |D_xY|_{q_1}\le C .                                \tag{10}
\]
这里的 $q_1$ 是二维退化度量，只控制横向，未把三维速度或振荡混入。


### 3.3　快方向有单一符号，不发生无限次反号

由 (2)
\[
  |\mathcal L_E h|_{h}\le Ct^\kappa,\qquad
           \kappa=\min(1-2d,\alpha-2d)>0 .                          \tag{11}
\]
确实 $\mathcal L_E\omega$ 水平，$t^p|\mathcal L_E\omega|_{h_0}\lesssim t^{1-2d}$。$\mathcal L_E\omega^A$ 同样水平，余项的 Lie 导数换到 $e_i$ 架仅损失 $t^{-2d}$。所有指数沿 $E$ 守恒。对实际竖线，有
\[
 \frac d{ds} g(U,E)=\tfrac12(\mathcal L_E h)(Hv,Hv)+g(A,E).
\]
在 (8) 的好线上，$|g(U,E)|\lesssim Ht^p\lesssim C(x)$，第一项按 $ds=|dt|/H$ 可积，第二项用 $|A|\sqrt{h(E,E)+g(U,E)^2}$ 同样可积，故 $g(U,E)$ 有极限。把 $v$ 在 $e_i$ 架中的分量记为 $v^i$。由 (6)、(8) 和 $p-p_A$ 有固定正下界，
\[
      \int^\infty\big((v^1)^2+(v^2)^2+H^{-2}\big)d\tau<\infty.
\]
又 $g(U,E)=Z t^{p-1}(v^3+O(t^\alpha))$，故 $v^3$ 逐条有极限，沿子列其绝对值趋 1。因此几乎处处
\[
      v^3\to\sigma(x)\in\{-1,1\},\qquad v^A\to0.                    \tag{12}
\]
不同标号的符号不必相同。

### 3.4　提升到一个固定横向盘

取连通小底盘及充分小 $t_1$。设 $\varphi_\lambda$ 为 $E$ 的完整流。在 $Y(t_1,x_0)$ 过一小横盘 $S_0$，置
\[
      \mathscr F(\lambda,z)=\varphi_\lambda(z),\qquad
                           \lambda\in\mathbb R,\quad z\in S_0 .
\]
这是局部微分同胚，允许任意多重覆盖。过临界紧带的中心，可一致选取标号盘大小及 $q_1$ 在盘上非退化的上下界。由 (2)，
\[
 \mathscr F^*q_1=q_1|_{S_0},\qquad
 \mathscr F^*(\iota_E\mu)=(\iota_E\mu)|_{S_0}=:\Omega_0,\qquad
 \mathscr F^*p_i=p_i|_{S_0}.
\]
这里把右侧形式从 $S_0$ 拉回。又有
\[
       \mathscr F^*\omega=d\lambda+A_\lambda(z),\qquad
                     |A_\lambda|\le C(1+|\lambda|).
\]
因为 $\partial_\lambda A_\lambda$ 是水平有界一形式 $\mathcal L_E\omega$ 的拉回，横向度量守恒使其范数有界。

于是可在某个统一小参数域 $(0,t_1]\times D$ 上提升
\[
              Y(t,x)=\mathscr F(\lambda(t,x),z(t,x)).
\]
先从 $(t_1,x_0)$ 沿底盘线段再沿竖线提升。由 (10) 和 $|\partial_tY|_{q_1}\le Ct^{-d}$，$\operatorname{diam}D,t_1$ 足够小时，$z$ 始终留在固定盘内部。对每段 $t>0$ 的紧路径，
$|\lambda'|\le |\omega(Y')|+C(1+|\lambda|)|z'|$，故 Gronwall 排除有限参数走失。逐段局部逆支给连续依赖和光滑性。特别
\[
  |D_x z|\le C,\qquad |\partial_t z|\le Ct^{-d},\qquad
               z(t,\cdot)\to z_*:D\to S_0
\]
一致，$z_*$ Lipschitz 且整个像落在 $p|_{S_0}=1$ 中。这一步不需要任何全局轨道商空间是 Hausdorff 的假设。


### 3.5　有向横截面积不会被卷皱消去

取 $dV_g$ 为带定向四体积，令 $\iota_N dV_g$ 在物理片上给与 $\mu$ 同向的 $dV_h$。若 $V_i=\partial_{x^i}+(a_t)_i\partial_a$ 是片上切向量，则
\[
 \begin{split}
 (Y^*\iota_v dV_h)_{ij}
   &=H^{-1}\,dV_g(N,U,V_i,V_j)\\
   &=-dV_g\big(g^{-1}(da-D_xa_t),\,\partial_a,\,
                                      \partial_{x^i},\partial_{x^j}\big).
 \end{split}                                                        \tag{13}
\]
这里 $N=\nabla t$，$dt=-(H/\dot a)(da-D_xa_t)$。体积形式按图中实际定向处理。右侧在 $D$ 弱星 $L^\infty$ 收敛到代入上图点及 $D f$ 的二形式 $B_f$，因为它关于 $D_xa_t$ 仅线性，系数一致收敛。

左侧由 (9)、(12)
\[
       Y^*\iota_v dV_h-\sigma(x)\,z(t,\cdot)^*\Omega_0
                         \longrightarrow0 \quad\text{于 }L^1(D).    \tag{14}
\]
的确，$\iota_{e_3}dV_h=t^{1-p}(1+O(t^\alpha))\iota_E\mu$，另外两项的片切向量代入值一致有界，因为 $V_i$ 的物理片长一致有界。用逐点收敛及支配收敛即可。$z(t,\cdot)$ 等 Lipschitz 一致收敛，故两个空间导数的二阶子式弱星连续，给出
\[
                           z_*^*\Omega_0=\sigma B_f                 \tag{15}
\]
几乎处处。可测符号 $\sigma$ 固定，故可直接吸收进 $L^1$ 测试函数。

最后可从最初就把图竖直方向选到使 $B_f$ 在每个所需的中心小盘中非零于正测度集。在指定非空开片取上图可微点，过该点选一严格类时方向，使之不平行于切超平面的 Lorentz 法向。作常线性换坐标，保持上图有统一 Lipschitz 表示。可在原竖线方向附近任意小地改选。该点式 (13) 的右侧极限代数表达不为零；若它在某个中心盘几乎处处为零，将 $f$ 在该点放大到切平面，弱星收敛及系数连续使同一代数表达为零，矛盾。故 (15) 强迫 $z_*$ 在一些可微点有秩二。在任一这样的点限制到一张秩二方向平面，用可微近似和小圆周的度数，知 $z_*(D)$ 含二维开盘。由 $\mathscr F$ 饱和该开盘，得到开临界区，证定理 3.1。

没有从正测度推断内点。这里需要先取得真正的横向 Lipschitz 极限，并用有向面积排除秩下降。单纯估计片上的无向面积，或者只知道 $\mu(K)>0$，都不足以完成此步。


## 4　开临界区强迫原时空内部的真实局部对称

上节还没有排除“整个开区都快到临界，而真空的两种自由度仍可无对称传播”这一可能性。下面对此作独立检验。

**定理 4.1。** 若 (1) 在各固定有限阶空间导数及 $t\partial_t$ 导数下成立，幂余量 $\alpha>0$ 统一，常数可依阶数，在某非空开区 $p=1$，且其 $E$ 轨道满足命题 2.1 的紧区假设，则在该开区内部充分晚处，存在非零光滑局部 Killing 场。实际构造出的场就是同步坐标中与 $t$ 无关的 $E$。该定理本身不假设任何延拓，也不要求 $E$ 的轨道是圆周。

### 4.2　展开坐标及剩余项

由 (2)，开临界区沿 $E$ 饱和。取 §3.4 的横盘 $S_0$ 闭包在开临界区内，提升 $\mathbb R\times S_0$，本节以 $x$ 代替流时间 $\lambda$，$z^A$ 为横向坐标。于是 $E=\partial_x$，横向参考度量为固定 $q_0(z)$。精确地写
\[
 \begin{split}
  h&=q_{AB}\,dz^A dz^B+l^2(dx+A_A dz^A)^2,\qquad l=t e^\phi,\\
          D&=t\partial_t,\qquad T=\partial_x,\qquad
          H_A=\partial_A-A_A T,\qquad n=l^{-1}T,\\
  U_A{}^B&=\tfrac12 q^{BC}Dq_{AC},\qquad V=D\phi,\qquad
                                   w_A=\tfrac l2 D A_A.
 \end{split}                                                         \tag{16}
\]
这些 $U,V,n,A$ 为本节空间分解中的对象，和 §3 的观察者及竖线记号无关。将 $O_b(t^\nu)$ 定义为用任意固定有限阶 $D,T,\partial_z$ 求导后在固定横盘内仍为 $C t^\nu(1+|x|)^m$，常数及多项式次数可随阶数变化。允许缩小固定横盘。由 (1) 有
\[
    q-q_0,\ \phi,\ U,\ V,\ w=O_b(t^\gamma),\qquad
                    A=O_b(t^{-1+\gamma}),                           \tag{17}
\]
可取任意 $0<\gamma<\min(1/2,\alpha)$，$q,q^{-1},e^{\pm\phi}$ 零阶一致有界。这里 $A$ 允许发散，不能直接忽略。

核对提升后的界。$D\varphi_x$ 在整个饱和紧区上至多线性增长，由 (2) 及 $\mathcal L_E\omega$ 水平有界即得。流的高阶导数用变分方程和这个线性传播上界逐阶积分，至多多项式增长。也可将紧区嵌在欧氏空间，沿流作空间协变变分；最高阶变分满足同一线性化流方程，源项是低阶变分的有限乘积。所有导数阶都有界系数。余标架 $\omega^A$ 拉回只含 $dz$ 且与 $q_0$ 适配，$\omega$ 拉回为 $dx+\beta_A(x,z)dz^A$，$\beta$ 至多线性。取 Schur 补即得 (17)，$A-\beta$ 的首个界为 $O_b(t^{-1+\gamma})$。正定及逆的零阶界由余标架的二维正交性给出，不随 $\beta$ 增长。

### 4.3　分块 Ricci 方程

在空间片上用横向 Levi-Civita 公式
\[
   \widehat\Gamma_{AB}^C
      =\tfrac12 q^{CD}(H_A q_{BD}+H_B q_{AD}-H_D q_{AB})
\]
定义 $\widehat\nabla$。记
\[
 \begin{split}
  a_A&=\partial_x A_A-H_A\phi,\qquad
  \chi_{AB}=(2l)^{-1}\partial_x q_{AB},\\
  \Omega_{AB}&=\tfrac l2(H_A A_B-H_B A_A),\qquad
 B_{AB}=\chi_{AB}+\Omega_{AB},\qquad \theta=\operatorname{tr}_q B .
 \end{split}
\]
有 $[n,H_A]=-a_A n,\ [H_A,H_B]=-2\Omega_{AB}n$。Koszul 公式给
\[
 \begin{split}
 \nabla_n n=a^A H_A,\qquad &\nabla_{H_A}n=B_A{}^CH_C,\\
 \nabla_n H_A=B_A{}^C H_C-a_A n,\qquad
                &\nabla_{H_A}H_B=\widehat\Gamma_{AB}^CH_C-B_{AB}n .
 \end{split}                                                         \tag{18}
\]
因而
\[
 {\rm Ric}_h(H_A,n)
     = \widehat\nabla^C B_{AC}-H_A\theta+2\Omega^C{}_A a_C .         \tag{19}
\]
横向 Ricci 中含快方向二阶导数的项是 $-n\chi_{AB}$。更精确地，将下面等式对 $A,B$ 对称化即可，
\[
 \begin{split}
 {\rm Ric}_h(H_A,H_B)
   ={}&\widehat R_{AB}-n B_{AB}
       +\widehat\nabla_A a_B-a_Aa_B-\theta B_{AB}\\
      &+B_A{}^CB_{BC}+B_{CB} B_A{}^C+2\Omega_{CA} B_B{}^C .
 \end{split}                                                         \tag{20}
\]
$\widehat R$ 表示用 $\widehat\Gamma$ 及 $H_A$ 代入坐标 Ricci 公式的项。可直接从 (18) 取曲率，$[H_C,H_A]$ 项已单列。

矩阵 $P$ 在 $(H_A,n)$ 上的两对角块为 $U,1+V$，混合块为 $w$。由 $[D,H_A]=-2w_A n,\ [D,n]=-(1+V)n$，空间演化式给
\[
 \begin{split}
 D w_A+(1+2V+\operatorname{tr}U) w_A-2U_A{}^B w_B
                         &=-t^2 {\rm Ric}_h(H_A,n),\\
 D U_A{}^B+(\operatorname{tr}U+V)U_A{}^B+2w_A w^B
                         &=-t^2 q^{BC}{\rm Ric}_h(H_A,H_C).
 \end{split}                                                         \tag{21}
\]
时间 Ricci 方程为
\[
 D(V+\operatorname{tr}U)+V-\operatorname{tr}U+
                 V^2+\operatorname{tr}(U^2)+2|w|_q^2=0.              \tag{22}
\]
这里使用 $D\operatorname{tr}P-\operatorname{tr}P+\operatorname{tr}P^2=0$。


### 4.4　首先排掉发散的水平连接

仍保留 $q-q_0,\phi=O_b(t^\gamma)$。若对 $\gamma\le b\le1$ 暂有
\[
                A=O_b(t^{-1+b}),\qquad w=O_b(t^b)
\]
（大 $O_b$ 下标仅指上面的导数约定，并非指数参数），则
\[
 \begin{split}
 \chi=O_b(t^{-1+\gamma}),\quad
 \Omega=O_b(t^{-1+2b}),\quad a=O_b(t^{-1+b}),\qquad
 \widehat\Gamma=O_b(t^{-1+b}).
 \end{split}
\]
确实 $H_A$ 至多损失 $t^{-1+b}$。由 (19) 及 (21) 第一式立即得
\[
                 (D+1) w=O_b(t^{b+\gamma}).
\]
$t w\to0$，故 $w=O_b(t^{b+\gamma})$，再由 $D A=2l^{-1}w$ 积分。若 $b+\gamma<1$ 则提升相应 $A$ 的阶，若 $b+\gamma>1$ 则 $A$ 有极限且有正幂余量。事先选 $1/\gamma$ 非整数即可避开等号。有限次后 $A=O_b(1),\ w=O_b(t)$，令 $b=1$ 再做一次得到
\[
                   w=O_b(t^{1+\gamma}),\qquad
                   A=A_0(x,z)+O_b(t^\gamma).                         \tag{23}
\]
空间高阶导数可逐一沿固定参数积分，同样有极限；$D$ 导数由等式直接给出。

由真空动量约束 $\operatorname{div}_h P=d\operatorname{tr}P$ 的水平分量，
\[
  n w_A + (1+V)a_A-U_A{}^C a_C
      +\widehat\nabla^C U_{AC}
      +\theta w_A-2\Omega_A{}^C w_C
                     =H_A(\operatorname{tr}U+V).                    \tag{24}
\]
用 (23) 见 $a_A=O_b(t^\gamma)$，故 $\partial_x A_0=0$。这一步利用了约束，不能从 $q_0$ 的不变性擅自断言轴向一形式已不变。至此 $q_0,A_0$ 全部只依赖 $z$。

### 4.5　光滑真空中所有快方向导数超多项式衰减

在以下论证只需要证明 $Tq,T\phi,TA$ 的余量任意高阶。直接对 (19)–(22) 求 $T$ 更简洁。先说明主部。若 $q-q_0,\phi,A-A_0=O_b(t^\gamma)$，则
\[
             (D^2-T^2)q=\mathfrak F,                                \tag{25}
\]
其中除去 $O_b(t^2)$ 项，右边是至少二阶的小量。具体将 (21) 第二式乘 $2q$，$2t^2 n\chi=e^{-2\phi}(T^2q-T\phi\,Tq)$，其于 $T^2q$ 外的项含小量。$\operatorname{tr}U,V,\chi$ 的原二次项各在相应的 $t$ 权下为小量的乘积。$\Omega=O_b(t)$，故 $n\Omega=O_b(1)$，横向连接及 $a$ 项也为 $O_b(1)$，都再乘 $t^2$。这一结构在空间导数下不改变。

若 $Tq,T\phi,TA=O_b(t^\nu)$，$\nu\ge\gamma$，则由 (25)
\[
                 (D^2-T^2)Tq=O_b(t^{\nu+\gamma}).
\]
这里 $T q_0=T A_0=0$，所有裸露系数都由 (16)–(20) 给出，$[T,H_A]=-(T A_A)T$，故对带 $t^2$ 的项求 $T$ 也不会漏掉不衰减的系数项。置 $\tau=-\log t$，算子为 $\partial_\tau^2-\partial_x^2$。有以下初等末端估计。若 $u$ 及其一阶导数至少按正幂时间衰减且允许 $x$ 的多项式增长，$(\partial_\tau^2-\partial_x^2)u=f=O_b(t^\lambda)$，$\lambda>0$，则 $u=O_b(t^\lambda)$。因为
\[
       u(\tau,x)=\tfrac12\int_\tau^\infty
              \int_{x-(s-\tau)}^{x+(s-\tau)} f(s,y)\,dy\,ds.
\]
从有限末时公式取极限即可，指数衰减压住所有多项式。这里正用到了 $x$ 沿流有整个实轴，不需要光滑闭轨谱分解。于是 $Tq=O_b(t^{\nu+\gamma})$。

接着对 (22) 求 $T$，$TU$ 已升级，得 $(D+1)TV=O_b(t^{\nu+\gamma})$，故 $T\phi$ 也升级。最后用 (19)、(21) 第一式，得到
\[
                     (D+1)Tw=O_b(t^{1+\nu+\gamma}).
\]
核对此处的一个额外 $t$。$\chi=(2l)^{-1}Tq$，故 $T\chi=O_b(t^{-1+\nu+\gamma})$，$\widehat\nabla$ 的系数求 $T$ 至多为 $O_b(t^\nu)$，乘未求导 $\chi=O_b(t^{-1+\gamma})$。$H_A$ 的交换子给同样的界。$\Omega$ 项本有一个正 $t$ 幂。左侧 $V,U$ 的混合项使用 $Tw=O_b(t^{1+\nu})$，由 $w=\frac l2 DA$ 即已成立。积分两次并用 $T A_0=0$，即 $TA=O_b(t^{\nu+\gamma})$。反复这三步给出
\[
         Tq,\quad T\phi,\quad TA =O_b(t^m)\qquad\text{任意 }m>0.   \tag{26}
\]
特别 $\pi_E=\mathcal L_E g$ 在原饱和带的同步坐标中连同任意阶导数均有此界。原标签中的一致性可在每个饱和轨道点重新取相同半径的局部流盒，以 $x=0$ 作中心。上面所有在横盘内使用的系数和多项式增长常数在紧区统一。


### 4.6　消去所有平坦余项的能量论证

形式渐近式到所有阶不足以推出 Killing。以下只解原时空上的**线性向量波**，无需假定同步规下直接控制 Einstein 系统的双曲性。

在流提升中固定充分小的 $t_*>0$ 及小横盘，取 $0<t\le t_*$ 的收缩空间域
\[
 {\cal D}_t=\left\{|z-z_c|<R+C(t_*-t),\
                   |x|<1+C\log(t_*/t)\right\}.                      \tag{27}
\]
能量从较小 $t$ 向较大 $t$ 估计。由 (16)、(23) 有因果速度 $|dz/dt|\le C_1,\ |dx/dt|\le C_1/t$。后者因在 (27) 上 $|x|=O(1+|\log t|)$，$t^\gamma$ 乘任意固定多项式仍趋零，$A$ 一致有界。先按主部选大常数 $C$，再取 $t_*$ 小，速度界在各侧边都严格小于收缩速度，横盘有余量。因此 (27) 向较大时间无能量流入。以 $g_+=dt^2+h$ 定正定范数，满足
\[
        |\nabla\partial_t|_+\le C/t,\qquad
                         |{\rm Rm}_g|_+\le C/t^2.                    \tag{28}
\]
用 $\partial_t,t^{-1}\partial_x,\partial_{z^A}$ 标架，度量、正定比较及逆矩阵有界，标架下一阶导数及括号系数为 $O(t^{-1})$，再求一次导数为 $O(t^{-2})$，由 (16)、(17)、(23) 即得。

取 $b\downarrow0$，在 $[b,t_*]$ 令 $K_b$ 解 $\Box_g K_b=0$，在 $t=b$ 取 $K_b=E,\ \partial_tK_b=\partial_tE=0$。只在依赖域内解线性波；可在每个固定 $b$ 时把紧盒外同步空间度量光滑过渡成标准欧氏度量，初值光滑截断，有限传播保证 (27) 内不改变。记 $\pi_b=\mathcal L_{K_b}g$。因真空，约化散度为
\[
  \nabla^\mu(\pi_b)_{\mu\nu}
        -\tfrac12\nabla_\nu\operatorname{tr}\pi_b
        =(\Box_g K_b)_\nu=0 .
\]
对 $\operatorname{Ric}=0$ 取 Lie 导数，得 $\Box_g\pi_b={\rm Rm}_g*\pi_b$，星号为固定线性收缩。初片上 $\pi_b=\pi_E$，切向一阶导数也相同，时间导数差只涉及 $\partial_t^2(K_b-E)$，由波方程等于 $\Box_g E$ 的相应分量（同步规无混合二阶时间项）。后者由 $\pi_E$ 的约化散度给出。因此 (26) 使
\[
                  |\pi_b|_++|\nabla\pi_b|_+\le C_m b^m
                   \quad (t=b,\ m>0) .                              \tag{29}
\]
所有换架损失固定个 $b$ 的负幂都可以吸收。


在 $\mathcal D_t$ 上取
\[
 {\cal E}(t)=\int_{{\cal D}_t}
           (|\nabla\pi_b|_+^2+t^{-2}|\pi_b|_+^2)dV_h .
\]
由 (28) 得
\[
                 {\cal E}(t)\le(t/b)^C{\cal E}(b).
\]
为明确不需要真空曲率导数，采用波应力
\[
  T_{\mu\nu}=\langle\nabla_\mu\pi_b,\nabla_\nu\pi_b\rangle_+
   -\tfrac12g_{\mu\nu}
         (g^{\alpha\beta}\langle\nabla_\alpha\pi_b,\nabla_\beta\pi_b\rangle_+
              +t^{-2}|\pi_b|_+^2).
\]
与 $\partial_t$ 收缩作能量流。正定束度量的导数至多损失 $C/t$，交换二阶协变导数和原波方程都只出现 $O(t^{-2})|\pi_b|_+$，由包含 $t^{-2}|\pi_b|_+^2$ 的能量吸收。散度绝对值被 $C/t$ 乘能量密度控制。侧面严格向内收缩，无正输入，积分即得。

初片体积至多 $Cb(1+|\log b|)$，故由 (29) 在整个 $[b,t_*]$ 上 $\mathcal E$ 比任意固定次幂 $b^m$ 更小。在 (27) 的固定内直柱上，这也给 $\pi_b$ 及一阶坐标导数以固定坐标 Lebesgue 测量的逐时 $L^2$ 任意幂小，因前述换架和逆密度均只损失有限幂。用同步恒等式
\[
 \partial_t K_b^t=-\tfrac12(\pi_b)_{tt},\qquad
 \partial_t K_b^i=h^{ij}\big((\pi_b)_{tj}+\partial_j K_b^t\big)
\]
先积第一式和其空间一阶导数，再积第二式，$\|h^{-1}\|\lesssim b^{-2}$ 仍无妨。得到 $K_b\to E$ 在内直柱上局部 $L^2$，$\pi_b\to0$。分布取极限得 $\mathcal L_Eg=0$，因光滑即处处成立。通过局部微分同胚送回原时空就给开集内的真 Killing。证定理 4.1。


## 5　不用任何渐近展开的快轴真空刚性

下面尝试把临界区选作真正无对称的反例背景。设只有轴向长度与 $t$ 同阶，两横向长度与 1 同阶。允许快方向上传播无穷次数的波，既不假定横向度量收敛，也不先假定水平连接有界，或刻画任何 $t=0$ 几何。

**定理 5.1。** 同步真空 $-dt^2+h(t)$ 的空间标签 $S$ 紧。设有固定光滑非零向量场 $X$，在局部流坐标 $x,z^1,z^2$ 中 $X=\partial_x$。假设 $h(t)$ 在
\[
                    t^{-1}\partial_x,\ \partial_{z^1},\ \partial_{z^2}
\]
架中的矩阵一致上下正定有界，矩阵各固定有限阶 $D=t\partial_t,\partial_x,\partial_z$ 混合导数一致有界。这是一个固定空间标签的假设，不是物理正交空间导数有界。则对某个光滑正函数 $l_0(y)$，$\ E=l_0^{-1}X$ 在充分靠近 $t=0$ 的同步端为非零 Killing。局部版本可把 $S$ 换成开区域，若流在其中双向完整，区域闭包在统一估计的紧区内，且以下流量积分有限，结论在任一内部点邻域成立。取全紧 $S$ 时流量条件自动成立。

此定理不要求有弱延拓。其结论直接使这类反例只能发生在有局部真对称的发展里。以下先给全紧情形。导数估计均只论每个固定阶，因现在只在固定有限流盒中求导，用 $O_*(\cdot)$ 表示相应一致估计。

### 5.2　耗散及平移极限

仍写 (16)，只是现在 $X=\partial_x$，$q$ 与 $e^\phi$ 及其逆仅知有界。Schur 补给
\[
 q,q^{-1},\phi,\ U,V,w,\ t A=O_*(1).
\]
由 (22)，逐标签有**精确**恒等式
\[
 D\left(V+\operatorname{tr}U+\phi-\log\sqrt{\det q}\right)
       =-V^2-\operatorname{tr}(U^2)-2|w|^2.                         \tag{30}
\]
故这些平方按 $\tau=-\log t$ 有有限积分，且总量一致有界。由一致导数界，$U,V,w\to0$ 一致，并连同各固定阶导数趋零。详细地，对固定标签用时间一致连续性和有限积分得趋零，空间等连续和紧性给一致趋零，更高阶可对时间平移族在固定内盒作光滑紧性。$\partial_\tau(t A)=-t A-2e^{-\phi}w$，所以 $t A$ 也有同样的消失性。

取一列时间平移子列，$\phi,q$ 在所有流盒内趋于稳态极限 $\phi_\infty,q_\infty$。在换流盒 $x'=x+b(z),\ z'=z'(z)$ 时，$\phi$ 为标量，$q$ 为二维商丛度量；极限有同样的转换律。考察此列的空间竖直 Ricci。由 $t^2{\rm Ric}^{\sharp}_h=-DP+(1-\operatorname{tr}P)P$ 以及 (16) 的移动标架式，$t^2{\rm Ric}_h(n,n)\to0$。另一方面
\[
 t^2{\rm Ric}_h(n,n)
       =-S\,\operatorname{tr}W-\operatorname{tr}(W^2)+o(1),
 \qquad S=e^{-\phi}\partial_x,\qquad W=\tfrac12(T q)q^{-1}e^{-\phi}.
                                                                    \tag{31}
\]
为避免歧义，此处及后文 $S$ 作导数时专指快方向算子，空间标签域仍称标签域。由 (18) 或 (4)，$\chi_A{}^B=t^{-1} W_A{}^B$，而 $t\Omega,\ ta,\ t\widehat\Gamma\to0$ 及相应导数趋零，故 (31)。沿完整的 $S_\infty=e^{-\phi_\infty}X$ 轨道，极限满足
$S_\infty\operatorname{tr}W_\infty=-\operatorname{tr}(W_\infty^2)\le-(\operatorname{tr}W_\infty)^2/2$，迫使 $W_\infty=0$。全列任意平移极限同理，故 $W\to0$ 一致。特别任何上述 $q_\infty$ 都给出 $X$ 保持的横向度量，取一个固定。用其二维面积形式与任意 $\omega(X)=1$ 的一形式楔积得正密度 $\mu_0$，则
\[
                              {\rm div}_{\mu_0}X=0 .                  \tag{32}
\]
如有定向问题均用密度。这里只需一个平移极限，并未偷用渐近度量的唯一性。


### 5.3　先用近似对称的扭转量恢复正确尺度

$A$ 暂时只知 $o(t^{-1})$，按 (19) 的绝对值估计尚不足以推出幂余量。改取局部的两个坐标向量 $Y_A=\partial_{z^A}$，定义
\[
       \mathcal T_A=\iota_{Y_2}\iota_{Y_1}*dY_A^\flat .
\]
这是通常双 Killing 扭转标量的表达式，但此处 $Y_A$ 完全不要求 Killing。主张
\[
             \partial_t\mathcal T_A=O_*(t^{-1}),\qquad
                     \mathcal T_A=O_*(1+|\log t|).                  \tag{33}
\]

确实，在 $\partial_t,t^{-1}\partial_x,\partial_z$ 架中，$g,g^{-1}$ 的矩阵及约定的所有导数一致有界。联络系数、$dY_A^\flat$ 至多 $O_*(1/t)$；$\mathcal L_{Y_B}g$ 为 $O_*(1)$，$\mathcal L_{Y_B}(*dY_A^\flat)$ 为 $O_*(1/t)$，因这些坐标向量束与所用架可交换。置 $\pi_A=\mathcal L_{Y_A}g$，Maxwell 散度恒等式在真空中给
\[
           \nabla^\mu(dY_A^\flat)_{\mu\nu}
              =\nabla^\mu(\pi_A)_{\mu\nu}-\nabla_\nu\operatorname{tr}\pi_A .
\]
一般时右侧还需 Ricci 修正。故 $d*dY_A^\flat=O_*(1/t)$，避免了两个快导数造成的 $t^{-2}$ 损失。用 Cartan 公式
\[
 d\mathcal T_A=
  \mathcal L_{Y_2}\iota_{Y_1}*dY_A^\flat
   -\iota_{Y_2}\mathcal L_{Y_1}*dY_A^\flat
   +\iota_{Y_2}\iota_{Y_1}d*dY_A^\flat
\]
即得第一式，积分及 $D$ 导数给第二式。

现在把同一 $h$ 换作另一 Schur 分解
\[
 h=L^2 dx^2+M_{AB}(dz^A+C^A dx)(dz^B+C^B dx),\qquad
    M,M^{-1}, L/t,t/L,\ C/t=O_*(1).
\]
因为 $Y_A^\flat=M_{AB}(dz^B+C^Bdx)$，与两个 $Y$ 的对偶一形式作外积后只保留 $dC^B\wedge dx$ 中的时间部分，故差统一定向符号
\[
       \mathcal T_A=\pm\frac{\sqrt{\det M}}{L}M_{AB}\partial_t C^B .
\]
由 (33)，$\partial_t C=O_*(t(1+|\log t|))$。$C$ 及其空间导数极限均为零，故积分给 $C=O_*(t^2(1+|\log t|))$。变回 (16)，$l^2 A_A=M_{AB} C^B$，于是
\[
              A=O_*(1+|\log t|),\qquad
              w=O_*(t(1+|\log t|)).                                \tag{34}
\]
这项估计不使用 (30) 的趋零速率。


### 5.4　快方向矩阵波的绝对通量

记 $u=\operatorname{tr}U,\ y=\operatorname{tr}W$（本小节 $y$ 是标量）。由 (20)、(21)、(34)，有
\[
 \begin{split}
 D U-SW &= -(u+V)U+y W+F,\qquad F=O_*(t^{3/2}),\\
 D W-SU &= -V W+2[U,W].
 \end{split}                                                        \tag{35}
\]
第二式直接由 $U=(Dq)q^{-1}/2,\ W=(Sq)q^{-1}/2$ 及 $[D,S]=-V S$。第一式中，$t^2 n\chi=(SW+2W^2)q$，额外的 $2W^2 q$ 与 (20) 两个 $\chi^2$ 项抵消，$\theta\chi$ 给 $yW$。其余横向项、$n\Omega$、混合 $w$ 项均为 $O_*(t^2(1+|\log t|)^m)$，稍降幂得所写共同余量。对固定任意阶导数都可用同一个 $3/2$。在过渡流盒 $x'=x+b(z),\ z'=z'(z)$，矩阵按相似变换，转换矩阵沿 $X$ 不变。

先取二维面积比 $R=\sqrt{\det q/\det q_\infty}$。$DR=uR,\ SR=yR$，取 (35) 第一式迹得
\[
           (D^2-S^2)R=-V DR+R\,\operatorname{tr}F .
\]
对 $Z_\pm=(D\pm S)R$ 于是有
\[
                 (D\mp S) Z_\pm=-V Z_\pm+O(t^{3/2}).
\]
已知 $Z_\pm\to0$。即使 $V$ 不绝对可积，乘 $e^\phi$ 也有精确消项
\[
             D(e^\phi |Z_\pm|)\mp X(|Z_\pm|)
                           =O(t^{3/2})                              \tag{36}
\]
在弱意义成立。取绝对值用 Lipschitz 链式法则即可。由 (32) 空间积分，再从 $t=0$ 积分得
\[
                  \int (|u|+|y|)\,d\mu_0\lesssim t^{3/2}.
\]
现在考察 $B_\pm=U\pm W$ 及其范数 $|B_\pm|=\sqrt{\operatorname{tr}(B_\pm^2)}$。这些矩阵关于当前 $q$ 自伴，范数与固定背景范数一致可比。因 $\operatorname{tr}(B_\pm[U,W])=0$，有
\[
 \left|D(e^\phi |B_\pm|)\mp X(|B_\pm|)\right|
       \le C\left(|u|\,|U|+|y|\,|W|+t^{3/2}\right).                  \tag{37}
\]
在非零处按矩阵迹微分，没有额外的度量导数；零处照样可用标量链式法则。$U,W$ 有界且趋零，故再次积分得
\[
                    \int (|U|+|W|)\,d\mu_0\lesssim t^{3/2}.         \tag{38}
\]
这里仅用 $X$ 完整流和不变有限密度，若在开饱和域上作积分，换元 $\varphi_s$ 保此域及密度，不需要假定边界光滑或强加人为边界条件。

### 5.5　改进为幂余量，回到定理 4.1

从 (38) 及各空间高阶导数有界，内紧区域上 $U,W$ 的任意固定有限阶空间导数均为 $O(t^\gamma)$，例如统一取 $\gamma=1/2$。可在固定坐标球上以高阶消失矩的卷积核取尺度 $t^\theta$；当前导数阶 $m$ 的低频项 $\lesssim t^{3/2-(m+3)\theta}$，余项取足够高阶 $\lesssim t^{N\theta}$，先缩 $\theta$ 再增 $N$。$D$ 导数可由 (35) 逐阶递推，或在 $\tau$ 的固定长窗上作相同的四维插值。对 (22) 用
\[
       (D+1)V = O(t^\gamma)-V^2.
\]
因 $V\to0$ 一致，$(t V)'=O(t^\gamma)-V^2$ 自零端积分并对 $0<r\le t$ 取上确界，用小的 $\sup|V|$ 吸收二次项给 $V=O(t^\gamma)$。对任意空间导数同理，最高阶非线性只有 $2V\,\partial^m V$，其余按归纳。$D$ 导数由方程给出。于是 $q\to q_0,\ \phi\to\phi_0$，均以此正幂速率并带全部所述导数。由 $W\to0$ 知 $X$ 保持 $q_0$。

现在取 $E=e^{-\phi_0}X$。其沿轨道也完整，保持 $q_0$。选取 $E$ 的对偶一形式 $\omega$，$q_0$ 的局部正交余标架配合 $\omega$，由 (34) 及上述收敛得 (1) 的 $p_1=p_2=0,\ p_3=1$ 情形，包括任意阶余量。定理 4.1 即给真 Killing。

若在开饱和域上，前述插值需要内盘余量；固定任一流轴起点附近一张横盘，其全流像仍有统一内盘余量。事实上 $q_\infty$ 的流不变性及 §3.4 的横向提升表明，初横盘到边界的横向距离在所有 $\varphi_s$ 下统一保持。若一条短路径从饱和内盘上的点接到区域外，则反向沿 $\varphi_s$ 拉回并在横盘上提升，在短路径初段至首出时横向长度不增，故其横坐标不可能先碰到横盘边界。流参数也不能在该固定路径上先发散，由 §3.4 的线性增长界即可。故只需把初始横盘缩小一次，所有估计均可在其饱和内使用。证毕。


## 6　去掉同步时间、零平移和同步法线先验

前面的能量没有排除一个危险候选。若真实非对称扰动使同时收缩的紧方向在末段不断漂移，无法用一族无割点的同步时间法线先验跟随，是否即可维持无对称弱端？下面对有固定快线场及有界正交尺度的开端作检验。

**定理 6.1。** 取一个紧三维标签流形、固定非零光滑向量场 $X$，考虑 $\tau\in[\tau_0,\infty)$ 的光滑真空端，记 $t=e^{-\tau}$。在局部固定流坐标 $X=\partial_x,\ z^A$ 中假设

1. 在 $t^{-1}\partial_\tau,t^{-1}\partial_x,\partial_{z^A}$ 架中度量系数及所有固定有限阶 $\partial_\tau,\partial_x,\partial_z$ 导数一致有界。空间三架上的限制一致正定。
2. 从这两个快向量的度量中作去掉两横向正定方向的 Schur 补，得二维矩阵 $\gamma$。要求 $\gamma_{\tau\tau}\le-c<0$。亦即两个快方向的光速相反且有统一余量。这一条件允许原来的 $\partial_\tau$ 在四维度量里有任意有界的横向平移分量，事实上它本身可以类空。

则足够晚在端内有非零光滑局部 Killing 场。这里不假定存在任何极限、任何延拓、全局轨道商空间或 $X$ 保某一体积，也不假定 $X$ 是 Killing、轨道闭合或横向坐标能在叶空间单值化。局部版本同 §5。定理 5.1 是一项特例，保留其独立证明便于复核。

证明次序如下。先在固定流盒作误差为正幂的二维约化，再用无限时间平移极限消除横向度量的主阶辐射。此处不能引用把所有特征线视作周期线的论证。然后为两个接近闭的零一形式构造余量有界的原函数恢复 Milne 坐标，最后从奇端一侧解一段正规的同步坐标，接上 §4 的真空刚性。

### 6.2　固定流盒中的真空方程

写 $s^0=\tau,\ s^1=x$，在固定流盒分解
\[
 g=t^2\gamma_{ab}ds^a ds^b+
      Q_{AB}(dz^A+C^A_a ds^a)(dz^B+C^B_b ds^b).                     \tag{39}
\]
则 $Q,Q^{-1},\gamma,\gamma^{-1},C/t$ 均为 $O_*(1)$，此处下标仍指所有所列固定坐标导数。用 §5.3 扭转量，有
\[
   \mathcal T_A=O_*(1+\tau),\qquad
   \partial_\tau C_x-\partial_x C_\tau=O_*((1+\tau)t^2).             \tag{40}
\]
确实架中 $d*dY_A^\flat$ 仍只损失 $1/t$，故 $\partial_\tau\mathcal T_A=O_*(1)$。现在 $\mathcal T_A$ 是
\[
 \pm\frac{\sqrt{\det Q}}{t^2\sqrt{|\det\gamma|}}Q_{AB}
 \left(\partial_\tau C_x^B-\partial_x C_\tau^B
          -C_\tau^D\partial_D C_x^B+C_x^D\partial_D C_\tau^B\right),
\]
由两个水平提升 $\partial_a-C_a^A\partial_A$ 的括号或外积即得，最后两项已是 $O_*(t^2)$。

作一个只改横向标签的局部坐标变换 $z=Z(\tau,x,\zeta)$，解
\[
    \partial_\tau Z=-C_\tau(\tau,x,Z),\qquad Z(\infty,x,\zeta)=\zeta.
\]
因 $C_\tau=O_*(t)$，内盘上末端积分为收缩映射，$Z-\zeta=O_*(t)$，且变换可逆。新坐标中 $C_\tau'=0$，$C_x'=(D_\zeta Z)^{-1}(\partial_x Z+C_x(\tau,x,Z))$。由 (40) 求 $\tau$ 导数并积分得 $C_x'=O_*((1+\tau)t^2)$。新 $Q',\gamma'$ 与旧者在同名坐标上的差为 $O_*(t)$。

固定横向标签后，令
\[
       g_{\rm red}=t^2\gamma_{ab}ds^a ds^b+Q_{AB}dZ^A dZ^B,          \tag{41}
\]
其中 $Z^A$ 是虚拟平移坐标，函数 $Q,\gamma$ 只看 $\tau,x$，仍取原来未改坐标的值。则在 $t^{-1}\partial_\tau,t^{-1}\partial_x,\partial_{Z^A}$ 架有
\[
                 t^2{\rm Ric}(g_{\rm red})=O_*(t^{3/4}).           \tag{42}
\]
可在任一中心 $\tau_*$ 附近放大 $t_*^{-2} g$，新角坐标取 $\zeta=\zeta_*+t_*Z$，时间平移 $\tau=\tau_*+s$，$|s|$ 有界。在此固定球，新度量与同样放大的 (41) 在每个 $C^m$ 中差 $O((1+\tau_*)t_*)$，因横向导数多一因子 $t_*$。度量及逆有界，Ricci 误差即得。估计对中心横向标签的所有导数仍成立，由同一缩放公式对该外参数微分即可。

为全标签积分，可取固定一形式 $\omega(X)=1$，在 $\ker\omega$ 上取度量作为商丛度量 $Q$，以同一补丛取两个快向量的 Schur 补作 $\gamma$。与 (39) 中的横向向量只差有界个 $X$，故 $(Q,\gamma)$ 在各固定流盒中仅改变 $O_*(t)$，(42) 保持。以下求导 $\partial_x=X$ 作用在商丛张量上指流坐标中的 Lie 导数，过渡 $z'=z'(z)$ 与 $\tau,x$ 无关，故定义一致。$\gamma$ 的分量在标签空间为标量。


### 6.3　二加二约化的两个公式

置 $b=t^2\gamma$。矩阵 $P_a=(\partial_a Q)Q^{-1}/2$，$r=\sqrt{\det Q}$ 在任一平移坐标下计算。由 (41) 直接有
\[
 \begin{split}
   {\rm Ric}_{AB}(g_{\rm red})Q^{BC}
     &=-\frac1{r\sqrt{|\det b|}}\,
         \partial_a\big(r\sqrt{|\det b|} b^{ab}(P_b)_A{}^C\big),\\
   {\rm Ric}_{ab}(g_{\rm red})
     &= {\rm Ric}_{ab}(b)-
        (\nabla^b d\log r)_{ab}-\operatorname{tr}(P_aP_b).
 \end{split}                                                        \tag{43}
\]
记号 $b$ 作矩阵及求和指标的意义由位置分辨。两条混合 Christoffel 符号分别为 $P_a$ 和 $-\frac12 b^{ab}\partial_b Q$，代回定义即得。特别第一式的迹是 $-\Box_b r/r$。

### 6.4　平移极限中不可能有沿非闭叶逃逸的波

取任意 $\tau_j\to\infty$，将 $Q,\gamma$ 的时间平移取局部光滑子列极限。时间现遍历全实轴。对任一固定标签 $y$，沿其 $X$ 流提升整个 $x\in\mathbb R$，横向余标号由一张过 $y$ 的小横盘沿流带出。由 (42)，每个有限的 $(\tau,x)$ 盒内极限的 (41) 是精确真空，其中时间因子用 $e^{-2\tau}$，来源是平移后放大 $t_j^{-2}$ 及冻结横坐标。不同 $x$ 的横向坐标之间只通过流的微分对应，因此公式在整个提升上成立。此处没有把横向分量在无穷长提升上假设为有界。它们可以因流的 Jacobian 产生很大变化。

令
\[
        D_\pm=\partial_\tau+c_\pm X,\qquad
                    c_+\ge c>0,\quad c_-\le-c<0
\]
为 $\gamma$ 的两族零方向，$c_\pm$ 一致有界。取零坐标 $\xi,\eta$，即过各点的 $D_+,D_-$ 轨道到 $x=0$ 的相交时刻。沿任一条轨道，$x$ 单调且速度绝对值有固定下界，故均与 $x=0$ 相交。任一对从该竖线出发的两类轨道恰交于一点，交角严格非零，故 $(\xi,\eta)$ 为全平面上的光滑坐标。由 (43)，二维波方程给
\[
                         r(\tau,x)=f(\xi)+k(\eta).                   \tag{44}
\]
无论流的体积是否保持，$r>0$ 逐点成立，$r(\tau,0)=f(\tau)+k(\tau)$ 有一致上下界（在 $x=0$ 处选统一归一的横向坐标）。所有 $\xi,\eta$ 的组合都实现，故两个函数各有下界，再由对角上界知各有上界，振幅有统一界。事实上对任意 $s_1,s_2$，
$f(s_1)-f(s_2)=r(s_1,s_1)-r(s_2,s_1)$，此式按零坐标取值，右侧不超过统一常数。

沿任一零特征线取二维基度量 $b=e^{-2\tau}\gamma$ 的仿射参数 $s$，它也是 (41) 中保持 $Z^A$ 不变的零测地线。由二维 Ricci 在零向量上为零，(43) 第二式给
\[
      (\log r)_{ss}=-\operatorname{tr}(P_{\partial_s}^2),\qquad
                      (\sqrt r)_{ss}\le0 .                         \tag{45}
\]
因 $P$ 为二维自伴且迹是 $(\log r)_s$。故在固定 $\eta$ 上，$f'(\xi)$ 沿整个实轴至多由正变负一次，中间可有平段；$k'$ 同理。这不需要零线仿射完备。于是 $\int_{\mathbb R}|f'|+\int_{\mathbb R}|k'|\le C$。固定 $\tau$ 时 $\xi$ 严格随 $x$ 递减，$\eta$ 严格递增，故
\[
       \int_{\mathbb R}
         \frac{|D_+r|+|D_-r|}{c_+-c_-}(\tau,x;y)\,dx\le C .           \tag{46}
\]

这里从无穷提升返回紧空间要保留正确的密度。任取背景光滑正密度 $\mu$，用 $X$ 收缩给商丛面积密度，记当前极限 $Q$ 的面积相对比为 $r_0(\tau,y)$。令 $\varphi_x$ 为 $X$ 的流，$J_x=\varphi_x^*\mu/\mu$。将初横盘面积坐标按 $\mu$ 归一，则
\[
 r(\tau,x;y)=J_x(y)r_0(\tau,\varphi_x y),\qquad
 D_\pm r=J_x(y)
 \left[\partial_\tau r_0+c_\pm(Xr_0+({\rm div}_\mu X)r_0)\right](\tau,\varphi_x y).
\]
对 (46) 在 $|x|\le L$ 上关于初点 $\mu$ 积分。对每个固定 $x$ 作 $\varphi_x$ 换元，$J_x$ 恰好消去。故方括号两项绝对值之和的全空间积分乘 $2L$ 有与 $L$ 无关的上界，令 $L\to\infty$ 迫两项处处为零。于是每条提升上 $r$ 为常数。由 (45) 所有 $P_{\partial_s}$ 都为零，所以
\[
                        \partial_\tau Q=0,\qquad\mathcal L_X Q=0   \tag{47}
\]
在每一个平移极限中成立。开饱和域若用此步，只需有限标签体积，$\varphi_x$ 保持该域且积分中的换元仍有效。注意 (46) 对每个 $y$ 的上界统一，未先把 $X$ 当作保体积流。


## 7　导出幂率和近闭零一形式

### 7.1　可变基坐标的绝对通量

回到原 $\tau$ 轴。固定一个平移极限 $Q_\infty$，取其横向面积密度配合 $\omega(X)=1$ 给出的不变密度 $\mu_0$。记 $R$ 为 $Q$ 的面积与 $Q_\infty$ 面积之比。由 (47) 及全列紧性，$\partial_\tau Q,XQ\to0$。置
\[
 c_\pm=-b_0\pm a,\quad D_0=\partial_\tau-b_0 X,\qquad S=a X,
 \quad \kappa=D_0\log a+Xb_0 ,
\]
其中 $a$ 有固定正上下界。此处 $b_0$ 只是标量，$[D_0,S]=\kappa S$。令
\[
 U=\tfrac12(D_0 Q)Q^{-1},\quad W=\tfrac12(SQ)Q^{-1},\quad
                u=\operatorname{tr}U,\quad y=\operatorname{tr}W .
\]
用 $XQ_\infty=0$，有 $D_0R=uR,\ SR=yR$。由 (42)–(43) 的散度式
\[
 \partial_\tau(RU/a)-X\big(b_0 RU/a+R W\big)=O_*(t^{3/4}).
\]
等价地
\[
 \begin{split}
 D_0 U-S W &= (\kappa-u)U+yW+O_*(t^{3/4}),\\
 D_0 W-S U &=\kappa W+2[U,W].
 \end{split}                                                        \tag{48}
\]
从而对 $Z_\pm=(D_0\pm S)R$ 有
$(D_0\mp S)Z_\pm=\kappa Z_\pm+O_*(t^{3/4})$。故
\[
      \partial_\tau\big(|Z_\pm|/a\big)
                 -X\big((b_0/a\pm1)|Z_\pm|\big)=O(t^{3/4}).          \tag{49}
\]
对 $U\pm W$ 的矩阵范数有相同式，右边加 $O(|u|+|y|)$，由 §5.4 同一迹相消。$Z_\pm,U,W\to0$，积分两次即得
\[
             \int (|U|+|W|)\,d\mu_0\lesssim t^{3/4}.
\]
由 §5.5 的插值，$\partial_\tau Q,XQ=O_*(t^\eta)$，可取 $\eta=1/4$。于是有光滑 $Q_0$ 使
\[
        Q=Q_0+O_*(t^\eta),\qquad
             XQ_0=0,\qquad |{\rm Ric}(t^2\gamma)|_{\rm coord}
                                         =O_*(t^\eta).               \tag{50}
\]
最后一式用 (43) 的基分量，基联络系数为有界坐标量。若为开饱和区域，平移极限及 (47) 在内紧集适用，通量的极限由支配收敛即可，内紧提升的统一余量如 §5.5。

### 7.2　零联络原函数

从此在 $X$ 的流提升上运算。由 (50)，$X$ 保持固定横向度量，故流的各种固定阶导数在 $|x|\to\infty$ 至多多项式增长，见 §4.2。所有 $X,\partial_\tau$ 导数的 (50) 在整实轴 $x$ 上一致，各固定阶 $\partial_z$ 后可多一个 $x$ 多项式。取基上的两个零一形式
\[
  e_+= t m(dx-c_+d\tau),\qquad
  e_-=-t m(dx-c_-d\tau),\qquad m=\sqrt{\gamma_{xx}},
\]
则 $t^2\gamma=-e_+e_-$，乘积取对称乘积。定义二维联络 $\beta$ 由
$d e_\pm=\pm\beta\wedge e_\pm$，$d$ 只取 $\tau,x$ 方向。由固定标架界和二维曲率方程，
\[
           |\beta|\le C,\qquad
       K=\partial_\tau\beta_x-\partial_x\beta_\tau=O(t^\eta).
\]
第二式是二维曲率乘面积，(50) 直接给出。各固定阶导数也有前述界。取
\[
 \delta(\tau,x,z)=\int_\tau^\infty K(s,x,z)\,ds,\qquad
       P_\tau=\beta_\tau,\quad P_x=\beta_x+\delta .
\]
右边闭，故在流提升整半平面上可取 $P$，固定 $P(\tau_0,0,z)=0$。$P$ 及各阶导数关于 $\tau,|x|$ 至多多项式增长。令
\[
        m_+=t m e^{-P},\qquad m_-=t m e^P.
\]
则两个近闭一形式满足
\[
 \partial_\tau m_\pm+\partial_x(c_\pm m_\pm)
      =F_\pm m_\pm,\qquad F_\pm=O(t^\eta),\qquad
                        m_+m_-=t^2m^2 .                            \tag{51}
\]
其中 $F_\pm$ 为 $\delta$ 与 $c_\pm$ 乘积，差定向符号。尚不能由 $P=O(\tau+|x|)$ 单独推出每个 $m_\pm$ 衰减。


### 7.3　两个余时的乘积控制

定义
\[
   U_+(\tau,x,z)=\int_\tau^\infty c_+m_+(s,x,z)\,ds,\qquad
   U_-(\tau,x,z)=\int_\tau^\infty (-c_-)m_-(s,x,z)\,ds .
\]
有一致比较
\[
                  U_\pm\asymp m_\pm,\qquad U_+U_-\asymp t^2 .         \tag{52}
\]
下界只需 $\partial_\tau\log m_\pm$ 有界。上界考虑从同一竖线 $(s_1,x)$、$(s_2,x)$ 分别发出的正负两类特征线，$s_i\ge\tau$。它们恰交于两时刻之间一点 $(s,y)$，且 $s\ge\tau,\ |y-x|\le C(s-\tau)$，因为有一条从较早时刻向未来走。映射 $(s_1,s_2)\mapsto(s,y)$ 为到其像的微分同胚，逆由各特征线与原竖线的交点唯一给出。按 (51)，$m_\pm(dx-c_\pm d\tau)$ 沿自己的特征流作拉回，系数乘 $\exp\int F_\pm$，这是由 Cartan 公式直接得到。即使终点参数依赖起点，额外项也为零，因为该一形式消去特征方向。$\int |F_\pm|$ 一致有界，故取两一形式的外积得正密度比较
\[
   |c_+m_+|(s_1,x)\,|c_-m_-|(s_2,x)\,ds_1ds_2
       \asymp (c_+-c_-)m_+m_-(s,y)\,ds\,dy .
\]
于是
\[
     U_+U_-\lesssim\int_\tau^\infty (s-\tau)e^{-2s}\,ds\lesssim t^2.
\]
先在有限时刻矩形上积分再增大即可，不预设两积分有限。结合各自下界即得 (52)。

特别 $-C\le\partial_\tau\log U_\pm\le-c<0$，故
\[
 m_\pm(s,x,z)/m_\pm(\tau,x,z)\le C e^{-c(s-\tau)}
                           \qquad(s\ge\tau).                        \tag{53}
\]
由 (51) 沿竖线积分，
\[
 \begin{split}
  \partial_\tau U_+&=-c_+m_+,\qquad &\partial_x U_+&=m_++O(t^\eta)m_+,\\
  \partial_\tau U_-&= c_-m_-,       &\partial_x U_-&=-m_-+O(t^\eta)m_- .
 \end{split}
\]
$\partial_z$ 导数可用 (53) 的指数尾与 $\partial_z P$ 的多项式增长在原积分下逐次求出。$\partial_z$ 作用后的相对误差允许再乘 $(1+\tau+|x|)^N$，其余 $x,\tau$ 导数的相对误差仍是一致 $O(t^\eta)$，因为 $\partial_{x,\tau}\log m_\pm$ 连同这些方向导数有界。

### 7.4　取得统一 Milne 圆锥窗

置
\[
                 r=\sqrt{U_+U_-},\quad
        \xi=\tfrac12\log(U_+/U_-),\qquad \rho=-\log r .
\]
有 $r\asymp t,\ \partial_\tau\rho\ge c>0$，且沿固定 $z$ 的 $2\times2$ 变换矩阵 $\partial(\rho,\xi)/\partial(\tau,x)$ 有界，行列式有统一正下界，这是由上式与 $c_+-c_-\ge c$ 得出。对于任意充分大 $\rho$ 和任意 $x$ 可唯一解出 $\tau=\rho+O(1)$。在给定 $\rho$ 上 $\xi$ 对 $x$ 导数有正下界，故沿整实轴为满的。在 $x=0$ 处 $|\xi|\le C(1+\rho)$，故对每个固定 $C_1$，区域
\[
                    \rho\gg1,\qquad |\xi|\le C_1(1+\rho)
\]
只用到 $|x|\le C_2(1+\tau)$。变换及其逆的各固定阶导数在这些区域至多多项式增长。

按 §6.2 对实际提升度量作横向换标使 $C'_\tau=0$。需确认此前局部做法在这整个区域可用。提升从一张固定小横盘发出，流的导数增长至多多项式，故在此处 (39)–(40) 的误差允许多乘 $x$ 的多项式。与固定补丛定义之 $Q,\gamma$ 的差仍有 $O(t(1+|x|)^m)$；每个横向提升基向量仅多出 $O(1+|x|)$ 倍 $X$，Schur 补中快架归一后多出一个 $t$。求 $\partial_\tau Z$ 的末端积分始终保持 $x$ 固定，故一次缩小横盘即统一有效。

在 $(d\tau,dx)$ 的基方向上 $-dU_+dU_-$ 与 $t^2\gamma$ 差 $O(t^{2+\eta})$，而前者等于 $-dr^2+r^2d\xi^2$。新坐标中由 $z$ 变化而有的混合项，按 $dr,r d\xi,dz^A$ 记系数时至多为 $t$ 乘多项式；因每个 $m_\pm$ 可能大，应先用乘积 $m_+m_-\asymp t^2$，再计阶。由 (40)、(50) 和上述换标得，在任意固定宽度系数 $C_1$ 的区域内
\[
     g=-dr^2+r^2 d\xi^2+Q_0(z)_{AB}dz^Adz^B+\mathrm{Err},
   \qquad
    |\partial_\rho^i\partial_\xi^j\partial_z^k\mathrm{Err}|_{\rm frame}
                               \le C_{ijk} r^\lambda .              \tag{54}
\]
这里取固定 $0<\lambda<\eta$，误差按 $dr,r d\xi,dz^A$ 的系数求导。所有固定阶对应的对数损失都能用同一个幂余量吸收。此步得到的是在提升上物理局部微分同胚的真实区域，未要求全局单射。


## 8　从临界端一侧构造同步时间

### 8.1　正交测地线族

从 (54) 在略小的区域构造新的同步高斯坐标。这里不能从某张固定早片盲目发法线，初动量的微小偏差在快方向可能被任意放大。改为指定末端渐近静止的线。

以 $r$ 增加的方向为参数，取相应单位类时壳上的正 Hamilton 函数 $\mathcal H=-p_r$。置 $w=p_\xi/r$，$P_A=p_{z^A}$。由 (54)，在 $|w|+|P|\le1$ 上有
\[
 \mathcal H(r,\xi,z,w,P)
       =\sqrt{1+w^2+Q_0^{-1}(P,P)} + O_*(r^\lambda),                 \tag{55}
\]
符号和余量直接由 $g^{-1}(p,p)=-1$ 的相应根得到，此处导数还可含有界动量区域内任意固定阶 $w,P$ 导数。$D=r\partial_r$，沿轨线 Hamilton 方程为
\[
 D\xi=\mathcal H_w,\quad Dz=r\mathcal H_P,\quad
 (D+1)w=-\mathcal H_\xi,\quad DP=-r\mathcal H_z.                    \tag{56}
\]
给定有限的末标号 $\xi_0,z_0$，令 $r\downarrow0$ 时 $\xi\to\xi_0,\ z\to z_0,\ w,P\to0$。有唯一小解，满足
\[
 \xi-\xi_0,\ w=O_*(r^\lambda),\qquad
 z-z_0,\ P=O_*(r^{1+\lambda}).                                      \tag{57}
\]
导数含末标号及 $D$。

给出可复核的积分构造。右边沿 $0<r'\le r$ 代入试探解，除 $w$ 使用 $r^{-1}\int_0^r (-\mathcal H_\xi)dr'$，其余使用 $\int_0^r (\text{右边})\,dr'/r'$ 加末值。取 (57) 除以相应幂后的上确界范数。先给 $w$ 的球取足够大常数，再取 $\xi$ 位移的常数，因为首项有 $w$ 的线性项；$P,z$ 的主源由 $r\mathcal H_z=O(r|P|^2+r^{1+\lambda})$ 和 $r\mathcal H_P=O(r|P|+r^{1+\lambda})$ 控制。固定球后把 $r$ 起始上界取小。差估计中唯一不自动小的非对角项为 $w\mapsto\xi$，在乘积范数中将 $\xi$ 分量权重调小即为收缩。由同样的差估计对末标号逐级微分得到带导数界，或用积分算子参数微分，$D$ 导数由方程给出。

该构造对 $|\xi_0|\le C_3(1+|\log r|)$ 一致，只需在 (54) 先取 $C_1>C_3$，因为往较小的 $r'$ 方向时可用的轴长只增不减。适当缩横盘避免侧面。令 $\sigma$ 为从 $0$ 积起的固有时绝对值，则由 (54)–(57)
\[
    \sigma=r(1+O_*(r^\lambda)),\qquad
                 r=\sigma(1+O_*(\sigma^\lambda)).
\]
由参数导数界知该坐标变换局部可逆。对 $Y=\partial_{\xi_0}$ 或 $\partial_{z_0}$，$g(\partial_\sigma,Y)$ 沿线为常数，因 $\partial_\sigma$ 是单位测地向量且 $[\partial_\sigma,Y]=0$。按 $p_r=-\mathcal H$ 有界、$p_\xi=rw,\ P\to0$ 及 $\partial_{\xi_0,z_0} r=O(\sigma^{1+\lambda})$，此常数为零。故所得同步规是精确的，不只到某个阶数：
\[
        g=-d\sigma^2+\sigma^2d\xi_0^2+
                Q_0(z_0)_{AB}dz_0^Adz_0^B+\mathrm{Err}_{\rm sp}.
                                                                    \tag{58}
\]
$\mathrm{Err}_{\rm sp}$ 在 $\sigma\,d\xi_0,dz_0$ 下系数与所有固定阶的 $\sigma\partial_\sigma,\partial_{\xi_0},\partial_{z_0}$ 导数均为 $O(\sigma^\lambda)$。例如 $z-z_0=O_*(\sigma^{1+\lambda})$ 的额外一个 $\sigma$ 恰够控制变换后快方向的逆长度损失。

### 8.2　将 §4 的能量论证局部化到锥窗

(58) 已给 §4 的开临界区假设，唯一不同是流提升只在 $|\xi_0|\le C_3(1+|\log\sigma|)$ 的区域内。取 $C_3$ 足够大，以下各步可全部进行。

- (17)–(24) 是局部代数运算或在固定 $\xi_0,z_0$ 上向 $\sigma=0$ 积分。第一次由 $(D+1)w$ 改进 $A$ 的阶数，若 $D A$ 尚不可积，需要在固定轴坐标向较大时间积至该坐标可用的最大 $\sigma$。在任一目标子窗 $|\xi_0|\le C_4(1+|\log\sigma|)$ 中，可取右端 $\sigma_b=c\exp(-|\xi_0|/C_3)$。初始粗界 $|A(\sigma_b)|\le C\sigma_b^{-1+\gamma}$ 足以把这一步的幂损失控制到任意小，但不能凭此直接把最终 $A_0(z_0)$ 当成统一有界。
- 严格处理这一点如下。令 $\gamma$ 如 (17)，选 $b_*=1-\gamma/2$。选 $C_3$ 比固定所需的 $C_4$ 足够大，使 $(1-\gamma) C_4/C_3<\gamma/4$。先从 (17) 在 $C_3$ 窗改进 $w$ 一阶。在其任意同轴子区间积分 $D A=2l^{-1}w$，以 $\sigma_b$ 处的粗界为端值，得到
\[
        |A(\sigma,\xi_0,z_0)|\lesssim
                e^{(1-\gamma)|\xi_0|/C_3}
                +\sigma^{-1+\min(2\gamma,b_*)}.
\]
所有固定有限阶导数相同，直接对相应固定轴坐标的导数方程积分，无需微分上端。为使后续迭代每一步都在可用窗内，可选有限个严格递降的窗系数 $C_3=C^{(0)}>C^{(1)}>\cdots>C^{(m)}=C_4$，每次 $C^{(j+1)}/C^{(j)}<\gamma/4$，其中 $m>2/\gamma+2$，最初任取足够大的 $C_3$ 即可。每一次在下一窗中，上一窗端值至多为 $O(\sigma^{-\gamma/4})$，可吸收到目标 $O(\sigma^{-1+b_*})$。故有限次得到 $A=O_*(\sigma^{-\gamma/2})$ 和 $w=O_*(\sigma^{1-\gamma/2})$。再次用 (19)、(21) 提升至 $w=O_*(\sigma^{1+\gamma/2})$。
- 此后固定任意 $\xi_0$，向零积分得 $A_0(\xi_0,z_0)$ 及统一的 $O_*(\sigma^{\gamma/2})$ 差。约束 (24) 在每个固定 $\xi_0$ 上取极限足以得 $\partial_{\xi_0} A_0=0$。故 $A_0$ 确实是同一个横向光滑函数，统一有界。将 $\gamma$ 降为 $\gamma/2$ 即回到 (23)。
- (25) 的时间末端公式只用 $|\xi'_0-\xi_0|\le|\log(\sigma/\sigma')|,\ \sigma'\le\sigma$，在 $C_4>1$ 的锥窗中完全有定义。因而其无限次升级不再缩窗。(27) 只需 $C_4$ 大于各侧速度常数。按 (58) 在足够晚处快向因果速度可取 $2/\sigma$，固定 $C_4>4$ 足够，横向只需缩末时刻。

由此在提升的内直柱上得到 $\partial_{\xi_0}$ 为真 Killing，局部送回原时空。证定理 6.1。


## 9　拿掉所有统一导数界，允许任意次指数增长

这是本轮关于临界非对称反例的主要加强。

**定理 9.1。** 在定理 6.1 中，零阶度量系数的有界性、统一正定性与两个相反光速条件保留。对所有正阶导数改为每个固定阶、每个 $\delta>0$ 有 $O_\delta(e^{\delta\tau})$ 的增长界。仍有同一局部 Killing 结论。因没有时间平移的紧性，§6.4 的平移极限论证不能直接使用。尤其不假设任一族特征的流微分有统一控制。该流微分可能先验大到双指数，不能直接沿其作误差分部。

下文先证明此加强所需的有限时窗约化，随后给出几何归一化所需的导数核对。简记 $T$ 为很大的时间中心，在固定 $|\tau-T|+|x|\le C_L$ 的矩形中记 $e^{o(T)}$ 为任意次指数上界，常数可依 $L$ 和导数阶次。$L$ 总是先固定后送到无穷，不和 $T$ 联动。

### 9.2　有限窗中的面积及聚焦式

(39)–(42) 的证明只需改误差计数。近似扭转通量的 $\tau$ 导数允许 $e^{o(\tau)}$，积分仍为次指数，故 $\mathcal T_A=e^{o(\tau)}$。两项 $C$ 的括号允许 $O(e^{-2\tau+o(\tau)})$，末端积分后同阶。缩放验证 (42) 仍有 $O(e^{-\tau+o(\tau)})$，均允许固定任意阶导数。取固定流提升窗，横向初标号以某个固定光滑正密度 $\mu$ 归一，如 §6.4。$X$ 固定光滑，故在固定长流提升上各转换矩阵和逆矩阵有与 $T$ 无关的界。记
\[
    R(\tau,x;y)=J_x(y) r_0(\tau,\varphi_x y),
       \qquad P_\pm=P_{D_\pm},\qquad
          h_\pm=D_\pm\sqrt R,\qquad \Delta=c_+-c_- .
\]
这里 $r_0$ 是 $Q$ 对 $\mu$ 的横向面积比。$R$ 在每个固定窗内有正上下界，先允许依赖 $L$。$h_\pm,P_\pm$ 及其所有固定阶导数为 $e^{o(T)}$。置
\[
          b=e^{-2(\tau-T)}\gamma,\qquad
                  \epsilon_T=e^{-T/2}.
\]
由 (42)–(43) 在任一固定窗内，对足够大 $T$ 有
\[
 \begin{split}
  Z_\pm&=D_\pm R/\Delta,\qquad
  \partial_\tau Z_\pm+\partial_x(c_\mp Z_\pm)=O(\epsilon_T),\\
  D_\pm h_\pm-\kappa_\pm h_\pm
          &=-\tfrac12\sqrt R\,\operatorname{tr}(\widehat P_\pm^2)
                  +O(\epsilon_T),\\
  \kappa_\pm&={\rm div}_b D_\pm
        =D_\pm\log\sqrt{|\det b|}+\partial_x c_\pm .
 \end{split}                                                        \tag{59}
\]
$\widehat P_\pm$ 去掉标量迹部分。第一式由 $\Box_b R=O(\epsilon_T)$，亦可核对面积一形式 $Z_\pm(dx-c_\mp d\tau)$ 的外微分为 $O(\epsilon_T)d\tau\wedge dx$。第二式同 (45)，现采用非仿射参数，二维零场的散度等于其非仿射系数。第一式对 $|Z_\pm|$ 和两种符号部分仍有同样误差。后两式说明，若不控制 $\int\kappa_\pm$，逐条作指数因子比较并不足以保留聚焦的单向性。

还有一个与 $L$ 无关的**上界**。对中心竖线的两族零交时 $\xi,\eta$，取所论点和 $(\xi,\xi),(\eta,\eta),(\eta,\xi)$ 所成的零矩形。它的四边均在扩大固定倍数的区域内，因 $c_\pm$ 有统一的相反方向和速度界。将第一条近闭一形式沿边积分，得
\[
 R(\xi,\eta)+R(\eta,\xi)
                  = R(\xi,\xi)+R(\eta,\eta)+O_L(\epsilon_T).         \tag{60}
\]
这里函数的自变量是零坐标。在一类零边上一形式为零，另一类边上恰为 $\pm dR$，故误差只乘坐标 $(\tau,x)$ 中的矩形面积，不带特征 Jacobian。于是由正性及竖线 $x=0$ 上界，$R$ 在该窗 $\le C+O_L(\epsilon_T)$，$C$ 与 $L$ 无关。



### 9.3　两种符号均留在带内，排除失控的重参数

**引理 9.2。** 固定任意有限的窗，令 $\delta=1/100$。对足够大 $T$，在该窗内的任何 $D_+$ 轨道上，不可能先有
\[
              D_+ R\le -e^{-\delta T}
                   \quad\text{而后有}\quad D_+ R\ge e^{-\delta T}.
                                                                    \tag{61}
\]
同样适用于 $D_-$。以下使用的扩大窗都只有依赖最初窗及速度上下界的固定大小，因此 (59) 在扩大窗中始终有效。

**证明第一步。** 反设 (61)，沿连接两点的 $D_+$ 弧用时间参数，记 $f=D_+R$。置 $M=e^{-3\delta T}$。由于 $|D_+f|\le e^{o(T)}$，在开头及末尾有固定符号的弧，绝对通量各超过 $M$，因为达到一半高度至少需要 $e^{-\delta T-o(T)}$ 的时间。取 $R$ 在此段的极小点，向前后分别截取 $\int |f|d\tau=M$ 的两段，合记 $\Gamma$。前半的负部积分至少 $M/2$，后半的正部积分至少 $M/2$，由极小点的定义即得。特别可取 $\Gamma$ 上按时间排序的 $a,b$，有
\[
                 h_+(a)\le-c_L M,\qquad h_+(b)\ge c_L M .
                                                                    \tag{62}
\]

取由 $\Gamma$ 两端的 $D_-$ 轨道围成的带 $\mathscr S$，以 $\tau=T\pm C_L$ 两个水平截面封口。$C_L$ 取足够大，使以下所用与 $\Gamma$ 上点相距 $O_L(1)$ 的两类交点都留在带的时间范围内。带的两条侧边光滑、速度有界、从不相交。每个时间截面上
\[
     c M\le\int_{\mathscr S_\tau}(Z_+)^+\,dx,\ 
              \int_{\mathscr S_\tau}(Z_+)^-\,dx\le C M              \tag{63}
\]
两种积分都各自有上下界。事实上由 (59)，穿过 $\Gamma$ 的两种通量正是 $\int_\Gamma f^\pm d\tau$，侧边无通量，至任一截面所积误差为 $O_L(\epsilon_T)$。截面与 $\Gamma$ 交叉时可分两部分用散度式，或沿两侧内每条 $D_-$ 轨道从其与 $\Gamma$ 的唯一交点作有向积分。

(63) 保留了一个容易失去的事实：每个截面上 $Z_+$ 都有一个零点。即使该截面宽度极小，$|\partial_x Z_+|\le e^{o(T)}$ 与零点及积分上界给
\[
       \sup_{\mathscr S}|Z_+|\le C M^{1/2}e^{o(T)},\qquad
       \sup_{\mathscr S}|h_+|\le C_L M^{1/2}e^{o(T)}.                 \tag{64}
\]
例如从绝对值峰值往零点走到一半高度，积分至少为峰值平方除以四倍导数上界。若只控制绝对通量、没有正负两种通量，整条窄截面都高的情形将无法处理。

**第二步。** 对 (59) 第二式在带上积分。$D_+h_+$ 分部时边长 $O_L(1)$，导数系数至多 $e^{o(T)}$。由 (64) 及固定窗内 $R$ 的正下界，
\[
           \int_{\mathscr S}\operatorname{tr}(P_+^2)\,d\tau dx
                         \lesssim_L M^{1/2} e^{o(T)}.               \tag{65}
\]
其中迹部也由 $h_+$ 控制。因此基度量 $b$ 的零联络 $\beta$（如 §7.2，但以 $e^{-(\tau-T)}$ 替 $t$）有
\[
               \int_{\mathscr S}|d\beta|
                      \lesssim_L M^{1/4}e^{o(T)}.                    \tag{66}
\]
核对这一点，二维基 Ricci 完全由 $(D_+,D_-)$ 混合项确定。由 $\Box_b R=O(\epsilon_T)$，$(\nabla^b dR)(D_+,D_-)=O_L(\epsilon_T)$。换成 $\log R$ 后再多一项由 $h_+h_-$ 控制。最后用 (43) 及 (65)，对 $\operatorname{tr}(P_+P_-)$ 取 Cauchy，$P_-$ 只需 $e^{o(T)}$ 的界。得到 (66)。


**第三步。** 在带上构造函数 $P$，先在 $\Gamma$ 令 $dP=\beta$ 的切向限制成立，再沿每条 $D_-$ 从交点解 $D_-P=\beta(D_-)$。于是 $\vartheta=\beta-dP$ 消去 $D_-$，在 $\Gamma$ 上也消去 $D_+$。对带内任意一条 $D_+$ 的子弧 $\Gamma'$ 有
\[
               \int_{\Gamma'}|\vartheta(D_+)|\,d\tau
                              \le\int_{\mathscr S}|d\beta|.           \tag{67}
\]
以 $D_-$ 与 $\Gamma$ 的交时 $v$ 及当前 $\tau$ 为坐标，$\vartheta=F\,dv$，$F$ 在 $\Gamma$ 零。$v$ 在 $\Gamma'$ 上严格单调，逐 $v$ 积 $\partial_\tau F$ 即得 (67)，不需任何新坐标的导数界。

照 §7.2 令 $m_\pm=e^{-(\tau-T)}\sqrt{\gamma_{xx}}\exp(\mp P)$。则 $m_+m_-\asymp_L1$，且
\[
       D_\pm\log m_\pm+\partial_x c_\pm
                      =\pm\vartheta(D_\pm).
\]
这是近闭式的输运版本，符号随 $de_\pm=\pm\beta\wedge e_\pm$ 选取。右侧沿任一相应弧的绝对积分均为 $o(1)$。记 $\ell=e^{-4\delta T}$，它比 $\Gamma$ 的时间长度小，因为 $|\Gamma|\ge 2M e^{-o(T)}$。任取 $A,B\in\Gamma$。从 $A$ 沿 $D_-$ 取时间长 $\ell$ 的一小段，从 $B$ 沿 $\Gamma$ 取同样长的一小段，必要时取相反的单侧。第一小段上 $m_+\asymp m_+(A)$，第二小段上 $m_-\asymp m_-(B)$。因 $\beta$ 及原系数导数为 $e^{o(T)}$，小段长度抵消它们，再用 (67) 即可。

从第一小段各点发 $D_+$ 线，第二小段各点发 $D_-$ 线，取两两交点。交点均在上述带内，因为 $D_+$ 沿途依次经过 $D_-$ 各叶，出发及目标叶均在带中；相交所需时间由相反的速度界控制。允许延长至过去。将交点作为两个发射参数的函数，单射且光滑非退化。两一形式
\[
                       m_\pm(dx-c_\pm d\tau)
\]
沿其所消去的特征方向拉回时只乘一致有上下界的系数，由 (67) 即知。取外积积分，得
\[
            \ell^2 m_+(A)m_-(B)
                \lesssim_L\int_{\mathscr S}\Delta m_+m_-\,d\tau dx
                     \le C_L .
\]
因此
\[
       \sup_{A,B\in\Gamma} m_+(A)/m_+(B)
                            \lesssim_L e^{8\delta T}.               \tag{68}
\]
这只在截出的符号交替带上使用近闭结构，未要求整个空间的基曲率有统一界。

**第四步。** 由 $\kappa_+=D_+\log\sqrt{|\det b|}+\partial_x c_+$ 及第三步的输运式，$\Gamma$ 上任一正向子弧的 $\exp\int\kappa_+d\tau$ 至多 $C_L e^{8\delta T}$。于是 (59) 沿 $\Gamma$ 从 (62) 的 $a$ 到 $b$ 积分并丢去非正项，得
\[
                  h_+(b)\le C_L e^{8\delta T}\epsilon_T=o(M),
\]
矛盾。换 $x$ 的方向即有另一族的结论。证毕。


### 9.4　从有限窗回到无限时间约束

仍在 $x=0$ 过 $y$ 的流提升中。由引理 9.2，在任一扩大固定窗内的 $D_+$ 弧，$D_+R$ 除去大小 $e^{-\delta T}$ 的误差只能先非负再非正。用 (60) 及 $R>0$ 得
\[
                   \int_{\rm 弧}|D_+R|\,d\tau\le C+o_L(1),           \tag{69}
\]
$C$ 与 $L$ 无关。$D_-$ 同样。把 $\tau=T$ 片的区间 $[-L,L]$ 的两端沿 $D_-$ 分别送至过 $(T,0)$ 的 $D_+$ 线，均只走 $O(L)$ 时间。第一式 (59) 对绝对值积分，以这两条 $D_-$ 线作侧边，(69) 给
\[
             \int_{-L}^L |Z_+(T,x;y)|\,dx\le C+o_L(1).
\]
换号同理。按 §6.4 的 $J_x$ 精确换元，在固定标签空间上得到
\[
 \limsup_{T\to\infty}
   \int\frac{|\partial_\tau r_0+
         c_\pm(X r_0+({\rm div}_\mu X)r_0)|}{\Delta}\,d\mu
                   \le \frac{C'}{L} .
\]
故令 $L\to\infty$，两者的 $L^1$ 绝对通量均趋零。

取上述绝对值里面的表达式除以 $\Delta$ 为 $z_\pm$。按 (59) 在 $x=0$ 的转换，精确地有
\[
         \partial_\tau z_\pm+
                    {\rm div}_\mu(c_\mp z_\pm X)=O(e^{-\tau/2}).
\]
在整个紧标签域积分绝对值，再从无穷远积分回来，得
\[
                    \int |z_\pm|\,d\mu\lesssim e^{-\tau/2}.         \tag{70}
\]
在开饱和域也成立，因流由 $X$ 的重参数化给出，保该域，积分散度用其换元即可。现在 (70) 与次指数的各阶导数界插值，给 $z_\pm$ 及各固定阶导数在固定内紧集 $O(e^{-\tau/4})$。理由仍是 §5.5 的卷积估计，按所需阶数先选卷积尺度，再选足够小的增长损失。于是 $h_\pm$ 及一阶导数有同样的界。第二式 (59) 本身给 $P_\pm$ 的零阶界 $O(e^{-\tau/10})$，再插值给所有固定阶导数 $O(e^{-\tau/20})$。故 $Q$ 有光滑极限 $Q_0$，且（在固定流盒）
\[
            Q-Q_0=O_*(e^{-\tau/20}),\qquad XQ_0=0,\quad
        {\rm Ric}(t^2\gamma)_{\rm coord}=O_*(e^{-\tau/25}).          \tag{71}
\]
这里 $XQ_0$ 仍按横向商丛的流导数解释。全紧情形所有估计全域统一。

对于开饱和域的统一性补述如下。由 (71) 的前两项先在每个内紧集得到了一个光滑且被 $X$ 保持的横向度量 $Q_0$，它在整个域上与原给的固定横向度量一致可比，因 $Q$ 零阶可比的常数统一。故和 §5.5 一样，一个较小横盘的整个流饱和仍有统一的内盘余量。这里用于提升的 $|\mathcal L_X\omega|$ 在原紧区有界，按 $Q_0$ 也一致有界，并未预先要求 $Q_0$ 在开域边缘有导数界。于是 (71) 可统一用在该饱和域上的整条流中。


### 9.5　次指数损失下的统一坐标

(71) 给出 §7.2 所需的二维曲率指数小量，故 (51) 仍成立，取 $\eta=1/30$。此时 $|\beta|$ 以及 $\log m_\pm$ 的每一正阶快方向导数仅有次指数界，在 $x$ 上一致。$P$ 本身及各阶横向导数亦有次指数界，容许多乘 $(1+|x|)^N$。这些都按 (71) 横向不变性与 §4.2 流提升的多项式损失得到。

(52) 的乘积上界不变，各自下界则为 $U_\pm\ge e^{-o(\tau)}m_\pm$，取长度 $e^{-\epsilon\tau}$ 的竖线段应用对数导数界即可。此处及以下 $e^{o(\tau)}$ 在上界中意为对每个 $\epsilon>0$ 有 $C_\epsilon e^{\epsilon\tau}$，负号下界相应。由此有
\[
              U_\pm/m_\pm=e^{o(\tau)},\qquad
             (U_+U_-)^{1/2}=e^{-\tau+o(\tau)}
\]
（均为双侧）。单用这些比较不能直接得 (53)，因而还需下述尾估计。

取 $a\ge\tau$，从 $(a,x)$ 和 $(\tau,x)$ 各发一条异族特征线，在其交时 $s$ 必有
\[
             s\ge\tau+\nu(a-\tau),\qquad
             \nu=\frac{c}{c+C}>0
\]
由 $c\le |c_\pm|\le C$。将两个初时刻分别在稍晚的区间 $[a,a+e^{-\epsilon a}]$ 和 $[\tau,\tau+e^{-\epsilon\tau}]$ 上变化，交时仍有同一下界（若两小区间重叠，按两实际时刻的加权最小值即知）。对这个小矩形重用 §7.3 的外积比较。因 $|y-x|\le C(s-\tau)$，且各个输入小区间上的 $m_\pm$ 可比，得
\[
  m_\pm(a,x)m_\mp(\tau,x)e^{-\epsilon(a+\tau)}
  \lesssim_\epsilon (1+a-\tau)e^{-2\tau-2\nu(a-\tau)} .
\]
除以 $m_+m_-(\tau,x)\asymp e^{-2\tau}$，取任意充分小的 $\epsilon$，得到
\[
             \frac{m_\pm(a,x)}{m_\pm(\tau,x)}
                \le C_\epsilon e^{2\epsilon\tau-\nu(a-\tau)} .       \tag{72}
\]
故 (53) 后的 $\partial_x U_\pm$ 近似成立，相对误差及各阶导数取 $O(e^{-\tau/40})$，含横向导数时允许上述 $x$ 多项式。$\log U_\pm$ 的各阶正阶导数有同样方式的次指数上界，因 (72) 可吸收导数带来的沿尾部的次指数增长。

仍定义 $\rho,\xi$ 如 §7.4。此时 $\rho=\tau+o(\tau)$ 一致于整实轴，$\partial_\tau\rho$ 和二维 Jacobian 行列式均至少 $e^{-o(\tau)}$。固定大 $\rho$ 时仍能沿整轴唯一解出 $\tau$，此时 $d\xi/dx$ 一致至少 $e^{-o(\rho)}$，且在 $x=0$ 有 $|\xi|\le e^{o(\rho)}$。故 $|\xi|\le C_1(1+\rho)$ 只用到 $|x|\le e^{o(\tau)}$。在该区域，换标及逆的每个固定阶导数均至多次指数增长。§7.4 对横向换标的论证适用，因固定 $x$ 向将来的整条尾上，多项式 $(1+|x|)^N$ 的损失仍然次指数，每个固定阶分别计。故 (54) 仍成立，例如取 $\lambda=1/100$。§8 无需修改，得到了真实局部 Killing 场。

这一改进不等同于只给 $W^{1,2}$。特别是极薄的横向高频层仍可能使足够高阶慢方向导数指数增长。以下转至从弱视界本身出发的分析。


## 10　从实际弱零面出发。先验不指定坍缩阶，也不指定表面引力

一个延拓图即使恰好有光滑的零边界，$W^{1,2}$ 仍未给出接近它时的尺度，特别未给出退化方向长度平方为横截参数一阶。以下只在具有**适配仿射零坐标**的一侧处理此事。区域允许是开饱和带，因 AF 整体双曲时空内不能有无边紧类空超曲面浸入（顺类时流投到非紧连通 Cauchy 面，紧像不可能同时开闭）。

### 10.1　假设和结论

在 $(0,u_0]\times S$ 的光滑真空度量，设
\[
                    g=-2\,du\,\omega+h(u,y).                        \tag{73}
\]
$S$ 是三维标签域，$\omega$ 是固定光滑一形式，每张 $h(u)$ 正定。横截线为仿射零线。系数延至 $u=0$ 连续、$W^{1,2}$，四维度量非退化，$h_0$ 半正定秩二。还假设 $h$ 的所有正阶 $(u\partial_u,\partial_y)$ 导数至多 $O_\epsilon(u^{-\epsilon})$，每个固定阶对任意 $\epsilon>0$ 成立。此时这些是**未重标的普通系数**。可在更大的标签域内给出上述控制，只取有统一内紧余量、有限测度的非空开区 $S$，其上 $h_0$ 零方向由 $\omega(X)=1$ 归一，$X$ 的流保 $S$，双向完整。要求上述界和非退化性在此区统一。也允许紧无边 $S$ 作独立几何问题。

**定理 10.1。** 在这些条件下，$h_0,X$ 均光滑，$\mathcal L_X h_0=0$。存在光滑一形式 $\vartheta$，使
\[
       \kappa_0=\vartheta(X)\ge0,\quad
       \mathcal L_X\vartheta=d\kappa_0,\quad
       h(X,X)=2u\kappa_0+O_*(u^{3/2-\epsilon}),\quad
       h(X,\cdot)=u b_0+O_*(u^{3/2-\epsilon}),                       \tag{74}
\]
其中 $b_0$ 光滑。若 $\kappa_0$ 在 $S$ 任一点非零，则内侧已有真空局部非零 Killing 场。此处 $O_*$ 对所有固定阶锥导数成立，每个 $\epsilon>0$ 分别计。允许 $\kappa_0$ 有零集，不先定其正下界。

### 10.2　先取横截约束

$W^{1,2}$ 给 $\|h(u)-h_0\|_{L^2_y}\lesssim\sqrt u$。在每个倍比条带 $u\sim v$ 先减去 $h(v)$，对此差用所有阶锥导数界及 $L^2$ 界插值，得任一固定阶上界 $O_\epsilon(v^{1/2-\epsilon})$。再按倍比求和，得到光滑 $h_0$ 和
\[
             h-h_0=O_*(u^{1/2-\epsilon}),\qquad
             P=\tfrac12\partial_u h=O_*(u^{-1/2-\epsilon}).          \tag{75}
\]
$X$ 的光滑性由归一和秩给出。

记 $N=\partial_u$，$g^{uu}=a,\ g^{ui}=-L^i,\ g^{ij}=Q^{ij}$，$i,j$ 为三维标签指标。故 $Q$ 是屏幕 $\mathcal H=\ker\omega$ 上 $h$ 的逆，对偶上消去 $\omega$，而
\[
       \omega(L)=1,\quad h(L,\cdot)=-a\omega,\quad
       a<0,\quad L(0)=X,\quad a(0)=0 .
\]
置 $\mu=\sqrt{|\det g|}\,dy$，这是标签密度，$\theta=\partial_u\log\mu=\operatorname{tr}(QP)$，$F=d\omega/2$。横截联络为
\[
  \Gamma^\alpha_{uu}=0,\qquad
  \Gamma^\alpha_{ui}=g^{\alpha j}(P_{ij}-F_{ij}),\qquad
  w_i=\Gamma^u_{ui}=-L^j(P_{ij}-F_{ij}).
\]
直接用 $\operatorname{Ric}_{ui}=0$，
\[
  \frac{\partial_u(\mu w_i)}{\mu}
    =-\mu^{-1}\partial_k(\mu Q^{kj}(P_{ij}-F_{ij}))
        +\partial_i\theta+\Gamma^\alpha_{i\beta}\Gamma^\beta_{u\alpha}.
                                                                    \tag{76}
\]
末项中看似危险的 $P^2$ 全抵消。确实 $\alpha=k$ 必为空间指标，$\beta=u$ 给 $-Q^{kj}P_{ij}L^lP_{kl}$，$\beta=l$ 的 $\Gamma^k_{il}$ 含 $L^kP_{il}$，给 $L^kP_{il}Q^{lj}P_{kj}$。故右端和所有锥导数均为 $O(u^{-1/2-\epsilon})$。积分得到
\[
                w=w_0+O_*(u^{1/2-\epsilon})
\]
且 $w_0$ 光滑。由 $h(L,\cdot)=-a\omega$ 微分有
\[
                     \partial_u L=-2QP(L,\cdot),\quad
                     \partial_u a=-2P(L,L).
\]
因 $P(\cdot,L)=-w+F(\cdot,L)$，二者导数均有光滑极限并保同一幂余量。于是 $L-X=O_*(u),\ a=O_*(u)$，结合 (75) 得
\[
  P(\cdot,X)=-w_0+F(\cdot,X)+O_*(u^{1/2-\epsilon}),\qquad
  \kappa=-\tfrac12\partial_u a=P(L,L).
\]
这给 (74) 中两个尺度式，$\vartheta=-w_0$，$\kappa_0=\lim\kappa\ge0$。注意 $\vartheta$ 是标签一形式，因为 $u$ 保持不变、坐标变换与 $u$ 无关。


### 10.3　零约束的实际取迹

置 $Y=L-aN/2$，则 $Y,N$ 为两零向，$g(Y,N)=-1$。在 $u>0$ 内用下列分解，$Z$ 为屏幕向量，其余未指明向量亦在屏幕：
\[
\begin{array}{ll}
 \nabla_NN=0,&\nabla_NY=\alpha,\\
 \nabla_YY=\kappa Y+b,&\nabla_YN=-\kappa N+\beta,\\
 \nabla_Z Y=\chi Z+\sigma(Z)Y,&\nabla_Z N=BZ-\sigma(Z)N .
\end{array}                                                         \tag{77}
\]
这里 $\beta=Q(P(L,\cdot)-F(L,\cdot))$，$\alpha=\partial_uL+\beta=-\sigma^\sharp$，$\sigma=-w|_{\mathcal H}$，$B$ 对应 $P-F$ 限制。由 $Y^\flat=-du-a\omega/2$ 有
\[
 b^\flat(Z)=\tfrac12 Z a-aF(L,Z),\qquad
 \chi_{\rm sym}=\tfrac12(\mathcal L_Lh-a P)|_{\mathcal H},\qquad
 \chi_{\rm skew}=O_*(a)
\]
最后一式表示系数是 $a$ 乘有界带锥导数的量，后两式用屏幕度量降指标。迹
\[
         \Theta=\operatorname{tr}\chi
                 =\operatorname{div}_\mu L-\tfrac12 a\theta
\]
由 $\operatorname{div}_gY=\kappa+\Theta$。因而 $\chi_0$ 对应 $\mathcal L_Xh_0/2$，$\Theta_0=\operatorname{div}_{\mu_0}X$，误差均 $O_*(u^{1/2-\epsilon})$。

用 $\operatorname{div}_g(\nabla_YY)=Y(\operatorname{div}_gY)+\operatorname{tr}((\nabla Y)^2)$ 和 (77)，得到
\[
         Y\Theta-\kappa\Theta
            =-\operatorname{tr}(\chi^2)+\operatorname{div}_\mu b
                       -2\sigma(b) .                                 \tag{78}
\]
按 (77) 三列直接求迹得 $\operatorname{tr}((\nabla Y)^2)=\kappa^2+\operatorname{tr}(\chi^2)+2\sigma(b)$。最后两项均 $O_*(u)$。取迹得到
\[
        X\Theta_0=\kappa_0\Theta_0-|\chi_0|^2 .
\]
$\Theta_0$ 若在任一点负，沿正向完整 $X$ 轨道有 $X\Theta_0\le-\Theta_0^2/2$，有限参数必爆。故 $\Theta_0\ge0$。流保整个域且体积有限，$\int_S\Theta_0\,d\mu_0=0$，于是 $\Theta_0=\chi_0=0$。

再对屏幕场 $Z$ 使用
\[
  0=\operatorname{Ric}(Z,Y)=-g(R(Y,Z)Y,N)
                           +\sum_A g(R(E_A,Z)Y,E_A)
\]
（$E_A$ 为屏幕标准正交基）。由 (77) 首项极限是 $d\vartheta(X,Z)$，和项趋零。核验如下。写 $\nabla_VY=\lambda(V)Y+D(V)$，其中 $\lambda=-w$ 作为标签一形式拉回，$D$ 沿 $Y,Z,N$ 分别为 $b,\chi Z,\alpha$。$Y$ 分量的曲率为 $d\lambda(Y,Z)$ 加上 $\nabla_Y(DZ),\nabla_Z(DY)$ 的 $Y$ 分量，即 $g(DZ,\nabla_YN)-g(DY,\nabla_ZN)$。二者因 $\chi=O_*(u^{1/2-\epsilon})$、$b=O_*(u)$ 而趋零，$d\lambda(Y,Z)$ 中 $a\partial_u w=o(1)$。和项只需屏幕投影，屏幕方向的屏幕联络由 Koszul 公式有界，$D(E_A),D(Z)$ 和其标签导数趋零，$D([E_A,Z])$ 亦趋零，因为括号为标签切向，换到 $Y,N$ 分解只多出 $O(u)N$。这证得 $\iota_Xd\vartheta=0$，即 (74)。


### 10.4　只在一点非零也足够

写 $\varphi_s$ 为 $X$ 的流。由 $\mathcal L_Xh_0=0$，$d\varphi_s$ 的横向商丛部分一致有界，且 $\varphi_s^*\omega-\omega=\int_0^s\varphi_v^*\mathcal L_X\omega\,dv$ 为横向形式，故整个微分至多线性增长。令
\[
          k_T(y)=\frac1T\int_0^T\kappa_0(\varphi_s y)\,ds.
\]
(74) 给 $d k_T=T^{-1}(\varphi_T^*\vartheta-\vartheta)$，因而 $T\ge1$ 时一致有界。$k_T$ 在 $S$ 上局部一致趋于连续不变函数 $k_\infty$。确实每个极限不变，$\mu_0$ 有限且不变，故对任意有界不变可测函数 $f$ 都有 $\int f k_\infty\,d\mu_0=\int f\kappa_0\,d\mu_0$，取两个极限之差作 $f$ 给唯一。

若 $\kappa_0$ 在一点非零，则 $k_\infty$ 在一开区为正。可取其中一小横盘的整个饱和，仍有内紧余量如 §9.4 末段，且 $k_\infty\ge2c>0$。取一个充分大而固定的 $T$ 使该饱和区 $k_T\ge c$。置
\[
      \psi=\frac1T\int_0^T (T-s)\kappa_0\circ\varphi_s\,ds,\qquad
      v=e^\psi u,\qquad X\psi=k_T-\kappa_0 .
\]
于是新坐标中 $g_{vX}=-e^{-\psi}$，$g_{XX}=2ve^{-\psi} k_T+O_*(v^{3/2-\epsilon})$，$g_{X\mathcal H}=O_*(v)$，这里的 $X$ 按 $v$ 固定提升。取 $v=t^2=e^{-2\tau}$，在 $(t^{-1}\partial_\tau,t^{-1}X,\mathcal H)$ 架中 $2\times2$ 快块为
\[
              e^{-\psi}\begin{pmatrix}0&2\\2&2k_T\end{pmatrix}
                  +O_*(t^{1-2\epsilon}).
\]
归一后快慢混合项 $O_*(t)$。再将标签换成 $y=\varphi_{-b\tau}\widehat y$，$b>0$ 选足够小，新的时间向量为 $\partial_\tau-bX$，故满足 §6.1 的严格锥条件。此变换保持 $X$ 及 $h_0$，其余各阶导数至多损失 $\tau$ 多项式。水平提升因流剪切多出的竖向分量在归一后只有 $O(t(1+\tau))$。故 §9 的假设满足，得真实局部 Killing 场。定理 10.1 证毕。

此处只利用 (73) 内部真空方程和弱边界假设，不调用预设光滑跨界的紧视界定理。标签开饱和带是本题真正可能遇到的情形。下一节处理 $\kappa_0\equiv0$ 时究竟能保留下什么。


## 11　退化饱和开带迫使同一个过去、无限时距和带外无限体积

设 §10 的 $\kappa_0\equiv0$。即使对标量 $a$，目前也只得到 $O_*(u^{3/2-\epsilon})$。这只允许有限的初步下界 $\int_0 u^{-3/4+\epsilon}du$，故要得到无限时距还需改善它。以下取得正确的二阶，允许先改横截参数。

### 11.1　退化时的两次改进

置 $r=\log(\mu/\mu_0)$。以下任意小的 $\epsilon>0$ 可随式重选。(78) 中 $a=O_*(u^{3/2-\epsilon})$、$\kappa=O_*(u^{1/2-\epsilon})$、$b=O_*(u^{3/2-\epsilon})$。所以
\[
         X\Theta=O_*(u^{1-\epsilon}),\qquad
           \Theta=X r+O_*(u^{1-\epsilon}).
\]
沿 $X$ 积分长度 $u^{-1/4}$，第二式给出 $\Theta$ 的平均 $O(u^{3/4-\epsilon})$，第一式给出同阶的振幅。由全阶界插值，
\[
                          \Theta=O_*(u^{3/4-\epsilon}).
\]
现在对 (78) 积分于 $(S,\mu_0)$，$X\Theta$ 项精确为零而不产生边界项。$\kappa\Theta,\ a\partial_u\Theta$ 的积分均 $O(u^{5/4-\epsilon})$，其余误差更小。$\chi$ 的反对称部分可忽略，故
\[
      \int_S|\chi|^2\,d\mu_0=O(u^{5/4-\epsilon}),\qquad
                    \chi=O_*(u^{5/8-\epsilon})                       \tag{79}
\]
后式在有内紧余量的较小饱和带上，由再一次插值取得。在这里局部化并无问题，因任一内点小横盘的整个饱和都可保正余量。

用 $\operatorname{Ric}(Y,N)=0$。由 (77)，
\[
 \begin{split}
 \partial_u(\kappa+\Theta)&=\operatorname{div}_\mu\alpha
                 -\operatorname{tr}(\chi B)-\sigma(\beta-\alpha),\\
 \tfrac12\partial_u^2 a&=\partial_u\Theta+K,\quad
 K=\operatorname{tr}(\chi B)+\sigma(\beta-\alpha)-\operatorname{div}_\mu\alpha .
 \end{split}                                                         \tag{80}
\]
确实，$\operatorname{tr}(\nabla Y\nabla N)$ 的 $Y$ 列贡献 $\sigma(\beta)$，屏幕列贡献 $\operatorname{tr}(\chi B)-\sigma(\alpha)$，$N$ 列为零。由 (75)、(79) 有 $K=K_0+O_*(u^{1/8-\epsilon})$，其中 $K_0=\sigma_0(\beta_0-\alpha_0)-\operatorname{div}_{\mu_0}\alpha_0$ 光滑。第一次积分给 $a=O_*(u^{7/4-\epsilon})$（先控制 $\partial_u a$，再用 $a(0)=0$）。由 $L=X+u L_1+O_*(u^{3/2-\epsilon})$，$L_1=\alpha_0-\beta_0$，再得
\[
          \Theta=Xr+u\operatorname{div}_{\mu_0}L_1
                         +O_*(u^{5/4-\epsilon}).
\]
于是令 $j=\int_0^u r(s,y)\,ds$，由 (80)
\[
 \begin{split}
   a&=2Xj+u^2 A_0+O_*(u^{17/8-\epsilon}),\\
   A_0&=\sigma_0(\beta_0-\alpha_0)-\operatorname{div}_{\mu_0}\beta_0 .
 \end{split}
\]
令 $v=u+j$。因 $Xj=O_*(u^{7/4-\epsilon})$，$r=O_*(u^{1/2-\epsilon})$，
\[
             g^{-1}(dv,dv)
        =(1+r)^2 a-2(1+r)L j+Q(d_yj,d_yj)
        =v^2 A_0+O_*(v^{17/8-\epsilon}).                              \tag{81}
\]
新变量 $v$ 未必仍是时间函数，这里不要求。$g_{vv}=0,\ g_{vi}=-(1+r)^{-1}\omega_i$，$g_{X\mathcal H}=O(v)$，因而按 Schur 补 (81) 给
\[
                           |g_{XX}|\le C v^2 .                       \tag{82}
\]
这些结论都只在内紧较小饱和带使用。特别没有假设 $\partial_u^2 h$ 有界。

### 11.2　在任意开带内控制横向换轨

以后定向取向 $v=0$ 为将来。取小常数 $\delta>0$，再取小 $c>0$。对标签速度场
\[
     \frac{dy}{dv}=\frac{\delta}{v^2}X(y)+Z(v),\qquad |Z|\le c/v,
\]
(82) 及混合项界给
\[
             g\left(\partial_v+\frac{dy}{dv},\partial_v+\frac{dy}{dv}\right)
                             \le-\delta/v^2 .                        \tag{83}
\]
确实 $\partial_v,X$ 项给 $-2\delta(1+o(1))/v^2$，其余量级乘 $v^2$ 后至多 $C(\delta^2+c\delta+c^2+cv)$。置 $\ell=\delta/v$，(83) 允许
\[
              dy/d\ell=-X+W,\qquad |W|\le c/\ell,
\]
固有时至少 $\sqrt\delta\log(\ell_2/\ell_1)$。保持在原带中无穷时长走一条线已可直接取 $W=0$。

还需要真正连接指定的标签。局部任一点 $q$ 对 $X$ 正流均回归。证明如下。有限不变测度给稠密的回归点 $p$。从这样的 $p$ 到邻近 $q$ 取短路径 $z(b)$，$0\le b\le1$。若 $s_n\to\infty,\ \varphi_{s_n}p\to p$，则沿路径令
\[
             s'_n(b)=-\omega(d\varphi_{s_n(b)} z'(b)),\qquad
             s_n(0)=s_n .
\]
由线性导数增长，$|s_n'|\le C(1+|s_n|)|z'|$，故 $s_n(1)\to\infty$。曲线 $\varphi_{s_n(b)}z(b)$ 全为屏幕切向，其长度至多 $C\,d(p,q)$，因流保横向度量。令 $p$ 逼近 $q$ 即得所需回归。

给定邻近 $p,q$，从 $(\ell_0,p)$ 出发，取 $T$ 任意大使 $\varphi_T q$ 接近 $q$，以均匀有界速的短路径 $z$ 从 $p$ 连到 $\varphi_T q$。设
\[
      y(\ell)=\varphi_{-s(\ell)}z(b(\ell)),\qquad
      b'=\eta/\ell,\quad s'=1+\omega(d\varphi_{-s}z')b',
                  \qquad b(\ell_0)=s(\ell_0)=0 .
\]
则 $dy/d\ell+X$ 恰为屏幕分量，故小 $\eta>0$ 可使之满足 (83)。至 $b=1$ 的时间 $\ell_1=\ell_0 e^{1/\eta}$ 与 $T$ 无关，$s(\ell_1)$ 亦有独立 $T$ 的界。此后取 $W=0$，令 $s$ 增至 $T$，恰到标签 $q$，且可使固有时任意大。路径始终位于起初短路径的饱和中。由有限条短链，同一连通标签区内均有该结论。

### 11.3　后果及与全局体积法的界线

若在物理时空中给定这样一段坐标带，取其非空连通饱和内区，则所有定标签向 $v=0$ 的末线有相同的过去 $P$，且 $d(o,P)=\infty$ 对每个 $o\in P$ 成立。定标签线是零线，过去取沿线时序过去的并。连接结论及沿标签继续的零段保证包含方向。也可换为固定横截类时末线，只要留在该区且标签收敛于内点。为核实反向包含，固定早一点到邻近任意标签的连接可取一致的到达上界（用目标点回归的一次大而固定的 $T$，对邻近标签仍能走同一短路径构造），然后沿相应定标签零线继续。因此一切此类末线给相同 TIP。

按 R2-G §2 的体积比较，若这些是整体双曲物理时空中的实际末线，$\operatorname{Vol}(I^+(o)\cap P)=\infty$。而带内总体积显然有限，所以无限体积必须在带外。于是本机制无法在一个将来因果隔离的有限体积带中实现。紧无边全带更可直接在自身上作比较，因 $u$ 是时间，紧切片使其开带整体双曲，得到矛盾。开饱和带则没有这个结论，特别不能任意限制极大曲线不从侧面离开。

作为比较，[D’Ambrosio，Timelike convergence excludes degenerate compact Cauchy horizons](https://hexagonmath.org/2612.06009v1) 的光滑紧视界预印本也以无限时长和体积比较排除退化，在这里不将其光滑紧视界假设套到本题。此处需要额外的是真空横截约束、(79)–(82) 在弱边界给出的二次尺度和局部带上指定标签的换轨。题设弱延拓图本身未给这些附加假设。


## 12　精确真空例。退化开带可光滑跨界且在物理侧没有任何局部 Killing 场

这里给出 §11 界线的一项实质检验。以抛物型平坦商为零阶模型，构造非零真空扰动，在视界上平坦到无限阶，在内侧任何非空开集上没有非零 Killing 场。例子局部，未证明嵌入 AF 最大整体双曲发展，也没有所需的全数据非贫乏性。

### 12.1　内侧精确度量

取 $U>0,\ v\in\mathbb R,\ \eta\in\mathbb R/2\pi\mathbb Z,\ z\in\mathbb R$。本节 $v$ 与 §11 无关。考虑
\[
 g=-2\,dU\,dv+\gamma_{ij}\,dx^idx^j+2 A_i\,dU\,dx^i
                   +(v H_1+H_0)\,dU^2,\quad
 (x^1,x^2)=(\eta,z),\qquad \gamma=U^2d\eta^2+dz^2 .                 \tag{84}
\]
右边 $A,H_1,H_0$ 与 $v$ 无关。置
\[
 K=e^{-1/U^2},\qquad H_1=K e^{z/U}\cos\eta,\qquad A=U H_1\,dz .
\]
$H_0$ 取下式的一个解：
\[
 \big(\partial_z^2+U^{-2}\partial_\eta^2\big)H_0
   =2\partial_U H_1+\frac{H_1}U
                         -K^2 e^{2z/U}(1+2\cos 2\eta).              \tag{85}
\]
比如右边写作 $\sum_{m=0}^2 S_m(U,z)\cos(m\eta)$，则取
\[
  H_0=\sum_{m=0}^2 \cos(m\eta)\int_0^z
           \frac{\sinh(m(z-w)/U)}{m/U}\,S_m(U,w)\,dw ,
\]
$m=0$ 时核为 $z-w$。在任意固定有界 $z$ 区域，所有导数均有 $U^{-N}\exp(-1/U^2+C/U)$ 型上界。这里显式选一个非零系数只是为便于排除所有局部对称。

**真空核验。** 令 $H=vH_1+H_0,\ F_{ij}=\partial_i A_j-\partial_j A_i$，上标用 $\gamma$ 升，$B^i_j=\tfrac12\gamma^{ik}\gamma'_{kj}$，$M^i_j=B^i_j+\tfrac12\gamma^{ik}F_{jk}$，撇指固定 $v,\eta,z$ 的 $\partial_U$。非零联络除下标对称外只可能为
\[
\begin{array}{ll}
 \Gamma^U_{UU}=H_1/2,\quad\Gamma^v_{Uv}=-H_1/2,&
 \Gamma^i_{Uj}=M^i_j,\quad \Gamma^v_{Uj}=-H_j/2+A_iM^i_j,\\
 \Gamma^i_{UU}=\gamma^{ij}(A'_j-H_j/2)-A^i H_1/2,&
 \Gamma^v_{ij}=\gamma'_{ij}/2-\partial_{(i}A_{j)},\\
 \Gamma^v_{UU}=-H'/2+(H-A^2)H_1/2+A^j(A'_j-H_j/2).&
\end{array}
\]
$H_j=\partial_j H$。只有下列 Ricci 分量可能非零：
\[
\begin{split}
 2\operatorname{Ric}_{Ui}
   &=\partial^j F_{ij}-\partial_i H_1,\\
 2\operatorname{Ric}_{UU}
   &=-\Delta_\gamma H+2\partial^i A'_i-2A^i\partial_iH_1
       -(\partial^i A_i)H_1+(\operatorname{tr}B)H_1
       +\tfrac12 F_{ij}F^{ij}
       -2\operatorname{tr}(B'+B^2).
\end{split}                                                         \tag{86}
\]
可由 $\Gamma^\alpha_{\alpha U}=\operatorname{tr}B=1/U$、$\Gamma^\alpha_{\alpha i}=\Gamma^\alpha_{\alpha v}=0$ 直接相乘。此处 $B'+B^2=0$，$F_{\eta z}=-U K e^{z/U}\sin\eta$ 给 $\partial^j F_{ij}=\partial_iH_1$。又 $\Delta_\gamma H_1=0,\ \partial^i A_i=H_1,\ A^i\partial_iH_1=H_1^2$，故第二式为零恰由 (85)。这是一族内侧真实真空解，无需误差扩充。

### 12.2　任何内侧小开集上均无非零 Killing 场

设 $D=a\partial_U+b\partial_v+C^i\partial_i$ 为局部 Killing。由 $vv,vi,Uv$ 方程分别得
\[
      a_v=0,\qquad C^i=v\gamma^{ij}\partial_j a+C_0^i,\qquad
      b=v(-a'+A^i\partial_i a)+b_0.
\]
$ij$ 方程的 $v$ 系数给 $\partial_i\partial_j a=0$，所以在小盒里 $a=a_0(U)+d_i(U)x^i$。$Ui$ 方程的 $v$ 系数给
\[
               2(d'_i-B^k_i d_k)+d^j F_{ji}+H_1 d_i=0 .
\]
对每个固定 $U,z$，常数、正弦和余弦在任意 $\eta$ 小区间线性无关，余弦项即迫使 $d=0$。此时 $ij$ 方程为 $\mathcal L_{C_0}\gamma=-a\gamma'$，即
\[
      C^\eta=-a\eta/U+p(U)-s(U)z/U,\qquad C^z=q(U)+s(U)U\eta .
\]
$UU$ 方程的 $v$ 系数为
\[
              a H_1'+C^i\partial_iH_1+a'H_1+2a''=0 .
\]
其中 $\eta\sin\eta$ 的系数迫使 $a=0$，再由 $\sin\eta$ 系数 $p-sz/U=0$ 得 $p=s=0$，余弦给 $q=0$。于是 $Ui$ 方程为 $\partial_i b_0=0$，$UU$ 方程为 $H_1 b_0-2 b_0'=0$，得 $b_0=0$。此证明不利用局部 Killing 能延至整个圆周。

### 12.3　实际光滑零界

取 $R$ 在任意正内紧区间，$z$ 在任意有界开区间，$x$ 为圆周坐标，作变换
\[
           U=R u,\qquad v=-R/(2u),\qquad \eta=x+1/u,\qquad u>0 .
\]
由直接代入，
\[
       g=dR^2+dz^2+R^2(-2\,du\,dx+u^2 dx^2)
                       +O(u^\infty).                                \tag{87}
\]
最后一项是光滑平坦余量，因为坐标及各固定阶导数的损失仅为多项式，(85) 的解和 $H_1$ 有上述指数界。对 $u\le0$ 取余量恒零，给实际光滑真空延拓，视界上 $X=R^{-2}\partial_x$，每一生成元均闭合。$u>0$ 小片类空，$u$ 的平方逆度量为 $-u^2/R^2+O(u^\infty)$。若要求严格 (73)，从 $u=0$ 给定切向量 $\partial_u$ 发仿射零测地线。因零阶模型的 $\partial_u$ 线即为仿射零测地线，光滑 ODE 的各阶边界 jets 不变，缩小横向盘可得到差平坦到无限阶的实际坐标。Gauss 引理给交叉项恰为 $-2du\,R^2dx$，其他结论保持。

因此即使无任何局部 Killing，开饱和零面也完全可以有真实光滑延拓，且所有边界阶数都和一个平坦商相同。任何声称从这种退化开带的全部 Taylor 条件推出 Killing 的路线都还需要额外输入。另一方面，(87) 的存在没有保证给定局部带能独立置入全局初值。即使零阶模型，置 $\tau=-\log u,\ \eta=x+1/u$，则 $g=dR^2+dz^2+R^2(-d\tau^2+e^{-2\tau}d\eta^2)$。固定 $\eta,z$ 的零线有 $dR/d\tau=\pm R$，任意固定有限径向带都会被穿过，不能据一张有限早片的局部数据确定整条末带。


## 13　退化跨界带内可实现任意有限阶真空射流，去掉代数特殊性

(84) 有一条特殊的零方向。这里给出第二种构造，说明这种特殊性也完全不需要。核心是**向横向类空方向作两次解析 Cauchy 问题**。它不是光滑初值上的稳定性论证。

**定理 13.1。** 有一族定义在同一 $(0,u_*)\times\mathbb S^1\times(1-\delta,1+\delta)\times(-\delta,\delta)$ 型区域的真空度量，均满足 (87)，均在 $u>0$ 内实解析，并光滑真空跨过 $u=0$。其内任意预定有限个不同点（先取在 $R=1,z=0$ 上）处，任意有限阶、任意足够小、与局部真空兼容的射流都可同时实现，采用 $z$ 高斯正规坐标。射流小邻域可依赖于点和阶数。特别可做到 Petrov I 及四个实曲率不变量的微分在一个开稠集上独立。还可令物理侧任何开子集都不满足额外的有限阶标量曲率多项式恒等式，见下。对称、有限阶等式或边界的全部平坦阶数都不足以给出退化带刚性。

### 13.1　统一的非特征方向

仍用 (84) 的零阶模型，置
\[
           w=Uv+1/2,\qquad
           g_* = dz^2+h_*,\qquad
           h_*=-2(dU/U)\,dw+(2w-1)(dU/U)^2+U^2d\eta^2 .
\]
故 $g_*$ 平坦，$h_*^{ww}=1-2w$。$z=0$、其中的 $w=0$ 均为类时面，各自的法向只是空间方向。用侧向解析问题绝不要求这些面为初值的真实 Cauchy 面。

在 $z=0$ 写诱导的三维 Lorentz 度量为 $h=e^{2f}\bar h$，第二基本形式 $k=\partial_z h/2$，$\pi_{ij}=k_{ij}-(\operatorname{tr}_h k)h_{ij}$。取 $a,b$ 为两个切于 $w=0$ 的坐标方向，$i,j$ 包括 $w$。自由数据取为
\[
   \bar h_{ij},\quad \pi_{ab}\quad\text{在 }z=0;\qquad
         f,\ \partial_w f,\ \pi_{wj}\quad\text{在 }z=w=0 .            \tag{88}
\]
待解为 $f,\pi_{wj}$。三维约束正是
\[
  e^{-2f}\big(R(\bar h)-4\Box_{\bar h}f-2|df|^2_{\bar h}\big)
      =(\operatorname{tr}_h k)^2-\operatorname{tr}_h(k^2),\qquad
        \nabla_h^i\pi_{ij}=0 .                                      \tag{89}
\]
$k=\pi-\frac12(\operatorname{tr}_h\pi)h$；$\operatorname{tr}_h(k^2)$ 指两次按 $h$ 缩并。第一式解出 $\partial_w^2 f$。第二式的法向导数主块为 $h^{ww}\partial_w\pi_{wj}$，在 $j=w$ 时还多 $h^{wa}\partial_w\pi_{aw}$，由其他行已知，故解出全部。将 $f,\partial_i f$ 放入一阶系统，切导数由交换产生，右边只用这些未知量的一阶切导数和自由数据的有限阶导数。因 $h_*^{ww}=1$ 于 $w=0$，在零阶模型邻域满足解析非特征条件。

由 (89) 所得 $h,k$ 作为 $z=0$ 上的数据，第二次解析 Cauchy 问题为
\[
     g=dz^2+h(z),\qquad h_z=2k,\qquad
     k_z=\operatorname{Ric}(h)-(\operatorname{tr}_h k)k
                                     +2 k h^{-1}k .                  \tag{90}
\]
这是 $\operatorname{Ric}_{ij}(g)=0$，法向可解，同样可增添 $h$ 的切导数化为一阶。其余真空方程由缩并 Bianchi 的齐次解析系统及 (89) 给出。具体地，余量取 $G_{zz}$ 与 $G_{zi}$，因 $\operatorname{Ric}_{ij}=0$ 有 $G_{ij}=-h_{ij}G_{zz}$，$\nabla^\alpha G_{\alpha\beta}=0$ 可解出所有余量的 $z$ 导数，初值零。无适定性外推。

### 13.2　周期和复半径失配如何克服

自由数据由模型值加上
\[
                           e^{-1/U^2}P(U,w,\eta)                     \tag{91}
\]
得到，各张量按 $dU/U,dw,U d\eta$ coframe 取分量。限制在 $w=0$ 的数据去掉 $w$。先取 $P$ 为实多项式与有限三角多项式的乘积的有限和。统一控制可用更大的实 Banach 空间：$P$ 在 $|U|<2U_0, |w|<r_0,\eta\in\mathbb C$ 上全纯，对 $\eta$ 周期，实部坐标上取实值，范数
\[
               \|P\|=\sup |P(U,w,\eta)|\,e^{-|\Im\eta|^2}.
\]
各自由分量任取这一空间中的小球。对任意 $0<\varepsilon<U_0$ 及实 $\eta_0$ 作放大
\[
                  U=\varepsilon b,\qquad
                  \eta=\eta_0+\xi/\varepsilon .
\]
模型中的架变成 $db/b,dw,b\,d\xi$，同一个背景，与 $\varepsilon$ 无关。取以 $b=1,\xi=w=0$ 为中心的固定复多圆盘，充分小使 $\Re(b^{-2})>3/4,\ |\Im\xi|<1/2$。则 (91) 的范数上界为
\[
                    C\|P\| e^{-1/(2\varepsilon^2)} .                \tag{92}
\]
在稍小盘各个给定有限阶导数也如此。复圆盘在原 $\eta$ 中可达 $1/\varepsilon$ 的宽度，周期高频的代价已经由 (91) 支付。

由解析 Cauchy–Kowalevski 定理的标准优级数证明，对一阶显式系统，若解析右边在同一复邻域有界且数据在固定初盘有统一界，则在缩小的同一复盘上存在唯一解析解。在这里每次闭合前先缩小固定盘以取自由数据导数，分母如 $\bar h^{ww}$、$\det h$ 有统一下界。第一步给固定 $w$ 半径，第二步给固定 $z$ 半径。输出与模型的差在更小盘仍为 (92) 同阶。为看最后这一点，可将归一化后的自由差（除去 (92) 的小因子）乘单个复参数 $\lambda$，在固定小 $|\lambda|$ 盘上同时用优级数，零参数的解恰为背景；Cauchy 估计给所述线性界。此论证不涉及沿 $\varepsilon$ 的紧区一列逐渐缩小的解析存在时间。

各小盒在实重叠处依次由 (89)、(90) 的解析唯一性粘合。换中心所用缩放只改初面切向坐标，与两法向无关，数据本身是同一张量；初盘都以 $w=z=0$ 为中心，实重叠可沿法向退回初盘。周期同理。因而在
\[
          0<U<U_0,\qquad \eta\in\mathbb S^1,\qquad
                    |w|<c,\quad |z|<c
\]
有实际解析真空解，所有固定阶导数按原坐标至多多出 $\varepsilon$ 的负幂。用 §12.3 的变换 $w=(1-R^2)/2$，得 (87) 及同一物理带宽。仍可向 $u\le0$ 接回平坦商。这完成了解析存在和穿界部分。


### 13.3　自由射流与代数一般性

每个有限阶输出射流在 $w=z=0$ 只用 (88) 的有限阶射流，因可按法向递推两次。反过来，给定一个光滑局部真空度量的小射流，先按 $z$ 作高斯正规坐标。取 $\bar h$ 为它的切向度量，$f=0$，$\pi$ 为实际迹反转的第二基本形式，按 (88) 取所需自由射流。两次递推必复现给定射流。对 (91)，在任一有限组 $U>0$ 的不同点，乘子不为零，坐标架可逆，$P$ 的多项式、三角多项式允许同时插值任意有限阶 Taylor 系数（局部坐标可用 $U,w,\sin(\eta-\eta_*)$，不同点理想的幂两两互素）。这给连续的有限维右逆，故对足够小的目标射流，可保持 (92) 所用小球。这里小邻域可随 $U\downarrow0$ 极快缩小，不能推出原初值上的开性。

说明可在此射流空间中做到前述四不变量条件。由于 (89)–(90) 在模型处解析，其一阶线性化容纳一切局部线性真空射流。确实可将局部线性扰动沿 $z$ 高斯化，取其限制的自由射流，再用递推唯一性。平坦背景使线性 Weyl 不受该微分同胚项影响。在一点的惯性系以 $Q=E+iB$ 记 Weyl 电磁矩阵。取横向无迹的平面扰动
\[
        \dot g_{ij}=C_{ij}(t-n\cdot x)^m,\qquad
               |n|=1,\quad Cn=0,\quad\operatorname{tr}C=0,\quad
              m=2,3
\]
仅有空间分量，原点为目标点。波方程和横向无迹条件直接给线性真空。二次波在原点的 $Q$，或三次波的一阶导数除去因子 $dt-n\cdot dx$，都可为复数任意倍的 $(p+i q)^{\otimes2}$，其中 $p,q$ 为 $n^\perp$ 的定向标准正交基。由电分量为 $\partial_t^2\dot g$ 的定倍、磁分量为电分量在偏振平面的直角旋转得此式，换定向只换虚部号。

取 $n$ 为各坐标轴即可使 $Q$ 对角部分任意，用相反传播方向及共轭偏振的和消去非对角，选不同的三个特征值。三次波同样取正反两方向和或差，给该对角向量的纯时间或纯 $n$ 方向微分，非对角微分暂不计。对于纯 $dx^i$，先取 $n=e_i$ 得对角向量 $e_j^2-e_k^2$。再分别取 $n=(e_i\pm e_j)/\sqrt2,\ p=(e_i\mp e_j)/\sqrt2,\ q=\pm e_k$，两个对角向量均为 $(e_i^2+e_j^2)/2-e_k^2$，加起来得第二个独立向量沿 $dx^i$。故 $Q$ 的对角一阶射流皆可实现。对角不同特征值处 $\operatorname{tr}Q^2,\operatorname{tr}Q^3$ 的复微分在无迹对角空间可逆。因此可使
\[
        d\Re\operatorname{tr}Q^2,\quad d\Im\operatorname{tr}Q^2,\quad
        d\Re\operatorname{tr}Q^3,\quad d\Im\operatorname{tr}Q^3           \tag{93}
\]
四者独立。用小参数 $\lambda$ 沿这些自由射流走入真实解，(93) 的行列式首项为非零 $\lambda^{10}$ 倍，Petrov I 的判别式首项也非零。由物理内侧实解析，开稠集上二者都成立，任何局部 Killing 必为零。此处完全不需使用 AF 约束逆。

### 13.4　一次实现全部有限阶标量恒等式检验

固定整数 $m$，以 $R,\nabla R,\ldots,\nabla^mR$（此处 $R$ 表示四维 Riemann 张量）至多 $m$ 个因子的完全缩并及常数，张成有限维实空间。允许定向体积张量。把在任意近模型的局部真空射流中恒为零的子空间商掉。由于 (88) 的有限自由射流解析参数化，商空间在任一指定正 $U$ 点、任意足够小自由邻域上相同。此处须注意自由背景射流在各点的坐标表达不同，但背景均平坦且 $z$ 面全测地，切向局部等距和 $z$ 高斯延拓可将任一背景移到另一个，标量检验不变。

设该商空间维数 $d$，取 $d$ 个不同的 $w=z=0$ 点。由射流独立插值，可使在这 $d$ 点对基的取值矩阵行列式非零：逐点选一行不落在已有行的张成空间，因任何非零线性组合都不能在相应的小射流邻域恒零。行列式只依赖自由数据的有限阶射流且实解析，故非零条件在 §13.2 的实 Banach 开球开稠。对 $m$ 取可数交。得到的每个度量上，任何标量曲率多项式若在物理侧任一非空开集恒为零，则由解析性它在所有检验点为零，故已经是近模型局部真空射流的恒等式。这样处理同时涵盖全部实系数，不仅是可数个预列公式。

这个剩余集只针对 **(91) 的侧向解析自由函数空间**，与题设 X 的剩余集没有直接推论关系。特别是该族在边界的无穷阶平坦性是强行施加的。物理带外无穷体积和反向供给扰动仍是必须面对的全局问题。


## 14　非退化情形不需要先控制任何高阶横截导数

这里进一步削弱 §10 的假设，代价是当前这一改进只用于有正常数表面引力下界的带。设 (73) 的类空、连续及 $W^{1,2}$ 等条件保持。以
\[
        \|\partial_y^j h\|_{C^0}=O_{j,\epsilon}(u^{-\epsilon})
                        \qquad(j\ge1,\ \epsilon>0)                  \tag{94}
\]
取代全部锥导数条件。**不要求任何含 $u$ 的高阶导数界。** 以下均局部于固定标签紧区，先不要求流完整。

### 14.1　第一阶坍缩系数自动光滑

按 (75) 的同样估计只在空间插值，有 $h-h_0=O_{C_y^\infty}(u^{1/2-\epsilon})$，$h_0$ 光滑。仍用 (76)。右侧在空间 $H^{-1}$ 范数中被 $C(1+\|P\|_{L^2_y})$ 控制，因二次项全抵消且各空间系数一致光滑。故
\[
             w=w_0+O_{H^{-1}_y}(\sqrt u).
\]
由 $\partial_u a=-2P(L,L)$、$\partial_uL=-2QP(L,\cdot)$ 及 $P(\cdot,L)=-w+F(\cdot,L)$，有
\[
      \frac{a}{u}=2w_0(X)+O_{H^{-1}}(u^{1/2-\epsilon}),\qquad
      \frac{L-X}{u}=2Q_0\big(w_0-F(\cdot,X)\big)
                                 +O_{H^{-1}}(u^{1/2-\epsilon}).
\]
在这两式左边各空间导数本有 $O(u^{-1})$ 的界。因此对 $u$ 与 $u/2$ 两个左边之差在 $H^{-1}$ 及任意高阶之间插值，再按倍比求和，得同样收敛在任意 $C^j_y$ 中成立，允许 $\epsilon$ 任意小损失。这两个极限给出了 $w_0$ 沿 $X$ 及横向的全部分量，故 $w_0$ 是光滑的。特别
\[
             a/u=-2\kappa_0+O_{C_y^\infty}(u^{1/2-\epsilon}),
                          \qquad\kappa_0\ge0                         \tag{95}
\]
与 (74) 一致。整个过程尚未使用 $\kappa_0$ 的正下界。

### 14.2　用真空主项恢复时间锥导数

现在在 $\kappa_0>0$ 的标签紧区内工作，所有局部估计取稍大紧区仍有正常数下界。对倍比条带 $u\asymp r$，写 $s=u/r,\ D_s=\partial_s$。范数的时间积分均取 $ds$，因此
\[
       \|D_s h\|_{L^2_sL^2_y}=O(r^{1/2}),\qquad
        \|h-h_0\|_{L^\infty_s C_y^j}=O_{j,\epsilon}(r^{1/2-\epsilon}).
\]
由 $\operatorname{Ric}_{ij}=0$ 解出二阶时间项，
\[
     a\partial_u^2 h_{ij}
       =\mathcal A_{ij}(\partial_yP,P,1)
             + O_{\rm alg}\big(aP^2,\ P(L,\cdot)P\big).              \tag{96}
\]
$\mathcal A$ 为线性组合，系数都是 $h,\omega$ 及其空间导数（至多二阶）和 $g^{-1}$ 的光滑函数。$O_{\rm alg}$ 表示有限个同样系数的张量积与缩并，不是只在零阶的界。核对主项可写
$\Gamma^u_{ij}=-aP_{ij}+\text{空间项}$，
$\Gamma^k_{ij}=L^kP_{ij}+\text{空间项}$。纯二次项除 $\partial_u a=-2P(L,L)$ 外，来自一阶联络的乘积。两个空间上标相乘时两个 $L$ 必缩并到 $P$ 上；有一个时间上标时，要么用 $\Gamma^u_{ij}$ 的 $a$，要么用 $\Gamma^u_{ui}$ 的 $P(\cdot,L)$。迹乘积中 $\Gamma^\mu_{u\mu}\Gamma^u_{ij}$ 亦有 $a$。故得 (96)。

先把所有二次项粗估。由 (95)，$r/a$ 及各空间导数一致有界。(96) 乘 $r^2/a$，交换空间导数到测试函数、二次项只用 $L^1$，得
\[
          \|D_s^2 h\|_{L^1_s H^{-m}_y}\lesssim1,\qquad m>5/2 .
\]
这里最坏的二次项为 $r^{-1}|D_s h|^2$，已经有界。带内用时空截断，对 $\|D_s h\|_{L^2_s H_y^N}^2$ 先把所有空间导数移到一边，再作一次 $s$ 分部，让未作时间微分的一边取 $h-h_0$。由上式与 $C_y^{2N+\lceil m\rceil}$ 界，得
\[
     \|D_s h\|_{L^2_s H_y^N}^2=O_{N,\epsilon}(r^{1/2-\epsilon}).
\]
截断微分项也只需 $L^2_sL^2_y$。再在最初的 $L^2_sL^2_y$ 和任意高阶之间插值，用空间 Sobolev 嵌入，得任意 $j$
\[
          \|D_s h\|_{L^2_s C_y^j}
                           =O_{j,\epsilon}(r^{1/2-\epsilon}).         \tag{97}
\]

因此 (76) 可按任意空间阶自 $0$ 积分到 $u$，求和 (97) 得 $w-w_0=O_{C_y^\infty}(u^{1/2-\epsilon})$。特别 $P(L,\cdot)$ 现在逐点光滑范数一致有界。重用 (96)，此时二次项只剩 $O((D_s h)^2)$ 或有界系数乘 $D_s h$，故
\[
       \|D_s^2 h\|_{L^1_s C_y^j}
                    +\|D_s h\|_{L^\infty_s C_y^j}
                        =O_{j,\epsilon}(r^{1/2-\epsilon}).
\]
最后以 (76)、(96) 同时递推 $s$ 导数。对 $a/r$、$(L-X)/r$ 的一次 $s$ 导数无需损失，直接用 $w$ 代入它们的横截方程。每次递推 $D_s w$ 的右边为有界系数乘 $r,D_s h,\partial_yD_s h$ 及 $wD_s h$ 的组合，故保阶。得到 (75) 全部锥导数及 (74) 的尺度估计。

综上，若在一个内紧完整流的饱和开带上 $\kappa_0$ 有统一正下界，则定理 10.1 的局部 Killing 结论在 (94) 下成立。这里若只知 $\kappa_0$ 在一点正，仍需 §10 的原始全锥条件，因为在零集附近 (96) 不能再用 $r/a$ 的统一界。先把 $u$ 乘依标签而变的因子会使纯标签导数混入未知的横截导数，所以不能预先这样换时间。


## 15　退化带二次尺度的加强，完全不改时间

又可得到比 (81) 更强的事实。仍取 §10 的全锥条件，$W^{1,2}$ 假设也可换成横截方向任意正 Hölder 阶。具体只要
\[
                  h-h_0=O_*(u^\beta),\qquad 0<\beta<1.              \tag{98}
\]
横截的正幂零阶余量与全锥次幂损失界可插值得到 (98)，同 §10.2。此假设也涵盖 §10 的原条件，取 $\beta<1/2$ 即可。以下用到所有角向真空方程。

首先，(76) 的抵消使 $P=O_*(u^{\beta-1})$ 仍可积，故 §10.2 的全部结论成立，$1/2-\epsilon$ 改为 $\beta$ 即可。§10.3 中 $b=O_*(u)$，故乘 $B$ 仍为小量；同样取得 $\chi_0=0,\ \mathcal L_X\vartheta=d\kappa_0$。因此非退化分支的局部 Killing 结论保持。在退化分支有下面的精确加强。

**命题 15.1。** 在 $\kappa_0\equiv0$ 的带上，原来的 $u$ 已满足
\[
           a=O_*(u^2),\qquad \mathcal L_Xh=O_*(u),\qquad
                \chi,\Theta=O_*(u).                                 \tag{99}
\]
所以 §11.2、§11.3 可直接用 $u$ 代 $v$，不需要 (79) 的积分或 (81) 的换时。

**证明。** 在 $X=\partial_x$ 的固定流盒内，以 $A,B$ 表其余两标签坐标，$i,j,k$ 仍是所有三标签。设对 $\beta\le\lambda<1$ 已有
\[
               a=O_*(u^{1+\lambda}),\qquad Xh=O_*(u^\lambda).         \tag{100}
\]
这里 $Xh$ 是坐标分量导数，该表述与 (99) 一致，因为 $X$ 在此坐标为常向量。初始 $\lambda=\beta$ 由 $a_u=-2\kappa$ 与 $\mathcal L_X h_0=0$ 给出。还始终有 $L-X=O_*(u),\ h_{ix}=O_*(u),\ P_{ix}=O_*(1)$。

关键为
\[
              \operatorname{Ric}_{AB}
                       =2X P_{AB}+O_*(1+u^{\lambda+\beta-1}).         \tag{101}
\]
这里 $X$ 在 $u>0$ 亦固定为 $\partial_x$，没有把它换成 $L$。由联络公式
\[
 \begin{split}
 \Gamma^u_{AB}
     &=-a P_{AB}+\tfrac12 X h_{AB}+O_*(u),\\
 \Gamma^k_{ij}&=L^kP_{ij}+G^k_{ij},\\
 G^k_{ij}
     &=\tfrac12 Q^{kl}(\partial_i h_{jl}+\partial_j h_{il}
                                  -\partial_l h_{ij})
                     +\tfrac12 L^k(\partial_i\omega_j+\partial_j\omega_i).
 \end{split}
\]
故 $\partial_u\Gamma^u_{AB}$ 与 $\partial_k\Gamma^k_{AB}$ 各给一个 $XP_{AB}$，其余为所列误差。另一个微分项 $-\partial_A\partial_B\log\mu$ 有界。联络迹乘积中，$\theta\Gamma^u_{AB}$ 符合所列误差，$\Gamma^k_{AB}\partial_k\log\mu$ 的大项含 $P_{AB}L\log\mu=O_*(u^{\lambda+\beta-1})$。这里密度按该流盒记且 $X\log\mu_0=0$，$\mu$ 只由屏幕块和固定 $\omega$ 决定，屏幕架随 $x$ 的导数只多 $h_{xi}=O_*(u)$。无迹乘积中，带 $\Gamma^u_{Ai}$ 的部分乘 $P$ 至多为同一阶，两次带 $\Gamma^u_{ui}$ 则有界。剩余 $\Gamma^k_{Al}\Gamma^l_{Bk}$ 的 $P^2$ 项含两次 $P(\cdot,L)$，有界；混合项用
\[
             L^k G^l_{Bk}=O_*(u^\lambda)+O_*(1)L^l
\]
即得。这验证 (101) 的全部项，特别没有把通常发散的裸 $P_{AB}$ 当有界。

置 $\lambda'=\min(1,\lambda+\beta)$。真空与 (101) 给
\[
          X h_{AB}=2\int_0^u X P_{AB}(s)\,ds=O_*(u^{\lambda'}),
\]
$X h_{ix}=O_*(u)$ 已知。由 (77) 又有 $\chi,\Theta=O_*(u^{\lambda'})$，因为 $aP=O_*(u^{\lambda+\beta})$。再用 (80)，此时
\[
               K=O_*(1+u^{\lambda'+\beta-1}),\qquad
          \partial_u a=2\Theta+2\int_0^u K\,ds=O_*(u^{\lambda'}),
\]
所以 (100) 提升到 $\lambda'$。有限次后即 (99)。证毕。

这个改进说明，在退化分支决定时距的二阶已经在原仿射零坐标出现。§11 的换时公式仍能标出二次系数的几何来源，但只用横截约束和两条光学迹时才需要那一步。另一方面，§13 的强反例恰好满足 (99)，说明即使再提高局部 Taylor 阶，退化局部带障碍也不自动消失。


## 16　闭生成元带上的横向几何与退化系数

在 §15 的退化情形，另设一小带为圆周纤维化，$X$ 的周期为光滑函数 $2\pi l(z)$。取 $Y_0=lX=\partial_x$，$x$ 周期 $2\pi$，$z^A$ 为横盘坐标，令 $\widetilde u=l u$。在本节前两小节将 $\widetilde u$ 暂记为 $s$，把所有 (73)–(80) 的量用新坐标计算并暂略波浪。于是
\[
     \omega=dx+\omega_A(x,z)\,dz^A,\quad h_0=q_{AB}(z)\,dz^A dz^B,
        \quad W_A=\partial_x\omega_A .
\]
新 $h(s)=h_{\rm old}(s/l)+2s\,\omega\,d\log l$，最后乘积按对称积。$a=O_*(s^2)$ 仍成立，因为 $Xl=0$、$L_{\rm old}-X=O_*(u)$，但新切片未必类空。以下计算不用其符号。$P_{xA}$ 的极限记 $r_A$，$P_{xx}=O_*(s)$。由 (74)，
\[
        \sigma_A=\vartheta_A=r_A+\tfrac12W_A,\qquad
          \partial_x\sigma_A=0 .
\]
本节 $\sigma$ 表示屏幕一形式的极限。$D$ 为 $q$ 的联络，横向升降用 $q$。

### 16.1　未预设角向横截导数极限的视界方程

有
\[
           \operatorname{Ric}(q)_{AB}
                  =2\sigma_A\sigma_B+2D_{(A}\sigma_{B)} .            \tag{102}
\]
证明如下。按 §15 计算 $\operatorname{Ric}_{AB}$，此时 $\lambda=1$，必须保留常数项。在目标横盘点用 $q$ 的正规坐标（整个圆周使用同一张横盘图）。$\partial_s\Gamma^s_{AB}$ 给
\[
         \partial_x P_{AB}-\partial_A r_B-\partial_B r_A
                            +O(s^\beta)
\]
因为 $a=O_*(s^2)$，$L^C=O_*(s)$，且在该横盘点 $q$ 的一阶导数为零。$\partial_k\Gamma^k_{AB}$ 给
\[
      \partial_x P_{AB}+\partial_C\Gamma(q)^C_{AB}
                   +\partial_{(A}W_{B)}+O(s^\beta),
\]
由 $G^C_{AB}(0)=\Gamma(q)^C_{AB}$，$G^x_{AB}(0)=
-\omega_C\Gamma(q)^C_{AB}+\partial_{(A}\omega_{B)}$。迹微分项给 $-\partial_A\partial_B\log\sqrt{\det q}+O(s^\beta)$。迹乘积在此正规点为 $O(s^\beta)$，含裸 $P_{AB}$ 时须用 $\partial_x\log\mu=O_*(s)$。余下负的联络乘积中，唯一非小的两项分别来自 $\Gamma^s_{As}\to-\sigma_A$ 与 $\Gamma^x_{Ax}\to\sigma_A$。大项 $\Gamma^x_{AB}=O(s^{\beta-1})$ 总与 $O(s)$ 的 $\Gamma^C_{Ax}$ 相配。故
\[
   0=\operatorname{Ric}(q)_{AB}
            +2\partial_xP_{AB}-2D_{(A}\sigma_{B)}
            +2D_{(A}W_{B)}-2\sigma_A\sigma_B+O(s^\beta).
\]
在**每个正 $s$** 先按圆周平均，$\partial_xP_{AB}$ 和 $W_A$ 的平均都严格为零。再令 $s\downarrow0$，得 (102)。特别有
\[
                 \partial_x(P_{AB}+D_{(A}\omega_{B)})=O(s^\beta),
          \qquad K_q=|\sigma|^2+D\cdot\sigma .
\]
这给出传统退化视界方程在此弱横截情形中的推导。没有假定 $P_{AB}$ 有界。

### 16.2　从类空切片得到一个额外不等式

用横线表示 $x$ 平均。由 (80)，$K=K_0+O(s^\beta)$，因为 $\chi=O_*(s)$。又
\[
        \Theta=\partial_x\log(\mu/\mu_0)
                       +s\operatorname{div}_{\mu_0}L_1+O(s^{1+\beta})
\]
其中 $L_1=\alpha_0-\beta_0$。因此
\[
       \overline{a/s^2}\longrightarrow
         \overline{\sigma(\beta_0-\alpha_0)
                                     -\operatorname{div}_{\mu_0}\beta_0}
                   =2|\sigma|^2-D\cdot\sigma .
\]
最后一步用 $\alpha_0^A=-\sigma^A,\ \beta_0^A=\sigma^A-W^A$，$\mu_0=\sqrt{\det q}\,dx\,dz$，散度中的 $\partial_x$ 项平均为零。事实上 $a/s^2$ 有逐点极限，因为 $a_s=-2\kappa$、(80) 及上节的 $\partial_x P_{AB}$ 给出 $\Theta/s$ 的极限。核验末句，$\partial_x h_{AB}/s$ 由积分 $\partial_xP_{AB}$ 收敛，$\partial_x h_{ix}/s$ 的极限亦已知，从而 $\partial_x\log(\mu/\mu_0)/s$ 收敛。

回到原始的 $u=s/l$，有
\[
 \frac{g^{-1}(du,du)}{u^2}
         =\frac{a}{s^2}+\frac2s L(\log l)+Q(d\log l,d\log l).
\]
取平均后利用 $\overline{L_1^A}=-2\sigma^A$、原切片类空及 (102)，得到
\[
                    |d\log l-2\sigma|^2\le K_q+|\sigma|^2.          \tag{103}
\]
故若在归一生成元坐标中 $K_q+|\sigma|^2<0$，这种完整圆周退化带不可能存在。对于 (87)，$l=R^2,\ q=dR^2+dz^2,\ \sigma=dR/R$，(102) 及 (103) 同时成立，原坐标中 $g^{-1}(du,du)/u^2\to-1/R^2$，与符号相符。


### 16.3　附加静态横向条件下的完整性检验

再假设 $d\sigma=0$。在横盘单连通覆盖写 $\sigma=d\log f,\ f>0$。则 (102)–(103) 立即给
\[
      D^2 f=\tfrac12 K_q f\,q,\qquad
       K_q=\frac{c}{f^3},\qquad |Df|^2=A-\frac c f,\qquad
           |d\log(l/f^2)|\le\frac{\sqrt A}{f},                       \tag{104}
\]
$c,A$ 为常数，$A\ge0$。确实对 Hessian 方程取散度并交换导数得 $f\,dK_q+3K_q\,df=0$。再微分 $|Df|^2$ 即得第三式。第四式是 (103) 代入的结果。$df\ne0$ 处沿 $JDf$ 的局部平移为 Killing 流，横向度量可写为
\[
                 q=\frac{df^2}{A-c/f}+(A-c/f)\,d\zeta^2 .
\]
这是横向几何的结论，§13 说明不能直接提升为内侧 Killing 场。

特别地，若该圆周纤维带的横向度量测地完整，且 $l$ 有统一上界，则只能 $K_q=0,\ \sigma=0$，$l$ 为常数。证明可在完整单连通覆盖上进行。若 $f$ 非常数，取 $df\ne0$ 点，沿单位梯度的正反向积分线均为单位速测地线。若 $c\le0$，沿负方向 $f$ 至少线性下降，未遇临界点即在有限长处趋零，矛盾。若 $c>0$ 则 $A>0$，沿正方向 $f\to\infty$，$df/ds=\sqrt{A-c/f}$。沿此线由最后一式
\[
        \frac{d\log l}{df}
             \ge \frac2f-\frac{\sqrt A}{f\sqrt{A-c/f}}
             \ge \frac1f-\frac{C}{f^2}
\]
在末段成立，故 $l$ 无界。矛盾。常值情形再用 (104) 即得结论。这里完整性是横向**视界**度量的条件，原始 AF 初面完备不自动给它。


### 16.4　不需要静态条件的一项带外阻碍

假设 (73) 适用于**整个**圆周丛 $p:S\to B$ 的共同厚度 $0<u<u_*$，横向基 $(B,q)$ 完备，$p$ 为真映射。设存在统一比较
\[
 c u^2\le-a\le C u^2,\quad |p_* L|_q\le C u,\quad
 |p_*V|_q^2\le C h(V,V)\quad(V\in\mathcal H),\qquad
            \mu_u(p^{-1}B_q(y_*,R))\le C(1+R)^N                      \tag{105}
\]
其中 $y_*$ 固定，最后一式亦可用任意次指数体积增长代替。则这样的真空度量不存在。这里不预设 $\sigma$ 为闭。

确实，一条因果曲线写作 $dy/du=\lambda L+V$，有
\[
             -2\lambda+(-a)\lambda^2+h(V,V)\le0 .
\]
故 $\lambda\le C/u^2$，$|p_*dy/du|_q\le C/u$。每段正 $u$ 紧区间中因果曲线不能向横向无穷逃逸，且 $u$ 为时间函数，所以开管自身整体双曲，切片 Cauchy。任一固定点靠 $u\to0$ 一向的因果未来在切片上的投影只到半径 $C(1+|\log u|)$，故四体积有限。另一方面取 $V=0,\lambda=1/(-a)$，积分线可向 $u=0$ 一直延续且固有时至少 $C^{-1/2}\int du/u=\infty$。由 R2-G §2 的中点体积比较（在该管自身运用）矛盾。

因此简单把 (87) 的有限横盘换成无边完整横盘，同时保持所有重标量一致且横向体积温和，仍构不出退化反例。在无限横盘真空模型里，若有这样的归一时间和横向控制，至少一个常数必退化。例如 $g=dR^2+dz^2+R^2(-2du\,dx+u^2dx^2)$ 在 $R\to\infty$ 恰有 $(-a)/u^2\to0$，又在 $R\to0$ 横向不完整。



## 17　本轮交接

**应优先复核的最短路线。** 若只读端头反例，§13 独立于大部分前文，只需 §12.3 的显式坐标。对于局部有利路线，§10.2–10.3 的光滑表面引力迹、§15 的角向递推和 §11.2–11.3 的换轨可独立阅读，不需 §9。完整的非退化刚性调用 §§4、6–9；固定正下界时又能以 §14 取代横截正则先验。它们都是本轮自行推导的候选，还需按普通同行标准复核，未作全面查新。

1. 物理侧。§§2–3 排除 Kasner 临界集只为可动薄集的弱出口。§§4–9 给秩一退缩带的刚性，包括不预设极限与对称、允许各阶微分次指数增长的情形。若采用其他席关于泛型无局部 KID 的论证，尚须按其精确初值假设及原 X 核对；这里的几何结论是不依赖泛型的真实局部 Killing 场。
2. 弱边界侧。§§10、14、15 给适配零横截下的分支。非退化分支回到前述刚性。退化分支本身强迫同一过去、无穷时距、在全局发展中还强迫带外无穷体积。§16 给闭生成元的二阶和横向限制。这些均未从一般弱图导出预设的饱和带、适配坐标或标签正则。
3. 反例侧。§12 给无局部 Killing 的显式真空光滑退化带，§13 去掉代数特殊性，在全部标量多项式意义下可完全一般。它们未构成原问题反例。尤其 §13 的解析侧向参数空间没有给 X 初值中的开性或非贫乏性。§16.4 还表明，最直接的完整横盘填充方式会被体积比较杀掉。
4. 下一步真正需要决定的是，退化开带外的巨大因果过去在 AF 真空中能否持续形成，或它必收到可由真正有限初值扰动改变的横向供给。另一个独立问题是一般弱图能否提取到适用的仿射带。不能只检验更多局部射流等式或把退化带的全部平坦阶数当作实际内部对称。原题未决。


**量词提醒。** §13 所否定的是对每个可延拓退化开带都成立的额外标量多项式恒等式，或每个此类带都带有局部 Killing 的主张。它既不否定带宽、射流大小、衰减速率等不等式，也不控制无穷远向一个出口传输信号的真实映射。§16.4 仅要求在整个开管内使用固有的因果关系，因此从头到尾没有用某个全局时空的最大线始终留在开管内这一额外假设。

2026-12-27 UTC 06:48:50 核对稿件，公式块左右各 230，未见重复编号。全程依负责人自然时间计，读数间隔不补。

2026-12-27 06:49:07 UTC 交 R5-C，按本轮统一轮界停，等待下一轮派单。
