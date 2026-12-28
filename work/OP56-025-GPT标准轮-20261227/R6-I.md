# OP56-025 R6 · I 席。通量、角片与初值扰动

2026-12-27 06:58:23 UTC 接 R6 派单，按负责人 R6-全局审视和席位说明末段，主攻约 06:59–07:59。目标走向一般真实真空有限扰动，优先去掉 R5-I 纯角高阶假设。原题、拓扑和剩余量词依 R1-全局审视。R5-I §§4–8 仍属条件候选。


## 1. 选择终截面后，可从对侧膨胀取得局部扭量和旋转通量

先攻不依赖纯角导的部分。旧稿 R5-I 的 $\chi_0$ 是对数径向形算子，本节另用**仿射**变量。设真空中一张从 AF 强凸球角片发出的光滑无焦入射零面，$k=\partial_x$ 为仿射生成元，角坐标 $y$ 随 $k$ 携带。每个角标可自己选择光滑终高 $f(y)>0$。令 $x=t f(y)$，$0\le t\le1$，新的 $k_f=\partial_t=f k$ 仍仿射。以后为简记将新标定写成 $k$，$L$ 为法于 $t$ 截面的另一未来零向，$g(k,L)=-1$。用 $G,J,dA,K$ 表截面度量、坐标密度、面积元、Gauss 曲率；$G$ 作为矩阵只是 $G_{\rm old}(t f(y),y)$，不需要 $\partial_y f$。用 $\chi,\lambda$ 表 $k,L$ 的屏形算子，$\theta,\mu$ 为迹，$a_A=-g(\nabla_Ak,L)$，$C=\operatorname{div}\chi-\nabla\theta$。约定两维 $*$ 在正向正交系中把 $(b_1,b_2)$ 变成 $(-b_2,b_1)$。

### 1.1 三个精确恒等式

由 R4-I (12) 和约束，
\[
 \partial_t(J\mu)=J(\operatorname{div}a+|a|^2-K),\quad
 a_t=-\theta a-C,\quad \theta_t=-|\chi|^2.                        \tag{1}
\]
令 $(e_1,e_2)$ 是沿 $k$ 屏平移的正交标架，$\alpha_A=\langle\nabla_A e_1,e_2\rangle$，$Z=\alpha-*a$。则
\[
   d\alpha=-K\,dA,\qquad Z_t=2*(\chi a),\qquad
     \partial_t(\mu\,dA)=d(2*a+Z)+|a|^2dA .                       \tag{2}
\]
这里 $d$ 仅为角外微分，$\chi a$ 作用于协向量。为核对，$\partial_t e_i=-\chi e_i$ 在坐标屏分量下成立；微分角联络得到
$\partial_t\alpha_A=\nabla_1\chi_{A2}-\nabla_2\chi_{A1}=(-*C)_A$。
而 $\partial_t(*a)=*a_t+\theta*a-2*(\chi a)$。前两式连 (1) 得到 (2)。这个消去角导的形式很有用，即使 $G$ 角向任意快速振荡，曲率密度在零面内部可通过 $a$ 和 $Z$ 以一次外微分表示，并且 $Z_t$ 没有角微分。

### 1.2 通量定理

以下按宏观单位 $\bar g=T^{-2}g$，角图固定在有界盘，$P\ge1$ 允许吸收固定次幂。假定 $f,f^{-1}\le P$，初截面标架、度量及逆一阶角导和旧 $a(0)$ 都 $\le P$。假定 $\theta(0)<0$，在终面 $J(0)/J(1)\le P$，并给出全段 $G,G^{-1}\le P$ 的**零阶**界，后面说明何时自动。取 $0\le\psi\le1$ 角内支，$\|\psi\|_{C^2}\le P$，只需
\[
                  \int \psi^2\mu(1)\,dA_1\le P .                 \tag{3}
\]
不要求绝对值上界或 $\partial f$ 界。则
\[
 \int_0^1\!\!\int\psi^2 |a|_G^2\,dA\,dt\le P,\qquad
        \|\psi(Z-Z(0))\|_{L^2_{t,y}}\le P .                       \tag{4}
\]
若初始标定固定即 $f=1$，还得到 $\|\psi\alpha\|_2\le P$。一般 $f$ 时，$\|\psi(\alpha+*_0 d\log f)\|_2\le P$，其中 $*_0$ 是初度量星算子。

证明。沿每条线，由 (1) 有
\[
 \int_0^1(1-t)|\chi|^2dt=\log[J(0)/J(1)]+\theta(0)\le\log P.       \tag{5}
\]
故 $Z-Z(0)=2\int_0^t *(\chi a)\,dr$ 在每条线上满足
\[
 \int_0^1|Z-Z(0)|^2dt
    \le P \int_0^1 |a|^2dt \int_0^1(1-r)|\chi|^2dr .
\]
这是平方后 Cauchy，再换序，不需未加权径向剪切的通量。置 $X^2=\int\psi^2 |a|^2dA\,dt$，用 (2) 分部得
\[
 X^2=\int\psi^2(\mu_1\,dA_1-\mu_0\,dA_0)
       +\int_0^1\!\!\int d(\psi^2)\wedge(2*a+Z)\,dt .             \tag{6}
\]
初 $\mu_0=\mu_{\rm old,0}/f$，在 AF 初球上为正，故其项非正。最后 $2*a+Z-Z(0)$ 的贡献至多 $PX$。初标架不变，$a(0)=a_{\rm old}(0)+d\log f$，因此 $Z(0)$ 的未知部分是 $-*_0d\log f$。用初度量再对 $\psi^2$ 作分部，仅用 $\log f$ 值域和初度量的一阶角导，得 $\le P$。由 (3) 关闭 (6)。以上都没有对实际长面资料求纯角导。$\square$

将 (3) 换为 $\mu(1)_+$ 的积分上界后，(6) 还给终面 $\int\psi^2|\mu(1)|dA_1\le P$；任意中间截面的 $\int\psi^2\mu(t)dA_t$ 都有双侧界。若 $f=1$，(4) 控制平移标架的角协变导，故也控制任意平移极化的角协变导通量；不要把它直接换成坐标角导。



### 1.3 实际初始归一的梯度

还可去掉 (4) 的初标定误差。设旧 $x$ 从 AF 初球按标准法向归一。新旧扭量关系为
\[
    a(t)=a_{\rm old}(x)+(I-x\chi_{\rm old}(x))\,d\log f ,
       \qquad x=tf .                                               \tag{7}
\]
用 $L_t=f^{-1}(L_{\rm old}+\nabla x+|\nabla x|^2 k_{\rm old}/2)$，以及截向量 $\partial_y+x_y k_{\rm old}$，直接求得 (7)。在初始 AF 短领 $0\le x\le c$，旧 $a,\chi$ 一致有界，$I-x\chi$ 可逆且在 $I$ 附近。这可由重标 AF Cauchy 局部存在在紧子环上得到。取 $t$ 长度 $\gtrsim(\sup f+1)^{-1}$ 的初段，用 (4) 得
\[
             \int\psi^2|d\log f|^2dy\le P .                        \tag{8}
\]
于是 $\|\psi\alpha\|_2\le P$ 对一般 $f$ 也成立。特别 $\mu(1)$ 的单侧积分界限制了各角标允许的**实际终止仿射高度**的起伏。

### 1.4 在真实延拓图内的两个观测量

若终截面被一张光滑类空片截出，设该片的未来单位法向为 $n$，二基形为 $K_n(X,Y)=g(\nabla_X n,Y)$，$\omega_f=-g(k,n)$。由 $n=k/(2\omega_f)+\omega_f L$ 有
\[
       \mu(1)={\operatorname{tr}_S K_n\over\omega_f}
                     -{\theta(1)\over2\omega_f^2}.                 \tag{9}
\]
这不需要类空片内截面的角曲率界。若末截面后仍可走 $\ell$ 的无焦仿射长度，则 $-\theta(1)\le 2/\ell$。例如在物理 AF 标定下 $\ell\gtrsim1/(P\omega)$，在本节重标后 $f\asymp1$ 对应 $\ell\gtrsim1/(PT\omega)$，$\omega_f\asymp\omega$，故第二项在 $\omega\gtrsim T$ 时至多 $P$。第一项可用类空片二基形的面积积分。延拓只有四维 $L^2$，不能直接在任何给定零面取其迹；需要实际的取样或另一个论证才可用此部分。

另有一条无迹估计。在固定较小延拓图卡内，令首达入射面上的每一条所选生成元有一可测的末点，允许各异的图卡时间。向过去均能在大图卡内保留一段**固定正图卡时间**，因为图卡中因果速度有一致界，向过去不触及上图边，且初球在图外。每条线向过去的屏面积只增不减。由 R3-I (36) 的投影换元，割前首次到达图在竖线上唯一，故在原物理单位
\[
       \int_{\rm 所选角标} J_{\rm term}(y)\,dA_{\rm init}(y)
                            \le C_{\rm chart}.                   \tag{10}
\]
这里 $J_{\rm term}$ 是相对初始面积的倍率。不同标签所选时段无重叠，单线只取一次，不假定大图全局因果凸。共轭端可截短后取极限。因此如果一个物理球半径 $T$ 的固定角帽整帽都到达同一紧图，平均面积倍率必须降到 $O(T^{-2})$。当 $\omega$ 只是 $T$ 的固定幂，不能同时假设整帽可见、帽宽 $\omega^{-o(1)}$、全帽 $J_{\rm term}^{-1}\le\omega^{o(1)}$。R5-I 的宏观帽只要求中心标签可见，故不与 (10) 冲突。



## 2. 允许退化至点锥顶点。角代价从逆面积幂降到对数

本节独立使用 (1)、(2)，不设全段 $G$ 一致非退化。重标后令初度量及逆、初标架一阶角导、$a_{\rm old}(0)$、$f^{\pm}$ 皆 $\le C$，初扩张 $\theta(0)<0$。只要求 $0\le t<1$ 光滑无焦。卷积估计中的常数均可取决于这些初始界。写
\[
 r=1-t,\quad w=-\log r,\quad m=-r\theta,\quad
 b=r\hat\chi,\quad j=J(t)/J(0),\quad
 \delta(t)=\frac{\text{最长主长度倍率}}{\text{最短主长度倍率}}.
\]
长度相对 $G(0)$。定义非负数（允许无穷）
\[
 {\cal L}(y)=1+\min\left\{
   -\log j(1),\quad
   \log\lim_{t\uparrow1}{j(t)\over(1-t)^2}
                    \right\}.                                    \tag{11}
\]
第二项对正则顶点是自然的顶点归一面积。以下最重要的不是 $\delta$ 的单点界，而是
\[
 \int_0^1\!\delta(t)\big(1+r^2|\chi|^2\big)\,dt
                            \le C{\cal L}(y).                      \tag{12}
\]
证明。由聚焦 $0\le m\le2$，且
\[
 |b|^2=m_w+m-m^2/2,\quad
 -(\log j)_w=m,\quad (\log(j/r^2))_w=2-m .
\]
故 $\int_0^\infty |b|^2dw\le2+\min\{\int m,\int(2-m)\}\le C{\cal L}$，又任一区间上的 $\int |b|^2dw\le2+\tfrac12 |I|$。二维无迹对称矩阵的特征值差为 $\sqrt2|b|$，故
\[
   \log\delta(t)\le\int_0^w\sqrt2|b|
      \le\min\{\sqrt{w(w+4)}, C\sqrt{w{\cal L}}\}.
\]
于是 $e^{-w}\delta\le e^2$，而 $w\ge C_0{\cal L}$ 时 $e^{-w}\delta\le e^{-w/2}$。又 $r^2|\chi|^2=m^2/2+|b|^2$ 在单位 $w$ 区间上积分一致有界，得 (12)。该估计同时解释 §1.2 的零阶要求：若 $\log j(1)^{-1}=o(\log\omega)$ 且 $w$ 最后只到 $O(\log\omega)$ 的有余量终高，直接用 Cauchy 得 $\sup\log\delta=o(\log\omega)$。精确到无余量端 $w=\infty$ 时不宜以此推上确界。

### 2.1 退化通量

对角内支 $\psi$ 保留终面通量
$M=\limsup_{t\uparrow1}\int\psi^2\mu(t)dA_t$。
假定有限（有上界即可），则
\[
 X^2:=\int_0^1\!\!\int\psi^2|a|^2dA\,dt
 \ \le\ C\left[M_+ +\|\psi^2\|_{W^{2,1}_y}
                       +\int |d\psi|^2{\cal L}\,dy\right].        \tag{13}
\]
右侧还有可能无穷。证明先止于 $t_*<1$。置
$A(t,y)=(J(t)|a|_G^2)^{1/2}$。因为二维 $JG^{-1}$ 相对初度量的特征值与 $\delta,\delta^{-1}$ 可比，星算子是相应能量范数的等距，
\[
 |*a|_{\rm coord}\le C\sqrt\delta A,
 \quad |Z_t|_{\rm coord}\le C\sqrt\delta |\chi| A .
\]
故
\[
 \int_0^{t_*}\!(|*a|+|Z-Z(0)|)_{\rm coord}dt
       \le C\int_0^{t_*}\sqrt\delta(1+r|\chi|)A\,dt
       \le C\sqrt{\mathcal L}\,\|A(\cdot,y)\|_2 .                 \tag{14}
\]
将此式用于 (6) 后 Cauchy 吸收，初始 $d\log f$ 项用分部，不需给 $f$ 导数。取极限得 (13)。若存在初始 AF 短领则 (8) 随之成立。只有 $|d\psi|$ 支撑上需要 (11) 的控制，中心允许任意大的中途畸变。

### 2.2 顶点是真实内点的情形

设在初始切片上有一张正则凸支撑帽 $S\subset\Sigma\cap\partial J^-(p)$，未来顶点 $p$ 在光滑发展内。从 $S$ 向 $p$ 方向使 $k_{\rm old}$ 在初始片上归一，$f(y)$ 为相应的总仿射长，重标后 $c\le f\le C$。假定无端点共轭，$S$ 的初始投影坐标可取统一图，角点标架的**一阶**界由初始片和截面二基形给出。对 R3-I §§6、11 的支持点，入射前的 AF 长领给 $f\gtrsim1$，初扩张负定给 $f\lesssim1$；相切的强凸支持面给 $S$ 的外侧主曲率下界，点锥 Raychaudhuri 从 $p$ 回到 $S$ 给其和的上界，故两主曲率 $\le C$。此处只说在支持点成立，若需统一盘必须另证整盘或局部化代价。

正则顶点给 $M=0$。对每份固定光滑解，在 $\psi$ 支撑的紧子片用 $p$ 的正常坐标，$G=r^2(G_*+O(r))$，$G_*$ 光滑正定，$\mu=O(r^{-1})$，故 $\mu dA\to0$。这些非一致展开没有进入 (13) 的常数。若 $n$ 是 $p$ 处单位类时向量，$\omega(y)=-g(k_{\rm old},n)$，$\nu(y)$ 为方向球上的对应方向，则
\[
       \lim_{t\uparrow1}{j(t)\over r^2}\,dA_0
                           = f^2\omega^2\,\nu^*d\Omega .          \tag{15}
\]
因为 $\partial_y(f k_{\rm old}|_p)$ 沿零向的分量在 Gram 矩阵中不贡献。过去点锥的割前方向映到初片是单射，故 $\int_S \nu^*d\Omega\le4\pi$。由 $\log^+ x\le x$ 可得
\[
            \int_S{\cal L}\,dy\le C\left(1+
                       \int_S \log^+\omega(y)\,dy\right).         \tag{16}
\]
特别若 $\omega\le\Omega$，固定内盘上的 $X^2$ 与 $\|\nabla\log f\|_2^2$ 仅花 $C(1+\log\Omega)$。甚至只需在截断环带上控制正对数可积。这个点锥估计不需要在 $\Sigma$ 的任一邻域给出三阶界，不需要新资料，也不用假定弱延拓联络在过去零锥上有迹。



### 2.3 与 AF 质量的接合

在上节的真实过去点锥，保留 (6) 的初端项，且将 $\int d(\psi^2)\wedge\alpha(0)=\int\psi^2K(0)dA_0$ 移回左边。由 (7) 的 AF 短领，$a_{\rm old}(0)$ 与初段的 $a_{\rm old}$ 实为 $O(T^{-\sigma})$：初向量用 $\Sigma$ 法向加截面单位法向归一，初扭量只需 $K_\Sigma$；短段上也可用初始截面二基形（有界）和背景曲率（小量）求法向变化，见下。于是初项中 $d\log f$ 的 $L^2$ 代价由 $X$ 和 $T^{-\sigma}$ 支付，不必用 $\psi$ 的二阶导。得
\[
 X^2+\int\psi^2\,[\mu(0)-K(0)]dA_0
        \le C\int |d\psi|^2{\cal L}\,dy+\tfrac12 X^2
                           +CT^{-2\sigma}\int\psi^2dy .           \tag{17}
\]
(7) 所需的 $a_{\rm old}$ 初段界不由二基形的角导得到：初始 $L$ 沿 $k$ 作全平移记 $L_*$，$g(L_*,Y)$ 对角 Jacobi 场 $Y$ 的二阶仿射导为曲率乘 $L_*,k,Y$，初值零，初导为初扭量带符号。故在无焦短领内它及一次导都是小量，投影 $L_*$ 为当前零法向也只改动小量。这样不需要 $S$ 的三阶导。

若初外向主曲率为 $\kappa_1,\kappa_2>0$，$H=\kappa_1+\kappa_2$，则 $\theta(0)=-f(H+O(T^{-\sigma}))$，$\mu(0)=(H/2+O(T^{-\sigma}))/f$。由 $-\theta(0)\le2$ 和 Gauss，
\[
 \mu(0)-K(0)=\frac{(\kappa_1-\kappa_2)^2}{4}
        +\frac{H}{2f}\left(1-\frac{fH}{2}\right)+O(T^{-\sigma}).
\]
括号下界 $-CT^{-\sigma}$。因而 (17) 同时控制向量场旋转、初始无迹曲率和离最迟聚焦高度的亏量。若光滑无割过去点锥的**整个**初始截面均处于这一 AF 环带、满足这些凸性控制，则直接把 (1) 在闭截面上积分和用 Gauss–Bonnet，不依赖全局标架。二球情形
\[
 X^2+\int\mu(0)dA_0=4\pi ,
\]
从而 $X^2$ 和两项非负亏量的积分都是 $O(T^{-\sigma})$。这条全截面推论不覆盖有割迹的锥。尤其不宜把割点处竞争面的负膨胀符号直接当作全锥的界；趋近焦端时对侧膨胀乘面积的积分未必由逐点符号决定。

## 3. 转回真实 AF 脉冲，改在正测度标签上用低阶通量

自 07:21 UTC 转入实际响应。下面另给一条路线，目标在两份真解已有开带时只用低阶几何，消除 R4-I §6 的随 $d$ 增长的角阶和 R5-I §4 的高阶输入。固定光学带存在仍是额外要求。主想法为仿射短坐标零阶差能量减去平移的初极化，余项只在 $L^2$ 检验。极化角导从 (4) 取得。观测端按每条轨道入口的短仿射参量分别重标，可不比较 $p_4$ 或两解双零坐标的差。下文全部用有限扰动之差。



### 3.1 低阶开带的假定

第一版用 $\log T=o(\log\omega)$，$P=\omega^{o(1)}$，R4-I (14)–(16) 的 $s,A_j$，$d$ 为任意充分大固定数。用 R5-I (3) 的短仿射坐标，在共同的长边出发，记 $h=H e^{-w}$，$q=s h$，$H\le P$，$W\le P$，$h(W)\ge1/(P\omega)$。在内角帽宽至少 $P^{-1}$ 的 $0\le w\le W,0\le t\le 2$ 上，两份真实真空光滑解均满足
\[
 \begin{split}
 &g=-2q\,dw(dt+T_{\rm dr}dw)+G(dy-B dw)^2,\quad
 L=\partial_t,\quad k=\partial_w+B\partial_y-T_{\rm dr}\partial_t,\\
 &|G^{\pm}|+|\partial_yG|+|a|+|\partial_ya|
                  +s^{-1}(|\lambda|+|\partial_y\lambda|+|\partial_t\lambda|)
                 \le P ,\\
 &\varphi(w)=1+\sup_y|\chi_0(w,y)|,\qquad
                         \int_0^W\varphi^2dw\le P.                \tag{18}
 \end{split}
\]
$T_{\rm dr}$ 是短漂移，区别于 AF 半径 $T$。$B,T_{\rm dr},(T_{\rm dr})_t$ 在 $t=0$ 为零。$\chi_0$ 是长边重标形算子。使用 (18) 的代价是保留了两解**实际开带**和径向平方积分内的角上确界。特征传递部分没有二阶角几何输入，不要求对 $\chi_0$ 求角导。观察者检验另在光学坐标使用二阶角导，见 §5。R5-I 改用每线平方积分和仅给原面高阶纯角界，两条各有侧重。

以下 $D_\Delta=(f'-f)/A$ 简写为 $\dot f$，$A=A_j$，撇号指真实扰动后发展，点在本节绝不表示初值参数导数。$a,\chi,\lambda,\theta,\mu,\tau,\sigma$ 依 R5-I §2。归一化后的同点差允许单独无界，目标为
\[
 \left\|\dot\lambda
       -J_0^{-1/2}e^{(0)} U_{\rm in}(t,y)
                              (e^{(0)})^{-1}\right\|_{L^2(w,t,y)}
                      \le P\sqrt s ,                             \tag{19}
\]
其中 $e^{(0)}(w,y)$ 是长边屏平移标架，$J_0=J(w,0,y)$，$U_{\rm in}=\sqrt{J_0(0)}\,(e^{(0)}(0))^{-1}\dot\tau(0,t,y)e^{(0)}(0)$ 取无迹主项。取 $0\le t\le1.1$ 和内缩角帽。为使 (19) 直接可复核，下面将初值更精确地定义为代数标架中的差，各写法只相差 $sP$ 的归一化误差。$U_{\rm in}$ 及其一角导 $\le P$，脉冲峰的子段上模至少 $P^{-1}$，$0\le t\le.4$ 上至多 $P\omega^{-1}$。这些均由有限串的真实短界面给出，见 R5-I §9.2。

### 3.2 零角阶变量

为免高阶平移标架进入未知量系数，取 $e=G^{-1/2}$ 的代数标架，$u=\sqrt{J_0}\,e^{-1}\tau e$。令 $\Omega=e^{-1}D_ke$，$\Omega_0=\Omega(w,0)$，皆为普通斜对称矩阵。根据 R5-I (4)、(6)、(7)，有
\[
 \begin{split}
 G_t=2G\lambda,\qquad &\mu_t=-|u|^2/J_0-\mu^2/2,\qquad
 a_t=\operatorname{div}\tau-\tfrac12\nabla\mu-\mu a,\quad B_t=-2q a^\sharp,\\
 k u &=
 q\mathcal P(\partial a-\Gamma a+a^2)
  +[(T_{\rm dr})_t-(\theta-\theta_0)/2]u
      -\tfrac12\mu\sqrt{J_0}\,e^{-1}\sigma e-[\Omega,u].           \tag{20}
 \end{split}
\]
$\mathcal P$ 包括 $\sqrt{J_0}$、标架和去迹。$\Omega$ 是 $\chi,\partial B$ 的线性组合，系数为 $G$ 光滑函数。$\chi,T_{\rm dr}$ 由 R5-I (4) 在 $t$ 向积分，$K=\operatorname{div}a-D$，其中
\[
 D_t=-\mu D-2\lambda:\nabla a-2a\cdot\nabla\mu
                                  -2a\cdot a_t-2\mu|a|^2 .
\]
初 $D(w,0)$ 未在 (18) 直接给出，可能含 $K(0)$ 二阶角导。为只用一阶角条件，要另处理这一点。以下第一版先用可直接测量的初长边 $K(0)$ 的零阶界 $\le P$，其后给出替代。这样 $D$ 受控，由 (18)、(20)
\[
 \begin{split}
 |\chi-\chi_0|+|\Omega-\Omega_0|
  +|T_{\rm dr}|+|(T_{\rm dr})_t|+|\partial_w u|&\le Ps\varphi,\\
                   |B|+|\partial_yB|&\le qP .
 \end{split}                                                      \tag{21}
\]

令 $U_{\rm in}=\dot u(0,t,y)$，取 $e^{(0)}(0,y)=e(0,0,y)$。$F_0$ 为
$\partial_w F_0=-[\Omega_0,F_0]$，$F_0(0)=U_{\rm in}$。则 $|F_0|\le P$，$\partial_t F_0$ 同界，且
\[
                    \|\sqrt h\,\partial_y F_0\|_{L^2(w,t,y)}
                                     \le P .                     \tag{22}
\]
这是平移通量的用处。沿长边代数标架 $e(w,0)$ 与平移标架 $e^{(0)}$ 的旋转角的角导数，等于各自角旋转联络的差。前者由 $\partial_yG$ 控制，后者用 (2) 的 $Z_w$，$a(w,0)$ 的通量和径向平方界。具体在 (18) 的强假设下直接得 $\sup|\alpha|\le P$，取 $\partial_y e^{(0)}$ 再用初始极化的一角导即可。单独证明 (22) 时可用 §1 的扭量和旋转 $L^2$，由 $h\,dw=dx$ 转成当前权。这里不用 $\partial_y\Omega_0$。

令 $U=\dot u-F_0,\ b=\dot a$，$\mathcal Q=\{F>0\}$，选
\[
 F=F_{\rm init}(y)-\eta w-t-P_0s\int_0^w\varphi,\qquad
                \eta=.05/(1+W).
\]
$F_{\rm init}=1.8$ 在内核，在较大盘外为零，$|\partial_y F_{\rm init}|\le P$，$P_0$ 取足以控制 (21) 的次幂量。于是 $k'F\le-\eta/2$，$F_t=-1$，$F\ge c>0$ 在所测内核 $t\le1.1$。用
\[
 E^2=\sup_w\|\sqrt F U(w)\|_2^2+
                         \int_{\mathcal Q}(|U|^2+q|b|^2) .
\]
初 $U(0)=0,b|_{t=0}=0$。只需在这张向内缩的角帽作积分，不另设真实解在环面上的界。



### 3.3 初曲率项可换成径向迹的单个角导

上述 (21) 只需 $K(w,0)$ 有界；不要求其角导。为准确说明 §3.1 的“一角阶”，允许以下任一替代：

* $h(w)|K(w,0)|\le P\varphi(w)$，或用长面迹方程等价替换为 $|\partial_w\mu(w,0)|\le sP\varphi(w)$；
* $\sup_y\int_0^W|\partial_y\theta_0(w,y)|dw\le P$，并保留初角点 AF 曲率界。

第二条由 (2) 推第一条的更强版。在 $k=\partial_w$ 的长边归一，非仿射系数 $-1$ 无角导，故 (2) 的 $Z_w=2*(\chi_0a)$ 仍成立。取外微分有
\[
  d Z_w=2\big[\chi_0:\nabla a
      +(-a_w-\theta_0 a+\nabla\theta_0)\cdot a\big]\,dA .
\]
$\partial_w(|a|^2dA)$ 吸收 $a_w$，其余只用 (18) 和第二条。故 $dZ$ 有界，再用 $d\alpha=-K\,dA$。第一条用于 (21) 时把 $D(w,0)$ 保留为可能 $P\varphi/h$ 的项，因它只随 $q$ 出现，及其 $t$ 向差仍带这个系数乘 $\dot\mu$ 的积分，下节的旧源于是多 $sP\varphi$，可照用。若只用 (18) 而不加上述任一条件，则目前不能断言 (21) 成立。

## 4. 真解的零阶差能量

写 $\|\cdot\|_2$ 为 $\mathcal Q$ 的体范数，若下标 $w$ 则在该层的 $t,y$ 截面。由 (20) 的 $G,\mu$ 方程及代数标架，逐 $w,y$ 有
\[
 |\dot G|+s^{-1}|\dot\mu|\le P\int_0^t|\dot u|,\qquad
 |\dot\lambda|\le P(|\dot u|+s|\dot G|+|\dot\mu|) .               \tag{23}
\]
常数指数只出现 $\exp(sP)$。前式因长边同一，后式的 $s|\dot G|$ 来自度量标架的差乘旧 $\tau$。这种估计对任一向 $t$ 递减权也直接给加权 $L^2_t$ 界。

### 4.1 角导数如何在差式中消去

本节只需 R5-I §5 的零阶配对，另将 $\dot u$ 减去 $F_0$。记 $D'=D'^i\partial_i$ 表 $\operatorname{div}_{G'}(e' U(e')^{-1}/\sqrt{J_0})$ 中只微分 $U$ 的部分（本节不用此记号表示 $\operatorname{div}a-K$），$X=\|\sqrt q F\partial_y\dot G\|_2$，$M=\|\sqrt q F\partial_y\dot\mu\|_2$。则
\[
 \begin{split}
 X&\le P(\sqrt s+E),\qquad M\le Ps(\sqrt s+E),\\
 b_t&=D'U+L,\qquad
       \|\sqrt q F L\|_2\le P\big(\sqrt s+\sqrt s E\big).         \tag{24}
 \end{split}
\]
核对。未先估 $X,M$ 时，$L$ 的代价为
$P[\sqrt s(1+E)+sX+M]$，因新增 $D'F_0$ 用 (22)，连接高项是 $\tau\,\partial\dot G$，且散度符号系数差乘**旧解**一角导，不含 $\partial\dot u$。令 $H=(G')^{-1}\dot G$。由 $G_t=2G\lambda$
\[
 H_t=2e'\dot u(e')^{-1}/\sqrt{J_0}+\dot\mu I+\mathcal E,\qquad
       \|\sqrt q F\,\partial_y\mathcal E\|_2
                          \le Ps[X+\sqrt s(1+E)] .
\]
$H$ 是 $G'$ 自伴。对其取迹再角微分，对无迹部取主散度 $\partial_jH^j{}_i$，用 $b_t$ 式后对 $t$ 积分。对 $F H$ 的无迹部用二维散度椭圆估计，$\partial F$ 只花无权 $H$。故 $X\le P[\sqrt s+E+sX+M]$。最后
$\dot\mu_t=-(u'+u):\dot u/J_0-(\mu'+\mu)\dot\mu/2$。
角导落在 $\dot u$ 时改用 $H_t$ 并在 $t$ 分部；旧、新 $u$ 及其 $t$ 导 $\le sP$，得 $M\le Ps[\sqrt s(1+E)+X+M]$。联立即 (24)。此处乘积差若涉及标架与度量，用积分微分，正定域上线段始终有同样特征值界，不需先知道两解逐点相近。

### 4.2 未知的高角导只以短积分出现

对 (20) 求差，把 $-[\Omega_0,U]$ 留在左边，和自由平移方程相减，
\[
             k'U+[\Omega_0,U]
               =q\mathcal P'\partial b
                       +q\partial_i V^i+qL'+S .                  \tag{25}
\]
各项可以取成
\[
\begin{split}
 \|\sqrt q F L'\|_2&\le P(\sqrt s+E),\\
 \|\sqrt q (V,\partial_tV)\|_2&\le Ps(\sqrt s+E),\quad V|_{t=0}=0,\\
 \|\sqrt F S\|_2&\le Ps(1+E).                                     \tag{26}
\end{split}
\]
具体分解如下。

1. $T_{\rm dr},\chi$ 的齐次 $\chi_0$ 项由 R5-I (6) 的短 ODE 决定。它们的差及 $T_{\rm dr}$ 的差的 $t$ 导，含 $\chi_0$ 的部分至多 $P\varphi\int_0^t|\dot u|$，因为两解长边相同、系数只含 $G,\lambda$。这些差在 (20) 再乘 $\mu,u$ 或旧 $\partial_t u$，均带 $sP$。其余 $\chi_0$ 自系数由 (21) 或 $\dot\mu$ 控制。分离 $[\Omega_0,U]$ 后，涉及 $\dot G$ 乘 $\chi_0$ 的旋转差也另乘旧 $u$。$T'_{\rm dr}\partial_tF_0$ 亦有 $sP\varphi$ 界。这些全入 $S$，以 $\sup_w\|\sqrt F U(w)\|_2$ 及 $\int\varphi^2\le P$ 给第三式。如采用 §3.3 的弱版，初 $qD(w,0)$ 的乘积差同样入此类。
2. $q\mathcal P'\partial b$ 是 (20) 中唯一无 $t$ 积分的未知一角导主项。其系数变化乘旧 $\partial_y a$，还有 $\dot\Gamma a,\ \dot B\partial_y u,\ B'\partial_yF_0$，分别用 (18)、(24)、$B_t$ 和 (22)，全入 $qL'$。$\partial B$ 的差中，$q\int\partial_y b$ 乘 $u$ 的部分留给下一项。凡不含 $\partial_y b$ 的 $q$ 项至多由 $\dot G,\dot\lambda,\dot\mu,b$、$\partial_y\dot G,\partial_y\dot\mu$ 及其 $t$ 积分控制，以 (23)、(24)、$E$ 给第一式。此处旧、新 $a,\partial_y a$ 及 $G^{\pm},\partial_y G$ 的控制都是有用的。
3. 在 $\chi,T_{\rm dr},\partial B$ 中，$\partial_y b$ 只以
$\int_0^t C^i(t,r)\,\partial_i b(r)\,dr$ 出现，且外面带 $q$。先用 (20) 后的 $D_t$ 公式，把 $a\cdot a_t$ 写成 $|a|^2$ 的导数和零阶项，这样 $K$ 的差只含 $b,\partial b,\dot\lambda,\dot G,\partial\dot G,\dot\mu,\partial\dot\mu$。遇到 $\partial b$，作用系数只由 $G,\lambda$、其短积分及标架构成；它们的一角导有 (18) 控制。来自 $\partial B$ 的系数同样只含 $G$。这些积分在 (20) 一律乘 $sP$ 大小的 $u,\mu$ 或 $\partial_tu$。提取角散度后若导数打在最后那个 $\partial_tu$ 上，需要 $\partial_y\partial_tu$；对 $V_t$ 还需要 $\partial_t^2u$。**第一版补充旧解的** $|\partial_y\partial_t\lambda|+|\partial_t^2\lambda|\le Ps$，只用于乘漂移差的这一项。于是 $C^i$ 连同一次 $t$ 和 $y$ 导（把外乘量包括在内）为 $Ps$，积分内含未知 $b$ 而非其角导。这样给第二式，提取散度的低阶误差给第一式。



### 4.3 关闭通量

角移导所需的零阶算子只依赖一阶系数。具体在环面上延拓 $D'^i$，可以先在更大角盘把 $G',G_0$ 和 $J_0$ 的分量通过光滑映射延拓，再取代数标架。对 $D'$ 的符号逆，$R_j(y,\xi)=\xi_j(D'^i(y)\xi_i)^{-1}$，在单位频率圆作 Fourier 展开。按 R5-I (24) 的右量子化顺序，先乘各系数再施加角乘子，则有
\[
  \partial_j H=R_j D'H+R_{0,j}H,\quad
     \|R_j,\partial_t R_j,R_{0,j}\|_{2\to2}\le P .
\]
误差只含逆符号或 $D'^i$ 系数的一角导。代入 $H=FU$ 的延零（只在 $\mathcal Q$ 内使用真实解），
\[
       D'H=\partial_t(Fb)-F_t b-F L+D'^i(\partial_i F)U.
\]
先在原域内把 $q\partial V$ 和 $FU$ 配对后角分部。$V$ 在上边沿 $t$ 保持常值延拓，空截面处延零。因 $V(0)=0$，全条 $L^2$ 和一次 $t$ 导与 (26) 第二行同界，完全不用延拓的角导。配对 $R_j\partial_t(Fb)$ 后在固定条 $t$ 分部，无上下端项，$\partial_t R_j$ 有界。因此
\[
 \left|\int_{\mathcal Q} q F\,U:\partial_j V^j\right|
                         \le Ps(\sqrt s+E)^2 .                    \tag{27}
\]

最后用 $FU$ 配对 (25)，以 $q F J_0(G')^{-1} b$ 配对 (24)。主项因标架内积相消。$[\Omega_0,U]$ 精确不贡献。$k'F,F_t$ 均严格负，给 $P^{-1}E^2$；散度 $\operatorname{div}B'-(T'_{\rm dr})_t$ 的误差用 (21) 和 $\sup_w\|\sqrt F U\|_2$ 得 $\le PsE^2$。主系数及 $F$ 的角导误差由 $\sqrt q\le P\sqrt s$ 得 $P\sqrt s E^2$。$G'_t$ 亦有小量。其余用 (24)、(26)、(27) 得
\[
          E^2\le P(s+\sqrt s E+\sqrt s E^2),\qquad
          E\le P\sqrt s .                                         \tag{28}
\]
每一项可在任意前缀同样估，所以末边上确界的使用不产生顺序问题。

这给出 (19)。具体地 $\dot\lambda=e'\dot u(e')^{-1}/\sqrt{J_0}+\dot\mu I/2+O(Ps|\dot G|)$，在自由主项把 $e'(w,t)$ 换回 $e(w,0)$ 至多付 $sP$。后者把 $F_0$ 变回平移标架的常矩阵。误差 $L^2$ 界由 (23)、(28) 得到。同样
\[
 \|\dot G\|_2\le P,\qquad
     \|\dot G\|_{2,\ t\le.4}\le P(\sqrt s+\omega^{-1}).             \tag{29}
\]
这里全都限制在内核，(29) 的第二式源于初脉冲在早段几乎为零，非要求更早脉冲的数目有界。区别于 R5-I，(19) 不能拿来在指定一条无厚度轨道上直接点测。



## 5. 短矩的角最大估计，免除观察者在径向的同步

(19) 若只按入口相体积使用，则 $du_{\rm aff}=h\,dw$，角动量受控而初频率 $\Omega\le\omega<2\Omega$ 时，仍会多出一个 $\Omega h(w)$。若入口跨越宏观仿射长，可能丢掉全部增益。下面的角最大估计只付对数代价。其适用对象是**固定的短参数矩**，不声称得到了完整波形的最大函数。

固定 $\zeta\in C_c^\infty(0,1)$，取
\[
                 V_\zeta(w,y)=\int_0^1\zeta(t)U(w,t,y)\,dt .
\]
在内核更小角片上有
\[
       \left\|\sup_{0\le w\le W}|V_\zeta(w,\cdot)|\right\|_{L^2_y}
                                  \le P\sqrt s .                  \tag{30}
\]
同一结论允许被积项左乘右乘有界矩阵系数，条件是矩阵本身及一角、一次短导 $\le P$，$w$ 导 $\le P\varphi$。可特取 $G',e',J_0^{\pm1}$ 及其光滑组合。

### 5.1 径向分布式和角能量

在 $F$ 一致正的内片乘一个固定角截止，以下仍写 $V_\zeta$，并延零至角环面。先有
\[
 \sup_w\|V_\zeta\|_2\le P\sqrt s,\qquad
             \|\sqrt h\,\nabla_y V_\zeta\|_{L^2_{w,y}}\le P .      \tag{31}
\]
前式用 (28)，后式用 §4.3 的角算子分解（此处对截止后的 $U$，无须 $F$），将 $\nabla U$ 写成 $R(b_t-L)$ 和零阶项，$t$ 分部，$R_t$ 有界，使用 (24)、(28)，把界除以 $\sqrt s$。若带矩阵系数，它们在 $R$ 外面，分别求导即可。这样猜测的 $t$ 方向平均增益不依赖于跨截面相同的散度主符号。

第二个分解是
\[
  \partial_w V_\zeta=E_0+E_1,\qquad
  \|E_0\|_{L^1_wL^2_y}\le P\sqrt s,\qquad
  \|h^{-1/2} E_1\|_{L^2_wH^{-1}_y}\le Ps .                      \tag{32}
\]
对 (25) 作 $\zeta$ 矩。$[\Omega_0,U]$、$S$、$T'_{\rm dr}\partial_tU$（在 $t$ 积分分部）、矩阵系数的 $w$ 导皆入 $E_0$，由 $\varphi$ 与 (21)、(26)、(28)。$q\mathcal P'\partial b$、$q\partial_i V^i$、$q L'$ 入 $E_1$，对角分部仅击中一阶系数。$q/\sqrt h=\sqrt s\sqrt q$，正给 $s$ 的增益，$B'\partial_yU$ 同理。最后旧新解各自的一角导和 §3 的自由标架又给非常粗的
\[
               \sup_w\|\nabla_y V_\zeta(w)\|_\infty
                                      \le P(1+s/A) .             \tag{33}
\]
这里用 (18) 和 (2) 的点态版保证 $F_0$ 一角导。实际只需要该界是 $\omega$ 的某固定幂。

### 5.2 临界最大估计

用非齐次角二进块 $V_j$。各块初值都为零。逐 $y$ 对 $|V_j|^2$ 的全变差积分后换序，
\[
 \begin{split}
 \int \sup_w |V_j|^2dy
  &\le 2\sup_w\|V_j\|_2\,\|E_{0,j}\|_{L^1_w L^2_y}\\
  &\quad +2\|2^j\sqrt h\, V_j\|_2
                      \|2^{-j}h^{-1/2}E_{1,j}\|_2
     \le Ps .
 \end{split}
\]
首块用 $\sup h,W\le P$。累加至 $2^j\le\omega^{10}$ 只损 $O(\log\omega)$，余项用 (33) 和 $2^{-j}$ 可和。更一般若 (33) 有更高固定幂，只需随之改截止。证得 (30)。这里同一块的 $h$ 和 $h^{-1}$ 正好互消，不需要 $w$ 导数的强范数。

### 5.3 给观察者的矩阵

定义 $C=G\lambda$，旧新以同一仿射 $t$ 作差。由 (23) 和
\[
       \dot C =
        G'e'\dot u(e')^{-1}/\sqrt{J_0}
                       +O(Ps|\dot G|+P|\dot\mu|)
\]
及 $G'-G_0,e'-e(w,0)=O(sP)$，对任意两个固定光滑矩 $\zeta$ 有
\[
 \left\|\sup_w\left|\int \zeta(t)
          \big(\dot C-\mathcal P_0(w,y) U_{\rm in}(t,y)\big)\,dt
            \right|\right\|_{L^2_y}\le P\sqrt s,                 \tag{34}
\]
其中 $\mathcal P_0$ 指 $G_0 e^{(0)}(\cdot)(e^{(0)})^{-1}/\sqrt{J_0}$ 的矩阵映射，逆界为 $P$。这里有一处需要另做：$O(Ps|\dot G|)$ 不能直接把 (29) 换成上确界。可把 $s\dot G,\dot\mu$ 单独按 (31)–(33) 处理，或如下取额外的时间平滑；下一段给出具体核对。



具体地，(23) 背后的差系统是 $Z_t^*=M_1 Z^*+M_2\dot u$，$Z^*=(\dot G,\dot\mu/s)$，底值零。$M_i$ 为 $G^{\pm},u/s,\mu/s,J_0$ 及撇解的光滑矩阵函数。一次 $w$ 导至多 $P\varphi$：$G_w$ 用形算子，$u_w$ 用 (21)，$\mu_w$ 由 R5-I (4) 的对偶迹式
\[
       k\mu=q(\operatorname{div}a+|a|^2-K)
                         +(T_{\rm dr})_t\mu-\theta\mu .
\]
一次 $t$ 或 $y$ 导也至多 $P$。基解矩阵及一次参数导数保持这些界，因 $M_1$ 的非小项只由 $2G\lambda$ 中的 $\dot u$ 供给，而后者属 $M_2$；$M_1=O(sP)$。上面的大 $O$ 项精确为 $s M_3 Z^*$，$M_3$ 有同样界。交换两次短积分，就把剩余项的矩改写为 $s\int_0^1 M_4(t)\dot u(t)dt$，$M_4$ 有同样的一阶界，并在 $t=1$ 附近为零。虽 $M_4$ 未必在 $t=0$ 附近为零，(31)、(32) 分部的底边量为 $b(0)=T'_{\rm dr}(0)=0$，所以同一证明适用。$\dot u=U+F_0$，$F_0$ 点态 $\le P$，从而 (34) 成立。

取 $\zeta_-$ 为 $0<t<1/3$ 内非负光滑函数，积分为 1；取 $\zeta_+$ 在主脉冲内同样归一，支撑在 $f'_1$ 同号且模有正下界处。初标架极化 $P_T(st,y)$ 相对 $P_T(0,y)$ 的变化至多 $sP$，故在极化内核 $\|\int\zeta_+ U_{\rm in}\|\ge P^{-1}$，$\|\int\zeta_-U_{\rm in}\|\le P\omega^{-1}$。由 (34) 删去角测度 $\le P\sqrt s$ 的异常集后，**所有** $w$ 同时满足
\[
 \left|\int \zeta_-\Delta C\,dt\right|\le P A s^{1/4},\qquad
 \left|\int \zeta_+\Delta C\,dt\right|\ge A/P .                   \tag{35}
\]
此处 $\Delta C=C'-C$ 未除以脉冲幅度。即使入口高度依赖于角标且变化很快，也不必选择共同的末角切片。



## 6. 真实轨道用各自的入口仿射尺。两矩便够

07:38:36 UTC 第一版写入被交接打断，现分段重录。G 席正尝试以其全曲率方案去掉本节双零观察前提。

对每份真解分别换回光学坐标
\[
       x=H(1-e^{-w}),\quad v=sz,\quad t=D(w,z,y),\quad
       Q=D_z,\qquad
       g=-2Q\,dx\,dv+\widetilde G(dy-\beta dx)^2 .
\]
$D,\widetilde G,\beta$ 的关系是 R5-I (30)–(31)，$D(0,z,y)=z$，$D(w,0,y)=0$，$Q(w,0,y)=1$。此处不对 $D'-D$ 或 $\partial_zQ'-\partial_zQ$ 做任何小量估计。第一版作如下额外的**个别解**假设：

1. 光学条延至 $z=1.3$，$|D-z|=o(1)$，$Q^{\pm1}$、$D_y$ 至多 $P$，且 $\partial_y^i(Q,\widetilde G,\beta)$ 至 $i=2$ 为 $P$，$|\partial_z\beta|\le sP$，$|\beta|\le sP$。这部分只为观察者，系数 $P$ 无须控制 $D$ 的高阶短向导数。
2. (18)、(21) 及 §4.2 的旧解低阶补充成立。$y_*$ 在内核有 $P^{-1}$ 角余量，$x_*$ 在 $x(W)$ 前至少 $s^{1/2}/\omega^2$，$\omega$ 是两解共同的入射频率，入口角动量 $|p_*|\le P$。实际 $v=0$ 是无割首达带，两个发展中入口前史相同。
3. 为了 (21) 的 $w$ 变化检验，用 $|\partial_w D|+|\partial_w Q|\le Ps\varphi$。前式由 eikonal
$D_w+T_{\rm dr}(w,D,y)+B\partial_yD+q|\nabla D|^2/2=0$；微分 $z$ 后，因 $\partial_y Q$、$(T_{\rm dr})_t$、$B_t$ 受控，后式也自动成立。

### 6.1 用入口直线代替观测轨迹

用 $\tau$ 为固有时，$V$ 是单位切向量，$k_x=\partial_x+\beta\partial_y$，$L_v=\partial_v$，写 $V=x_\tau k_x+v_\tau L_v+Y$，$p=\widetilde G Y$，
$\mathfrak h=-g(k_x,V)=Qv_\tau$。则
\[
 2x_\tau\mathfrak h=1+|Y|^2,\qquad
 \partial_\tau\log\mathfrak h
       =x_\tau k_x\log Q+(a-d)(Y)
                    -\mathfrak h^{-1}\widetilde G(\widetilde\chi_3Y,Y).
\]
最后一式用 $\nabla_{L_v} k_x=Qd^\sharp$，$a,d$ 是光学两扭量，由 $a+d=\partial_y\log Q$、$Q(a-d)^\sharp=-\partial_v\beta$ 有 $P$ 界。这里保留 $\mathfrak h$ 很重要，$p_4$ 不出现。由 $\partial_w\widetilde G$ 形算子和 (21)，
\[
            |k_x\log Q|+|\widetilde\chi_3|\le P\varphi/h .
\]
先停在任一自洽界 $\mathfrak h/\omega\in[1/2,2],\ |p|\le P$ 或几何边沿失效时。停前 $|p_\tau|=\frac12|\partial_y g(V,V)|\le P$，$\Delta x\le Ps/\omega^2,\ |\Delta y|\le Ps/\omega$，故 $\Delta w\le Ps/\omega$。利用 $\int\varphi^2\le P$，
\[
 \left|{\mathfrak h\over\omega}-1\right|\le P\sqrt{s/\omega},
 \qquad
 \|x_\tau\,\widetilde\chi_3\|_{L^2_\tau}\le P .
\]
后一式通过 $d\tau= h\,dw/x_\tau$，$h\ge (P\omega)^{-1}$。因各变化都小，停前条件改进，观测实际完成。

每个观察者在每份解中分别用
\[
            t_0=D(w_*,z,y_*),\qquad 0\le t_0\le1
\]
为测量参数。它只依赖该线入口和该份解的 $z$ 参数，单调不受真实轨道的径向尖峰影响。用 $\partial_w Q,\partial_y Q$，有
\[
 {s\over\omega}{dt_0\over d\tau}=1+O(P\sqrt{s/\omega}),\quad
         |t-t_0|\le Ps\sqrt{s/\omega}+Ps/\omega .
\]
以下 $C_*(t_0)=G\lambda(w_*,t_0,y_*)$，$G_*(t_0)=G(w_*,t_0,y_*)$。$|\partial_wG|\le P\varphi$、$|\partial_w\lambda|\le Ps\varphi$，由 (20)、(21) 及 §5.3 的迹式，另有 (18) 的角导和短导。故
\[
 \widetilde G(\gamma)=G_*+O(P\sqrt{s/\omega}),\quad
             (G\lambda)(\gamma)=C_*+O(Ps\sqrt{s/\omega}).         \tag{36}
\]
两份解的 $t_0$ 随各自 $v$ 的关系可以不同。比较时只把 $t_0$ 的**数值**对齐。



### 6.2 潮汐预算给一个小扰动的 Riccati 方程

按 R4-I §1 的角向作用量恒等式，$K_A=\partial_{y^A}$，$M_{AB}=-g(V,\nabla_{K_A}K_B)$，$W$ 是 $K_A$ 正交投影到 $V^\perp$ 在平行架中的矩阵。这里 $W$ 不是终高。已知
\[
 M_\tau=W_\tau^\top W_\tau-W^\top{\cal T}W
                 -p_\tau p_\tau^\top-\tfrac12\partial^2_{yy}g(V,V).
\]
有 $\widetilde\chi_4=Q\lambda/s$，故 (36) 及上面的平方积分给
\[
    M=(\omega/s)\, C_* + O_{L^2_\tau}(P),\qquad
     W_\tau^\top W_\tau=M\widetilde G^{-1}M
                  +O(P[\mathfrak e|M|+\mathfrak e^2]),
         \quad\|\mathfrak e\|_{L^2_\tau}\le P .
\]
后式为 R4-I §§1、7.2 的屏分解，$\mathfrak e\lesssim P(1+|\widetilde\chi_3|/\omega)$，其余几何项只需一、二角导的个别解界。故 $\|M\|_2+\|W_\tau\|_2\le P\sqrt{\omega s}$。假定潮汐原函数某一选择 $H_\tau={\cal T}$ 满足 $\|H\|_2\le C$。用 $H$ 分部，在 $M$ 的积分式两侧乘 $s/\omega$，得到
\[
 C_*(t_0)=C_{\rm init}+\int_0^{t_0}
       C_* G_*^{-1} C_*\,dt +R(t_0),\qquad
             \|R\|_{L^2(0,1)}\le P\sqrt{s/\omega}.               \tag{37}
\]
矩阵 $C_{\rm init}$ 不必是实际初值。左端和潮汐端项损失 $\sqrt{s/\omega}$，交叉积分损失 $Ps\sqrt{s/\omega}$。换测量参数的二次项相对误差 $P\sqrt{s/\omega}$ 还乘 $|C_*|^2\le Ps^2$，故亦足。另有精确
$\partial_{t_0}G_*=2 C_*$。

现在在两份解的 (37) 中直接相减。写 $D_C=C_*'-C_*$，$c=C_{\rm init}'-C_{\rm init}$，则底端度量相同，
\[
       \|D_C-c\|_2\le Ps\|D_C\|_2+P\sqrt{s/\omega}.               \tag{38}
\]
若两份实际潮汐预算均成立，对 $\zeta_-$ 测 (38) 用 (35) 即有
$\|D_C\|_2\le P A s^{1/4}+P\sqrt{s/\omega}$，与 $\zeta_+$ 的下界相悖，因为 R4-I (16) 保证 $A\sqrt{\omega/s}$ 有固定幂余量。此处没有用 $G_*$ 差的逐点先验估计，也没有在测量过程中比较两个几何光学坐标系的 lapse。



### 6.3 范畴量词和标签投影

沿用 R4-I §§3、5、7.5。初值为真实 AF 有限串，$d$ 在指定 $X$ 有限阶邻域之后取，正标签份额先固定。若有固定好标签份额在同一前沿上满足本稿 §§3–6 的条件，则要应用 (35)，还需控制每倍频带的异常角集。下列一项足够：

* 在 $\Omega\le\omega<2\Omega$ 上至多 $P$ 个同尺度帽覆盖，其角标投影密度 $\le P$。无需限制同一 $y$ 上的 $w_*$ 取值范围。$P=\Omega^{o(1)}$，可依赖固定 $d$。

事实上在该带只有固定数目的主脉冲选择，每个异常集贡献 $P\sqrt s$，对所有倍频带求和趋零。若入口在固定延拓图卡内，初相盒紧，观察者速度相对图卡有界，生成元在图卡内至多 $P$ 次重入，则密度项由相守恒直接得到。$v=0$ 上体元 $dx\,dy\,d\omega\,dp_1dp_2$ 在 $p$ 有界时每 $dx\,dy$ 至多 $P\Omega$，而给定 $y$ 时合格 $x$ 的长度至多 $P/\Omega$，因为 $dt_{\rm chart}/dx\gtrsim \Omega/P$ 且每次图卡段时长有界。不作无重入假设时，单靠 (10) 不给这条角密度。单有弱延拓也不能直接保证整齐的光学带。所以上述是条件排除，并未凭空得到从原题应有的覆盖。

在有这项投影条件时，(38) 排除在两解中同时保留潮汐预算。对固定预算好集测度的剩余连续点，按 R4-I 所述闭性和测度连续性得到矛盾。这个版本显著放低了开放光学带上的导数要求，但不替代 R5-I 的仅由初边构造开带。下一节考虑怎样连投影条件也免去。



## 7. 另一版本。每线可有自己的帽，纯角和短向至四阶够用

为了不假定标签密度，可以在 (28) 上再作一角阶。以下给出较弱于 R5-I 高阶传递输入的**开带版本**，仍然不能只给原初边。附加假设为 (18) 中 $G,G^{-1},\lambda/s,a$ 对每份解的 $t,y$ 总阶至四阶界 $P$，但不含任何 $w$ 导，即仍只给 $\int\varphi^2\le P$。由此自动有 §3.3、§4.2 的补充条件。保留 §6 的个别光学坐标假定。则 (35) 对内核**每个**入口都成立（误差可取 $P\sqrt s$ 代替 $Ps^{1/4}$）。无需标签投影上界，也不需共用角帽。特别导数阶数和 $d$ 无关。

### 7.1 交换的准确阶数

在本节重取平移初始标架 $e_0=e^{(0)}$ 和 $e=e_0(e_0^{\rm T}G e_0)^{-1/2}$，$u=\sqrt{J_0} e^{-1}\tau e$，$F_0=\dot u(0,t,y)$ 独立于 $w$。此时 $\Omega_0=0$，$\Omega$ 表达式另有 $B\partial_y e_0$，因而在 (25) 的全部粗项前有 $s$。令 $Y(w,y)=\int_0^w\chi_0(\rho,y)d\rho$。有
\[
 \|\Delta_j Y\|_\infty\le P2^{-4j},\qquad
                         \|e_0^{\pm}\|_{C^2_y}\le P .            \tag{39}
\]
$\Delta_j$ 为角二进块。在较大帽内将 $G_0$ 的矩阵分量用 R4-I §8.2 的办法延拓。对任一光滑函数 $A(G_0)$ 考虑 $\int A(G_0)\partial_wG_0$，高低部分投到第 $j$ 块，原高频 $k\ge j-C$，$A_k$ 的上界 $P2^{-4k}$，另一份低频的 $w$ 导在 $L^1_wL^\infty_y$ 有 $P$ 界。低高部分先作 $w$ 分部，端值及余项同阶。求和得第一式。第二式因二维旋转角也是这种积分，再取正交标架的矩阵乘积。这里没有使用 $C^4_y$ 以外的纯角阶。

只交换 $\mathscr D=\{1,\partial_t,\partial_t^2,\partial_{y^1},\partial_{y^2}\}$，即角导算两阶短导。定义 $E_2$ 为 §3.2 的 $E$ 对 $\mathscr D$ 中各交换后的 $(U,b)$ 取平方和开方。以下用 $U$ 时仍为 $\dot u-F_0$。$w=0$ 上所有交换后 $U$ 为零；$t=0$ 两解 jets 相同，故交换后 $b$ 在 $t=0$ 也为零。在真实有限串中自由数据在角点有开空白领，特征输运给一般的全阶相容，无需以该领宽度作估计。

### 7.2 不含 $\partial_y\chi_0$ 的部分

(24)–(28) 对该交换仍成立，$E$ 换成 $E_2$，先把唯一粗交换子留到下一节。以下详细列出变化，以区别于假定高阶导后用内插的做法。

* 用 $X,M$ 表 §4.1 对所有 $D\in\mathscr D$ 的 $\dot G,\dot\mu$ 的交换和，另置
$Z=\|\sqrt q F\,\partial_y\partial_t\dot u\|_2$。
$\partial_y\dot u$ 本身在 $E_2$ 内。$D b$ 的 $t$ 方程主项 $D'(D U)$，其余的 $\sqrt q F$ 范数至多
\[
 P\big[\sqrt s(1+E_2)+s(X+Z+E_2)+M\big].                          \tag{40}
\]
若一个 $t$ 导落在散度的 $G$ 或标架系数上，余下 $\partial_y\partial_t\dot u$ 尚未控，但系数有 $sP$。若落一个角导或两个 $t$ 导，余下只有 $\partial_y\dot u$。$\partial_y D\dot G$ 在 $b_t$ 一律乘小 $\lambda$ 或 $u$。差分所乘的旧解导数由附加假定给出。对 $D=\partial_t$ 用 $\partial_t^2b$ 已受控及角椭圆得
$Z\le P(\sqrt s+E_2+M+sX+sZ)$。对 $H=(G')^{-1}\dot G$ 的方程同样交换，令 $H_D=(G')^{-1}D\dot G$。其 $t$ 导的主项为 $2e'D\dot u(e')^{-1}/\sqrt{J_0}+D\dot\mu I$，余项的 $\sqrt q F\partial_y$ 范数至多 $P[\sqrt s(1+E_2)+s(X+Z+M)]$，理由同上。故取迹和散度，积分再角椭圆，得 $X\le P(\sqrt s+E_2+M+sX+sZ)$。$M$ 仍把最高 $\partial_y D\dot u$ 换成 $\partial_y\partial_t H_D$ 分部，给 $M\le Ps(\sqrt s+E_2+X+Z+M)$。从而 $X+Z\le P(\sqrt s+E_2)$，(40) 降到 $P\sqrt s(1+E_2)$。
* (25) 中 $q\mathcal P'\partial b$ 的新主项为 $q\mathcal P'\partial D b$。两个 $t$ 导中只落一个在系数时，$q(\partial_t\mathcal P')\partial_y\partial_t b$ 归 $q\partial V$，因为系数含 $s$，$\partial_t b$ 的下一 $t$ 导仍在 $E_2$。$B'\partial_y$ 交换可用 $Z$。$T'_{\rm dr}\partial_t$ 的交换在不碰 $\partial_y\chi_0$ 时最多为 $Ps\varphi$ 乘两个 $t$ 导内的量；一次角导全落在漂移系数时只需 $\partial_t U$。差中 $\dot B$ 乘旧角导、$\dot T_{\rm dr}$ 乘旧短导仍按 §4.2 分开处理。
* 短积分内的 $\partial_y b$ 经交换后，若积分保留一重，则 $V$ 内最多 $Db$；若上端项去掉最后一重积分，原交换中必至少一个 $t$ 导，因此 $V$ 内至多 $\partial_t b$。它们再求一次 $t$ 导不丢阶。$V(0)=0$ 由底边 jets 一致。所有这些 $\partial_y b$ 项的系数含 $s$，连提取散度时所需的一次角导或 $V_t$ 的一次短导都仍带 $s$，最高用到旧解 $\partial_t^4u$ 或 $\partial_y\partial_t^3u$。因此 (26) 中的 $V,L'$ 估计不变。关于标架，未知 $b$ 的导数只来自 $\nabla a$、$\partial_y B$ 和 $\operatorname{div}a$，其系数含 $e_0$ 本身，至多两次角导。$B\partial_y e_0$ 和 $\Gamma$ 则只需交换时的一次附加角导。没有用三阶平移标架。



### 7.3 只在短参数作单侧平滑

写出最后一类项 $(\partial_y\chi_0) f$。这里 $f$ 已经是归一化差方程的系数。由 (20)、R5-I (6) 和 $e$ 的定义可取
\[
                        f=f_1+\partial_t f_2 .                   \tag{41}
\]
$f_i$ 是 $\dot u$ 的零阶乘积和短侧积分的线性组合。系数及所需的至二阶 $t$ 导和一阶角导均为 $sP$，不作角导时一次 $w$ 导至多 $sP\varphi$。核对如下。$\chi_0$ 的全部系数只见 $G,\lambda,\mu,e_0$ 和这些量的短积分，不见 $a$ 或 $w$ 导。$\Omega$ 在 $G=G_0,\chi=\chi_0$ 时与 $e_{0,w}$ 的部分相消。$\mu$ 的差带 $s$。$\chi$ 的齐次解差只乘小的旧 $\mu,u$。$\dot N\partial_t u$ 乘旧短导，$N$ 是 $T_{\rm dr}$ 中的 $\chi_0$ 系数。唯一多一 $\partial_t\dot u$ 的乘积为 $N'\partial_t\dot u$，写成 $\partial_t(N'\dot u)-(\partial_tN')\dot u$。所以有 (41)。需要的旧短导的一次 $w$ 导由 (20) 及其短导恢复，均仍为 $Ps\varphi$。$\dot G,\dot\mu$ 可先按 §5.3 的短积分表达。各 $f_i$ 和 $f$ 在 $t=0$ 为零。

在 $\mathcal Q$ 中有如下界：
\[
\begin{split}
 \sup_w\|\sqrt F f\|_{2,w}+
 \|(f,\partial_t f,\partial_y f_1,\partial_y f_2)\|_2
                 &\le Ps(1+E_2),\\
 \|\partial_w(f_1,f_2)\|_{L^1_wL^2_{t,y}}&\le Ps(1+E_2).
\end{split}                                                       \tag{42}
\]
第二式只需 $\|\partial_w\dot u\|_{L^1_wL^2_{t,y}}\le P(1+E_2)$。直接在未交换的差式把 $\partial_w$ 单列；$q\partial b$ 用 $E_2$ 的角阶，$q\partial\dot G$ 用对 (23) 作一次角微分，右边只到 $\partial_y\dot u$，$q\partial\dot\mu$ 同理。$q\partial V$ 此时也只到 $\partial_y b$。$\varphi$ 的乘积用两 $L^2_w$ 配对。故 (42) 无需尚未证明的交换后通量。

对 $\chi_0$ 的第 $j$ 角块，有 $\|\partial_y\chi_{0,j}\|_{L^2_wL^\infty_y}\le P2^j$，由 (39) 又有 $\|\partial_y^iY_j\|_\infty\le P2^{-(4-i)j}$。令 $\epsilon_j=2^{-2j-4}$，$S_j$ 为只看 $[t-2\epsilon_j,t-\epsilon_j]$ 的短参数光滑平均，所有 $f_i,f$ 对 $t<0$ 延零。其算子与 $w,y$ 无关，不跨上边；在递减权 $F$ 下仍有界。分解
\[
 (\partial_y\chi_0)f=k'R+S,\qquad
                 R=\sum_{j\ge0}\partial_y Y_j S_j f.             \tag{43}
\]
有
\[
 \sup_w\|\sqrt F R\|_{2,w}+\|(R,\partial_t R,\partial_yR)\|_2
       +\|S\|_{L^1_wL^2_{t,y}}\le Ps(1+E_2).                     \tag{44}
\]
证明。$\|(1-S_j)f\|_2\le C\epsilon_j\|\partial_t f\|_2$，乘 $2^j$ 可和。$\partial_y S_j f$ 由 (41) 把 $f_2$ 的 $t$ 导移给核，代价 $C\epsilon_j^{-1}$，$\partial_w S_j f$ 在 $L^1_w L^2$ 同理。这些均乘 $2^{-3j}$ 可和。$\partial_y^2Y_j$ 的项乘 $2^{-2j}$ 亦可和。余下 $B'\partial_yR,T'_{\rm dr}\partial_tR$ 用 (21) 和上述两导的 $L^2$。$R$ 在 $w=0,t=0$ 都为零。证毕。

现在以 $\partial_y U-R$ 代替 $\partial_y U$。在 $b$ 方程中只添已控的 $\partial_yR$，$\sqrt q F$ 权下足以吸收。其余交换仍用普通 $\partial_t,\partial_t^2$。使用 §4.3 的配对得到
\[
 E_2^2\le P\{s+\sqrt s E_2+\sqrt s E_2^2\},\qquad
                       E_2\le P\sqrt s .                         \tag{45}
\]
确切地，$S$ 与 $\sup_w\|\sqrt F(\partial_y U-R)\|_2$ 配对，$\partial_y R$ 进入 $L$；左右范数差由 (44) 的 $sP$ 小量等价至独立误差。$X,M,Z$ 的估计仍以未替换前的未知量给出，只在最后由 (44) 替代。

### 7.4 对每线的短矩

故在内核对 (34) 左端去掉绝对值和 $\sup_w$ 后的短矩误差 $D_\zeta$ 有
\[
                      \sup_w\|D_\zeta\|_{H^1_y}\le P\sqrt s.
\]
由 (23) 及一次角微分，$s\dot G,\dot\mu$ 的贡献至多 $Ps(1+E_2)$，不必再用 §5 的最大估计。另有 (33) 的固定幂粗界。在二维截止后对 $\le\omega^{10}$ 的频块用 $L^2\to L^\infty$ Bernstein 和 $H^1$，只损對数因子，高频用粗 Lipschitz 界，所以 $\sup_{w,y}|D_\zeta|\le P\sqrt s$。两矩逐点成立，按 (38) 矛盾。这样仅用至四阶的开带输入就消去了角密度或公共角帽的要求，不把四阶当成由一阶通量自动得到的结论。

在 R4-I §14 的固定幂频率版本同样适用，用该节的重标角帽和频率余量。仅需将 §6 的 $\sqrt{s/\omega}$ 改为 $\sqrt{Ts/\omega}$，潮汐预算改成 $\sqrt T$ 倍，恰由 (51) 吸收。§§3–5、7 的传递本身都在重标单位完成，不对初相体积作重标换元。其几何假定依然是宏观角尺度的。



## 8. 四阶仿射开带可以自行造出 §6 的光学标定

本节补强 §7，仍只按 $t,y$ 总阶四给出 $G^{\pm},a,\lambda/s$ 的 $P$ 界。真正困难是 $T_{\rm dr}$ 的角导不必可积，不能直接把 eikonal 微分到三阶。下面沿特征用一维 Young 积分；所有原始对象都是光滑的，Young 只是一致估计。

### 8.1 先拆出纯径向导

沿固定 $w,y$，把 $D_{\rm div}=\operatorname{div}a-K$（区别于本节光学函数 $D$）的 (20) 后短方程解开，得
$K(t)= (J_0/J)K_0+K_{\rm reg}(t)$，$K_0=K(w,0)$，$K_{\rm reg}$ 的 $t,y$ 总阶三导数 $\le P$，因为 $D_{\rm div}(0)=\operatorname{div}a(0)-K_0$，其余项只要 $a_t,\nabla a,\nabla\mu$ 等。进而先解 $\chi$ 再解 $T_{\rm dr}$，有
\[
 T_{\rm dr}=N\,\chi_0+q R K_0+q V,\qquad
  \|N\|_{C^4_{t,y}}\le sP,\quad \|R\|_{C^4_{t,y}}+\|V\|_{C^3_{t,y}}\le P .
\]
$N,R$ 仅由 $G,\lambda$ 的短 ODE 生成，$N$ 带 $\lambda$，$V$ 不含 $K_0,\chi_0$。用长边 $\partial_w\mu_0=q(\operatorname{div}a(0)+|a(0)|^2-K_0)-\theta_0\mu_0$ 和 $\chi_0=G_0^{-1}\partial_wG_0/2$，可写成有限和
\[
    T_{\rm dr}=s\left[V_*+\sum_\ell A_\ell(w,t,y)
                                    \partial_w Y_\ell(w,y)\right] ,\qquad
                 Y=(G_0,\mu_0/s).                                \tag{46}
\]
这里 $V_*$ 有三阶界，$A_\ell,Y$ 有四阶界，$|\partial_wY|\le P\varphi$。还可用
$|\partial_w\partial_t^l A_\ell|\le P\varphi$ 对 $l=0,1,2$。确实 $G_w$ 用 $kG$，$\lambda_w$ 用 (20) 与迹式，至两次 $t$ 导仍只出现短向低阶和 $\chi_0$，$K_t$ 也可从上面 $K$ 的分解求，不需要任何 $\partial_y\chi_0$。注意这个替换将直接出现的初始二角导曲率换成了**有四阶原函数**的径向导。

### 8.2 沿动角路径的驱动量

改用参数 $\rho(w)=\int_0^w\varphi$，长度 $\le P$，以下 Hölder 半范除注明外均指该参数。$y(\rho),t(\rho)$ 先取任一留在内片且 Lipschitz 常数 $\le P$ 的曲线。对 $j+l\le3$ 有
\[
 \left|\int_{w_1}^{w_2}
       \partial_y^j\partial_t^l T_{\rm dr}(w,t(w),y(w))\,dw\right|
         \le sP\,|\rho_2-\rho_1|^{1-j/4} .                       \tag{47}
\]
证明。对随动角坐标平移量 $b$，考虑 $\int \partial_\rho Y(\rho,y(\rho)+b)\,d\rho$。它等于端值之差减去 $\int \nabla Y\,y_\rho\,d\rho$。端值差的零阶界为 $P|\Delta\rho|$，四阶界为 $P$，故至三阶的 $b$ 导有 $P|\Delta\rho|^{1-j/4}$ 界；余项直接有 $P|\Delta\rho|$ 的三阶界。这给 (47) 对单个 $\partial_wY$ 的结论。含系数的乘积若有 $j'\ge1$ 个角导落在 $Y$，$i=j-j'$ 个在 $\partial_t^l A_\ell$，由零阶时间 Lipschitz 和 $4-l$ 阶空间界插值，该系数在路径上有 $1-i/(4-l)$ 次 Hölder 界。两指数和
\[
                  1-j'/4+1-i/(4-l)>1
\]
因 $i+j'+l\le3$。Young 不等式（也可逐次二分区间求和）给 (47)。$j'=0$ 直接绝对积分。估计用更大角片的固定余量处理平移。这里严格用 $Y=G_0,\mu_0/s$ 的实际四阶界，并未把 (39) 的临界二进界当四阶点态界。

### 8.3 Hamilton–Jacobi 特征

记 $\mathcal H(w,t,y,P_y)=T_{\rm dr}+B^A(P_y)_A+\frac q2 G^{AB}(P_y)_A(P_y)_B$，$P_y$ 是以下动量变量，不指上界 $P$ 的导数。解 $D_w+\mathcal H(w,D,y,D_y)=0,\ D(0,z,y)=z$。把特征的角坐标记 $Y_c$，短参数值记 $t_c$，角动量记 $p$，另跟踪 $Q=D_z$。以 $w$ 为时间的特征方程为
\[
 \begin{split}
 Y_c'&=\mathcal H_p,\qquad
 t_c'=p\cdot\mathcal H_p-\mathcal H
                =-T_{\rm dr}+\tfrac q2G^{-1}(p,p),\\
 p'&=-\mathcal H_y-p\,\mathcal H_t,\qquad
 Q'=-Q\,\mathcal H_t .
 \end{split}                                                      \tag{48}
\]
初值 $(\xi,z,0,1)$。取 $0\le z\le1.3$ 和内缩帽。底边 $t=0$ 保持，顶边有余量。对单份光滑数据先在特征局部存在且 $|p|+|Q|\le4$ 的区间上估计。则 $Y_c,t_c$ 满足 (47) 的 Lipschitz 条件，$Y_c-\xi,t_c-z$ 的 Lipschitz 代价 $sP$。$p$ 的右端只有 $-\partial_y T_{\rm dr}$ 不受绝对积分界，用 (47) 得 $p=O_{C^{3/4}}(sP)$，$Q-1=O_{C^{0,1}}(sP)$，其中 $C^{0,1}$ 表 Lipschitz。小量足以继续。

写下对初始 $(\xi,z)$ 的至二阶导数，以免把乘法临界处略去。指标 $i,j$ 均为初始参数。沿图有精确恒等式
\[
           (t_c)_i=p\cdot(Y_c)_i+Q z_i ,
\]
由 (48) 和初值直接求导得到。第一变分时，先以 $(Y_c)_i$ Lipschitz、$(t_c)_i$ 为 $C^{3/4}$、$p_i$ 为 $C^{1/2}$、$Q_i$ 为 $C^{3/4}$ 作连续性界。$Y_c'$ 的导数无粗项，$\mathcal H_t$ 自身绝对可积。$p_i'$ 可能最粗的两项是
$\partial_y^2T_{\rm dr}\,(Y_c)_i$ 和 $\partial_y\partial_t T_{\rm dr}(t_c)_i$，其原函数指数分别 $1/2,3/4$，与乘子指数之和均大于 1；来自 $\partial_t\mathcal H$ 的项最多一次粗角导。用 Young 后，四个一阶量离初值的上述范数为 $sP$，$(t_c)_i$ 由恒等式恢复。

第二变分取 $(Y_c)_{ij}$ Lipschitz、$(t_c)_{ij}$ 为 $C^{1/2}$、$p_{ij}$ 为 $C^{1/4}$、$Q_{ij}$ 为 $C^{1/2}$。在 $p_{ij}'$ 中
$\partial_y^3 T_{\rm dr}$ **只乘两个 $(Y_c)_i$ 类 Lipschitz 量**；二角导项可乘 $(Y_c)_{ij}$ 或 $(Y_c)_i(t_c)_j$，以及 $\partial_t\mathcal H$ 二次变分中乘 $p(Y_c)_i(Y_c)_j$，乘子指数至少 $3/4$。一角导项最差乘 $(t_c)_{ij}$ 或 $p_i$，指数至少 $1/2$。$p_{ij}$ 本身只乘绝对可积的 $\mathcal H_t$ 及其他常规项。$Q_{ij}'$ 同理，最差两角导仍乘 Lipschitz 量。故所有 Young 配对的指数和仍严格大于 1，恢复 $(t_c)_{ij}$ 也只需 $p_i$。以上连续性界逐级可关闭：先将离初值的相应范数设为 1，所得都为 $sP$，常数只多项式依赖总区间长度。求导和恢复都可在局部图先做，$Y_c$ 的一阶导近恒等保证不会失去图性。

因而 $p,Q$ 回到 $(z,y)$ 后有二阶界，$D-z$ 有三阶界 $sP$。$\beta=B/h+s(\nabla D)^\sharp$、$\widetilde G=G(w,D,y)$ 给 §6 的所有个别解条件。这样 §7 只要**两份仿射开带的四阶 $t,y$ 界和 $\int\varphi^2$**，不用另外给光学开带。这个提升不使用两份解的 $D$ 差的估计。



## 9. 与 R6-G (47) 的低阶投影接合

07:50 UTC 查 G 席在写的 (47)。它的检验只有一个标量。此处给出如何以 (34) 读取，而不把 §6 的光学图或 §7 的四阶导数放回。保留 R6-G §§5、6 的观测和同伦极大前缀条件，以及本稿 (18)、§3.3、§4.2 的低阶补充。用 $\pi$ 表该线入口角协动量，两解相同，$\mathcal D=\partial_t C-CG^{-1}C$。以下各矩阵均在同一 $(w_*,y_*)$、变量 $t$。恒等式
\[
 G^{-1}\mathcal D G^{-1}=
   \partial_t(G^{-1}C G^{-1})
                     +3G^{-1} C G^{-1} C G^{-1}                   \tag{49}
\]
由 $G_t=2C$ 立得。取 $\psi(t)=\int_0^t(\zeta_+-\zeta_-)$，为固定光滑内支测试。对 (49) 作 $\psi$ 矩、分部再作两解差，除以 $A$。将所有未作差的 $G^{\pm1}$ 因子换成 $G_0^{\pm1}$ 的主项，差一项时都另乘 $sP$。具体地，$(G^{-1})^{\cdot}=-(G')^{-1}\dot G G^{-1}$，它乘未差的 $C$ 必有 $s$；二次项对 $C$ 求差后也仍有 $s$。这些不能直接作绝对值上界，须取矩之后用 §5.3 的处理。所有剩余系数除 $s$ 后只是 $G^{\pm1},\lambda/s,(G-G_0)/s$ 和对应撇量的平滑组合，一角、一次短导至多 $P$，$w$ 导至多 $P\varphi$。最后一条对 $(G-G_0)/s$ 由 $G_t=2G\lambda$ 的短积分得到。故 §5.3 的有系数版本对有限多个矩阵分量都适用，角例外集仍至多 $P\sqrt s$。得到在此例外集之外对所有 $w$，
\[
 \int\psi\, (G^{-1}\mathcal D G^{-1})^{\cdot}dt
      =-G_0^{-1}\mathcal P_0
                 \left(\int(\zeta_+-\zeta_-)U_{\rm in}\,dt\right)G_0^{-1}
                                  +O(Ps^{1/4}).                  \tag{50}
\]
右端主项为相对 $G_0$ 的对称无迹非零双向量，两个特征值模 $\ge P^{-1}$。收缩 $\pi\otimes\pi$ 后若主项绝对值 $\ge s^{1/8}/P$ 即有足够余量。R6-G (47) 的单解误差为 $P[(s/\omega)^{1/4}+(s/\omega)^{1/2}]$ 或更小（$h\gtrsim1/(P\omega)$），除 $A$ 后仍小于 $s^{1/8}/P$，因 $J_*^{\pm}\le P$ 时 R4-I (15) 的 $\alpha\le3/16+o(1)$，$d$ 足够大。

若采用 §6.3 的图卡且重入有界条件，可按每个 $(x,y)$ 先删去 $|\pi|\le P$ 中近核的部分。两个本征方向正交化后主项等价于 $p_1 p_2$ 乘 $P^{-1}$ 以上的数。其绝对值小于 $s^{1/8}/P$ 只需删面积 $\le P s^{1/16}$，因至少一个坐标至多 $Ps^{1/16}$。这一步不要求核方向与 $w$ 无关。再用 $dx\,dy\,d\omega\,d\pi$ 和每 $y$ 的合格 $x$ 长度 $\le P/\Omega$，原相测度仍为 $P s^{1/16}$。可随频率带求和。因此若 G 席的 (47) 和同伦极大检验在两解成立，低阶开带上也可只靠电部取得矛盾，免去对双零观察图的额外假设。此条是条件接口，未据此声称独立核过 G 的全部论证。



### 9.1 同一份真空扰动可去掉投影核方向

在每个主脉冲的 $1/2<t<1$ 内取两个互不相交的平滑子脉冲 $f_1,f_2$，在初始极化内核选正交的两种无迹极化 $P_1,P_2$（按 $G$ 自伴），以
\[
       A_j\{ f_1(v/s_j)P_1(v,y)+f_2(v/s_j)P_2(v,y)\}
\]
取代 R4-I (14) 的指数中该项。角片外平滑减到零。两个子脉冲均同一支集尺度，故所有关于初值全阶小 $o$ 和邻域有限阶代价、时序和较早脉冲的估计不变。按 R4-I §3 同样是完整约束解，未改用抽象零资料。取共同 $\zeta_-$ 和各自的 $\zeta_{+,i}$。式 (50) 同时成立，两个主矩阵在同一 $G_0$ 正交系中分别为无迹对称基的有界倍数，上下尺度只差 $P$。对二维向量 $(p_1,p_2)$，
\[
        (p_1^2-p_2^2)^2+(2p_1p_2)^2=(p_1^2+p_2^2)^2 .
\]
故至少一个投影绝对值 $\gtrsim |\pi|^2/P$。不需要对不同极化分别 perturb 两次或对核的方向作分布假定。若不能控制 $x$ 重入但另有角密度，且 $\pi$ 本身有 $P^{-1}$ 下界，也可应用。入口恰为 $\pi=0$ 时本文矩阵两矩仍有效，单独 G (47) 则没有读取项。



## 10. 把 (9) 支付给真实弱延拓的四维体积

§1.4 中不能在单条零面取迹的困难，可以在同时变化入射高度和图卡横截时处理。以下是原有真解上不需要高阶界的平均。用物理单位，固定一族 AF 强凸入射初面 $S_v$，$v\in I,\ |I|\asymp T$，初始总面积 $\le CT^2$，位相法速有固定双侧界。取首达正则部分，令 $k=-\nabla v$，沿各线仿射参数 $x$ 从 0 开始。延拓图在紧内块选光滑坐标时间 $\tau$，$n$ 为未来单位法向，$N$ 为 lapse，$\omega_n=-g(k,n)$。只在原光滑侧取值。记 $dA$ 为两相位共同水平集的物理面积元。则
\[
 \int_I dv\int d\tau
      \int_{\Pi\cap\{v,\tau\}}\frac{1+|K_n|^2}{\omega_n}\,dA
                    \le C\int_{\Pi}(1+|\Gamma|^2)\,dV_g .        \tag{51}
\]
确实在每个 $\tau$ 叶上 $|D_{\rm space}v|=\omega_n$，用叶内 coarea 和 $dV_g=N d\tau\,dV_{\rm space}$，$N$ 有固定双侧界。只对正则光滑图做换元，因首达相位单值，不会重复计入。不同初始高度通过同一参数函数的超水平集定义，严格到达保证正则点上此相位的单值性。右边由真实弱延拓给定，未对不光滑外侧使用真空方程。

在任一横截的规则图上，用终仿射高 $x=x(y)$ 将 §1 的 $t$ 归一到 $[0,1]$。只计 $x\asymp T$、$\omega_n\ge\Omega$。宏观标定 $\bar g=T^{-2}g$ 下的终对侧扩张 $\bar\mu$ 满足
\[
       \bar\mu\,d\bar A
         ={1\over x}\left({\operatorname{tr}_S K_n\over\omega_n}
                     -{\theta_k\over 2\omega_n^2}\right)dA .
\]
这里 $\theta_k$ 是原仿射参数 $x$ 的扩张，截面取 $\tau$ 水平或 $x$ 水平对 $k$ 的扩张相同。第一项的绝对值由 (51) 控制。第二项固定 $v$ 先换到生成元参数，$d\tau/dx=\omega_n/N$。记 $J_{\rm rel}$ 为面积倍率，$-\theta_k J_{\rm rel}=-(J_{\rm rel})_x$，故
\[
 \int d\tau\int_{\omega_n\ge\Omega}
           {-\,\theta_k\over\omega_n^2}dA
       \le {C\over\Omega}\int_{S_v} dA_{\rm init}
                             \int_0^{x_{\rm cut}}-(J_{\rm rel})_x dx
       \le CT^2/\Omega .
\]
允许重入多段，因全段压缩总数至多 1。于是
\[
 \frac1{|I|}\int_I dv\int d\tau
       \int_{\Pi,\ x\asymp T,\ \omega_n\ge\Omega}
                     |\bar\mu|\,d\bar A
                \le C\big(T^{-2}+T/\Omega\big).                  \tag{52}
\]
特别 $\Omega/T\to\infty$ 已足以使上述平均趋零，不要求超多项式速度。这给 (3) 的可用估计，每个合格 $(v,\tau)$ 可以一次用于其全部正则高频角子片。若只取高频面的一部分，(13) 仍需 $\psi$ 支撑在真实规则角域，不能在面积积分外把低频孔洞无代价填满。现有估计没有消除截止容量，也不保证角片上每个点都穿过这张 $\tau$ 叶。



### 10.1 同时支付所有高度选择的对数畸变

(52) 的角片可能有很强面积塌缩，仍可以统一支付 (13) 的 $\mathcal L$。固定 $v$，在原初始角图 $dy\asymp T^{-2}dA_{\rm init}$ 定义
\[
 B_v(\tau,y)=\sup_x\frac{J_{\rm rel}(x,y)^{-1/4}}{T\omega_n(x,y)} ,
\]
上确界只过该角标上到达 $\tau$ 的大图正则点，无点取零。即使多次重入，
\[
       \int d\tau\,dy\, B_v\le C .                               \tag{53}
\]
因为上确界用所有解之和控制，$d\tau/dx=\omega_n/N$ 消掉频率。沿每线令 $b$ 为首次割时仿射长，初负扩张和 Raychaudhuri 给 $b\lesssim T$，无更早焦点使 $J_{\rm rel}(x)\ge(1-x/b)^2$（用 $\sqrt J$ 凹性或未来聚焦）。于是 $\int_0^b J_{\rm rel}^{-1/4}dx\le 2b$，给 (53)。若生成元先在时空内无续长地终止，也以较早的上确界作 $b$。

任何在给定 $(v,\tau)$ 上选出的光滑终图，皆有
\[
             {\cal L}(y)\le 1+4\log^+(T\omega_n(y))
                                  +4\log^+ B_v(\tau,y) .
\]
故对 $\omega_n\in[\Omega,2\Omega]$ 的**任意**这类图，
\[
 \int |d\psi|^2{\cal L}\,dy\le
   C(1+\log(T\Omega))\|d\psi\|_2^2
               +C\|d\psi\|_\infty^2\int B_v(\tau,y)\,dy .         \tag{54}
\]
最后一项的因子在全部 $v$ 上有统一的 $L^1_\tau$ 界。由 (13)、(52)、(54) 和 Markov，对于任意固定小损失，在 $dv\,d\tau/|I|$ 下去掉这一损失后，所有 $\Omega\ge T$ 和所有高频子片同时有
\[
 \int_0^1\!\int \psi^2|a|^2_{\bar G}\,d\bar A\,dt
        +\int\psi^2|d\log f|^2dy
 \le C_{\rm loss}\big[1+\|\psi^2\|_{W^{2,1}}
      +(1+\log(T\Omega))\|d\psi\|_2^2+\|d\psi\|_\infty^2\big] .    \tag{55}
\]
这里 $0\le\psi\le1$，终标定在宏观单位 $c\le f\le C$，(52) 只需在阈值 $T$ 使用一次。去的是公共测度的损失，若实际目标子族的 $(v,\tau)$ 体积本来趋零则不保证保留固定比例。式 (55) 完全不预设新解、角几何高阶或面积下界。$a$ 是**按该图重标后**的扭量，换回固定初标定还需 (7)。



### 10.2 截止的实际代价只需对数

更有用的是把 (54) 中的最后一项改进。令 $D_\psi=\|d\psi\|_2^2$，在概率测度 $|d\psi|^2dy/D_\psi$ 下用 Jensen，则
\[
 \int |d\psi|^2\log^+ B_v\,dy
 \le D_\psi\log\left(1+\frac{\|d\psi\|_\infty^2}{D_\psi}
                                        \int B_v\,dy\right).
\]
$D_\psi=0$ 取零。故 (55) 右边的 $\|d\psi\|_\infty^2$ 项可换成
$D_\psi \log(1+C_{\rm loss}\|d\psi\|_\infty^2/D_\psi)$。对任一半径 $r\le1$ 的角盘及其标准半径一半内截，二维给 $D_\psi+\|\psi^2\|_{W^{2,1}}\le C$，于是 **(55) 的右边只需 $C_{\rm loss}(1+\log(T\Omega/r))$**。这是每一盘的总通量界，不能除以盘面积后仍称为对数代价。在原始固定参数下，(7) 还给
\[
 \int_0^1\int\psi^2(1-t)^5|a_{\rm old}|^2_{G(0)}\,dy\,dt
      \le C_{\rm loss}(1+\log(T\Omega/r))
\]
的如下核对。$|a|^2_{G(0)}\lesssim\delta J|a|_G^2$，$\delta\lesssim (1-t)^{-1}$。在 (7) 中 $x\chi_{\rm old}=t\chi$，作为初始坐标端同态，范数至多 $\delta|\chi|$。此处 $(1-t)^5\delta^2|\chi|^2\lesssim(1-t)^3|\chi|^2$，其积分由每单位 $w$ 区间上的 $m^2+|b|^2$ 界控制。这样余项由 (8) 支付。

## 11. 交接

07:57:44 UTC 最后读数后作 §10.2。最稳的推进为 (2)、(12)、(13) 和真实图卡上 (51)–(55) 连同 §10.2 的对数改进；没有从坏孔之间强行延拓截断函数。真实扰动的候选链为 (18) 及补充、(28)、(34)、(38)，另有 (45) 与 §8 的四阶个别带版本；前者需标签投影控制，后者可每线自选帽。§9 给出 G 席电部检验的低阶接口。

下一轮最实质缺口是从原面实际平均通量建出**有足够短宽的两份真解开片**。单靠 (55) 不控制角帽容量或局部几何点值，也不能把角盘的总通量界当 $L^\infty_y$ 界。尚缺一般延拓的足够频率和可见性。至此原题未决。按负责人调度等 R7。



07:58:22 UTC 收尾校核。§10.2 固定原标定用五次退化权，避免无权坐标范数转换。§7.3 的单侧平滑是只需四阶的关键，须先用短底边 jets 相同才可对差项向负 $t$ 延零。§6.3 所用的低阶版本也请保留 §3.3 与 §4.2 的补充，不可读成仅凭 (18)。建议下一轮先检验是否能将 (13) 局部化到有割迹的真实测度大子集，特别是给出半径可选的覆盖和传播宽度，而非把 $O(\log r^{-1})$ 总通量误当尺度小量。
