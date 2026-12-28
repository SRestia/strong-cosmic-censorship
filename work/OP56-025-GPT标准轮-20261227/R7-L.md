# R7 L　从任意弱回返的面积守恒到屏幕形变

本轮仍以 [原题](R1-全局审视.md) 为准，[第七轮部署](R7-全局审视.md)。R3-G §§9–9.4、R6-L §7 的共同过去无源式只给面积不变。在充分光滑的延拓中，Raychaudhuri 立即将其加强到屏幕度量不变。一般连续 $W^{1,2}$ 出口不允许在零面上对一阶导数取平方迹，甚至不允许预设图标记的二阶微分。此处从真空内部重建该推论，说明真实所需的坐标条件，并与 R6-C 的扰动障碍及一般量词比较。先从 GNC（高斯零坐标）里屏幕方向无平移的情况剔除 R6-L §8 多余的法向假设，再过渡到带平移的时空。所述正则性均限于原题内侧，任何进一步假设单列。


## 1　局部条件和题面之间

一处回返有正三维连续分布的共同过去（也容许 R3-G 定理 14 可测分解）且参数恰覆盖图卡几乎处处时，无源式是
\[
       \partial_i\{G^{ib}\partial_b(f-t)\}=0,\qquad
        G^{ab}=\sqrt{|\det g|}g^{ab}
\]
于 $t=f$。单有这一式尚不能假设存在高斯零坐标。若已存在 (2) 型坐标且平移在顶为零，该式降为
\[
              \partial_v\mu_0=0,\quad \mu_0=\sqrt{\det q(0,v,y)}.
 \tag{1}
\]
这里先研究 (1) 能否强迫 $\partial_vq_0=0$。若只能在可测片上工作，等式亦要带相应的密度，以下不能直接沿用。若无 (1)，一整片普通向外扩张的光滑零面就不应满足所求结论。


记号在以下各节统一。设晚端已经有一个坐标图
\[
 g=2\,dr\,dv+H\,dv^2
       +q_{AB}(dy^A+b^A dv)(dy^B+b^B dv),
     \quad H|_{r=0}=0,\quad b|_{r=0}=0 .
 \tag{2}
\]
$0<r<r_0$ 内光滑真空，至底连续非退化且局部 $W^{1,2}$，$q$ 正定。所有内紧 $v,y$ 域上的结论都可略缩小域。记
\[
 \mu=\sqrt{\det q},\quad N=\partial_r,\quad
 L=\partial_v-b^A\partial_A-\tfrac12 H\partial_r,\quad
                 g(N,L)=1 .
\]


用 $D$ 表 $q$ 的二维联络，$K$ 为其 Gaussian 曲率。以下矩阵也可用 $q$ 降指标，
\[
 U=\tfrac12q^{-1}\partial_rq,\qquad
 B=\tfrac12 q^{-1}(\partial_vq-\mathcal L_b q-\tfrac12H\partial_rq),
 \qquad \ell=\operatorname{tr}U,\quad \theta=\operatorname{tr}B,
 \qquad \omega_A=\tfrac12 q_{AB}\partial_r b^B .
\]
于是 $\ell=\partial_r\log\mu,\ \theta=\mu^{-1}(\partial_v\mu-\partial_A(\mu b^A)-H\partial_r\mu/2)$。切凸面符号按 $\nabla_X N,\nabla_X L$。所有内侧等式只在 $r>0$ 求导。

## 2　有平移情形的真空恒等式

置 $e_A=\partial_A$。由 Koszul 公式，
\[
\begin{array}{ll}
 \nabla_NN=0,\qquad \nabla_NL=-\omega^\sharp,&
 \nabla_LN=\omega^\sharp+H_r N/2,\qquad
 \nabla_LL=-H_r L/2-\tfrac12D^\sharp H,\\
 \nabla_A N=U_A{}^C e_C+\omega_A N,&
 \nabla_A L=B_A{}^C e_C-\omega_A L,\\
 \nabla_A e_B=D_A e_B-B_{AB}N-U_{AB}L,&
 [N,L]=-2\omega^\sharp-H_r N/2 .
\end{array}
 \tag{3}
\]
其中屏幕上的 $\sharp$ 用 $q$ 升指标。直接代入真空方程得
\[
\begin{aligned}
 \ell_r&=-|U|^2, \\
 \operatorname{div}_q U-d_y\ell&=-\partial_r\omega-\ell\omega,\\
 \partial_r(\mu\theta)&=\mu(K-\operatorname{div}_q\omega^\sharp-|\omega|^2),\\
 \partial_r(H_r-2\theta)&=2\operatorname{div}_q\omega^\sharp-4|\omega|^2+2\operatorname{tr}(UB),\\
 L\theta&=-H_r\theta/2-|B|^2-\Delta_q H/2-\omega^\sharp(H).
\end{aligned}
 \tag{4}
\]
第二式中 $\omega$ 作为协变分量求导。为核对涉及平移的符号，取 $R(X,Y)Z=\nabla_X\nabla_Y Z-\nabla_Y\nabla_X Z-\nabla_{[X,Y]}Z$。$\operatorname{Ric}(N,A)$ 的纯屏幕收缩部分为 $\operatorname{div}_q U-d\ell+\ell\omega-U\omega$，剩余给 $\partial_r\omega+U\omega$。屏幕 Gauss 式的标量收缩为 $2K-2\ell\theta+2\operatorname{tr}(UB)$，而 $q^{AB}g(R(N,e_A)L,e_B)=\partial_r\theta+\operatorname{tr}(UB)+|\omega|^2+\operatorname{div}_q\omega^\sharp$，相减两倍给第三式。第四式用
\[
 R_{NL}=\operatorname{div}_g(\nabla_N L)-N(\operatorname{div}_g L)-\operatorname{tr}(\nabla N\nabla L),
\]
三项所含的量分别为 $-\operatorname{div}_q\omega^\sharp$，$\operatorname{div}_g L=\theta-H_r/2$，$\operatorname{tr}(\nabla N\nabla L)=\operatorname{tr}(UB)-2|\omega|^2$。最后一式同理用 $\operatorname{tr}((\nabla L)^2)=|B|^2+H_r^2/4+\omega^\sharp(H)$。


二维标量曲率的变分式和 (4) 第二式还给出
\[
 \partial_r(\mu K)=\partial_A\!\left(\mu q^{AB}
             [(\operatorname{div}_q U)_B-D_B\ell]\right)
             =-\partial_A(\mu q^{AB}(\partial_r\omega_B+\ell\omega_B)).
\]
特别
\[
       \partial_r\{\mu K+\partial_A(\mu\omega^A)\}
                       =-2\partial_A(\mu U^{AB}\omega_B).
 \tag{5}
\]
这里二维 Einstein 张量恒零，故无需控制屏幕曲率的二阶绝对值。

## 3　无平移时完全消去 R6-L §8 的附加分析条件

**定理 1。** 在 (1)(2) 下，若 $b$ 恒零，便有 $q(0,v,y)=q_0(y)$。无须 $H$ 的任何特殊退化阶、符号、切向导数迹或 R6-L (25) 的混合强度条件。

**证明。** (5) 表明 $\mu K=C(v,y)$ 与 $r$ 无关，且通过任一固定内层计算，$C$ 光滑。(4) 第三式遂给 $\mu\theta=C r+C_0(v,y)$，$C_0$ 也光滑。另一方面
\[
  \mu\theta=\partial_v\mu-H\partial_r\mu/2 .
\]
在 $R<r<2R$ 上作归一化平均再取分布极限。首项由 (1) 趋零，次项由 $H/r\in L^2$ 与 $\partial_r\mu\in L^2$ 趋零。故 $C_0=0$，并得实际逐点的
\[
                  \theta=r C(v,y)/\mu .
 \tag{6}
\]
这比从 $W^{1,2}$ 得到的一般负阶迹强得多。

把 (4) 最后一式写为
\[
 \operatorname{div}_g(\theta L)=\theta^2-H_r\theta-|B|^2-\Delta_q H/2 .
\]
以 $\phi(v,y)R^{-1}\zeta(r/R)$ 测试，$\phi$ 内紧非负光滑，$\zeta$ 支于 $(1,2)$ 且非负、积分一。由 (6)，$\theta^2$、$H_r\theta$ 和分部中的 $\theta\phi_v$ 加权积分均趋零。径向截断项至多 $C\sup_{[R,2R]}|H|$。按空间分部两次，$\Delta_q H$ 项至多
\[
     C \int_{R<r<2R} |H/r|(1+|\partial_y q|)\,dr\,dv\,dy=o(1).
\]
因而
\[
       R^{-1}\int\zeta(r/R)\phi\mu |B|^2\,dr\,dv\,dy\longrightarrow0.
 \tag{7}
\]
利用 $\partial_v q=2qB+H\partial_r q/2$，取相同径向平均，Cauchy 与 Hardy 不等式给 $\partial_v q(0,v,y)=0$ 的分布等式，由连续性即得结论。∎

在 (2) 的坐标中若 $b\equiv0$ 还可对 $H$ 加强。由 $R_{NL}=0$ 和 (6)，$H_r$ 在每根好法线有极限且径向总变差在横向可积，因为 $\partial_r\theta=C(1-r\ell)/\mu$，$UB\in L^1$。这给 $H/r$ 的强 $L^1_{\rm loc}(dvdy)$ 迹，未声称一致收敛。


## 4　允许任意平移和 lapse 的一族零超曲面

下面改用一个不同的几何条件，不再限制横向平移。核心困难是，即使沿固定底面 $q$ 的面积元不变，在内侧光滑层上膨胀 $\theta$ 的平方也未必趋零。需要在真正的真空方程中保留这部分能量。

**定理 2（内侧零叶族的弱无剪切）。** 在原题弱出口的一块图内，设有坐标 $(r,v,y^1,y^2)$，$0<r<r_0$ 光滑真空，直到 $r=0$ 度量连续非退化且局部 $W^{1,2}$。设所有 $r$ 水平面为零超曲面，$v$ 切面横截于生成元，屏幕 $q=g|_{dy,dy}$ 正定。用
\[
    L=\partial_v-b^A\partial_A,\qquad
    L=a\nabla r,\qquad \mu=\sqrt{\det q}
\]
归一化，必要时反转 $v$ 使 $a>0$。这里 $b^A=q^{AB}g_{vB}$；$a=g(L,\partial_r)$，$q,b,a$ 在局部都是连续 $W^{1,2}$，$a$ 有正下界。无需 $g_{rr}=0$ 或 $g_{rA}=0$。下标 0 表示连续迹。只给出
\[
                     \partial_v\mu_0-\partial_A(\mu_0 b_0^A)=0 .
 \tag{8}
\]
则有下列结论。

1. $\partial_v q_0-\mathcal L_{b_0} q_0=0$ 作为分布，乘积在临界 $H^{1/2}$ 迹配对下定义。
2. 沿 $dy/dv=-b_0$ 的局部解唯一，截面间流双 Lipschitz，保面积，并在几乎处处微分意义下将一个截面的 $q_0$ 等距地拉回另一截面的 $q_0$。特别 $b_0=0$ 时 $q_0$ 逐点与 $v$ 无关。

假设是原来已有这样一族光滑内侧零叶，图的正则性直达底面。一般延拓上的单个零顶面还没有给出该条件。(8) 是 (21) 型无源条件，因 $G^{\cdot r}=\mu L$。并不要求把 $b_0$ 预先化零。第一项针对非线性真空中的真实屏幕度量。

### 4.1　零 Raychaudhuri 与切向 Codazzi

下文各中心盒可内缩。给每个 $r>0$ 定义
\[
 B=\tfrac12(\partial_v q-\mathcal L_b q),\quad
 \theta=\operatorname{tr}_q B,\quad \kappa=L\log a.
\]
$B$ 在本节用协变分量。$L$ 为零法向，$\nabla_L L=\kappa L$，正交分解写作
$\nabla_A L=B_A{}^C e_C+\tau_A L$。令 $T=\tau-d_y\log a$，有
\[
 \begin{aligned}
   \partial_v\mu-\partial_A(\mu b^A)&=\mu\theta,\\
        L(\theta/a)&=-|B|_q^2/a,\\
   \partial_v(\mu\theta/a)-\partial_A(\mu b^A\theta/a)
                 &= (\mu/a)(\theta^2-|B|_q^2),\\
   \operatorname{div}_q B-d_y\theta+
       (\partial_v-\mathcal L_b)T+\theta\tau&=0.
 \end{aligned}\tag{9}
\]
最后一式的直接核对如下。$\operatorname{Ric}(L,e_A)$ 的屏幕收缩是 $\operatorname{div}B-d\theta+\theta\tau-B\tau$。以 $g(N,L)=1$ 补一零架，$g(R(L,e_A)L,N)$ 是 $B\tau+(\partial_v-\mathcal L_b)\tau-d\kappa$，相加即得。$T,\tau$ 只需一阶导数，其坐标模至多 $C|\partial g|$。


在内盒中，每根生成线在其两端各容许固定正长度的 $v$ 区间。由 $\partial_v$ 归一化及 $b$ 一致有界即可。沿每条线对 $u=\theta/a$ 有 $du/dv\le-c u^2$，两个方向比较再积分给
\[
    |\theta|\le C,\qquad
       \sup_x\int |B(v,\Phi_r(v,x))|_q^2\,dv\le C .
 \tag{10}
\]
这里 $x$ 是固定 $v_*$ 截面的坐标，$\Phi_r(v,x)$ 为该线的 $y$，区间取在稍小内域。$\gamma_r=\Phi_r^* q$ 满足 $\dot\gamma_r=2\Phi_r^* B$，点是固定 $x$ 下的时间导数。由 (10) 和 Gronwall，
\[
       c I\le\gamma_r\le C I,\quad
   \sup_x\int|\dot\gamma_r(v,x)|^2\,dv\le C .
 \tag{11}
\]
所以各流图与逆有一致双 Lipschitz 界。若有极限曲线解 $y(v)$，沿其计算 $\Phi_r(v,\cdot)^{-1}(y(v))$ 的导数，至多为 $C\|b-b_0\|_\infty$。因此极限流唯一，且已包含每条解。记该流为 $\Phi_0$。由 (8)，$\mu_0\,dy$ 随流传送。在分布等式中测试以 $\Phi_r$ 逆传的光滑函数即可，误差同上。必要时将流在稍大盒内定义，再讨论内盒及其时间截面。

### 4.2　良好径向层和要证明的能量不等式

取 $r_j\downarrow0$，$h_j=\sqrt{r_j}$，使在固定内盒
\[
 h_j\|\partial g(r_j)\|_{L^2(dvdy)}=o(1),\qquad
         \|g(r_j)-g_0\|_{L^2(dvdy)}=o(h_j).
 \tag{12}
\]
第一式来自一阶能量在二进层上取平均，第二式对所有 $r_j$ 都由径向积分成立。以下省去 $j$，$h$ 指该尺度，$dV=\mu\,dvdy$。固定内域的 $L^p$ 范数可用 $dV$ 或 $dvdy$。

由 (8) 和 (9) 第一式，$\theta\rightharpoonup0$ 弱星于 $L^\infty$。第三式配测试函数，连续系数均收敛且右侧局部 $L^1$ 有界。于是对任一固定内紧光滑 $\eta$，
\[
       \int\eta^2(|B|^2-\theta^2)\,dV=o(1) .
 \tag{13}
\]
此处可先得带 $1/a$ 的结论，再以连续的极限 $a_0$ 作一致逼近。要证明的是 $B$ 没有低频剩余，即 $B\rightharpoonup0$。不能把 (13) 中 $\theta^2$ 换成弱极限的平方。

### 4.3　时间平滑须跟随生成线

取一个固定小量 $\delta>0$。将 $\theta$ 在 $(v,x)$ 中按 $v$ 平滑至尺度 $\delta$，再送回原坐标，得 $\theta_\delta$。由 $\theta/a$ 在每条线上单调且有共同界，以及 $a$ 的一致连续性，
\[
 \|\theta-\theta_\delta\|_2\le e(\delta)\to0,
 \qquad \|\theta_\delta\|_\infty\le C,\quad
                   |L\theta_\delta|\le C_\delta .
 \tag{14}
\]
这里第一估计对所有所取的层一致。令 $\psi=\eta\theta_\delta$。接下来构造一族空间向量场 $Y$，使其梯度预算近于 $\|\psi\|_2$，散度逼近 $\psi$，而沿流的 Lie 导数在 $L^2$ 仅有 $O_\delta(h)$。最后这个要求使 (9) 的挠率项能由 (12) 支付。


### 4.4　随动的二维椭圆问题

缩小支集后，在固定标签盘上逐时解光滑 Dirichlet 问题，度量为 $\gamma=\gamma_r$，
\[
                (\Delta_\gamma-h^{-2})f=\psi,\qquad
                         f|_{\partial}=0 .
 \tag{15}
\]
右侧按相应标记拉回。以下标量或张量均可用原屏幕或随动坐标表达。最大原理及测试 $f$ 给
\[
                 \|f\|_\infty\le Ch^2,\qquad
                  \|df\|_{2}\le Ch .
\]
没有要求原屏幕坐标到随动坐标的二阶估计。

**关键估计。** 在随动标签下有
\[
 \|d\dot f\|_2+h^{-1}\|\dot f\|_2+
                  \|\partial_v(\gamma^{-1}df)\|_2\le C_\delta h .
 \tag{16}
\]
对 (15) 的体积散度形式取时间微分，测试 $\dot f$。因 $\partial_v\log\sqrt{\det\gamma}=\theta$ 有界，$\dot\psi$ 有界于 $C_\delta$，仅开头两项的和 $M$ 满足
\[
         M\le C_\delta h+C\|\,|\dot\gamma|\,|df|\,\|_2 .
\]
最后一项的平方由 (11) 至多为
$C\int\sup_v|df(v,x)|^2dx\le C(h^2+hM)$，此处只用一维基本定理。吸收得 $M\le C_\delta h$，从而升指标后也有 (16)。只在每个实际光滑层上做微分，常数由 (10)–(14) 决定。

另有
\[
             \|h^{-2}f\|_2\le C e(\delta)+o_\delta(1),
 \qquad     \|\Delta_q f\|_2\le\|\psi\|_2 .
 \tag{17}
\]
为证第一式，在原屏幕坐标中测试 (9) 第一式与 (8) 的差。对 $\varphi=h^{-2}\eta f$，
\[
 \left|\int\mu\theta\varphi\,dvdy\right|
 \le \|\mu-\mu_0\|_2\|L\varphi\|_2+
             C\|b-b_0\|_2\|d_y\varphi\|_2=o_\delta(1),
\]
因为两个导数范数分别是 $O_\delta(1)$、$O(h^{-1})$。测试支于盘内，不碰移动边界。故在 (15) 中测试 $-h^{-2}f$，用 (14) 即得。第二式将 (15) 平方积分，混合项分部后非负。由此控制了尺度 $h$ 以上的低频，完全不需 $b_0$ 的点态微分。


### 4.5　临界屏幕的一项截断 Bochner 估计

还需二阶空间导数，不能给 $q$ 加 Dini 模假设，也不能从一阶能量直接断言 $\operatorname{grad}_q f$ 一致有界于 $Ch$。下面用二维性绕过这个问题。令
\[
 Y=\operatorname{grad}_q f,\quad s=|Y|_q,\quad
 Z=z(s)Y/s,\qquad z(s)=
 \begin{cases}s&s\le Mh,\\ 2Mh-(Mh)^2/s&s>Mh.\end{cases}
\]
固定 $M\ge1$，记 $a_1=z'(s),\ a_2=z(s)/s$，零处分量均取一。则 $0<a_1\le a_2\le1$ 且 $a_2/a_1\le C(1+s/(Mh))$。在首向量沿 $Y$ 的正交基中，$DZ=\operatorname{diag}(a_1,a_2)D^2 f$，$D^2 f$ 是 $q$-Hessian。二阶行列式给出精确恒等式
\[
     \operatorname{tr}((DZ)^2)-(\operatorname{div} Z)^2
                 = a_1a_2\big(|D^2 f|^2-(\Delta f)^2\big).
\]
取固定光滑内截断 $0\le\zeta\le1$，在 $\eta$ 支集周围等于一。在原屏幕上积分 $q$ 的散度恒等式
$\operatorname{div}(Z\operatorname{div}Z-D_Z Z)
=(\operatorname{div} Z)^2-\operatorname{tr}((DZ)^2)-K |Z|^2$，
权 $\zeta^2$。令
\[
                 E^2=\int \zeta^2 a_1a_2 |D^2 f|^2\,dV .
\]
微分截断的项至多 $C E\|z\sqrt{a_2/a_1}\|_2\le C_M h E$，因为 $\|s\|_2\le Ch$。曲率项用原坐标内 $q$ 的正交架联络一形式 $\alpha$，$K\mu\,dy=\pm d_y\alpha$，$|\alpha|\le C|\partial_y q|$。由
$|d_y |Z|^2|\le 2z a_1 |D^2f|\le C Mh\sqrt{a_1a_2}|D^2 f|$
及 (12)，该项不超过
\[
         C_M\|\partial_y q\|_2 (h E+h^2)=o_M(1)(1+E).
\]
故对任一固定 $M$，在 $\zeta=1$ 区内有
\[
 \int_{\{\zeta=1,\ |Y|\le Mh\}} |D^2 f|^2\,dV
                         \le\|\psi\|_2^2+o_M(1).
 \tag{18}
\]
截断只需 $C^1$，亦可在每个光滑层内作平滑逼近。整个论证未用原屏幕曲率的绝对积分。


### 4.6　动量约束排尽剩余剪切

另取平滑非增截断 $c(s)$，在 $s\le Mh$ 上为一，$s\ge e^3 Mh$ 上为零，$|s c'(s)|\le1$。令 $W=c(s)Y$。径向映射的两个导数特征值 $c,c+s c'$ 的绝对值至多一。因此在 $\eta$ 支集内，(18) 给
\[
  \int |DW|^2\,dV\le \|\eta\theta_\delta\|_2^2+o_M(1),\qquad
                   |W|\le C M h .
\]
由 (16) 与 $|s c'|\le1$，在随动标记下
\[
       \|\dot W\|_2\le C_\delta h+C\|\,|\dot\gamma|\,|df|\,\|_2
                         \le C_\delta h .
\]
在原坐标这正是对 $[L,W]$ 的估计，取 $[L,\eta W]$ 也没有损失。由 (17) 和 $|\theta|\le C$，
\[
  \int\eta\theta\operatorname{div}W\,dV
     =\int \eta^2\theta^2\,dV+O(e(\delta)+M^{-1})+o_{\delta,M}(1).
 \tag{19}
\]
确实，$s>Mh$ 的体积至多 $C/M^2$，$\Delta f$ 和 $\operatorname{div}W$ 在所测域的 $L^2$ 有界，其余直接用 (15)。

以 $\eta W$ 测试 (9) 末式。沿 $L$ 分部后挠率项只含
$T([L,\eta W])$ 和 $\theta(\tau-T)(\eta W)$（符号对估计无影响），由 (12)、(16) 均为 $o_{\delta,M}(1)$。空间分部中微分 $\eta$ 的项同样趋零。故
\[
        \int \eta B:DW\,dV=
                 \int\eta\theta\operatorname{div}W\,dV+o_{\delta,M}(1).
\]
这里 $DW$ 的指标按 $q$ 调整。由 (13) 和 (19)，在 $\eta$ 非零域上
\[
   \int|\eta B-DW|^2\,dV
                     \le C(e(\delta)+M^{-1})+o_{\delta,M}(1).
 \tag{20}
\]
在此域内任取紧支测试。$DW$ 的普通导数部分因 $W\to0$ 一致而分布趋零，联络部分由 $CMh\|\partial_y q\|_2=o_M(1)$ 也趋零。先令 $j\to\infty$，再令 $\delta\downarrow0,\ M\uparrow\infty$，得到
\[
                      B\rightharpoonup0\quad\hbox{局部于 }L^2 .
\]
这一步保留了高频 Hessian 型能量，未假设或推出每层的膨胀平方强趋零。

### 4.7　原来标记下的等式

沿 (12) 各层，$q,b$ 在内紧块对各自的迹强 $H^{1/2}$ 收敛。实证可将迹在 $v,y$ 以半径 $r_j$ 平滑，其与迹的 $L^2$ 距离为 $o(\sqrt{r_j})$，一阶导数为 $o(1/\sqrt{r_j})$，由半阶 Sobolev 的平移差商或 Fourier 分解即得。与实际层相减后用 (12) 插值。因而 $\partial_v q-\mathcal L_b q=2B$ 的分布极限给
\[
                     \partial_v q_0-\mathcal L_{b_0} q_0=0 .
 \tag{21}
\]
乘法在成对的 $H^{-1/2},H^{1/2}$ 意义中进行，光滑测试函数可乘入。这里也允许乘任何固定连续 $H^{1/2}$ 标量或矩阵作测试，局部化后由平滑逼近，可同时用一致收敛和强半阶收敛。


### 4.8　弱等式确实给出有限时间等距

不能仅依 (21) 对 Lipschitz 流的导数直接使用光滑链式法则。以下给出从差分到真实拉回的证明。本小节略去极限下标，$q,\mu,b$ 均为迹。令
\[
   F_s(v,y)=\Phi_0(v+s,\Phi_0(v,\cdot)^{-1}(y)),\quad
   P(v,x)=D_x\Phi_0(v,x),\quad
   \bar q(v,x)=P(v,x)^Tq(v,\Phi_0(v,x))P(v,x) .
\]
以 $D$ 表示当前空间坐标微分。取
\[
       M_s=(D F_s)^T q(v+s,F_s) D F_s-q(v,y).
\]
在内区有
\[
            \|M_s\|_{L^2(v,y)}\le C|s|,\qquad
            \|M_s(v,\cdot)\|_\infty\le C\sqrt{|s|}
 \tag{22}
\]
（第二式对每个固定 $v$ 的内截面）。先在每个光滑层看相应差。随动度量差是 $\dot\gamma_r$ 在时间段上的积分，故 (11)、有界坐标变换和 Minkowski 积分不等式给两个估计。过极限时，$D F_{s,r}$ 只弱星收敛，但
\[
 Z\longmapsto \max\{0,\ \sup_{|\xi|=1}
           (q(v+s,F_s)[Z\xi,Z\xi]-q(v,y)[\xi,\xi])\}
\]
为凸函数，且里面的度量系数一致收敛。故 (22) 对正部的算子范数成立。负部可用逆映射上的同一个结论，因全都一致双 Lipschitz，换元和矩阵共轭只有固定代价。由 (22) 及链式法则对每个固定 $s$ 作拉回，$\bar q$ 有 $L^2$ 时间导数，其每个时截面的取值与时间连续代表相同。

下一步需去掉差分中的二次误差。有
\[
 \|q(v+s,F_s)-q(v,y)\|_{L^2(v,y)}=o(\sqrt{|s|}),\qquad
                   \|D F_s-I\|_{L^2(v,y)}=o(\sqrt{|s|}).
 \tag{23}
\]
第一式由半阶迹、流图双 Lipschitz 和位移 $O(|s|)$ 得到。可把 $q$ 以 $|s|$ 尺度平滑，沿流积分平滑量的导数，余项换元即可。对第二式，在小空间盘内冻结 $q(v,y)$ 于常数 $q_c$，振幅至多 $\varepsilon$。每个 $D F_s$ 行列式几乎处处为正，因流保持定向。则到 $q_c$ 旋转群的距离受
\[
   C\big(|M_s|+|q(v+s,F_s)-q(v,y)|+
                   \varepsilon |D F_s-I|\big)
\]
控制，最后一项来自常系数误差两处之差。用固定线性换元后的 [Friesecke–James–Müller，定理 3.1](https://dept.aem.umn.edu/~./james/research/Publications_Files/PDF/73.pdf)，将到群的距离换为到一个旋转的 $L^2$ 距离。旋转自身与 $I$ 的距离乘盘面积平方根，由这个误差加 $C|s|$ 控制，只需对 $D F_s-I$ 在盘内作平滑平均分部。可在 $q_c$ 的圆盘上应用，常数在吸收处与半径无关，平均的常数可依赖已固定的半径。取 $\varepsilon$ 小吸收，有限覆盖并按 $v$ 积分得到 (23)。


最后 $M_s/s$ 由
\[
 (M_s/s)(v,\Phi_0(v,x))
        =P(v,x)^{-T}\frac{\bar q(v+s,x)-\bar q(v,x)}s P(v,x)^{-1}
\]
强 $L^2$ 收敛。对其以光滑内紧矩阵乘 $\mu\,dvdy$ 测试。由 (23)，除以 $s$ 后可删掉 $\Delta q=q(v+s,F_s)-q(v,y)$ 与 $D F_s-I$ 中任意至少二次的项。第一项 $\Delta q/s$ 在此配对中的极限是 $\mu(\partial_v-b\cdot D)q$，即由保面积换元将差分搬到光滑测试上。这也就是 (8) 分部后的半阶配对，合法性由 (8) 的 $H^{-1/2}$ 等式与 $q$ 乘测试的 $H^{1/2}$ 正则性保证。另外
\[
       \frac{F_s-y}s=-\frac1s\int_0^s b(v+t,F_t(v,y))\,dt
                                   \longrightarrow -b
               \quad\hbox{强 }H^{1/2}_{\rm loc}.
\]
确实双 Lipschitz 复合在半阶空间一致有界，光滑函数由一致收敛和一阶有界插值，其余用稠密性。故对应两个线性项恰为 $-\mu[(Db)^T q+q Db]$。总极限由 (21) 为零。强极限的式子给 $\partial_v\bar q=0$，再用 (22) 取得每个截面的等距等式，完成定理 2。∎

**含义。** 这一步用到了两个独立的二维量。时空真空的零动量约束把膨胀的平方成本计入屏幕形变，二维行列式则在角向曲率可能很大时仍给出系数一的估计。在证明中把两者任一放宽为任意常数，都会丢失 (20) 的结论。内层只需沿一列由原图能量给出的好层。还没有给出一般出口都具有满足本节假设的光学函数。


## 5　无需假设零叶族的两种应用条件

### 5.1　允许使用一列光学层

定理 2 的证明实际上只用了趋于顶面的**一列**光滑零超曲面。各层标成同一 $(v,y)$ 盘，$\partial_v-b_j^A\partial_A$ 为零生成元。下列条件就足够。

* $q_j,b_j$ 一致趋于连续 $H^{1/2}$ 的 $q_0,b_0$，极限满足 (8)，$q_0$ 正定。存在 $h_j\downarrow0$，使
\[
 \|(q_j-q_0,b_j-b_0)\|_2=o(h_j),\qquad
  h_j\|(\partial_{v,y}q_j,\partial_{v,y}b_j)\|_2=o(1).
\]
* $\nabla_{L_j}L_j=(L_j\log a_j)L_j$，$a_j$ 一致趋于连续正函数，且
$h_j(\|\tau_j\|_2+\|d_y\log a_j\|_2)\to0$。也可直接要求 $T_j,\tau_j$ 的这两个小量。
* 均在固定较大开盒上成立，不要求生成线可走出无穷远。

各式只在层内求导。没有在证明中使用 $\partial_r a_j$ 的任何一致导数预算。特别 $a_j$ 的极限只需连续，可不具备半阶迹。

### 5.2　任意平移且仅 $H$ 不依赖 $y$

**定理 3。** 在 (2) 的全平移情形，只要 $H=H(r,v)$，就能从 (1) 得出 $q_0$ 与 $v$ 无关。这里不假设 $H=O(r)$、任何横向导数的到边界极限，也不假设 $H$ 同号。若 $b_0$ 未化零，使用 (8) 代替 (1)，结论改为定理 2 的两项。

证明。选固定非负光滑紧支 $\phi(y)$ 非零，置 $m=\int\mu\phi\,dy$。将 (4) 第四式按 $\mu\phi$ 积分，$\operatorname{div}\omega$ 移导给 $\phi$。于是
\[
   J(r,v)=\int\mu\phi(H_r-2\theta)\,dy,\qquad
                    \partial_r J\in L^1(dr\,dv).
\]
所需估计只是 $U,B,\omega,\ell,\theta,H_r$ 的平方可积，以及对它们的乘积用 Cauchy。利用 $H$ 与 $y$ 无关，
\[
           J=m H_r-2m_v+H m_r-2\int\mu\, b^A\partial_A\phi\,dy .
\]
所以
\[
        c=H_r-2m_v/m+H m_r/m
\]
有 $L^1_v$ 主导的逐点径向迹，且在 $0<r<R$ 上与该迹之差的上确界的 $L^1_v$ 范数趋零。

取 $R(\sigma,v_*)=\sigma$，令 $\partial_vR=-H(R,v)/2$，未触边时光滑且严格保序。在这个区域
\[
      \partial_v\log\{R_\sigma m(R,v)\}=-c(R,v)/2 .
 \tag{24}
\]
需证明所有充分小的 $\sigma>0$ 轨道走满同一内窗，而非预设这种存在性。设 $s=\int_0^r m(p,v)\,dp$，在轨道上
\[
  \frac{ds}{dv}=-\tfrac12\int_0^r c(p,v)m(p,v)\,dp .
\]
等式的径向积分可在弱导数意义使用，因 $m_v$ 可积，$H(0)=0$，且对固定正 $r$ 可把 $s$ 写成某个固定内层以下的积分与内区光滑积分之和。由 Gronwall，$R\asymp\sigma$。故 (24) 给 $R_\sigma$ 一致双侧界，并有连续正的一致极限，因右侧沿任意这些轨道在 $L^1_v$ 中趋于同一函数。

现在各 $\sigma$ 水平面均为零面，$a=R_\sigma$，屏幕 $q,b$ 只需复合 $r=R$，$\partial_y\log a=0$。$R_v$ 有界，$R_\sigma$ 双侧有界，$L$ 与原 (3) 的 $L$ 相同，故 $\tau=-\omega$。取趋零子列，$h=\sqrt{\sigma}$，由径向积分和换元，§5.1 的全部条件成立。结论由定理 2 得到。∎

这也包含 R6-L 命题 8.2 的 $H$ 横向不变分支。一般 (2) 中 $H$ 可依赖 $y$ 而 $b$ 也可非零，故定理 1 与 3 的并集仍有限制。


## 6　从任意连续图出发的切向真空约束

这里给出另一种证明途径。下面不假设适配管、内侧光学层或高斯零坐标。机制是直接使用 Einstein 方程中不含二阶法向导数的四个约束。仅取得各项的分布迹不够，还要辨别二次缺陷的符号。

**定理 4。** 设有一片零顶图，其内侧光滑真空，度量至顶连续非退化，且顶图满足无源式。假定已拉平为 $r=0$，存在趋于零的一列内层 $r_j>0$，度量在这些层上一致趋于顶值，一阶导数（包括法向导数）在各层的 $L^p_{\rm loc}(dy)$ 对某个 $p>2$ 一致有界，$y$ 此处表示三个切向坐标。则顶面的屏幕零第二基本形式为零，按几乎处处意义。条件可在每个内紧块分别给出，$p$ 和层列可变化。特别，**任意局部 Lipschitz 度量出口的无源开图**都满足此结论，不要求顶面预先 $C^1$。一般连续 $W^{1,2}$ 出口只在体内有一阶平方可积性，后面单列这项差距。

### 6.1　四个约束的散度写法

记 $J=\sqrt{|\det g|}$，$\pi^{ab}=J g^{ab}$，
\[
    A^a_{cd}=\Gamma^a_{cd}-\delta^a_{(c}\Gamma^m_{d)m},
 \qquad D^a=\pi^{cd}A^a_{cd}.
\]
$a,b,c,d$ 遍及时空，下文 $i,j$ 则为切向指标。定义
\[
 F^j_b=\delta^j_bD^r-\pi^{ja}\Gamma^r_{ab}
                    +\pi^{ra}\Gamma^j_{ab}-\delta^r_bD^j,\qquad
 Q_b=(\partial_b\pi^{cd})A^r_{cd}
                -\tfrac12\delta^r_b(\partial_a\pi^{cd})A^a_{cd}.
\]
则确切地有
\[
     2J(\operatorname{Ric}^r{}_b-\tfrac12\delta^r_b R)
                   =\partial_j F^j_b-Q_b .
 \tag{25}
\]
为核对，取 $X=\partial_b$，$h=\mathcal L_Xg$，联络的变分为 $\partial_b\Gamma$。由协变导数交换，
\[
 \pi^{cd}\partial_b A^r_{cd}
   =J(\nabla_a h^{ra}-\nabla^r\operatorname{tr}h)
   =\partial_a(\pi^{ak}\Gamma^r_{kb}-\pi^{rk}\Gamma^a_{kb})
                       +2J\operatorname{Ric}^r{}_b.
\]
括号的 $a=r$ 项恒零。另有 $JR=\partial_aD^a-\tfrac12(\partial_a\pi^{cd})A^a_{cd}$，由 Christoffel 公式代入即可。相减得 (25)。特别，(25) 可只在一张内层上使用，$F$ 对一阶射流线性，$Q$ 为二次型。


### 6.2　冻结零平面上精确的半正定性

在顶面一点作保持 $r$ 的常线性变换，把度量化为 $2\,dr\,dv+(dy^1)^2+(dy^2)^2$，使 $\nabla r=\partial_v$。考虑一套实一阶射流，切向部分形如
\[
      \partial_i g_{ab}=\xi_i h_{ab},\qquad
      (\xi_v,\xi_1,\xi_2)=(\lambda,k)\ne0,\quad
      \partial_r g_{ab}=p_{ab}.
\]
暂不对 $h,p$ 作其他限制。要求符号约束
\[
                          \xi_j F^j_b=0\quad(\text{全部 }b).
 \tag{26}
\]
则
\[
                         Q_v\ge0 .
 \tag{27}
\]
这是本节关键的符号。法向射流不是按同一四维波向量给定，故不能直接套四维特征锥结论。

列出完整代数。记
\[
 H=h_{vv},\quad B_A=h_{vA},\quad C_{AB}=h_{AB},\quad
 \tau=\operatorname{tr}C,\quad M=h_{rv},\quad R_A=h_{rA},
 \quad F=p_{vv},\quad P_A=p_{vA},\quad Z=\operatorname{tr}(p_{AB}).
\]
这里 $R_A,F$ 是代数变量。$h_{rr},p_{ra}$ 不出现。约束依次为
\[
 \begin{aligned}
 &2\lambda k\cdot B-\lambda^2\tau-|k|^2H=0,\\
 &\lambda^2 R-\lambda P+
       k(F-\lambda M+k\cdot B-\lambda\tau)+\lambda Ck-|k|^2B=0,\\
 &\lambda Z-\lambda k\cdot R+|k|^2(M+\tau)-k\cdot P-C(k,k)=0 .
 \end{aligned}
\]
而 $Q_v=\lambda\mathcal Q$，其中
\[
 \begin{aligned}
 \mathcal Q={}& HZ/2+R\cdot(\lambda B-kH)+\tau F/2-B\cdot P\\
   &+M(k\cdot B-\lambda\tau)+\tau k\cdot B-\lambda\tau^2/2
                      -C(k,B)+\lambda |C|^2/2 .
 \end{aligned}
 \tag{28}
\]
这些式子可由 $F^j_i=\delta^j_i D^r+\lambda h_{ji}-\xi_j h_{vi}$ 对屏幕 $j$，$F^v_i=\delta^v_iD^r+\lambda h_{ri}-p_{vi}$ 直接计算。注意前式只在 $i$ 切向时使用，法向约束含标量曲率项。

若 $\lambda=0$，结论立即成立。否则，先将 $(M,R)$ 加 $(m,w)$，同时 $(F,P,Z)$ 加 $(2\lambda m,\lambda w+km,2k\cdot w)$；约束与 (28) 恒不变。可置 $M=R=0$。再分别作两种变换
\[
    (B,C)\mapsto (B+\lambda z,C+k\otimes z+z\otimes k),\qquad
    (H,B)\mapsto (H+2\lambda t,B+kt).
\]
三条约束均保持。沿这两个方向 (28) 的一阶变化恰是第二条约束与 $z$ 配对、第三条约束乘 $t$。故可先消 $H$ 再消 $B$，第一条随即迫使 $\tau=0$，余下 $Q_v=\lambda^2|C|^2/2$。这也给复 Fourier 系数对应的 Hermite 二次型结论，对实虚两部相加即可。∎


### 6.3　只在三维层上作弱极限

在一内紧块上取子列。记 $Z_j$ 为实际一阶射流，$Z$ 为弱 $L^p$ 极限，$W_j=Z_j-Z$。切向部分的弱极限是顶值的切向导数，法向只记为一个未知 $L^p$ 张量。算子 $\mathcal A$ 作用在 $W_j$ 上的分量取切向导数的 curl，以及 $\partial_j F^j_b(g_0,W_j)$。它是连续系数的散度型一阶算子，并有
\[
                  \mathcal A W_j\to0\quad\hbox{强 }H^{-1}_{\rm loc}.
 \tag{29}
\]
curl 恒零。其余四式可把系数换成所在层的实际值，误差在 $H^{-1}$ 趋零。由 (25) 和真空，散度局部有界于 $L^{p/2}$，同时有界于 $W^{-1,p}$。为兼容 $p$ 任意接近 2，先用有界测度到 $W^{-1,s}$ 的内紧性（$1<s<3/2$，对偶 Morrey 紧嵌入），再和 $W^{-1,p}$ 插值得 $H^{-1}$ 内紧性。分布极限唯一即得 (29)。

令 $l=\nabla r|_0$，它在顶面切向；定义 $\mathcal Q_y(W)=l^i Q_i(g_0,W)$。对任何非负紧支测试 $\phi$，
\[
              \liminf_j\int \phi\,\mathcal Q_y(W_j)\,dy\ge0 .
 \tag{30}
\]
给出直接的 Fourier 证明以界定紧性要求。对任意 $\delta>0$，冻结符号满足
\[
 \mathcal Q_y(W)\ge -\delta|W|^2-C_\delta|\mathcal A_y(\xi)W|^2,
                                       \qquad |\xi|=1 .
\]
否则用单位向量和紧性取极限，curl 条件给 $\partial_i g=\xi_i h$，即与 (26)–(27) 矛盾。常线性换元保持散度主符号和二次密度的符号。对光滑截断的 $W_j$ 积分这个 Fourier 不等式。低频部分因弱零且固定紧支而趋零，高频的最后一项由冻结算子的 $H^{-1}$ 范数控制。将其换回原算子，误差至多是系数振幅乘局部 $L^2$ 范数，截断交换子为零阶的弱零列故在 $H^{-1}$ 中强零。以小球平方分割求和，先固定 $\delta$ 再令振幅趋零，最后 $\delta\downarrow0$。连续非负权由一致逼近即可。这证明 (30)。

令 $Q_i^*$ 为实际二次量的弱 $L^{p/2}$ 极限。由线性交叉项弱收敛及系数一致收敛，
\[
    \partial_j F^j_i(g_0,Z)=Q_i^*,\qquad
        l^i Q_i^*\ge l^i Q_i(g_0,Z).
\]
因此在顶面
\[
             l^i\big[\partial_j F^j_i(g_0,Z)-Q_i(g_0,Z)\big]\ge0 .
 \tag{31}
\]
特别这是一个由发展内侧传到顶面的有号二次缺陷，并未把全真空方程跨界延拓。


### 6.4　法向未知量在零面消失

对光滑零面数据及任意光滑法向射流，$l=\nabla r$，记 $\nabla_l l=\kappa l$，$B$ 为屏幕第二基本形式，$\theta=\operatorname{tr}B$。先任取光滑内填充以计算，(25) 与零 Raychaudhuri 给
\[
   l^i[\partial_j F^j_i-Q_i]
          =2J\{-l(\theta)+\kappa\theta-|B|^2\}.
 \tag{32}
\]
这里 $\theta=J^{-1}\partial_i(J l^i)$，因 $\Box r=\theta+2\kappa$ 且 $\partial_r g^{rr}=2\kappa$ 于该零面。$B$ 也只由切向数据决定，法向未知量只进入 $\kappa$。等式可对连续 $W^{1,p}$ 顶数据和 $L^p$ 法向射流作分布解释。局部把诱导退化度量写成 $q_{AB}(dy^A+b^A dv)(dy^B+b^B dv)$，将 $q,b$ 和带法向指标的零阶量同时光滑逼近，保持切面严格为零面，法向射流单独逼近。取一致和强 $W^{1,p}$、强 $L^p$ 收敛。所有二次项可直接取极限，一阶散度项先分部，所得系数导数乘积也可取极限。无源式使 $\theta=0$，(31) 与 (32) 得 $-|B|^2\ge0$，定理 4 的首项成立。

### 6.5　Lipschitz 原图的适用性

原坐标取 $t$ 线严格类时，未来图 $t=f(y)$ 为 Lipschitz。无源式为
$\partial_i[G^{ij}(f,y)\partial_j f-G^{i0}(f,y)]=0$，
$G^{ij}$ 一致正定。如果度量 Lipschitz，系数也 Lipschitz。标准差商得 $f\in W^{2,2}_{\rm loc}$，再由非散度形式的内估计得 $W^{2,p}_{\rm loc}$ 对一切有限 $p$，特别 $C^{1,\alpha}$ 对每个 $\alpha<1$。这里也可局部冻结连续主系数，用常系数 $L^p$ 二阶估计吸收小振幅，右侧只含一阶有界项。

拉平 $r=f-t$，内层 $t=f-r_j$。度量的全部一阶导数由原图的统一 Lipschitz 界和 $D^2 f$ 控制。(25) 在每一内层可用，先将 $f$ 以光滑 $f_n$ 逼近，固定 $r_j$ 后所测各层都在物理内紧块上，按 $C^1$ 和 $W^{2,p}$ 收敛即可。坐标本身未要求跨界光滑，亦未要求跨界真空。更一般地，内图一阶导数在所取层有统一 $L^p$ 界并且图函数已是 $C^1\cap W^{2,p}$ 时也适用。∎


## 7　临界层中只限制两个标量组合

以下回到 (1)(2)。本节不需要光学叶族、全联络层界、横向平移消失于内区或旋转向量场。(4) 中有一个消去平移散度的量，能把有符号的膨胀和没有符号的集中分开。

在每个固定内紧 $(v,y)$ 盒，令
\[
    h=\sqrt R,\qquad d\nu_R=R^{-1}dr\,dv\,dy,\quad R<r<2R,\qquad
   d=\partial_A b^A,\quad A=H_r+d=-\partial_\alpha g^{\alpha r}.
\]
以下“平方一致可积”指相对 $\nu_R$，即 $\lim_{M\to\infty}\limsup_{R\downarrow0}\int_{|A|>M}|A|^2 d\nu_R=0$。它允许界内快速振荡，无须强收敛。记 $\|\cdot\|_{p,R}$ 为层范数。

**定理 5。** 假定
\[
     A\text{ 平方一致可积},\qquad
                   \|d_y H\|_{2,R}\le C\sqrt R.
 \tag{33}
\]
则屏幕度量 $q(0,v,y)$ 与 $v$ 无关。第二项只涉及逆度量单个分量 $-g^{rr}$ 的角向导数。第一项允许两项各自无界。譬如 $H$ 有 $C^{1,1/2}$ 界且 $d$ 一致有界即可，其他连接分量只需原题的体 $L^2$。此处 $b|_0=0$ 和 (1) 保留。证明不对 $D^2g$ 作任何假设。

### 7.1　不可直接相乘的一项强迹

在所有略扩大的相邻固定倍数层上，
\[
        \|b\|_{2,R}+\|H\|_{2,R}=o(h),\qquad
              \|\partial g\|_{2,R}=o(h^{-1}) .
 \tag{34}
\]
由 (4) 第四式及 $2\omega^A=\partial_r b^A$，
\[
      W=H_r-2\theta-d,\qquad
      W_r=2\omega^A\partial_A\log\mu
                             -4|\omega|^2+2\operatorname{tr}(UB)\in L^1 .
 \tag{35}
\]
故 $W$ 强 $L^1(dvdy)$ 趋于固定 $W_0$，且差的径向上确界也趋零于该范数。令 $s=\partial_v\log\mu$，则
\[
              s=(A-W)/2+b^A\partial_A\log\mu+H\ell/2 .
 \tag{36}
\]
末两项的层 $L^1$ 为 $o(1)$，由 (34)。由 (1) 得 $s$ 在归一化层平均下分布趋零，故 $A$ 的层平均弱 $L^2$ 趋于 $W_0$，特别 $W_0\in L^2$。于是
\[
               s=(A-W_0)/2+e_R,\qquad \|e_R\|_{1,R}\to0 .
 \tag{37}
\]
最后的 $e_R$ 不可直接与膨胀相乘。


### 7.2　径向输运项的强度

记 $\bar u(r)=r^{-1}\int_0^r u(p)\,dp$，$V=H/r$。则
\[
                 V=\bar A-\partial_A\bar b^A .
\]
这里 $\bar A$ 的平方在归一化层上一致可积。可用 Jensen，交换积分后按二进层分解，较小层的贡献按相对厚度求和。$\|\bar b\|_{2,R}=o(h)$，$\|d_yV\|_{2,R}=O(h^{-1})$。以 $\phi^2 V$ 测上式，$\phi$ 是稍大角盘中的固定内截断，空间分部给 $\|V\|_{2,R}\le C$。具体地，微分 $V$ 项为 $o(1)$，微分截断项可用 $\|\phi V\|_{2,R}$ 吸收。再以 $\phi^2\operatorname{sgn}(V)(|V|-M)_+$ 测，空间分部仍为 $o(1)$，一致于 $M$，剩下由 $\bar A$ 在 $\{|V|>M\}$ 上的平方积分控制。故
\[
                       V\text{ 也平方一致可积}.
 \tag{38}
\]

由 (4) 最后一式改用**坐标体积**的散度，此时不会有 $\theta^2$ 项，
\[
 \operatorname{div}_{0}(\theta L)
         =-|B|^2-A\theta-\tfrac12\Delta_q H-\omega^\sharp(H).
 \tag{39}
\]
先以 $\phi(v,y)^2\zeta(r/R)^2$ 测，$\zeta$ 光滑紧支于固定倍数层。分部时 $L$ 对截止的导数受 $C(1+|V|)$ 控制，保留一个未微分因子，用 $|\theta|\le\sqrt2 |B|$ 与 (38) 吸收。$\omega^\sharp(H)$ 和 $\Delta_q H$ 的低阶系数误差由 $\|d_yH\|_{2,R}\|\partial g\|_{2,R}=o(1)$ 支付，拉普拉斯主项按角分部。由此
\[
                       \|\theta\|_{2,R}+\|B\|_{2,R}\le C .
 \tag{40}
\]
每个固定倍数层都可如此估计。$\theta$ 的任一固定平滑径向加权平均在 $L^2(v,y)$ 弱趋零，因为按定义它等于 $s-d$ 加层 $L^1$ 小量。

为去掉 (39) 测试时的径向截断项，需要平均意义的 $V\theta\to0$。用 (4) 第三式，局部有
\[
    \mu\theta=\partial_A U^A+e,\qquad
   \|U\|_{2,R}=o(h),\quad \|e\|_{1,R}=o(1) .
 \tag{41}
\]
此式中 $U^A$ 仅为辅助向量。事实上 $\mu K$ 是屏幕架联络一形式的外微分，系数受 $C|\partial_y q|$ 控制。把该项和 $-\partial_A(\mu\omega^A)$ 的通量从零至 $r$ 积分给 $U^A$，$-|\omega|^2\mu$ 的积分给 $e$。积分常数由 $\mu\theta$ 的平均迹为零消掉，亦可由 (1)(34) 直接看出。用截于 $[-M,M]$ 的 $V$ 乘 $\phi(v,y)\zeta(r/R)/\mu$ 测 (41)，空间分部项为 $o_M(1)$，因为测试的角梯度范数至多 $C_M/h$。再用 (38)(40) 去截断。因此对任意这类权
\[
              \int\phi\zeta V\theta\,d\nu_R\longrightarrow0.
 \tag{42}
\]


### 7.3　以可控斜率代替面积函数

需要同样消去 $A\theta$。在所测固定倍数层上设
\[
 u=\log\mu-\log\mu_0^{(R)},\qquad S=(A-W_0)/2,
\]
其中 $\log\mu_0^{(R)}$ 指 $\log\mu_0(y)$ 在尺度 $R$ 的角向光滑化。因 $\mu_0$ 连续且对数有半阶 Sobolev 迹，$u=o(1)$ 一致，$h\|d_y\log\mu_0^{(R)}\|_2=o(1)$。结合 (34)(37)，
\[
       (\partial_v u,h\,d_yu,h\,\partial_r u)
                            =(S,0,0)+o_{L^1(\nu_R)}(1).
\]
右侧首项平方一致可积，后一误差的空间及径向分量本已有强 $L^2$ 小量。

存在 Lipschitz 函数 $\widetilde u$ 使
\[
 \|\widetilde u\|_\infty=o(1),\quad
 \|\partial_v\widetilde u-S\|_{2,R}
         +h\|(d_y,\partial_r)\widetilde u\|_{2,R}\to0,\quad
 \|(\partial_v,h\,d_y,h\,\partial_r)\widetilde u\|_\infty\le C M_R,
 \tag{43}
\]
其中 $M_R\to\infty$ 可取得任意慢。给出构造以说明尺度。用变量 $(v,y/h,r/h)$，在矩形盒上对全梯度取 Hardy–Littlewood 极大函数，以 $M_R$ 截断。球可用轴向立方体与该盒的交，截得矩形的倍增、平均 Poincaré 常数按立方体边长计均与盒长宽比无关（一维逐坐标积分）。由弱 $(1,1)$，$M_R^2$ 乘坏集的 $\nu_R$ 量趋零。对误差项取 $M_R\|{\rm error}\|_1\to0$；对 $S$ 截在 $M_R/4$ 后，只余平方一致可积的尾部，直接用极大函数 $L^2$ 界。好集上的斜率由逐层平均差商估计至多 $C M_R$。作等常数 Lipschitz 延拓并截在原值域内，即得 (43)。坏集的导数误差由其测度与 $S$ 的平方一致可积性控制。这一步在薄盒中不需要任何 $L^2$ 型的 $e_R$ 估计。

将 $\phi\zeta\,\widetilde u$ 用于 (39)，每个实际内层上可先平滑测试。右边 $|B|^2$ 和 $A\theta$ 由 (40) 及 $\widetilde u$ 一致小给 $o(1)$。$\Delta_q H$ 分部后的新项由 $\|d_y H\|_{2,R}\|d_y\widetilde u\|_{2,R}=o(1)$ 支付。左边的截止项也用 (38)(40) 及一致小。其余
\[
      L\widetilde u=\partial_v\widetilde u-
                   b\cdot d_y\widetilde u-H\partial_r\widetilde u/2
                      =S+o_{L^2(\nu_R)}(1)
\]
由 (34) 及 $M_R$ 取得足够慢即得。故 $\int\phi\zeta\,S\theta\,d\nu_R\to0$。减去固定 $W_0$ 的配对使用 (40) 后的弱极限，便得
\[
                     \int\phi\zeta A\theta\,d\nu_R\to0.
\]
回到 (39)，由此式和 (42)，任意内紧块上 $\|B\|_{2,R}\to0$。最后 $H\partial_r q$ 和 $b\cdot d_yq$ 由 (34) 在层 $L^1$ 趋零，$q\,d_y b$ 在分布意义按角分部也趋零。由 $2B=\partial_v q-\mathcal L_b q-H\partial_r q/2$ 得 $\partial_v q_0=0$。证毕。

(33) 中的两项各起不同作用。$A$ 用于控制近似径向平均与在运动方向上的面积导数。$d_yH$ 用于 (39) 右端和径向流量。并未假设内层 $\theta$ 或 $B$ 预先可控，也未要求去掉所有高频尺度。


## 8　适用任意横截的标量判据

在 (2) 外，(33) 的第一项为何应是 $\partial_\alpha g^{\alpha r}$ 可以直接由下面的无规恒等式解释。设内域坐标光滑，拉平的顶为 $r=0$，度量至顶连续非退化且 $W^{1,2}$。取切向坐标 $v,y^1,y^2$，使 $\{r,v\}$ 共同水平的屏幕正定。假定顶为零面并满足无源式
\[
    g^{rr}|_0=0,\qquad \partial_i(J_0 g^{ir}_0)=0 ,
             \quad J=\sqrt{|\det g|},\quad i\in\{v,1,2\}.
\]
不要求高斯坐标，不要求生成元已拉直。设
\[
      P=g^{rr},\qquad A=\partial_\alpha g^{\alpha r}.
\]
**定理 6。** 若底部内紧盘有
\[
  |P|\le Cr,\qquad \|d_y P\|_{2,R}\le C\sqrt R,\qquad
   A,\ P/r\text{ 在归一化层上分别强 }L^2
                         \text{ 趋于两个 }L^2(v,y)\text{ 函数},
 \tag{44}
\]
则底部的屏幕第二基本形式在分布意义为零。更强地，内层有相应归一化 $L^2$ 强消失的形变张量。只须这两个标量有强迹，不要求任何联络矩阵在层上有 $L^2$ 界。若 $A$ 有上述强迹且 $\|d_{v,y}P\|_{2,R}\le C\sqrt R$，则在 $|P|\le Cr$ 下 $P/r$ 的强迹要求自动成立。

证明。令 $N$ 为屏幕法向平面内满足 $Nr=1$ 且不在顶面切向的平滑选支零向量，按度量代数选取，令
\[
                  L=\nabla r-\tfrac12 P N .
\]
则 $g(L,N)=1$，$L$ 零，$Lr=P/2$。$N,L$ 及屏幕架均可取为连续 $W^{1,2}$，导数受 $C|\partial g|$ 控制。令
\[
  B_{AB}=g(\nabla_{e_A}L,e_B),\quad \theta=\operatorname{tr}_q B,\quad
  \nabla_LL=\kappa L+\alpha,\qquad \nabla_N N=\eta N+\beta ,
\]
$e_A=\partial_{y^A}$，$\alpha,\beta$ 在屏幕上。因 $\nabla r$ 为梯度，$B$ 对称。由对称 Hessian，
\[
  \kappa=\tfrac12 N(P)+\tfrac12 P\eta,\qquad
           |\alpha|\le C(|d_yP|+|P|\,|\partial g|).
 \tag{45}
\]
第一式用 $\nabla^2r(N,N)=-\eta$，第二式用
$\nabla^2r(e_A,\nabla r)=\partial_A P/2$。
因此 $\|\alpha\|_{2,R}=O(h)$。注意 $\kappa$ 自身不一定在层上一致有界，但
\[
                \operatorname{div}_0 L+\kappa
                    = A+\tfrac12 P(\eta-\operatorname{div}_0N)
                    = A+O(|P|\,|\partial g|).
 \tag{46}
\]
这就是所需消去，$\operatorname{div}_0$ 仍指坐标散度。

由 $\operatorname{div}_g L=\theta+\kappa$，且
$\operatorname{tr}((\nabla L)^2)=|B|^2+\kappa^2+O(|\alpha|\,|\partial g|)$，
用 $\operatorname{Ric}(L,L)=0$ 得
\[
  \operatorname{div}_0(\theta L)
    =-|B|^2+A\theta+\operatorname{div}_0\alpha
           +O(|\alpha|\,|\partial g|+|P|\,|\partial g|^2).
 \tag{47}
\]
余项在归一化层 $L^1$ 为 $o(1)$，由 $h\|\partial g\|_{2,R}=o(1)$。$\alpha$ 没有径向分量。用平方截断测试如 (39)，由 (44) 得 $\|B\|_{2,R}\le C$。


在 $J\theta=\partial_\alpha(JL^\alpha)-J\kappa$ 中径向导数也消去，得到
\[
        J\theta=\partial_i(JL^i)-\tfrac12 J N^i\partial_iP+
                              O(|P|\,|\partial g|).
\]
中项沿切向分部后在归一化层测试下为 $o(1)$，上式首项由无源式趋零。因此任意固定径向加权平均的 $\theta$ 在 $L^2(v,y)$ 弱趋零。回代 (47) 测试，$A\theta$ 和径向分部的 $(P/R)\theta$ 由 (44) 均消失，其他一阶项由连续性和上述弱极限消失，故 $\|B\|_{2,R}\to0$。

具体的迹等式是 $(\mathcal L_{L_0}g_{\rm ind})_{AB}=0$，其中 $g_{\rm ind}$ 是顶面诱导退化度量。因 $2B_{AB}=(\mathcal L_L g)_{AB}$，含 $P\partial_r q$ 和 $\partial_A P$ 的项都趋零。其余仅是切向一阶项，各因子的迹在 $H^{1/2}\cap C^0$。按 §4.7 取好层，使 $B\to0$ 且所有未微分因子强半阶收敛，即得所述式子。

最后核对 $P/r$ 的替代条件。由
\[
      P/r=\bar A-\partial_i\overline{g^{ir}}
\]
和 $|P|\le Cr$ 可知 $\partial_i g^{ir}_0$ 实为 $L^2$ 函数（在归一化层平均下取分布极限）。令 $V_* = A_*-\partial_i g^{ir}_0$，则 $P/r-V_*=\bar A-A_*-\partial_i(\overline{g^{ir}}-g^{ir}_0)$。右侧首项强 $L^2$ 趋零，括号内的差为 $o(h)$ 于层 $L^2$。使用任意固定截断权乘 $P/r$ 测试，因 $\|d_{v,y}(P/r)\|_{2,R}\le C/h$，切向分部误差趋零。再用层平均的弱极限便得所求强收敛。∎

**坐标正则性。** 本节也可用于原图已是 $C^1\cap W^{2,2}$、拉平后满足 (44) 的情形。固定每个远离底的内紧块，平滑逼近拉平函数，使用 (47) 的散度形式。由内层原度量光滑，拉回度量在目标紧块强 $W^{1,2}$ 及一致收敛，二次项强 $L^1$，即可逐块取极限。一般顶面仅由无源式给出的是一阶导的半阶迹，还不能直接执行这个换元。


### 8.1　不要求原图有连续切面

可直接使用 [R2-F 命题 3](R2-F.md) 的拉平坐标。其给出的 $g,g^{-1}$ 一致有界、体 $W^{1,2}$ 且顶迹在 $L^\infty\cap H^{1/2}$；$P=o(1)$ 一致，但没有对每个分量断言一致趋于迹。对 $t=f(x)$ 的原图取 $t=f_r(x)-r$，以 $r$ 为尺度对 $f$ 作偶核卷积。原时间 $t$ 的微分仍一致类时，$|g^{-1}(dt,dr)|$ 有正下界，由 $P=o(1)$、$dr$ 的非退化及原图的锥界可知。因此屏幕可用 $\ker dt\cap\ker dr$ 而无需全盘固定某个 $x^i$ 作 $v$。此时 $N$ 仍是 $\nabla t,\nabla r$ 的代数线性组合，有一致界和体 $W^{1,2}$ 控制，(45)–(47) 的误差中 $|\partial g|$ 可换成 $E=|\partial g|+|\partial^2 t|$。在 (44) 中改要求 $\|dP|_{\rm screen}\|_{2,R}\le C\sqrt R$，其余不变，则仍得同一结论。

核对如下。任何体 $W^{1,2}$ 系数在层上与其迹的 $L^2$ 差都是 $o(h)$，不需要连续性。故 (47) 的 $L^2$ 控制取得后，所有与 $\theta$ 或 $B$ 配对的未微分系数的收敛够用。归一化平均中先对 $J\theta$ 取分布极限，再用有界可逆的 $J_0$ 即得 $\theta$ 的弱极限。屏幕位置可用三个原切向坐标向量到 $\ker(dt|_{r=\text{常数}})$ 的正交投影来表示（用辅助欧氏度量）。这些向量有一致界、体 $W^{1,2}$ 控制和相应的半阶迹，逐点张成屏幕。各分量用 §4.7 的好层取极限，乘积的配对仍合法。例如有界且强 $H^{1/2}$ 收敛的两列系数，其积在取几乎处处收敛子列后也强 $H^{1/2}$ 收敛。差商展开，含固定函数差商的部分用有界收敛，含强零差商的部分用一致有界即可。因此成立的是原图切向参数中的分布等式
\[
                  \mathcal L_{l_0}g_{\rm ind}=0,\qquad
                l_0=(g^{ri}_0)\partial_i .
 \tag{48}
\]
初得的等式只在屏幕分量上。另两个带 $l_0$ 的分量由 $g_{\rm ind}(l_0,\cdot)=0$ 直接分部得到，使用同样的临界乘积规则。若不写整体张量，也可按三个投影向量理解屏幕分量。

### 8.2　改用有积分因子的运动方向

在定理 6 或 §8.1 中，$A$ 的强迹可改为
\[
 A+L\log w=A_*+o_{L^2_R}(1)
\]
其中 $w,w^{-1}$ 有界且为正，$w$ 有体 $W^{1,2}$ 正则性，$A_*\in L^2(v,y)$。只在内层分部，权可由光滑逼近使用。确实以 $w$ 乘 (47) 并将 $Lw$ 收入散度，微分 $\alpha$ 项多出的 $dw\cdot\alpha$ 在归一化层上为 $o(1)$。双侧正界保证所有吸收。取弱极限时用 $w$ 到其迹的强层收敛。此版本保留 $P/r$ 的强迹条件，若同时使用定理 6 末句来推出它，需要另验该句中的 $A$ 条件。

这些是适用于任意原图的有条件判据，额外标量界是对内侧可实际测量的量作要求。R2-F 的图构造本身没有给出 $|P|\le Cr$ 或 (44) 的强迹。


## 9　切向约束法的层 $L^2$ 端点

**定理 7。** 定理 4 中 $p>2$ 可降为 $p=2$，若度量系数在这些层上有共同 Dini 连续模。或只要求 $l^i\partial_i g$ 的平方一致可积并保持全部层 $L^2$ 界和连续一致收敛。

用 (25)–(28)。现在约束散度及二次极限取测度，(32) 仍成立，因 $l$ 可一致和强 $W^{1,2}$ 同时逼近。在小盘内令 $u_j=\chi(g_j-g_0)$，法向扰动记为 $n_j=\chi(p_j-p_*)$，$*$ 为弱极限。设 $\mathcal W_j=(d_yu_j,n_j)$。冻结约束满足
\[
  \partial_i F^i_b(g_c,\mathcal W_j)=m_{b,j}+\partial_i e^i_{b,j},
 \quad
 \sup_j\|m_{b,j}\|_{\mathcal M}<\infty,\quad
 \|e_{b,j}\|_2\le C\varepsilon\|\chi W_j\|_2+o_\chi(1).
 \tag{49}
\]
$\varepsilon$ 是顶系数振幅，$m$ 包含物理约束、其极限及截断导数。


取光滑实偶角乘子 $\rho$，在 $|\lambda|\ge2\delta|\xi|$ 为一，$|\lambda|\le\delta|\xi|$ 为零。低角 $(1-\rho^2)$ 的目标积分绝对值至多 $C\delta\|\mathcal W_j\|_2^2$，因一个因子是 $\partial_v u_j$。在高角把 §6.2 用于 $h=i\widehat u_j,p=\widehat n_j$，记约束左端为 $C_b$，则 (49) 左端的 Fourier 变换为 $i C_b$。消去 $M,R,H,B$ 后，所得屏幕矩阵 $C'$ 的迹 $\tau'$ 满足 $-\lambda^2\tau'=C_v$。由 (28) 后的变换，原二次型与 $\lambda^2|C'|^2/2$ 的差只含以下配对的固定线性组合的实部
\[
  \lambda^2|\tau'|^2,\qquad\lambda\tau'\overline{F'},\qquad
                      C_b\overline{T_b(\xi)h}.
\]
$F'$ 是消去 $M,R$ 后的 $p_{vv}$，有 $L^2$ 界。末项来自沿变换的一阶差，$\lambda z,\lambda t$ 均为 $h$ 的光滑零阶乘子，$\tau'$ 亦然。

在 Dini 版，$T_b$ 或迹乘子乘 $\rho^2$ 后作用于 $u_j$ 一致趋零。由零阶核的球面消去，近零部分只需连续模除半径的积分，远处用紧支和一致收敛。故末项积分由 (49) 测得至多 $C_\delta\varepsilon\|\chi W_j\|_2^2+o_{\chi,\delta}(1)$。同样配 $C_v$ 与 $\rho^2\tau'$，得到对 $\|\rho\lambda\tau'\|_2^2$ 的同一上界，混合项用 Cauchy。这样先缩小冻结盘再令 $\delta$ 趋零即得 (30)。


另一版中，以 $\langle D\rangle^{-1}$ 作用 (49)（Fourier 符号 $(1+|\xi|^2)^{-1/2}$）。$m$ 的该势在局部 $L^s,\ 1<s<3/2$ 紧，且有统一 $L^2$ 界，由 (49) 两项相减可知；支撑固定给无穷远紧性。对子列取极限，因左边弱零，势的强 $L^s$ 极限之 $L^2$ 范数至多 $C\varepsilon\limsup\|\chi W_j\|_2$。减此极限的势可与任何平方一致可积的 $L^2$ 列配对趋零，由截断即可。上述各乘子测试在加一阶 $\langle D\rangle$ 后，除低频强零项外均为 $\partial_v u_j$ 的光滑有界零阶乘子，因远离 $\lambda=0$。将冻结 $\partial_v$ 换回 $l^i\partial_i$ 只付 $C_\delta\varepsilon\|\chi W_j\|_2+o(1)$ 的 $L^2$ 误差。固定零阶乘子保持紧支原列的平方一致可积性，以有界截断和 $L^4$ 估计即得。因此仍有同样的冻结估计。平方分割求和，按 §6.3 的极限次序完成。∎

### R7 停点

本轮最可接合的是 §§4–5 的真实屏幕等距，§§6、9 的层约束有号缺陷，§§7–8 在全联络层无界时的两个标量条件。§3 无平移消去与 R7-D 独立重叠，后者继续取得更强的特殊刚性。均未在任意弱出口自动获得全部输入，也没有从等距直接推出 X 中可破坏。下一步应把实际几何信号与初值来源重新置于中心。主攻 08:09:11 起，时间以本目录状态为准。


核查说明。§4.6 对 $W=c(s)Y$ 用 (18) 时该式的截断参数取 $e^3 M$，覆盖 $D W$ 的全支集。对 (20) 将 (19) 及 $\|\eta\theta_\delta\|_2^2\le\|\eta\theta\|_2^2+C e(\delta)$ 一起代入。§4.8 的双 Lipschitz 指时间、空间合在一起，时间方向的界由 $b$ 有界和空间方向的双 Lipschitz 界合得。截面等距仅说截面之间的实际拉回，未使用离开顶面的等距延伸。
