# OP56-025 第七轮 D 席 · 真空弱出口与临界集中

2026-12-27 UTC 08:06:43 接手，按 R7-全局审视和席位说明，08:09:11–09:09:11 自然时间主攻。承接 R6-D 的容量问题和 R6-L §8 的弱无剪切判据。本轮先从不预设时钟的无膨胀开片出发。沿用 R1 的原题和拓扑，所有额外条件只在所列局部陈述中使用。

## 1. 屏幕剪切本身有真实 $L^1$ 迹

先保留 R6-L (23) 的无屏幕平移图，不假设 (25)。以下符号沿 R6-L §8，$r>0$ 是内侧，$q$、$\mu$、$H$ 连续至 $r=0$ 且属 $W^{1,2}$，图中度量为
\[
    g=2dr\,dv+H dv^2+q_{AB}dy^A dy^B,\quad H|_{r=0}=0,\quad
          \mu|_{r=0}=\mu_0(y)>0 .
\]
$U=q^{-1}q_r/2,\ V=q^{-1}q_v/2,\ B=V-HU/2,\ \ell=\operatorname{tr} U,\ \Theta=\operatorname{tr} V,\ \theta=\operatorname{tr}B,\ K=H_r-2\theta$。$\widehat{B}$ 表示二维无迹部分。

由余下的真空分量有
\[
\begin{split}
 \operatorname{div}_q U&=d_y\ell,\\
 2\operatorname{div}_q B+d_y K &= U\,d_y H,\\
 \partial_r\big(\mu(V-HU)\big)+\partial_v(\mu U)
                                      &=\mu\,\mathcal K_q I ,
\end{split}                                                        \tag{1}
\]
其中 $\mathcal K_q$ 为二维高斯曲率，第二式中 $U$ 按伴随作用于余向量。可由
$\Gamma^r_{vA}=H_A/2,\ \Gamma^A_{vv}=-H^A/2,\ \Gamma^r_{AB}=q_{AC}(HU-V)^C{}_B,\ \Gamma^v_{AB}=-q_{AC}U^C{}_B,\ \Gamma^A_{rB}=U^A{}_B,\ \Gamma^A_{vB}=V^A{}_B$
直接求得。特别 $R_{vA}=0$ 在代入 $B,K$ 前为
$2\operatorname{div}V-2d_y\Theta+d_y H_r+(\ell I-2U)d_yH=0$。
$AB$ 分量中底度量的横向矩阵导数只有一个幂零项，迹积也为零。

$\partial_r V-\partial_v U=-2[U,V]$，故 (1) 第三式给
\[
       \partial_r(\mu\theta)=\mu\mathcal K_q,\qquad
       \partial_r\widehat B
           =-\tfrac12\ell\widehat B-\tfrac12\theta\widehat U
                                           -[U,B] .             \tag{2}
\]
注意第二式为一上一下分量的普通偏导式，在 $r$ 方向的 $q$ 正交平行标架中交换子消去。连同 R6-L (24)，
\[
       |\partial_r\widehat B|+|\partial_r K|\le C |U|\,|B| .
 \tag{3}
\]
右侧属 $L^1$，故 $\widehat B,K$ 有 $L^1_{v,y}$ 强迹，且在每根几乎处处的竖线上收敛。二者分别由单个 $L^1_{v,y}$ 函数逐层支配。没有得出 $K$ 的平方可积迹。

设 $\gamma=\mu^{-1}q$，则
$\partial_v\gamma=2\gamma\widehat B+H\gamma\widehat U$。
$H\widehat U$ 趋零于逐层 $L^1$ 并非直接由能量推出，可用径向平均
\[
 \frac1R\int_0^R |H|\,|U|\,dr\le
               \|H_r\|_{L^2(0,R)}\|U\|_{L^2(0,R)}
\]
并在 $v,y$ 积分。由连续性得到
\[
          \partial_v\gamma_0=2\gamma_0\widehat B_0
                     \quad\text{作为分布，右侧属 }L^1 .       \tag{4}
\]
因此边界屏幕形状沿 $v$ 为几乎每根的绝对连续函数，不会留下奇异 Cantor 剪切。要使 $q_0$ 真正不依赖 $v$，恰须排除这个已存在的 $L^1$ 迹。


## 2. 无额外条件的任意次幂逼近

有下列不假设 $K$ 迹平方可积的估计。对任意 $0<\delta<1$，
\[
           \int_0^{r_0} r^{-1+\delta}
                  (|B|^2+|K|^2+|H_r|^2)\,dr\,dvdy<\infty .     \tag{5}
\]
均在固定内块上。常数可依赖 $\delta$ 和整个弱图。证明的第一处关键是 $R_{rr}=0$ 给**一致的线积分**。沿每根固定 $(v,y)$，$\ell=(\log\mu)_r$ 非增，负部有统一上界。由 $\log\mu$ 的一致连续性
\[
       \sup_{v,y} r|\ell(r)|=o(1),\qquad
       a(R):=\sup_{v,y}\int_0^R s |U(s)|^2 ds=o(1).            \tag{6}
\]
正部用 $r\ell(r)\le\log\mu(r)-\log\mu(0)$，第二式按 $-s\ell'$ 分部即得。于是
\[
 |K(r)|^2+|\widehat B(r)|^2
              \le C(R)+C a(R)\int_r^R |B(s)|^2\,ds/s .
 \tag{7}
\]
设 $w_\epsilon(r)=\max(r,\epsilon)^{\delta-1}$，则
$\int_0^s w_\epsilon\le s w_\epsilon(s)/\delta$，故
\[
 \int_0^R w_\epsilon |K|^2\le C(R,\delta)
                   +C a(R)\delta^{-1}\int_0^R w_\epsilon |B|^2.
 \tag{8}
\]
此步的 $a(R)$ 统一性不可少。

照 R6-L (26)，
\[
  \operatorname{div}_g(\theta L)=-|B|^2-\theta^2-K\theta-\tfrac12\Delta_q H,\quad
  L=\partial_v-\tfrac H2\partial_r .
\]
用 $w_\epsilon \phi(v,y)$ 测试，$\phi$ 光滑非负内支。在 $r=0$ 去下截断同 R6-L，固定上端为光滑层。$v$ 截断和横向 Laplace 项一致有界，前者用 $\mu\theta=\partial_v\mu-H\partial_r\mu/2$ 分部，后者两次横向分部，使用 $\|H/r\|_2\le2\|H_r\|_2$ 以及 $|\partial_y q|\in L^2$。唯一径向项为
\[
   (1-\delta)\int_\epsilon^R w_\epsilon\phi\mu\,
                  \theta\,(\mathcal A\theta+\tfrac12\mathcal A K),
      \qquad \mathcal A F=r^{-1}\int_0^r F.
\]
按 Jensen 和交换积分次序，
\[
       \int_\epsilon^R w_\epsilon|\mathcal A F|^2
                     \le (1-\delta)^{-1}\int_0^R w_\epsilon|F|^2 .
\]
又 $\mu/\mu_0$ 一致接近 1，故纯 $\theta$ 代价至多 $(1+o_R(1))\sqrt{1-\delta}\int w_\epsilon\phi\mu\theta^2$，可由 $|B|^2+\theta^2\ge3\theta^2/2$ 严格吸收。其余两个含 $K$ 项用 (8) 和 Cauchy，先定 $\delta$ 再缩小 $R$，同样吸收。令 $\epsilon\downarrow0$ 即得 (5)，用 $H_r=K+2\theta$。

还得到
\[
 \|K(r)-K_0\|_1+\|\widehat B(r)-\widehat B_0\|_1
                    \le C_\delta r^{(1-\delta)/2},\qquad
 \|K(r)\|_2+\|\widehat B(r)\|_2\le C_\delta r^{-\delta/2}.
\]
第一式按 (3) 及 (5) 作 Cauchy，第二式用 (7)。在每个二进尺度先估计相邻层的 $L^p$ 差，选 $\delta$ 足够小使幂次为正，再求和。因此
\[
        K,\widehat B\ \xrightarrow[r\to0]{}\ K_0,\widehat B_0
                     \quad\text{强于所有 }L^p,\ 1\le p<2 .    \tag{9}
\]
同一论证在 (7) 和 (3) 内先对每个二进区间取逐点上确界，说明各层取值同时为单个 $L^p$ 函数逐点支配。式 (9) 与 R6-L §8 的无剪切还有真正的对数端点差距。

### 2.1 一个精确临界组合

记 $R_1=H_r/2=\theta+K/2$，$D=K^2-8|\widehat B|^2$，其中 $|\widehat B|^2=\operatorname{tr}(\widehat B^2)$。由 (2)、$K_r=2\operatorname{tr}(UB)$，
\[
       \partial_r(\mu D)=4\mu(K_r+\ell(K-R_1))R_1 .                \tag{10}
\]
即 $R_1=0$ 的齐次径向系统精确保 $D\mu$。另外
$|\widehat B|^2+\theta^2/2+K\theta/2=R_1^2/2-D/8$。
这说明要在局部平均径向项近似成点值后找正性，需注意不定的 $D$；简单将 $|K|$ 全部用上确界代替会丢去这种结构。



## 3. 关键消去：在 (23) 的实际真空图中端点完全闭合

前两节是发现下述消去之前的独立估计。**在 R6-L (23) 中无须 (25)、无须横向 Laplace 假设，也无须任何新的可积性或时钟条件，就有 $q(0,v,y)=q_0(y)$。** 此处关键是使用 $R_{rA}=0$ 的完整二维内容。

事实上由 Gauss 曲率密度的一次变分，(1) 第一式给
\[
   \partial_r(\mu\mathcal K_q)
       =\mu\,(\operatorname{div}_q\operatorname{div}_q U-\Delta_q\ell)=0 .
 \tag{11}
\]
直接从 $\dot q=2qU$ 代入标量曲率变分也得此式，因二维 $\mathrm{Ric}_q=\mathcal K_q q$，代数项与面积变分消去。这是内区逐点等式。由 (2) 立即
\[
       \mu\mathcal K_q=F(v,y),\qquad
                    \mu\theta=C(v,y)+rF(v,y),                  \tag{12}
\]
两函数均由固定光滑内层给出，在内盘上光滑。由于 $\mu\theta=\partial_v\mu-H\mu_r/2$，对 $0<r<R$ 取径向均值并令 $R\downarrow0$，前项分布极限为零，后项由 §1 的 Hardy 估计趋零于 $L^1$。所以 $C=0$。特别 $\theta=O(r)$ 一致。

现用 R6-L 的 Raychaudhuri 直接写成
\[
      \partial_v(\mu\theta)
       =\tfrac12 H\partial_r(\mu\theta)
              +\mu\theta^2-\tfrac12 H_r\mu\theta-\mu|B|^2
              -\tfrac12\mu\Delta_q H .
\]
代入 (12)，对任一固定紧支非负测试 $\phi(v,y)$ 有
\[
        R^{-1}\int_0^R\!\!\int\phi\mu |B|^2\,dv\,dy\,dr\longrightarrow0 .
 \tag{13}
\]
前四个已知量用 $rF_v,H F,r^2 F^2/\mu,rH_r F$ 直接估计。最后一项两次横向分部，其径向平均的绝对值由
\[
      C R^{-1}\int_{r<R}|H|(1+|\partial_y q|)
        \le C\|H_r\|_{2,r<R}
                    (\sqrt R+\|\partial_y q\|_{2,r<R})
\]
支付。故 (13) 成立。由 (4) 或对 $\partial_v q=2q B+H q_r/2$ 直接径向平均，得到结论。此证明没有依赖 §2 的临界估计，也未在边界上使用二阶微分。

### 3.1 附带的结构

沿 $r$ 平行的正交标架中，(2) 化为
\[
       \partial_r(\sqrt\mu\,\widehat B)
           =-\frac{rF}{2\sqrt\mu}\widehat U
\]
（右端也取平行标架）。(13) 给该量在 $r=0$ 的迹为零。由 (6) 在每根线
\[
           |\widehat B(r)|\le C|F|\,r\,\sqrt{a(r)},
            \qquad |B(r)|\le C r,\qquad
           |K(r)-K_0|\le C r\sqrt{a(r)} .                       \tag{14}
\]
最后一式由 $K_r=2\operatorname{tr}(UB)$。说明初值的逐线问题。平行标架从固定 $r_1>0$ 取，任意 $r>0$ 都光滑存在；右端关于 $r$ 的积分按 (6) 一致满足 Cauchy，故左端极限连续，(13) 使该极限处处为零。无须将标架本身延到 $r=0$。同理 $K_0$ 连续且 $H_r=K_0+2rF/\mu+o(r)$，于是 $H$ 有真实线性锥差界。更精确地，
\[
                 H=rK_0+r^2 F/\mu_0+o(r^2)
\]
一致于内块。


## 4. 横向刚性，屏幕高斯曲率密度的两个守恒方向

进一步，存在常数 $c$ 和只依赖 $v$ 的连续 $k(v)$，使
\[
 \mu\mathcal K_q=c\mu_0,\qquad \Delta_q H=0,\qquad
 H=rk(v)+c r^2+o(r^2) .                                         \tag{15}
\]
若 $c\ne0$ 则 $\mu_0$ 光滑。此结论是对 (23) 中实际弱边界的结论；不先提出有极限的光滑零面。

### 4.1 一个可直接检验的横向标量

用 (1) 第二式的 $V$ 版本对 $\mu\mathcal K_q$ 再作 $v$ 变分：
\[
 \partial_v F=\mu(\operatorname{div}\operatorname{div} V-\Delta\Theta)
                        =-\tfrac12\partial_r(\mu\Delta_q H).
 \tag{16}
\]
最后用 $\partial_r(\mu q^{AB})=\mu(\ell I-2U)^A{}_C q^{CB}$。代入 Ray 直接也可推出
\[
 \mu\Delta_q H=(H-rH_r)F-2rF_v
                          +r^2 F^2/\mu-2\mu|\widehat B|^2 .
 \tag{17}
\]
由 (14) 与 (16)、(17) 合并得到**精确的**
\[
                        \mu\Delta_q H=-2r F_v .               \tag{18}
\]
例如对 (16) 先积分，常数项在 $r=0$ 由 (17) 为零。$H/r$ 的一致有界性和 (18) 的横向椭圆方程给其局部 $W^{1,2}_y$ 一致有界，用一次截断测试即可。故 (1) 第二式中 $U\,dH$ 在 $R<r<2R$ 的径向平均趋零于 $L^1_{v,y}$，代价至多 $C\sqrt R\|U\|_{2,r<2R}$。$\operatorname{div} B$ 在同一平均下分布趋零，因 $|B|\lesssim r$ 且坐标中只多 $O(|B|\,|\partial_y q|)$。由 $K$ 一致趋于 $K_0$ 知 $d_yK_0=0$，即 $K_0=k(v)$。让 (18) 除以 $r$，弱极限用 $H/r\to k(v)$ 且 $\mu q^{-1}$ 一致收敛，得 $F_v=0$。于是 $H$ 真正逐层横向调和。

### 4.2 第二系数不能横向变化

记 $c(y)=F(y)/\mu_0(y)$。$P_r=(H-rk(v))/r^2$ 在每张屏幕上调和，一致收敛到 $c(y)$，在内盘的 $W^{1,2}_y$ 一致有界，故 $c$ 为 $q_0$ 弱调和。还须证明其常值性，仅凭调和性对局部盘不够。重写 (1) 为
\[
       d_y\!\left(\frac{K-k+\theta}{r}\right)
                  =-2\operatorname{div}(\widehat B/r)
                               + r U\,d_y P_r .                  \tag{19}
\]
左边括号一致趋于 $c$。对 $\operatorname{div}(\widehat B/r)$ 不能直接用固定坐标场测试，因 $\partial_y q$ 未必逐层有界。

在任一小横盘内，任取坐标分量 $y_i$，解 $q$ 调和函数 $u_{r,v}$，Dirichlet 边值 $y_i$。其梯度在 $L^2$ 统一有界且强收敛到同一极限调和函数 $u_0$ 的梯度，因 $q\to q_0$ 一致且极限不依赖 $v$。其内盘协变 Hessian 在 $L^2$ 一致有界，梯度内区亦有一致 $L^\infty$ 界。前者按 Bochner 用 $\mathcal K_q=F/\mu$ 一致有界分部一次，后者由 $\Delta_q|du|^2\ge-C |du|^2$ 和一致椭圆正次解的内区均值估计；$P_r$ 也同样。将 (19) 与 $\phi\,\operatorname{grad}_q u_{r,v}$ 配对，$\phi$ 为任意内支，先在屏幕分部，再取 $v$ 积分和 $[R,2R]$ 径向均值。右边由 $\|\widehat B/r\|_\infty\to0$ 及 $\sqrt R\|U\|_{2,r<2R}\to0$ 消失。左边只须对括号的极限与 $\langle d\phi,du_0\rangle$ 配对。因此在该盘
\[
                 \langle dc,du_0\rangle_{q_0}=0\quad\text{几乎处处}.
\]
把上述小横盘以 $dc$ 的任意平方 Lebesgue 点为中心缩小，由 $q_0$ 连续，极限调和解的 $du_0-dy_i$ 平方平均趋零（用中心常数矩阵作比较并测试 $u_0-y_i$）。所以该点的 $dc$ 与两个 $dy_i$ 都垂直。得 $c$ 在连通盘上为常数。由 $F=c\mu_0$ 得非零时 $\mu_0$ 光滑。

### 4.3 一阶系数的正则性

用 (14) 和 (18)，$H/r$ 一致趋于只依 $v$ 的 $k$。要从这里推出 $k$ 光滑尚须后续论证，暂只保留 $k$ 连续。可按 $k$ 的有号原函数作局部 $C^1$ 的 $v$ 归一，但若要保持**内侧光滑**的坐标，应先核实更高正则性。



## 5. 跨层特征输运给 $k\in C^\infty$

现在补足 §4.3。由 $F=c\mu_0$，令 $h=\mu/\mu_0$。若 $c=0$，(14) 已给 $B=0$ 精确成立，$K_r=0$，故 $H=rk(v)$，取固定光滑内层即知 $k$ 光滑。若 $c\ne0$，由 (17)、(18) 得
\[
     P=H/r,\quad Z=\widehat B/r,\qquad
            \partial_r P=\frac c h-\frac{2h}c|Z|^2=:J_0 .
 \tag{20}
\]
$J_0$ 一致有界，$P_r$ 因而也确有 $r=0$ 处连续极限 $c$。以下说明为什么没有把 $v$ 方向的正则性偷偷加入。

在固定的 $v$ 紧区间内，择一 $y$ 与初层 $v_*$ 使 $U(\cdot,v_*,y)\in L^2_r$，由 Fubini 可行。只须一条这类横向标签，因为 $k$ 已知与 $y$ 无关。以 $r=p(v,s)$ 取 $L$ 的特征，$p(v_*,s)=s$，$\partial_v p=-H(p,v,y)/2$。因 $H=O(r), H_r=O(1)$，在固定足够小的 $s$ 上这一族走满整个区间，$p\asymp s$，$p_s$ 一致有正上下界且 $(p_s)_v=-H_r p_s/2$。以下 $v$ 导数指该特征上的导数。内区矩阵分量有
\[
\begin{split}
 Lh&=c r,\qquad Lq=2q B,\qquad
 LU=\partial_r B+2[U,B]+\tfrac12 H_r U,\\
 \partial_r\theta&=c/h-\ell\theta,\qquad
 H_r=P+rJ_0 .
\end{split}                                                       \tag{21}
\]
由 (2)，$|LU|\le C(1+|U|)$。故 $|U(p(v,s),v,y)|\le C(1+|U(s,v_*,y)|)$，以一个固定 $L^2_s$ 函数支配。

令 $W=\sqrt h\,\widehat B$。在 $(v,s)$ 变量中满足
\[
     \partial_s W=-p_s[U,W]
                  -\frac{c p p_s}{2\sqrt h}\widehat U,\qquad W(v,0)=0 .
 \tag{22}
\]
所以可用带 $L^1_s$ 系数的初值积分表示它。以下归纳所有沿线 $v$ 导数。初始阶 $p/s,p_s,h,P,Z$ 有界且前三者有正下界。若已知这些量至 $m$ 阶有界，$U$ 同阶导数受固定 $L^2_s$ 函数支配，则按 (20)、(21) 可先得到 $p/s,p_s,h,U$ 的 $m+1$ 阶相同控制。再对 (22) 的积分式求 $m+1$ 次 $v$ 导数。系数及其各阶导数均有 $L^1_s$ 支配；用差商、受控收敛和 Gronwall 即可在 $s=0$ 取零初值。非齐次项仍由 $C_m s$ 乘一个 $L^2_s$ 函数控制，因为低阶 $W=p\sqrt h\,Z$ 的导数均为 $O(s)$。故 $\partial_v^{m+1} W=O_m(s^{3/2})$，给 $Z$ 的所需控制。最后
\[
             P(v,s)=P(v,s_*)-\int_s^{s_*}p_\sigma J_0(v,\sigma)d\sigma
\]
取固定 $s_*>0$，右端上限数据光滑，积分项的 $m+1$ 次导数已受控，得闭合。故 $k(v)=P(v,0)$ 光滑。这里没有让 $\partial_v$ 在固定 $r$ 上打到不可控的 $U_r$。

### 5.1 归一及零高斯曲率分支

令 $a'/a=k/2,\ a>0$，$x=ar$，$dw=dv/a$。则度量变为 $2dx\,dw+a^2(H-kr)\,dw^2+q$，新 $H=c x^2+o(x^2)$。$c=0$ 时，整个度量局部精确是
\[
                2dx\,dw+Q(x,y)_{AB}dy^A dy^B .
\]
$\partial_w$ 平行，屏幕平直，$R_{xABC}=0$ 由二维 Codazzi（即 $\operatorname{div}U=d\ell$）给出，因而属于局部 pp-wave。这里没有宣称 $Q$ 到 $x=0$ 仍有有界曲率或高阶导数。


## 6. 非零曲率支的第三系数及径向光学量

以下 $c\ne0$，按 §5.1 归一 $k=0$，仍把新变量写成 $r,v$。设 $P=\widehat U$，$W=\widehat B$，$m=H/r$（从此更换 §5 的 $P,W$ 记号），$a=\sqrt h$，其中 $h=\mu/\mu_0$。证明存在常数 $z_*$，使
\[
  \ell(0,v,y)=z(v)=z_*+cv,\quad
  \sup_{v,y}\int_0^\epsilon |U|^2\,dr\longrightarrow0,\quad
  H=c r^2-\tfrac c2 z(v)r^3+o(r^3) .                            \tag{23}
\]
首式是逐点的统一迹，$o$ 亦为内盘一致。首要困难是弱边界原先只给 $\ell(0)$ 可积，没有给 $y$ 正则性。

### 6.1 沿径平行的屏幕标架

$\operatorname{div}U=d\ell$ 在二维等价于完整 Codazzi，
$\nabla_A U^C{}_B=\nabla_B U^C{}_A$。屏幕联络取 $D_r=\partial_r+U$，$D_A=\nabla_A^q$，则
\[
        [D_r,D_A]=0,\qquad
          \partial_r\Gamma(q)^C{}_{AB}=\nabla_A U^C{}_B.        \tag{24}
\]
后一式由 Levi-Civita 变分和 Codazzi，前者由此直接得。取内层一副光滑正交架并沿径平行，则屏幕自旋联络在 $A$ 方向的分量独立于 $r$，由原内层给出。取向量场 $X$ 在这副架中的分量光滑内支且不依赖 $r$，则 $X,\nabla^q X$ 一致有界，均沿几乎每根线有极限。确实基架的坐标导数 $e_r=-Ue$ 沿这些线绝对可积，而 $\nabla^q_A X$ 的架分量不依赖 $r$。这使我们能在 (1) 中测试更高阶的精细余项，不会把 $\partial_y q/r$ 当作有界。

在所选架中有精确式
\[
 \begin{split}
     a''=-\tfrac12 |P|^2a,\qquad
     W(r)&=-\frac c{2a(r)}\int_0^r s\,P(s)/a(s)\,ds,\\
     \frac{m_r}{c}
        &=a^{-2}-\frac1{2r^2}
                  \left|\int_0^r s\,P(s)/a(s)\,ds\right|^2 .
 \end{split}                                                       \tag{25}
\]
第一式来自 $\ell_r=-\ell^2/2-|P|^2$，后两式由 §3.1、(20)。

### 6.2 第三阶弱极限

设 $z(v,y)=\lim_{r\downarrow0}\ell$，因 $\ell$ 沿径单调，有 $z\in L^1_{\rm loc}$ 并且 $\ell$ 在 $L^1$ 强收敛。$h=1+rz+o_{L^1}(r)$。由
\[
          |W(r)|^2/r^3\le C\int_0^r |U|^2
\]
以及 $m_r=\theta/r-2|W|^2/(r\theta)$，得到
\[
          \frac{m-cr}{r^2}\longrightarrow-\frac c2 z
                          \quad\text{于 } L^1_{v,y}.             \tag{26}
\]
对几乎每个固定 $v$ 也在 $L^1_y$ 收敛，因证明可逐 $v$ 使用 Fubini。每个 (26) 左边都是 $q(r,v)$ 调和函数，故对这些 $v$ 在横盘内局部均匀收敛，且 $z(v,\cdot)\in W^{1,2}_{\rm loc}$。用局部 $L^1$ 到 $L^\infty$ 及 Hölder 估计和一次能量估计即可。又 $L h=c r$，除以 $r$ 取分布极限，得
\[
                           \partial_v z=c .
 \tag{27}
\]
这里 $m h_r\to0$ 于 $L^1$。于是 $z$ 可取 $z_0(y)+cv$ 的连续代表。逐线的单调上极限是下半连续的，故处处不大于这个代表；否则在一个正测集上超出。这给一致 $\ell$ 界及逐线 $\int_0^{r_1}|U|^2\le C$。特别 (26) 左边现有统一上界，所有内盘上 $|d_y m|\le C r^2$，由调和梯度估计。沿每根线 (26) 左边收敛到 $-c/2$ 乘该根的真实极限，因每根线的 $U$ 已平方可积。

### 6.3 横向常值性

使用 (19) 在本阶的形式
\[
             d_y(m-2|W|^2/\theta)=-2\operatorname{div}W+rU\,d_y m .
 \tag{28}
\]
减掉 $cr$ 后除 $r^2$，用 §6.1 的 $X$ 配对。左边极限为 $-(c/2) d_y z$ 对 $X_0$ 的配对，因 $|W|^2/(\theta r^2)\to0$ 于 $L^1$。$X_0$ 的分布散度由逐层散度极限给出，可用 $W^{1,2}$ 逼近 $z$ 分部。末项以径向层均值消失，因 $|d_y m|\le Cr^2$。在中间的散度配对中，(25) 允许把 $r$ 层的密度、$a$ 及标架换到 $s$ 层后再用 Codazzi。具体地，
\[
 \int \mu(r)\,\frac{W(r)}{r^2}:\nabla^{q(r)}X(r)
 =-\frac c{2r^2}\int_0^r s
             \int\mu(s)P(s):\nabla^{q(s)}X(s)\,ds+o(1),
\]
空间积分含 $v,y$。$a=1+O(r)$，标架差至多 $C\int_0^r |U|$。配对的误差上界为
\[
 C\int\left(r+\int_0^r|U|\,ds\right)
               r^{-2}\int_0^r s|P|\,ds\,dvdy=o(1)
\]
由 Cauchy 和 $\int_{r'<r}|U|^2\to0$。因此配对意义下
\[
        \operatorname{div}W/r^2\ \longrightarrow\
                          -\tfrac c8 d_y z,
\]
因为 $\operatorname{div}P=d_y\ell/2$。代入 (28) 得 $-(c/2)d_y z=(c/4)d_y z$。可选的 $X_0$ 是任意光滑分量乘极限基架，故 $d_y z=0$ 几乎处处，得到 $z=z_*+cv$。

还要核实所有点的极限。几乎每个 $v$ 上 (26) 的横向一致收敛已给该层每个 $y$ 的真实 $\ell$ 极限等于 $z(v)$。在任一固定 $y$，沿 §5 的特征有 $L\ell=\theta_r+(H_r/2)\ell\to c$ 一致，取特征初值趋零便把这个结论传给各个 $v$。现在由连续极限及单调性在内紧块一致收敛，故 $\sup_{v,y}\int_0^\epsilon |U|^2\to0$。这证 (23)。

附带地，基架 $e(r)$ 和 $q(r)$ 均有 $o(\sqrt r)$ 一致趋边率，$W=o(r^{3/2})$，$m_r=c-c z r+o(r)$。屏幕曲率 $\mathcal K_q=c/h$ 一致趋 $c$。因 $\mu_0=F/c$ 光滑，这里截面面积的极限在原标记中已经光滑；对 $q_0$ 没有直接假设坐标导数的逐层收敛。


## 7. 屏幕正则性的自举，无须在边界假定可微

在 $c\ne0$ 的支上，进一步有对任意有限横向阶 $j$，
\[
  \|\partial_y^j P(\cdot,v,y)\|_{L^2_r}\le C_j,\qquad
       \sup_{v,y}\int_0^R |\partial_y^j P|^2 dr\to0,\qquad
       \partial_y^j q(r,v,\cdot)\longrightarrow
                       \partial_y^j q_0 \quad\text{一致于内块}.
 \tag{29}
\]
$P$ 分量可在坐标架或沿径平行架中取。特别边界 $q_0$ 在原标记中光滑且有常高斯曲率 $c$。这里是屏幕方向的正则性，不含 $r$ 的额外导数。

### 7.1 径向函数值的二维椭圆系统

固定 $v$，在 §6.1 的架中取屏幕正交余架矩阵 $e$，$\omega_A$ 是屏幕自旋联络，按 (24) 由固定光滑内层给出，故其 $y$ 导数各阶一致有界。在此架写 $U=\ell I/2+P$，其中 $P$ 是对称无迹二阶矩阵。以 $D^\omega$ 为作用于架指标向量值形式的外协变导数，结构式和 Codazzi 为
\[
       e_r=(\ell I/2+P)e,\qquad
       d^\omega e=0,\qquad d^\omega((\ell I/2+P)e)=0 .
\]
取固定小 $R$，记 $\lambda=z/(1+zr/2)$，它只依 $v,r$，正是 $P=0$ 的 $\ell$。因此
\[
              d^\omega\big((P+(\ell-\lambda)I/2)e\big)=0 .     \tag{30}
\]
这一步须先有 §6.3 的常值性；若保留零阶 $\ell e$ 则无齐次的右端估计。

将 $P$ 视为二维变量 $y$ 的函数，取值于实 Hilbert 空间 $\mathcal H=L^2((0,R);\operatorname{Sym}_0(2))$。由 (23)，它逐点落在一致小球内。在此球上，$\ell=\ell(P)$ 是
\[
          \ell=z-\int_0^r\big(\tfrac12\ell^2+|P|^2\big)\,ds
\]
的唯一有界解，对 $P$ 光滑地取值于 $C([0,R])$。例如先在 $R$ 小时用该映射的严格压缩，再微分积分式。特别
\[
   \|\ell-\lambda\|_\infty\le C\|P\|_{\mathcal H}^2,\qquad
   \|D_P\ell\|_{\mathcal H\to C}\le C\|P\|_{\mathcal H}.
\]
$e=e(y,P)$ 由 $r=R$ 的已知光滑值逆向积分给出，也有同一意义的光滑性，$\|D_P e\|_{\mathcal H\to C}\le C\sqrt R$。这里的显式 $y$ 依赖只在内层数据，各阶常数可以依赖这一个 $R$。由此固定常余架 $e_*$，冻结于小盘中心的内层值，写
\[
 (P+(\ell-\lambda)I/2)e(y,P)=P e_*+\mathcal F(y,P).
\]
若先定 $R$ 足够小再定横盘小，在所需球中
\[
    \mathcal F(y,0)=0,\qquad \|D_P\mathcal F\|_{\mathcal H\to L^2_r}
                                                   \le\varepsilon .
 \tag{31}
\]
其余有限阶导数有界。固定 $v$ 小邻域可共用常数，$e_*$ 可依 $v$。

### 7.2 估计细节

$P\mapsto d_y(P e_*)$ 是两个未知量到两个方程的常系数一阶椭圆算子 $\mathscr D$。在 $e_*=I$ 时是 Cauchy–Riemann 型，任意可逆 $e_*$ 由线性坐标变换化到此式。方程 (30) 为
\[
        \mathscr D P=-d_y\mathcal F(y,P)+\mathcal G(y,P),
 \quad \mathcal G=-\omega\wedge(Pe_*+\mathcal F),\quad \mathcal G(y,0)=0 .
\]
它在分布下成立，亦可逐 $r$ 对内点使用再作 $L^2_r$ 积分。先用 $p=4$ 的横向模。常系数估计
\[
       \|Z\|_{L_y^p(\mathcal H)}
          \le C\big(\|F\|_{L_y^p L_r^2}
                     +\|G\|_{W_y^{-1,p} L_r^2}
                     +\|Z\|_{W_y^{-1,p}(\mathcal H)}\big)
\]
用于 $\mathscr D Z=d_y F+G$、$Z$ 紧支。负模指在 $y$ 上对 Hilbert 值函数取 Bessel 势。由频率高低分割直接得到；Hilbert 值的零阶估计可先对有限正交分量加随机符号，用标量估计及平方和等价取极限。

对差商 $\delta_h$ 取 $Z=\chi\,\delta_h P$，支撑在小盘。导数项给 $F=-\chi\delta_h\mathcal F$，由 (31) 至多 $\epsilon\|Z\|_p+C\|P\|_p$。$G$ 的项是光滑截断乘 $\delta_h\mathcal G$ 及截断导数乘 $\delta_h P,\delta_h\mathcal F$，其 $W^{-1,p}$ 模由原 $L^p$ 模控制。$Z$ 的负模同样。吸收后得 $P\in W^{1,4}_{y,\rm loc}(\mathcal H)$。$P$ 原来已在 $L_y^\infty(\mathcal H)$。再对一阶方程作差商，二阶误差含 $\partial_yP$ 的乘积，先用 $p=2$ 得 $W^{2,2}_{y,\rm loc}$，再由二维嵌入得一阶导数在所有有限 $L^p_y$，同一差商用 $p=4$ 得 $W^{2,4}_{y,\rm loc}$。继续归纳，仅最高阶项带小系数，低阶由二维乘积法则估计，得任意 $W^{m,4}_{y,\rm loc}(\mathcal H)$。只需预先为 $p=2,4$ 固定小量阈值。这样得到的代表与光滑内点一致。

对于 (29) 的一致小尾，也可在上述论证把 $\mathcal H$ 的输出范数限制到 $0<r<R'$。因 $e,\ell$ 的横向导数均由全段估计有界，$\ell-\lambda$ 及其横向各阶导数有积分上限 $r$ 的结构。更直接地，固定 $y$ 的 $U$ 及其横向各阶导数在 $r$ 上的一致小尾由二维 Sobolev 振荡结合 (21) 得到，如下。对 $P$ 本身，$L_y^\infty L^2(0,R')$ 小量已是 (23)，同时所有高阶横向导数在 $L^\infty_y L^2(0,R)$ 一致有界。用固定小步长的有限差分逼近任一横向导数，先取 $R'$ 趋零再令步长趋零，即得所需一致性，不需交换 $v$ 导数。$\ell,e$ 的积分式继而给 $e(0)$ 的横向各阶正则性与逐层收敛，$q=e^t e$ 同然。常曲率由 (15) 取极限。证毕。


## 8. 平行零向量支的真实屏幕迹

在 §5.1 的 $c=0$ 支，度量为 $2dr\,dv+q(r,y)$。每层 $q$ 平直，$\partial_v q=0$。这里没有 $c\ne0$ 时的第三系数可用，另给一个论证，得到 $q_0$ 在原标记中仍然光滑，$\ell$ 有光滑连续迹，且
\[
                    U\in L^2_r C^j_{y,\rm loc}
                  \qquad (j=0,1,\ldots).                      \tag{31}
\]

### 8.1 真正的平面坐标

由 (24) 及屏幕平直，在小单连通横盘上可取屏幕余架 $e$，所有屏幕联络项在此架消失，$d_y e=0$，$\partial_r e=eU$（右边用坐标矩阵 $U$）。积成 $e=d_y X$，以固定小原标签盘中的 $X$ 平均为零固定平移规。平面目标上
\[
                    q=(d_y X)^t d_y X .
\]
说明可选所有 $r$ 共用的内区。先在目标边点处常线性校正 $y$，在足够小的固定盘上 $q$ 一致近欧，$d_yX$ 及逆的奇异值一致近 1。由局部逆提升线段，固定比例小盘上 $X$ 单射，像含固定比例的以 $X(y_*)$ 为心的盘，且在再小的盘上向前向后线段距离畸变任意小。可在这个再小的中心盘中固定零平均。用三点距离比较，$X$ 在该盘至某平面刚体的偏差与盘半径之比任意小，因平均为零，$X(y_*)$ 接近原点。于是固定平面小盘及其中一个更小的原标签盘像，均可经上述同一逆支处理，图中各层广延数据光滑。零平均的理由是下一估计中仅控制平面速度梯度，不宜在二维上用一个点的值定速度常数。

### 8.2 消掉无界的纯调和速度

定义
\[
                    b(r,X(r,y))=\partial_r X(r,y).
\]
则 $\partial_X b=e U e^{-1}$ 对称，$\operatorname{div}_X b=\ell$。$\|b\|_{L^2_r W^{1,2}_X}$ 在共用平面内盘有限，梯度用 $U$，本身用固定标签盘上零平均后的 Poincaré 及换元。Raychaudhuri 给
\[
     (\partial_r+b\cdot\partial_X)\operatorname{div} b
                               =-\operatorname{tr}((\partial_X b)^2).
\]
所以
\[
                     \mathcal H=\partial_r b+(b\cdot\partial_X)b
\]
在固定平面上既无散又无旋，因而各分量调和。取 $r_*>0$，
\[
       D(r,X)=b(r,X)-b(r_*,X)
                        +\int_{r_*}^r(b\cdot\partial_X)b(s,X)\,ds .
\]
它逐层也是调和无旋无散，且在任何略小盘上属 $L^2_r C^j_X$，所有有限 $j$ 均可。事实上其 $L^1_X$ 模受 $\|b(r)\|_1+C$ 控制，因乘积在 $r,X$ 可积，再用调和内估计。$b-D$ 在平面上仍为梯度场。

沿原标签置 $Y(r,y)=(b-D)(r,X(r,y))$。则
\[
         \partial_r X=Y+D(r,X),\qquad
         \partial_r Y=-(\partial_X D)(r,X)\,[Y+D(r,X)] .
 \tag{32}
\]
这两式不再含粗糙速度的径向导数。Gronwall 在小标签盘给 $Y$ 一致有界，因 $\partial_XD$ 及 $(\partial_XD)D$ 在 $r$ 可积。右端作为 $(X,Y)$ 的函数，在所需紧部每个有限阶导数均有 $L^1_r$ 控制。对标签逐次微分并用同一估计，$X,Y$ 有光滑的径向端迹 $X_0,Y_0$，收敛在所有横向 $C^j$ 中。$d_y X_0$ 仍可逆，$q_0=(d_y X_0)^t d_y X_0$。由第一式还知 $\partial_r X\in L^2_r C^j_y$，故 (31)。并且
\[
            y\longmapsto \ell_0(y)
                   =\operatorname{div}_X (Y_0\circ X_0^{-1})(X_0(y))
\]
是 $\ell$ 的真实光滑极限，因为 $D$ 无散。$Y_0\circ X_0^{-1}$ 无旋。这些结论允许 $D$ 随 $r$ 具有任意高的粗糙径向频率。

## 9. 给出弱出口另一侧的真空填充

**命题。** 在 R6-L (23) 及其无膨胀假设下，缩小任一开边界块，可在完全保持原 $r>0$ 内侧的情形下，把 $r<0$ 一侧取成光滑真空，整图为连续非退化 $W^{1,2}$，且整图坐标分布 Ricci 为零。该命题不要求既有的任意弱延拓在外侧真空。它只涉及该特殊无横移图。

先作 §5.1 的光滑归一。两支如下。

* $c\ne0$。令 $z=z_*+cv$，$b=1+zr/2$，在负侧置
\[
                q_-=b^2 q_0,\qquad H_-=c r^2/b .               \tag{33}
\]
$q_0$ 光滑且高斯曲率 $c$。这在 $r$ 负且充分小时光滑真空。直接核算 $\ell=z/b,\ \theta=cr/b^2,\ \widehat U=\widehat B=0,\ K=czr^2/(2b^2)$，$\mu\mathcal K_q=c\mu_0$。代入 (1)、R6-L (24) 及 (17) 逐分量为零，等价全部真空分量。归一前只须逆作光滑变量变化。
* $c=0$。置
\[
      X_-(r,y)=X_0(y)+rY_0(y),\qquad
      q_-=(d_y X_-)^t d_y X_-,\qquad H_-=0 .                    \tag{34}
\]
$D_X(Y_0\circ X_0^{-1})$ 对称，故各层的初始速度欧拉化之后仍为梯度，满足无强迫 Burgers 方程。该度量实际平直。取函数 $\Phi$ 满足 $d_X\Phi=Y_0\circ X_0^{-1}$（用平面内积），则用平直坐标
$X=X_-$、$V=v-\Phi(X_0(y))-r|Y_0(y)|^2/2$，直接有 $2dr\,dV+dX^2=2dr\,dv+q_-$。

两支均匹配连续度量和 $\ell$ 的迹。$W^{1,2}$ 由原坐标和连续拼接得。核实分布真空时，只须检验一阶散度的法通量，二次项在 Lebesgue $L^1$，不产生曲面质量。按
$\mathrm{Ric}_{ij}=\partial_\lambda\Gamma^\lambda_{ij}
-\partial_j\Gamma^\lambda_{i\lambda}+\Gamma\Gamma-\Gamma\Gamma$
取 $F_{ij}=\Gamma^r_{ij}-\delta_j^r\Gamma^\lambda_{i\lambda}$，各项为
\[
\begin{array}{c|c}
 ij & F_{ij}\\\hline
 rr&-\ell\\
 rv,vr&H_r/2,\ H_r/2-\Theta\\
 rA,Ar&0,\ -\partial_A\log\mu\\
 vv,vA&(H_v+HH_r)/2,\ H_A/2\\
 AB&[q(HU/2-B)]_{AB}.
\end{array}
\]
正负两侧取趋零的平滑层平均，都有同一分布极限。$H_v,H_A$ 直接在测试中切向分部，$HU$ 用连续性与 Hardy 或 (14)、(23)，$\Theta=\theta+H\ell/2$。其余项显然。故在两侧 Ricci 恒零后，无跳跃散度留下。此处只宣称 Ricci 为零，未要求 Riemann 没有冲击项。

特别是 $c=0$ 的另一侧可平直，$c\ne0$ 的另一侧有常曲率双叶截面。但是该填充并未说明内侧也等于另一侧的光滑延拓。存在弱真空填充与原题所需的泛型排除是两个不同的问题。


## 10. 内侧刚性的两条精确输运式

以下 $c\ne0$，$P,W,m,a$ 如 §6，$R_1=H_r/2$。在屏幕上用正交的协变导数 $D_r=\partial_r+U,\ D_L=L+B$，对自同态按交换子作用。平行架中 $D_r$ 为普通偏导数。内积用 $\mathrm{tr}(AB)$。有
\[
 [D_L,D_r]=R_1 D_r+\mathrm{ad}_{[P,W]},\qquad
 D_L P=D_rW+R_1 P,\qquad D_r W=-\tfrac12(\ell W+\theta P).
 \tag{35}
\]
第一式由 $[D_r,D_v]=\mathrm{ad}_{-[U,V]}$，第二式由 (21) 取无迹部分。相应的标量式
\[
  L\ell=\theta_r+R_1\ell,\qquad
  L\theta=-\theta(m/2+\theta),\qquad
  \theta_r=\mathcal K_q-\ell\theta,\quad
  \partial_r R_1=\mathcal K_q-\ell\theta/2+\langle P,W\rangle .
\]
定义
\[
 \alpha=D_rP+\ell P,\qquad
 Q=D_LW+\tfrac12(m+3\theta)W,\qquad
 t=W/\theta,\qquad A=\theta_r+\theta\ell/4+m_r/2 .
\]
则有
\[
\begin{split}
 D_L\alpha &=(2R_1-\theta/2)\alpha+
   \tfrac32\big[(\mathcal K_q-\ell\theta/2+2\langle P,W\rangle)P-|P|^2W\big],\\
 (D_r+\ell/2)Q &= A W-[[P,W],W],\\
 D_L t &= Q/\theta-\theta t/2,\qquad
 Lm_r+r m_r^2=-4\langle t,Q\rangle/r+4\theta^2|t|^4/r .
\end{split}                                                       \tag{36}
\]
逐式核算。$D_L\alpha$ 先交换一次 (35)，其余用 $\ell_r=-\ell^2/2-|P|^2$ 和 $[[P,W],P]=2\langle P,W\rangle P-2|P|^2W$。交换 $D_r D_L W$ 给
\[
 (D_r+\ell/2)D_L W=(-\theta_r/2+\theta\ell/4)W
        +\theta(m+3\theta)P/4-[[P,W],W],
\]
再加 $(m+3\theta)W/2$ 即得第二式。第三行用定义、$Lh=cr$ 和 $m_r=(c/h)(1-2|t|^2)$，二次项恰好消去。

这里 $Q(0)=0$ 是实际结论。沿 §5 的特征且固定 $y$，从任意光滑 $v_*$ 层出发，$U$ 受单个 $L^2_s$ 函数支配；现在每条线均可，由 (23)。§5 的一次微分给 $D_LW=O(r^{3/2})$，因而 $Q(0)=0$。又 $W=o(r^{3/2})$，(36) 右端 $AW-[[P,W],W]$ 可积，故 $Q=o(r^{5/2})$，均内块一致。另由 (24) 在沿径平行余架中二次求导 $d^\omega e=0$，见
\[
            d^\omega(\alpha e)=0,\qquad
     \alpha=D_r U+U^2,\qquad \operatorname{tr}\alpha=0.
 \tag{37}
\]
于是每个 $r,v$ 层上 $\alpha$ 是无迹 Codazzi 张量，即等温坐标中全纯二次微分的实部。最后一句只需把无迹对称阵写成两个分量，并将散度方程在共形坐标展开。$\alpha$ 也是径向潮汐曲率，依 Riemann 号规可有一总负号。

**直接推论。** 若 $\alpha=0$ 在内侧成立，则缩小后 $P=W=0$，正侧也恰为 (33)。事实上 $D_r P=-\ell P$，故 $P$ 有界；若 $P\ne0$，将 (36) 首式与 $P$ 配对得 $\mathcal K_q-\ell\theta/2+\langle P,W\rangle=0$，在近零处与 $c\ne0$ 矛盾。还可用 $D_rP=-\ell P$ 沿径继续此结论。

## 11. 完整紧截面上的内侧分类

**命题。** 假设 (23) 型无横移度量在共同 $(r,v)$ 的一张无边紧连通屏幕 $S$ 上成立，即屏幕标签允许用固定图册拼合。在 $c\ne0$ 支，真空内侧必为 (33)，因而跨越 $r=0$ 光滑。此命题也适用于非定向 $S$，可先取定向双盖。$c=0$ 支保留 §8 的可能性。

由紧性，所有已得的内块估计可在小的共同 $r,v$ 区间统一，$m(r,v,\cdot)$ 调和所以常值。另一方面，每个层上 $W$ 至少有一零点。否则其正特征线给无奇点线场，至多再作二重覆盖得到无处为零的向量场。这与 $q_0$ 常曲率 $c\ne0$ 及 Gauss–Bonnet 矛盾。故在各层的某一点，由 (36) 得 $Lm_r+r m_r^2=0$。该左端已与 $y$ 无关，故处处
\[
                         \langle W,Q\rangle=\theta^3|t|^4
                                           = |W|^4/\theta .     \tag{38}
\]
下面证明即使 $P$ 径向高频无界，这一关系仍强制 $W=0$。

固定 $v,y$，沿径平行。$A\to 3c/2\ne0$，$A$ 有界。由 (36)
\[
  (\partial_r+\ell/2)Q\cdot W=A|W|^2 .
\]
在 $[0,R]$ 乘 $|W|^2$ 并分部，记 $q_*=\sup_{[0,R]}|Q|$，$I=\int_0^R|W|^4$，$E=\int_0^R|W'|^2$。则
\[
 I\le Cq_*\big(|W(R)|^3+\sqrt{IE}+\sqrt I\,\|W\|_2\big),
 \qquad \sup |W|^3\le 3\sqrt{IE}.
\]
还需权 $1/r$，令 $I_1=\int_0^R |W|^4/r$，$E_1=\int_0^R |W'|^2/r$。按 (35)、(23)，$E_1=o(1)$，且 $\int_0^R|W|^2/r^3\le C E_1$（加权 Hardy，直接按 $-(r^{-2})'/2$ 分部）。改乘 $|W|^2/r$，端项 $|W(R)|^3/R$ 可由 $3\sqrt{I_1 E_1}$ 控制，因
$\partial_r(|W|^3/r)\le 3|W|^2|W'|/r$。导数打到 $1/r$ 的项由 $\sqrt{I_1}\|W/r^{3/2}\|_2$ 控制。于是
\[
                         I_1\le C q_*^2 E_1 .                  \tag{39}
\]
所有分部均可先截在正层并用 $W=o(r^{3/2}),Q=o(r^{5/2})$ 去截断。

最后把 (36) 的 $Q$ 式与 $Q$ 配对，用 (38)，在 $[0,R]$ 上任意子初段积分得
\[
  q_*^2\le C R q_*^2+C I_1+
                  C q_*\left(\int_0^R r|P|^2\right)^{1/2}\sqrt{I_1}.
\]
系数一致可取小，故 $q_*=0$，(39) 给 $W=0$，再由 (35) 给 $P=0$。代回 (25) 得 (33)。这个证明实际上只用 $Lm_r+r m_r^2$ 逐层为常数且 $W$ 逐层有零点。因此也适用于满足这两条条件的局部盘。特别当 $c<0$，即使容许截面上存在非零全纯二次微分，结论亦不受影响。


## 12. 原题 $X$ 的泛型排除。无需假设特殊出口存在

这一节与前面局部分类互相独立，使用 [R3-B §1](R3-B.md) 及其中已说明的 [R2-B §§14–15](R2-B.md) 的光滑真空扰动和全发展换片论证。其作用在于说明无横移规的范围。

**定理。** 在原题 $X$ 的一个剩余集上，全光滑 MGHD 内每一点、每个非零零向量 $N$，取 $g(L,N)=1$ 的任一零向量 $L$ 与相应的正交屏幕，在该点记
\[
  T_j(A,B)=(\nabla^j_{N,\ldots,N}{\rm Rm})(A,N,B,N),\qquad
  S_j(A)=(\nabla^j_{N,\ldots,N}{\rm Rm})(A,N,L,N).
\]
则十个向量 $(T_j,S_j)$，$0\le j\le9$，张满
$\operatorname{Sym}_0^2(\mathbb R^2)^*\oplus(\mathbb R^2)^*$。尤其任何一根仿射零测地线的任何非平凡开段，都不可能在沿线平行标架中让一个固定非零的这四分量线性组合恒零。

**证明。** 对 $L\to L+Z-|Z|^2N/2$，同时把 $A$ 改为 $A-g(Z,A)N$，$T_j$ 不变且 $S_j\to S_j+T_j(\cdot,Z)$。故张满性与 $L$ 无关，亦与 $N$ 的尺度无关。用局部观察者选定 $N$ 的归一化和 $L$。加一个两部分合起来单位长的对偶参数 $(D,E)\in S^3$，需避免的是
\[
                    D:T_j+S_j(E)=0,\qquad 0\le j\le9.           \tag{40}
\]
参数总维数为 $4+2+3=9$。

取 [R3-B §1 式 (1)](R3-B.md) 的局部高频扰动，初值在光滑类空 Cauchy 片上，$j$ 阶主时空度量射流为 $\xi^{\otimes(j+2)}\otimes C$，其中 $\xi$ 为实零余向量，$\xi(N)\ne0$，$C$ 取相应的两个横向无迹自由度。低于该阶的射流变分趋零。约束和全阶拓扑的处理与该处完全相同。将四项交替式中的第二个屏幕输入换为 $L$，得到主部
\[
     (\delta T_j,\delta S_j)
          \longrightarrow \pm\tfrac12\xi(N)^{j+2}
                           \big(C_0,C_0(\cdot,Z_\xi)\big).
\]
这里 $\Pi X=X-\xi(X)N/\xi(N)$，在 $\ker\xi/\langle\xi^\sharp\rangle$ 上，$\Pi$ 从原屏幕诱导等距同构，$C_0$ 为拉回的任意无迹对称阵，$Z_\xi$ 是 $\Pi L$ 的逆像。其分量为
$g(Z_\xi,A)=g(\Pi L,\Pi A)=-\xi(A)/\xi(N)$，故可任意指定 $Z_\xi$。取 $Z_\xi=0$ 得全部 $(C_0,0)$，再取任意一个非零 $Z_\xi$，$C_0\mapsto C_0(\cdot,Z_\xi)$ 可逆。因此每行 (40) 都可改变，且低阶行的变分趋零。逐阶选有限大频率给联合满秩。

照 R3-B 的换片和可数紧模板证明，模板内一点和方向随扰动移动，允许用模板参数抵消，新增的单位三球只须再作有限图册覆盖。联合满秩给每个紧模板上的参数横截性，十个方程的余维大于九，故可在稠密开条件中避免零点。取可数交即证。此处引用的是已给的 $X$ 上严格快于 $\sigma$ 的全端约束逆及换片，未以形式上的时空代数张量自由度替代初值扰动。

**对一般高斯零图的推论。** 在上述剩余集中，写
\[
      g=2dr\,dv+Hdv^2+
        q_{AB}(dy^A+b^A dv)(dy^B+b^B dv)
\]
于光滑内区，$N=\partial_r$，$L=\partial_v-b^A\partial_A-H\partial_r/2$，$g(N,L)=1$。令 $\zeta_A=g(\nabla_A N,L)=q_{AB}b^B_r/2$。由 $\nabla_N L=-\zeta^\sharp$，$\nabla_N\partial_A=U^B_A\partial_B+\zeta_A N$，曲率 $S_0$ 恰为 $\pm(\partial_r\zeta_A+U^B_A\zeta_B)$，总符号依曲率约定。若在任一内点 $\partial_r^i b=0$ 对 $1\le i\le11$ 同时成立，则 $\zeta$ 至十阶消失，$L$ 与沿该根的平行延拓高阶相切，微分 $S_0$ 至九阶即得 $S_j=0$ 对 $0\le j\le9$。屏幕可用沿根平行的基，或按 $\nabla_N\partial_A$ 上式归纳消去任意低阶项。与 (40) 矛盾。

因此**在原题泛型集上，甚至没有一条非平凡光滑内侧径向段可以满足 $b_r=0$，无论该图是否抵达出口。** 这尤其排除了 §§1–11 全部特殊块，而不必先分类。然而在共同坐标图里仅有 $b\to0$、弱积分小或任意尺度上趋零，与上述内点禁令仍然相容。不能由此排除弱边界。若想把本轮分类推进到原题，必须对真正有横移的内侧工作，或从极限假设导出内侧精确等式。


## 13. 局部盘的关键增益。压低两次积分后的径向剪切

下一结论**不需紧截面**。在 $c\ne0$ 支任取闭小横盘 $D$，固定一个 $v$，始终在较大内块中。固定小 $R$，重标 $s=r/R\in[0,1]$，在沿径平行架中写
\[
   p=RP,\quad w=W/R,\quad u=Q/R^2,\quad f=m/R,\quad
   \vartheta=\theta/R=cs/h,\quad l=R\ell,\quad
   \eta=\sup_{y\in D}\left(\int_0^1|p|^2ds\right)^{1/2}.
\]
星号指代同一个 $v$ 下 (33) 的对应量，特别
$b=1+Rzs/2,\ l_*=Rz/b,\ f_*=cs/b,\ \vartheta_*=cs/b^2$。
由 (23) 知 $\eta=o(\sqrt R)$。若 $\eta=0$ 则本层已为 (33)。以下常数对内块的 $v$ 和所有足够小的 $R$ 一致，不要求同一时刻附近的 $\eta$ 与本层可比。

**命题。** 两支符号 $c\ne0$ 都有
\[
           \|u\|_\infty\le C\eta^{1.01},\qquad
           \|w\|_\infty\le C\eta^{1.002}.
 \tag{41}
\]
这里的 $\infty$ 对 $D\times[0,1]$。增益的含义是参考量为归一径向能量自身，允许再迭代，没有加一个只依赖 $R$ 的误差底。这也是下节能处理任意阶平坦函数的关键。

### 13.1 角导及标量调和余项

用 $\gamma=0.999$。在下述论证中，$O_j(\eta^a)$ 表示 $C^j_y$ 的一致界，$O_{2,j}(\eta^a)$ 表示 $L^2_s C^j_y$ 的界。各式对任意所需固定有限 $j$ 成立。由 (29) 和横向插值有
\[
                            p=O_{2,j}(\eta^\gamma).
 \tag{42}
\]
确实先用 $C^k_y(L_s^2)$ 的一致界与 $C^0_y(L_s^2)$ 的 $\eta$ 插值，取足够高的固定 $k$ 得 $C_y^{j+2}(L_s^2)$ 的所需幂，再用二维 Sobolev。可在闭圆盘上用至多常数因子的延拓算子，常数对半径在一个固定紧子区间的同心盘一致。无需另外损失盘宽。

以下 $e$ 为 §7 的沿径平行余架，$e_*=b e(0)$。在余架中看成矩阵，比较不同层时保持架分量；$e(0)$ 对 $y$ 光滑，所需导数在内块一致有界。由 (25)、(35)、(36) 有
\[
\begin{array}{lll}
 a_{ss}=-|p|^2a/2, & l=2a_s/a, & e_s=(l I/2+p)e,\\
 w_s=-l w/2-\vartheta p/2, &
 u_s=-l u/2+A w-[[p,w],w],&
 A=\partial_s\vartheta+\vartheta l/4+ f_s/2,\\
 f_s=c/a^2-2|w|^2/(s\vartheta). &&
\end{array}                                                       \tag{43}
\]
由 (42)、(43)，$a-b,a_s-b_s,l-l_*=O_j(\eta^{2\gamma})$，$e-e_*=O_j(\eta^\gamma)$。$w=s^{3/2}O_j(\eta^\gamma)$，$u=s^{5/2}O_j(\eta^\gamma)$，$w_s,u_s=O_{2,j}(\eta^\gamma)$。后两量的角导可直接从零端值的积分式求得。因而
\[
     M=f-f_*,\qquad M,\ M_s,\ A-A_*=O_j(\eta^{2\gamma}).
\]
这里 $A_*\to3c/2$，$A_*,l_*$ 都与 $y$ 无关。按 (30) 比较 $e$ 及 $e_*$，在极限架 $e(0)$ 中，
\[
 \operatorname{div}_0 p=O_{2,j}(\eta^{2\gamma}),\qquad
 \operatorname{div}_0 w,\ \operatorname{div}_0 u=O_j(\eta^{2\gamma}).
 \tag{44}
\]
第一项用 $d^\omega(p e_*)=-d^\omega(p(e-e_*)+(l-l_*)e/2)$，$e_*$ 与极限架只差一个横向常因子。后两项只须在 (43) 中把标量系数换成星号量，余项都是高阶，积分即得。这里及下文下标 $0$ 在算子上表示 $q_0$。

设 $\mathcal D_s=\mu_0^{-1}\partial_A(\mu q^{AB}\partial_B)$，其下标表示所在层而非求导。因二维密度的共形不变性，$\mathcal D_s-\Delta_0$ 的系数为 $O_j(\eta^\gamma)$，其 $s$ 导数为 $O_{2,j}(\eta^\gamma)$。由 $\mathcal D_s M=0$ 得
\[
       \Delta_0 M=O_j(\eta^{3\gamma}),\qquad
       \Delta_0 M_s=O_{2,j}(\eta^{3\gamma}).
 \tag{45}
\]
这一步未把 $p$ 当作逐层有界。

### 13.2 $v$ 导数的精确消去

记
\[
 F= (Lm_r+r m_r^2)/R
      =-\frac{4\langle w,u\rangle}{s\vartheta}
                             +\frac{4\vartheta^2|w/\vartheta|^4}{s},
 \qquad N=\frac{\partial_v(m-m_*)}{R^2}.
\]
$N$ 在固定 $r$ 处求 $v$ 导数。由 $F$ 定义径向分部，星号解的 $F_*=0$，得
\[
 \int_0^s F\,d\sigma
   = N-\tfrac{s}2(ff_s-f_*f_{*s})
         +\tfrac14(f^2-f_*^2)+\tfrac32\int_0^s(f_\sigma^2-f_{*\sigma}^2)\sigma\,d\sigma .
 \tag{46}
\]
下端无项。可先在正层截断，$m_v$ 在零处趋零由 §5 的特征求导和 $m(0,v)=0$ 得；亦可对所示标量量在 $v$ 作分布积分去截断再回到内点等式。右端除 $N$ 的项及左边都是 $O_j(\eta^{2\gamma})$，故 $N$ 亦然。现在只在光滑内层对调和方程求 $v$ 导数，得
\[
  \mathcal D_s N
        =2\mu_0^{-1}\partial_A\big(\mu(\widehat V/R)^A{}_C q^{CB}\partial_B M\big),
       \qquad \widehat V/R=w+sf p/2 .
\]
架分量在上式按 $e$ 换回坐标。故 $\Delta_0 N=O_{2,j}(\eta^{3\gamma})$，由 (45)、(46)
\[
                 \Delta_0 \int_0^s F\,d\sigma=O_{2,j}(\eta^{3\gamma}).
 \tag{47}
\]
事实上所有星号量在横盘上常值，二次于 $M,M_s$ 的项已是四次小量。如此避免了对不可控的 $p_s$ 或 $p_v$ 求估计。

最后 (43) 给
\[
         (\partial_s+l_*)|u|^2
                  =-\tfrac12 s\vartheta_* A_* F
                                   +O_{2,j}(\eta^{4\gamma}).
\]
对右端用 (47) 分部，所有星号系数及其一阶 $s$ 导数有界，得到
\[
     \Delta_0 |u|^2=O_{2,j}(\eta^{3\gamma})
                         =O_j(\eta^{8\gamma/3})\quad
                           \text{（后一个界按下述插值得）}.   \tag{48}
\]
具体地，$\partial_s\Delta_0|u|^2=O_{2,j}(\eta^{2\gamma})$，由一维 $W^{1,2}$ 插值给 $O_j(\eta^{5\gamma/2})$，这已经充分。若要上式所写的 $8\gamma/3$，可将 $\partial_s|u|^2$ 中含 $[[p,w],w]$ 的项先取原函数扣除，该原函数及所有所需角导均为 $O_j(\eta^{4\gamma})$。剩余项的一阶 $s$ 导数一致 $O_j(\eta^{2\gamma})$，由 $L^2$ 和 Lipschitz 插值得所写界。以下只用 $5\gamma/2$。

### 13.3 一个与曲率符号无关的秩一障碍

无迹 Codazzi 张量 $Z$ 在 $|Z|>0$ 上满足
\[
                         \Delta_0\log |Z|^2=4c .                \tag{49}
\]
在等温坐标 $q_0=e^{2\phi}|dz|^2$ 中，$|Z|^2=2e^{-4\phi}|\psi|^2$，$\psi=Z_{11}-i Z_{12}$ 为全纯函数，$-\Delta_0\phi=c$。特别无迹 Codazzi 张量的平方范数若调和，则必为零：令 $G=\log|Z|^2$，有 $|dG|^2=-4c$。若 $c<0$，Hessian 在梯度方向为零，另一个特征值为 $4c$，而 Bochner 给 $0=16c^2-4c^2$，仍矛盾。

现在将这一点应用到有误差的 (44)、(48)。若存在一点 $(s,y)$ 使 $|u(s,y)|\ge\eta^{1.01}$，在该固定 $s$ 层以该点的范数除 $u$ 得 $Z$。在该点 $|Z|=1$，$Z$ 至四阶导数均为 $O(\eta^{-0.011})$，$\operatorname{div}_0 Z$ 至三阶导数为 $O(\eta^{2\gamma-1.01})$，$\Delta_0 |Z|^2$ 至二阶导数为 $O(\eta^{5\gamma/2-2.02})$。因此在该点及至二阶导数意义，
\[
      \Delta_0 G=4c+o(1),\qquad
      \Delta_0 G+|dG|^2=o(1),\qquad G=\log |Z|^2.
\]
首式在上述等温坐标中直接计算 $\partial_z(\partial_{\bar z}\psi/\psi)$ 及其共轭，$\partial_{\bar z}\psi$ 为散度的光滑倍数；二式用 $(\Delta_0 |Z|^2)/|Z|^2$。所有在该点的分母有固定正下界，误差因子至多另乘六个 $O(\eta^{-0.011})$。于是 $|dG|^2=-4c+o(1)$，若 $c<0$ 则 Hessian 作用于梯度为 $o(1)$，Bochner 仍得 $0=12c^2+o(1)$。故 $|u|<\eta^{1.01}$ 在 $\eta$ 足够小时成立。

由 (43) 有点态角标签下
\[
 u_s=A_* w-l_* u/2+O_{2,0}(\eta^{3\gamma}).
\]
$\|w_s\|_{L_s^2}\le C\eta^\gamma$，故可取从任意 $s$ 出发的长 $\eta^{0.007}$ 单侧区间平均上式，端点项 $O(\eta^{1.003})$，$w$ 的振荡至多 $O(\eta^{\gamma+0.0035})$，$|A_*|$ 有正下界且导数有界。得到 (41)。由 (42)、(43) 对横向再插值一次，还可固定任一有限 $j$ 得
\[
                         w=O_j(\eta^{1.001}).
 \tag{50}
\]
这完成所有符号下的增益。


## 14. 正曲率局部完整分类。负曲率支的第一限制

**定理。** 当 $c>0$ 时，无需紧截面，内侧在任一较小横盘与 $v$ 区间的近零部分就是 (33)，故在这些原标记中经 §5 归一后光滑穿过零面。此结论包含仅 $W^{1,2}$ 的原假设，未要求径向展开。$c<0$ 时若有非零幂次首项则不可能；特别光滑情形的所有偏离 (33) 的径向 Taylor 系数都为零。

沿用 §13。对 $s>1/2$ 按 (43) 与 (50) 展开
\[
 M_s=\frac{c}{b(s)^3}\int_0^s(s-t)b(t)|p(t)|^2dt
                                   +O_j(\eta^{2.002}).
 \tag{51}
\]
的确 $b-a=\frac12\int_0^s(s-t)a(t)|p(t)|^2dt$，替换 $a$ 和展开 $a^{-2}$ 的误差为 $O_j(\eta^{4\gamma})$。由 (45) 该积分的 $\Delta_0$ 在 $L_s^2([1/2,1])C^j_y$ 中为 $O(\eta^{2.002})$。对 $p$ 则由 (44) 和二维 Bochner 式
\[
  \Delta_0 |p|^2= 2|\nabla^0 p|^2+4c|p|^2
                            + O_{L^1_s C^0_y}(\eta^{3\gamma}).
 \tag{52}
\]
可用共形坐标检查粗 Laplace 算子 $\nabla^A\nabla_A p-2c p$ 只是 $\operatorname{div}_0 p$ 的一阶线性微分式，误差再与 $p$ 配对即得。于是 $c>0$ 时，在 $s\in[1-\tau/2,1]$ 平均 (51) 的 Laplace 式，$0<\tau<1/2$，因 $s-t\ge \tau/2$ 对 $t\le 1-\tau$，可得
\[
            \sup_y\int_0^{1-\tau}|p(t,y)|^2dt
                                \le C\tau^{-3/2}\eta^{2.002}.
\]
换算回不同 $R$ 的 $\eta(R)$，
\[
       \eta((1-\tau)R)\le C\tau^{-3/4}\eta(R)^{1.001}.           \tag{53}
\]
取 $\tau_j=2^{-j-2},\, j=0,1,\ldots$，迭代半径有正极限。因为 $\sum_j(1.001)^{-j}(1+j)<\infty$，初始 $R$ 足够小便有 $\eta(R_j)\to0$。所有常数对 $v$ 一致。故原径向剪切在一个共同正宽度的块上恒零。代回 (25) 得结论。仅证明任意阶平坦并不足以代替此迭代。

在任一符号 $c\ne0$ 下，若某固定 $v$ 上 $P(r,\cdot)=r^\sigma P_\sigma+o(r^\sigma)$ 在一小盘一致，$\sigma>-1/2$，$P_\sigma$ 非恒零，则 $\eta(R)\asymp R^{1+\sigma}$，但 (25) 给 $w(1)=-c R^{1+\sigma}P_\sigma/(2(\sigma+2))+o(R^{1+\sigma})$，与 (41) 矛盾。用对数幂修正的首项也同理。更一般地，当 $\eta(R)>0$ 时，$p/\eta(R)$ 对 $s$ 的紧支光滑测试弱趋零（任意标签上一致）。由 (43) 可将 $p/\eta$ 对 $s$ 分部换成 $w/\eta$，支集远离零，(41) 已充分。若沿一列在共同盘上强紧而规范化范数不消失，便矛盾。因而负曲率支若仍有偏离，须在上述归一化中发生真正的径向振荡或集中。


## 15. 负曲率局部盘也能去掉零点假设，只要 $d_y H=0$

**定理。** 若 $c\ne0$ 且 $H$ 在光滑内侧与横向变量无关，则内侧局部就是 (33)。此处不需任何紧性、符号或拓扑条件，亦不需假设 $W$ 有零点。结合 §14，现在局部真空的未分类部分只剩下 $c<0$ 且 $H$ 为真正非恒定的逐层调和函数。

证明中须保留高频时可能极小的 $u$ 自身尺度。沿用 §13 的归一化，置
$U_*=\sup_{s,y}|u|$。以下不等式逐标签一致。将 §11 的 (39) 证明用到 (43) 且改用权 $s^{-2}$，得
\[
 \int_0^1 \frac{|w|^4}{s^2}\,ds\le C U_*^2\eta^2,\qquad
                 \int_0^1 |w|^2/s\,ds\le C U_*\eta .            \tag{54}
\]
具体地 $\int |w'|^2/s^2+\int |w|^2/s^4\le C\eta^2$，前者用 (43) 和 $|w|\le C s^{3/2}\eta$，后者用 $-(s^{-3})'/3$ 分部。把 $u_s+l u/2$ 与 $w|w|^2/s^2$ 配对，交换子仍然正交，端点项以 $|w(1)|^3\le3\int |w|^2|w'|/s^2$ 估计。Cauchy 即得。此处不需要 $F$ 为零。

### 15.1 从标量方程得到近乎常长

假设 $d_y H=0$ 在内块，故 $F$ 与 $y$ 无关。由 (43)、$a^2\vartheta=cs$，
\[
  \partial_s(a^2 |u|^2)=-c s^2 A F/2
                         +O(|w|^4/s+U_* |p||w|^2).
\]
积分后的误差至多 $C U_*^2\eta^2$。有
\[
  \sup|A-3c/2|+\int_0^1|A'|ds\le C(R+\eta^2).
\]
由 $l'=-l^2/2-|p|^2$ 和 (43) 直接核对。$f_{ss}$ 中除 $l$ 型项外只需估计 $|w||w'|/s^2+|w|^2/s^3$，其积分由上述 Hardy 估计支付。令 $J(s)=-(c/2)\int_0^s \sigma^2 F(\sigma)d\sigma$。对 $\int A\,dJ$ 分部，由 $|c|>0$ 先得 $\sup|J|\le C U_*^2$，再得
\[
       \sup_{s,y}\left||u|^2-\tfrac32 c J(s)\right|
                             \le C(R+\eta^2)U_*^2 .             \tag{55}
\]

### 15.2 使散度误差相对于 $U_*$ 趋零

(44) 的绝对误差在此不够。由 $d_y f=0$ 和 (28) 得 $2\operatorname{div}_q w=d_y\vartheta$。记
$\bar a=\sqrt{c/f_s}$，$\bar\vartheta= s f_s$，横向均为常数，$f_s$ 在近零处与 $c$ 同号。则
\[
 d^\omega\big((w-(\vartheta-\bar\vartheta)I/2)e\big)=0,\qquad
 |\vartheta-\bar\vartheta|\le C|w|^2/s,\quad
 |a-\bar a|\le C|w|^2/s^2.                                      \tag{56}
\]
此外对 $\bar l=2\bar a'/\bar a$ 有
\[
 s|l-\bar l|\le C(|w|^2/s^2+|p||w|).
\]
这是对 $a^2=\bar a^2(1-2|w/\vartheta|^2)$ 逐层微分，再用 (43) 及 $\vartheta'/\vartheta=1/s-l$。由 $A=\vartheta/s-3\vartheta l/4+f_s/2$ 可取相同横向常值的 $\bar A=\bar\vartheta/s-3\bar\vartheta\bar l/4+f_s/2$，满足同一右端的 $|A-\bar A|$ 界。$\bar A$ 未必一致逐点有界，故以下保持真实 $A$ 在误差项中。为避免常值系数乘大误差，可改取 $\bar A(s)=A(s,y_0)$ 固定一点 $y_0$，其差估计右端再加该点的同两项。与 $|w(s,y)|$ 的乘积在 $s$ 上积分仍至多 $CU_*\eta^2$，由 (54) 和 Cauchy；例如
$\int |p(y_0)||w(y_0)||w(y)|\le \eta(\int |w(y_0)|^4\int |w(y)|^4)^{1/4}$。故
\[
              a(s)u(s)=\int_0^s\bar A(t)\bar a(t) w(t)dt
                                           +O(U_*\eta^2).      \tag{57}
\]
交换子项也用 (54)。

为将不同层的 Codazzi 式相加，选
\[
 E=e/a,\qquad E^\circ=2\int_{1/2}^1 e(t)/\bar a(t)\,dt .
\]
$d^\omega E^\circ=0$，$E^\circ$ 各阶角导一致趋近 $e(0)$。关键比较为
\[
        \int_0^1 |w(s)|\,|e(s)/\bar a(s)-E^\circ|\,ds
                                                  \le C U_*\eta. \tag{58}
\]
确实 $E_s=p E$，用 $p=-2(w_s+l w/2)/\vartheta$ 分部，在 $0<s<t$ 有
\[
 |E(t)-E(s)|\le C\left(\frac{|w(s)|}s+\frac{|w(t)|}t+
        \int_s^t\left(\frac{|w(x)|}{x^2}+\frac{|w(x)||p(x)|}x\right)dx\right).
\]
将 $E$ 换为 $e/\bar a$ 时端点项仍由同一右边控制。乘 $|w(s)|$ 后对 $s$ 及 $1/2<t<1$ 积分，$s>t$ 部分直接用同一式交换端点。对双重积分第一项用
$\int_0^1 x^{-3}(\int_0^x|w|)^2dx\le C\int_0^1 |w|^2/x\,dx$
再作 Cauchy。第二项用
$\int_0^x|w|\le C x(\int |w|^2/s)^{1/2}$。其余由 (54) 得 (58)。采用平均的 $E^\circ$ 正是为免在一个端点单独估计可能集中的 $w$。

由 (56)–(58) 及 $|a-\bar a|=O(\eta^2)$，对任意 $s$ 存在向量值一形式 $\mathcal E$，满足
\[
            d^\omega\big(u(s)E^\circ+\mathcal E\big)=0,\qquad
                             \|\mathcal E\|_\infty\le C U_*\eta .
 \tag{59}
\]
具体将 (56) 乘横向常数 $\bar A(t)\bar a(t)^2$ 积分至 $s$，再除以 $\bar a(s)$ 即得。此式只对误差本身估计，不对角导作假设。

### 15.3 紧性矛盾

若 $R\downarrow0$ 的一列仍有 $U_*>0$，取每列使 $|u|$ 在该闭盘上达到最大值的层 $s$。由 (55)，$Z=u(s)/U_*$ 的平方范数在全盘一致趋 1。由 (59) 得 $d^\omega(Z e(0))\to0$ 于 $H^{-1}_{\rm loc}$。这里可取固定 $v$；$v$ 变化时改用同一极限度量 $q_0$ 的坐标张量表示，$e(0)$ 的各阶角导一致，仍得 $\operatorname{div}_0 Z\to0$ 于 $H^{-1}_{\rm loc}$。截断后由无迹 Codazzi 算子的二维椭圆性与 $L^2\hookrightarrow H^{-1}$ 局部紧性，子列在 $L^2_{\rm loc}$ 强收敛。极限为范数恒 1 的无迹 Codazzi 张量，违反 (49)。因此 $u=0$ 于共同小块，(54) 给 $w=0$，继而 $p=0$。得证。


## 16. 尚未分类的负曲率支，角向秩与径向频率同时发散

本节给出 $c<0$ 也不预设 $d_y H=0$ 时的精确约束。没有把无限多个全纯平方和错当作单个全纯函数。

固定小盘及内点 $y_0$。在 $q_0$ 的等温坐标 $z$ 中取 $y_0$ 为 $0$，并归一为
\[
        q_0=B(1-|z|^2)^{-2}|dz|^2,\qquad B=-4/c .
\]
只在小盘上使用。此坐标可直接由常曲率的中心测地极坐标及标准径向变换得到。将 $p$ 按 $e(0)$ 作为 $q_0$ 的张量，用等温分量 $\xi=p_{11}-i p_{12}$，则
$\partial_{\bar z}\xi=O_{2,j}(\eta^{2\gamma})$，$|p|^2=2B^{-2}(1-|z|^2)^4|\xi|^2$。记
\[
 \xi_n(t)=\partial_z^n \xi(t,0)/n!,\quad
 G_{nm}(s)=\int_0^s(s-t)b(t)\xi_n(t)\overline{\xi_m(t)}\,dt .
\]
给定 $0<\tau<1/2$，$N$ 任意有限。若在每个 $R$ 上，$\xi_0,\ldots,\xi_N$ 在 $0<t<1$ 中的复线性秩不超过 $N$，则
\[
           \int_0^{1-\tau}|p(t,y_0)|^2dt
                         \le C_N\tau^{-3/2}\eta^{2.002}.         \tag{60}
\]
常数在 $y_0$ 变动于小内盘时一致，因为用到的只是中心点的有限阶导数。对固定闭小盘 $D$ 上各点即使位于边缘，§13 的角导估计仍控制在点的各阶导数，且所用共形坐标可在共同较大盘给出。这里秩的假设也可只加在 $[1-\tau/2,1]$ 中几乎所有 $s$ 的带权矩阵 $G(s)$ 上。

**证明。** 对 (51) 的积分项取 $\Delta_0$，按 (45) 其至任何固定阶角导数在 $L^2_s([1/2,1])$ 中为 $O(\eta^{2.002})$。因此
\[
    (1-z\bar z)^4\sum_{n,m\le N}G_{nm}(s)z^n\bar z^m
       =g_{00}+\sum_{n=1}^N(g_n z^n+\bar g_n\bar z^n)+\mathrm{Err}
       \pmod{z^{N+1},\bar z^{N+1}},
\]
右侧无误差时没有混合系数，所有误差系数的 $L_s^2$ 范数 $\le C_N\eta^{2.002}$。这是有限阶 Taylor 恒等式，$\xi$ 的反全纯导数造成的乘积误差 $O_{L_s^1}$ 在 $t$ 积分后按 (42)、(44) 为 $O(\eta^{3\gamma})$，无需假设级数收敛。$g_{00}=G_{00}$。

设 $d_n=\binom{n+3}{3}$。乘回 $(1-z\bar z)^{-4}$，所得 $G_{nm}$ 当 $n\ge m$ 时为 $d_m g_{n-m}$ 加误差，$g_0=g_{00}$，另一半按共轭。将同一有限阶计算用到 $N+1$ 阶。记 $G$ 暂为 $0,\ldots,N$ 主块，$G^+$ 为 $1,\ldots,N+1$ 主块，$\mathcal R(s)$ 为所有误差系数的绝对值之和。于是
\[
          G^+_{nm}=\rho_{\min(n,m)}G_{nm}+O_N(\mathcal R(s)),
     \qquad \rho_k=d_{k+1}/d_k=1+3/(k+1) .
\]
对任意向量 $v$，令 $v_{\ge j}$ 保留第 $j$ 个及其后的分量。两块都半正定，且 $\rho_j$ 严格递减，故
\[
  0\le v^*G^+v=\rho_0 v^*G v-
        \sum_{j=1}^N(\rho_{j-1}-\rho_j)v_{\ge j}^*Gv_{\ge j}
                            +O_N(\mathcal R)|v|^2.
\]
若 $v$ 为单位核向量，则全部尾部的 $G$ 平方范数均至多 $C_N\mathcal R$。相邻尾部相减得 $|v_j|^2 G_{jj}\le C_N\mathcal R$。因 $G_{jj}=d_j G_{00}+O_N(\mathcal R)$，所以 $G_{00}\le C_N\mathcal R$。同理定量地，最小特征值至少为 $c_N G_{00}-C_N\mathcal R$。多取一行至关重要，因为总能构造其末行才退化的有限阶截断。

在 $1-\tau/2<s<1$ 上平均，用 $\|\mathcal R\|_2\le C_N\eta^{2.002}$，得 (60)。因此，在任意给定小闭盘上若每个点见到的这些径向函数的秩有一个固定上界，则 (53) 的同一迭代给实际 $p=0$。反过来，若在任意小径向宽度都未归零，则每个 $N$ 都必须在任意小的块高见到满秩 $N+1$，且 (41) 的低径频率消失同时成立。此结论可在单个 $v$ 上应用。这里要求有限秩的是角向无迹分量的径向函数族，绝不把它等同于普通光滑性。


## 17. 横向调和梯度的精确来源只有交换子

仍在 §13 的有界重标区间。当前不假设 $d_y H=0$。令 $T=lI/2+p$，$X=|w|^2/\vartheta$，$d$ 在本节专指横向外导数。$J$ 是平行架中的矩阵 $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$，记
\[
      [w,p]=\kappa J,\qquad x=(d(sf))_{\rm frame},\qquad
      y_1=x'-p x ,
\]
撇号为 $s$ 导数，余向量按正交架的列分量表示。则准确有
\[
     x'=p x+y_1,\qquad
     y_1'=(p-l I)y_1+p^2 x+2J(d\kappa)_{\rm frame}.             \tag{61}
\]
初始值皆零。本式没有 $p'$，也没有任何标量径向能量作为外源。特别若沿径平行架中 $p,w$ 在整个内侧逐点交换，或 $[w,p]$ 的系数只依赖 $s,v$，则 $d_yH=0$，由 §15 得到完整内侧分类。

### 17.1 推导与初值

记 $e$ 为列余架，则对无迹对称阵 $Z$ 有 $d^\omega(Z e)=-(\operatorname{div}_q Z)\wedge e$，由二维分量直接检查。对称阵 $A$ 作用在一形式上的 $(A dh)\wedge e$ 等于 $dh\wedge((\operatorname{tr}A) I-A)e$。由 (28)
\[
 d^\omega((2w+(-f+2X) I)e)
                    =-d(sf)\wedge(lI-T)e .
\]
由于 $2X=\vartheta-s f_s$，$X_s=-\langle w,p\rangle-X/s$，
$(2w e)'=-\vartheta p e+2wp e$，$d^\omega(pe)=-dl\wedge e/2$，且
$2wp=\langle w,p\rangle I+[w,p]$，对上式求 $s$ 导数后得到
\[
 d((sf)'')\wedge e
       =2d^\omega([w,p]e)-4d((sf)')\wedge p e
                                  +2d(sf)\wedge((lI-T)e)' .    \tag{62}
\]
具体地标量项 $-df_s+2dX_s+\vartheta dl/2$ 等于
$-d((sf)'')/2-d\langle w,p\rangle-l\,d\vartheta/2$，其中积的梯度与 $2wp$ 的标量部分精确消去。$-l\,d\vartheta/2$ 与 $-d\vartheta\wedge p e$、$(-df+2dX)\wedge T e$ 合并为 $-d((sf)')\wedge T e$。余下即为 (62)。

有 $T'+T^2=\alpha_R=p'+lp$，$l'=-l^2/2-|p|^2$。左边 $d((sf)'')$ 的架分量为 $x''+2T x'+\alpha_R x$，右边末项所用矩阵为 $l'I+lT-\alpha_R$，其二维余子式为 $l'I+l(lI-T)+\alpha_R$。由 $d^\omega([w,p]e)=d\kappa\wedge J e$ 得
\[
                   x''+(lI-2p)x'-\alpha_R x=2J(d\kappa)_{\rm frame}.
\]
这等价于 (61)。系数在 $s$ 可积，角向各阶亦然，故从内点逆向积分有真实连续极限。$x(0)=0$ 由有界 $df$，再用 $x=O(s)$、$p\in L^2_s$ 和 $df\to0$ 得 $y_1(0)=\lim x(s)/s=0$。用 $x'=p x+y_1$ 的积分式即可，无须有 $p(0)$。

### 17.2 严格高于二次的横向变动

由 (42)、(50) 和 (61)，Gronwall 与逐次角微分给
\[
    \|df\|_{C^j_y}+\|y_1\|_{C^j_y}\le C_j\eta^{2.0005},\qquad
                        d f_s=O_{2,j}(\eta^{2.0005})
                                \quad (1/2<s<1).               \tag{63}
\]
在这一处将 (42) 中固定有限个角导的插值改取 $0.9995$，仍由 (29) 得到。(50) 的 $1.001$ 不变。因而 $d\kappa$ 在 $L^1_s$ 有合计 $2.0005$ 的幂，$x=O_j(s\eta^{2.0005})$ 由第一式再得。于是 (51) 的积分项的横向**一阶**导数已是严格高于二次的误差，而不仅是其 Laplace。对于 §16 的矩阵，因而更有
\[
       G_{nm}(s)=\delta_{nm} d_n\,G_{00}(s)
                                  +O_{L^2_s}(\eta^{2.0005})     \tag{64}
\]
对所有固定的有限阶 $n,m$，$1/2<s<1$。即归一化后角向 Taylor 模式若未同时消失，其径向函数必须近于正交，且长度比由负常曲率唯一确定。式 (64) 不单独排除无界径向频率的族。


## 18. 交下一轮的精确时间交换，不计为负曲率闭合

最后一条可能有用的恒等式。沿 §17 写 $\mathcal L=R^{-1}\partial_v-(sf/2)\partial_s$，$a_1=sf/2$（区别于 $a=\sqrt h$），$\mathbb D=D_{\mathcal L}$，$B_1=w+\vartheta I/2$，$d$ 下式直接表示架分量。由 (35)、(36)
\[
 \mathcal L\kappa\,J=[u,p]-(3\vartheta/2+X)[w,p],
 \qquad
 [u,p]=-\frac{2}{\vartheta}\big([u,w]'+l[u,w]+[[[p,w],w],w]\big).
\]
因此生成横向变化的交换子的时间导数，可以换成含 $u$ 的全导数和三次于 $w$ 再乘 $p$ 的项。后式用 (43) 得出。

置 $z_1=x/s$，$Y=d(\mathcal L f)+(f/2+3s f_s)z_1$，$Z=\mathbb D x$。则
\[
 Y'=-T Y+dF+3(s f_s)'z_1,\qquad
 Z=sY-(f+3\vartheta-5X+w)x,\qquad
 \mathbb D y_1= Z'-pZ+a_1' y_1+([p,w]-w')x .
\]
第一式用 $(\mathcal L f)'=F-(f+3s f_s)f_s/2$ 和框架的 $s$ 导数；第二式用 $\mathbb D(dh)=d(\mathcal Lh)+h' da_1-B_1 dh$；第三式来自 $[\mathbb D,\partial_s]=a_1'\partial_s+[p,w]$ 与 $\mathbb D p=w'+a_1'p$。将第三式再对 $s$ 求导，并与对 (61) 第二式作 $\mathbb D$ 的结果对照，可望把 $x$ 估计在 $u w$ 的尺度。最需谨慎的是 $\kappa' da_1$、$p' x$ 和角导的损失；尚未证明这种相对误差界。

## 停点

R7 约定主攻 08:09:11 至 09:09:11 UTC，读数间隔全计，09:09:10 读数后仅把最后的时间交换式落稿，未另补时。成果在 §§3–9、11–17，§12 是对原 $X$ 的实际泛型排除，但只排除了无横移的光滑内侧。局部分类余下 $c<0$、$H$ 确有角变动、非交换、无界角向秩且径向集中或振荡的分支。任意弱延拓是否具有所用图、以及真正有横移的泛型出口，均未由此解决。未证明或否定原题。
