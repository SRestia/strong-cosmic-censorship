# R8 D　用两点距离比较弱顶上的类光路径

2026-12-27 UTC 18:44–19:14，按 [原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md) 的全阶小 o 真空 X、全部允许拓扑、双时向 Baire 剩余以及连续非退化且联络局部平方可积的开延拓。延拓外区不加方程。下文是局部必要条件和条件性传播，不声称得出原题。

**优先读 §10.2 (43)。** 整开盘共同过去且有有限点时距时，顶的分布形变若非零，实际点源光线上最末极短仿射段的极强剪切不能集中到任意小三维势容量的竖标集。上游是 §7 的真空迹和 §10 的实际剪切估计。§8 另给不付膨胀对数矩的截断，用于 §9 的频率条件。若顶形变为零，§§1–6 从另一端给出压缩路径唯一和近似等距微分。

## 1　结果与用途

[主攻 R10-S 命题 S1](../OP56-025-GPT标准轮-20261227/R10-S.md) 取得一种分布屏幕等式。该稿 S2 加屏幕共形类的角 Dini 条件恢复等距流，S3 用物理通行上界。以下改变比较方法，完全不选等温坐标。先给只用半阶的路径唯一性。这里的半阶可由**整片**无散方程在原图上推出，见后文。对只有可测正质量的无散集不直接这样推。

在 $I_v\times U_z$ 上，$U\subset\mathbb R^2$，用 $D$ 表角微分。设 $b$ 为有界可测速度，$q$ 为可测对称矩阵，
\[
  cI\le q\le CI,\qquad b,q\in L^2_{\rm loc}(I;H^{1/2}_{\rm loc}(U)),
\]
且在分布意义
\[
  \partial_v q+b\cdot Dq+(Db)^t q+q Db=F,\qquad F\in L^1_{\rm loc}.       \tag{1}
\]
角乘积按半阶配对，使用 $Db=(\partial_j b^i)_{ij}$。可取 $F=0$。只需每个内紧时段和角盘的上述界，不要求 $q$ 或 $b$ 连续。

**定理 1。** 取同一时间区间上的两条绝对连续解 $x(v),y(v)$，允许对解对取任一有限测度 $\Pi$，假设在被测内窗两路各自的 $dv\,d\Pi$ 占用推前都由 $C_\Pi\,dv\,dz$ 支配。则几乎每一对解或处处相同，或在整个闭区间从不相交。特别从任何共同有界初密度所作的两份有界压缩分解必相同，而且在给定起点后几乎处处只有一条路径。也可从内部或末端指定标签。结论不要求原有流盒。

与全解唯一不同，这里要求比较的两路都能赋予有界占用。证明中的核心是一个正的平方距离比较量，满足沿两点同时输运时的微分误差仅含**二次**差及 (1) 的右侧。取一条固定直弦上的长度直接微分会遇到横向导数无迹的问题。

## 2　对称张量核

固定同一时刻 $x\ne y$，写 $h=y-x,\ d=|h|$。取角平面上非负、径向、紧支单位盘的光滑概率密度 $\eta$。以 $\eta_l=l^{-2}\eta(\cdot/l)$，令
\[
   l=\delta d,\quad \Delta P_l=\delta_0-\eta_l,\qquad P_l=0\quad(|z|\ge l)
\]
其中 $\delta>0$ 固定充分小。径向基本解卷积给出 $P_l$，在 $0<|z|\le l$ 有 $|D P_l|\le C/|z|$。设
\[
\begin{split}
 B_h(w)&=h\otimes D P_l(w)+D P_l(w)\otimes h-I(h\cdot D P_l(w)),\\
 S_{xy}(z)&=B_h(z-x)-B_h(z-y)+
            h\otimes h\int_0^1\eta_l(z-x-th)\,dt,\\
 Q(x,y;q)&=\int S_{xy}:q\,dz .
\end{split}                                                         \tag{2}
\]
对称性和逐行散度给
\[
       \operatorname{div}_z S_{xy}= h(\delta_x-\delta_y),\qquad
             \int S_{xy}=h\otimes h .                              \tag{3}
\]
两端项的绝对积分各至多 $C\delta d^2$，中项半正且迹积分为 $d^2$。固定依 $c,C,\eta$ 的小 $\delta$ 后，即使 $q$ 只有可测，
\[
                      c_0d^2\le Q\le C_0d^2 .                      \tag{4}
\]
这里不要求两点间有坐标意义的测地线，$Q$ 也无需满足三角不等式。

## 3　微分误差

先设 $b,q$ 光滑。在沿 $b$ 的解对上求导，写 $w=b(y)-b(x)$。若在右侧一切含 $q$ 的项中，把 $q$ 都冻结为同一个常矩阵 $q_*$，则除 $F$ 外的贡献为零。确实，核导数项为 $2h\cdot q_*w$，而
\[
 \int S_{xy}:((Db)^t q_*+q_* Db)\,dz=2 h\cdot q_*w
\]
由 (3) 成立。这一步恰好需要对称散度，不能把一个普通球均放到弦的中点。

给出统一的定量版。所有内块先作较大块截断延拓，$u=(q,b)$。对 dyadic 长度 $r>0$ 定义
\[
\begin{split}
 E_r(a)={}&r^{-3}\int_{B_{Cr}(a)}|u(z)-u(a)|^2dz\\
    &+r^{-2}\iint_{B_{Cr}(a)^2}
        \frac{|u(z)-u(z')|^2}{|z-z'|^3}\,dz\,dz',\\
 G_R(a)={}&\sum_{j\ge0}2^{-j}E_{2^{-j}R}(a),\qquad
 H_R(a;F)=\sum_{j\ge0}2^{-j}\fint_{B_{C2^{-j}R}(a)}|F(z)|\,dz .
\end{split}                                                        \tag{5}
\]
球倍数 $C$ 在此固定充分大。时间变量暂略。对任意 $R/2<d\le R$，
\[
  \frac{|\frac d{dv}Q|}{d^2}
  \ \le\ C_\delta\sum_{a=x,y}(G_R(a)+H_R(a;F)) .                   \tag{6}
\]

**证明。** 先记一个缩放估计。若 $\psi$ 支在 $B_{C'r}(a)$，满足 $|\psi|+r|D\psi|\le1$，则
\[
  \left|\int\psi\,(u_i-u_i(a))\,D u_j\,dz\right|\le C r^2 E_r(a).
                                                                    \tag{7}
\]
将球放至单位尺度并在稍大球取截断，截断后的 $u_i-u_i(a)$ 的 $H^{1/2}$ 范数至多 $C\sqrt{r E_r(a)}$，另一个分量相同。用 $\partial:H^{1/2}\to H^{-1/2}$ 和固定尺度 Lipschitz 乘法。若 $u_i(a)$ 换成 $u_i(y)$，而 $a=x,\ r=R$，仍可用 $C R^2(E_R(x)+E_R(y))$，因
\[
              |u(x)-u(y)|^2\le C R(E_R(x)+E_R(y))                  \tag{8}
\]
由公共小球平均得到。常数倍球的调整都可以包含在 (5) 固定的 C 内。

对中项，在 $z-x$ 固定下求导。核本身及 $R$ 倍的 z 导数有界，其关于 h 的方向导数及相应缩放 z 导数至多 $C_\delta |w|/R$。度量部分的导数为
\[
          F+(b(x)-b(z))\cdot Dq-(Db)^t q-qDb .
\]
先用上一段的冻结抵消，把中项中所有未微分的 $q$ 减去 $q(x)$。由 (7)(8) 及 Cauchy，每一剩项至多 $C_\delta R^2(E_R(x)+E_R(y))$，$F$ 项另由 $H_R$ 控制。

对首端项同样在 $z-x$ 固定下求导。按 $|z-x|\asymp r=2^{-j}R$ 作光滑分环，核以及 $r$ 倍 z 导数均至多 $C d/r$，关于 h 的方向导数以及其 $r$ 倍 z 导数均至多 $C|w|/r$，也包括 $l$ 的变动。这里分环是在已经求导的各项上作。于是对流差和形变差由 (7) 逐环付 $C d r E_r(x)$，源项付 $C d r\fint_{B_{Cr}(x)}|F|$。核导差付
\[
           C |w|\,r\sqrt{r E_r(x)}
            \le C d r\big(E_R(x)+E_R(y)+E_r(x)\big).
\]
末端项在 $z-y$ 固定下计算，用 $q(y)$ 冻结。它与全局选用 $q(x)$ 的差在核导项为零，因 $\int B_h=0$。形变项的差通过 $\operatorname{div}B_h=h(\delta_0-\eta_l)$ 至多
\[
        C d\,|q(x)-q(y)|\,\left|b(y)-(\eta_l*b)(y)\right|,
\]
由 (8) 和 (5) 受 $C_\delta R^2(E_R(x)+E_R(y))$ 控制。求和即 (6)。∎

**积分后的小量。** 对每个内窗，$G_R$ 的时空一范数随 $R\downarrow0$ 趋零。两项都受常数倍的
\[
 \int_I\iint_{|z-z'|<2CR}
          \frac{|u(v,z)-u(v,z')|^2}{|z-z'|^3}\,dz\,dz'\,dv          \tag{9}
\]
控制。对 $H_R$，任取固定起始指标 $k_0$，
\[
       \left\|\max_{k_0\le k\le n} H_{2^{-k}}(\,\cdot\,;F)\right\|_1
                              =o(n).                              \tag{10}
\]
将 $F$ 分为有界部分和一范数任意小的余项，有界部分统一估计，余项逐项相加再除以 $n$。同样的 $o(n)$ 估计对 $G_R$ 用 (9) 及 Cesàro 即可。未将空间极大算子当成强 $(1,1)$。

## 4　沿真正的可测速度路径取极限

在角方向取普通非负光滑卷积 $q_\epsilon,b_\epsilon$。由 (1)，$q_\epsilon$ 取 $W^{1,1}_v C^j_z$ 局部代表，每个固定 $\epsilon$ 及有限 $j$ 都可以。局部有
\[
       \partial_v q_\epsilon+\mathcal L_{b_\epsilon}q_\epsilon
                     =F_\epsilon+\mathcal R_\epsilon,\qquad
                         \|\mathcal R_\epsilon\|_1\longrightarrow0.   \tag{11}
\]
这里 $F_\epsilon$ 是角卷积。交换子就是 [R10-S (15)](../OP56-025-GPT标准轮-20261227/R10-S.md) 的角版本。简证如下。对每时刻、$|a|\le1$，把均化交换子 $(A\partial B)_\epsilon-A_\epsilon\partial B_\epsilon$ 测在 $a$ 上，得到 $\partial B$ 与
\[
    R(z)=\int\eta_\epsilon(x-z)a(x)(A(z)-A_\epsilon(x))\,dx
\]
的配对。$\|R\|_2\le e(\epsilon)=\sup_{|h|\le4\epsilon}\|\Delta_h A\|_2$。
当 $|h|\le\epsilon$，$\|\Delta_h R\|_2\le\|\Delta_h A\|_2+
C|h|e(\epsilon)/\epsilon$。大平移用 $2e(\epsilon)$。故 $\|R\|_{H^{1/2}}\to0$ 且被 $C\|A\|_{H^{1/2}}$ 控制，因 $e(\epsilon)=o(\sqrt\epsilon)$ 由 Fourier 平移式。时间用 Cauchy 及控制收敛。这也解释了 (1) 仅需角向半阶。

固定 $0<\rho<d_0$，在 $\rho\le d\le d_0$ 使用 (6)。沿**原来的**路径 $x,y$ 额外要付
\[
             \sum_{a=x,y}|b(a)-b_\epsilon(a)|
                           |\partial_a Q(x,y;q_\epsilon)| .        \tag{12}
\]
在此范围对每个时刻有
\[
 |\partial_x Q|+|\partial_y Q|
 \le C_{\rho,d_0}\big(1+|D^2\Delta^{-1}q_\epsilon(x)|
                              +|D^2\Delta^{-1}q_\epsilon(y)|\big). \tag{13}
\]
逆 Laplace 在平面上对已作较大块截断的各分量取。中项及 h 微分是绝对可积的核。平移两端奇核时用
$D^2 P_l=D^2\Delta^{-1}(\delta_0-\eta_l)$，平滑的项在 $l\ge\delta\rho$ 时一致有界。未平滑项是 $L^2$ 有界 Fourier 乘子，包含可能的常数乘子。故由占用界和 $b_\epsilon\to b$ 强 $L^2$，(12) 对 $dv\,d\Pi$ 的积分趋零，**不用两端联合分布有密度**。

取 $d_0$ 充分小以免 (2) 越出角盘。固定小的 $a_0>0$ 和 $n$，使用截断读数
\[
  L_n(x,y;q_\epsilon)=
   \min\{n,\max\{0,\log_2(a_0/\sqrt{Q(x,y;q_\epsilon)})\}\}.
\]
当 $d=0$ 置为 $n$。选 $a_0$ 使 $d\ge d_0/2$ 时恒取零，超过 $d_0$ 直接定义为零。其导数只需在 $c'2^{-n}\le d\le d_0$ 估计。按 (6)、(11)–(13) 及两端占用，
\[
  \limsup_{\epsilon\downarrow0}\int\operatorname{Var}_v L_n\,d\Pi
  \ \le\ C\left\|\max_{k_0\le k\le n+C'}
                \big(G_{2^{-k}}+H_{2^{-k}}(\,\cdot\,;F)\big)\right\|_1
               =o(n).                                             \tag{14}
\]
先固定 $n$，各固定 $G_R$ 由强角半阶收敛在一范数下收敛，各 $H_R$ 同理。对于任一有交点而不恒等的解对，无论其交点怎样依赖路径，所有 $\epsilon$ 下 $L_n$ 的变差至少为 $n-O_{x,y}(1)$，只用 (4) 在一个分离时刻比较。Fatou 给定理 1 第一项。按共同初点分解再取条件独立积，边缘仍是原来的两份，故得余项。起止时刻可因路径不同而变化，只要两端同时活动的区间有上述统一占用；逐段取变差即可。∎

**附记。** 允许 (1) 右端只取关于 v 的有限测度而在 z 上有 $L^1$ 密度时，需要补检查 (12) 在时间原子上的链式法则与端点边缘，这里不作这个扩大。只知任意三维奇异测度时 (10) 的小量也未取得。

## 5　原图上不取角截面

定理 1 在 $U\subset\mathbb R^N$、$N\ge2$ 同样成立。核 (2) 形式不变，换 N 维径向基本解。端核及 $r$ 倍一阶空间导数在 r 环为 $O(d r^{1-N})$。在 (5) 中第一项系数换成 $r^{-N-1}$，第二项系数换成 $r^{-N}$，双差分母指数换成 $N+1$。(7) 的右侧换成 $C r^N E_r$，第一步由缩放球上的 $H^{1/2}$ 范数平方 $\le C r E_r$ 给出。中核及缩放导数为 $O_\delta(d^{2-N})$，端核乘 (7) 仍付 $C d r E_r$。余项不变。特别地对**自治**的 $b,q$，只需两路的累计占用受 $C\,dz$ 控制，(12)–(14) 中连分层占用界也可去掉。

记原光滑图中的弱顶为 $t=f(z)$，$z\in\mathbb R^3$，$dt,\partial_t$ 一致类时，物理侧 $t<f(z)$。用帽表示在图顶读取连续度量，取
\[
 \begin{split}
 p&=Df,\quad n=df-dt,\quad J=\sqrt{|\det\hat g|},\qquad
 A=\hat g^{-1}n,\quad X=J A^{\rm sp},\\
 M_{ij}&=\hat g(\partial_i+p_i\partial_t,\partial_j+p_j\partial_t).
 \end{split}
\]

**推论 2。** 设在某一原开底盘几乎处处 $n$ 为零协向量（即零模、非零向量），且有
\[
          \operatorname{div}X=0,\qquad
                \mathcal L_{A^{\rm sp}}M=K,\qquad K\in L^1_{\rm loc}. \tag{15}
\]
则该盘的任意两份有界累计占用零弧，若在同一试验下配对，几乎每对弧在图时间上的公共区间或完全一致或不相交。还有一个正规的可测局部流，它保持三维密度 $J A^t\,dz$。不要求存在先验的角坐标、$C^1$ 顶图、Dini 模、双 Lipschitz 流盒或斜率半阶界。特别适用于 $K=0$ 的 [R10-S S1](../OP56-025-GPT标准轮-20261227/R10-S.md)。

**核查。** 先只用第一式，由 $\hat g\in H^{1/2}$，$a=J\hat g^{ij}$ 一致正定，
\[
                  \operatorname{div}(a Df)=\partial_i(J\hat g^{it}).
\]
作空间平移后相减，测在 $\chi^2\Delta_h f$ 上，用 $Df$ 有界得
\[
       \|\chi\Delta_h p\|_2^2\le C\|\Delta_h \hat g\|_{2,U'}^2+C|h|^2 .
\]
积分即 $p\in H^{1/2}_{\rm loc}$。故 (15) 第二式的半阶配对有定义。取
\[
                  b=\frac{A^{\rm sp}}{A^t},\qquad q=M+p\otimes p .
                                                                    \tag{16}
\]
有 $b f=1$、$Mb=0$，因为 $n(A)=0$。$A^t$ 有一致正下界，$M$ 在 $\ker p$ 上一致正定，由 $u=(u-p(u)b)+p(u)b$ 知 $q$ 一致正定。$b,q$ 有界且有半阶。由 $\mathcal L_bdf=d(bf)=0$，
\[
         \mathcal L_b q=K/A^t,\qquad\operatorname{div}(JA^t b)=0.   \tag{17}
\]
乘法核查可以把 $H^{1/2}\cap L^\infty$ 因子统一有界平滑逼近，在每项中只留一个负半阶导数，其余因子的整个乘积强半阶收敛。分布等式右边为 $L^1$ 时，与这些因子的乘积由有界收敛识别。如此可乘 $1/A^t$ 并用 $M A^{\rm sp}=0$ 消去其微分。对 $p\otimes p$ 用 $dp=0$ 和 $bf=1$ 的分布微分同样成立。

用三维自治版定理 1，$b$ 的所有上述解对均不分叉。若有界占用的弧原先只知是顶面因果弧，先按图时间参数化，则几乎每条在几乎每个活动时刻经过 $f$ 可微且 $n$ 零模的点，切向为 $b$。又 (17) 最后一式给存在性。具体把 $\rho=JA^t,\rho b$ 卷积，取比作为光滑速度，较大底盘内 $\rho$ 的卷积一致上下有界。短时流保持该卷积密度，取解测度弱极限后，用占用界和 $b$ 的连续 $L^1$ 逼近得极限路径方程。所用较小盘与时间窗应预留足以容纳速度上界的边距，以便任一到达较小盘的反推标签都在原采样盘内。按每个固定时刻的边缘得局部密度保持。按初点作条件独立积再用定理 1，条件分布几乎处处为单点。各有理小窗相容，给通常几乎处处含义的正规流。∎

若此盘在原真空内侧还满足 [R7-A 定理 9](R7-A.md) 所用的局部条件，则可将 (15) 的第一个方程与该稿 (48) 直接合用。在上述唯一的有界占用路径上，实际过去随图时间单调，且同一路径的全部有序端点可同时使用。若另有用 (15) 中首式配可数个真实过去示性所得到的**等号**守恒，沿该流其示性几乎处处常值。这里守恒只按体积的分布意义，尚不保证示性在个别时刻也取该值。

## 6　同时控制所有分辨率，得出大集合上的双 Lipschitz 和真等距微分

下面的加强用于 $F=0$。保留上节的任意维度 $N$，含原图的三维自治情形。令 $\Phi_v(x)$ 为一份路径分解，取同一起时 $v_0$，$\Phi_{v_0}(x)=x$。初密度有统一上界，时空占用如定理 1。可取闭内段并要求所有被测路径留在同一内紧盘内。自治时仍只要求累计占用。

**定理 3。** 若 (1) 中 $F=0$，则对初始几乎每个标签 x，
\[
         \sup_{k\ge k_0}\int_I G_{2^{-k}}(v,\Phi_v(x))\,dv
                           \longrightarrow0\quad(k_0\to\infty).    \tag{18}
\]
因而可以取可数个标签块覆盖初密度的满测集，每块上任一时刻 $\Phi_v$ 双 Lipschitz，常数只依赖 $c,C,N$ 和核，直径可依块而变。若按 (1) 确定 $q$ 的弱星连续代表，则对任意**固定** $v$，几乎每个 x 有
\[
  (D_{\rm ap}\Phi_v(x))^t q(v,\Phi_v(x))\,D_{\rm ap}\Phi_v(x)
                         =q(v_0,x).                               \tag{19}
\]
这里近似微分按初始密度的正集上的 Lebesgue 近似微分。若 $q$ 连续，测距还可以在时间上一致，见 (23)。不把 (19) 用作全空间长度等距的充分条件。

### 6.1　先把积分比较放在一个公共满测集

式 (1) 与 $q\in L^\infty$ 使对光滑角测试的积分关于 v 绝对连续。由稠密性，$q$ 有弱星连续的代表，每个 v 保持同样椭圆界。核 (2) 对 $x,y$ 在 $d>0$ 的内紧域连续取值于 $L^1_z$，因而 $Q$ 对 $(v,x,y)$ 连续，在对角上用 (4)。又 $Q(q_\epsilon)$ 在 $d$ 留正下界时局部一致趋于 $Q(q)$，只须把平滑作用于此紧核族。

在 $2^{-m}\le d\le 2^{-k_0}$ 的任一有限分辨率窗内，将 (6) 先对平滑度量和原路径积分。由 (11) 的误差、$G_R$ 在每个固定 R 的强一范数收敛及 (12)(13) 的单端上界，可选一列 $\epsilon\to0$，使对几乎每一条单独路径，全部这些误差的时间绝对积分趋零。对可数多个分辨率窗作对角选择。因 (13) 中 $|\partial_x Q|$ 其实只需 x 端的奇积分（另一端的 h 微分用绝对可积界），y 同理，误差都是单路径函数。因此有**同一个**标签满测集，两两任意配对都可作 (6) 的积分比较。具体地，若整个 $[s,t]$ 上的距离在 $[2^{-m},2^{-k_0}]$，则
\[
 \left|\log\frac{Q(t)}{Q(s)}\right|
 \le C_1\!\sum_{a=x,y}\int_s^t
         \sum_{k=k_0}^m {\bf1}_{\{2^{-k-1}<d(v)\le2^{-k}\}}
                         G_{2^{-k}}(v,\Phi_v(a))\,dv .             \tag{20}
\]
先对该固定的一对应用收敛即可，不需给所有配对一个共同的联合测度。可测临界半径按所写半开划分。常数来自 (4)(6)。

### 6.2　只到任一尺度首次超支为止

先取 $v\ge v_0$，反向相同。记 $D_0=2^{-k_0},\ d_*=2^{-m}$，固定 $0<\alpha<1$。对每个标签 x 取停止时刻 $\tau_x$，即 $k_0\le k\le m$ 中最先有
\[
             \int_{v_0}^{\tau_x}G_{2^{-k}}(v,\Phi_v(x))\,dv=\alpha
\]
的时刻，若未发生则取终时。先只讨论有限个 k。取二幂 $L>2$，使 $c_0 L^2/C_0>e^2$。再取 $\alpha$ 充分小，使 $2C_1(2+\log_2 L)\alpha<1$。当两条路径尚未停止时，任一 $r$ 和 $Lr$ 均在 $[d_*,D_0]$ 的两层都不可能被同一距离函数先后达到。否则取两个时刻之间留在 $[r,Lr]$ 的子段，其右侧 (20) 至多为 $2C_1(2+\log_2 L)\alpha$，左侧由 (4) 至少为 2。特别取固定大常数 $B$，有
\[
 \begin{gathered}
 d_*\le r\le D_0/(BL),\quad
 |\Phi_v(x)-\Phi_v(y)|\le Br,\quad v\le\min(\tau_x,\tau_y)\\
                 \Longrightarrow\quad |x-y|\le LBr .             \tag{21}
 \end{gathered}
\]
这也涵盖起初分离远超 $D_0$ 的两点，因为进入小球前必先穿过 $LBr$。

### 6.3　对所有首次超支者作一次覆盖

以下估计的常数与首末分辨率无关。把 $E_r$ 两项依次记为 $E_r^1,E_r^2$。

* 对 $E_r^1$，用时空占用和几何级数，$\sum_{r\le D_0}\|E_r^1\|_1$ 至多为 (9) 对 $R=D_0$ 的常倍。故全部这类项沿路径的积分和超过 $\alpha/6$ 的标签质量趋零。这里及以下均只计二进 r。
* $G_R$ 中 $r=2^{-j}R<d_*$ 的 $E_r^2$ 部分，全部 $R\ge d_*$ 都可以用 $\sum_{r<d_*}(r/d_*)E_r^2$ 同时控制。其一范数也由 (9) 在 $D_0$ 的右侧控制。$D_0/(BL)<r\le D_0$ 的 $E_r^2$ 只有固定多个尺度，直接相加。分别删掉沿程积分超过 $\alpha/6$ 的标签，损失同样趋零。

余下若 x 超支，必有一尺度 $r_x\in[d_*,D_0/(BL)]$ 使
\[
  \int_{v_0}^{\tau_x}\int_{B_{C r_x}(\Phi_v(x))}
                       e(v,z)\,dz\,dv\ge c_2\alpha r_x^N,\qquad
  e(v,z)=\int_{|z-z'|\le2CD_0}
                \frac{|u(v,z)-u(v,z')|^2}{|z-z'|^{N+1}}\,dz'.      \tag{22}
\]
因为 $E_r^2\le r^{-N}\int_{B_{Cr}} e$ 且 $\sum2^{-j}=2$。固定 $B\ge\max(2C,1)$。从初始球 $B_{LB r_x}(x)$ 取两两不交子族，使五倍球覆盖余下全部超支标签。有限个半径时可直接从大向小贪心。由 (21)，在每一时刻，入选标签中仍未停止者的球 $B_{Cr_x}(\Phi_v(x))$ 也两两不交。若相交，以两半径之大者作 r 就矛盾。故将 (22) 对入选标签求和，左端至多 $\int e$。用初始密度上界和五倍覆盖，全部余下超支标签质量至多 $C\alpha^{-1}\int e$，随 $D_0\to0$ 一致趋零。

现在送 $m\to\infty$，对“超过 $\alpha$”的事件可用递增极限。再送 $k_0\to\infty$，左端事件递减，且对任意充分小的有理 $\alpha$ 均可作。得 (18)。这里关键在所有路径同时按**首次**超支停止。如果只在终时选坏尺度，不同大小球的中心在中途未必还能用 (21) 分离。

### 6.4　恢复等距微分

按 (18) 和 Egorov，在可数块上使 (18) 一致成立。对每块，取 $D_0$ 小使上节的 $\alpha$ 条件对所有尺度均满足，不再停止。将块分成直径小于 $D_0/(2L)$ 的小块。由双向穿层禁止，所有成对距离的比值位于 $[1/L,L]$。再由 (20)，仅用 $2+2\log_2 L$ 个尺度，得在该块上
\[
 \sup_{v\in I}\left|\log\frac{Q(v,\Phi_v(x),\Phi_v(y))}
                              {Q(v_0,x,y)}\right|\to0
                                 \qquad (|x-y|\to0).             \tag{23}
\]
在 $q(v,\cdot)$ 的任一 Lebesgue 点 a，
\[
             Q(v,a,a+h)=h^t q(v,a)h+o(|h|^2).
\]
这由 (2) 的绝对核控制成立。两个端核在半径 $\varepsilon |h|$ 的同心小球内只付 $O(\varepsilon |h|^2)$，其余核由 $C_{\varepsilon,\delta}|h|^{2-N}$ 控制，先取 $|h|\to0$ 再取 $\varepsilon\downarrow0$。$q$ 连续时此展开在内紧盒上一致。对固定 v，双 Lipschitz 的逆把末端的角零测集拉回为零测集。在块的密度点和 Lipschitz 延拓的微分点以 (23) 比较任一方向的割线即得 (19)。∎

## 7　从正深度真空光面到 (15)，去掉膨胀对数矩及图上度量导数界

以下是独立的上游。取 §5 的同一个原光滑图卡，$t<f$ 光滑真空，度量连续、非退化、体 $W^{1,2}$ 至顶。取正内的一列 Lipschitz 图 $t=f_j(z)<f(z)$，锥常数统一，局部一致趋顶，几乎处处为零面。对它们用下标 j 读取 §5 的符号，另记 $E_{j,i}=\partial_i+p_{j,i}\partial_t$。要求 $p_j=D f_j\in BV_{\rm loc}$，但不要求其 BV 范数一致。物理内真实半凹或半凸前沿满足此条件。用 [R10-Q (26)(27)](../OP56-025-GPT标准轮-20261227/R10-Q.md) 定义张量测度
\[
\begin{split}
 (\mathcal B_j)_{ik}={}&D_i p_{j,k}
 -\tfrac12\big(
    D_i\hat g_{j,\alpha\beta}E_{j,k}^\alpha A_j^\beta+
    D_k\hat g_{j,\alpha\beta}E_{j,i}^\alpha A_j^\beta\\
 &\hspace{33mm}-
    A_j^l D_l\hat g_{j,\alpha\beta}E_{j,i}^\alpha E_{j,k}^\beta\big),
 \qquad \sigma_j=\operatorname{div}X_j .                           \tag{24}
\end{split}
\]
每张固定图上 $\hat g_j$ 局部 Lipschitz，式中度量导数项都按体积读。正则点正好是实际二基形；奇异部分就是 $(D^2 f_j)^s$。不在图上定义任何未给的一阶法导迹。

**定理 4。** 若 $|\sigma_j|\to0$ 局部按总质量，则顶几乎处处为零面，$\operatorname{div}X=0$，且有依 j 的光滑帽 $0\le w_j\le1$ 使在每个固定内盘
\[
    w_j\to1\quad\text{强 }H^{1/2},\qquad
     w_j^2\mathcal B_j\longrightarrow
                 \tfrac12\mathcal L_{A^{\rm sp}}M
                    \quad\text{于分布}.                          \tag{25}
\]
帽可依所用内盘重选。还可要求它在任一预先指定的紧集 $Z_j$ 上为零，只要存在正测度 $\lambda_j$，$\|\lambda_j\|\to0$，且在 $Z_j$ 上处处有
\[
        \int |x-y|^{-2}d\lambda_j(y)\ \ge 1.                        \tag{26}
\]
特别，若 $|\mathcal B_j|(U'\setminus Z_j)\to0$ 对每个内盘 $U'$ 成立，则 (15) 的 $K=0$ 及 §§5–6 的结论全都成立。若在所用区域外仅有一致可积的形变密度，弱 $L^1$ 极限也按 (25) 读出。$Z_j=\varnothing$ 可直接使用。对于半凹或半凸图，$(D^2f_j)^s$ 一侧定号，故 $|(\mathcal B_j)^s|\le C|\sigma_j^s|$ 由空间块椭圆性给出，无需另加割支的二基形估计。

**关于 (26)。** 例如有限个小球覆盖且半径平方和趋零，可在球心放置半径平方的质量。还允许某些二维面积不小的薄集，因为用的是势而非二维覆盖量。这里并未假定任一小体积坏集均能如此处理。

### 7.1　先验只取真空物理内侧

写 $a_j=J_j(\hat g_j^{ik})$，$d_j=J_j(\hat g_j^{it})$，此处 $d_j$ 是三维列向量。$X_j=a_j p_j-d_j$。$\hat g_j\to\hat g$ 一致且强半阶。后者由一致 Lipschitz 图的体 $H^1$ 迹定理，先对光滑逼近使用一致收敛与一致 $H^1$ 界的插值，如 [R10-Q §8](../OP56-025-GPT标准轮-20261227/R10-Q.md)。用 $\chi(f_j-f)$ 测 $\operatorname{div}X_j$，再用 $p_j\rightharpoonup^*p$，给 $p_j\to p$ 强 $L^2$，故顶零模且无散，$p\in H^{1/2}$ 由 §5。

在略大的内盘限制 $\mu_j=|\sigma_j|+C_*\lambda_j$，若需 $\lambda_j$ 可在全盘外保留其质量。取固定足够大 $C_*$。以下 $\rho_{j,\epsilon}=\beta(z_{j,\epsilon})$，
\[
  z_{j,\epsilon}=(|\cdot|^2+\epsilon^2)^{-1}*\mu_j,\quad
    0\le\beta\le1,\quad \beta|_{[0,1]}=1,\quad
             \beta|_{[2,\infty)}=0
\]
且 $\beta$ 光滑非增。按 [主攻 R14-G 引理 7、(65)](../OP56-025-GPT标准轮-20261227/R14-G.md)，在预留余量的内盘有
\[
\begin{split}
 &\iint_{|h|<r_0}\rho_{j,\epsilon}(x)
      \frac{|p_j(x+h)-p_j(x)|^2}{(|h|+\epsilon)^4}\,dh\,dx\le C,\\
 &\|\rho_{j,\epsilon}-1\|_{H^{1/2}}^2\le C\|\mu_j\|.              \tag{27}
\end{split}
\]
第一式也可使用任一固定倍扩大了截断阈值的 $\beta$。这里引理 7 只需给定固定阈值，对阈值的依赖无需一致。核对两处适用性如下。

1. 每张图下都在真空侧，相关的固定内柱高度可统一，下方体一阶平方预算、迹半阶、锥界、椭圆性有公共常数。该引理及 [R14-J (12)–(18)](../OP56-025-GPT标准轮-20261227/R14-J.md) 的核查所用即这些量。特别常数不含单图上的 $\|D\hat g_j\|_2$。可先按小线性归一图盘有限覆盖，保持时间方向与底空间不混合，使空间逆块接近标量阵。
2. 该引理的带符号势 $v_\epsilon$ 仍针对 $\sigma_j$，正势 $z_{j,\epsilon}$ 可由任意支配 $|\sigma_j|$ 的有界质量正测度给出。因为其 (62) 用正势有效环见证，其 (63)(64) 中只把外层 $d|\sigma_j|$ 换大至 $d\mu_j$，主奇核仍逐环减常。若 $\lambda_j$ 有外盘质量，正势的远场误差一致光滑有界。第二式的齐次部分正是该稿 (65)，局部平方项由 $0\le1-\rho\le\min(1,z)$ 与局部核一范数给出。

### 7.2　平方帽的导数与最高频

取正光滑角概率核 $\eta_\epsilon$，支于半径 $\epsilon$ 的三维球，令 $w=\eta_\epsilon*\rho_{j,\epsilon}$。在 $w(x)>0$ 处有 $z_{j,\epsilon}(x)\le C_0$，因为距 $\epsilon$ 内的两个输出点所用势核逐点可比。因此 (27) 可以把首式中的权换成 $w$。又
\[
   \|1-w\|_{H^{1/2}}+\sqrt\epsilon\|Dw\|_2
                                  \le C\sqrt{\|\mu_j\|}             \tag{28}
\]
由 (27) 及平滑乘子。$C_*$ 取到比 $2 C_0$ 大，若有 (26)，对每个固定 j，充分小 $\epsilon$ 即使 $w=0$ 在整个 $Z_j$ 上。事实上 $z_{j,\epsilon}$ 单调增，严格超阈开集覆盖该紧集。

记
\[
       \|u\|_\epsilon^2=\int(1+\min\{|\xi|,\epsilon^{-1}\})
                                                |\widehat u(\xi)|^2d\xi .
\]
作固定内支截断后，此范数由 $L^2$ 及 (27) 首式的无权截断半阶差商控制，由 Plancherel 或在 $\epsilon$ 和 $|\xi|^{-1}$ 中取较大的球环即知。对每个固定光滑矩阵函数 $P(\hat g_j,p_j)$，只在参数紧集中使用，有
\[
                  \|\psi w P(\hat g_j,p_j)\|_\epsilon\le C_{\psi,P}.
                                                                    \tag{29}
\]
把差商按两项乘积拆开，斜率差的系数用 $w^2\le w$ 即可。特别
\[
             \left|\int\psi w p_{j,k}D_i w\right|
                    \le C_\psi\sqrt{\|\mu_j\|}.                   \tag{30}
\]
频率 $|\xi|\le\epsilon^{-1}$ 用 (28)(29) 的半阶对偶，高频用 (29) 的 $L^2$ 尾 $O(\sqrt\epsilon)$ 和 (28) 的全导界。这里平方帽是关键，分部后仍有一个 w 留在 $p_j$ 上。

每张固定图取 $\epsilon_j\downarrow0$ 充分小，使
$\sqrt{\epsilon_j}\|D\hat g_j\|_{L^2(U')}\to0$，并满足 (26) 的删集要求。这只是证明中按图选的平滑尺度，未假定这些图导数对 j 有任何增长控制。取 $w_j=w$。对 (24) 第一项分部，(30) 给出 $w_j^2D p_j\to Dp$ 的分布收敛。其余项均为
\[
             \int D_i\hat g_j\ \psi w_j^2 P(\hat g_j,p_j).
\]
右因子的高频部分在 (29) 下只付 $O(\sqrt{\epsilon_j})$，与所选导数相乘趋零。低频部分在完整半阶范数有界，且因子本身强 $L^2$ 收敛，故低频弱半阶收敛至 $\psi P(\hat g,p)$，左因子强负半阶收敛。逐项取得极限后按 [R10-Q (27) 后的切向恒等式](../OP56-025-GPT标准轮-20261227/R10-Q.md) 识别为 (25)。∎

## 8　可指定最高频。只查积分，不付膨胀乘对数

令 $K_j\to\infty$ 任意。沿用定理 4 假设及固定内盘 $U\Subset U'$。设所用零图局部半凹或半凸，正则点为满测集。沿用 [R10-Q §11.1 的好集截断](../OP56-025-GPT标准轮-20261227/R10-Q.md)。记
\[
  M_j=|\sigma_j|(U'),\quad X_j'=|D\hat g_j|,\qquad
      Z_j'=\int_{U'\cap\{X_j'>K_j^{1/4}\}} X_j'\,dz .
\]
本节不再使用 §7 的紧坏集 $Z_j$。

**推论 5。** 只要 $M_j+Z_j'\to0$，则存在仅依图常数和内缩的 $C_2$，使
\[
  \left\|\tfrac12\mathcal L_{A^{\rm sp}}M\right\|_{\mathcal M(U)}
     \le \liminf_j\int_{U'\cap\{\mathrm{reg},\,|\mathcal B_j|\le C_2 K_j\}}
                            |\mathcal B_j|\,dz .                    \tag{31}
\]
张量范数按同一坐标 Euclidean 范数。这里**删去** [R10-Q (44)](../OP56-025-GPT标准轮-20261227/R10-Q.md) 中 $M_j\log(2+K_j)=O(1)$。代价是需图下真空以用 (27)。支撑在小内盘的单个测试当然也可按右边控制。

**证明。** 简记 $K=K_j$。按 R10-Q (43) 之前及之后的截断，去掉 $\mathcal U_j$，有
\[
       K|\mathcal U_j|\le C(M_j+Z_j'+K^{-1/2})=o(1).
\]
余集上的 $p_j,\hat g_j$ 有共同 $CK$-Lipschitz 界。该结论只用固定图的散度式 $\partial_i(a_j^{ik}p_{j,k}-d_j^i)=\sigma_j$、梯度有界以及 $X_j'$ 的上尾，引用至该稿 §11.1 即止。可逐分量作一致有界 Lipschitz 延拓 $\bar p_j,\bar g_j$，度量在坏集用 Whitney 邻点凸组合使其仍一致趋于 $\hat g$。无需 $\bar p_j$ 仍是梯度，也无需延拓后仍零模。在 (24) 右边直接代入这些延拓量定义 $\overline{\mathcal B}_j$。好集稠密度点的微分相同，坏集上的 $L^1$ 代价 $O(K|\mathcal U_j|)=o(1)$。又
\[
 \|D\bar g_j\|_2^2\le C(K^{1/2}+K Z_j'+K^2|\mathcal U_j|)=o(K),
             \qquad \bar g_j\longrightarrow\hat g\text{ 强半阶}.    \tag{32}
\]
第二式按 R10-Q §11.2，只要对至少一端在坏集的差商积分。原度量强半阶控制，替换量用有界及 $CK$-Lipschitz 每个坏点付 $C K$。

**在原真空图上**取 (27) 的帽，固定 $\epsilon=K^{-1}$。这样 (29) 将 $(\hat g_j,p_j)$ 换成 $(\bar g_j,\bar p_j)$ 后仍成立，因为任一有界、支于 $\mathcal U_j$ 的差在 $\|\cdot\|_\epsilon$ 中至多 $C\sqrt{K|\mathcal U_j|}=o(1)$。故 (30) 对替换量也成立。(32) 又正好是最高频余项所需。重复定理 4 最后一段，得
$w_j^2\overline{\mathcal B}_j\to\frac12\mathcal L_{A^{\rm sp}}M$ 于分布。由于在好集 $|\overline{\mathcal B}_j|\le C_2K$，取测试上确界给 (31)。∎

## 9　无负膨胀源要求的点源版，阈值 $\exp(c/r^4)$

取固定开底盘所有 $P_x$ 都等于同一个 $P$，且 $P$ 有一点的有限点时距。按 [R15-F 续 §§10–13](../OP56-025-GPT标准轮-20261227/R15-F-续.md) 取 $d(c(-u),P)=u$ 的极大自由落体，不要求 $I^-(c)=P$。取 $u\in(r/2,r)$。在 $P$ 内取 $c(-u)$ 的实际首达图，$k$ 按 $-g(k,\dot c)=1$ 归一，写 $e=-g(k,\partial_t)$。这与 $dt(k)$ 一致可比，以下体积分在对应的内图首达层 $\mathcal T_r$，固定略大底盘仍在共同过去开盘中。首割按真实光面读。用 $Y=C|\partial g|$ 表原图的一阶量，C 足够大。

**定理 6。** 若顶上 $\mathcal L_{A^{\rm sp}}M$ 在内盘不为零，则存在 $c>0$ 使
\[
 \boxed{\displaystyle
      \frac1{r^2}\int_{\mathcal T_r\cap\{e>\exp(c/r^4)\}}
                         e^2\,dV_g\longrightarrow+\infty .}       \tag{33}
\]
更精确地，令 $K=\exp(16c/r^4)$，则
\[
 \liminf_{r\downarrow0}\ \frac1r
  \left(\int_{\mathcal T_r\cap\{e>\exp(c/r^4)\}} eY\,dV_g
       + K \int_{\mathcal T_r\cap\{e>K^2\}} e\,dV_g\right)>0.       \tag{34}
\]
反向读，若对每个小 $c>0$ 均有一列 (33) 左边有界，则在该盘有 §§5–6 所得的唯一有界占用流及几乎处处等距微分。特别不假设已有 $C^1$ 顶、可用流盒、角 Dini 或对射线全前缀的导数控制。

### 9.1　真实图的整层费用

各竖线的过去为 $P$，故对每个 u，在固定内紧盘处处有实际首达，$f_u<f$ 且图在光滑内区，随 $u\downarrow0$ 一致趋顶。确实 $c(-u)\in P$，从而在每根竖线上严格达到一个内点。严格可达给局部余量，紧性给固定 u 的内余量。逃出物理紧集与固定早于整批源的点排除首达位置在任何固定正深度紧区。真实光锥除源顶点外是局部半凹图，正则无割处满测。若源顶点也在盘内，它的固定小因果凸邻域中就是通常的光滑度量点锥，图 Hessian 由距顶点的倒数乘固定图常数控制，局部可积且无顶点原子。因此仍有 §7 所需的 BV 和奇异部分定号，§8 引用的 [R10-Q 引理 6、§11.1](../OP56-025-GPT标准轮-20261227/R10-Q.md) 只需 BV 与散度，单个顶点可删去。由 R15-F 续 (46)(58)，
\[
            \frac1r\int_{r/2}^r|\sigma_u|(U')\,du\le Cr^2 .       \tag{35}
\]
故 $\operatorname{div}X=0$，顶零模。正则处有
\[
    dz\asymp eD\,d\lambda\,d\xi,\qquad
     dV_g=D\,d\lambda\,d\xi\,du,\qquad
                       |\mathcal B_u|\le C|\chi|/e .
\]
这里 $D$ 是每根点锥线的真实面积，$\chi$ 为仿射形算子；上式第一项按每张波面的竖投影，第二项为实际首达换元，无多重访问计数。

对任意 $K\ge2$，在 $e\le K^2$ 且 $|\mathcal B_u|\le C_2K$ 上，有
\[
 \frac1r\int_{r/2}^r\!\int_{\rm 所计}|\mathcal B_u|\,dz\,du
      \ \le C r^2\sqrt{1+\log K}+ C r^3/K .                       \tag{36}
\]
核查靠近首割的部分。令 $b=\min(\lambda,L-\lambda)$，$\ell=r K^{-4}$。$b<\ell$ 时直接用 $\mathcal B_u$ 的截断和 $e$ 的上界，得
$C K^3\ell r^{-1}\int D_*\,du\,d\xi\le C r^3/K$。$b\ge\ell$ 时 $e$ 正好消去，由 R15-F 续 (53) 的 $\int b|\chi|^2D\le C D_*$，得每根线至多 $C D_*\sqrt{\log_+(L/\ell)}$。再用 $L D_*\le3\int D$ 和该稿 (46) 得 (36)。这一版使用的是形变截断的**一次积分**，超小仿射端段也已付费。

### 9.2　只在一个超高频尾上测量

若 (34) 失败，沿一列其非负括号除 r 趋零。对 (31) 的 $Z_u'$ 先用 $X_u'\le Y(f_u,z)$ 与 coarea，
\[
 \frac1r\int_{r/2}^r Z'_u\,du
  \le \frac Cr\left(K^{-1/8}\int_{\mathcal T_r}Y^2dV_g+
         \int_{\mathcal T_r\cap\{e>\exp(c/r^4)\}}eY\,dV_g\right)
                      =o(1).                                     \tag{37}
\]
第一项用 $Y>K^{1/4}$ 且 $e\le\sqrt Y$，其余 $e>K^{1/8}$。在 (36) 之外 $e>K^2$ 的截断形变一次积分按 $C K r^{-1}\int_{e>K^2}e\,dV_g=o(1)$。故由 (35)–(37) 可选 $u_j$ 使 $M_j+Z_j'\to0$，且 (31) 右端至多 $C_3\sqrt c$，$C_3$ 不依赖小 c。选局部归一测试使顶形变配对绝对值为固定正数，取 c 充分小，与 (31) 矛盾。证明 (34)。

若 (33) 失败，沿一列其左边有界。由 Cauchy 与 $\|Y\|_{L^2(\mathcal T_r)}\to0$，(34) 第一项为 $o(r)$。第二项至多 $K^{-1}\int_{e>K^2}e^2dV_g=O(r^2/K)$，再次矛盾。∎

## 10　真仿射形算子自身须有指数尾部，指数可只按接收处面积计算

这一项不用 $Y$ 或任何图内一阶读取，也不依赖 §8 的 Whitney 截断，只用 §7。保留 §9 的同一开盘和点源。每根光线仅在仍未首割、仍在 P、而且在指定内图 $U'$ 竖线上实际首达的部分 $\mathcal A$ 上取
\[
       d_*(u,\xi)=\sup_{\lambda\in\mathcal A}D(\lambda),\qquad
       a_r=\frac1r\int_{r/2}^r\int d_*(u,\xi)\,d\xi\,du .
\]
空集置零，测度上可取本性上确界。选 $U'$ 有足够余量使顶形变在其内部非零。$0<a_r\le C r^2$，因实际投影覆盖、(46) 及 $d_*\le D_*$。这里 $D_*$ 为整条开段的上确界。

**定理 7。** 若顶有非零分布形变，则某 $c_4,c_5>0$ 使对所有充分小 r，
\[
       \boxed{\displaystyle
      \int_{\mathcal T_r\cap\{|\chi|>\exp(c_4/a_r^2)\}}
                         |\chi|\,dV_g\ge c_5 r .}                 \tag{38}
\]
特别对每个 $p>1$，$\liminf_{r\downarrow0}a_r^2
\log\big(2+\int_{\mathcal T_r}|\chi|^p\,dV_g\big)>0$。$\chi$ 是从实际点源按固有时归一的仿射形算子，含剪切和迹。式 (33)(34) 中的阈值 $1/r^4$ 也可一并换成 $1/a_r^2$，容许调整常数。两种量各自有尾部，不声称两份下界在相同测点同时取得。

**证明。** 设 $\rho=\sqrt D$，则 $\rho''\le0$，$|\chi|^2 D=2(\rho')^2-2\rho\rho''$，$b|\rho'|\le\rho$，其中 $b=\min(\lambda,L-\lambda)$。对任一 $d>0$，
\[
                 \int_{\{D\le d\}} b|\chi|^2D\,d\lambda\le C d .   \tag{39}
\]
因为 $D\le d$ 至多为两段，加上分开 $\rho'$ 正负和 $b$ 转折也只分成固定段数。每段 $\int\rho|\rho'|\le d$，且 $b\rho|\rho'|\le d$，按 R15-F 续 (53) 的分部即得，无需 $\mathcal A$ 本身是连通段。用 $d=d_*$ 即可。

对任意 $K\ge2$，只看 $|\chi|\le K$。靠两端 $b<K^{-2}$ 的贡献每根线至多 $2d_*/K$。其余部分用 (39) 及 $\int_{b\ge K^{-2},\,\mathcal A}D/b\le C d_*\log_+(L K^2)$ 得
\[
\begin{split}
  \frac1r\int_{\mathcal T_r\cap\{|\chi|\le K\}}|\chi|\,dV_g
      &\le C a_r(1+\sqrt{\log K})+C\sqrt{a_r\,r^3}.
\end{split}                                                        \tag{40}
\]
这里 $\int Ld_*\,du\,d\xi\le3\int D\,du\,d\lambda\,d\xi\le C r^4$，对 $\log_+ L\le L$ 用 Cauchy。从 (25) 及 (35) 得
\[
            \liminf_{r\downarrow0}\frac1r
                     \int_{\mathcal T_r}|\chi|\,dV_g>0 .
\]
否则同时选出 $|\sigma_{u_j}|$ 和图上正则形变一次积分都趋零的一列；奇异部分由半凹性和 $|\sigma_{u_j}^s|$ 控制，故 (25) 矛盾。取 $K=\exp(c_4/a_r^2)$ 及充分小 $c_4$，(40) 即给 (38)。高次矩结论还用 $a_r^2|\log r|=o(1)$。对 (36)，有 $e\le K^2,|\mathcal B_u|\le C_2K$ 时 $|\chi|\le C K^3$，因图张量范数与屏幕范数双侧可比。直接换用 (40) 再作 (37)，得所述两式的面积加强。∎

**负膨胀盘源。** 在 [R10-Q 定理 8](../OP56-025-GPT标准轮-20261227/R10-Q.md) 的几何条件下，保留其源盘相位 $u$ 和 $e_t$。由该稿 (19) 的 $\int_{D\le M}|\mathcal B_c|dV\le Cr^2\sqrt{\log(M/c_0)}$，定理 4 同样给
\[
         \int_{\mathcal T_r\cap\{D>\exp(c/r^2)\}}
                          |\mathcal B_c|\,dV\ \ge c' r             \tag{41}
\]
只要顶形变非零。该稿 (36) 已给 $M_j=o(r)$，这里 $M_j$ 沿用 §8 表膨胀测度总量。若在 §9 的证明中使用 $e_t\le K^2,|\mathcal B_u|\le C_2 K$，则 $D\le C K^3$，以该稿 (19) 替代 (36) 即可。故 R10-Q (42) 的 $\exp(c/r)$ 可提高至 $\exp(c_*/r^2)$，其中 $c_*>0$ 可依赖顶的非零形变测试。该结论只用盘源处已有的负膨胀，不与点源的幂次混用。

### 10.1　只有最末的无迹形变能供给 (38)

回到点源，$\widehat\chi$ 表仿射屏幕剪切。记 $\delta_r=\exp(-c_4/a_r^2)$。调整定理 7 的两个正常数可得更强的同点必要条件
\[
  \boxed{\displaystyle
    \int_{\mathcal T_r\cap
        \{\,L-\lambda<\delta_r,\ |\widehat\chi|>1/\delta_r\,\}}
                      |\widehat\chi|\,dV_g \ge c_5 r .}            \tag{42}
\]
这里 $L$ 是**同一根**点锥线在 P 内未首割开段的仿射上端，可能来自离开 P、首割或物理终止。不是顶点的竖深，也不是统一图时。

确实，迹项按 $\int D|\operatorname{tr}\chi|d\lambda=\int|D'|d\lambda\le2D_*$ 只付 $O(r^3)$，而 (40) 在 $\chi$ 换成 $\widehat\chi$ 后逐字成立。故先有剪切版 (38)。在 $b\ge\delta_r,|\widehat\chi|>1/\delta_r$ 上，$|\widehat\chi|\le b|\chi|^2$，由 (39) 只付 $Cr a_r=o(r)$。

余下靠近**发出端**且 $L-\lambda\ge\delta_r,\lambda<\delta_r$ 的部分，分成 $s/2<\lambda\le s$ 的二进小段。每段 $b=\lambda$，且 $D\le\lambda^2\le s^2$。由 (39) 取 $d=s^2$ 和 $\int D/b\le C s^2$，得每根线在此段的 $\int |\chi|D\le C s^2$。相加再积发出参数与整个天球至多 $C r\delta_r^2=o(r)$。故不可由源点正常的锥尖膨胀支付所需尾部。对 $L<2\delta_r$ 的极短整线，靠近两端的部分可以重叠，(42) 不声称还可同时要求 $\lambda\ge\delta_r$。∎

### 10.2　最末剪切不能只落在小容量集

令 $H_{r,u}\subset U'$ 表 (42) 所计的正则点向三维竖线标号的投影。仍可把它缩至另外满足
\[
           |\widehat\chi|>\frac{c_6}{a_r}|\operatorname{tr}\chi|.
\]
事实上 $\int_{\mathcal A}|D'|d\lambda\le2d_*$，由面积单峰和 $\mathcal A\subset\{D\le d_*\}$。因此额外删去的剪切积分至多 $2c_6 r$。

**推论 8。** 常数 $c_4,c_6$ 取充分小。存在固定 $\eta,\nu>0$，对一切充分小 r，至少长 $r/4$ 的发出参数 u 具有如下性质。对**每一个**三维正有限测度 $\zeta$，若 $\|\zeta\|\le\eta$，则
\[
   \int_{\{\,\lambda\in\mathcal A,\ z(\lambda)\in H_{r,u},\
                I_1\zeta(z(\lambda))<1\,\}}
                    |\widehat\chi|D\,d\lambda\,d\xi\ge\nu ,
          \qquad I_1\zeta(z)=\int |z-z'|^{-2}\,d\zeta(z').         \tag{43}
\]
其中 $z(\lambda)$ 依赖 $u,\xi$。这给实际极强剪切区域的三维势容量下界，不能据此宣称其体积有统一下界。

**证明。** 选固定内支测试 $\psi$，模至多一，令 $m=|\langle \tfrac12\mathcal L_{A^{\rm sp}}M,\psi\rangle|>0$。对所有充分小 r、所有满足 $|\sigma_u|(U')\le r$ 的 u，存在共同 $\eta>0$，使任意 $\|\zeta\|\le\eta$ 都有
\[
    \int_{U'\cap\{\mathrm{reg},\,I_1\zeta<1\}}|\mathcal B_u|\,dz
                                                \ge m/2 .
\]
否则取 $r_j\to0,\|\zeta_j\|\to0$ 的反例。在每张固定图上 $\mathcal B_u$ 局部有限，在测试支集与 $\{I_1\zeta_j\ge1\}$ 的交中选紧子集，使被漏掉的形变总质量小于 $1/j$。按定理 4 取帽在此紧子集为零，奇异部分由 $Cr_j$ 支付，(25) 对 $\psi$ 矛盾。换元并用屏幕范数可比，得相应的正下界 $m'>0$，被积量先取 $|\chi|D$。由 (35)，去掉不合格 u 的长度为 $O(r^2)$。再由 (40)、(42) 证明中的各项和刚才的相对迹删量，全部 u 上被删去的 $|\chi|D$（包括将全形变换成剪切的误差）总量至多
$C r(\sqrt{c_4}+c_6+o(1))$。先固定两个足够小的常数，再用 Markov 去掉少于 $r/5$ 长度，留下的各 u 都只删去 $m'/2$ 以下，且不依赖 $\zeta$。这就给 (43)。∎

## 11　收卷与断点

优先看 (43)、(42)、(31)、(25)，再看 (18)(19)。这里取得的是整开盘共同过去且有有限点时距时的二择。若顶的弱形变非零，末仿射段极强剪切必须在许多发出时刻保有固定三维势容量，且 (33) 有超高频二次矩要求。若形变为零，原 Lipschitz 图的有界占用生成路径不可分叉，有保持真实三维密度的可测流，且大集合上双 Lipschitz、几乎处处等距微分。未得任意指定路径也唯一，亦未得全域长度等距。

第一缺口是把 (43) 放到真实光线的光滑初标上，尤其即使 $L-\lambda$ 极小也未得各角方向的共同剩余仿射窗。第二是对仅有可测正质量的共同过去集，$X$ 只在乘示性后无散，(27) 所用全盘实际零图未自动取得。一般类空首点也未排除。未得到原题的泛型证明或非贫乏反例。
