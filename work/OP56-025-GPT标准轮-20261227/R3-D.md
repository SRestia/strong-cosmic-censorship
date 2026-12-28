# OP56-025 第三轮 D 席 · 从整片半阶几何到真空延拓

03:28:12 UTC 接手准备。依据 R3-全局审视，沿用原题全部数据拓扑及正则性量词。整片同步条件只作局部中间命题。主攻计划 03:29:11–04:29:11 UTC，自然时间。依赖候选 R2-L (27)(52) 及 R2-D §5，不预设光线可无焦传播。进展随证明写入本稿。


主攻起 03:29:11 UTC。前段重读 R2-L §§5–7，检验几种通往能量的接口。03:31:54–03:47:32 和 03:48:32–03:53:38 两次较大读数间隔按 S 要求照自然时间计。

## 1. 真空延拓的所需规模

整片同步正则区域取 R2-L 局部时空调和图（时间仍为高斯时间），记 $V=\partial_t+B\cdot\partial$，$K$ 为第二基本形式。已知候选几何输入为
\[
 \int_{B_r} |U|^2\lesssim r^2,\quad U=(K,\partial_x h),
 \qquad \sup_{\rm labels}\int |K|^2dt\lesssim1 .
\]
令 $H$ 表示高频率，低频 $N\le H$。空间环 $U_N$ 的无穷范数粗界为 $\sqrt N$，$h_N$ 为 $N^{-1/2}$。若高阶能量 $E$ 满足 $E'\lesssim (1+\log E)E$，则 Osgood 控制足够；仅得 $E'\lesssim(1+\log^2 E)E$ 仍不够。R2-L (52) 已给正则光面的单对数净蓝移，直接将它用于高阶能量目前有两点错误。第一，波场的每条射线不必位于有定量横向余量的正则光面。第二，即使有每条射线的净蓝移，Egorov 定理的常数可依赖不可控的高阶系数，不能只用主符号来界定全波解的能量。因此本稿处理低场与高阶能量相互作用的正规形。

R2-D §5.6 已给线性 TT 波反例，即使在一条完整零线上，角变换后的横向强迫按每频带归一后平方求和仍可损失整个对数。拟用符号修正将方向变化放入同一套输运方程，避免先取逐频带的绝对值。

## 2. 角损失与尺度

以低频率 $\xi$、高频率 $\zeta$ 为例，$|\xi|\sim N\ll H\sim|\zeta|$。高波有向单位方向 $e$，低波和它的角距 $\theta$，横频 $R=N\theta$，调制 $\lambda=N\theta^2$。在共线附近，TT 消去二阶角小量，R1-D §8.3 给定系数的理由。低组源 $\sqrt N\theta^2$，除以调制后的修正是 $1/\sqrt N$。可在 $\theta<N^{-1/4}$ 直接估原式，每 $N$ 共付常数；其余修正对角度的一阶导数是 $O(1/(\sqrt N\theta))$，直接乘另一低频 $J$ 的方向强迫会给
\[
 \sqrt{J/N}\,\theta^{-1}. \tag{2.1}
\]
当 $J\sim R$ 为 $\theta^{-1/2}$，当 $J\gg N$ 更坏。因此单次符号修正一般不够。三个改进需同时使用。

1. 对 $J\ll R$，让修正随背景度量一起变。三条腿同向时相位和三线性标量在**任意**正定冻结度量上均为二阶零点。角分割用坐标方向，不依赖度量；对共同度量求导不再损角度。三个频率受同一一阶仿射 Hamilton 流作用时，共同方向的变化不应产生 (2.1)。
2. 当 $J$ 接近 $R$，空间平移 $J$ 不足以保证 Taylor 的主要项代表整个交换子。若 $J$ 波的方向与 $e$ 相距 $\phi$，它的调制 $J\phi^2$ 很大时，还可对这一波作一次逆调制。保留调制可比的部分，利用其 $\phi^2$ 因子。
3. 各次修正应按有效传播顺序排列。$J\gg N$ 对较早 $N$ 修正的作用可递归考察，不能把仍带 $\partial_\zeta$ 的 (2.1) 直接当成可容许余项。另有低频二次源在所有 $\theta$ 环每环付常数，必须像 R2-D §5.1 那样利用奇核或额外结构，避免双对数。


## 3. 任意零测地线的单对数乘迭对数候选

以下针对 (52) 的横向余量问题。不要求射线极大或有附近光束；改用固定横频的算子沿线移动。能量端还需 §8 讨论。估计是新推导的候选，尤其多频求和与 §6 的交换子需要独立核对。

### 3.1 结论、图和记号

在整片同步调和图的固定内柱中，取上述逐时球界、$\Theta=\operatorname{tr}_h K$ 有界、$h$ 一致正定，以及 R2-D (5.3) 的 shift 界
\[
 \langle|\partial B|^2\rangle_M^{1/2}\le C (b(t)+\ell_M),\quad
 |B(t,x)-B(t,y)|\le C |x-y|(b(t)+\log(2/|x-y|)),\quad \|b\|_{L^2_t}\le C,
 \quad \ell_M=1+\log(2+M),
\]
$\langle\cdot\rangle_M$ 表示单位质量尺度 $1/M$ 快降空间平均，中心任意，$b\ge1$，$B$ 的零阶值亦可由 $Cb$ 控制。令 $L\ge4$ 为大于图中 $h,K,B$ 的空间 $C^4$ 范数及常数的二进数。以下隐常数不依赖这些高范数。则试证在任意零测地线上，$\omega=dt/ds$（$s$ 仿射），
\[
 |\log(\omega(t_2)/\omega(t_1))|
 \lesssim 1+(t_2-t_1)\ell_L(1+\log\ell_L)+
                 \int_{t_1}^{t_2} b(t)^2dt.                   \tag{3.1}
\]
可安全把右侧历时因子换为 $\int b^2$；两个版本的时间系数都局部可积。这里的 $\log\log$ 仍是 Osgood 范围。

记 $H=h^{-1}$，$P=2K$。空间协动量 $p$，欧氏单位方向 $e=p/|p|$。射线 Hamilton 函数 $B\cdot p+|p|_H$ 给
\[
 X'=B(t,X)+v,\quad v=He/|e|_H,\qquad
 \frac{p'_j}{|p|}=-e\cdot\partial_j B
 -\frac{1}{2|e|_H}(\partial_j H)(e,e)
 =-e\cdot\partial_jB + \tfrac12 |e|_H(\partial_j h)(v,v).
\]
右边投影 $\pi_e=I-e\otimes e$ 给 $e'$，与 $e$ 配对给 $(\log|p|)'$。$\omega/|p|$ 有双侧常数。$\partial B$ 直接由 (5.3) 的尺度 $1/L$ 平均及高范数付 $C(b+\ell_L)$。移到 $X$ 中心，相对坐标仍记 $x$，$\dot{}$ 固定这个 $x$ 微分，$B_*=B(t,X+x)-B(t,X)$。在小球内
\[
 \dot h=P+v\cdot\partial h+G,\quad
 G=-B_*\cdot\partial h-h\partial B-(\partial B)^T h,
\]
\[
 \dot P=v\cdot\partial P+\partial_i(H^{ij}\partial_j h)
              -\partial_i(B_*^iP)+F,\quad
 |F|\lesssim |U|^2+|U||\partial B|,\qquad U=(P,\partial h).
 \tag{3.2}
\]
这是空间调和真空演化式。所有截断均取固定稍大球，外部误差在中心任意次快降，例如对 $x$ 中的 $h$ 减常数再截断，$H$ 可单独截断；(3.2) 的截断导数仅要求球平均界。以下所有空间环尺度和它们的求和均二进，低端有限环并入常数。

### 3.2 投影和两个基础估计

固定 $R$，用 $H^{[R]}=S_R H(0)$ 表示径向低截断（$S_R=\sum_{J\le R}P_J^x$，$P_J^x$ 为空间环），另有近似方向 $e_R$，满足
\[
 |e_R-e|\lesssim R^{-1/2},\qquad
 |\dot e_R|\lesssim \sqrt R +D(t),\quad
 |\dot H^{[R]}|\lesssim \sqrt R +b+\ell_R .                      \tag{3.3}
\]
最后一式由 (3.2) 和半阶模已知。$D$ 将由 §4 构造，$e_R$ 允许在单位球面小邻域内，代入公式时作光滑单位化。以冻结度量和方向取正交坐标 $z,y^1,y^2$，$\partial_z=H^{[R]}e_R/|e_R|_{H^{[R]}}$，$y$ 横轴。分块算子用固定坐标书写，临时正交坐标只用于估计和计算符号。记 $N$ 全频，$R$ 横频，$\theta=R/N$，常数倍允许省略。在
\[
 N^{3/4}\lesssim R\lesssim N
\]
取 $P_N^x$ 乘横频 $\eta$ 的光滑径向环 $P_R^y$，还是用 $H^{[R]},e_R$。以 $\Pi(\xi)$ 表示冻结度量的空间 TT 投影。低场源的第 $NR$ 项是
\[
 T_{NR}h=\tfrac12 |e_R|_{H^{[R]}}\, j_R\cdot\partial\,
            P_N^x P_R^y (\Pi h)_{zz},
 \qquad A_{NR}=T_{NR}\Delta_y^{-1}.                             \tag{3.4}
\]
$j_R=e_R$（径向）或 $\pi_{e_R}$ 的一行（方向，均按原欧氏归一）。符号求导以 $\xi_z/N,\eta/R$ 为变量，$A$ 对所有固定阶导数的界为 $C\theta^\delta/N$，方向情形 $\delta=1$，径向 $\delta=0$。因 $\Pi h$ 横截，其 $zz$ 收缩有 $\theta^2$，方向情形 $j_R\cdot\xi$ 还给 $R$。在原余向量坐标中变动 $H^{[R]}$ 仍保持这些界，因为共线集合固定；变动 $e_R$ 则多付 $1/\theta$。以下称这样的核为矩形核，按符号大小乘单位质量快降权
\[
 w_{NR}=NR^2(1+N|z|+R|y|)^{-m},
\]
$m$ 可取固定充分大。全频环与局部常线性换元均用统一常数。

从原始源到 (3.4)，每个 $N$ 的总误差至多常数。先在中心的真实度量作径向频带的 TT 投影。令 $q=\log\sqrt{\det h}$。空间调和给 $H^{ij}\partial_i h_{jk}=\partial_k q$，标量约束和调和 Ricci 展开给 $\Delta_h q=O(|U|^2+1)$。冻结在中心时二阶方程的误差为 $\partial[(H-H(0))\partial q]$ 加同类二次量，$N$ 环逆一阶核作用于二次量至多常数；零阶核作用于 $(H-H(0))\partial q$ 也至多常数，由半阶模及球均方根 $O(\sqrt N)$。因此对 $\partial h$ 的冻结迹、散度再施任意光滑径向环上零阶乘子，在中心均为 $O(1)$。这正好控制 TT 投影损失。此后先用真实中心方向和度量分横频。$R<N^{3/4}$ 的块由 $\sqrt N\theta^2$ 直接求和（$R<1$ 用固定截断及总 $L^2$）。其余每块改用 (3.4)，由 (3.3) 付 $C\sqrt N\theta/\sqrt R=C\sqrt\theta$，因为横频移动相对至多 $C R^{-1/2}/\theta=o(1)$。这是**先分割后更换**，无需声称变参分割仍是单位分解。

基本估计一是 $\int w_{NR}|U|\lesssim\sqrt N$，$\int w_{NR}|U|^2\lesssim N$。另若 $U_J$ 是 $U$ 的全频 $J$ 环或有限重叠稍宽环，则
\[
 \|U_J\|_\infty\lesssim\sqrt J,\quad
 t_J=R\Big(\int (1+R|x|)^{-m/2}|U_J|^2 dx\Big)^{1/2},\qquad
 \sum_{J\gtrsim R} t_J^2\lesssim 1 .                             \tag{3.5}
\]
近区用 Plancherel，远区用尺度 $1/J$ 核快降及球界。$J h_J,J H_J$ 也适用。基本估计二是固定 $R$ 汇总一对因子时
\[
 \frac1N\int w_{NR}|U_J U_N|
 \lesssim \min\{\sqrt{J/N},t_J t_N\},\qquad R\lesssim J\lesssim N .
 \tag{3.6}
\]
按 $N/J=2^k$ 先和，对每个 $k$ 用 (3.5) 只付常数，另有上界 $C\ell_R 2^{-k/2}$。故所有 $J,N$ 对固定 $R$ 至多付 $C(1+\log\ell_R)$。若 $J\gtrsim N$ 且两因子均为 $U_J$，换成 $1/J$ 则代价 $C (N/J)t_J^2$，求和只付常数。


## 4. 方向的闭合

写 $Q=P-\partial_z h$（随 $R$ 冻结）。有
\[
 \dot Q =\Delta_y h + (v-\partial_z)\cdot\partial Q
 +\partial_i[(H-H^{[R]})^{ij}\partial_j h]+F
 -\partial_i(B_*^iP)-\partial_z G-(\dot{\partial_z})h .          \tag{4.1}
\]
式中 $v-\partial_z$ 是两个空间向量之差。$A=A_{NR}$ 取方向版时
\[
 |\dot{(A Q)}-T_{NR}h|
 \lesssim \sqrt\theta\,(1+b^2)+N^{-c}(b^2+D)
 \tag{4.2}
\]
可同时允许 $C\theta$ 型代价，$c$ 为足够小的正常数。核对如下。$\dot A$ 代价 $\sqrt{R/N}+(\ell_R+b+D)/\sqrt N$，$\dot{\partial_z}$ 同样或更小。速度差 $O(1/\sqrt R)$、$H-H^{[R]}$ 为 $O(R^{-1/2}+\sqrt{|x|})$，将散度落在核后，至多付 $\theta\sqrt{N/R}$。$F$ 的 $w_{NR}$ 平均至多 $C N+C\sqrt N\sqrt{N/R}(b+\ell_R)$，因第二因子在半径 $1/R$ 用 (5.3)。$B_*$ 项（包括 $G$ 内输运项）按原式估为 $C\theta \sqrt N(b+\ell_R)/R$。$G$ 内其余两项可将 $h$ 减去冻结度量，常系数对称梯度被 $\Pi$ 消去。余下贡献至多 $C\theta\sqrt N(b+\ell_R)/R$。上述允许取固定 $c<1/8$。这里不微分 $B$ 的时间。

将大于固定 $N_0$ 的方向修正从高端隐式减掉，具体解
\[
 e_M=e-\sum_{N>\max(M,N_0)}^{L}\ \sum_{R}
                           A_{NR}^{\rm dir}(e_R) Q_R .
 \tag{4.3}
\]
用原坐标中的单位化延拓。每项大小 $C\theta/\sqrt N$，对 $e_R$ 的 Lipschitz 常数为 $C/\sqrt N$。故在序列的一致范数上是压缩，$|e_M-e|\le C/\sqrt M$，解可随时间光滑微分。记 $\mathcal G_M$ 为完整方向力的**低频主项**，即
\[
 \mathcal G_M=-\frac{\pi_e}{2|e|_{H(0)}}\partial [S_M H](0)(e,e)
\]
（低端 $M<N_0$ 的差并入常数），定义 $D(t)=\sup_M|\dot e_M-\mathcal G_M|$。$\mathcal G_M$ 有 $C\sqrt M$ 的界。将 $\mathcal G_L-\mathcal G_M$ 逐全频环换为 (3.4) 时，因 $\partial H=-H(\partial h)H$，把系数冻到中心每环误差 $O(1)$。于是 (4.2)、$\|\partial B\|_\infty\le C(b+\ell_L)$、高于 $L$ 的 $O(1)$ 尾及冻结投影估计给
\[
 D(t)\le C(1+b^2)\ell_L+
 C D(t)\sum_{N>N_0} \ell_N N^{-c}.
\]
选定 $N_0$ 后可吸收，得 $D\le C(1+b^2)\ell_L$。更精确地，(4.2) 中乘 $b^2$ 的损失都可换成 $b$（上面仅线性出现 $b$），且 $\theta$ 或 $\sqrt\theta$ 的无衰减代价仅来自 $|U|^2$、$|\partial H|$ 与速度差，不含 $b$，从而
\[
 D(t)\le C(b+\ell_L).                                             \tag{4.4}
\]
特别在 $e_M$ 代表的横坐标方向 $A$ 上，$e_M$ 引起的余向量 $dz$ 的导数满足
\[
 (\dot {dz})_A=-\tfrac12 \partial_A [S_M H]^{zz}(0)
              +O(1+D).
 \tag{4.5}
\]
此处 $dz=e_M/|e_M|_{H^{[M]}}$ 为临时冻结单位余向量。归一化求导增加的平行项无横分量；把 $e,H(0)$ 换成冻结量造成 $O(M^{-1/2}\sqrt M)$ 的误差，方向投影在横轴上也一样。$M$ 固定小者系数可依赖所选 $N_0$。


## 5. 低度量的辅助时间原函数

以下 $R\le N\le C R^{4/3}$，$\theta=R/N$，$S=N\theta^{3/2}$。省略常数倍并可使 $S$ 取二进量。仅需在 $S\lesssim J\lesssim N$ 的各环及 $J\gtrsim N$ 的中心点处理
$d_J=(P_J^x H)^{zz}$，指标按 $R$ 冻结。构造 $\beta_J$，空间频带与 $J$ 同阶（或稍宽），满足
\[
 \dot\beta_J=d_J+E_J,\qquad
 |E_J|\lesssim
 J^{-3/4}+J^{-1/2}R^{-1/2}\ell_J+
 (b+D) J^{-11/8}\ell_J + b J^{-7/8}.                          \tag{5.1}
\]
估计范围 $|x|\lesssim1/R$，允许额外因子 $(1+R|x|)^C$。对 $J\gg N$ 的中心点，同式可使用。空间导数至二阶各多 $J$ 的代价。并有
\[
 |\partial_z^a \partial_y^b\beta_J|
 \lesssim J^{a+b-3/2}
 \begin{cases}\ell_J,& b=0,\\1,& b\ge1.\end{cases}              \tag{5.2}
\]
下标 $b$ 在 (5.2) 只指横微分次数。$J\gtrsim R$ 时 $J\partial_y\beta_J,\partial_y^2\beta_J$ 满足 (3.5)（常数与 $N,R$ 无关）。$\beta_J$ 只依赖 $J,R$，同一 $R$ 的不同 $N$ 不改变该函数。

**构造。** 对固定的 $R$，用与 (3.4) 相同的冻结 TT 和横轴，以
\[
 \beta_J=-\sum_{m\gtrsim J^{7/8}}
     \Delta_y^{-1}P_J^x P_m^y (\Pi Q_R)_{zz} .
\]
横频 $m$ 到 $CJ$ 为止。其符号连同矩形重缩导数是 $O(J^{-2})$，故 (5.2)；一个横微分多给 $m/J$，消去对数。$m\gtrsim R$ 时，对 $J\partial_y\beta_J$ 与 $\partial_y^2\beta_J$ 在尺度 $1/R$ 加权球上的 $L^2$ 范数用核 $L^1$ 界及 $U_J$ 的稍宽环，$m/J$ 可和。$m<R$ 时用无穷范数，乘 (3.5) 的尺度因子后至多 $C\sqrt{J/R}(R/J)$，在 $J\ge R$ 平方可和。足证。

将 (4.1) 代入，主项得截去小横频的 $-P_J^x(\Pi h)_{zz}$。少去部分至多 $C J^{-1/2}J^{-1/4}$。要换成 $P_J^x H^{zz}$，先按目标点冻结，非线性链式展开用空间半阶模的平方，径向环误差 $O(J^{-1})$。用 §3.2 的径向 TT 估计后再换回 $R$ 冻结架，误差 $O(J^{-1/2}R^{-1/2})$，有权界同样。这一步只估整圈投影差。符号的时间微分付
$C(\sqrt R+D+b+\ell_R)J^{-3/2+1/8}$，其中 $\sqrt R\, J^{-11/8}\lesssim J^{-3/4}$ 因 $R\lesssim J^{5/4}$（$J\ge S$）。同样 $\dot{\partial_z}$ 的代价更小。$v-\partial_z$、$H-H^{[R]}$ 和 $B_*$ 用 (4.1) 的散度形式，每个 $m$ 付
\[
 C J^{-1/2}\left[R^{-1/2}+m^{-1/2}
              +(b+\ell_J+\ell_R)(R^{-1}+m^{-1})\right].
\]
$G$ 的对称梯度仍可扣掉常系数，由 (5.3) 得每环
$C J^{-1}(R^{-1/2}+m^{-1/2})\sqrt{J/m}(b+\ell_J)$。
$F$ 至多 $C J^{-1}+C J^{-1}m^{-1/2}(b+\ell_J)$。$J\lesssim N$ 时 $R\gtrsim J^{3/4}$，各项求和给 (5.1)。对 $J\gg N$ 的中心点，$B_*(0)=0$，上式中的 shift 变化只需 $m^{-1}$；$v,H$ 的 $R^{-1/2}$ 项保留。时间微分中的 $\ell_R$ 并入 $\sqrt R$。空间导数版本可在固定冻结框架中将导数放在输出核（或利用环带性和加权界），中心点 $J\gg N$ 无需空间导数。

**实际需要的差分。** 设 $\mathfrak d_J f(x)$ 为
\[
 \begin{cases}
 f(x)-f(0)-y^A\partial_A f(0),& J\le R,\\
 f(x)-f(0),& J>R .
 \end{cases}
\]
省去对 $z$ 的 Taylor 减项。于是对矩形核的主区域，按 (5.2)
\[
 \sum_{S\le J\le cN}|\mathfrak d_J\beta_J(x)|
 \lesssim R^{-3/2}+S^{-1/2}\ell_N/N .                           \tag{5.3}
\]
确实 $J\le R$ 用 $J^{1/2}/R^2 + J^{-1/2}\ell_J/N$。$J>R$ 对每个横环用 $\min(1,m/R)$，得 $C J^{-3/2}(1+\log(J/R))+C J^{-1/2}\ell_J/N$。中心点额外项 $\sum_{J\ge cN}|\beta_J(0)|\lesssim N^{-3/2}\ell_N$。式中 $c$ 固定足够小；若 $R\gtrsim cN$ 可直接用粗估计，不需本节。第二项与第一项之比至多 $C\theta^{3/4}\ell_N$。这个差分是去掉最小角上额外对数的关键。


## 6. 径向输运的消项

### 6.1 约定与一次原函数

以下用 $\simeq$ 表示沿射线相差可以接受的项。可接受的项包括：

- 绝对值对全部 $N,R$ 的总和不超过 $C b^2\ell_L(1+\log\ell_L)+C D$；
- 一项全时间导数，其原函数的各块绝对值之和一致有界。

因此每 $N$ 付一次 $C b^2$ 可以接受，付 $C b^2\theta^\alpha$（$\alpha>0$）或 $C b^2 N^{-c}$ 也可以。$D$ 需配可和因子。每 $R$ 全部 $N$ 合计付 $C b^2(1+\log\ell_R)$ 可以接受。后续 $C$ 允许依赖固定角截断。把 $R\gtrsim c_0 N$ 的有限个宽角环分开，用 (4.1) 后的同样粗估计即可（$\delta=0$，$\theta$ 有固定下界）。以下 $R<c_0 N$，低频界 $cN$ 取 $R<cN\ll N$，并将稍宽的全频环记为右下角 $N$，在下文选成能覆盖所有 $<cN$ 的平移。仍用 $Q=P-\partial_z h$，另用 $T=P+\partial_z h$（与带双下标的 $T_{NR}$ 不同）。

此处取径向的 $A=A_{NR}$。$\sum |A Q|\lesssim\sum_N \ell_N/\sqrt N<\infty$。由 (4.1)
\[
 -T_{NR} h\simeq \dot A Q+
 A[(v-\partial_z)\cdot\partial Q]+
 A\partial_i[(H-H^{[R]})^{ij}\partial_j h]+AF .                 \tag{6.1}
\]
其中 $-(\dot{\partial_z})h$ 只付 $C\sqrt\theta+C(b+\ell_R+D)/\sqrt N$，所有 shift 项付 $C\sqrt N(b+\ell_R)/R$，可接受。注意每个算子都在中心取值，乘子内各系数按冻结处理。

固定 $R$，$AF$ 对全部 $N$ 的**有符号和**付 $C b^2$。确实 $A$ 在 $N\gg R$ 时有主符号 $i\xi_z^{-1} a(\eta/|\eta|)$ 乘横环及全环截断（常数并入 $a$）。因为 $\Pi$ 的 $zz$ 收缩在横变量二阶消失，除 $|\eta|^2$ 后在固定径向有二阶 Taylor 主项。全环也可换为沿纵轴限制所得的偶截断。差在矩形重缩下各有限阶导数 $O(R/N^2)$。对主符号，纵核是 $k(Nz)$，$|k(w)|\lesssim\min(|w|,|w|^{-m})$，故对任意连续二进区间求和后的核上界
\[
 C R^2(1+R|x|)^{-m}.
\]
余项绝对和同界。由 $F$ 的球积分界即得。这一步需要同一横环上全体 $N$ 使用同一冻结点和方向。公式 (6.1) 余下的项不再依靠这种有符号和。

### 6.2 剩下的主交换子

将 (6.1) 的空间系数 $H$ 仅保留 $S_{cN}H$。确切地说，频率 $J\gtrsim cN$ 的 $H_J$ 与 $W_j=(\partial h)_j$ 若 $J\gg N$ 则 $j\sim J$，由 $A\partial$ 的矩形核和 (3.6) 后一句，可全部接受。$J\sim N$ 时 $j\lesssim N$，$j\ge R$ 用 (3.6)，$j<R$ 的无穷范数估计共付 $C\sqrt\theta$。于是低系数内可用 $h_N$ 的稍宽环。凡散度落在低系数上，$J<R$ 付 $C\sqrt\theta$，$R\le J\le cN$ 仍用 (3.6)。余下二阶导数若有横微分，将一个横微分移到 $A$ 或低系数。移到 $A$ 的代价 $C(R/N)\sqrt{N/R}=C\sqrt\theta$，因为
\[
 |S_{cN}H(x)-H^{[R]}|\lesssim R^{-1/2}(1+R|x|)^{1/2}.
\]
同理 $v-\partial_z$ 的横分量付 $C\sqrt\theta$。令
\[
 d(x)=(S_{cN}H)^{zz}(x)-1,\qquad d_J=(P_J^x H)^{zz}.
\]
有 $v^z-1=\frac12(H^{zz}(0)-1)+O(1/R)$。这是 $H e/|e|_H$ 在冻结 $dz$ 上的 Taylor 展开，$e$ 的一阶改变不影响纵向值。余项付 $C\sqrt N/R$。用 $\partial_z^2 h=\frac12\partial_z(T-Q)$，得到
\[
 -T_{NR}h\simeq \dot A Q+
 \tfrac12 A[d\,\partial_z T_N]
 -\tfrac12 A[(d-H^{zz}(0)+1)\partial_z Q_N].                 \tag{6.2}
\]

核对 $\dot A$ 的角导数。仅横频方向的变化有 $1/\theta$ 损失。在临时正交架内，$\dot\eta_A=-\xi_z(\dot{dz})_A$ 加横向线性项，后者只付通常重缩导数。等价地，固定 $dz$ 的方向时，所有共线集合不动；改变 $dz$ 时，保持 $\eta$ 不动去微分，投影的 $zz$ 收缩仍保留其二阶消失。故除去 $C\sqrt\theta+C(b+D+\ell_R)/(\sqrt N\theta)$ 的可接受项，(4.5) 给
\[
 \dot A Q\simeq \tfrac12\sum_{J\le R}\partial_A d_J(0)\,
                     A[y^A\partial_z Q_N].
\]
这里的傅里叶恒等式是 $A[y^A\partial_z f](0)$ 的有效符号为 $\xi_z\partial_{\eta_A} A$，由对 $\widehat f$ 的分部立即得到。这个 Taylor 项的符号决定后续估计。于是
\[
 -T_{NR}h\simeq
 \tfrac12 A[d\,\partial_z T_N]-
 \tfrac12 A[Z\,\partial_z Q_N],\qquad
 Z=\sum_{J\le cN}\mathfrak d_J d_J-\sum_{J>cN}d_J(0).            \tag{6.3}
\]

### 6.3 两个传播方向的成本

在同一个稍宽全频环（用固定坐标截断，故不随时间微分），有
\[
 \dot Q_N=\Delta_y h_N+\mathcal E_N^-,
 \qquad \dot T_N=2\partial_z T_N+\Delta_y h_N+\mathcal E_N^+,
\]
\[
 |\mathcal E_N^\pm|+N^{-1}|\partial_x\mathcal E_N^\pm|
 \lesssim (1+R|x|)^C
 \left(\frac{N^{3/2}}{\sqrt R}+N(b+\ell_N)+\sqrt N\,D\right).    \tag{6.4}
\]
由 (4.1) 直接对各散度用全频环的核界，此时 $G$ 的对称梯度无需 TT 投影，直接由 (5.3) 的 $B$ 界控制。$\dot{\partial_z}$ 项已计入。

先取 $\frac14 A[d T_N]$ 为 (6.3) 第一项的原函数，大小 $\lesssim 1/\sqrt{RN}$。微分落在 $A$ 上至多付 $C(\sqrt R+b+\ell_R+D)/(\theta\sqrt{RN})$，可求和；落在 $d$ 的冻结指标上付 $C(\sqrt R+b+\ell_R+D)/\sqrt N$。其余 $\dot d$ 来自 $S_{cN}\dot H$，$\dot H=-H\dot h H$ 在球内有 $Cb$ 倍的 (3.5) 界，故 $J\le R$ 付 $Cb\sqrt\theta$，$J>R$ 用 (3.6)。$A[d\mathcal E_N^+]$ 至多付
$C(\sqrt N/R+(b+\ell_N)/\sqrt R+D/\sqrt{NR})$。$A[d\Delta_y h_N]$ 的两个横微分分部，若均落于 $A$ 或仅一个落于 $d$ 分别付 $C\theta^{3/2},C\theta$。均落于 $d$ 时，$J\le R$ 付 $C\theta^{3/2}$，$J>R$ 得 (3.6) 乘 $J/N$。故第一项已可接受。


### 6.4 同一传播方向

取 $S=N\theta^{3/2}$。$Z$ 内 $J<S$ 的部分直接由 Taylor 余项付
\[
 C\sqrt N\sum_{J<S}(\sqrt J/N+J^{3/2}/R^2)
 \lesssim C(\theta^{3/4}+\theta^{1/4}).
\]
其余 $Z$ 取辅助原函数
\[
 Y=\sum_{S\le J\le cN}\mathfrak d_J\beta_J-\sum_{J>cN}\beta_J(0),
 \qquad B_0=R^{-3/2}+S^{-1/2}\ell_N/N .
\]
用 (5.3) 有 $|Y|\lesssim B_0$（省略矩形快降权所允许的多项式因子）。(5.1) 给
\[
 \sqrt N\left|\dot Y-Z_{\ge S}\right|
       \lesssim N^{-c_1}(1+b+D)
 \tag{6.5}
\]
某 $c_1>0$。具体在 $J\le R$ 给各项乘以 $(J/R)^2+J/N$，更高 $J$ 直接绝对和。最坏项有 $\sqrt N R^{-3/4}$、$\sqrt N R^{-1}\ell_N$，均有幂余量。差分中横投影自身的导数产生的额外项至多
\[
 C\sqrt N\,(\sqrt R+b+\ell_R+D)\,S^{-1/2}\ell_N/R ,
\]
仍有幂余量。式 (6.5) 在宽角的空求和情形不必使用。

于是以 $-\frac12 A[Y\partial_z Q_N]$ 为第二项原函数，其大小 $\lesssim\sqrt N B_0$ 可求和。除了 (6.5)，对 $\dot A$、$\dot{\partial_z}$、$\partial_z\mathcal E_N^-$ 的总成本上界
\[
 C B_0\left[
 \sqrt N(\sqrt R+b+\ell_R+D)/\theta+
 N^{3/2}/\sqrt R+N(b+\ell_N)+\sqrt N D\right].
 \tag{6.6}
\]
边界项是 $N^{3/2}/R^2=N^{-1/2}\theta^{-2}$，从 $\theta\gtrsim N^{-1/4}$ 起每 $N$ 可求和至常数。来自 $S^{-1/2}\ell_N/N$ 的附加比例是 $\theta^{3/4}\ell_N$，于是同样可求和（在最小角有幂余量）。其余有 $b,D$ 等的项全带 $N$ 的负幂。若在 (5.3) 中先估 $\beta_J$ 的无穷范数再作差，这里的边界项会多一个不可接受的对数。

最后 $A[Y\Delta_y\partial_z h_N]$ 仍在横向分部。两个微分都落在 $A$ 上给 $C R^2 B_0/\sqrt N$。其中 $R^{-3/2}$ 部分给 $C\sqrt\theta$；**需注意**沿 $z$ 的第二项如果照 $S^{-1/2}\ell_N/N$ 估会给 $\theta^{5/4}\ell_N$，其求和还需处理，见下段。一个落在 $Y$ 时用
$|\partial_y Y|\lesssim R^{-1/2}$（$J\le R$ 用横向二阶、纵向混合一阶，$J\ge R$ 用 (5.2)），付 $C\sqrt\theta$。两个落在 $Y$ 上，$J\le R$ 同样，$J>R$ 用 $\partial_y^2\beta_J$ 的 (3.5) 和 (3.6)。

为处理上述纵向差的对数，先将 $\theta\ge\ell_N^{-2}$ 的环独立考虑。若对这些环沿用粗估计 $\theta^{-1/2}$ 会有损失。更好的做法是改变辅助原函数：$\beta_J$ 的横频下限从 $J^{7/8}$ 升为
\[
 m_{\min}=\max(J^{7/8},c_1 J\theta)
\]
（此处 $c_1$ 为小常数）。(5.2) 的对数可全换成 $C(1+|\log\theta|)$，改造后 $\beta_J$ 依赖于 $N$，但 (3.5) 所用序列可对各个下限同时控制：$m\ge R$ 时按 (5.2) 证明中的绝对和，$m<R$ 同理。新截去的主项为 $C J^{-1/2}\theta^2$，在 (6.5) 允许额外
$C\sqrt{N/R}\theta^2=C\theta^{3/2}$，比目标仍好。此改变亦可对全部角作出。于是 $\theta^{5/4}\ell_N$ 改成 $\theta^{5/4}(1+|\log\theta|)$，可求和。$\beta_J$ 上的所有截断参数恒随 $N,R$ 确定，时间微分不产生新项。

合并 §3–6 得到 (3.1) 的安全版本
\[
 \left|\log\frac{\omega(t_2)}{\omega(t_1)}\right|
 \le C + C\,\ell_L(1+\log\ell_L)\int_{t_1}^{t_2}b(t)^2dt.        \tag{6.7}
\]
该估计没有光面的横向正则余量限制。仍只控制单条射线的净积累；下文需检验能否转到高阶波能量。


## 7. 去掉迭对数与自检

### 7.1 比 (3.6) 更好的矩形估计

(3.6) 丢失了一次一维 Bernstein。对 $R\lesssim J\lesssim N$，因 $U_J$ 的纵频支集在 $[-CJ,CJ]$，
\[
 \int w_{NR}|U_J|^2\lesssim J\,t_J^2.                             \tag{7.1}
\]
确实先在 $z$ 用尺度 $1/J$ 的再生核和 Cauchy，把左侧纵权 $N(1+N|z|)^{-m}$ 变为 $C J(1+J|z|)^{-m/2}$，再将衰减尺度放宽到 $1/R$，即得。权的指数随需要预留。于是 (3.6) 右侧可直接取 $C\sqrt{J/N}\,t_Jt_N$，一切使用 (3.6) 处均仅每 $R$ 付常数。对 $\partial_y^2\beta_J$ 亦可用同一上界序列，因变动横频下限仍保留纵频支集和 (3.5) 的同时控制。对 $\dot H$ 的常数可依赖 $b$。所以 (6.7) 加强为
\[
 \boxed{\quad |\Delta\log\omega|\le C+C\ell_L\int_{t_1}^{t_2} b^2\,dt.\quad}
 \tag{7.2}
\]
还可从 $S_{cN}\dot H$ 中分出含 shift 的项作点态估计：$B_*W$ 给 $C\sqrt N(b+\ell_R)/R$，$h\partial B$ 以近区 $L^2$ 平均给 $C(b+\ell_R)/\sqrt R$，其余 $H P H$ 和 $H v\cdot W H$ 有一致 (3.5)。从而可将 $b$ 与对数分离。以下只用 (7.2)。

### 7.2 截断与记号核对

- 前文“(5.3) 的 shift 界”指 R2-D (5.3)，在本稿 §3.1 重列；本稿 (5.3) 是纵向原函数的差分界。$P$ 表示 $2K$，$P_J^x$ 才是环。$N$ 的稍宽全环在固定坐标中取，所有临时 $z,y$ 坐标都是常线性空间换元；微分时只将它们的变化计入已有的 $\dot A,\dot{\partial_z},\dot d,\dot{\mathfrak d}_J$。即使临时横架在方向球面只能局部选取，所有算子和 $\mathfrak d_J$ 都在绕轴的正交换架下不变。
- (6.7) 证明中 $m_{\min}$ 的 $c_1$ 与 (6.5) 的幂余量 $c_1$ 无关。取 $m_{\min}=\max(J^{7/8},c'J\theta)$ 后，空横频和仅出现在有限低环，允许把这些环直接计入常数。
- (4.2) 使用固定 $N_0$ 以上的方向修正，(6.2) 的横向导数 (4.5) 在 $R<N_0$ 时的误差允许依赖 $N_0$。先选 $N_0$ 保证 (4.3) 收缩，(4.4) 中吸收 $D$ 的系数不含该大常数。
- (7.2) 仍为候选先验结论。其使用高截断的是 $\partial B$ 的点值、高于 $L$ 的外力尾和有限环计数。尚未证明 (7.2) 对真空原题的正测度标签区成立。


## 8. 从全部方向到波场：一个频率截断的半波命题

(7.2) 本身不足以应用 Egorov。以下直接量化证明中的修正原函数。结果覆盖一个低系数范围，更高频率的系数尚待处理。

### 8.1 系数截断与相空间符号

仍在空间调和同步区内。若只作局部算子估计，取固定光滑空间截断后在稍小开集评价。为使全局积分陈述简明，亦可设系数在平坦三维环面上用同一坐标满足 §3.1（周期的只是低场与算子模型；不把原题改成紧空间）。取
\[
 \tfrac23<\alpha<\tfrac8{11},\qquad H_* = |\xi|,\qquad
 \Lambda= H_*^\alpha .
\]
此节 $H=h^{-1}$ 的记号不变，$H_*$ 是高波频率。令 $S_\Lambda$ 对全环用光滑过渡，例如 $\sum_N \chi(N/\Lambda)P_N^x$，$\chi=1$ 于 $[0,1]$，$0$ 于 $[2,\infty)$，故只有有限固定个顶部环作过渡。大 $H_*$ 时令
\[
 p_\Lambda=B_\Lambda\cdot\xi+\sqrt{H_\Lambda(\xi,\xi)},\qquad
 H_\Lambda=S_\Lambda H,\quad B_\Lambda=S_\Lambda B .
\]
暂将 $\Lambda$ 当独立常数，$\mathcal L_\Lambda=\partial_t+\{p_\Lambda,\cdot\}$，Poisson 约定使 $\dot x=\partial_\xi p$。定义实函数 $a_\Lambda(t,x,e)$ 为 §§4–6 对 $\mathcal L_\Lambda\log|\xi|$ 得到的**所有原函数带符号的和**，从固定的充分大 $N_0$ 开始。取法是将 (4.3) 及 (6.1)–(6.3) 的各 $N$ 外层求和乘上述过渡因子；方向 $e_R$ 仍对所有有效横环同时解。$S_R$ 和 $S_{cN}$ 这些内层截断不改，但在 $R$ 接近 $\Lambda$ 时 (4.5) 的 $S_R$ 改为 $S_R S_\Lambda$（也可只对 $R<c_0 N$ 使用 (4.5)，此时 $S_R$ 的支集在纯内区）。辅助函数 (5.1) 的 $J>cN$ 中心点和只到 $2\Lambda$ 并乘过渡因子。$S_{cN}$ 的支集完全在纯内区。

此时轨道速度用 $B_\Lambda(t,X)+v_\Lambda$，(3.2) 的 $B_*$ 改为 $B(t,X+x)-B_\Lambda(t,X)$，在原界中另有 $(b+\ell_\Lambda)/\Lambda$。所有需要它的核尺度至少是 $c/\Lambda$。$v^z-1$ 的纵项中 $H^{zz}(0)$ 改为 $H_\Lambda^{zz}(0)$，(6.3) 中心点尾相应改动。方向的 $\mathcal G_M$ 要用 $S_M S_\Lambda$，低频力最后的 $e,H_\Lambda(0)$ 与真实 $e,H(0)$ 之差最多 $O(\Lambda^{-1/2})$。全过程不要估高于 $\Lambda$ 的外力尾；低场**方程**中高于 $\Lambda$ 的乘积仍保留，已由散度、(3.5) 及固定横环奇核支付。得到
\[
 \mathcal L_\Lambda(\log|\xi|-a_\Lambda)=r_\Lambda,
 \qquad |r_\Lambda|\lesssim b^2\ell_\Lambda .
 \tag{8.1}
\]

为量化，需要以下加权符号估计。写 $Z$ 代表任意一个 $\Lambda^{-1}\partial_x$、$\Lambda^{-1/4}\partial_e$（方向球任一固定局部图的导数），$\partial_c$ 代表独立的 $\partial_{\log\Lambda}$；下面允许在各估计左端再作任意固定有限次 $Z,\partial_c$，其常数依赖次数。
\[
 \begin{array}{rl}
 |r_\Lambda|&\lesssim b^2\ell_\Lambda,\\
 |a_\Lambda|&\lesssim 1,\qquad |\partial_c a_\Lambda|\lesssim\Lambda^{-1/2}\ell_\Lambda,\\
 |\partial_x^i\partial_e^j a_\Lambda|
     &\lesssim \Lambda^{i+j/4-1/2}\ell_\Lambda^{C_{ij}}
               \quad(i\ge1\ \text{或}\ j\ge2),\\
 |\partial_e a_\Lambda|&\lesssim1,\qquad
 |\partial_x a_\Lambda|\lesssim \sqrt\Lambda\,\ell_\Lambda .
 \end{array}                                                     \tag{8.2}
\]
这里 $i,j$ 为导数总阶。$|a_\Lambda|$ 与 $|\partial_e a_\Lambda|$ 的上界可随 $N_0$ 增大而变小。首条**不能**由 (7.2) 单独推得。


### 8.2 验证符号估计

给出 (8.2) 的核估计细节，避免把逐线控制与全波控制混淆。可先指定全部需要的有限个导数，最后选 $N_0$。

1. 每个冻结 $NR$ 核对方向微分至多损 $1/\theta\le C\Lambda^{1/4}$，对冻结度量无损。对 $\beta_J$ 的方向微分至多损 $\min(J^{1/8},C/\theta)$，因为 §6.4 最后已提高横环下限。若方向微分来自横向向量的变化，横导数的符号 $m$ 变为 $J$，亦在此损失内。对核的中心作一次空间平移至多损 $N$（或 $J$）。变动临时架时物理矩形内纵坐标相对变化至多损 $1/\theta$，纯度量变化不动 $dz$ 的方向。所有截断尺度不超过 $C\Lambda$。在 (4.3) 对方向修正每块的 $Z,\partial_c$ 估计仍为 $C\theta/\sqrt N$，这里暂用 $Z e_R=O(\Lambda^{-1/4})$。逐阶隐式微分时最高阶未知量的系数只有原压缩算子的导数。空间微分若落在中心数据或 $H^{[R]}$，则直接求和至多 $C\sqrt\Lambda$（未归一），方向微分 $\partial_e$ 后至多 $C$；$\partial_c$ 首次直接作用只碰到 $N\sim\Lambda$，至多 $C/\sqrt\Lambda$。继续作归一微分，按同一压缩给
\[
 |Z e_R|\lesssim\Lambda^{-1/4},\quad
 |\partial_x e_R|\lesssim\sqrt\Lambda,\quad
 |\partial_e e_R|\lesssim1,\quad
 |\partial_c e_R|\lesssim \Lambda^{-1/2},\quad
 |e_R-e|\lesssim R^{-1/2},
\]
各界仍可再作任意指定次 $Z,\partial_c$。这也验证暂用的输入。中间的角分割可以用平滑的恒等过渡，$S,cN$ 等仅随离散的 $N,R$ 变动。

2. 原函数 $A Q$ 每块 $O(1/\sqrt N)$，$A[d T_N]$ 更小，$A[Y\partial_z Q_N]$ 至多 $C\sqrt N B_0\lesssim N^{-1/2}$（用修订后的对数）。冻结框架不动时，直接对数据作 $i$ 次空间微分成本 $N^i$，对方向作 $j$ 次成本 $\theta^{-j}$。唯一例外为 $Y$ 中 $J>cN$ 的点值，第 $i$ 次的相应成本为
$C\sqrt N\sum_{cN<J\le C\Lambda}J^{i-3/2}(1+|\log\theta|)$；一阶仍为 $O(1+|\log\theta|)$，更高阶先做一次再作归一微分即可。$\partial_c$ 直接作用于这些点值时，代价至多 $C\sqrt N\,\Lambda^{-3/2}(1+|\log\theta|)$。$\partial_c$ 直接作用于 $N$ 顶环的项共 $O(\ell_\Lambda/\sqrt\Lambda)$。隐式 $e_R$ 的变化则用第 1 步及 $\sum_{N,R}1/(\sqrt N\theta)<\infty$。方向一阶后的第二阶直接代价 $\sum_{N,R}N^{-1/2}\theta^{-2}\lesssim\ell_\Lambda$，$e_R$ 自身二阶变化由 (4.3) 的 $C\sum_{N,R}1/(\sqrt N\theta)$ 控制。$\partial_x$ 直接代价 $\sum_{N,R}\sqrt N\lesssim\sqrt\Lambda\,\ell_\Lambda$。证明了 (8.2) 中关于 $a_\Lambda$ 的各式。

3. 核对 $r_\Lambda$。这是将 (4.2)、(6.1)–(6.6) 中**每项展开后的余项**相加。外层归一微分不必与 $\mathcal L_\Lambda$ 交换。先对局部公式 (3.2)、(4.1) 和辅助原函数的沿线时间导数作完代换，再对其右边求导。$B_*$、$H-H^{[R]}$ 的冻结差仍有原权界；中心微分落在未截断的场上时，将中心平移改为落在外层核上，内部非冻结数据在原物理点保持固定。由 $S_\Lambda B$ 的空间梯度界和 (3.3) 有
\[
 \Lambda^{-1}|\partial_x H^{[R]}|\lesssim R^{-1/2},\quad
 \Lambda^{-1}|\partial_x B_\Lambda|+|\partial_c B_\Lambda|
          \lesssim (b+\ell_\Lambda)/\Lambda .
\]
若只需 $O((b+\ell_R)/R)$，后式足够。归一微分后的 $v_\Lambda-\partial_z$ 由第 1 步保留 $O(R^{-1/2})$，纵向 Taylor 余项仍 $O(R^{-1})$。$e_R$ 的方向方程代换后 $\dot e_R-\mathcal G_R$ 仍以同一小系数出现，照 (4.4) 逐阶吸收。$\dot H^{[R]}$ 使用 (3.2) 的卷积式，保留 $C(\sqrt R+b+\ell_R)$。

4. (3.5)、(7.1) 对已在 $\le C\Lambda$ 的因子作归一微分，仍有同样的局部界。超过 $\Lambda$ 的积如 $H_J W_{J'}$ 必须将整对共同平移的导数落在输出核上，不对任一因子单独作 $J/\Lambda$ 的估计。对 $AF$ 的有符号和，重缩微分只要带 $N/\Lambda$ 或 $N/(R\Lambda^{1/4})$ 就按几何级数绝对求和；若无此增长，则仅将角函数或系数微分，纵向奇性不变。$d_J$ 与 $\beta_J$ 的 Taylor 差分保留 $y$ 的二阶抵消：在随动坐标中作变参，将 $\delta y,\delta z$ 变回固定坐标，$|Z z|\lesssim1/N$、$|Z y|\lesssim 1/R$ 于矩形主区域，故 (5.3)、(6.5) 原样成立；对 $Z$ 作用于差分算子中的投影，混合的纵微分由 $J/m$ 的方向损失计付，已由 $m\gtrsim J\theta$ 保证。横向二阶局部平方和同样按第 1 步处理。以上给 $|Z^\gamma\partial_c^k r_\Lambda|\lesssim b^2\ell_\Lambda$。


### 8.3 量化与全频叠加

现在把 $\Lambda=|\xi|^\alpha$ 代回 $p_\Lambda,a_\Lambda$，所得记 $p,a$。低频固定区作任意光滑实延拓，$a$ 可取零（从 $N_0$ 起平滑过渡），$p$ 需要的有限阶空间导数至多 $C b(t)$。$p$ 的时间导数不用于能量。改变 Poisson 括号时多出两项，分别有界于
\[
 C\Lambda^{-1/2}\sqrt\Lambda\,\ell_\Lambda+
 C(\sqrt\Lambda+b+\ell_\Lambda)\Lambda^{-1/2}\ell_\Lambda .
\]
第一项若含 $\partial_c B_\Lambda$ 再付 $C(b+\ell_\Lambda)\ell_\Lambda/\sqrt\Lambda$。这些界对 $Z,\partial_c$ 同样。故 $(\partial_t+\{p,\cdot\})(\log|\xi|-a)=O(b^2\ell_\Lambda)$。

**命题 D3.1（低系数半波演化，候选）。** 取上述周期模型。实 Weyl 量化记 $\operatorname{Op}^w$，令
\[
 \partial_t u+i\operatorname{Op}^w(p)u=f .
\]
给定 $s_0>0$，在 $\int b^2$ 足够小的时间区间，可取 $s(t_1)=s_0$、$s'=-C_{s_0} b^2$，保持 $s(t)\ge s_0/2$，使
\[
 \|u(t)\|_{H^{s(t)}}\lesssim
 \|u(t_1)\|_{H^{s_0}}+
 \int_{t_1}^t\|f(\tau)\|_{H^{s(\tau)}}\,d\tau .                 \tag{8.3}
\]
常数只依赖 §3.1 的几何界、$s_0$ 和所取 $\alpha$，与更细的真空系数范数无关。此处是标量实主符号；对同一主符号的多分量系统及 $H^{s(t)}$ 上算子范数至多 $Cb^2$ 的附加项同样成立。

**证明。** 令
$m_s=\langle\xi\rangle^{2s}\exp(-2s a)$，能量为 $\langle \operatorname{Op}^w(m_s)u,u\rangle$。在 $H_*\sim M$ 上，频带重标为 $\xi/M$；取
\[
 X=\Lambda,\quad Y=\Lambda^{1/4},\quad
 \epsilon=XY/M \asymp M^{5\alpha/4-1}.
\]
空间导数成本 $X$，$\xi/M$ 导数成本 $Y$。这是通常的双尺度 Weyl 演算，$\epsilon\to0$。说明所需版本的依据。对紧频环符号取 $x'=X x,\ \xi'=Y\xi/M$，此时相位的半经典参数是 $\epsilon$。一致有限阶导数界给统一 $L^2$ 算子界（Calderón–Vaillancourt）。合成取带参数的 Weyl 乘积 Taylor 式，三阶余项为所有三次配对导数的同类符号乘积积分；对参数 $0\le t\epsilon\le\epsilon$ 可统一估计，因振荡积分中平移量先按 $\sqrt{t\epsilon}$ 缩放，再对积分变量分部足够次即可用有限阶导数。周期模型可在全空间使用周期系数，再按准动量分解；也可直接用指数基的 Weyl 公式 $\widehat A(k,j)=\widehat a(k-j,(k+j)/2)$。频率比不在固定范围内的输入输出矩阵元，按空间 Fourier 衰减有任意幂小量，因为空间尺度成本 $M^\alpha\ll M$。故在全频率求和时，先在有效环用固定倍加宽使符号等于原符号，任意幂误差可求和，主估计只需有限重叠的 $L^2$ 正交和。取有限但足够多的重缩微分即可，(8.2) 是按此意义使用。

按上述演算与 (8.2)，取 $N_0$ 大可使 $m_s-\langle\xi\rangle^{2s}$ 的算子二次型是 $H^s$ 范数平方的任意小倍数；非主对角尾可从最低非零修正频率取充分大。对
$\partial_s m_s=2(\log\langle\xi\rangle-a)m_s$
同理，故其二次型下界为
$c\sum_M \ell_M M^{2s}\|P_M u\|_2^2-C\|u\|_{H^s}^2$。固定 $s$ 的符号输运式由 (8.1)–(8.2) 给
\[
 (\partial_t+\{p,\cdot\})m_s= O_{X,Y}(M^{2s} b^2\ell_M).
\]
这里以 $\log\langle\xi\rangle$ 替代 $\log|\xi|$ 的差成本为 $O_{X,Y}(M^{-2}(\sqrt\Lambda+b+\ell_\Lambda))$。

最关键的是对易子从 Poisson 首项到量化的误差。二阶项因 Weyl 对称严格相消。对重标的 $p/M$，只要有至少一个空间导数，$i$ 次空间、$j$ 次频率导数成本至多
$C b\,\Lambda^{i-1/2}$（$\ell_\Lambda\lesssim\sqrt\Lambda$），没有空间导数时 $Cb$。这里频率微分按 $\xi/M$，没有 $Y$ 的损失。对 $m_s/M^{2s}$ 用 (8.2)。三阶项中若 $p$ 恰有 $k$ 个空间导数，则余项除去 $M^{2s}$ 后由
\[
 \begin{array}{c|c}
 k& \text{上界（另乘 } C b\,\ell_M^C\text{）}\\\hline
 0 & M^{-2}\Lambda^{5/2}\\
 1\le k\le3 & M^{-2}\Lambda^{k-1/2}\Lambda^{3-k+k/4-1/2}
 \end{array}
\]
控制。最高幂为 $M^{-2}\Lambda^{11/4}$，故 $\alpha<8/11$ 给幂余量。多作固定次 $Z$ 微分仍有同样的界。此处使用第三阶余项的配对结构，粗用 $M\epsilon^3$ 不足。

因此
\[
 \frac{d}{dt}\langle \operatorname{Op}^w(m_{s(t)})u,u\rangle
 \le (C b^2+c s')\sum_M \ell_M M^{2s}\|P_M u\|_2^2+
 C |s'| \|u\|_{H^s}^2+C\|u\|_{H^s}\|f\|_{H^s}.
\]
取 $s'$ 如命题消去第一项，得 (8.3)。$\square$

**覆盖范围。** 这一步不需要射线满足无割性或局部相图为单值。它将真空低场的导数控制放入一个作用于任意波场的能量式。它尚未覆盖 $\Lambda\lesssim J\lesssim H_*$ 的系数作用，尚未覆盖高阶 Bianchi 投影的矩阵项。因而仍不构成真空延续定理。


## 9. 另一端：同量级三波能量的正规形

这里给 §8 未覆盖的一个互补范围。证明中使用 §5 辅助原函数，关键是三个相近频率时可以把三条腿同时平移，把最坏的方向导数改成 Taylor 二阶余量。以下命题只断言能量中的三线性积分，不把未验证的方程化简列作结论。

### 9.1 陈述

令 $M$ 为大二进频率。三个 $u_i$ 是频率在 $cM\le|\xi|\le CM$ 的复值半波，满足
\[
 (\partial_t+B\cdot\partial+i\,\epsilon_i\,p_H(x,D))u_i=f_i,\quad
 p_H=\sqrt{H^{ab}(x)\xi_a\xi_b},\qquad \epsilon_i=\pm1,          \tag{9.1}
\]
这里用左量化，$H=h^{-1}$。假设同一时间
\[
 \|u_i\|_\infty\le C\sqrt M,\quad \|u_i\|_2\le E_M,\qquad
 \|f_i\|_\infty\le C b M,\quad \|f_i\|_2\le C b\sqrt M E_M .       \tag{9.2}
\]
$E_M$ 是逐时数值，没有对它求导。允许张量或向量，各分量相加。与 §8 同一低场条件，$M$ 可任意大。设三线性型
\[
 \mathcal T(t)=\int u_3(x)\,c(H(t,x);D_1/M,D_2/M)
                            [u_1,u_2](x)\,dx .
\]
$c$ 光滑紧支于三频相当的环，第三符号变量约定 $-\xi_1-\xi_2$。若符号在三个有向方向 $\epsilon_i\xi_i/|\xi_i|$ 一致处二阶消失，且对所有冻结的正定度量都如此，则有候选估计
\[
 \mathcal T=\partial_t\mathcal B+\mathcal R,\qquad
 |\mathcal B|\lesssim M^{-1/2}\ell_M E_M^2,\qquad
 |\mathcal R|\lesssim b^2\ell_M E_M^2 .                         \tag{9.3}
\]
从而对常数个相邻频率的能量，只需单对数。常数允许依赖 $c,C$ 所定频率比，随频率比趋于无穷并不一致。共轭因子可先改为相反符号的半波。

### 9.2 角分块与算子规则

在三频之和为零的符号上取
$\Phi=\sum_i\epsilon_i p_H(\xi_i)$。三频相当时，若三个有向方向的最大夹角为 $\theta\ll1$，则 $|\Phi|\asymp M\theta^2$，由三角亏量及均匀椭圆性。对远离共线的闭区用 $|\Phi|\gtrsim M$。用成对角差的平方和作二进切分，宽角并作 $\theta\sim1$。$R=M\theta$。若 $\theta\le M^{-1/4}$ 直接由 $|c|=O(\theta^2)$ 与 (9.2) 估计，所有这一小角区合计 $O(E_M^2)$。其余角环把 $H(t,x)$ 换成 $H^{[R]}=S_R H(t,x)$，代价 $C\sqrt M\,\theta^2/\sqrt R=C\theta^{3/2}$ 乘 $E_M^2$。先取
\[
 q=i\,c(H^{[R]})/\Phi(H^{[R]})
\]
包含角环及全环截断为原函数。横向以 $M\theta$ 重缩后，$q$ 及固定阶导数为 $C/M$，对参数 $H^{[R]}$ 求导不变。这些陈述同样适用于有界多项外乘符号，只须它与其重缩导数均有界。

具体估算方式如下。每环按第一有向方向取宽度 $O(\theta)$ 的固定帽分割，所遇另外两方向在固定倍帽内。写帽中心余向量为 $\nu$。三线性核在 $x_1-x_3,x_2-x_3$ 上各为 §3.2 的矩形型快降核，总大小再乘相应符号界。常数阶多项式矩可由同阶重缩导数支付。两条腿用 $L^2$，第三条用 $L^\infty$；求帽和用两条 $L^2$ 腿的平方正交。若有一条腿带有依赖帽中心的空间变系数，可将这条放在 $L^\infty$，其余两条在输出频率分帽。严谨地，在 $x_3$ 处可先把冻结参数 $H^{[R]}(x_3)$ 和其它光滑参数在固定紧参数域内作 Fourier 展开，系数按任意固定幂衰减，将参数指数乘在 $u_3$ 上。第三条的输出帽是前两条帽之和的反号，故对每个展开项同样能分帽。随 $\nu$ 光滑但与其导数无关的普通多项式张量收缩，可先分离有限个张量分量。若参数内还含 $x_i$ 的函数，先把它在 $x_3$ 的参数中展开，保留该函数与 $u_i$ 的乘积。依赖任一角帽的奇异系数如 $\beta_J$ 只放在单个 $L^\infty$ 腿；只需它对冻结度量参数有相同的估计。若其所在腿为 $x_3$，则两条输入直接正交。上述规则是下文每条腿上输入受频移时仍可使用的原因。

还有一种误差形如
$d(x_i)-d_{\rm low}(x_3)$，其中低截断在 $R$，或者带线性减项。高于 $R$ 的部分可以逐项在对应腿上取范数；低于 $R$ 的差可用核的一阶矩和梯度的无穷范数，二阶差用二阶矩。此时位于连线内点的低频系数频率至多 $C R$，故原始三腿仍在固定倍帽，平移不损正交。对低频系数的光滑函数而非多项式，分离锚点参数后按 Taylor 积分或空间频率尾分解；高于 $2^kR$ 的尾由空间导数以任意固定 $2^{-k m}$ 支付所需的重叠数。所有核的欧氏坐标和冻结正交坐标可换用。帽中心余向量在**原坐标**中固定，故横向频率尺度在改变冻结度量时只受常倍影响。


### 9.3 主相位展开和一阶项消去

下文的大小上界均已除去 $E_M^2$。原函数 $q$ 每个 $\theta$ 大小 $\lesssim 1/\sqrt M$。在积分中同时平移三自变量，以 $B_R(x_3)=S_R B(x_3)$ 为共同速度。对 $q$ 的物质导数付 $C(\sqrt R+b+\ell_R)/\sqrt M$，因为 (3.2) 给同样的冻结参数导数界；体积修正更小。$B(x_i)-B_R(x_3)$ 对输运项的代价至多 $C\sqrt M(b+\ell_R)/R$。对高频 shift 这里用 $B-S_RB$ 的无穷范数和先乘后分帽，对低频差用核矩。$f_i$ 直接付 $Cb$。因另两腿可作 $L^2$ 正交，允许直接用 $f_i$ 的无穷范数。

将 (9.1) 的 $p_H$ 在 $H^{[R]}(x_3)$ 展开。冻结主项给 $-i\Phi q=c$。第三腿转置时，$\xi_3$ 被 $-\xi_1-\xi_2$ 代替，系数转置交换子的代价至多 $C\sqrt{R/M}$。具体是先用尺度 $1/M$ 的稍宽全环乘子转置到 $u_1,u_2$ 一侧，冻结参数的光滑函数可先用 §9.2 的 Fourier 展开，转置后同参数乘法的交换子由核的一阶矩和 $\|\partial H^{[R]}\|_\infty\lesssim\sqrt R$ 给出。二次 Taylor 余项按 $M R^{-1}$ 乘初始原函数大小，代价 $C\sqrt M/R$。要逐腿核对这一估计，可将 $H(x_i)-H^{[R]}(x_3)$ 分为自身 $>R$ 部分和低部一阶差，后者用核矩，其他有界光滑因子在局部值及锚点参数上分别展开。

线性项写为
\[
 \frac{\epsilon_i}{2p_{H^{[R]}}(\xi_i)}
       (H(x_i)-H^{[R]}(x_3))(\xi_i,\xi_i).
\]
其中 $H$ 高于 $c'M$ 的尾直接付常数，$c'$ 取足够小的固定数。对余下的系数可先将全环上的光滑一阶乘子移到系数乘法外侧，代价至多 $C\sqrt M$ 乘原函数大小，因 $\sum_{J\le c'M}\|\partial H_J\|_\infty\lesssim\sqrt M$。这样可以在**输出**帽方向使用 $\epsilon_i \xi_i$ 与 $\nu$ 夹角 $O(\theta)$，用
\[
 \tfrac12 [H(x_i)-H^{[R]}(x_3)]^{zz}\xi_{i,z}
\]
代替，余项 $C\sqrt{M/R}\theta=C\sqrt\theta$。这里的 $z$ 按 $H^{[R]}(x_3),\nu$ 归一化。第三腿同样作转置。冻结符号中的 $\sum\xi_i=0$ 使三条腿的系数都可以减去 $x_3$ 处的相同值，包括 $R<J\le c'M$ 的高部。

对 $J\le R$ 再扣掉 $y_i^A \partial_A H_J^{zz}(x_3)$，其中 $y_i$ 为 $x_i-x_3$ 的横向部分。这些扣掉的线性项本身合计只有 $C\sqrt{R/M}$ 的代价。必须先恢复未按绝对方向分帽的 $q$ 再做这一步。具体地，线性项可先把角帽中心的纵向近似换回原来的全 $p$ 微分（误差 $C\sqrt{R/M}$，因为损失 $1/\theta$ 前有 $O(\theta)$ 的差）。纵向的 Taylor 位移也加回，代价 $C\sqrt{R/M}$。对两条自由腿，分部符号正是
\[
 \sum_{i=1,2}
 \frac{\epsilon_i\,\partial_a H_J(x_3)(\xi_i,\xi_i)}
      {2p_{H^{[R]}}(\xi_i)}
                   \partial_{\xi_{i,a}} q
\]
加上微分落到前系数上的通常阶项。向量场同时作用于两条腿，写成有向余向量 $\epsilon_i\xi_i$ 后是同一个一次齐次光滑向量场。因此在两有向方向相距 $\theta$ 的区域，共同方向的变化只使它们的差变化 $O(\theta)$，所有固定阶重缩导数同样。$q$ 的相位分母、分子及角差截断都只有通常 $1/M$ 的费用。对第三腿的共线结构也成立，因为在共线处 $-\xi_1-\xi_2$ 受同一个齐次场作用，偏离处误差至多 $O(M\theta)$。这证明线性项的界。若逐帽剥掉共同变化的抵消，估计会差 $1/\theta$。

于是从一次原函数留下的、还需处理的项在每个帽中只是 $q$ 乘
\[
 -\tfrac i2\sum_{i=1,2}\xi_{i,z}\sum_{J\le c'M}
           \mathfrak d_{J,i} H_J^{zz},                         \tag{9.4}
\]
其中 $\mathfrak d_{J,i}$ 是在 $x_i,x_3$ 处作 §5 的差分。$\xi_{i,z}$ 可看作直接放在积分核的输出频率上的乘子。再次转置的交换子仍以 $C\sqrt M$ 乘原函数大小支付。$J<S=M\theta^{3/2}$ 直接按 §6.4 第一句估计。


### 9.4 二次原函数

对 (9.4) 取相同的核，换 $\mathfrak d_{J,i}H_J^{zz}$ 为 $\mathfrak d_{J,i}\beta_J$，$S\le J\le c'M$。此处在每帽按 $H^{[R]}(x_3),\nu$ 取 §5 的原函数，横环下限始终用 §6.4 修订的 $\max(J^{7/8},c''J\theta)$。总大小为
\[
 C\sqrt M B_0,\qquad
 B_0=R^{-3/2}+S^{-1/2}(1+|\log\theta|)/M .
\]
在 §9.2 的算子规则下，(5.3) 对 $J\le R$ 照用。$J>R$ 时，$m>R$ 的横频直接分到各自腿上取无穷范数。$m\le R$ 时可对 $x_i-x_3$ 作一阶差，代价 $\min(1,m/R+J/M)$；在 Taylor 线段的内点使用该频率块，虽有纵频率 $J>R$，其横支集仍保持 $O(R)$，且 $J\le c'M$，不改变另外两腿的角正交。这也说明辅助原函数在两端的使用不要求相邻光线或相邻相位。

以 $B_R(x_3)+\partial_z$ 为共同平移速度，三条腿取同一平移。其散度及冻结符号的物质导数代价不超过
$C(\sqrt R+b+\ell_R)\sqrt M B_0$。原函数自身的物质导数由 (6.5) 给出目标项，误差至多 $C b$。这里方向 $\nu$ 不变，$H^{[R]}$ 的导数仍受控。变动锚点空间变量时，$\beta_J$ 在 $x_i$ 的冻结参数也是 $H^{[R]}(x_3)$，$|x_i-x_3|$ 正处于 (5.1) 允许的尺度。

说明对辅助原函数的系数估计使用的正交性。若对冻结度量作 Fourier 展开，不能将 (5.1) 的小误差归因于对任意无关度量的参数导数也有同样小的界。对 (5.1) 中的主项应**先完成冻结代换**：用 (4.1)、(3.2) 的实系数把余项写为 $H(x')-H^{[R]}(x_3)$、$B(x')-B_R(x_3)$、投影误差或二次源的卷积。差项先拆成各场高部及低部一阶差，低部导数按核矩支付。参数展开只作用在剩余的光滑乘子上。若这些差在 $x_i,x_3$ 上随分帽改变，则将对应腿放在 $L^\infty$；连线插值的低频系数只移动 $O(R)$ 的横支集。对于 $J\ge R$ 的 $(6.5)$ 本来就可在 $x_i$ 和 $x_3$ 处分别估算，$J<R$ 的 Taylor 余项由 $J$ 环的输出频率保证。$\partial H^{[R]}$、$(\partial_t+B_R\cdot\partial)H^{[R]}$ 出现在锚点时本身为独立于帽的张量，允许乘在该腿上再分帽。

(9.1) 中 $f_i$ 的成本以及 $B-B_R$ 的成本由
\[
 C\sqrt M B_0\big[b\sqrt M+M(b+\ell_R)/R\big]
\]
控制。$\delta p_H$ 相对于 $H^{[R]}$ 的误差直接付
$C\sqrt M B_0 M/\sqrt R$，边界值是 $M^{3/2}/R^2\lesssim1$。若该误差在不含 $\beta$ 的腿上，将普通张量系数与该腿相乘后分帽，乘子展开在全环上而非角环；若在同一腿则直接用无穷范数。低频差用核矩。

最后考察冻结相位在共同平移后的缺量
$\epsilon_j p_{H^{[R]}}(\xi_j)-\xi_{j,z}$。对不带 $\beta_J$ 的腿，符号是 $O(M\theta^2)$，贡献 $C M^{3/2}\theta^2 B_0\lesssim C$。若锚点参数函数在其上，先把冻结乘子移到参数外，交换误差按 $\sqrt R$ 支付。对带有 $m$ 横环的 $\beta_J$ 的腿，当 $m\le R$ 仍然一样；当 $m>R$，原始输入方向容许与中心相距 $C(\theta+m/M)$，故缺量最多 $C M(\theta+m/M)^2$。符号在该扩大角块的重缩导数满足同样的界，$L^\infty$ 核仍可用。额外贡献至多
\[
 C M^{3/2}\sum_{R<J\le c'M}J^{-3/2}
                    \sum_{R<m\le C J}(m/M)^2\lesssim C .
\]
这避免把已被频移的腿仍当成原始帽内波。所有估计每角环至多 $Cb^2 E_M^2$，原函数大小至多 $C M^{-1/2}E_M^2$，求和得 (9.3)。

**边界。** 本节的证明依赖三条腿均与 $M$ 相当；缩到低高比 $J/M\to0$ 时 (6.6) 的边界值和最后的移帽误差均不再给统一界。若只有 $f_i$ 的 $L^2$ 假设，二次原函数的同腿项还需单独处理，本节未作此弱化。对于实际非线性真空波，这是一个可用的高频模块，尚未把全部 Bianchi 或度量 TT 精确化成 (9.1)–(9.2) 加可接受项。


## 10. 从真空数据取得 (9.1) 的输入

这一步针对整片同步坐标，给 §9 一个实际非线性用途。设空间周期或内区截断如 §8。为免把局部截断尾当成全空间常数，以下先在周期模型计。写 $Z=(P,\partial h,\partial B)$，允许包络
\[
 E_M=\sum_{J\ge c_0 M}\|P_J^x Z\|_2
\]
其中 $c_0>0$ 可按固定全环重叠宽度减小，低端加固定低环。对任意 $s>0$，
$\sum_M M^{2s} E_M^2\lesssim_s\|Z\|_{H^s}^2$。不声称这个包络已由 TT 能量控制，尤其同步规中 $\Theta$ 的高导数未计入 TT。

### 10.1 局部半波化

令 $P_M^x$ 是固定环，$\widetilde P_M$ 为稍宽环，$C=S_M H$，$g_C=C^{-1}$。取左量化
\[
 u_\epsilon=\widetilde P_M\Big(
    \operatorname{Op}(\Pi_C)\,P_M^x P
   -i\epsilon\operatorname{Op}(\Pi_C p_C)\,P_M^x h\Big).
 \tag{10.1}
\]
所有符号使用略宽的全环截断。对 $M$ 充分大有 (9.1)–(9.2)，常数允许依赖所取环。另在输出中心的局部符号意义下，
\[
 P_M^x P=\tfrac12(u_++u_-)+e_1,\qquad
 P_M^x h=\tfrac i2\operatorname{Op}(1/p_C)(u_+-u_-)+M^{-1}e_2,
 \quad
 \|e_i\|_\infty\lesssim1,\quad\|e_i\|_2\lesssim E_M .           \tag{10.2}
\]
左量化在 $M$ 全环内的 $L^2$ 和 $L^\infty$ 界只用符号对频率的有限阶导数，因有统一归一快降核。要交换两个这样的算子，第二个符号的空间梯度有界时，乘积符号误差至多 $C/M$ 乘该梯度界；这是在核中冻结第二符号的均值定理。固定全环截断若嵌套不够宽可先扩大。

**证明半波式。** 全部误差采用两种范数，记为合格若无穷范数 $\lesssim bM$ 且 $L^2$ 范数 $\lesssim b\sqrt M E_M$。由 (3.2) 有
\[
 V P_M^x P=C^{ij}\partial_{ij} P_M^x h+\text{合格项},\quad
 M V P_M^x h=M P_M^x P
       -M\,[g_C\partial B_M+(\partial B_M)^Tg_C]
       +\text{合格项},                                         \tag{10.3}
\]
$V=\partial_t+B\cdot\partial$，$B_M=P_M^x B$。

给出频率核对。$U$ 的低于 $M$ 的一阶量有 $C\sqrt M$ 界，$\|\partial S_M B\|_\infty\lesssim b+\ell_M$，$\|S_M H-H\|_\infty+\|g_C-h\|_\infty\lesssim M^{-1/2}$，$\|S_M B-B\|_\infty\lesssim(b+\ell_M)/M$。乘积一高一低时，小于 $cM$ 的低系数交换到投影外，每次交换损失 $1/M$ 乘上述一阶界。若系数高、另一因子低，则高系数用 $L^2$，低因子取无穷范数。特别 $M B_J$ 的 $L^2$ 受 $P_J^x\partial B$ 的包络控制（$J\gtrsim M$）；$M h_J$ 同理。$H_J$ 有相同的包络估计时需留意逆矩阵的低频相乘尾，下段另作处理。高高到低的乘积不直接将一项估为 $\sqrt J$。若 $U_{hi}$ 为从 $cM$ 起的尾，$\int_{B_{1/M}}|U_{hi}|^2\lesssim M^{-2}$；相同地 $\partial B$ 的尾有 $C b^2 M^{-2}$ 界。故对 $P_M^x(U_{hi} Z_{hi})$，在归一权内 Cauchy 先得 $L^\infty$ 界，再将第二因子的平方对中心积分，正好给合格估计。两项之一为未微分的高尾 $h_{hi}$ 或 $B_{hi}$ 而外部多一个 $M$ 时，先用该高尾的无穷范数 $O(M^{-1/2})$ 或 $O((b+\ell_M)/M)$。涉及两个 shift 时必须避免 $b^2$，(10.3) 中实际上最多一个 shift。

**逆矩阵尾的包络口径。** 为使上述合格估计严格成立，可直接将 $Z$ 扩成
$Z=(P,\partial h,\partial H,\partial B)$，所有后续 $E_M$ 采用此版本。零阶 $H$ 有一致双侧界，所增加的 $H^s$ 平方和由通常光滑复合估计控制。对 $g_C$，由 $\|g_C-h\|_\infty\lesssim M^{-1/2}$ 将偏差乘高 $B_M$ 即可。对 $V H$ 只用低截断的无穷范数而不要求其高频包络。对 $F$ 中含平滑系数的 $U^2$ 等，若两个 $U$ 均低而系数高，应把该系数的一阶导数也列入 $Z$。这些系数都是 $h,H$ 的有限个乘积，直接把多项式展开分低高即可，阈值 $c_0 M$ 按乘积次数固定降低。因此不必假定光滑复合的高频尾严格受同一频率以后的数据控制。

$VC$ 由 (3.2) 为 $O(\sqrt M+b+\ell_M)$。将 (10.3) 代入 (10.1)，用全环乘积误差界，冻结符号恒等式 $p_C^2=C^{ij}\xi_i\xi_j$ 消去二阶主部，$\Pi_C[g_C(i\xi\otimes v)+(i\xi\otimes v)^Tg_C]=0$（按 Lie 导数的分量理解）消去 $B_M$ 的危险项。其交换误差为 $O(\sqrt M)$ 乘 $\partial B_M$，合格。$V$ 与环乘子的输运交换子用
$|B(x)-B(y)|\lesssim |x-y|(b+\log(2/|x-y|))$，与输出核的一阶矩配合也只付 $O(b+\ell_M)$ 乘带限输入。最后将 $p_C$ 换成 $p_H$ 是 $O(\sqrt M)$ 的乘子误差。得到 (9.1)–(9.2)。

**证明 (10.2)。** $h$ 的非 TT 误差见 §3.2；$P$ 的迹由 $\Theta$ 控制，散度由动量约束在冻结点给 $2d\Theta$ 加 $U^2$ 及 $\operatorname{div}[(H-H(x))P]$。全环的逆一阶核作用后俱为 $O(1)$。换成 $C$ 只多 $O(M^{-1/2}\sqrt M)$，对各平滑全环符号同样成立。上面的全环交换子亦只有 $O(1)$ 代价，故有无穷范数界；所列 $L^2$ 界直接由定义及环估计。


### 10.2 实际的 Bel–Robinson 同量级相互作用

实电、磁部记为 $\mathcal E,\mathcal H$。在切片正交架中
\[
 \mathcal E_{ij}=\mathrm{Ric}^h_{ij}+\Theta K_{ij}-K_i{}^aK_{aj},
 \qquad
 \mathcal H_{ij}=\pm\epsilon_i{}^{ab}\nabla_a K_{bj}.
\]
把各个 $M$ 环的 $\mathcal E/M,\mathcal H/M$ 换为左量化的
$-\tfrac1{2M}C^{ab}\partial_{ab} h_M,\ \pm M^{-1}\epsilon(C)\partial K_M$
时，误差在 $L^\infty$ 为 $O(1)$，在 $L^2$ 为 $O(E_M)$。由 (10.3) 的**纯空间**部分即得，高到低处先把 $H\partial^2 h$ 写成散度和 $U^2$，磁部同理。所得全环符号平滑。用 (10.2) 换成 $u_\epsilon$ 后，仍保留相同误差界。若再插入冻结 TT 投影，(10.2) 的证明同样适用。

因此在 Bel–Robinson 能量散度的 $K^{ij} Q_{00ij}$ 中，取三个全环指标相当的部分，三次主项可用 (9.3)，需另乘 $M^2$。核对二阶角消失：在共同有向方向的冻结正交架内，两曲率的电、磁部线性极化由 TT 振幅给出，磁部是电部沿共同轴的九十度转动（整体符号两项相同）。$Q_{00ij}$ 横向块正比于
\[
 \delta_{ij}(|\mathcal E|^2+|\mathcal H|^2)
 -2(\mathcal E_{ia}\mathcal E_{ja}
                     +\mathcal H_{ia}\mathcal H_{ja})
\]
的极化，在横向二平面上为零，故与 TT 的 $K$ 收缩为零。绕共同轴转 $\pi$ 固定中心的所有 TT 振幅并把角扰动反号，故用最小旋转延拓各基底后，一阶角导数亦为零。固定外分量投影到这些基底时微分基底系数只乘已消失的零阶值。此处应把所有环截断作为公共标量因子留在外面；在冻度量下过渡到物理正交架后，非圆形的原环也不影响二阶消失。$x_1,x_2$ 的参数搬到锚点时，半阶模乘全频尺度 $M^{-1/2}$，支付普通光滑全环乘子的误差。含一项 $L^\infty$ 误差的乘积其余两项用 $L^2$。若所有原始环相当而三符号之和因变系数而非零，在写成 §9 的锚点形式后，先用实际的第三环收缩到稍宽的负和频率，余差仍可用全环核与半阶模吸收。

所得只是能量中的**同量级三因子部分**，对该部分有
\[
 \big|\mathcal B_{\rm comp}\big|\lesssim
                   \sum_M M^{3/2}\ell_M E_M^2,\qquad
 \big|\mathcal R_{\rm comp}\big|\lesssim
                   b^2\sum_M M^2\ell_M E_M^2 .                 \tag{10.4}
\]
并未处理变系数自身频率形成的全部低高混合项，以及第 8 节的角权修正作用于这些项时的新交换子。

### 10.3 规中 $\Theta$ 高导数的一个无频率估计

在固定同步标签中可避免把 $\Theta$ 的高阶量当成独立无界输入。以下先在紧无边片上书写。$\nabla$ 指每层空间协变导数，$t_0$ 为内初始时刻。由逐标签 $\int |K|^2\le C$，所有空间度量和体积元沿同一标签彼此一致可比。记
\[
 X(x)^2=\int_{t_0}^t|\nabla K|^2(\tau,x)d\tau,\qquad
 Y(x)^2=\int_{t_0}^t|\nabla^2K|^2(\tau,x)d\tau.
\]
$X^2$ 是标量，故 $|dX^2|\lesssim X Y$，不必比较两个时刻的联络。每层以 $X^2$ 加权作一次分部，再积分时间，得
\[
 \int X^4\,dV_0\lesssim
 \int\!\!\int(X^2|K||\nabla^2K|+|dX^2||K||\nabla K|)
                             \,dV_\tau d\tau
 \lesssim\int X^2Y\,dV_0.
\]
所以 $\|X\|_4^2\lesssim\|Y\|_2$。同一论证配固定标签球截断可给内区版本，另付一阶量的稍大球积分。

由 $\dot\Theta=-|K|^2$ 和 $\dot\Gamma=\nabla K$ 的线性组合，逐标签
\[
 |d\Theta(t)|\lesssim |d\Theta_0|+X,\qquad
 |\nabla^2\Theta(t)|\lesssim
 |\nabla^2\Theta_0|+Y+X^2+|d\Theta_0|X .
\]
故对 $m=1,2$，有
\[
 \|\nabla^m\Theta(t)\|_2^2\lesssim C_{\rm ini}
        +\int_{t_0}^t\|\nabla^m K\|_2^2\,d\tau .                \tag{10.5}
\]
初值常数可依赖平滑内片。特别第二阶乘积 $\int|\nabla K|^2$ 没有产生 $\sup_t\|\nabla K\|_\infty$。


### 10.4 一阶包络与曲率的联系

用空间调和图的统一椭圆性、半阶模和球增长界可得
\[
 \|\partial Z\|_2^2 \lesssim
 1+b^2+\|\mathcal E,\mathcal H\|_2^2+\|d\Theta\|_2^2 .
 \tag{10.6}
\]
确实若 $A=|U|$，对任意 $\varepsilon>0$ 有
$\|A f\|_2\le\varepsilon\|\partial f\|_2+C_\varepsilon\|f\|_2$。
在半径 $r$ 的球上 $\sup_x\int_{B_r}|x-y|^{-1}A(y)^2dy\lesssim r$，由一阶 Riesz 势的平方核和 Schur 检验给支于该球的乘子常数 $C\sqrt r$，再用有界重叠分割。先以 $\mathcal H$ 给 $K$ 的 curl，动量约束给散度，电部给 $h$ 的调和约化 Laplace。在统一小球冻结 $H$ 作一阶 div–curl 和二阶椭圆 $L^2$ 估计。除主部和 $d\Theta$ 外皆 $O(|U|^2)$，用刚证的乘子界吸收。最后 $\partial^2 B$ 由 R2-L (30) 前的椭圆式给出，其低阶界用 $b$。故 (10.5) 和 Gronwall 推出
\[
 \sum_M M^2 E_M^2\lesssim C_{\rm ini}+b(t)^2+
        \|\mathcal E(t),\mathcal H(t)\|_2^2+
        \int_{t_0}^t \|\mathcal E,\mathcal H\|_2^2\,d\tau .     \tag{10.7}
\]
这里用到的 $K$ 椭圆式不含 $b$，故不必额外积分 $b$ 的高次幂。这也说明把 $E_M$ 选为完整 $Z$ 的包络在未加对数的一阶层上是可行的。不能用 (10.7) 直接吸收 (10.4) 的带对数和，带变阶权时还需类似 (10.5) 的分数阶版本；若直接平方相乘得到 $b^4$ 也须另估。

## 11. 中间频率的实质缺口与方向

在波频 $H_*=|\zeta|$ 与系数频率 $J$ 的关系上，§8 处理 $J\lesssim H_*^\alpha$ 的实标量主相位，§9–10 给 $J\sim H_*$ 的原始三线性能量项。真正困难的是
$H_*^\alpha\ll J\ll H_*$。不能以有穷频率比代替一致常数。考察对能量权作修正的三次项，$J$ 波与高腿的角距 $\phi$，大小 $J^{-1/2}$。高腿的另一频率 $K$ 的主相位大小约 $H_*/\sqrt K$，两高腿对易后仍可能付
\[
 \frac{H_*}{\sqrt{JK}}\min\left(1,\frac{K}{H_*\phi}\right) .
\]
特别 $K\gg J$ 时不是统一可和，§9 的两条相当高腿同时 Taylor 论证未给这里所需的角导数界。

一个有用的尺度交叠是 $\alpha>2/3$。若能在高腿本身而非能量上用 Hermitian 生成元 $A_J$ 做酉变换，主相位除去 $J\phi^2$ 调制且用 TT 的 $\phi^2$，其算子量级
$H_*/J^{3/2}$ 在 $J\ge H_*^\alpha$ 的总和小于 $H_*^{-\varepsilon}$（允许有限对数损失）。应尝试从高往低依次消去。若每次余下 Hermitian 主项量级 $H_*/J$，在同一底层能量权的交换子中还可争取 $J/H_*$；此前高端变换对余项的影响也可能受小量控制。难点是构造这样的生成元使交换子在最窄允许角 $\phi=J^{-1/4}$ 仍满足要求。常规符号乘积中的角平移因子 $J/(H_*\phi)$ 在 $J>H_*^{4/5}$ 甚至不小，需要保留精确的两高模之差和精确的角投影，不能只用 Taylor 主项。


## 12. 分数阶改进：带一阶以上权时的 $\Theta$ 闭合

进一步可得 (10.5) 在 $1+\sigma$ 阶的版本，$0<\sigma<1/2$。这一节仅用同步标签的双 Lipschitz 比较、逐标签 $K$ 的时间平方积分界、各层空间调和图里的 $\partial h$ 球界，不用高频消项。用 $x$ 表示固定标签，$u_t(x)$ 表示调和图位置，假设二者在同一个内球上一致双 Lipschitz。若有边缘，右边取稍大的标签球。记 $D$ 表示片上协变导数，$[T]_{\sigma,t}$ 指在第 $t$ 层调和**分量**的 Gagliardo 半范数，不同层不需要识别同一分量。则
\[
 \|d\Theta(t)\|_{H^\sigma_t}^2\lesssim
 C_{\rm ini}+\int_{t_0}^t\|D K(\tau)\|_{H^\sigma_\tau}^2d\tau .     \tag{12.1}
\]
下标 $t$ 只标出使用哪张空间图，不是时间的分数阶导数。常数在 $\sigma$ 的紧内子区间统一。

### 12.1 沿标签的 Hilbert 空间型插值

令 $X(x)$ 同 §10.3，$T_\tau(x)$ 为 $D K$ 的调和分量，记
\[
 Y_\sigma(x)^2=
 \int_{t_0}^t\int \frac{|T_\tau(x)-T_\tau(y)|^2}
                         {|x-y|^{3+2\sigma}}\,dy\,d\tau .
\]
有
\[
 \int X^{2+2\sigma}\lesssim C+\int Y_\sigma^2.                   \tag{12.2}
\]
为证，在某层调和坐标中以尺度 $r$ 的光滑单位质量核平均。$D K$ 的中心值减平均值取时间 $L^2$ 后至多 $C r^\sigma Y_\sigma(x)$，由 Cauchy 与距离可比。平均中的普通导数分部后至多 $C/r$，因为所有这些移动图上的球都包含在**同一个**半径 $Cr$ 的标签球内，故
\[
 \int_{t_0}^t\fint_{B_r(u_\tau(x))}|K|^2\,d u\,d\tau\le C.
\]
平均中的联络项同样由每层 $\fint_{B_r}|\Gamma|^2\lesssim 1/r$ 和 Cauchy 控到 $C/\sqrt r$。故 $X\lesssim r^\sigma Y_\sigma+1/r$。取 $r$ 为 $Y_\sigma^{-1/(1+\sigma)}$ 与固定内余量的较小者即证。这一平均论证避免了把某个随时间移动的单标签视作逐线预算适用的标签。

### 12.2 固定路径的平行差

对相近标签 $x,y$，记 $r=|x-y|$，$\gamma$ 为两者之间的标签直线段。$P_\tau(x,y)$ 表示用第 $\tau$ 层的空间联络沿 $\gamma$ 从 $y$ 到 $x$ 的平行搬运，在各阶张量上都用同一记号。写
$\delta_\tau T=T(x)-P_\tau T(y)$。
对任意固定阶张量，
\[
 \iint_{r<r_0}
  \frac{|\delta_\tau T|^2}{r^{3+2\sigma}}\,dxdy
 \quad\text{与}\quad [T]_{\sigma,\tau}^2
\]
互相控制至常倍数和 $C\|T\|_2^2$。事实上在调和分量中搬运与直接识别的差不超过
$C r\int_0^1|\Gamma_\tau(u_\tau(x+s(y-x)))|ds$。固定 $x$，在 $|y-x|\le R$ 对该差取均方根。Minkowski、双 Lipschitz 性和空间球界给上界
$C R\int_0^1(sR)^{-1/2}ds\lesssim\sqrt R$。
乘 $T(x)$ 后在各距离环的平方代价为 $C R^{1-2\sigma}\|T\|_2^2$，可求和。乘 $T(y)$ 交换二端即可。路径按固定标签取，故在固定标签分量中可微分，$\partial_\tau\Gamma$ 是 $D K$ 的线性缩并，由平行搬运微分方程的变参数公式
\[
 \int_{t_0}^t|\partial_\tau P_\tau(x,y)|\,d\tau
       \lesssim r \int_0^1 X(x+s(y-x))\,ds=:r A(x,y).
\]
成段的搬运矩阵有统一常数，故不需要控制联络本身的时间导数在任何空间无穷范数内。沿 $\gamma$ 先积分再用时间 Minkowski，还得
$\|\delta_\tau K\|_{L^2_\tau}\lesssim \min(1,r A)$，常数上界由两端逐线预算。

### 12.3 乘积的求和

$d\Theta$ 在固定标签中满足 $\partial_t d\Theta=-2K\cdot D K$。平行差分、沿时间积分，利用平行搬运保持内积和 $\sup_\tau|d\Theta(\tau,x)|\lesssim C_{\rm ini}+X(x)$，得
\[
 |\delta_t d\Theta|\lesssim
 |\delta_{t_0} d\Theta|+
 \|\delta_\tau D K\|_{L^2_\tau}+
 (C_{\rm ini}+X(x)+X(y))\,\min(1,r A).
\]
当 $r A\ge1$，最后一项只需用直接的两端估计。前两项可按 §12.2 计入右边。余项固定 $x$，在 $|y-x|\le R$ 对 $\min(1,r A)^2$ 作平均。按原样对 $A^2$ 用 Jensen 后，取 $s$ 积分，各个平均球都被标签空间中 $X^2$ 的 Hardy–Littlewood 极大函数 $\mathcal M(X^2)(x)$ 控制，故平均至多
$C\min(1,R^2\mathcal M(X^2)(x))$。乘 $R^{-2\sigma}$ 作二进和至多 $C\mathcal M(X^2)(x)^\sigma$。交换端点及 Hölder，余项总成本
\[
 \lesssim\int (C_{\rm ini}+X^2)\,\mathcal M(X^2)^\sigma
       \lesssim C_{\rm ini}+C\int X^{2+2\sigma},
\]
用到极大函数的 $L^{1+\sigma}$ 有界。由 (12.2) 即得 (12.1)。若 $\sigma=\sigma(t)$ 单调下降并取值于固定紧内区间，则在每个时刻先用 (12.1) 的固定指数 $\sigma(t)$，右端各层再增强至 $\sigma(\tau)$ 即可。


### 12.4 分数阶椭圆端

(12.1) 和 (10.6) 可配成同阶闭合。若 $A,B$ 的 $\mathcal M$ 范数是使半径 $r$ 球上 $L^2$ 范数至多 $Cr$ 的最小常数（含总量），则
\[
 \|AB\|_{H^\sigma}\lesssim
 \|A\|_{\mathcal M}\|B\|_{H^{1/2+\sigma}}
       +\|B\|_{\mathcal M}\|A\|_{H^{1/2+\sigma}} .
\]
低高交互由低于 $M$ 的无穷范数界 $C\sqrt M$。相当频率 $J$ 到低环 $M\lesssim J$，用 §10.1 的加权球 Cauchy，$L^2$ 成本 $C\sqrt M\|A\|_\mathcal M\|B_J\|_2$，乘 $M^\sigma$ 后对 $M/J$ 的卷积可和。特别若两项都来自 $U$，右侧可由 $C_\varepsilon+\varepsilon\|\partial U\|_{H^\sigma}$ 控制。光滑的 $h,H$ 函数一致半阶 Hölder，对 $H^\sigma$ 是有界乘子；冻结后的系数差乘子范数在小球上可吸收。具体若支集缩到 $r$ 球，截断后的系数差有 $C\sqrt r$ 的值界和一致半阶模，在差分式积分给 $H^\sigma$ 乘子范数至多 $C r^{1/2-\sigma}$。故 §10.4 的椭圆论证以 $H^\sigma$ 为基础原样适用。内区截断引起的低阶项用插值和固定覆盖处理；对周期模型可直接吸收。$\|D K\|_{H^\sigma}$ 与 $\|\partial K\|_{H^\sigma}$ 的换算误差按上述乘积界计。

于是若 $s(t)=1+\sigma(t)$，$\sigma(t)$ 单调下降且 $0<\sigma_- \le\sigma(t)\le\sigma_+<1/2$，记
$F(t)=\|\mathcal E,\mathcal H\|_{H^{\sigma(t)}_t}^2$，则在周期模型
\[
 \sum_M M^{2s(t)} E_M(t)^2\lesssim C_{\rm ini}+b(t)^2+
                       F(t)+\int_{t_0}^t F(\tau)d\tau .          \tag{12.3}
\]
先不含 $B$ 地估 $U$ 和 $D K$，将 (12.1) 代入做 Gronwall；再按 R2-L 的椭圆式估 shift。此处 $\Theta$ 不必满足任何给定的高阶先验界。式 (12.3) 是对 (10.7) 实质的变阶改进，仍未覆盖高阶传播所需的全部角交换子。


## 13. 第三轮停点

03:29:11 UTC 主攻起，2026-12-27 04:30:18 UTC 收尾，自然经过约 61 分钟。另有 04:17:37–04:22:57、04:24:46–04:30:11 的较大读数间隔，均照 S 调度计，无可核实的断线。未另行查新，优先权未核。主要候选为任意零线 (7.2)、低系数半波 (8.3)、同量级三波 (9.3)–(10.4)、分数阶规估计 (12.1)–(12.3)。宜优先核对 §6.4 纵向差分、§8.2 符号微分及 §9.4 变参分帽。首个波端缺口是 §11 的中间频率，且没有将正测度标签放大为开放同步片。未得原题终局。交 R3，等待负责人下一轮派单。
