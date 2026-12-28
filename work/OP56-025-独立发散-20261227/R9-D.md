# R9 D　可测回返集上的真实路径与冻结屏幕张量

UTC 2026-12-27 19:14–19:44。[原题及量词](../OP56-025-GPT标准轮-20261227/R1-全局审视.md) 不变，按通常研究论文标准。下文是弱出口的局部分析，未给出原题的泛型结论。

**优先读 §§12–13。** (41)–(43) 及 (46) 给出真实剪切集中和分叉点测度的关系，定理 10 将光滑分叶降至连续有序的半凸零叶。回返集 V 始终可以没有内点。若只给 [R16-L 定理 11](../OP56-025-GPT标准轮-20261227/R16-L.md) 的可测支，暂没有整柱同号真叶，则读 §§1–4、6 的两点比较和零均测试判据。§7 单独用于已知顶散度有固定符号时。§5 是正膨胀实叶的跨尺度可和估计。

## 1　输入与定义

使用 [R16-L 定理 11](../OP56-025-GPT标准轮-20261227/R16-L.md) 的原光滑坐标和真实回返集 V。顶图 $t=f(z)$，底维数三，$T=\partial_t,dt$ 一致类时，物理内 $t<f$ 光滑真空，度量连续非退化且体 $W^{1,2}$。以下 $g$ 表顶迹，不对 $g$ 作任何法向微分。记
\[
\begin{gathered}
 p=Df,\quad n=(p,-1),\quad A=g^{-1}n=(v,w),\quad
 c=g^{-1}[n,n]\le0,\quad J=\sqrt{|\det g|},\quad X=Jv,\\
 E_i=\partial_i+p_iT,\quad M_{ij}=g[E_i,E_j],\quad
 u_i=g[E_i,T],\quad b=v/w,\qquad q=M+p\otimes p .
\end{gathered}                                                    \tag{1}
\]
空间分量写在前。$w$ 有正下界，$q$ 在全盘一致正定，因为 $M$ 半正，在 $\ker p$ 上一致正定，利用锥常数和紧性即可。在 V 上 $c=0$ 几乎处处，$p\cdot b=1$，且
\[
  \operatorname{div}(\mathbf1_V\Phi(P_z)X)=0                     \tag{2}
\]
对任意有界 Borel 真实过去函数成立。特别下文的 $m$ 可以取 $\mathbf1_V$，或取 $\mathbf1_V\Phi(P_z)$ 且 $0\le\Phi\le1$。在内紧盘工作，允许 $0\le m\le 1,\ mc=0,\ \operatorname{div}(mX)\ll dz$ 局部有限的更一般情形。

令 $U=(g,p)$，取足够大的固定 $C$，定义
\[
 e_r(a)=r^{-1}\fint_{B_{Cr}(a)}
                \big(|U(z)-U(a)|^2+|c(z)|\big)\,dz .
\]
由 [R6-A 命题 2](R6-A.md)、[R7-A §8.1](R7-A.md) 及普通半阶迹，有
\[
                      \int m e_r=o(1)\quad (r\downarrow0).       \tag{3}
\]
以下不要求 $\sum_k\int m e_{2^{-k}}<\infty$，不要求 $m$ 任何平移率。

在 $m\,da$ 几乎每个 a 冻结 $g,p$ 的零阶系数。在全 z 盘定义线性分布
\[
 2\mathcal T_{a,ij} =
  2D_i p_j
   -D_i g[E_j(a),A(a)]-D_j g[E_i(a),A(a)]
   +v^l(a)D_l g[E_i(a),E_j(a)].                                  \tag{4}
\]
令 $\mathfrak s_r(a)$ 为
\[
 \sup_{\substack{\xi,\zeta\in\ker p(a),\ |\xi|,|\zeta|\le1\\
    \psi\in C_c^\infty(B_{C'}(0)),\ \|\psi\|_{C^1}\le1}}
 \left|\left\langle\mathcal T_a[\xi,\zeta],
                   r^{-3}\psi((\,\cdot-a)/r)\right\rangle\right| . \tag{5}
\]
$C'$ 固定，$C>C'+4$。所有上确界可用可数稠密族及可测正交标架读取。这只测二维屏幕上的三个分量，没有对 $m$ 微分。允许在全盘均化时取到 V 外的值。

## 2　线性化只损失 (3)

记 $D b=(D_j b^i)_{ij}$，在每个中心 a 考虑
\[
 \mathcal F_a=b(a)\cdot Dq+(Db)^tq(a)+q(a)Db                       \tag{6}
\]
作为 z 的线性分布。对 (5) 的同型测试，任意矩阵分量都有
\[
 \left|\left\langle\mathcal F_a-\frac2{w(a)}\mathcal T_a,
                         r^{-3}\psi((\,\cdot-a)/r)\right\rangle\right|
 \ \lesssim e_r(a),\qquad
 \left|\left\langle\mathcal F_a,
                         r^{-3}\psi((\,\cdot-a)/r)\right\rangle\right|
 \ \lesssim e_r(a)+\mathfrak s_r(a).                             \tag{7}
\]

**证明。** 对光滑 $g,p$，只用 $D_i p_j=D_j p_i$，有形式恒等式
\[
 \mathcal L_b q=\frac2w\mathcal T+
      (u+p)\otimes d(c/w)+d(c/w)\otimes(u+p),                    \tag{8}
\]
其中 $\mathcal T$ 为 (4) 省去冻结的通常算式。事实上 $E_i v^i=A+cT,\ g[A,E_i]=0$。沿 v 对 M 计算 Lie 微分时，方向项为 $v^lD_l g[E_i,E_j]$，另外两项用
$g[D_i(A+cT),E_j]=-D_i g[A,E_j]+D_i p_j+u_jD_i c$。再以 $Mv=cu$ 及 $bf=1+c/w$ 得 (8)。

仅取 (8) 在 $U(a)$ 的一阶线性化，因 $U(a)$ 视作常数，所有导数均是分布导数。(6) 与其左侧线性化之差是 $O(|U-U(a)|^2)$ 的常系数一阶导数，因 $q,b$ 是紧值域上光滑函数。泰勒余项在两值不近时也由增大常数给出。右侧 $\mathcal T$ 的线性化恰为 (4)，$d(c/w)$ 的线性化用实际 $d(c/w)$ 加同型误差。测试核一次分部即得首式。又
\[
 2\mathcal T_{a,ij}v^j(a)=
             D_i\big(2v(a)\cdot p-g[A(a),A(a)]\big)
\]
是 $d c$ 的线性化。其测试同样至多 $Ce_r(a)$。因 $p(a)b(a)=1$，任意方向可有界地拆成屏幕方向和 $v(a)$ 方向。得次式。这里未使用未冻结的负半阶乘积。∎

## 3　可测支上的两点比较

记
\[
 \Gamma_R(a)=\sum_{j\ge0}2^{-j}(e_{2^{-j}R}+\mathfrak s_{2^{-j}R})(a).
                                                                    \tag{9}
\]
每一固定 R 的级数在 $L^1(m\,da)$ 收敛，因为
$\mathfrak s_r\lesssim r^{-1/2}\sqrt{e_r}$。其中仅含 e 的部分一范数趋零。

取任意有限测度的弧族，弧以图时间为参数 $s$，解 $\dot x=b(x)$，定义域可变，仅要求内紧盘上的累计占用
\[
                    \int\!\int_I\mathbf1_D(x(s))\,ds\,d\Pi(x)
                         \le C_\Pi\int_D m\,da                    \tag{10}
\]
对任意可测 D 成立。可取 (2) 的真实弧族。使用 [R8-D §2](R8-D.md) 的对称核，这里取三维版本。令 $h=y-x,\ d=|h|,\ l=\delta d$。固定足够小的 $\delta>0$，用光滑非负单位质量径向单位球核 $\eta$，取 $\Delta P_l=\delta_0-\eta_l$，支于半径 l 球内，设
\[
\begin{split}
 B_h(z)&=h\otimes DP_l+DP_l\otimes h-I(h\cdot DP_l),\\
 S(z)&=B_h(z-x)-B_h(z-y)+
         h\otimes h\int_0^1\eta_l(z-x-th)\,dt,\qquad Q=\int S:q .
\end{split}                                                       \tag{11}
\]
端核积分为零，绝对积分 $\lesssim \delta d^2$。中项非负，故
\[
 c_1d^2\le Q\le C_1d^2,\qquad \operatorname{div}S=h(\delta_x-\delta_y),
 \qquad \int S=h\otimes h.                                        \tag{12}
\]

**定理 1。** 在 (10) 的一个公共弧族满测集上，任意两弧均可比较。在二进 R 的 $R/2<d\le R$ 处
\[
                |(\log Q)'|\lesssim\Gamma_R(x)+\Gamma_R(y)        \tag{13}
\]
沿弧几乎处处成立，$Q$ 在 $d>0$ 的允许小距离内局部绝对连续。无需任一固定时刻的占用，也无需两条弧的联合密度。

**证明。** 先核查求导。中核光滑。端核在 $|z-a|\asymp r$ 环上，$a=x,y$，有
\[
 |B_h|+r|D_z B_h|\lesssim d r^{-2},\qquad
                       |\partial_h B_h|\lesssim r^{-2}.
\]
环上先把 $q$ 减去 $q(a)$。对平移导数分环按光滑单位分解，令导数作用在已分环的整个核上，故可减常数。若 $d$ 留正下界，足够细的尾环按固定绝对尺度 r 取，平移导数的卷积至多 $C d\sqrt{r e_r(a)}$。沿 (10) 的几乎每条弧，$\sum_{r\le R_0}\sqrt{r e_r}$ 的时间积分有限，由 (3) 和 Cauchy 得出。用光滑内截断删去尾环时，核值一致收敛，导数沿这些弧在一范数下收敛，h 导数自身的尾部为 $O(r)$。对可数个正下界作交，得所称公共集和绝对连续性。对 $b$ 的同型分环也绝对收敛。于是可将 (12) 用于 $Db$ 的配对，端点的 delta 用内截断散度的极限，因 $b$ 在几乎每个受占用的点是 Lebesgue 值。上述公共集可同时保证这些条件。

具体计算时，中项随 x 平移，两个端项分别随自身中心 a 平移，另付 h 的变化 $\omega=b(y)-b(x)$。对中项取 $a=x$。若 Z 为 (11) 的任一带号核项，导数为
\[
             \langle b(a)\cdot Dq,Z\rangle+
                    \int(\partial_h Z\cdot\omega):q ,
\]
这里 $\partial_h$ 固定该项平移坐标。第二项先取常值 $q(x)$，合计为 $2h\cdot q(x)\omega$，正好等于
$\langle (Db)^tq(x)+q(x)Db,S\rangle$。若 y 端单独换成 $q(y)$，h 导数常值贡献不变，形变贡献之差至多
\[
              C d\,|q(x)-q(y)|\,|b(y)-\eta_l*b(y)|
                       \lesssim_\delta R^2(e_R(x)+e_R(y)).
\]
用到了公共球平均给出的
\[
        |U(x)-U(y)|^2\lesssim R (e_R(x)+e_R(y)).
\]
剩下 h 导数中的 $q-q(a)$，端环费用至多
\[
 C |\omega| r\sqrt{r e_r(a)}\lesssim d r(e_R(x)+e_R(y)+e_r(a)).
\]
中项同式取 $r=R$，因中项大小及 R 倍 z 导数 $\lesssim_\delta R^{-1}$，h 导数 $\lesssim_\delta R^{-2}$。

由此仅余每项 $\langle\mathcal F_a,Z\rangle$。将端项按 $r=2^{-j}R$ 光滑分环，由 (7)，每环至多
$C d r(e_r(a)+\mathfrak s_r(a))$。中项仍取 $r=R$。核缩放后的一阶范数正是 (5) 所需，支撑倍数 $C'$ 预取足够大。求和并用 (12) 即得 (13)。∎

## 4　一个趋零子列就能排除有界占用的分叉

**推论 2。** 若在稍大内盘
\[
          \liminf_{k\to\infty}\int m\sum_{j\ge0}
                      2^{-j}\mathfrak s_{2^{-k-j}}\,da=0,          \tag{14}
\]
则在 (10) 的同一个满测弧族中，任意两条弧在公共时间段要么处处相同，要么完全不交。若 (14) 失效且真有此类交后分离，两端点的平均形变在**每个充分小尺度**均须支付正量，见下式。另一个足够条件是 $\{\mathfrak s_{2^{-k}}\}_k$ 关于 $m\,da$ 局部一致可积，此时结论对任意一份以 (10) 为两边缘的配对几乎处处成立。

证明。取固定二幂 $L>2$ 使 $c_1 L^2/C_1>e$。若一对轨道在任意顺序先后越过 $R/L,R$，取中间留在此范围的子段。由 (13)
\[
                1\le C_L\sum_{a=x,y}\int\Gamma_R(a(s))\,ds .     \tag{15}
\]
因为所需的有限多个相邻尺度都由 $L\Gamma_R$ 控制，端点等号包含在内。由 (14) 和 (3) 可取使 $\int m\Gamma_R$ 沿之可和的子列。用 (10) 即得几乎每条弧沿此子列的右端单项趋零。若真有交且曾分离，则一切充分小 R 都须穿越，矛盾。反之若某配对中有正质量如此且最大分离超过一个固定数，(15) 积分即给 $\int m\Gamma_R$ 的一致正下界。最后，一致可积条件下
$\int m\max_{k_0\le k\le n}\Gamma_{2^{-k}}=o(n)$，由有界截断及尾项求和即得。将 $\log\sqrt{Q}$ 截在对应的 n 个尺度之间，按 [R8-D §4](R8-D.md) 的变差证明即可。∎

在 (2) 情形可把占用分解按固定初点作条件独立积得到正规流唯一性。若用三维标签，可像 [R8-D 推论 2](R8-D.md) 直接平滑 $\rho=mJw$ 和 $\rho b$，在分母加趋零的正常数，平滑流保持该修改后的密度。局部留边后取弱极限，$\rho$ 允许为零，过极限用 $b$ 的有界连续近似，因 $\rho_\epsilon b_\epsilon\to\rho b$ 和 $\rho_\epsilon\to\rho$ 都在局部一范数。所得局部流保持 $\rho\,dz$，图时间沿之速率一。上述结论只比较有界占用代表，不断言任一零测例外路径唯一。

## 5　正膨胀实叶的深度倒数权，一次估计全部尺度

下面暂时回到**无散整盘**。不是 (2) 的直接推论。记 $r=f-t$，$G=\sqrt{|\det g|}g^{-1}$ 为体内密度逆度量的原坐标分量，$A_0=G^{ij}$，$B^i=G^{i\alpha}n_\alpha$，$C=G[n,n]$，故 $B(0)=X$。考虑 [R16-T §9](../OP56-025-GPT标准轮-20261227/R16-T.md) 的真实有序叶 $t=f-u_a$，在固定 r 读通过叶的 $h=D u_a$，其空间导数先在固定 a 取。若体内真实膨胀非负，或更一般地有非负测度 $\mu$ 满足带零顶端项的
\[
 \mu+\tfrac12\partial_r(A_0[h,h])
   =\operatorname{div}_z(B-A_0h)
       + B_r\cdot h-\tfrac12 (\partial_r A_0)[h,h],                \tag{16}
\]
则在任一内盘 K，
\[
       \int_{(0,R_0)\times K}\frac{d\mu}r+
                   \int_{(0,R_0)\times K}\frac{|h|^2}{r^2}\,dr\,dz
                                                           <\infty. \tag{17}
\]
即 R16-T (28) 的两项除以各自尺度以后可跨二进尺度相加。光滑实叶 $\mu=J\theta\,dr\,dz$ 的 (16) 及端项见该稿 (30)(31)。对连续有序的半凸零叶、每叶面积散度非负时，可用 [R16-F 命题 11](../OP56-025-GPT标准轮-20261227/R16-F.md) 的反号版本得到体内 (16)，端项另按下段核查。

**证明。** 取稍大盘内平方帽 $\xi^2$，乘 $a_\epsilon(r)=\eta(r)/(r+\epsilon)$，其中 $\eta$ 非增、非负、靠顶为一、支于容许内深。矩阵项给 $-\partial_r a_\epsilon\ge\eta/(r+\epsilon)^2$。空间散度项减去 X，因 $\operatorname{div}X=0$，而
\[
          \int_0^{2R_0}\frac{|B-X|^2}{r^2}\,dr
                            \le4\int_0^{2R_0}|B_r|^2\,dr
\]
逐线由 Hardy。剩余各项至多
\[
 C\int a_\epsilon \xi |D\xi|(|B-X|+|h|)
                   +C\int a_\epsilon\xi^2|\partial g|\,|h| .
\]
用 Young 吸收 $|h|/(r+\epsilon)$，体 $W^{1,2}$ 即得一致界，单调收敛证 (17)。

在有序半凸族中，欲取到零顶端项可先将参数下端固定为一个正深叶 $u_b$，工作在 $r>u_b$。沿 (R16-F (52)) 的插值分部，此端 $G\nu_b$ 的四维法通量恰为零。等价地把族在端叶外零延拓，(51) 用插值证明至此叶，因分部的两端 $F_j=0$ 不变，插值区域的侧向测试保留紧支。变至 (16) 时只另外产生 $C(u_b)/2$ 的边项，趋零因 $c=0$ 和竖向连续。对固定 $\epsilon$ 先取 $b\to0$，正测度项用单调收敛或内紧穷尽，其余项用有界收敛及体一阶能量，故上项测试成立。这里要求半凸常数在物理正深内紧块上一致，正深端叶向零一致收敛。∎

特别令 $R_j=2^{-j}R_0$，则
\[
     \sum_j R_j^{-1}\mu((0,R_j)\times K)+
        \sum_j R_j^{-2}\int_{(0,R_j)\times K}|h|^2<\infty.         \tag{18}
\]
这比各自小 o 多给了沿一列共同尺度的 $o(1/j)$ 改进。它仍未克服相对于仿射时间的膨胀权。在一般可测 V，若以 $m$ 乘空间帽，(16) 右端 $B-X-A_0 h$ 配 $D m$ 没有定义，故未作该步。

## 6　只测零均值的屏幕振荡

可测支上有比 (14) 性质不同的判据。把 (5) 中测试缩为 $\int\psi=0$，记结果为 $\omega_r$。这里的球上允许减去**任意常屏幕张量**，不要求零形变。设 $r_k=2^{-k}R_0$。

**定理 3。** 若
\[
              \liminf_{n\to\infty}\frac1n
                  \sum_{k=0}^{3n}\int m\,\omega_{r_k}=0,          \tag{19}
\]
则 (10) 的同一满测弧族上，任意两弧在共同段要么完全一致，要么处处不交。对 (10) 的每份配对测度，即使两弧交点时刻依配对而变，结论亦成立。特别允许每个 $\int m\omega_{r_k}=o(1)$。如有正质量交后分离，则每个大 n 的零均测试在前 $3n$ 带内的总量至少为 $c n$。一切结论仍只指内紧盘。

证明。取固定光滑概率核 $\eta$，支在 (5) 的小同心球。对每一冻结的 $\mathcal T_a$ 及两屏向，用模 $\omega_{r_k}$ 比较任意测试和同平均的 $\eta_{r_k}$。相邻两概率核之差也由 $C\omega_{r_k}$ 控制，冻结中心和两屏向在全部尺度不变。故逐点
\[
 \mathfrak s_{r_k}\le C_{R_0}+C\sum_{\ell=0}^{k}\omega_{r_\ell}.
\]
固定整数 $b_0$，在 $\max_{k\le n+b_0}\Gamma_{r_k}$ 中只先算 $\ell\le3n$ 的部分。上式、几何平均及 (3) 给其 $m$ 加权一范数至多
$C_{R_0}+o(n)+C\sum_{\ell\le3n}\int m\omega_{r_\ell}$。其余尾部直接用 $\int m\mathfrak s_{r_\ell}\lesssim 2^{\ell/2}$，总费用为 $O_{b_0}(2^{-n/2})$。由 (19) 可选一列 $n_j$，使
\[
        n_j^{-1}\int\max_{k\le n_j+b_0}\Gamma_{r_k}(x(s))\,ds
                                   \longrightarrow0               \tag{20}
\]
在同一满测弧族上成立。具体先使除以 $n_j$ 的 $m$ 加权积分可和，再用 (10)。各固定 $b_0$ 可按可数交或预取几何常数。若有交且在另一时刻距离为正，两弧须走完从某固定小正层至 $r_{n_j}$ 的所有层，在相应子段中 $\log Q$ 的变差至少 $2 n_j\log2-O(1)$，与 (13)(20) 矛盾。∎

同一证明定量给出路径的近一阶幂模。对任意 $\varepsilon>0$，在 (20) 的一列 $n_j$ 上可删去任意小弧质量，使其余两弧只要某时刻 $d\le r_{n_j}$，就不可能在同一公共段达到 $R_0\,2^{-(1-\varepsilon)n_j}$，对所有足够大的 j 同时成立。用 Egorov 使 (20) 一致，再在两层之间应用 (13) 即可。若取三维初始局部流，按共同标签的条件独立积给出同一结论，不要求标号间的测度是乘积。这里是沿共同序列的幂模，不能由此断言近似等距微分。

## 7　散度的绝对连续部分若落在 V 上，须在任意薄邻域中有真分叉费用

本节允许 V 正测而无内点。除 (1)(2) 外，设**整盘**几乎处处 $c=0$，且 $\nu=\operatorname{div}X$ 为非负局部有限测度，或将方向统一倒置使之非负。由正膨胀零叶从内侧一致趋顶、或负膨胀叶配反向，可得这种情形。的确叶的有界斜率弱星收敛即可取散度极限，测度符号给局部总变差界。若尚未给顶零模，以两图的高度差乘内帽测试叶散度，按 [R14-J (3)](../OP56-025-GPT标准轮-20261227/R14-J.md) 也给斜率强二次收敛及顶零模。这里不要求 $\nu$ 绝对连续。

**定理 4。** 设 $\mathbf1_V\nu_{\rm ac}\ne0$。取内紧集 $E\subset V$ 及非零测度
\[
      d\sigma=\mathbf1_E a(z)\,dz\le\nu,\qquad 0\le a\le M .
\]
则从 $\sigma$ 出发，在任意足够短的固定图时间 $[0,T]$ 上可配两弧，第一弧几乎处处在 V，第二弧几乎处处在其补集。两者均有有界累计占用。更有下界
\[
 \begin{split}
  \liminf_{n\to\infty}\frac1n\sum_{k=0}^{3n}
     \bigg(\int_{N_{C T}(E)\setminus V}\omega_{r_k}\,dz
            +C M T\int_{N_{C T}(E)\cap V}\omega_{r_k}\,dz\bigg)
                 \ \ge\ c_*\,\sigma(E).                           \tag{21}
 \end{split}
\]
$N_\ell$ 是欧氏 $\ell$ 邻域，$C,c_*$ 与 T 无关。故若 $n^{-1}\sum_{k\le3n}\omega_{r_k}$ 在局部某个趋无穷子列一致可积，则 $\mathbf1_V\nu_{\rm ac}=0$。如仅有沿该列的一范数有界，则 (21) 中补集独自至少负担 $c_*\sigma(E)-O(MT)$，可在先送 n 后送 T 的顺序中取极限。

**证明。** 方向先按 $\nu\ge0$。对 $\rho=\mathbf1_V Jw$，有 $\operatorname{div}(\rho b)=0$。按 §4 末的平滑构造，即使没有唯一性，也存在局部各时边缘保持 $\rho dz$ 的弧分解。从其中按起点取 $\sigma$，每一时刻边缘至多 $C M\rho dz$，故第一弧累计占用至多 $C M T\mathbf1_V dz$。可先将 $b$ 视作原自治场，沿弧 $f$ 以速率一变化，起点的初始图时间可变。

另取非负内支帽 $\chi$，在 E 的一个固定邻域恒一。流 $\chi\mathbf1_{V^c}X$ 是无圈正规一流，因为 $Df\cdot X=Jw>0$，子流密度有界，可以用 f 的光滑逼近测试。其散度在上述邻域为 $\nu$。按 [R7-A §9.3](R7-A.md) 的 Smirnov 分解，起点边缘在这里即 $\nu$，终点边缘在这里为零。仅保留起点的 $\sigma$ 份额，趋向固定邻域外的弧可按图时间延至 $2T$，只须 $T$ 小于固定边距除以两倍速度界。保留弧的全段占用至多 $C\mathbf1_{V^c}dz$。按起点作条件独立积，给出所需配对。

这里有一处必要的绝对连续性核查。令两族在 $[0,2T]$ 的时间占用均再乘一只光滑时间帽，等于一于 $[0,T]$，在 $2T$ 前降至零，帽非负且至多一。记相加后的底密度为 $\lambda$，置 $m=\lambda/(Jw)$，必要时再除固定常数。其方向散度仅由两份 $\sigma$ 及时间帽导数的占用给出，故**虽原 $\nu$ 可含奇异部分，仍有 $\operatorname{div}(mX)\ll dz$**。于是 (3) 按此 m 读，(10) 的常数不随 T 变。可令 $MT\le1$。反号时倒转整套弧的方向即可。

每对弧初始相同而不可能恒等，因为两弧的占用集不交。对下截在 $r_n$ 的对数读数，按 (12) 其变差除 n 后的下极限至少是一个固定正常数。由 Fatou、(13) 和 §6 中 (20) 之前的显式最大值估计，得
\[
 \liminf_n n^{-1}\sum_{k=0}^{3n}\int m\omega_{r_k}
                                              \ge c_*\sigma(E).
\]
使用刚才的两个占用上界及速度界即是 (21)。最后对任意正的 $\mathbf1_V\nu_{\rm ac}$，可截取有界密度的内紧子集 E。$N_{CT}(E)\setminus V$ 的体积随 $T\downarrow0$ 趋零，得一致可积的推论。∎

这一步无需假设所有从奇异初点出发的弧也唯一。不能把 (21) 中的 $\nu_{\rm ac}$ 直接改成 $\nu$，因为初始测度将进入新 $mX$ 的散度。

## 8　可测集的邻域估计，底盘半径取深度平方根

现在按 §5 的正膨胀叶取 (16)，但允许整盘的 $\nu=\operatorname{div}X\ge0$ 非零。假设 (16) 的零顶端项，保留整盘零模。K 为任一内紧集，不必有内点，$\ell=\operatorname{dist}(z,K)$。以下常数对固定的内缩和固定的邻域倍数 B 一致。

**引理 5。** 记 $R=d^2$，则
\[
 \begin{split}
 \limsup_{d\downarrow0}
 \left(\frac1R\int_{\ell<Bd,\,0<r<BR}d\mu+
          \frac1{R^2}\int_{\ell<Bd,\,0<r<BR}|h|^2\,dr\,dz\right)
                                     \le C_B\nu(K).                \tag{22}
 \end{split}
\]
特别若 $\nu(K)=0$，两个局部尺度量都趋零，无需 $\nu(N_d K)$ 任何衰减率。另若 $\int\log^+(1/\ell)\,d\nu<\infty$，则
\[
       \int\frac{d\mu}{r+\ell^2}
                  +\int\frac{|h|^2}{(r+\ell^2)^2}\,dr\,dz<\infty  \tag{23}
\]
在稍小内柱成立。故 (22) 括号内的量可在二进 d 上求和。

证明。在 (16) 的散度项减去 X，以 $\xi^2(z)\eta(r)$ 乘
\[
 a_R(r,z)=\frac{R}{(r+R+\ell^2)^2}
\]
作测试，$\xi,\eta$ 如 §5，K 附近均为一。此为 Lipschitz 测试，固定 R 后可取光滑逼近。左侧得到 $\int \xi^2\eta(a_R\,d\mu+c_0(-\partial_r a_R)|h|^2\,dr\,dz)$。右侧新增项 $\int\xi^2\eta a_R\,dr\,d\nu$ 的上极限至多 $\nu(K)$。其余依 §5 用 Young，记 $H=|\partial g|$ 为原图体梯度，本次还需
\[
 \begin{split}
 \frac{a_R^2}{-\partial_r a_R}&\lesssim \frac R{r+R+\ell^2},\\
 \frac{|D_z a_R|^2}{-\partial_r a_R}
       &\lesssim \frac{R\ell^2}{(r+R+\ell^2)^3},\\
 (-\partial_r a_R)|B-X|^2
       &\lesssim \frac R{r+R+\ell^2}\frac{|B-X|^2}{r^2}.
 \end{split}
\]
第一式乘 $1+H^2$、第三式用 Hardy，都由控制收敛趋零。第二式先沿 r 积分，受 $C R\ell^2/(R+\ell^2)^2$ 控制，也趋零。空间帽导数不产生更大的代价。吸收 $\tfrac12 c_0$ 份额即得 (22)。取 $a=(r+\epsilon+\ell^2)^{-1}$ 同算，第一式改为 1，第二式沿 r 积分有一致常数，第三式保留 Hardy，唯一增加是 $\nu$ 项的对数，故有 (23)。∎

## 9　从实际光叶到可测支的屏幕测试

以下先取 §8 的正膨胀光滑实叶，正深处物理场光滑，顶图仍只用原正则性。允许在物理正深内紧块上作 Lipschitz 变换 $r=f(z)-t$。记 $\mathcal S(r,z)$ 为通过叶的实际二基形在空间图基底上的分量，零法按 $g(N,T)=-1$ 归一。下面的帽只依赖顶，不随尺度、真实光叶或其一阶范数改变。

### 9.1　取一只固定的半阶帽

全盘内稍作缩小。$\nu=\operatorname{div}X\ge0$，故可用 [R14-J 定理 3](../OP56-025-GPT标准轮-20261227/R14-J.md) 及 [R14-G 引理 7、(65)](../OP56-025-GPT标准轮-20261227/R14-G.md)。具体将 $\nu$ 限于稍大内盘，用
\[
          Z(z)=\int |z-y|^{-2}d\nu(y),\qquad
                  w_*=\beta(Z/M) ,
\]
其中 $0\le\beta\le1$ 光滑非增，$[0,1]$ 上为一，$[2,\infty)$ 上为零，M 是固定大数。由这两稿的截断半阶估计和 Fatou，
\[
              w_*,\quad w_*p\quad\text{局部均在 }H^{1/2}.           \tag{24}
\]
此处直接令正则势尺度趋零，乘积差商用 $w_*^2\le w_*$。若底盘需预先线性归一使逆空间块接近单位阵正倍数，则在归一后的球中用同一论证。

可在任意可测支内取可数个紧 K 覆盖其 Lebesgue 满测部分，使
\[
 \sup_K Z\le M/10,\qquad \nu|_K\le C_K dz,\qquad
    \int_{N_{Bd}(K)}(1-w_*)\,dz=o_K(d)                             \tag{25}
\]
对每个固定 B 成立，M 允许依 K 变。前两项只需 $Z<\infty$ 几乎处处、去掉 $\nu$ 的奇异载体并截其绝对连续密度。对末项，若 $z\in N_{Bd}(K)$，在 K 上取最近点。$|z-y|>4Bd$ 部分的势由该点的势乘 2 控制。近区中 $\nu|_K$ 只付 $O_K(d)$。故 $1-w_*$ 受常数倍近区的 $\nu|_{N_{5Bd}(K)\setminus K}$ 势控制。局部核的一范数为 $O_B(d)$，余下质量趋零。这里不要求 $\nu(K)=0$。特别 (25) 无需指定 $\nu$ 在 K 邻域内的对数矩。

### 9.2　局部配对

记 $\psi_{a,d}=d^{-3}\psi((\cdot-a)/d)$，测试如 (5)。若 $P,L$ 在固定内盘局部有界且均在 $H^{1/2}$，则
\[
 \int_K \sup_\psi
     \left|\left\langle D L,(P-P(a))\psi_{a,d}\right\rangle\right|da
                                                      \to0 .       \tag{26}
\]
若 $L,P$ 取自强半阶紧族，收敛一致。确实用 [R8-D (7)](R8-D.md) 的三维缩放证明，每点由局部半阶能量控制。积分后由半阶差商在 $|z-z'|\le C d$ 的尾部控制。也可只用 P 的缩放能量有界且 L 的尾部趋零，以 Cauchy 即得。特别，固定 $r\in[R,2R]$，令 $g_r(z)=g(f(z)-r,z)$，这里右边用体内度量。$g_r\to g_0$ 在内盘强半阶，由拉平图卡、体 $W^{1,2}$ 平移和迹定理。又
\[
       \sup_{r\in[R,2R]} \|g_r-g_0\|_2=o(\sqrt R)=o(d).           \tag{27}
\]
故 (26) 对 $L=g_r$ 一致，所用 P 可以是 $w_*^2$ 乘 $g_0,p$ 的任意光滑零阶表达式。确实由 (24) 和有界性，按乘积差商拆开即有半阶。还可把其 $g_0$ 换成 $g_r$，但下文不用。

### 9.3　实际张量的移动测试

以 $\eta_R$ 表空间半径 R 的通常光滑非负概率核，$w_d=\eta_R*w_*$，$R=d^2$。取 $\zeta\in C_c^\infty(1,2)$，非负积分一，$\zeta_R(r)=R^{-1}\zeta(r/R)$。

**定理 6。** 在上述任一 K，
\[
\begin{split}
 &\limsup_{d\downarrow0}
 \int_K\sup_\psi\left|
   \langle\mathcal T_a,\psi_{a,d}\rangle-
        \int \zeta_R(r)\psi_{a,d}(z) w_d(z)^2
                                      \mathcal S(r,z)\,dr\,dz
                         \right|da \\
 &\hspace{30mm}\le C\big(|K|^{1/2}\nu(K)^{1/2}+\nu(K)\big).        \tag{28}
\end{split}
\]
估计按所有分量，故允许两屏向也随 a 选。特别在 $\nu(K)=0$ 时，
\[
   \int_K\mathfrak s_d\,da
       \le \frac C{d^2}\int_{\ell<C'd,\ d^2<r<2d^2}
                              |\mathcal S|\,dr\,dz+o_K(1).         \tag{29}
\]
右侧可换成绝对剪切和同型 $o_K(1)$，因为迹由 (22) 控制。这里即使真实支只在可测 K 取样，(28) 也允许球均测试在 K 外取值。仍要求**实际零叶覆盖 K 的一个固定开邻域下的整层**，没有从真实回返集的无散性推出覆盖。

**证明。** 首先有
\[
 \|w_d-w_*\|_2=o(d),\qquad \|D w_d\|_2=o(d^{-1}),\qquad
                \int_{N_{Bd}(K)}(1-w_d)=o(d).                    \tag{30}
\]
前两项由强半阶 Fourier 估计，末项由 (25) 放大球。局部截断在稍大盘进行。所有包含 $\psi_{a,d}$ 的零阶绝对费用在积分 a 后可直接限到 $\ell<C'd$，因为核绝对上界关于 a 的积分一致有界，带一次核导时另付 $C/d$。

按 [R16-T (35)](../OP56-025-GPT标准轮-20261227/R16-T.md)，叶上 Hessian 在 $(r,z)$ 变量精确为
\[
            D_i p_j-D_{(i}h_{j)}-\tfrac12\partial_r(h_i h_j).
\]
确实叶上微分是 $D_i+h_i\partial_r$ 作用在 $p_j-h_j$，再对称化。固定正深时 $p-h$ 是物理光滑场在 Lipschitz 拉平中的读数，故分布式成立。竖导分部后，按 (22) 给上极限 $C\nu(K)$。$D h$ 的分部打在 $\psi_{a,d}$ 上，按 (22) 和 Cauchy 给 $C|K|^{1/2}\sqrt{\nu(K)}$，用了 $|N_{C'd}K|\to |K|$。若打在 $w_d$ 上，则由 (30) 和 $\int\zeta_R \mathbf1_{\ell<C'd}|h|^2=O_K(d^2)$ 给 $o(1)$。

对 $D_i p_j$，比较带帽与无帽的分部。导数打在 $\psi_{a,d}$ 的差，由 (30) 末项付 $o(1)$。余项含 $w_d p_j D_i w_d$。先把前面的 $w_d$ 换成 $w_*$，按 (30) 前两项付 $o(1)$，再减去 $p_j(a)$，用 (26) 于 $P=w_*p_j,\ L=w_d$。常数部分 $p_j(a)D_i w_d$ 再分部，把 $w_d$ 减一，仍由 (30) 末项完成。这解释了帽本身在 R 尺度光滑化，测试则在较大的 d 尺度。

最后是 Christoffel 缩并。在真实零叶上其表达式是 (4) 的三个度量导数项除以二，采用真实 $g_r,p-h$ 及叶上切导。在系数中换成 $g_0,p$，并把叶上切导换成固定 r 的 $D_i g_r$，误差的绝对值至多
\[
                    C(|h|+|g_r-g_0|)\,|\partial g|.
\]
由 (22)(27)，第一因子在 $\mathbf1_{\ell<C'd}\zeta_R\,dr\,dz$ 下二次模 $O_K(d)$，第二因子为 $o(d^{-1})$，故总误差 $o_K(1)$。帽也可从 $w_d^2$ 换成 $w_*^2$，用 (30) 和同一第二因子。此时余下的零阶系数全部属于 (26) 的 P 类。在 (26) 中把它们换成各自的 a 点值，帽值为一。最后将测试内的 $D_i g_r$ 换成 $D_i g_0$，一次分部付 $C d^{-1}\sup_r\|g_r-g_0\|_1=o(1)$。至此恰得 (4)，证明 (28)。∎

**解释。** 只把真层降至与球半径同阶，$g_r-g_0$ 对一阶导核的费用会过大。改至平方深度后，直接用 $p-p(a)$ 乘 $\partial g$ 仍不够。先取固定势帽，再以 (26) 处理带帽乘积，避开了这两项损失。被测 K 上既没有假定整盘 $p\in H^{1/2}$，也没有假定支有有限周长。

## 10　去掉 K 的势上界，保留 V 补集上的取样

此节仍按 §9 的完整正膨胀真层。分解 $\nu=\nu_{\rm ac}+\nu_s$。对任意可测集 D 限在同一固定内盘中，记
\[
                    L_D=\nu_{\rm ac}(D)+\nu_s(\overline D).
\]
重要的是第一项不取闭包。取光滑非负概率核 $k=\eta^2$，在 (5) 所用固定倍数的球内有正下界，支于另一稍大定倍球。置
\[
   \Phi_d=k_d*\mathbf1_D,\qquad
   F_d(a)=\frac1{d^2}\int_{d^2}^{2d^2}
                    \int k_d(z-a)|\widehat{\mathcal S}(r,z)|\,dz\,dr,        \tag{31}
\]
这里 $\widehat{\mathcal S}$ 为实际无迹屏幕形变，用任一等价的真屏幕范数，$k$ 取径向核。

**定理 7。** 常数只依赖固定稍大盘、锥界、局部能量及所用核。对每个固定 D，
\[
   \limsup_{d\downarrow0}
        \left(\int_D\mathfrak s_d-C\int_D F_d\right)
                                      \le C(\sqrt{L_D}+L_D).      \tag{32}
\]
不要求 D 开、闭或有任何周长界。以下按单盘预先归一逆空间块，有限覆盖时固定取最宽的底核即可。

### 10.1　正测度估计改用真实取样卷积

令 $R=d^2$，在 (16) 中测 $\Phi_d(z)(1-r/(4R))_+$。有
\[
       d^2\int\frac{|D\Phi_d|^2}{\Phi_d}\to0,\qquad
               \limsup_{d\downarrow0}\int\Phi_d\,d\nu\le L_D .     \tag{33}
\]
第一式零分母取零，因 $k=\eta^2$，被积量连同 $d^2$ 由 Cauchy 受定倍球的 $\mathbf1_D$ 均值的常倍控制。D 外 Lebesgue 点故趋零，D 内 Lebesgue 点则 $\Phi_d\to1,\ d D\Phi_d\to0$。第二式由绝对连续部分的 Lebesgue 微分和支撑收缩。将空间散度项减去 X，按 Young 吸收 $|h|^2\Phi_d/R$，空间帽导数项付
$C R^2\int |D\Phi_d|^2/\Phi_d+C R^{-1}\int_{0<r<4R}|B-X|^2=o(R)$，体一阶量也只付 $o(R)$。故
\[
 \limsup_{d\downarrow0}
 \left(\frac1R\int_{0<r<2R}\!\!\Phi_d\,d\mu+
       \frac1{R^2}\int_{0<r<2R}\!\!\Phi_d |h|^2\,dr\,dz\right)
                                                           \le C L_D .      \tag{34}
\]
以下凡 $\psi_{a,d}$ 的绝对值或其空间一次导数乘 d 后对 $a\in D$ 积分，都受 $C\Phi_d$ 控制。这一步保留了与奇异端点相邻的可测补集的区分。

### 10.2　只在 d 以下作势截断

令 $\chi$ 是径向非负光滑帽，在单位球为一，二倍球外为零，取
\[
   K_d(y)=|y|^{-2}\chi(y/d),\quad
          Z_d=K_d*\nu,\quad v_d=\beta(Z_d),\quad W_d=\eta^0_R*v_d ,            \tag{35}
\]
其中 $\eta^0_R$ 是半径 R 的光滑非负概率核，$\beta$ 如 §9。这里 $K_d$ 是势核，区别于 (31) 的概率核 $k_d$。以下两个估计是证明的要点。
\[
 \sup_{0<d<d_0}\iint_{|y-z|\le C_2d}
       \frac{|(v_dp)(y)-(v_dp)(z)|^2+|v_d(y)-v_d(z)|^2}{|y-z|^4}\,dy\,dz<C
                                                                            \tag{36}
\]
两点在固定稍大内盘中，$C_2$ 任意固定。对 D 的定倍 d 邻域中的量还可作局部化。固定 $\delta>0$，把 $\nu$ 限于 $N_\delta(\overline D)$，以 $\widetilde v_d,\widetilde W_d$ 表示相应帽。在定倍 d 邻域中两种帽完全相同，只要 d 充分小。写 $b_\delta=\nu_s(N_\delta(\overline D))$。则在全空间有
\[
 \begin{split}
 \limsup_d \bigg[
   d^{-1}\int(1-\widetilde W_d)+
   [\widetilde v_d]_{\dot H^{1/2}}^2+[\widetilde W_d]_{\dot H^{1/2}}^2+
   d^{-2}\|\widetilde v_d-\widetilde W_d\|_2^2+
                       d^2\|D\widetilde W_d\|_2^2\bigg]
                                                   \le C b_\delta .           \tag{37}
 \end{split}
\]

**(37) 的证明。** 记 $\lambda=\nu|_{N_\delta(\overline D)}$，分成有界密度部分 $\lambda_1$ 与余量 $\lambda_2$，使 $\|\lambda_2\|\le b_\delta+\epsilon$。有
\[
       (-\Delta)^{1/2}K_d=c\,\delta_0+E_d,\qquad
                  \|E_d\|_1\le C,\qquad \|K_d\|_1\le C d .        \tag{38}
\]
缩放至 $d=1$，原点附近用三维 Riesz 基本解，减掉的远尾在原点附近半 Laplace 有界。远处以紧支可积核的半 Laplace 衰减 $O(|z|^{-4})$ 即得。令 $U=K_d*\lambda$，$V=1-\beta(U)$，则
\[
                 [V]_{\dot H^{1/2}}^2
                       \lesssim\int V\,(-\Delta)^{1/2}U .
\]
由非减 Lipschitz 复合的双差商得出，先平滑 $\lambda$ 再取 Fatou 即可。当 d 足够小时 $\|K_d*\lambda_1\|_\infty<1/2$，故 $\int V\le C d\|\lambda_2\|$。上式右边来自 $\lambda_2$ 的项由 (38) 至多 $C\|\lambda_2\|$，来自 $\lambda_1$ 的项至多 $C\|\lambda_1\|_\infty\int V=o(1)$。余下两项由半阶 Fourier 乘子及 $R=d^2$，送 $\epsilon\to0$ 即得 (37)。

**(36) 的证明。** 帽的差由 (37) 的全盘版本控制。对 p 只需加权差商 $v_d(y)|p(y)-p(z)|^2$。说明 [R14-J (10)–(18)](../OP56-025-GPT标准轮-20261227/R14-J.md) 的局部截断改动，避免将其全势权擅自减弱。固定 $0<\epsilon\ll d$，在该证明全程把正则势核换成
\[
              K_{d,\epsilon}(y)=\chi(y/d)(|y|^2+\epsilon^2)^{-1}.
\]
分部的叉项仍用 $\beta(K_{d,\epsilon}*\nu)X\cdot D(K_{d,\epsilon}*\nu)$ 的原函数，原函数一致有界，故按 $\operatorname{div}X=\nu$ 同样只付常数。$D^2K_{d,\epsilon}$ 的外环 $d\le|y-z|\le 2d$ 只需 $O(d^{-4})$，因为一次斜率项用混合导数恒等消去，其余已是二次差。由 R14-J (12) 和半阶迹，仅这个外环总费用 $O(1)$。中央 $\epsilon$ 球照旧，$C_0\epsilon<|y-z|<d$ 内仍有空间块与核 Hessian 缩并的正下界。$d$ 至 $C_2d$ 只多固定几个环，同样用 (12)。

真空双散度传递在 R14-J (17)(18) 只计 $\epsilon$ 至 $2d$ 的环，核导常数仍统一。余下需核的是该稿 (11) 的奇核抵消。$r\asymp d$ 的环直接以绝对值付常数。对 $\epsilon\le r\le d/16$，在以给定输入点 y 为中心的 r 环，把正势的 $|q-y|>4r$ 部分冻结到 y，仍记为 $b_r$。它随 r 减小非减。若 $b_r$ 大于足够大的常数，则该环上的权恒零，因为 $|q-y|<d/2$ 的远势在环上可比，而 $d/2$ 至 $3d$ 的质量按 $\nu(B_{3d})\le C d^2$ 只付常数。其余环减常，利用奇性，近场和远差仍按该稿 (11) 的 $m_2+\sum_{l\ge2}2^{-l}m_{l+1}$ 控制，和式截至 $2^l r\le C d$。从最小有效环向外的球质量平方半径比之和，由该环 $b_r$ 和最外固定多个环控制。故 (11) 仍一致。此处没有使用任何 $\nu$ 的对数矩。至此 (13)(18) 给同一常数，送 $\epsilon\downarrow0$ 用 Fatou 及乘积差商即证 (36)。∎

### 10.3　合并

重做 (28) 的移动测试，中心集取 D，帽取 $W_d$。所有估计都在积分中心 a 后取上极限。以下列出需要改动的各项。

* $D h$ 的核导部分及 $\partial_r(h\otimes h)$ 用 (34) 得 $C(\sqrt{L_D}+L_D)$。帽导部分用 (37) 的全盘有界形式和 (34)，得 $C\sqrt{L_D}$。未微分系数换回 $g_0,p$ 及固定 r 的切导时，(34) 和 (27) 给第一因子 $O(d)$，第二因子 $o(d^{-1})$，故误差趋零。
* 比较 $W_d^2Dp$ 与 $Dp$。导数打在测试核上的差由 (37) 至多 $Cb_\delta$。$W_d p\,D W_d$ 中的 $W_d p$ 换成 $v_d p$，由 (37) 也至多 $Cb_\delta$。减去 $(v_d p)(a)$ 后，用 (26) 的局部半阶对偶估计。首因子的 $C_2d$ 内差商能量由 (36) 一致有界，第二因子取 $\widetilde W_d$，其半阶能量由 (37) 至多 $Cb_\delta+o(1)$。故代价上极限至多 $C\sqrt{b_\delta}$。所减常值一项再分部把 $W_d$ 减一，仍至多 $Cb_\delta$。
* 三个度量导数项的 $W_d^2$ 换成 $v_d^2$，由 (37) 和 $o(d^{-1})$ 的体一阶平均二次模，费用趋零。此时对 $D g_r$ 的每个零阶乘数均形如 $P_d=v_d^2 P(g_0,p)$。其 $C_2d$ 内差商半阶能量一致有界，由 (36) 和 $g_0$ 的半阶得出。因而在 (26) 中可换成 $P_d(a)$，误差趋零，后用 (27) 换成 $D g_0$。所得常数系数还含 $v_d(a)^2$，将其换成一的代价至多 $C d^{-1}\int_D (1-v_d)$，由 (37) 的证明至多 $Cb_\delta+o(1)$。

这些使用 (26) 的地方只要求 $C_2d$ 内差商能量，因为测试可在以 a 为心的定倍 d 球内完成局部半阶对偶。详言之，令
\[
 \mathcal E(P;a,d)=d^{-1}\fint_{B_{Cd}(a)}|P(z)-P(a)|^2dz+
   d^{-3}\iint_{B_{Cd}(a)^2}\frac{|P(y)-P(z)|^2}{|y-z|^4}\,dy\,dz .
\]
测试点值上界为 $C\sqrt{\mathcal E(P;a,d)\mathcal E(L;a,d)}$，而 $\int_D\mathcal E$ 由 $C_2d$ 以下差商控制，取 $C_2>2C$ 即可。这避免使用随 d 变化的乘数在全部低频上的半阶范数。

最后 (28) 的实际形变项的绝对值按 (31) 由 $C\int_D F_d$ 及膨胀层积分控制。后者由 (34) 至多 $CL_D+o(1)$，因为实际图基底到屏幕的投影有统一上界。送 $\delta\downarrow0$，得 (32)。∎

## 11　真实剪切必须集中到 V 外侧的薄集

**定理 8。** 设有 §9 的真实完整正膨胀光滑零叶，$\operatorname{div}X=\nu\ge0$，同时有真实 (2)。取定理 4 的 E 和 $\sigma$，并可要求 $\nu_s(E)=0$。令
\[
   \overline F_n=\frac1n\sum_{k=0}^{3n}F_{r_k},\qquad
   D^-_T=N_{C T}(E)\setminus V,\qquad D^+_T=N_{C T}(E)\cap V .
\]
则
\[
  \liminf_{T\downarrow0}\liminf_{n\to\infty}
     \left(\int_{D^-_T}\overline F_n+
                      C M T\int_{D^+_T}\overline F_n\right)
                                                  \ge c\,\sigma(E).          \tag{39}
\]
因此只要 $\{\overline F_n\}$ 在局部有一致可积的趋无穷子列，就有
\[
                         \boxed{\ \mathbf1_V\nu_{\rm ac}=0\ }.      \tag{40}
\]
若只给沿子列的一范数有界，(39) 中必须由补集 $D^-_T$ 一项独自负担正量，第二项随 T 趋零。也就是说，均化后的真实剪切会在该子列上对三维体积失去一致可积性，且可在 V 外离 E 任意近处检出这笔费用。

**证明。** 在 (21) 右侧的振荡上界用 $\omega_d\le\mathfrak s_d$ 和 (32)，逐个固定 T 先作 Cesàro。$L_{D^+_T}$ 有界，$L_{D^-_T}\to0$，因为 $D^-_T\downarrow\varnothing$，其闭包的交落在 E，且 $\nu_s(E)=0$。故得 (39)。若 $\mathbf1_V\nu_{\rm ac}\ne0$，可在去掉 $\nu_s$ 的零体积载体后按内正则性取这样的 E 和有界 $\sigma$。$|D^-_T|\to0$，故一致可积时矛盾。∎

例如若物理层的 $R^{-1}\int_R^{2R}|\widehat{\mathcal S}|\,dr$ 在局部一致可积，(31) 的空间概率卷积及 Cesàro 保持此性质，故 (40) 成立。也可以只检验式 (39) 中各自的序列。以上未把正的膨胀迹误当作无迹剪切的一范数上界，正膨胀和光滑完整分叶也均为该部分的附加条件。

## 12　任意配对的分叉点只能由两种测度承载

保留 §§9–11 的真层与 (2)，只假定 $\overline F_n$ 有局部一范数有界的趋无穷子列。在当前稍大内盘的闭包上取共同子列，使每个正整数 J 都有
\[
           (\overline F_n-J)_+\,dz \ \rightharpoonup^*\ \Lambda_J,
     \qquad \Lambda=\lim_{J\to\infty}\Lambda_J .                  \tag{41}
\]
后者为非负测度的递减极限。若沿该列一致可积，则 $\Lambda=0$。一般不假定 $\Lambda$ 奇异。

**定理 9。** 首先 $\mathbf1_V\nu_{\rm ac}\le C\Lambda$。另对任意两边均满足 (10)、$m=\mathbf1_V$ 的配对，在一批有交点的配对上可测选取共同时间段内的交点时刻 $\tau$。要求此点后任意短的时间内都有不重合的时刻，或者在此点前有同一性质。记 $\alpha$ 为交点 $x(\tau)=y(\tau)$ 的推前测度。则
\[
          \boxed{\quad \alpha\ll\nu_s+\Lambda . \quad}            \tag{42}
\]
具体对任一内紧 E 有
\[
    \alpha(E)\le C C_\Pi
               \big(\sqrt{\nu_s(E)}+\nu_s(E)+\Lambda(E)\big).       \tag{43}
\]
若两边取的是 (2) 同过去的实际弧族，在共同开时段内，$\alpha$ 还支于 V。故若 $\nu_s(V)=\Lambda(V)=0$，这些路径的任意上述配对几乎处处在公共开时段内完全相同或完全不交。若 $\nu_s=\Lambda=0$，对 (10) 的任意配对均有相同结论，包括在闭时间段端点的相交。

**证明。** 在 (39) 沿 (41) 的子列取极限，正侧 $CMT$ 项因一范数有界而消失。对补集项先固定 J，
\[
    \limsup_n\int_{D^-_T}\overline F_n
               \le J |D^-_T|+\Lambda_J(\overline{N_{CT}(E)}).
\]
先送 T 再送 J，得 $\sigma(E)\le C\Lambda(E)$。该常数与密度上界 M 无关，因 (21) 可先取 $MT\le1$，时间帽导数只用于使 (3) 成立，其大小不进入最终常数。截取任意有界密度子集再用内正则性，即得首项。

现在仅取交点落在 E、向后续时间分开的配对，反向相同。将后续公共段截在 $\tau+T$ 或其本来的较早终时。两弧在这些短段上的合计占用密度记 $m_T$。有
\[
   0\le m_T\le2C_\Pi\mathbf1_V,\qquad
   \|m_T\|_1\le2T\,\alpha(E),\qquad
              m_T=0\quad\text{于 }N_{C T}(E)\text{ 外}.           \tag{44}
\]
无需对 $\tau$ 时刻的边缘作绝对连续假设。在 (13) 与 §6 变差证明中，(3) 仍对**原来的** $\mathbf1_V$ 使用，所有 e 项和 $3n$ 以上的尾项都由它乘 $2C_\Pi$ 控制。其余项保留实际的短段占用。每个固定 $T>0$ 的段内都有正分离，故 Fatou 得
\[
            \alpha(E)\le C\liminf_n
                 \int m_T\,\frac1n\sum_{k\le 3n}\mathfrak s_{r_k}.          \tag{45}
\]
这里只计已选的单侧配对。

固定 $\epsilon>0$，取 $D_T=\{m_T>\epsilon\}$ 的代表包含于 (44) 的邻域中。其体积随 $T\downarrow0$ 趋零。从 (32) 及 $\overline F_n$ 的子列界，(45) 右侧在 $D_T$ 外的部分至多 $C'\epsilon$。在 $D_T$ 内，仍沿同一子列，(32) 给上界
\[
                C C_\Pi\big(
                  J|D_T|+\Lambda_J(\overline{N_{C T}(E)})
                         +\sqrt{L_{D_T}}+L_{D_T}\big).
\]
因 $|D_T|\to0$，$\limsup_{T\downarrow0} L_{D_T}\le\nu_s(E)$。依次令 T、$\epsilon$ 趋零，再送 J 趋无穷，即是 (43)。紧集内逼近给 (42)。

最后，在 (2) 的实际弧上，开时段任一点有另一个不同点和它的真实过去相同。由 [R16-L 命题 4](../OP56-025-GPT标准轮-20261227/R16-L.md)，前者就在 V 中，适用于交点这样的可变时刻。若两弧相交又不恒等，取一个分离的有理时刻，再取它之前最近或之后最近的相交时刻，就得到可测选取的上述分叉点。内时刻可以用有理内闭子段穷尽。∎

这使 (40) 和路径结论可以共用真实剪切的一份尾量。特别地，若每个正深环上的真实无迹形变体平均有统一 $L^p_z$ 界，某个 $p>1$ 即可，则 (41) 为零，仍须区分 $\nu_s$ 是否会在 V 上出现。没有对未作有界占用配对的单条特殊路径下结论。

### 12.1　删去一切二维面积可数有限的奇异部分

记 $\mathcal B$ 为底图上可作为非平凡双侧顶因果弧内点的标号。可局部按到两端的图时余量、侧壁余量有统一正下界的弧取可数并，弧的紧性保证其可测。若 $\nu=\operatorname{div}X\ge0$，则
\[
        \lim_{d\downarrow0}\frac{\nu(B_d(x))}{d^2}=0
                                  \qquad(x\in\mathcal B).          \tag{46}
\]
此步只用顶的无时序性及度量连续，不用真叶或真空。于是对任一 $\mathcal H^2$ 可数有限的集合 Z 都有 $\nu(\mathcal B\cap Z)=0$。特别，若 $\nu_s$ 由这样一个 Z 承载且 $\Lambda=0$，则定理 9 的任意配对在公共**开**时段内均不分叉，连 $\nu_s(V)=0$ 也不必预设。

证明。在 x 以任意 $d_j\downarrow0$ 同时放大图与一根双侧因果弧。子列上图在所有紧集一致收敛至定义在全空间的 Lipschitz 图，弧按图时间一致 Lipschitz 收敛至一条定义于全实轴的因果弧，度量趋常。极限图对冻结度量无时序点对，否则原图的对应点由近直弦类时相连。常系数下极限弧的任意两点均零分离，故为一根整零直线。任一点若不在此直线的零正交仿射超平面内，则和直线上充分远的某个点类时分离。所以极限图必为该超平面。这里各放大子列的平面即使先未证相同，也不影响下步。放大后的 $Df$ 弱星趋常数，密度逆矩阵一致趋常数，因此放大后的 X 弱星趋常数。用一只在单位球为一的固定非负光滑帽测其散度即得 (46)，由任意子列可再取这种收敛子列去掉子列。最后在 $\mathcal B$ 上将充分小 d 的上界限制为 $\epsilon d^2$，按统一小尺度阈值分成递增集，对 $\mathcal H^2$ 有限的集合以球覆盖，再令 $\epsilon\to0$ 即得。∎

因此 (42) 对公共内点还可写成 $\alpha\ll\nu_s|_{\mathcal B}+\Lambda$。前一测度若存在，则给任意二维面积可数有限集的质量皆为零，且对同过去真弧还只需 $\mathcal B\cap V$ 上的部分。没有由 (46) 单独排除比二维更弥散的奇异测度。

## 13　去掉完整正膨胀叶族在物理侧的光滑分叶假设

**定理 10。** 在 [R16-F 命题 11](../OP56-025-GPT标准轮-20261227/R16-F.md) 的反号版本中，取连续有序的半凸零图 $t=w_a(z)$，在每个物理正深内紧块上半凸常数一致，各叶面积散度非负。取参数顺序使 $w_a$ 非减，允许非严格平段。假设这些叶覆盖顶下固定整柱且向顶一致收敛。则 (16) 与 §§8–12 均可用，在 (31) 中把 $|\widehat{\mathcal S}|$ 换成下列物理侧张量的**绝对连续密度的负部**。这里不需要随参数绝对连续，也不需要把每张叶上零测的集合升为体零测。

在原光滑物理坐标 $(t,z)$ 记 P 为所过叶的几乎处处唯一切斜率，见 R16-F 命题 11 的首段证明。置
\[
 \begin{split}
 n_P&=(P,-1),\quad V=G n_P,\quad E_i^P=\partial_i+P_i T,\\
 \mathcal H_{ij}
       &=\partial_{(i}P_{j)}+\tfrac12\partial_t(P_iP_j),\\
 \mathcal S_{ij}
       &=\mathcal H_{ij}-(n_P)_c\Gamma^c_{ab}
                                  (E_i^P)^a(E_j^P)^b .             \tag{47}
 \end{split}
\]
第一行的 V 仅在本节算式中指体密度向量。则 $\mathcal S$ 是局部有限的对称矩阵测度，其奇异部分半正定。若 $S_{\rm ac}$ 是其绝对连续密度，令
\[
       H_-(t,z)=\sum_{i=1}^3\max\{-\lambda_i(S_{\rm ac}(t,z)),0\}
\]
按固定空间坐标读。结论中的替换即在 (31) 中用 $H_-(f(z)-r,z)$。在真正光滑处 (47) 就是叶上实际二基形。无需断言该测度在任意不可微叶上的逐点射线解释。

**证明。** 局部在两个正深端叶之间取紧支测试 $\phi(t,z)$。对参数作有限分割，每一小片记
$d=w_1-w_0\ge0,\ w_v=w_0+v d,\ P_v=Dw_v$，$0\le v\le1$。有
\[
 \begin{split}
 \sum_{\rm 片}\int_0^1
       \big\langle D^2_{ij}w_v,d\,\phi(w_v,z)\big\rangle\,dv
    =-\sum_{\rm 片}\int_0^1\!\int d\,
         \left[(P_v)_{(j}\partial_{i)}\phi+
                   \tfrac12(P_v)_i(P_v)_j\partial_t\phi\right](w_v,z)
                                                    \,dz\,dv .    \tag{48}
 \end{split}
\]
右式中的 $P_v$ 在 z 处取值。的确先沿 z 分部并对称化，导数打在 d 上时，由 $D_i d=\partial_v(P_v)_i$，产生 $-\frac12\partial_v((P_v)_i(P_v)_j)$ 乘测试。再沿 v 分部，各相邻端项抵消，留下修正的 $1/2$。半凸 Hessian 为测度，可以对 Lipschitz 测试作一致且强一阶逼近。面积换元只用 $d\,dv=dt$。按 R16-F 同一夹逼论证，当分割变细时，插值斜率在体几乎处处趋 P，一致有界。右侧极限为 $\langle\mathcal H_{ij},\phi\rangle$。左侧在 $\phi\ge0$ 时按矩阵不小于 $-C I\int\phi\,dt\,dz$，因为各张插值图半凸常数一致。故 $\mathcal H+C I$ 是正矩阵测度，$\mathcal S$ 的奇异部分半正定。局部端叶可在测试点上下选取，有限局部化即得一般情形。

还有精确迹式
\[
       G^{ij}\mathcal S_{ij}=
            \operatorname{div}_{t,z}V+
                      \tfrac12(\partial_tG)[n_P,n_P]=\mu\ge0 .    \tag{49}
\]
可直接将光滑 $G^{ij}$ 移进 (47) 的分布导数。用
$G^{ij}P_iP_j=2G^{it}P_i-G^{tt}$ 以及
\[
    G^{ij} E_i^P\otimes E_j^P=G+V\otimes T+T\otimes V,\qquad
    (n_P)_cG^{ij}\Gamma^c_{ab}(E_i^P)^a(E_j^P)^b
              =-(\partial_aG^{ac})(n_P)_c-(\partial_tG)[n_P,n_P].
\]
整理即 (49)，符号由 R16-F (51) 反号。按原图变为 (16)，端项用 §5。椭圆性及奇异正性遂给出测度不等式
\[
                  |\mathcal S|\le C\,\mu+C H_-\,dt\,dz .          \tag{50}
\]
特别包括可能的割缝，没有将其当成体密度项。

最后在 $(r,z)$ 中令 $h=p-P(f-r,z)$。用 Lipschitz 拉回测试及 (47) 的弱式得到
\[
 \mathcal H_{ij}=D_i p_j-D_{(i}h_{j)}
                                      -\tfrac12\partial_r(h_i h_j).
\]
具体在原坐标测试 $\psi(f(z)-t,z)$，对 $\partial_r\psi$ 的系数由 $p_{(i}P_{j)}-\frac12P_iP_j=\frac12(p_ip_j-h_i h_j)$，而 $p_i p_j$ 与 r 无关。故 (28) 的整套移动测试对张量测度仍成立。Christoffel 项只用 P 代入，比较 $g_0,p$ 的误差仍按 §9.3。由 (50) 代替光滑处的迹和无迹分解，可直接得到 (29)(32) 的上述替换，进而得 (39)–(46)。正深内的测度只在固定紧支的移动测试中使用，未要求全柱的未加权总变差有界。∎

## 14　断点

1. 真实 (2) 本身已能使用 (13)(19)，还没有从原题推出 (19)。此外分叉排除只给有界占用的确定性，不直接给零形变或流盒。
2. [R16-F 定理 10](../OP56-025-GPT标准轮-20261227/R16-F.md) 的同名连续有序装置在仅可测的底集上有叶值。需再验证整柱覆盖与恰当一侧的膨胀符号才可用 §13。只给负膨胀时 (16) 的两个有利号不再同时成立。不能以时向倒置而保持此前同一深度端项。
3. 对正号整柱，可先尝试证明 (31) 按 §13 的 $H_-$ 版本在缩小窗上有一致可积的 Cesàro 子列。只凭 (50) 未得这点。即便成功，还需处理 $\nu_s|_{\mathcal B\cap V}$ 中二维密度为零的部分。
4. 本稿没有将上述局部条件转成原全阶小 o 初值空间内的剩余性结论，亦没有非贫乏反例。
